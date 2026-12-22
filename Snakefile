"""Plasmid pipeline: nanopore reads -> assembly -> comparison with the designed plasmid.

Every sample gets its own folder:  results/<sample>/
Overall tables and figure:         results/summary/

Steps, in order (each is a "rule" below):
   1. filter_reads                 keep good reads, write read statistics
   2. write_nanoplasty_config       write NANOPlasty settings file
   3. assemble_with_nanoplasty / assemble_with_flye / select_assembly
   4. orient_assembly              flip/rotate the assembly to match the design
   5. map_reads / map_reads_to_assembly  minimap2 alignments (BAM files for IGV)
   6. compare_assembly_to_design   base-by-base differences, VCF, read support
   7. blast_assembly_vs_design     BLAST of the assembly against the design
   8. check_inserts                are your inserts in the assembly?
   9. call_small_variants          haploid SNV/indel candidates from the raw reads
  10. (optional) Flye tandem normalization and cross-check (during selection)
  11. plot_sample / make_summary_table / plot_overview
"""
import csv
import glob
import json
import os
import shlex
from pathlib import Path

configfile: "config/config.yaml"

BASE = Path(workflow.basedir).resolve()


# --------------------------------------------------------------------------------------
# Settings and sample sheet
# --------------------------------------------------------------------------------------
with open(BASE / "samples.csv", newline="") as handle:
    SAMPLE_SHEET = {row["sample"]: row for row in csv.DictReader(handle)}
SAMPLES = list(SAMPLE_SHEET)
if not SAMPLES:
    raise ValueError("samples.csv has no rows")

THREADS = int(config.get("threads", 4))
RUN_FLYE = bool(config.get("run_flye", False))
CLEANUP = bool(config.get("cleanup_after_run", True))
INSERT_SEQUENCES = str(config.get("insert_sequences_fasta", "") or "")

wildcard_constraints:
    sample="|".join(SAMPLES),
    version="design|rotated_design"      # which copy of the design the reads are aligned to


def design_fasta(w):
    return str(BASE / SAMPLE_SHEET[w.sample]["design_fasta"])

def seed_fasta(w):
    return str(BASE / SAMPLE_SHEET[w.sample]["seed_fasta"])

def design_length(w):
    return int(SAMPLE_SHEET[w.sample]["expected_length_bp"])

def construct_name(w):
    return SAMPLE_SHEET[w.sample]["construct"]

def reads_pattern(w):
    """File name or glob pattern of this sample's FASTQ files, e.g. .../barcode01/*.fastq.gz"""
    folder = Path(os.path.expanduser(str(config["reads_folder"]))).resolve()
    return str(folder / config["reads_filename"].format(
        barcode=SAMPLE_SHEET[w.sample]["barcode"], sample=w.sample))

def reads_files(w):
    """Every FASTQ file of this sample (several files per barcode are joined automatically)."""
    files = sorted(f for f in glob.glob(reads_pattern(w)) if os.path.isfile(f))
    if not files:
        raise ValueError(f"No FASTQ files found for {w.sample}. Pattern searched: {reads_pattern(w)}\n"
                         "Check reads_folder and reads_filename in config/config.yaml, "
                         "and the barcode name in samples.csv.")
    return files

def reference_for_version(w):
    """The design itself, or its half-rotated copy."""
    return design_fasta(w) if w.version == "design" else f"work/{w.sample}/rotated_design.fasta"

def insert_sequences_input(w):
    return [str(BASE / INSERT_SEQUENCES)] if INSERT_SEQUENCES else []

def insert_sequences_option(w):
    return f"--insert-sequences {shlex.quote(str(BASE / INSERT_SEQUENCES))}" if INSERT_SEQUENCES else ""


# Each checkpoint determines whether assembly-dependent rules are applicable.
def selection_path(w):
    return checkpoints.select_assembly.get(sample=w.sample).output[0]

def selected_assembly(w):
    with open(selection_path(w)) as handle:
        selected = json.load(handle)["selected_fasta"]
    if not selected:
        raise ValueError(f"No usable assembly for {w.sample}; see selection.json")
    return selected

def sample_targets(w):
    selection = selection_path(w)
    with open(selection) as handle:
        state = json.load(handle)
    names = [
        "reads/read_stats.tsv", "reads/read_length_histogram.tsv",
        "assembly_vs_design/reads_across_origin.tsv", "alignments/read_coverage.tsv",
        "alignments/read_depth.tsv", "alignments/reads_to_design.bam",
        "alignments/reads_to_design.bam.bai", "alignments/reads_to_rotated_design.bam",
        "alignments/reads_to_rotated_design.bam.bai",
        "plots/read_lengths.png", "plots/read_lengths.pdf", "plots/depth.png", "plots/depth.pdf",
    ]
    names += ["bcftools/summary.tsv", "bcftools/small_variants.tsv"]
    if state["primary"] != "NONE":
        names += [
            "assembly/assembly_oriented.fasta", "assembly/orientation.tsv",
            "assembly_vs_design/summary.tsv", "assembly_vs_design/differences.tsv",
            "assembly_vs_design/differences.vcf", "assembly_vs_design/read_support.tsv",
            "alignments/reads_to_assembly.bam", "alignments/reads_to_assembly.bam.bai",
            "blast/whole_plasmid_summary.tsv", "blast/inserts_summary.tsv",
            "repeat_integrity/summary.tsv",
        ]
    names += ["plots/differences.png", "plots/differences.pdf"]
    return [f"results/{w.sample}/{name}" for name in names]

def difference_input(w):
    with open(selection_path(w)) as handle:
        state = json.load(handle)
    return [f"results/{w.sample}/assembly_vs_design/differences.tsv"] if state["primary"] != "NONE" else []

def differences_option(w, input):
    return "--differences " + shlex.quote(input.differences[0]) if input.differences else ""

SAMPLE_DONE = expand("results/{sample}/analysis.done", sample=SAMPLES)
SMALL_VARIANT_TARGETS = ["results/summary/read_small_variants.tsv",
                         "results/summary/read_small_variant_counts.tsv"]
FINAL_TARGETS = SMALL_VARIANT_TARGETS + ["results/summary/all_samples.tsv", "results/summary/replicates.tsv",
                 "results/summary/overview.png", "results/summary/overview.pdf"]


rule all:
    input:
        FINAL_TARGETS, SAMPLE_DONE,
        ["results/summary/cleanup.done"] if CLEANUP else []


rule all_small_variants:
    # Independent of the assembler checkpoints; useful on an existing run.
    input:
        SMALL_VARIANT_TARGETS


# ======================================================================================
# 1-3. Reads and de novo assembly
# ======================================================================================
rule filter_reads:
    input:
        fastq=reads_files
    output:
        fastq=(temp("work/{sample}/filtered_reads/reads.fastq") if CLEANUP
               else "work/{sample}/filtered_reads/reads.fastq"),
        stats="results/{sample}/reads/read_stats.tsv",
        histogram="results/{sample}/reads/read_length_histogram.tsv"
    params:
        pattern=reads_pattern,
        barcode=lambda w: SAMPLE_SHEET[w.sample]["barcode"],
        design_length=design_length,
        min_length=int(config.get("min_read_length", 1000)),
        min_quality=float(config.get("min_mean_read_quality", 0))
    shell:
        "python3 scripts/filter_reads.py --fastq-pattern {params.pattern:q} "
        "--output-fastq {output.fastq:q} --stats {output.stats:q} "
        "--length-histogram {output.histogram:q} --sample {wildcards.sample:q} "
        "--barcode {params.barcode:q} --design-length {params.design_length} "
        "--min-length {params.min_length} --min-quality {params.min_quality}"


rule write_nanoplasty_config:
    input:
        fastq="work/{sample}/filtered_reads/reads.fastq",
        seed=seed_fasta,
        design=design_fasta
    output:
        "work/{sample}/nanoplasty_config.txt"
    params:
        design_length=design_length,
        min_length=int(config.get("nanoplasty_min_read_length", 3000)),
        range_fraction=float(config.get("nanoplasty_genome_range_fraction", 0.15)),
        use_full="yes" if config.get("nanoplasty_use_full_dataset", False) else "no",
        extend_seed="yes" if config.get("nanoplasty_extend_seed_directly", False) else "no",
        save_reads="yes" if config.get("nanoplasty_save_assembled_reads", False) else "no",
        # All paths are absolute for NANOPlasty, regardless of the run directory.
        reads_folder=lambda w: str((BASE / "work" / w.sample / "filtered_reads").resolve()),
        output_folder=lambda w: str((BASE / "results" / w.sample / "nanoplasty" / "native").resolve())
    threads: THREADS
    shell:
        "python3 scripts/write_nanoplasty_config.py --sample {wildcards.sample:q} "
        "--seed {input.seed:q} --design-length {params.design_length} "
        "--reads-folder {params.reads_folder:q} --output-folder {params.output_folder:q} "
        "--config-file {output:q} --threads {threads} "
        "--min-read-length {params.min_length} --range-fraction {params.range_fraction} "
        "--use-full-dataset {params.use_full:q} --extend-seed-directly {params.extend_seed:q} "
        "--save-assembled-reads {params.save_reads:q}"


rule assemble_with_nanoplasty:
    input:
        config_file="work/{sample}/nanoplasty_config.txt",
        fastq="work/{sample}/filtered_reads/reads.fastq",
        seed=seed_fasta,
        design=design_fasta,
        code=["scripts/assembly_attempt.py", "scripts/run_nanoplasty.py", "scripts/bounded_process.py"]
    output:
        status="results/{sample}/nanoplasty/attempt_status.json"
    params:
        script=str(config.get("nanoplasty_script", "tools/NANOPlasty/NANOPlasty0.4.pl")),
        expected=design_length,
        timeout=int(config.get("nanoplasty_timeout_seconds", 3600)),
        warning_limit=int(config.get("nanoplasty_max_empty_queries", 100)),
        reuse="yes" if config.get("reuse_existing_assemblies", False) else "no"
    threads: THREADS
    log:
        "results/{sample}/logs/nanoplasty.log"
    shell:
        "python3 scripts/assembly_attempt.py --assembler nanoplasty --script {params.script:q} "
        "--config-file {input.config_file:q} --reads {input.fastq:q} --seed {input.seed:q} "
        "--design {input.design:q} --sample {wildcards.sample:q} --expected {params.expected} "
        "--timeout {params.timeout} --max-empty-queries {params.warning_limit} "
        "--reuse {params.reuse} --status {output.status:q} > {log:q} 2>&1"


# ======================================================================================
# 4. Make the assembly comparable with the design
# ======================================================================================
rule orient_assembly:
    input:
        assembly=selected_assembly,
        selection=selection_path,
        design=design_fasta
    output:
        fasta="results/{sample}/assembly/assembly_oriented.fasta",
        report="results/{sample}/assembly/orientation.tsv"
    shell:
        "python3 scripts/orient_assembly.py --assembly {input.assembly:q} "
        "--design {input.design:q} --name {wildcards.sample:q} "
        "--output-fasta {output.fasta:q} --output-report {output.report:q}"


rule rotate_design:
    # A copy of the design rotated by half, so its artificial start/end sits in the middle.
    input:
        design=design_fasta
    output:
        fasta="work/{sample}/rotated_design.fasta",
        origin_file="work/{sample}/rotated_design_origin.txt"
    shell:
        "python3 scripts/rotate_design.py --design {input.design:q} "
        "--output-fasta {output.fasta:q} --origin-file {output.origin_file:q}"


rule copy_and_index_design:
    # bcftools needs an indexed FASTA. Each sample indexes its own copy, so this works for any
    # design file name or location and parallel samples never write the same index file.
    input:
        design=design_fasta
    output:
        fasta="work/{sample}/design.fasta",
        index="work/{sample}/design.fasta.fai"
    shell:
        "cp {input.design:q} {output.fasta:q}; "
        "samtools faidx {output.fasta:q}"


rule index_rotated_design:
    input:
        fasta="work/{sample}/rotated_design.fasta"
    output:
        index="work/{sample}/rotated_design.fasta.fai"
    shell:
        "samtools faidx {input.fasta:q}"


# ======================================================================================
# 5. Alignments (BAM files you can open in IGV)
# ======================================================================================
rule map_reads:
    # Raw reads against the design, and against the rotated design.
    input:
        fastq="work/{sample}/filtered_reads/reads.fastq",
        reference=reference_for_version
    output:
        bam="results/{sample}/alignments/reads_to_{version}.bam",
        bai="results/{sample}/alignments/reads_to_{version}.bam.bai"
    threads: THREADS
    shell:
        "minimap2 -t {threads} -ax map-ont {input.reference:q} {input.fastq:q} "
        "| samtools sort -@ {threads} -o {output.bam:q} -; "
        "samtools index {output.bam:q} {output.bai:q}"


rule map_reads_to_assembly:
    # Align the original filtered Nanopore reads to the assembled plasmid.
    # Use assembly_oriented.fasta as the reference when opening this BAM in IGV.
    input:
        fastq="work/{sample}/filtered_reads/reads.fastq",
        assembly="results/{sample}/assembly/assembly_oriented.fasta"
    output:
        bam="results/{sample}/alignments/reads_to_assembly.bam",
        bai="results/{sample}/alignments/reads_to_assembly.bam.bai"
    threads: THREADS
    shell:
        "set -euo pipefail; "
        "minimap2 -t {threads} -ax map-ont {input.assembly:q} {input.fastq:q} "
        "| samtools sort -@ {threads} -o {output.bam:q} -; "
        "samtools index {output.bam:q} {output.bai:q}"


rule read_alignment_stats:
    input:
        bam="results/{sample}/alignments/reads_to_design.bam",
        bai="results/{sample}/alignments/reads_to_design.bam.bai"
    output:
        flagstat="results/{sample}/alignments/read_alignment_flagstat.txt",
        coverage="results/{sample}/alignments/read_coverage.tsv",
        depth="results/{sample}/alignments/read_depth.tsv"
    threads: THREADS
    shell:
        "samtools flagstat -@ {threads} {input.bam:q} > {output.flagstat:q}; "
        "samtools coverage {input.bam:q} > {output.coverage:q}; "
        "samtools depth -aa {input.bam:q} > {output.depth:q}"


# ======================================================================================
# 6. Assembly versus design
# ======================================================================================
rule compare_assembly_to_design:
    input:
        design=design_fasta,
        assembly="results/{sample}/assembly/assembly_oriented.fasta"
    output:
        summary="results/{sample}/assembly_vs_design/summary.tsv",
        differences="results/{sample}/assembly_vs_design/differences.tsv"
    shell:
        "python3 scripts/compare_sequences.py --reference {input.design:q} "
        "--other {input.assembly:q} --reference-label design --other-label assembly "
        "--summary {output.summary:q} --differences {output.differences:q}"


rule write_vcf:
    # Differences -> VCF, then left-aligned with bcftools norm.
    input:
        design="work/{sample}/design.fasta",
        design_index="work/{sample}/design.fasta.fai",
        differences="results/{sample}/assembly_vs_design/differences.tsv"
    output:
        "results/{sample}/assembly_vs_design/differences.vcf"
    shell:
        "python3 scripts/differences_to_vcf.py --design {input.design:q} "
        "--differences {input.differences:q} --output {output:q}.unnormalized; "
        "bcftools norm -f {input.design:q} -c e -O v -o {output:q} {output:q}.unnormalized; "
        "rm {output:q}.unnormalized"


rule check_read_support:
    input:
        bam="results/{sample}/alignments/reads_to_design.bam",
        bai="results/{sample}/alignments/reads_to_design.bam.bai",
        differences="results/{sample}/assembly_vs_design/differences.tsv"
    output:
        "results/{sample}/assembly_vs_design/read_support.tsv"
    shell:
        "python3 scripts/check_read_support.py --bam {input.bam:q} "
        "--differences {input.differences:q} --output {output:q}"


rule check_reads_across_origin:
    input:
        bam="results/{sample}/alignments/reads_to_rotated_design.bam",
        bai="results/{sample}/alignments/reads_to_rotated_design.bam.bai",
        origin_file="work/{sample}/rotated_design_origin.txt"
    output:
        "results/{sample}/assembly_vs_design/reads_across_origin.tsv"
    shell:
        "python3 scripts/check_reads_across_origin.py --bam {input.bam:q} "
        "--origin-file {input.origin_file:q} --output {output:q}"


# ======================================================================================
# 7-8. BLAST: whole plasmid, and your inserts
# ======================================================================================
rule blast_assembly_vs_design:
    input:
        assembly="results/{sample}/assembly/assembly_oriented.fasta",
        design=design_fasta
    output:
        hits="results/{sample}/blast/whole_plasmid.tsv",
        summary="results/{sample}/blast/whole_plasmid_summary.tsv"
    shell:
        "blastn -task blastn -dust no -query {input.assembly:q} -subject {input.design:q} "
        "-outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
        "evalue bitscore qlen slen' > {output.hits:q}; "
        "python3 scripts/summarize_blast.py --blast {output.hits:q} --output {output.summary:q}"



rule check_repeat_regions:
    # Candidate repeat-rich regions inferred from the design, not known annotations.
    input:
        design=design_fasta,
        assembly="results/{sample}/assembly/assembly_oriented.fasta",
        bam="results/{sample}/alignments/reads_to_design.bam",
        bai="results/{sample}/alignments/reads_to_design.bam.bai"
    output:
        "results/{sample}/repeat_integrity/summary.tsv"
    shell:
        "python3 scripts/check_repeat_regions.py --design {input.design:q} "
        "--assembly {input.assembly:q} --bam {input.bam:q} "
        "--sample {wildcards.sample:q} --output {output:q}"


rule check_inserts:
    input:
        design=design_fasta,
        assembly="results/{sample}/assembly/assembly_oriented.fasta",
        coordinates=str(BASE / "config" / "insert_coordinates.csv"),
        sequences=insert_sequences_input
    output:
        summary="results/{sample}/blast/inserts_summary.tsv",
        queries="results/{sample}/blast/insert_sequences.fasta"
    params:
        construct=construct_name,
        sequences_option=insert_sequences_option
    shell:
        "python3 scripts/check_inserts.py --design {input.design:q} "
        "--assembly {input.assembly:q} --coordinates {input.coordinates:q} "
        "--construct {params.construct:q} --output {output.summary:q} "
        "--queries-out {output.queries:q} {params.sequences_option}"


# ======================================================================================
# 9. BCFtools: haploid small-variant calls on the two linear reference copies.
#    These are the same reads, not independent samples. Keep coordinates separate.
# ======================================================================================
rule call_small_variants:
    input:
        bam="results/{sample}/alignments/reads_to_{version}.bam",
        bai="results/{sample}/alignments/reads_to_{version}.bam.bai",
        reference="work/{sample}/{version}.fasta",
        fai="work/{sample}/{version}.fasta.fai"
    output:
        vcf="results/{sample}/bcftools/reads_to_{version}.vcf.gz",
        csi="results/{sample}/bcftools/reads_to_{version}.vcf.gz.csi"
    threads: 6
    params:
        mapq=int(config.get("bcftools_min_mapping_quality", 20)),
        baseq=int(config.get("bcftools_min_base_quality", 13)),
        depth=int(config.get("bcftools_max_depth", 10000)),
        filters="QUAL<{} || FORMAT/DP<{}".format(
            float(config.get("bcftools_min_variant_quality", 20)),
            int(config.get("bcftools_min_call_depth", 10)))
    log:
        "results/{sample}/logs/bcftools_{version}.log"
    shell:
        "(bcftools mpileup -Ou -f {input.reference:q} "
        "-q {params.mapq} -Q {params.baseq} -d {params.depth} -L {params.depth} "
        "--ff UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY --ignore-RG "
        "-a FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR {input.bam:q} "
        "| bcftools call --ploidy 1 -mv -Ou "
        "| bcftools norm -f {input.reference:q} -m -any -Ou "
        "| bcftools view -i 'GT=\"alt\"' -Ou "
        "| bcftools sort -Ou "
        "| bcftools filter -s LowQualDepth -e {params.filters:q} -Oz -o {output.vcf:q}; "
        "bcftools index -f {output.vcf:q}) > {log:q} 2>&1"


rule summarize_small_variants:
    input:
        design_vcf="results/{sample}/bcftools/reads_to_design.vcf.gz",
        rotated_vcf="results/{sample}/bcftools/reads_to_rotated_design.vcf.gz",
        design_index="results/{sample}/bcftools/reads_to_design.vcf.gz.csi",
        rotated_index="results/{sample}/bcftools/reads_to_rotated_design.vcf.gz.csi",
        code="scripts/summarize_small_variants.py"
    output:
        variants="results/{sample}/bcftools/small_variants.tsv",
        summary="results/{sample}/bcftools/summary.tsv"
    params:
        length=design_length
    shell:
        "python3 {input.code:q} sample --sample {wildcards.sample:q} "
        "--length {params.length} --design-vcf {input.design_vcf:q} "
        "--rotated-vcf {input.rotated_vcf:q} --variants {output.variants:q} "
        "--summary {output.summary:q}"


rule collect_small_variants:
    input:
        variants=expand("results/{sample}/bcftools/small_variants.tsv", sample=SAMPLES),
        summaries=expand("results/{sample}/bcftools/summary.tsv", sample=SAMPLES),
        sample_sheet=str(BASE / "samples.csv"),
        code="scripts/summarize_small_variants.py"
    output:
        variants="results/summary/read_small_variants.tsv",
        summary="results/summary/read_small_variant_counts.tsv"
    shell:
        "python3 {input.code:q} cohort --sample-sheet {input.sample_sheet:q} "
        "--results-folder results --variants {output.variants:q} --summary {output.summary:q}"


# ======================================================================================
# 10. Optional: Flye, an assembly that never sees the design or the seed
# ======================================================================================
rule assemble_with_flye:
    input:
        fastq="work/{sample}/filtered_reads/reads.fastq",
        design=design_fasta,
        code=["scripts/assembly_attempt.py", "scripts/bounded_process.py"]
    output:
        status="results/{sample}/flye/attempt_status.json"
    threads: THREADS
    params:
        expected=design_length,
        coverage=int(config.get("flye_max_coverage", 100)),
        timeout=int(config.get("flye_timeout_seconds", 7200)),
        reuse="yes" if config.get("reuse_existing_assemblies", False) else "no"
    log:
        "results/{sample}/logs/flye.log"
    shell:
        "python3 scripts/assembly_attempt.py --assembler flye --reads {input.fastq:q} "
        "--design {input.design:q} --sample {wildcards.sample:q} --expected {params.expected} "
        "--coverage {params.coverage} --threads {threads} --timeout {params.timeout} "
        "--reuse {params.reuse} --status {output.status:q} > {log:q} 2>&1"


checkpoint select_assembly:
    input:
        nanoplasty="results/{sample}/nanoplasty/attempt_status.json",
        flye=lambda w: [f"results/{w.sample}/flye/attempt_status.json"] if RUN_FLYE else [],
        design=design_fasta,
        code=["scripts/select_assembly.py", "scripts/normalize_flye_tandem.py",
              "scripts/reconstruct_flye_graph.py", "scripts/orient_assembly.py", "scripts/compare_sequences.py"]
    output:
        "results/{sample}/assembly/selection.json"
    params:
        flye_option=lambda w, input: "--flye " + shlex.quote(input.flye[0]) if input.flye else ""
    log:
        "results/{sample}/logs/flye_normalization.log"
    shell:
        "python3 scripts/select_assembly.py --sample {wildcards.sample:q} --design {input.design:q} "
        "--nanoplasty {input.nanoplasty:q} {params.flye_option} --output {output:q} > {log:q} 2>&1"


# ======================================================================================
# 11. Figures and summary tables
# ======================================================================================
rule plot_sample:
    input:
        read_stats="results/{sample}/reads/read_stats.tsv",
        histogram="results/{sample}/reads/read_length_histogram.tsv",
        depth="results/{sample}/alignments/read_depth.tsv",
        differences=difference_input,
        selection=selection_path,
        code="scripts/plot_sample.py"
    output:
        expand("results/{{sample}}/plots/{plot}.{extension}",
               plot=["read_lengths", "depth", "differences"], extension=["png", "pdf"])
    params:
        differences=differences_option
    shell:
        "python3 scripts/plot_sample.py --sample {wildcards.sample:q} "
        "--read-stats {input.read_stats:q} --length-histogram {input.histogram:q} "
        "--depth {input.depth:q} {params.differences} "
        "--output-folder results/{wildcards.sample}/plots"


rule make_summary_table:
    input:
        sample_sheet=str(BASE / "samples.csv"),
        per_sample=SAMPLE_DONE,
        small_variants=SMALL_VARIANT_TARGETS[1],
        code="scripts/make_summary_table.py"
    output:
        summary="results/summary/all_samples.tsv",
        replicates="results/summary/replicates.tsv"
    params:
        flye="yes" if RUN_FLYE else "no"
    shell:
        "python3 scripts/make_summary_table.py --sample-sheet {input.sample_sheet:q} "
        "--results-folder results --summary-out {output.summary:q} "
        "--replicates-out {output.replicates:q} --flye {params.flye}"


rule plot_overview:
    input:
        "results/summary/all_samples.tsv"
    output:
        png="results/summary/overview.png",
        pdf="results/summary/overview.pdf"
    shell:
        "python3 scripts/plot_overview.py --summary {input:q} --prefix results/summary/overview"


# ======================================================================================
# 12. Per-sample completion and cleanup. The explicit FASTQ dependency keeps
# the temporary FASTQ available while the checkpoint discovers downstream jobs.
# ======================================================================================
rule sample_complete:
    input:
        selection=selection_path,
        targets=sample_targets,
        fastq="work/{sample}/filtered_reads/reads.fastq",
        code="scripts/cleanup_sample.py"
    output:
        "results/{sample}/analysis.done"
    params:
        enabled="yes" if CLEANUP else "no"
    shell:
        "python3 scripts/cleanup_sample.py --selection {input.selection:q} "
        "--output {output:q} --enabled {params.enabled}"


rule cleanup:
    input:
        FINAL_TARGETS, SAMPLE_DONE
    output:
        "results/summary/cleanup.done"
    run:
        with open(output[0], "w") as handle:
            for path in SAMPLE_DONE:
                handle.write(path + "\t" + json.dumps(json.loads(Path(path).read_text())) + "\n")

