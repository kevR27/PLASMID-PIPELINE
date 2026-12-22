# Plasmid assembly and validation (ONT R10.4.1)

Nine demultiplexed Nanopore samples, three designed constructs (6,655 / 6,164 / 8,280 bp), one sample per barcode. The primary assembler is **NANOPlasty0.4.pl** (seed-assisted long-read assembly), with **Flye** as an independent cross-check. The original Flye contig is preserved and potential tandem-copy assemblies are evaluated before a one-unit sequence is used in comparisons.

> **Validation boundary:** NANOPlasty's documented `Type` values are `mito`, `chloro`, and `mito_plant`, not `plasmid`. This workflow uses `Type = mito` with an expected *plasmid-size* `Genome Range`, because the program supports small circular ONT genomes. That is a pragmatic, **untested use outside its explicitly named target types**. NANOPlasty has produced both successful and failed circularization attempts for barcode 06 on the user's server; the full nine-barcode workflow has **not been confirmed end-to-end**. Confirm the first sample's output before scaling up.

## Standalone GitHub repository

This workflow is maintained in its independent repository: **https://github.com/kevR27/PLASMID-PIPELINE**. It is separate from `kevR27/PRIMER`. The repository is **public**; never commit patient data, unpublished confidential sequences, original FASTQs or server credentials. Generated `results/`, `work/`, FASTQs, BAMs and `.snakemake/` remain untracked; see `.gitignore`. The included construct reference and seed FASTAs are project data and must be reviewed by the repository owner before public distribution.

The repository snapshot includes the preservation-aware `run_nanoplasty.py`. It does not include the third-party NANOPlasty Perl source. The optional local patch in `patches/` guards against an empty ONT BLAST query but does **not** resolve every circularization/finalization failure and is not an upstream patch.

**Configuration note:** The included `config/config.yaml` contains an example FASTQ input directory. Change `reads_folder` and NANOPlasty options for your own environment before running. Avoid committing private sequencing data or personal credentials.

## Installation on your Linux server

Clone the repository to your preferred project directory (back up existing code first; no need to delete the original demultiplexed FASTQs). From the project folder:

```bash
conda env update -n plasmid_pipeline -f environment.yaml --prune
conda activate plasmid_pipeline
mkdir -p tools
git clone --depth 1 https://github.com/ndierckx/NANOPlasty.git tools/NANOPlasty
```

NANOPlasty 0.4 is maintained as a separate upstream Perl script; it is **not** bundled in this archive. Dependencies (BLAST, Kalign, Perl, MCE and Parallel::ForkManager) are declared in `environment.yaml`. Verify:

```bash
command -v kalign
perl -MMCE::Child -e 1
perl -MMCE::Channel -e 1
perl -MParallel::ForkManager -e 1
test -s tools/NANOPlasty/NANOPlasty0.4.pl
python3 scripts/check_setup.py
```

Set `reads_folder` in `config/config.yaml` to the absolute location of your demultiplexed FASTQ files on your system. Inputs matching `{barcode}/*.fastq.gz` are read by the filter script and written as a single `work/<sample>/filtered_reads/reads.fastq`. Thus **you do not need to convert the `.fastq.gz` to FASTA**. `samples.csv` refers to bundled designs and seeds by relative paths, which work in the server project folder.

## NANOPlasty parameters

The generated file `work/<sample>/nanoplasty_config.txt` follows the official `config_nanoplasty.txt` layout:

| Parameter | Value | Reason |
| --- | --- | --- |
| `Type` | `mito` | Only documented small-genome preset; experimental for plasmids |
| `Genome Range` | expected size ±5% | Restricts circular assembly around design length |
| `Seed Input` | respective clean 800-bp seed FASTA | Start from a unique sequence |
| `Extend seed directly` | `no` | Seed comes from the in-silico design, not a same-sample read |
| `R10` | `yes` | ONT R10.4.1 chemistry |
| `Min read length NP` | 2000 | Prefer longer molecules for assembly; separately configurable |
| `Use full dataset` | `yes` | Retain full dataset; change to `no` if reducing depth is appropriate |
| `Threads` | Snakemake allocated threads | Respect resource limits |

NANOPlasty has no NOVOLoci-style `Sequencing depth NP` option. The deprecated `max_depth_for_novoloci` option is removed. Settings can be modified in `config/config.yaml`. To change NANOPlasty settings after running, force the config rule or remove the generated `work/<sample>/nanoplasty_config.txt` and derived outputs before rerunning. Do not set `Extend seed directly = yes` merely to make assembly finish: that assumes a same-sample, exact seed and can conceal genuine mismatches.

### First sample: inspect before scaling up

```bash
cd /path/to/PLASMID-PIPELINE
python3 tests/test_scripts.py
python3 -m unittest discover -s tests -v

snakemake -s Snakefile \
  results/tal_merrf_right_bc06/analysis.done \
  --cores 16 --use-conda \
  --conda-prefix /path/to/snakemake_envs \
  --rerun-incomplete -p
```

Inspect:

```bash
cat results/tal_merrf_right_bc06/logs/nanoplasty.log | tail -n 80
cat results/tal_merrf_right_bc06/nanoplasty/assembly_source.tsv
seqkit stats results/tal_merrf_right_bc06/nanoplasty/assembly_raw_tal_merrf_right_bc06.fasta
```

`seqkit` is optional; if unavailable, use `grep -v '^>' ... | tr -d '\n' | wc -c`. The separate output-adapter script searches NANOPlasty's *native* output directory for an unambiguous near-expected-length single-contig assembly. It **rejects** seed/temporary/read FASTAs or multiple equally plausible completed assemblies, rather than silently substituting one. If NANOPlasty uses a different final filename on your installation, inspect the native output and update `scripts/run_nanoplasty.py` conservatively.

**Important:** NANOPlasty has returned a 6,163-bp circularized barcode-06 assembly on the user's server, but other attempts completed without a final contig; full validation across all barcodes is incomplete. A nonzero return code, missing assembly, ambiguous output, timeout or repeated empty BLAST queries records a failed attempt without stopping the remaining samples. Native outputs are available during analysis; result-only cleanup retains assembly evidence and logs, but removes intermediates once the sample finishes.

### Whole pipeline (including failed/partial samples)

```bash
snakemake -s Snakefile -n --cores 8
snakemake -s Snakefile --cores 8 --use-conda \
  --conda-prefix /path/to/snakemake_envs \
  --rerun-incomplete -p
```

The workflow is already a clean-run workflow: missing `results/` triggers the necessary assembly/validation steps. There is **no need to delete the original FASTQ data**, and avoid deleting existing useful results in future restarts. On NANOPlasty reruns, `scripts/run_nanoplasty.py` assembles in an isolated `attempts/run_*/native/` directory. It promotes successful results only after validation, archives a previous `native/`, and retains failed attempts until sample completion. Afterwards, only assembly evidence, provenance and logs are kept inside these payloads. It does not erase a previously successful native assembly at the start of a retry.

## Assembly failure handling and resuming

Defaults: NANOPlasty stops after 3,600 seconds or 100 total empty-query BLAST
warnings; Flye stops after 7,200 seconds. Adjust `nanoplasty_timeout_seconds`,
`nanoplasty_max_empty_queries` (0 disables only the warning cutoff), and
`flye_timeout_seconds` in config. An interrupted workflow is not a successful attempt.
A missing executable, invalid configuration or other unexpected workflow error
still stops the workflow instead of silently reporting a biological result.

Each assembler records `attempt_status.json`. The selection checkpoint writes
`results/<sample>/assembly/selection.json`:

| Status | Meaning |
| --- | --- |
| BOTH_ASSEMBLIES | Both produced usable sequences; NANOPlasty remains primary. Compare actual observed sequences. |
| NANOPLASTY_ONLY | NANOPlasty usable; Flye disabled, failed, or unresolved. |
| FLYE_ONLY | Flye usable; NANOPlasty failed. No independent cross-check. |
| FAILED | Neither assembler produced a usable sequence. Read-to-design QC still runs, but assembly-specific results are NOT_ASSESSED. |

Flye single-contig tandem normalization can run without NANOPlasty. Graph
reconstruction of multiple contigs still requires NANOPlasty concordance and is
not an independent cross-check. A normalized tandem or graph reconstruction
always requires read review. No design bases are substituted for missing
assemblies. The summary records the primary assembler, assembly outcome,
both attempt messages, Flye normalization, and cross-check availability.
Replicate pairs with missing assemblies are marked NOT_ASSESSED.

On upgrading an interrupted run with **unchanged reads, sample sheet, filtering,
designs and assembly settings**, optionally use `--config reuse_existing_assemblies=true`.
The wrapper checks existing raw outputs, native source or successful Flye log,
and input modification times before reusing them. Otherwise it starts a fresh
attempt; archived attempts and old results are retained. The option is off by
default and should not be used for a new input run. Keep the same option when
resuming the same migration. Use the same command with `--rerun-incomplete` to
resume after interruption, not `--forceall`. To retry a failed assembler for
one sample, explicitly target its attempt status and use `-R assemble_with_nanoplasty`
or `-R assemble_with_flye`, with reuse disabled, then run the full workflow again.
Only the attempts selected for the current run are considered; a failed sample's
old derived assembly validation is archived under `previous_validation/`.
Do not manually remove the raw FASTAs or normalization outputs; if removed,
rerun the corresponding attempt/selection.

## Automatic cleanup (results only)

By default (`cleanup_after_run: true` in `config/config.yaml`), each completed
sample is compacted after all applicable validation and plotting jobs finish,
even if one or both assemblers failed. Deletion is permanent. Original reads,
reference/seed inputs, and workflow-managed analysis outputs are outside its scope.

The result-only cleanup uses an allowlist within assembler-owned payloads:

- NANOPlasty current `native/`, failed attempt `native/`, and archived
  `previous_native_*/`: keep the exact native FASTA cited in the source report,
  small assembly-named candidate FASTAs, native logs/configs/status files.
  Remove everything else, including `TMP`, `tmp`, `TMP_SEQUENCES_NP`,
  all `tmp*` and `blast_db*` directories (case-insensitive), other
  intermediate folders, temporary sequence collections, and unrecognized
  temporary text/document files.
- Flye current/failed `assembly_raw/` and archived `previous_raw_*/`: retain
  `assembly.fasta`, `assembly_graph.gfa`, `assembly_graph.gv`,
  `assembly_info.txt`, `flye.log`, and `params.json` if present. All other
  contents are removed, including intermediate stage folders. Retained
  internal file symlinks are copied before their targets are removed.
- Keep attempt-level configuration, stdout logs, status, previous selected
  assemblies and source reports. Keep downstream assembly FASTAs, normalization
  tables, BAM/BAI, variants, BLAST results, read QC, plots, and previous validation
  results. Generated filtered FASTQs are handled by Snakemake's temporary-file
  mechanism; known leftover samtools/bcftools files are also removed.

If a selected native source cannot be verified or a retained link points outside
its payload, cleanup conservatively skips that payload and records the reason.
After cleanup, an assembler rerun may have to start from the original reads.
For debugging, set `cleanup_after_run: false` before starting.

Per-sample cleanup reports are in `results/<sample>/analysis.done`; the
workflow aggregate report is `results/summary/cleanup.done`.

### Compact already completed samples without rerunning assembly

Stop the running workflow first. From the project root, preview the paths
that would be removed, then apply the deletion:

```bash
python3 scripts/cleanup_sample.py --results-folder results
python3 scripts/cleanup_sample.py --results-folder results --apply
```

This manual mode only processes samples with matching, current completion markers.
It updates per-sample cleanup reports but does not refresh the aggregate report
until the workflow's aggregate cleanup rule runs. Incomplete samples are skipped.
Do not run manual cleanup concurrently with an assembler or Snakemake.

## Pipeline outputs (one sample)

| Directory | Output and interpretation |
| --- | --- |
| `reads/` | Filtering statistics and length histogram |
| `assembly/selection.json` | Assembly choice, cross-check availability, and failure status |
| `nanoplasty/native/` | Most recently validated NANOPlasty native output |
| `nanoplasty/attempts/` | Attempt logs, configurations, statuses, and retained assembly evidence (intermediates removed after sample completion) |
| `nanoplasty/assembly_raw_<sample>.fasta` | Validated, single candidate extracted from native assembly |
| `nanoplasty/assembly_source.tsv` | Source filename, record ID and length provenance |
| `assembly/` | Primary assembly rotated/oriented to design (raw primary unchanged) |
| `assembly_vs_design/` | Sequence differences, assembly-derived VCF, read support and circular-origin read evidence |
| `alignments/` | `reads_to_assembly.bam` (filtered ONT reads aligned to the selected observed assembly FASTA), `reads_to_design.bam`, `reads_to_rotated_design.bam`, depth and coverage; BAMs are coordinate-sorted and indexed for IGV |
| `blast/` | Whole-plasmid and insert sequence checks |
| `bcftools/` | Haploid raw-read SNV/indel VCFs (BGZF + CSI index), variant table and call counts for each reference |
| `flye/assembly_raw/` | Unchanged Flye output (even when ~2× expected size) |
| `flye/assembly_normalized.fasta` | One-copy sequence **only if** tandem copies pass validation |
| `flye/copy_boundaries.tsv`, `copy_pairwise.tsv` | Boundary evidence and pairwise agreement across repeated units |
| `flye/vs_design.tsv`, `vs_nanoplasty.tsv` | Flye comparisons when available; graph-selected concordance is not independent |
| `plots/` | Per-sample read length/depth/difference visualizations |
| `logs/` | Native stderr/stdout for tools and normalization |

Overall outputs: `results/summary/all_samples.tsv`, `replicates.tsv`, `overview.png` and `overview.pdf`. In the summary, comparisons are named `flye_identity_to_nanoplasty_percent` and `flye_agrees_with_nanoplasty`. 

### Read-based SNVs and small indels (BCFtools)

BCFtools is the only raw-read variant caller. Both original and half-rotated
design alignments are called with haploid ploidy (1). By default, reads must have
mapping quality ≥20, bases quality ≥13, and pileups/indel calling are capped at
10,000 reads per position. Calls below QUAL 20 or filtered read depth 10 are
retained but marked `LowQualDepth`. Adjust the `bcftools_*` entries in
`config/config.yaml`; these defaults also apply when older configurations lack
the new entries.

For each sample, `bcftools/reads_to_design.vcf.gz` and
`bcftools/reads_to_rotated_design.vcf.gz` (with CSI indexes) can be opened in
IGV alongside the corresponding BAM and FASTA. The TSV `bcftools/small_variants.tsv`
reports the reference coordinate system, alleles, quality/filter, haploid
genotype, depth, allele/strand counts and ALT read fraction. Positions within
50 bp of either linear reference end are flagged for review. The same variant
can appear in both reference coordinate systems: counts are deliberately kept
separate and must not be added. `NO_CALLS` means no non-reference calls reported,
not proof of perfect identity or sufficient coverage. Even PASS calls need
read-level review, especially ONT homopolymers and repeats; this haploid caller
is not designed to detect low-frequency mixtures.

To run just these calls on an existing analysis (no assembly rules):

```bash
snakemake -s Snakefile --cores 8 all_small_variants --rerun-incomplete -p
```

This reuses up-to-date BAMs and creates missing read alignments/reference indexes
as needed. It uses the current sample sheet and reference files; do not reuse
BAMs aligned to a different design. Results:
`results/summary/read_small_variants.tsv` (all variant records, including filtered
ones) and `results/summary/read_small_variant_counts.tsv` (one row per sample).
The full workflow additionally includes counts/status in `all_samples.tsv`,
and flags samples with reported candidates for review. Previous legacy SV caller
result files are not automatically deleted.

### Flye tandem normalization

The existing `scripts/normalize_flye_tandem.py` is retained. It identifies a reference-unique anchor repeated at approximately plasmid-length intervals, checks repeated units' global sequence identity, and only retains one observed unit when sufficiently concordant. It will fail rather than trim divergent copies. It does **not** replace observed bases with design bases and cannot distinguish assembly duplication from true biological tandem products. Keep the unnormalized Flye FASTA and review read alignments before concluding monomeric plasmid topology.

### Interpretation cautions

- NANOPlasty uses a seed; Flye does not. Agreement is independent corroboration, not proof of error-free assembly.
- The primary assembly-oriented sequence is compared to the designed reference. A differences VCF from an assembler is **not** equivalent to a raw-read variant call.
- BCFtools calls haploid SNVs and small indels from mapped reads. There is no dedicated raw-read SV caller; larger differences are assessed through assembly comparison and read-level inspection.
- `reads_across_origin.tsv` reports linearized-reference origin support; it is supporting sequencing evidence, not an independent biochemical demonstration of circularity.
- Final validation of each barcode should include the expected length, insert presence, agreement of independent assemblies, read support, and possible contamination or mixed plasmid populations.

## Testing scope

`tests/test_scripts.py` checks read filtering, config generation, alignment-independent comparison logic, VCF, insert/BLAST parsing, plotting and summary tables using synthetic data. `python3 -m unittest discover -s tests -v` additionally checks NANOPlasty output selection with a stand-in Perl assembler and Flye tandem normalization on synthetic one-, two- and three-copy contigs. **No real NANOPlasty assembly or full server Snakemake run was executed here**. The package does not contain raw patient/experiment reads or the upstream NANOPlasty source.

Source: https://github.com/ndierckx/NANOPlasty (v0.4 README, configuration instructions).


## Main validation question: insertion and repeat retention

**Did each sequenced plasmid retain the intended insert and the correct TALEN repeat architecture after cloning?**

The three complete designed FASTA sequences are sufficient for an *end-to-end
observed-versus-designed construct comparison*: if the entire experimental
assembly matches its complete design, the sequence is consistent with retention
of all designed regions, including the intended insert and repetitive arrays.
An exact design match is **not** proof that the insert arose via the intended
cloning event. With no pre-insertion backbone, insert FASTA, or known insert
coordinates, the program cannot uniquely identify *which portion was inserted*
or independently verify insertion-specific junctions. The insert-specific table remains `NO_INSERTS_PROVIDED` without separately defined
insert coordinates or an insert FASTA. The integrated summary instead distinguishes
`DESIGN_MATCH_INSERT_NOT_INDEPENDENTLY_LOCALIZED` from a construct that differs
from its design. Lack of insert coordinates alone does not force `needs_review=YES`
when the full design and repeat screens otherwise pass.

### Repeat integrity screen (automatic; no annotation required)

Each sample with a usable assembly produces `results/<sample>/repeat_integrity/summary.tsv`.
The screen finds candidate repetitive design intervals using recurrent 30-mers
(at least three occurrences), anchors each candidate to unique exact flanks in
the design-oriented assembly, and compares the extracted assembly sequence
with the designed region. It reports region length, substitutions, gapped
bases, representative 30-mer counts, and primary reads aligned across both
flanks (mapping quality at least 20). A minimum of three spanning alignments
is used as a *review threshold*; this threshold is not clinical or biochemical
proof of sequence correctness.

These intervals are computational repeat candidates, **not verified TALEN
feature annotations**. Similar TALE modules are often around 102 bp; this
screen does not assign every 102-bp module, independently confirm the RVD
motif order, or eliminate mapping ambiguity. A `SEQUENCE_MATCH` result
indicates that the selected assembly retained the corresponding design
subsequence at these anchors. A mismatch, unresolved flank, no discovered
candidate, or insufficient spanning evidence is flagged for manual review.
Use raw read alignments and independent Flye and NANOPlasty assemblies before
claiming repeat architecture is correct.

The integrated `results/summary/all_samples.tsv` now contains
`insert_validation_status`, `repeat_candidate_regions`,
`repeat_candidate_regions_matching`, `repeat_min_spanning_alignments`,
`repeat_integrity_status`, and `needs_review`.

Run `python3 -m unittest discover -s tests -v` to check the software.
Synthetic tests do not replace real-data validation across the nine barcodes.

### Multi-contig Flye graph reconstruction

If Flye emits several contigs, the normalization rule now evaluates circular
paths through the original oriented Flye GFA links. Candidate sequences contain
**only bases from the Flye contigs**; exact observed terminal overlaps of at
least 20 bp are trimmed, but no bases are added from the design or NANOPlasty.
The assembled path must be circularly equivalent to NANOPlasty (allowing
rotation and reverse-complement orientation), or the rule stops for review.

For barcode 06, the three reported contigs (673, 3384 and 2158 bp) have a
52-bp exact overlap at one junction. A graph-supported path would contain
6163 bp. This is a **graph reconstruction selected using NANOPlasty**, not
an independently finished Flye assembly; the status in `flye/normalization.tsv`
is `graph_reconstructed_nanoplasty_concordant_read_review_required`.
Sequence agreement cannot replace checks of raw Nanopore reads spanning the
two joins without contig overlap, nor can it confirm the TALEN repeat-copy
number. The original `flye/assembly_raw/assembly.fasta` and GFA remain intact.

### Reads aligned to the assembled plasmid

The default workflow generates `results/<sample>/alignments/reads_to_assembly.bam` and its `.bam.bai` index by mapping the filtered original Nanopore reads against `results/<sample>/assembly/assembly_oriented.fasta` with `minimap2 -ax map-ont`. Open the BAM in IGV using **that same assembled FASTA** as the reference. This replaces the previous `assembly_to_design.bam` deliverable; it does **not** remove the sequence-level `assembly_vs_design/` comparison, because identifying differences relative to the intended plasmid is still essential.

The separate `reads_to_design.bam` and `reads_to_rotated_design.bam` are retained for variant read support, read-depth summaries, repeat screening, BCFtools small-variant calling, and reviewing the artificial origin of the circular design. Read-to-assembly mapping can confirm coverage and reveal inconsistencies with the consensus, but the reads were used to build that consensus; mapping them back is not independent proof of correct assembly, repeat copy number, or junction structure.


