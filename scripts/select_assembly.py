"""Choose an observed assembly; record partial or failed validation without blocking other samples."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

from assembly_attempt import stamp, write_json, fasta_lengths
from normalize_flye_tandem import run as normalize


def archive(root, paths):
    destination = root / 'previous_validation' / stamp()
    for relative in paths:
        path = root / relative
        if path.exists() or path.is_symlink():
            target = destination / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            path.rename(target)


def call(script, **kwargs):
    command = [sys.executable, str(Path(__file__).with_name(script))]
    for key, value in kwargs.items():
        command += ['--' + key.replace('_', '-'), str(value)]
    subprocess.run(command, check=True)


def select(a):
    root = Path(a.output).parent.parent
    np = json.loads(Path(a.nanoplasty).read_text())
    flye = json.loads(Path(a.flye).read_text()) if a.flye else dict(
        status='NOT_RUN', message='', raw_fasta=None, raw_lengths_bp=[], reused=False)
    for result in (np, flye):
        if result['status'] == 'SUCCESS':
            if fasta_lengths(Path(result['raw_fasta'])) != result['raw_lengths_bp']:
                raise ValueError('Successful assembly status no longer matches raw FASTA; rerun the attempt.')
    primary = 'NANOPlasty' if np['status'] == 'SUCCESS' else 'NONE'
    selected = np['raw_fasta'] if primary != 'NONE' else None
    normalization = 'NOT_ASSESSED'
    normalization_message = ''
    independent = 'NOT_ASSESSED'
    crosscheck = 'NOT_ASSESSED'
    flyedir = root / 'flye'
    flye_files = ['assembly_normalized.fasta', 'normalization.tsv', 'copy_boundaries.tsv',
                  'copy_pairwise.tsv', 'copies.fasta', 'assembly_oriented.fasta', 'orientation.tsv',
                  'vs_design.tsv', 'vs_design_differences.tsv', 'vs_nanoplasty.tsv',
                  'vs_nanoplasty_differences.tsv']
    archive(root, ['flye/' + name for name in flye_files] +
            ['assembly/nanoplasty_comparison.fasta', 'assembly/nanoplasty_comparison.tsv'])
    if flye['status'] == 'SUCCESS':
        raw = Path(flye['raw_fasta'])
        args = argparse.Namespace(assembly=str(raw), graph=str(raw.parent / 'assembly_graph.gfa'),
            nanoplasty=np['raw_fasta'] if np['status'] == 'SUCCESS' else None,
            design=a.design, sample=a.sample, output_fasta=str(flyedir / flye_files[0]),
            report=str(flyedir / flye_files[1]), boundaries=str(flyedir / flye_files[2]),
            pairwise=str(flyedir / flye_files[3]), copies_fasta=str(flyedir / flye_files[4]),
            anchor_length=31, min_copy_identity=.995, copy_number_tolerance=.05,
            unit_length_tolerance=.05, max_copies=6)
        try:
            normalize(args)
            with open(args.report) as handle:
                normal = next(csv.DictReader(handle, delimiter='\t'))
            normalization = normal['status']
        except ValueError as exc:
            normalization = 'UNRESOLVED'
            normalization_message = str(exc)
            print(f'Flye normalization unresolved: {exc}', flush=True)
            archive(root, ['flye/' + name for name in flye_files])
        if normalization != 'UNRESOLVED':
            call('orient_assembly.py', assembly=args.output_fasta, design=a.design, name=a.sample,
                 output_fasta=flyedir / 'assembly_oriented.fasta', output_report=flyedir / 'orientation.tsv')
            call('compare_sequences.py', reference=a.design, other=flyedir / 'assembly_oriented.fasta',
                 reference_label='design', other_label='flye', summary=flyedir / 'vs_design.tsv',
                 differences=flyedir / 'vs_design_differences.tsv')
            if primary == 'NANOPlasty':
                # Compare the two observed assembly sequences, not Flye to itself.
                np_oriented = Path(a.output).parent / 'nanoplasty_comparison.fasta'
                np_report = np_oriented.with_suffix('.tsv')
                call('orient_assembly.py', assembly=selected, design=a.design, name=a.sample,
                     output_fasta=np_oriented, output_report=np_report)
                call('compare_sequences.py', reference=np_oriented, other=flyedir / 'assembly_oriented.fasta',
                     reference_label='nanoplasty', other_label='flye', summary=flyedir / 'vs_nanoplasty.tsv',
                     differences=flyedir / 'vs_nanoplasty_differences.tsv')
                with (flyedir / 'vs_nanoplasty.tsv').open() as handle:
                    comparison = next(csv.DictReader(handle, delimiter='\t'))
                crosscheck = 'YES' if comparison['identical'] == 'YES' else 'NO'
                independent = 'NO' if normalization.startswith('graph_reconstructed') else 'YES'
            else:
                primary, selected = 'Flye', args.output_fasta
    if primary == 'NONE':
        # Move stale downstream data out of current result paths; never delete it.
        archive(root, ['assembly/assembly_oriented.fasta', 'assembly/orientation.tsv',
                       'assembly/nanoplasty_comparison.fasta', 'assembly/nanoplasty_comparison.tsv',
                       'assembly_vs_design/summary.tsv', 'assembly_vs_design/differences.tsv',
                       'assembly_vs_design/differences.vcf', 'assembly_vs_design/read_support.tsv',
                       'alignments/reads_to_assembly.bam', 'alignments/reads_to_assembly.bam.bai',
                       'blast', 'repeat_integrity', 'plots/differences.png', 'plots/differences.pdf'])
    state = ('BOTH_ASSEMBLIES' if primary == 'NANOPlasty' and crosscheck != 'NOT_ASSESSED'
             else 'NANOPLASTY_ONLY' if primary == 'NANOPlasty'
             else 'FLYE_ONLY' if primary == 'Flye' else 'FAILED')
    write_json(a.output, dict(sample=a.sample, primary=primary, selected_fasta=selected,
        assembly_status=state, nanoplasty=np, flye=flye, flye_normalization=normalization,
        flye_normalization_message=normalization_message, flye_agrees_with_nanoplasty=crosscheck,
        independent_crosscheck=independent))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('sample', 'design', 'nanoplasty', 'output'):
        p.add_argument('--' + name, required=True)
    p.add_argument('--flye')
    select(p.parse_args())


if __name__ == '__main__':
    main()
