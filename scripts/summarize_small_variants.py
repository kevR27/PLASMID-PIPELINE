#!/usr/bin/env python3
"""Summarize haploid BCFtools calls without combining circular reference coordinates."""
import argparse
import csv
import gzip
from pathlib import Path

from plasmid_utils import read_table, write_table

VERSIONS = ('design', 'rotated_design')
VARIANT_FIELDS = [
    'sample', 'reference_version', 'chromosome', 'position_1based', 'ref', 'alt',
    'type', 'quality', 'filter', 'genotype', 'depth', 'ref_reads', 'alt_reads',
    'alt_fraction_of_filtered_depth', 'ref_forward', 'ref_reverse',
    'alt_forward', 'alt_reverse', 'near_linear_end',
]
COUNT_FIELDS = ('snv_pass', 'indel_pass', 'other_pass', 'filtered', 'total')
SUMMARY_FIELDS = ['sample', 'read_small_variant_status'] + [
    f'read_{field}_{version}' for version in VERSIONS for field in COUNT_FIELDS
]


def integer(value):
    """Missing VCF annotations are unknown, not zero."""
    return int(value) if value.isdigit() else 'NA'


def allele_depth(format_values, key, index):
    values = format_values.get(key, '.').split(',')
    return integer(values[index]) if len(values) > index else 'NA'


def variant_type(ref, alt):
    if not set(ref + alt) <= set('ACGT'):
        return 'OTHER'
    if len(ref) == len(alt):
        return 'SNV' if len(ref) == 1 else 'MNV'
    if len(ref) == 1 and alt.startswith(ref):
        return 'INS'
    if len(alt) == 1 and ref.startswith(alt):
        return 'DEL'
    # Complex replacements with a net length change are still indels.
    return 'INDEL'


def read_calls(path, sample, version, length):
    opener = gzip.open if str(path).endswith('.gz') else open
    rows = []
    header_seen = False
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#CHROM'):
                if len(line.rstrip('\n').split('\t')) != 10:
                    raise ValueError(f'Expected exactly one VCF sample: {path}')
                header_seen = True
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if not header_seen or len(fields) != 10:
                raise ValueError(f'Invalid single-sample VCF record: {path}')
            chrom, pos, _, ref, alt, qual, filt, _, fmt, values = fields
            if ',' in alt or alt == '.':
                raise ValueError(f'Expected normalized biallelic variant: {path}:{pos}')
            pos = int(pos)
            if pos < 1 or pos + len(ref) - 1 > length:
                raise ValueError(f'Variant outside declared reference: {path}:{pos}')
            data = dict(zip(fmt.split(':'), values.split(':')))
            depth = integer(data.get('DP', '.'))
            ref_dp = allele_depth(data, 'AD', 0)
            alt_dp = allele_depth(data, 'AD', 1)
            fraction = (f'{alt_dp / depth:.4f}'
                        if isinstance(depth, int) and isinstance(alt_dp, int)
                        and 0 <= alt_dp <= depth and depth > 0 else 'NA')
            rows.append(dict(
                sample=sample, reference_version=version, chromosome=chrom,
                position_1based=pos, ref=ref, alt=alt, type=variant_type(ref, alt),
                quality=qual, filter=filt, genotype=data.get('GT', 'NA'),
                depth=depth, ref_reads=ref_dp, alt_reads=alt_dp,
                alt_fraction_of_filtered_depth=fraction,
                ref_forward=allele_depth(data, 'ADF', 0),
                ref_reverse=allele_depth(data, 'ADR', 0),
                alt_forward=allele_depth(data, 'ADF', 1),
                alt_reverse=allele_depth(data, 'ADR', 1),
                near_linear_end='YES' if pos <= 50 or pos + len(ref) - 1 > length - 50 else 'NO',
            ))
    if not header_seen:
        raise ValueError(f'Missing VCF header: {path}')
    return rows


def summarize(sample, rows):
    summary = {'sample': sample}
    n_pass = 0
    for version in VERSIONS:
        subset = [r for r in rows if r['reference_version'] == version]
        passed = [r for r in subset if r['filter'] == 'PASS']
        counts = dict(snv_pass=sum(r['type'] == 'SNV' for r in passed),
                      indel_pass=sum(r['type'] in ('INS', 'DEL', 'INDEL') for r in passed),
                      other_pass=sum(r['type'] in ('MNV', 'OTHER') for r in passed),
                      filtered=len(subset) - len(passed), total=len(subset))
        n_pass += len(passed)
        summary.update({f'read_{field}_{version}': number for field, number in counts.items()})
    summary['read_small_variant_status'] = ('PASS_CANDIDATES' if n_pass else
                                            'ONLY_FILTERED_CANDIDATES' if rows else 'NO_CALLS')
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest='mode', required=True)
    sample = modes.add_parser('sample')
    sample.add_argument('--sample', required=True)
    sample.add_argument('--length', required=True, type=int)
    sample.add_argument('--design-vcf', required=True)
    sample.add_argument('--rotated-vcf', required=True)
    cohort = modes.add_parser('cohort')
    cohort.add_argument('--sample-sheet', required=True)
    cohort.add_argument('--results-folder', required=True, type=Path)
    for mode in (sample, cohort):
        mode.add_argument('--variants', required=True)
        mode.add_argument('--summary', required=True)
    args = parser.parse_args()
    if args.mode == 'sample':
        rows = (read_calls(args.design_vcf, args.sample, 'design', args.length)
                + read_calls(args.rotated_vcf, args.sample, 'rotated_design', args.length))
        summaries = [summarize(args.sample, rows)]
        variant_fields, summary_fields = VARIANT_FIELDS, SUMMARY_FIELDS
    else:
        rows, summaries = [], []
        with open(args.sample_sheet, newline='') as handle:
            samples = list(csv.DictReader(handle))
        for entry in samples:
            folder = args.results_folder / entry['sample'] / 'bcftools'
            sample_rows = read_table(folder / 'small_variants.tsv')
            summary_rows = read_table(folder / 'summary.tsv')
            if len(summary_rows) != 1 or any(r['sample'] != entry['sample']
                                             for r in sample_rows + summary_rows):
                raise ValueError(f'Mismatched sample tables: {folder}')
            metadata = {'barcode': entry['barcode'], 'construct': entry['construct']}
            rows.extend(dict(r, **metadata) for r in sample_rows)
            summaries.extend(dict(r, **metadata) for r in summary_rows)
        variant_fields = ['barcode', 'construct'] + VARIANT_FIELDS
        summary_fields = ['barcode', 'construct'] + SUMMARY_FIELDS
    write_table(args.variants, rows, variant_fields)
    write_table(args.summary, summaries, summary_fields)


if __name__ == '__main__':
    main()
