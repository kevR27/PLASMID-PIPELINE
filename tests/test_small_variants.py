"""Regression tests for the per-sample and cohort read-based variant reports."""
import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'scripts' / 'summarize_small_variants.py'
HEADER = ('##fileformat=VCFv4.2\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n')


def run(*args):
    subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], check=True)


def tsv(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


class SmallVariantTests(unittest.TestCase):
    def test_sample_and_cohort(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            design, rotated = root / 'design.vcf.gz', root / 'rotated.vcf.gz'
            with gzip.open(design, 'wt') as handle:
                handle.write(HEADER +
                             'p\t10\t.\tA\tG\t100\tPASS\t.\tGT:DP:AD:ADF:ADR\t1:100:2,90:1,40:1,50\n'
                             'p\t140\t.\tA\tAT\t15\tLowQualDepth\t.\tGT:DP:AD\t1:8:1,7\n')
            with gzip.open(rotated, 'wt') as handle:
                handle.write(HEADER +
                             'design_rotated\t200\t.\tCT\tC\t50\tPASS\t.\tGT:AD\t1:2,80\n')
            folder = root / 'results' / 's1' / 'bcftools'
            run('sample', '--sample', 's1', '--length', '500',
                '--design-vcf', design, '--rotated-vcf', rotated,
                '--variants', folder / 'small_variants.tsv', '--summary', folder / 'summary.tsv')
            variants = tsv(folder / 'small_variants.tsv')
            self.assertEqual(len(variants), 3)
            self.assertEqual(variants[0]['alt_fraction_of_filtered_depth'], '0.9000')
            self.assertEqual(variants[0]['near_linear_end'], 'YES')
            self.assertEqual(variants[0]['alt_reverse'], '50')
            self.assertEqual(variants[2]['alt_fraction_of_filtered_depth'], 'NA')
            self.assertEqual(variants[2]['type'], 'DEL')
            row = tsv(folder / 'summary.tsv')[0]
            self.assertEqual(row['read_snv_pass_design'], '1')
            self.assertEqual(row['read_filtered_design'], '1')
            self.assertEqual(row['read_indel_pass_rotated_design'], '1')
            self.assertEqual(row['read_small_variant_status'], 'PASS_CANDIDATES')
            for path in (design, rotated):
                with gzip.open(path, 'wt') as handle:
                    handle.write(HEADER)
            second = root / 'results' / 's2' / 'bcftools'
            run('sample', '--sample', 's2', '--length', '500',
                '--design-vcf', design, '--rotated-vcf', rotated,
                '--variants', second / 'small_variants.tsv', '--summary', second / 'summary.tsv')
            self.assertEqual(tsv(second / 'summary.tsv')[0]['read_small_variant_status'], 'NO_CALLS')
            sheet = root / 'samples.csv'
            sheet.write_text('barcode,sample,construct\nbarcode01,s1,test\nbarcode02,s2,test\n')
            run('cohort', '--sample-sheet', sheet, '--results-folder', root / 'results',
                '--variants', root / 'all.tsv', '--summary', root / 'counts.tsv')
            self.assertEqual(len(tsv(root / 'all.tsv')), 3)
            self.assertEqual(len(tsv(root / 'counts.tsv')), 2)
            self.assertEqual(tsv(root / 'counts.tsv')[1]['barcode'], 'barcode02')


if __name__ == '__main__':
    unittest.main()
