import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from scipy.stats import fisher_exact


FILTER = Path(__file__).resolve().parents[1] / 'region_filter.py'


class RegionalFamiliesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root/'sites').write_text('#chrom\tpos\tvariant_id\n1\t1\tflip\n1\t2\tnull\n1\t3\tnone\n')
        (self.root/'regions').write_text('al\tLeft\nar\tRight\nbl\tLeft\nbr\tRight\n')
        (self.root/'types').write_text('al\tA\nar\tA\nbl\tB\nbr\tB\n')
        (self.root/'counts').write_text('#v\tb\ta\td\nflip\tal\t8\t10\nflip\tar\t0\t10\n'
                                        'flip\tbl\t0\t10\nflip\tbr\t8\t10\n'
                                        'null\tal\t0\t1\nnull\tar\t0\t1\nnull\tbl\t0\t1\nnull\tbr\t0\t1\n')

    def run_filter(self, *args):
        subprocess.run([sys.executable, str(FILTER), '--sites', str(self.root/'sites'), '--barcode_counts',
                        str(self.root/'counts'), '--barcode_regions', str(self.root/'regions'), '-o',
                        str(self.root/'out'), *args], check=True)

    def rows(self, suffix):
        with (self.root/('out.' + suffix + '.tsv')).open() as f:
            return list(csv.DictReader(f, delimiter='\t'))

    def test_within_type_discovery_without_all_cell_hit(self):
        self.run_filter('--cell_types', str(self.root/'types'))
        rows = self.rows('region_tests')
        self.assertEqual(sum(r['family'] == 'all_cells' for r in rows), 4)
        self.assertEqual(sum(r['family'] == 'within_type' for r in rows), 8)
        row = next(r for r in rows if (r['#variant_id'], r['cells'], r['region']) == ('flip', 'A', 'Left'))
        p = fisher_exact([[8, 2], [0, 10]], alternative='greater')[1]
        self.assertAlmostEqual(float(row['pvalue']), p)
        self.assertAlmostEqual(float(row['qvalue']), 8 * p / 2)
        self.assertEqual(self.rows('region_sites')[0]['pass'], '0')
        hit = self.rows('region_type_sites')[0]
        self.assertEqual(set(hit['significant_type_regions'].split(',')), {'A:Left', 'B:Right'})
        self.assertEqual(hit['pass'], '1')

    def test_eligibility_and_requested_types_change_the_family(self):
        self.run_filter('--cell_types', str(self.root/'types'), '--types', 'A', '--min_depth', '2')
        tests = self.rows('region_tests')
        self.assertEqual(len(tests), 6)  # all-cell null still has two UMIs per region
        children = [r for r in tests if r['family'] == 'within_type']
        self.assertEqual(len(children), 2)
        self.assertAlmostEqual(float(children[0]['qvalue']), 2 * float(children[0]['pvalue']))
        self.run_filter()
        self.assertTrue(all(r['family'] == 'all_cells' for r in self.rows('region_tests')))
        self.assertTrue(all(r['qvalue'] == '.' for r in self.rows('region_type_sites')))
