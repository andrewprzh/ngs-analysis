import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy
from scipy.stats import fisher_exact


FILTER = Path(__file__).resolve().parents[1] / 'celltype_filter.py'
sys.path.insert(0, str(FILTER.parent))
from celltype_evidence import fit_unit_fractions


class CelltypeEvidenceTest(unittest.TestCase):
    def test_cli_counts_models_blocks_and_old_repeated_locus(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'sites').write_text('#chrom\tpos\tvariant_id\n1\t1\tv\n1\t2\tsingle\n1\t1\tv\n1\t4\tempty\n')
            (root/'map').write_text('b0\ta\nb1\ta\nb2\tb\nb3\tc\nb4\td\nb5\te\nb6\tf\nu\tg\nb7\th\n')
            (root/'types').write_text('b0\tA\nb1\tA\nb2\tA\nb3\tA\nb4\tB\nb5\tB\nb6\tB\nb7\tC\n')
            (root/'blocks').write_text('a\tL\nb\tR\nc\tR\nd\tL\ne\tR\nf\tR\n')
            (root/'counts').write_text('#vid\tbc\ta\td\nv\tb0\t10\t10\nsingle\tb0\t4\t4\n'
                                       'v\tb1\t10\t10\nv\tb2\t0\t10\nv\tb3\t0\t10\nv\tb4\t0\t20\n'
                                       'v\tb5\t0\t20\nv\tb6\t0\t20\nv\tu\t2\t3\nv\toutside\t1\t5\n')
            subprocess.run([sys.executable, str(FILTER), '--sites', str(root/'sites'), '--barcode_counts',
                            str(root/'counts'), '--cell_types', str(root/'types'), '--barcode_to_cell', str(root/'map'),
                            '--unit_blocks', str(root/'blocks'), '--unit_label', 'bin', '-o', str(root/'out')], check=True)

            def read(name):
                path = root / ('out.celltype_' + name)
                with (gzip.open(path, 'rt') if name.endswith('.gz') else path.open()) as f:
                    return list(csv.DictReader(f, delimiter='\t'))

            ev = {(r['#variant_id'], r['cell_type']): r for r in read('evidence.tsv.gz')}
            self.assertEqual((ev['v', 'A']['covered_units'], ev['v', 'A']['alt_positive_units']), ('3', '1'))
            self.assertEqual(float(ev['v', 'A']['largest_alt_unit_share']), 1)
            self.assertEqual(float(ev['v', 'A']['largest_depth_unit_share']), 0.5)
            self.assertEqual(ev['empty', 'A']['covered_units'], '0')
            self.assertEqual(ev['v', 'C']['depth_umis'], '0')
            sites = {r['#variant_id']: r for r in read('sites.tsv')}
            self.assertEqual([sites['v'][k] for k in ('untyped_alt_umis', 'untyped_depth_umis', 'unmapped_depth_umis',
                                                       'min_comparator_depth', 'pass')], ['2', '3', '5', '0', '1'])
            self.assertEqual((sites['single']['alt_umis'], sites['single']['pass']), ('4', '0'))
            tests = read('tests.tsv')
            expected = [2 * fisher_exact([[20, 20], [0, 60]], alternative='greater')[1], 1.]
            numpy.testing.assert_allclose([float(r['qvalue']) for r in tests], expected)
            model, = read('models.tsv')
            self.assertEqual((model['cell_type'], model['model_status'], model['unit']), ('A', 'estimated', 'bin'))
            self.assertGreater(float(model['rho']), 0)
            self.assertLess(float(model['type_vaf']), 0.5)
            self.assertEqual((int(model['occupied_blocks']), int(model['estimable_omissions'])), (2, 1))
            self.assertEqual((model['block_status'], float(model['min_omit_difference'])), ('insufficient_units', 0))

    def test_singleton_depths_and_unit_replication(self):
        group = numpy.array([True, True, False, False])
        status, rho, p, rest = fit_unit_fractions(numpy.array([1, 0, 0, 0]), numpy.ones(4), group)
        self.assertEqual((status, rho, p, rest), ('dispersion_unidentified', None, 0.5, 0))
        self.assertEqual(fit_unit_fractions(numpy.ones(3), numpy.ones(3), group[1:])[0], 'insufficient_units')
