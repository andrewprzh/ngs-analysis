import csv
import itertools
from importlib.util import find_spec
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy
from scipy.sparse import csr_matrix

if find_spec("esda") is None:
    raise unittest.SkipTest("Spatial filter tests use the splisofind environment")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import spatial_filter as spatial


class ConditionalMoranTest(unittest.TestCase):
    def test_against_enumeration_of_molecule_labels(self):
        depth = numpy.array([1, 2, 3, 4])
        alt = numpy.array([1, 1, 0, 0])
        graph = csr_matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]])

        def score(counts):
            fractions = counts / depth
            centered = fractions - fractions.mean()
            return centered @ graph.toarray() @ centered / (centered @ centered)

        slots = numpy.repeat(numpy.arange(4), depth)
        tail = []
        for pair in itertools.combinations(slots, 2):
            counts = numpy.bincount(pair, minlength=4)
            tail.append(score(counts) >= score(alt) - 1e-12)
        sampled = spatial.depth_permutation_pvalue(alt, depth, graph, 20000, numpy.random.default_rng(42))
        self.assertAlmostEqual(sampled, numpy.mean(tail), delta=0.01)

    def test_constant_permutations_have_a_defined_score(self):
        graph = csr_matrix([[0, 1], [1, 0]])
        fractions = numpy.array([[1 / 3, 0.0], [1 / 3, 1.0]])
        numpy.testing.assert_allclose(spatial.moran_scores(fractions, graph), [0, -1])


class SpatialFilterTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.ids = ['focus', 'uniform', 'dispersed', 'shallow', 'bad_coord']
        self.sites('sites', self.ids)
        (self.work / 'coords').write_text(''.join(f'c{i}\t{i}\t0\n' for i in range(40)) + 'bad\tnan\t0\n')
        (self.work / 'map').write_text(''.join(f'b{i}\tc{i}\n' for i in range(40))
                                       + 'extra\tc0\noff\toff_tissue\nbad\tbad\n')
        lines = ['#variant_id\tbarcode\talt\tdepth\n']
        for variant in self.ids:
            for i in range(40):
                depth = 1 if variant != 'shallow' or i < 4 else 0
                alt = int(variant == 'focus' and i < 4 or variant == 'dispersed' and i % 2 == 0)
                lines.append(f'{variant}\tb{i}\t{alt}\t{depth}\n')
            lines.append(f'{variant}\toff\t1000\t1000\n')
            if variant == 'focus':
                lines.append('focus\textra\t3\t3\n')
            if variant == 'bad_coord':
                lines.append('bad_coord\tbad\t0\t3\n')
        (self.work / 'counts').write_text(''.join(lines))

    def sites(self, name, ids):
        (self.work / name).write_text('#chrom\tpos\tvariant_id\n' + ''.join(f'1\t1\t{v}\n' for v in ids))

    def run_filter(self, *options, threads=1, coords='coords', coord_flag='--cell_coords'):
        argv = ['spatial_filter.py', '--sites', str(self.work / 'sites'), '--barcode_counts', str(self.work / 'counts'),
                '--barcode_to_cell', str(self.work / 'map'), coord_flag, str(self.work / coords),
                '--mincells', '10', '--k', '2', '--check_perm', '999', '-t', str(threads),
                '-o', str(self.work / 'calls'), *options]
        with patch.object(sys, 'argv', argv), patch.object(spatial, 'CHUNK_LINES', 13):
            spatial.main()
        with (self.work / 'calls.spatial_sites.tsv').open() as result:
            return {r['#variant_id']: r for r in csv.DictReader(result, delimiter='\t')}

    def test_full_family_mask_status_and_chunk_boundaries(self):
        rows = self.run_filter()
        self.assertEqual([rows[v]['status'] for v in self.ids],
                         ['tested', 'screened_out', 'screened_out', 'ineligible', 'failed'])
        focus = rows['focus']
        self.assertEqual((focus['covered_cells'], focus['cells_alt_fraction_gt_0.5'], focus['pass']), ('40', '4', '1'))
        self.assertAlmostEqual(float(focus['final_qvalue']), 4 * float(focus['perm_pvalue']))
        self.assertEqual(float(focus['edge_length_max']), 2)
        for v in ['uniform', 'dispersed', 'bad_coord']:
            self.assertEqual((rows[v]['perm_pvalue'], rows[v]['final_qvalue'], rows[v]['pass']), ('NA', '1', '0'))
        self.assertEqual((rows['shallow']['covered_cells'], rows['shallow']['final_qvalue']), ('4', 'NA'))

        self.sites('restricted', ['focus'])
        subset = self.run_filter('--restrict_to', str(self.work / 'restricted'), threads=2)
        self.assertEqual(list(subset), ['focus'])
        self.assertEqual(subset['focus']['perm_pvalue'], focus['perm_pvalue'])
        self.assertEqual(subset['focus']['final_qvalue'], focus['perm_pvalue'])

    def test_barcodes_without_coordinates_are_excluded_even_in_a_mapped_cell(self):
        (self.work / 'bincoords').write_text(''.join(f'b{i}\t{i}\t0\n' for i in range(40)))
        with (self.work / 'counts').open('w') as f:
            f.write('#variant_id\tbarcode\talt\tdepth\nfocus\tb0\t0\t1\nfocus\textra\t20\t20\n')
        row = self.run_filter(coord_flag='--barcode_coords', coords='bincoords')['focus']
        self.assertEqual((row['covered_cells'], row['cells_alt_fraction_gt_0.5']), ('1', '0'))

    def test_empty_inputs(self):
        (self.work / 'coords').write_text('#cell\tx\ty\n')
        self.assertTrue(all(r['status'] == 'ineligible' for r in self.run_filter().values()))
        (self.work / 'counts').write_text('#variant_id\tbarcode\talt\tdepth\n')
        self.assertTrue(all(r['status'] == 'ineligible' for r in self.run_filter().values()))
        self.sites('sites', [])
        self.assertEqual(self.run_filter(), {})
