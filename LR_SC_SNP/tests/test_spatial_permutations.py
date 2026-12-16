import itertools
import os
from importlib.util import find_spec
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy
from scipy.sparse import csr_matrix

if find_spec("esda") is None or find_spec("numba") is None:
    raise unittest.SkipTest("Spatial permutation tests use the splisofind environment")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import spatial_filter as spatial  # also serves the workflow's import of the installed caller

NUMBA_CACHE = tempfile.TemporaryDirectory()
os.environ.setdefault("NUMBA_CACHE_DIR", NUMBA_CACHE.name)
sys.path.insert(0, str(ROOT / "workflows" / "gl261_d1" / "scripts"))
import spatial_permutations as perm


def out_regular_graph(neighbors):
    n, k = neighbors.shape
    graph = csr_matrix((numpy.ones(n * k), neighbors.ravel(), numpy.arange(0, n * k + 1, k)), shape=(n, n))
    return graph, numpy.bincount(neighbors.ravel(), minlength=n)


def ring(n, k=2):
    return numpy.array([[(i - 1) % n, (i + 1) % n] for i in range(n)], dtype=numpy.int32) if k == 2 else None


class ScoreMapTest(unittest.TestCase):
    def setUp(self):
        rng = numpy.random.default_rng(7)
        self.n = 24
        self.neighbors = numpy.array([rng.choice(numpy.delete(numpy.arange(self.n), i), 3, replace=False)
                                      for i in range(self.n)], dtype=numpy.int32)
        self.graph, self.indegree = out_regular_graph(self.neighbors)
        self.depth = rng.integers(1, 5, self.n)
        self.rng = rng

    def score(self, occupied, counts):
        values = numpy.zeros(self.n)
        values[occupied] = counts / self.depth[occupied]
        fast = perm.score_map(values, numpy.asarray(occupied, dtype=numpy.int32), len(occupied),
                              self.neighbors, self.indegree)
        return fast, spatial.moran_scores(values[:, None], self.graph)[0]

    def test_sparse_and_dense_branches_match_the_caller(self):
        # The kernel skips the empty cells only when at most a quarter of them are occupied.
        for count in (3, 6, 7, 20):
            occupied = numpy.sort(self.rng.choice(self.n, count, replace=False))
            fast, reference = self.score(occupied, numpy.ones(count))
            self.assertAlmostEqual(fast, reference, places=12, msg="occupied cells: %d" % count)

    def test_a_constant_map_scores_zero(self):
        fast, reference = self.score(numpy.arange(self.n), self.depth)
        self.assertEqual(fast, 0.0)
        self.assertAlmostEqual(reference, 0.0, places=12)

    def test_a_single_covered_cell_still_matches_the_caller(self):
        fast, reference = self.score(numpy.array([3]), self.depth[[3]])
        self.assertAlmostEqual(fast, reference, places=12)


class DrawMapsTest(unittest.TestCase):
    def setUp(self):
        self.depth = numpy.array([2, 1, 1, 2, 1, 1, 1, 1], dtype=numpy.int64)
        self.alt = numpy.array([2, 1, 0, 0, 0, 0, 0, 0], dtype=numpy.int64)
        self.neighbors = ring(len(self.depth))
        self.graph, self.indegree = out_regular_graph(self.neighbors)
        self.observed = spatial.moran_scores((self.alt / self.depth)[:, None], self.graph)[0]

    def draw(self, alt, budget, stop, seed=3):
        total = int(alt.sum())
        minor = min(total, int(self.depth.sum()) - total)
        observed = spatial.moran_scores((alt / self.depth)[:, None], self.graph)[0]
        return perm.draw_maps(self.depth, minor, self.neighbors, self.indegree, observed, budget, stop,
                              numpy.random.default_rng(seed))

    def exact_tail(self):
        slots = numpy.repeat(numpy.arange(len(self.depth)), self.depth)
        maps = numpy.array([numpy.bincount(subset, minlength=len(self.depth))
                            for subset in itertools.combinations(slots, int(self.alt.sum()))])
        return numpy.mean(spatial.moran_scores((maps / self.depth).T, self.graph) >= self.observed - 1e-12)

    def test_sampled_tail_matches_enumeration(self):
        budget = 40000
        draws, extreme = self.draw(self.alt, budget, budget + 1)
        exact = self.exact_tail()
        self.assertEqual(draws, budget)
        self.assertLess(abs(extreme / budget - exact), 5 * numpy.sqrt(exact * (1 - exact) / budget) + 0.001)

    def test_the_minor_allele_gives_the_same_test(self):
        # Moran's I of a map equals that of its complement, so the rarer allele can be reallocated instead.
        budget = 5000
        self.assertEqual(self.draw(self.alt, budget, budget + 1), self.draw(self.depth - self.alt, budget, budget + 1))

    def test_early_stop_returns_at_the_exceedance_count(self):
        budget = 40000
        full, exceedances = self.draw(self.alt, budget, budget + 1)
        draws, extreme = self.draw(self.alt, budget, 25)
        self.assertEqual(extreme, 25)
        self.assertLess(draws, full)
        self.assertEqual(self.draw(self.alt, budget, 25), (draws, extreme))  # same seed, same result
        self.assertGreater(exceedances, extreme)

    def test_a_budget_below_the_stop_count_runs_to_the_end(self):
        self.assertEqual(self.draw(self.alt, 100, 1000)[0], 100)


class FutilityCountTest(unittest.TestCase):
    def test_matches_the_section_wide_run(self):
        self.assertEqual(perm.futility_count(9999, 0.05, 8020, 162038), 25)

    def test_a_stopped_site_can_never_be_rejected(self):
        budget, fdr = 9999, 0.05
        for eligible, candidates in ((162038, 8020), (1000, 1000), (1000, 7), (50, 1)):
            stop = perm.futility_count(budget, fdr, candidates, eligible)
            # Best case for the stopped site: every other candidate is as significant as the budget allows,
            # so the stopped site takes the highest rank a candidate can have.
            pvalues = numpy.full(eligible, 1.0)
            pvalues[:candidates - 1] = 1 / (budget + 1)
            pvalues[candidates - 1] = (1 + stop) / (budget + 1)
            rejected = spatial.benjamini_hochberg(pvalues) < fdr
            self.assertFalse(rejected[candidates - 1], "eligible %d, candidates %d" % (eligible, candidates))


class WriteOutputTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.dest = Path(temp.name)
        self.ids = numpy.array(["clustered", "flat", "stopped", "screened_out", "broken", "shallow"])
        n = len(self.ids)
        self.eligible = numpy.arange(5)
        self.checked = numpy.array([0, 1, 2])
        failed = numpy.zeros(n, dtype=bool)
        failed[4] = True
        stats = numpy.full((n, 6), numpy.nan)
        stats[self.eligible] = [[0.9, 8.0, 1e-9, 12.0, 30.0, 1e-8], [0.0, 0.1, 0.4, 11.0, 25.0, 0.5],
                               [0.3, 3.0, 1e-4, 13.0, 28.0, 1e-3], [0.0, 0.2, 0.3, 10.0, 20.0, 0.4],
                               [numpy.nan] * 6]
        self.archive = {"ids": self.ids, "eligible": self.eligible, "checked": self.checked, "failed": failed,
                        "stats": stats, "covered": numpy.array([80, 70, 60, 50, 40, 10]),
                        "alt_cells": numpy.array([40, 1, 20, 2, 0, 0])}
        # Five eligible sites, three of them permuted: a stopped site needs 300 exceedances to be hopeless.
        self.stop = perm.futility_count(perm.BUDGET, perm.FDR, len(self.checked), len(self.eligible))
        self.assertEqual(self.stop, 300)
        patcher = patch.multiple(perm, DEST=self.dest, STOP_COUNT=self.stop)
        patcher.start()
        self.addCleanup(patcher.stop)

    def results(self, rows):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.execute("CREATE TABLE results (site INTEGER PRIMARY KEY, draws INTEGER, extreme INTEGER)")
        db.executemany("INSERT INTO results VALUES (?,?,?)", rows)
        return db

    def write(self, rows):
        perm.write_output(self.archive, self.results(rows))
        with (self.dest / "bin8.spatial_sites.tsv").open() as result:
            head = result.readline().lstrip("#").rstrip("\n").split("\t")
            return {r[0]: dict(zip(head, r)) for r in (line.rstrip("\n").split("\t") for line in result)}

    def test_status_pvalues_and_discoveries(self):
        rows = self.write([(0, perm.BUDGET, 0), (1, perm.BUDGET, perm.BUDGET), (2, 700, self.stop)])
        self.assertEqual([rows[v]["status"] for v in self.ids],
                         ["tested", "tested", "stopped_futility", "screened_out", "failed", "ineligible"])
        self.assertEqual(rows["clustered"]["perm_pvalue"], "%.17g" % (1 / (perm.BUDGET + 1)))
        self.assertEqual([rows[v]["pass"] for v in self.ids], ["1", "0", "0", "0", "0", "0"])
        # BH over all five eligible sites, with p = 1 for the ones that were not permuted to the end.
        self.assertAlmostEqual(float(rows["clustered"]["final_qvalue"]), 5 * 1 / (perm.BUDGET + 1))
        self.assertEqual(rows["stopped"]["p_used_for_BH"], "1")
        self.assertEqual((rows["stopped"]["permutations_done"], rows["stopped"]["extreme_draws"]),
                         ("700", str(self.stop)))
        self.assertEqual(rows["stopped"]["perm_lower_bound"], "%.17g" % ((1 + self.stop) / (perm.BUDGET + 1)))
        self.assertEqual((rows["shallow"]["final_qvalue"], rows["shallow"]["perm_lower_bound"]), ("NA", "NA"))
        self.assertEqual(rows["clustered"]["edge_length_p95"], "12")

    def test_a_site_stopped_too_early_is_refused(self):
        with self.assertRaises(RuntimeError):
            self.write([(0, perm.BUDGET, 0), (1, perm.BUDGET, 1), (2, 700, self.stop - 1)])

    def test_missing_candidates_are_refused(self):
        with self.assertRaises(RuntimeError):
            self.write([(0, perm.BUDGET, 0), (1, perm.BUDGET, 1)])

    def test_stopping_that_could_have_changed_a_discovery_is_refused(self):
        # The guard in the finalizer: with a stop count this small the site could still have passed.
        with patch.object(perm, "STOP_COUNT", 1):
            with self.assertRaises(AssertionError):
                self.write([(0, perm.BUDGET, 0), (1, perm.BUDGET, 1), (2, 700, 1)])


if __name__ == "__main__":
    unittest.main()
