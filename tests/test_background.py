"""Multiple testing correction of the significance search."""

import unittest
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np

from hogprof.background import Calibration, LevelBackground, _thresholds, fdr_bh
from hogprof.profiler import Profiler

NPERM = 10
ALPHA = 0.05

# 1000 null pairs: p is 0.001 at J=1.0, 0.016 at J=0.5,
# 0.031 at J=0.3 and 0.051 at J=0.2, the threshold of ALPHA is J=0.3
NULL_COUNTS = [900, 50, 20, 10, 5, 5, 4, 3, 2, 1, 0]


def bh_reference(p, num_tests):
    """Benjamini-Hochberg by its definition, padded with p=1 for untested HOGs"""
    n = len(p)
    p = np.concatenate([p, np.ones(num_tests - n)])
    order = np.argsort(p, kind="stable")
    q = np.empty(num_tests)
    for i, rank in enumerate(np.argsort(order) + 1):
        q[i] = min(1.0, min(p[order[j - 1]] * num_tests / j for j in range(rank, num_tests + 1)))
    return q[:n]


class FdrBhTest(unittest.TestCase):
    def test_known_values(self):
        q = fdr_bh(np.array([0.01, 0.04, 0.03, 0.005]), num_tests=4)
        np.testing.assert_allclose([0.02, 0.04, 0.04, 0.02], q)

    def test_matches_definition(self):
        rng = np.random.default_rng(0)
        # discrete p-values, with ties like the empirical ones
        p = rng.integers(1, 200, size=60) / 1000
        np.testing.assert_allclose(bh_reference(p, 60), fdr_bh(p, 60))
        np.testing.assert_allclose(bh_reference(p, 500)[:60], fdr_bh(p, 500))

    def test_untested_above_alpha_do_not_change_decisions(self):
        # Only the p-values passing alpha are given, as in the search
        rng = np.random.default_rng(1)
        p = np.concatenate([rng.random(30) * ALPHA / 10, ALPHA + rng.random(170) * (1 - ALPHA)])
        full = fdr_bh(p, len(p))[:30]
        passed = fdr_bh(p[:30], len(p))
        significant = full <= ALPHA
        self.assertTrue(significant.any())
        np.testing.assert_array_equal(significant, passed <= ALPHA)
        np.testing.assert_allclose(full[significant], passed[significant])

    def test_too_many_p_values(self):
        with self.assertRaises(ValueError):
            fdr_bh(np.array([0.1, 0.2]), num_tests=1)


class SignificantSearchTest(unittest.TestCase):
    def profiler(self, jaccards):
        """Profiler at one level "L": the query is key 0, candidates have `jaccards`"""
        level_keys = np.arange(len(jaccards) + 1)
        all_jaccards = np.concatenate([[1.0], jaccards])

        profiler = Profiler.__new__(Profiler)
        profiler.slice_subhogs = True
        profiler.calibration = Calibration(
            num_permutations=NPERM, sample_size=100, seed=0, alphas=[ALPHA],
            levels={"L": LevelBackground(num_hogs=len(level_keys), num_sampled=46,
                                         null_counts=NULL_COUNTS,
                                         thresholds=_thresholds(np.array(NULL_COUNTS), [ALPHA], NPERM))},
        )
        profiler._resolve_hog = Mock(return_value=SimpleNamespace(hog_key=0, level="L"))
        profiler.hog_index = Mock()
        profiler.hog_index.keys_at_level.return_value = level_keys
        profiler.hog_index.get_hog_by_key.side_effect = lambda key: SimpleNamespace(
            hog_id=f"HOG:{key}", level="L")
        profiler.hashes = Mock()
        profiler.hashes.batch_jaccard.side_effect = lambda query, keys: all_jaccards[keys]
        return profiler

    def test_uncorrected_search_is_unchanged(self):
        jaccards = np.array([1.0, 1.0, 0.9, 0.5, 0.5, 0.5, 0.3, 0.3, 0.3, 0.3] + [0.0] * 40)
        hits = self.profiler(jaccards).query_hog_significant("HOG:0", alpha=ALPHA).hits
        self.assertEqual(10, hits.height)
        self.assertEqual(["query_hog_id", "hit_hog_id", "hit_level", "jaccard", "p_value"], hits.columns)

    def test_fdr_bh(self):
        jaccards = np.array([1.0, 1.0, 0.9, 0.5, 0.5, 0.5, 0.3, 0.3, 0.3, 0.3] + [0.0] * 40)
        profiler = self.profiler(jaccards)
        hits = profiler.query_hog_significant("HOG:0", alpha=ALPHA, correction="fdr_bh").hits

        # q-values over all 50 candidates of the level, not only the passing ones
        p = profiler.calibration.p_values("L", jaccards)
        q = fdr_bh(p, len(jaccards))
        self.assertEqual(int((q <= ALPHA).sum()), hits.height)
        self.assertEqual(3, hits.height)
        np.testing.assert_allclose(np.sort(q[q <= ALPHA]), hits["q_value"].to_numpy())
        self.assertTrue((hits["q_value"] >= hits["p_value"]).all())

    def test_fdr_bh_before_max_candidates(self):
        # 5 tied hits pass together (q = 0.016 * 10 / 5); a list cut to
        # 2 hits before the correction would give q = 0.08 and no hit
        jaccards = np.array([0.5] * 5 + [0.0] * 5)
        hits = self.profiler(jaccards).query_hog_significant(
            "HOG:0", alpha=ALPHA, max_candidates=2, correction="fdr_bh").hits
        self.assertEqual(2, hits.height)
        np.testing.assert_allclose([0.016 * 10 / 5] * 2, hits["q_value"].to_numpy(), rtol=0.01)

    def test_unreachable_level(self):
        profiler = self.profiler(np.array([1.0, 0.0]))
        profiler.calibration.levels["L"].thresholds[repr(ALPHA)] = None
        hits = profiler.query_hog_significant("HOG:0", alpha=ALPHA, correction="fdr_bh").hits
        self.assertEqual(0, hits.height)
        self.assertIn("q_value", hits.columns)

    def test_unknown_correction(self):
        with self.assertRaises(ValueError):
            self.profiler(np.array([1.0])).query_hog_significant("HOG:0", correction="bonferroni")


if __name__ == "__main__":
    unittest.main()
