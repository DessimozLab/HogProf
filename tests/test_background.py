"""Per-level calibration and the multiple testing correction of the significance search."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import polars as pl
from datasketch import WeightedMinHashGenerator

from hogprof.artifacts import CALIBRATION, HASHSTORE, MAPPING
from hogprof.background import Calibration, calibrate, fdr_bh
from hogprof.manifest import IndexManifest
from hogprof.metadata import HogEntryIndex
from hogprof.profiler import Profiler, run_search

NPERM = 64
DATASET = "NoFilterNoMask"
NCOLS = 60
ALPHA = 0.05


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
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.dir = Path(directory.name)

        # Two levels of binary profiles over NCOLS columns, each with its own
        # background density, so their null distributions differ. At each
        # level, the query has 3 identical copies (strong hits), 8 noisy
        # copies (weak hits) and unrelated random profiles; every HOG is
        # its own family
        rng = np.random.default_rng(3)
        profiles, rows = [], []
        for level, density, num_random in (("Aves", 0.5, 200), ("Passeriformes", 0.3, 120)):
            query = rng.random(NCOLS) < density
            level_profiles = (
                [("query", query)]
                + [(f"copy{i}", query.copy()) for i in range(3)]
                + [(f"noisy{i}", query ^ (rng.random(NCOLS) < f))
                   for i, f in enumerate(np.linspace(0.05, 0.4, 8))]
                + [(f"random{i}", rng.random(NCOLS) < density) for i in range(num_random)]
            )
            for name, profile in level_profiles:
                hog_id = f"HOG:{level}_{name}"
                rows.append({"hog_key": len(rows), "fam_id": hog_id, "hog_id": hog_id,
                             "level": level, "source": "test"})
                profiles.append(np.where(profile.any(), profile, query))

        # Store like the saver: int32, raveled (k, t) pairs, keys = row numbers
        wmg = WeightedMinHashGenerator(NCOLS, sample_size=NPERM, seed=1)
        with h5py.File(self.dir / HASHSTORE, "w") as h5:
            ds = h5.create_dataset(DATASET, (len(rows), 2 * NPERM), dtype="int32")
            for key, profile in enumerate(profiles):
                ds[key, :] = wmg.minhash(profile.astype(float)).hashvalues.ravel()
        pl.DataFrame(rows, schema=HogEntryIndex.SCHEMA).write_csv(self.dir / MAPPING)
        IndexManifest(num_permutations=NPERM, hash_seed=1, hashes_dataset=DATASET,
                      slice_subhogs=True, num_hogs=len(rows)).write(self.dir)

        # sample every HOG of a level, as with a small level of a real index
        self.calibration = calibrate(self.dir, alphas=[ALPHA], sample_size=500, seed=0)
        self.profiler = Profiler.from_index_dir(self.dir)
        self.addCleanup(self.profiler.close)

    def brute_force(self, level):
        """q-values of all HOGs of `level` against its query, by the definition"""
        query = self.profiler.hog_index.get_hog_by_hog_id(f"HOG:{level}_query")[0]
        keys = self.profiler.hog_index.keys_at_level(level)
        keys = keys[keys != query.hog_key]
        jaccards = self.profiler.hashes.batch_jaccard(query.hog_key, keys)
        p = self.calibration.p_values(level, jaccards)
        q = bh_reference(p, len(keys))
        hit_ids = [self.profiler.hog_index.get_hog_by_key(int(k)).hog_id for k in keys]
        return dict(zip(hit_ids, p)), dict(zip(hit_ids, q))

    def search(self, level, **kwargs):
        return self.profiler.query_hog_significant(f"HOG:{level}_query", level=level,
                                                   alpha=ALPHA, **kwargs).hits

    def test_calibration_is_per_level(self):
        self.assertEqual({"Aves", "Passeriformes"}, set(self.calibration.levels))
        self.assertEqual(212, self.calibration.levels["Aves"].num_hogs)
        self.assertEqual(132, self.calibration.levels["Passeriformes"].num_hogs)
        # one-family-per-HOG levels: all pairs within the level are null pairs
        self.assertEqual(212 * 211 // 2, self.calibration.levels["Aves"].num_pairs)
        self.assertEqual(Calibration.read(self.dir / CALIBRATION), self.calibration)

        # different backgrounds give different p-values for the same Jaccard
        j = np.array([0.5])
        self.assertNotEqual(self.calibration.p_values("Aves", j)[0],
                            self.calibration.p_values("Passeriformes", j)[0])

    def test_fdr_bh_is_the_default(self):
        for level in ("Aves", "Passeriformes"):
            with self.subTest(level=level):
                hits = self.search(level)
                p, q = self.brute_force(level)
                expected = {h for h, value in q.items() if value <= ALPHA}

                self.assertEqual(["query_hog_id", "hit_hog_id", "hit_level", "jaccard",
                                  "p_value", "q_value"], hits.columns)
                # the copies are always significant
                self.assertTrue({f"HOG:{level}_copy{i}" for i in range(3)} <= expected)
                self.assertEqual(expected, set(hits["hit_hog_id"]))
                self.assertTrue((hits["hit_level"] == level).all())
                for row in hits.iter_rows(named=True):
                    self.assertAlmostEqual(p[row["hit_hog_id"]], row["p_value"])
                    self.assertAlmostEqual(q[row["hit_hog_id"]], row["q_value"])

    def test_correction_removes_weak_hits(self):
        uncorrected = self.search("Aves", correction="none")
        corrected = self.search("Aves")
        self.assertEqual(["query_hog_id", "hit_hog_id", "hit_level", "jaccard", "p_value"],
                         uncorrected.columns)
        self.assertLess(corrected.height, uncorrected.height)
        self.assertTrue(set(corrected["hit_hog_id"]) <= set(uncorrected["hit_hog_id"]))
        self.assertTrue((uncorrected["p_value"] <= ALPHA).all())
        self.assertTrue((corrected["q_value"] >= corrected["p_value"]).all())

    def test_max_candidates_after_correction(self):
        full = self.search("Aves")
        capped = self.search("Aves", max_candidates=2)
        self.assertGreater(full.height, 2)
        self.assertEqual(full.head(2)["jaccard"].to_list(), capped["jaccard"].to_list())
        self.assertTrue(set(capped["hit_hog_id"]) <= set(full["hit_hog_id"]))

    def test_run_search(self):
        hits = run_search(self.dir, "HOG:Aves_query", level="Aves", threshold=ALPHA)
        self.assertIn("q_value", hits.columns)
        hits = run_search(self.dir, "HOG:Aves_query", level="Aves", threshold=ALPHA,
                          correction="none")
        self.assertNotIn("q_value", hits.columns)

    def test_unknown_correction(self):
        with self.assertRaisesRegex(ValueError, "bonferroni"):
            self.search("Aves", correction="bonferroni")


if __name__ == "__main__":
    unittest.main()
