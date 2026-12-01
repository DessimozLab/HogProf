import logging
import os
import pickle
import random
from collections.abc import Iterable
from pathlib import Path

import numpy as np

from hogprof import artifacts, hashstore
from hogprof.background import Calibration, fdr_bh
from hogprof.hashstore import HashStore
from hogprof.manifest import IndexManifest
from hogprof.metadata import HogEntry, HogEntryIndex, HogQueryHit, HogQueryResult
from hogprof.presets import CORRECTIONS
from hogprof.utils import hashutils

np.random.seed(0)
random.seed(0)
logger = logging.getLogger(__name__)


class Profiler:
    """
    A profiler object allows the user to query the LSH with HOGs and get a list of result HOGs back
    """
    def __init__(self,
                 index_dir: Path,
                 nsamples: int,
                 slice_subhogs: bool,
                 hash_seed=hashutils.HASH_SEED,
                 hashes_dataset=None):
        """
        The Profiler class initializes a profiler object for querying the
        LSH with HOGs and returning a list of result HOGs.

        Prefer `Profiler.from_index_dir`, which reads these parameters
        from the index manifest.

        nsamples (int, optional): Number of permutations of the index. Defaults to 256.
        slicesubhogs (bool): Whether the index has subHOG profiles.
        hash_seed (int): Seed of the hash generator used to build the index.
        hashes_dataset (str, optional): Dataset name in `hashes_h5`; the first one if None.
        """
        self._forest_path = os.path.join(index_dir, artifacts.FOREST)
        self._forest = None

        hashes_h5 = os.path.join(index_dir, artifacts.HASHSTORE)
        self.hashes = HashStore(hashes_h5, num_permutations=nsamples,
                                dataset=hashes_dataset, seed=hash_seed)
        self.slice_subhogs = slice_subhogs

        mapping_path = os.path.join(index_dir, artifacts.MAPPING)
        self.hog_index = HogEntryIndex(Path(mapping_path))

        calibration_path = os.path.join(index_dir, artifacts.CALIBRATION)
        if os.path.exists(calibration_path):
            self.calibration = Calibration.read(Path(calibration_path))

        logger.debug("Hashes: %s, dataset %s", self.hashes.path, self.hashes.dataset_name)
        self.nsamples = nsamples

        logger.debug('Profiler init over')

    @property
    def forest(self):
        """
        The LSH forest of the index, loaded on first access.
        It's too large to be loaded upfront, and not used
        with --level anyway
        """
        if self._forest is None:
            logger.debug('Loading LSH forest')
            with open(self._forest_path, 'rb') as lshpickle:
                self._forest = pickle.load(lshpickle)
        return self._forest

    @classmethod
    def from_index_dir(cls, index_dir) -> "Profiler":
        """Open an index built by `hogprof build`, configured from its manifest"""
        index_dir = Path(index_dir)
        manifest = IndexManifest.read(index_dir)
        return cls(index_dir,
                   nsamples=manifest.num_permutations,
                   slice_subhogs=manifest.slice_subhogs,
                   hash_seed=manifest.hash_seed,
                   hashes_dataset=manifest.hashes_dataset)

    def close(self) -> None:
        self.hashes.close()

    def __enter__(self) -> "Profiler":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def get_subhogs_of_fam(self, fam_id: int) -> Iterable[int]:
        """
        Returns what sub HOG ID (row numbers in the fam2orthoxml.csv)
        belong to the family of given ID (`fam` column == fam_id)
        """
        if not isinstance(fam_id, str):
            raise TypeError("fam_id must be a string")

        if not self.slice_subhogs:
            raise ValueError("SubHOGs only supported with --slicesubhogs")

        fam_dict = (
            self.id2famsubhog_df.groupby("fam")
            .apply(lambda x: x.index.tolist())
            .to_dict()
        )
        return fam_dict[fam_id]


    def _get_hog_of_level(self, hog_entries: list[HogEntry], level: str) -> HogEntry:
        for h in hog_entries:
            if h.level == level:
                return h

        raise ValueError(f"Cannot find the HOG at level {level}")

    def _resolve_hog(self, hog_name: str, level: str | None) -> HogEntry:
        """
        Returns the indexed HOG named `hog_name`.
        If the HOG of that name exists at multiple levels,
        returns the one of level=`level`
        """
        if not isinstance(hog_name, str) or not hog_name.startswith('HOG:'):
            raise TypeError("`hog_name` must be a string of format 'HOG:{number}'")

        hogs = self.hog_index.get_hog_by_hog_id(hog_name)
        if len(hogs) == 0:
            raise ValueError(f"Unknown HOG identifier: {hog_name!r}")

        if len(hogs) > 1:
            if not level:
                levels = [h.level for h in hogs]
                raise ValueError(f"{hog_name} exists at different levels: {levels}. Please indicate a level")

            return self._get_hog_of_level(hogs, level)
        return hogs[0]

    def query_hog(self, hog_name: str, level=None, k: int = 10) -> HogQueryResult:
        """
        Query the LSH index directly. `hog_id` MUST be a forest key
        """
        query = self._resolve_hog(hog_name, level)
        query_packed = self.hashes.get_one(query.hog_key)
        query_hash = hashstore.to_minhash(query_packed, seed=self.hashes.seed)

        hits = []
        if level:
            # For Levels, brute force the entire level to get the exact closest-k answer
            hit_keys, jaccards = self._exact_level_search(query, 0.0, k)
            hits = [self.hog_index.get_hog_by_key(int(hit_key)) for hit_key in hit_keys]
        else:
            # For Root mode, query the probabilistic forest. Answer is inexact
            queried_k = k + 1

            for hit_key in self.forest.query(query_hash, queried_k):
                hit = self.hog_index.get_hog_by_key(int(hit_key))

                # ignore the self-hit
                if hit.hog_id == query.hog_id:
                    continue

                # If --level is provided, we need to make sure that
                # neighbors are defined at the same level as the query.
                if level and level != hit.level:
                    continue

                hits.append(hit)
                if len(hits) >= k:
                    break

            hits = hits[:k]
            jaccards = self.hashes.batch_jaccard(query.hog_key, [h.hog_key for h in hits])

        rows = [
            HogQueryHit(
                query_hog_id=hog_name,
                hit_hog_id=hit.hog_id,
                hit_level=hit.level,
                jaccard=float(j),
            )
            for hit, j in zip(hits, jaccards)
        ]
        return HogQueryResult.from_hits(rows)


    def query_hog_significant(self,
                              hog_name: str,
                              level : str | None = None,
                              alpha: float = 0.05,
                              max_candidates: int = 100,
                              correction: str = "fdr_bh") -> HogQueryResult:
        """
        Find HOGs similar to the one with (`hog_name`, `level`) at
        the significance threshold `alpha`. With `correction="fdr_bh"` (default),
        `alpha` is the false discovery rate over all HOGs of the level and
        hits have both their p-value and q-value; "none" tests each HOG at `alpha`.
        """
        if not self.slice_subhogs:
            raise ValueError("Significance search is only supported with --slice-subhogs")
        if correction not in CORRECTIONS:
            raise ValueError(f"Unknown correction {correction!r}, expected one of {CORRECTIONS}")
        corrected = correction != "none"

        hog = self._resolve_hog(hog_name, level)

        # Corrected significance implies uncorrected: the threshold is a prefilter
        threshold = self.calibration.threshold(hog.level, alpha)
        if threshold is None:
            logger.warning("No hit can be significant at alpha=%s at level %s "
                           "(see `hogprof calibrate` warnings)", alpha, hog.level)
            return HogQueryResult.from_hits([], with_p_values=True, with_q_values=corrected)

        # q-values depend on all candidates passing the threshold, so
        # max_candidates can only be applied after the correction
        hit_keys, jaccards = self._exact_level_search(hog, threshold,
                                                      None if corrected else max_candidates)
        p_values = self.calibration.p_values(hog.level, np.array([j for j in jaccards]))
        q_values = [None] * len(p_values)

        if correction == "fdr_bh":
            num_tests = len(self.hog_index.keys_at_level(hog.level)) - 1
            q_values = fdr_bh(p_values, num_tests)

            # hits are sorted by Jaccard, so q-values are non-decreasing
            keep = np.flatnonzero(q_values <= alpha)[:max_candidates]
            hit_keys, jaccards = hit_keys[keep], jaccards[keep]
            p_values, q_values = p_values[keep], q_values[keep]

        hits = [self.hog_index.get_hog_by_key(int(hit_key)) for hit_key in hit_keys]

        rows = [
            HogQueryHit(
                query_hog_id=hog_name,
                hit_hog_id=hit.hog_id,
                hit_level=hit.level,
                jaccard=j,
                p_value=float(p),
                q_value=None if q is None else float(q),
            )
            for hit, j, p, q in zip(hits, jaccards, p_values, q_values)
        ]
        return HogQueryResult.from_hits(rows, with_p_values=True, with_q_values=corrected)


    def _exact_level_search(self,
                            query: HogEntry,
                            min_jaccard: float,
                            max_candidates: int | None) -> tuple[np.ndarray, np.ndarray]:
        """
        For `hog` defined at a certain level, returns the HOGs within radius=`min_jaccard`
        at the same level. Brute forces through the index/MAPPING file (not the forest),
        therefore returns the exact result.
        """

        # batch query the whole level
        level_keys = self.hog_index.keys_at_level(query.level)
        candidate_keys = level_keys[level_keys != query.hog_key]
        jaccards = self.hashes.batch_jaccard(query.hog_key, candidate_keys)

        # select result
        mask = jaccards >= min_jaccard
        keys, scores = candidate_keys[mask], jaccards[mask]

        # sort by Jaccard descending, keep at most max_candidates
        order = np.argsort(scores)[::-1][:max_candidates]
        return keys[order], scores[order]


def run_search(index_dir: Path,
               hog_id: str,
               level: str = None,
               k: int = 10,
               threshold: float | None = None,
               correction: str = "fdr_bh",
               ):
    with Profiler.from_index_dir(index_dir) as p:
        if threshold:
            result = p.query_hog_significant(hog_id, level=level, alpha=threshold,
                                             correction=correction)
        else:
            result = p.query_hog(hog_id, level=level, k=k)

    return result.hits