"""Run-local reuse for conditional intercept-only nulls."""
from collections import OrderedDict
from concurrent.futures import Future
from threading import Lock
from time import perf_counter_ns

import numpy as np

from . import glmm, kinship


class SharedCache:
    """Bound retained entries and let concurrent requests share one computation."""

    def __init__(self, budget):
        self.budget = budget
        self.size = 0
        self.ready = OrderedDict()
        self.pending = {}
        self.lock = Lock()

    def get(self, key, build):
        with self.lock:
            if key in self.ready:
                self.ready.move_to_end(key)
                return self.ready[key][0], True
            owner = key not in self.pending
            if owner:
                self.pending[key] = Future()
            future = self.pending[key]
        if not owner:
            return future.result(), True
        try:
            value, cost = build()
            with self.lock:
                if cost <= self.budget:
                    while self.size + cost > self.budget:
                        _, (_, removed) = self.ready.popitem(last=False)
                        self.size -= removed
                    self.ready[key] = value, cost
                    self.size += cost
            future.set_result(value)
            return value, False
        except BaseException as exc:
            future.set_exception(exc)
            raise
        finally:
            with self.lock:
                del self.pending[key]


class ConditionalNulls:
    """Each instance belongs to exactly one tree, sample order and backend."""

    def __init__(self, K, samples, tree_path, bounded):
        self.K = K
        self.samples = samples
        self.width = (len(K)+7)//8
        self.bounded = bounded
        self.root = None
        if tree_path is not None:
            self.root = kinship._NewickParser(tree_path.read_text().strip()).parse()
            kinship._assign_depths(self.root, "error")
        # Estimated retained array sizes. In-flight fits are separate.
        self.subsets = SharedCache(128 << 20)
        self.nulls = SharedCache(128 << 20)

    def vector(self, bits):
        data = np.frombuffer(bits.to_bytes(self.width, "little"), dtype="u1")
        return np.unpackbits(data, count=len(self.K), bitorder="little")

    def subset(self, mask):
        indices = np.flatnonzero(self.vector(mask))
        sub = self.K[np.ix_(indices, indices)]
        scale = sub.diagonal().mean()
        if scale <= 0:
            raise ValueError("Zero tree covariance on a callable subset")
        sub /= scale
        cost = 4096 + 256*len(indices) + self.width
        if self.root is None:
            return (indices, sub, glmm.prepare_kinship_eigensystem(sub), None), cost+2*sub.nbytes
        from .tree_null import TreeAlgebra
        tree = TreeAlgebra.from_root(self.root, [self.samples[i] for i in indices])
        return (indices, sub, None, tree), cost+sub.nbytes

    def effect_inputs(self, mask):
        """Recover the dense alternative-model inputs only for distal hits."""
        (_, sub, eigen, _), _ = self.subsets.get(mask, lambda: self.subset(mask))
        if eigen is None:
            eigen = glmm.prepare_kinship_eigensystem(sub)
        return sub, eigen

    def get(self, i, mask, ybits, stats):
        # Preserve the exact dense orientation for existing checkpoints.
        # Only the optional tree search uses the 0.9.5 complement symmetry.
        canonical = min(ybits, mask ^ ybits) if self.root is not None and self.bounded else ybits
        n = mask.bit_count()
        overhead = 4096 + 256*n + 2*self.width

        def fit():
            start = perf_counter_ns()
            geometry, reused = self.subsets.get(mask, lambda: self.subset(mask))
            stats["subset_ns"] += perf_counter_ns()-start
            stats["subset_hits" if reused else "subset_builds"] += 1
            indices, sub, eigen, tree = geometry
            y = self.vector(canonical)[indices]
            start = perf_counter_ns()
            model, cache = glmm.fit_null_glmm(i, y, sub, kinship_eigensystem=eigen,
                                              tree_algebra=tree)
            stats["null_ns"] += perf_counter_ns()-start
            stats["null_fits"] += 1
            if tree is not None and model.message.startswith("Tree fallback:"):
                stats["tree_fallbacks"] += 1
            # Score calculations use the weighted decomposition, never the
            # original covariance or its unweighted eigenvectors. Keep those
            # in the separate subset cache, not once per response.
            cache.pop("K", None)
            cache.pop("kinship_eigensystem", None)
            cost = overhead
            if hasattr(cache.get("decomp"), "eigenvectors"):
                cost += cache["decomp"].eigenvectors.nbytes
            return (indices, model, cache), cost

        if self.bounded:
            start = perf_counter_ns()
            value, reused = self.nulls.get((mask, canonical), fit)
            if reused:
                stats["null_cache_hits"] += 1
                stats["null_reuse_ns"] += perf_counter_ns()-start
        else:
            value, _ = fit()
        indices, model, cache = value
        y = cache["y"] if canonical == ybits and model.converged else self.vector(ybits)[indices]
        if canonical != ybits and model.converged:
            # The intercept and random effects reverse sign. The weights, tau
            # and projected variances stay fixed. Keep the original signed score.
            cache = dict(cache, response=i, y=y, mu=1.-cache["mu"])
            stats["complement_views"] += 1
        return indices, y, model, cache
