"""Run-local reuse for conditional intercept-only nulls."""
from collections import OrderedDict
from concurrent.futures import Future
from pathlib import Path
from threading import Lock
from time import perf_counter_ns

import numpy as np

from . import glmm, kinship

CACHE_BYTES = 128 << 20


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

    def __init__(self, K, samples, tree_path, bounded, *, cache_bytes=CACHE_BYTES, newick=None):
        self.K = K
        self.samples = samples
        self.n = len(samples) if K is None else len(K)
        self.width = (self.n+7)//8
        self.bounded = bounded
        self.root = None
        # Pass the same small Newick snapshot to spawned workers. Deep parent-linked
        # trees are expensive to pickle and can exceed the recursion limit.
        self.newick = Path(tree_path).read_text(encoding="utf-8") if tree_path is not None else newick
        if self.newick is not None:
            self.root = kinship._NewickParser(self.newick.strip()).parse()
            kinship._assign_depths(self.root, "error")
            leaves = [v for v in kinship._walk_preorder(self.root) if v.is_leaf]
            tips = {v.name: v.depth for v in leaves}
            if (len(leaves) != len(samples) or len(tips) != len(samples)
                    or tips.keys() != set(samples)):
                raise ValueError("Tree tips must match graph samples exactly")
            self.scale = float(np.mean([tips[s] for s in samples]))
            if not np.isfinite(self.scale) or self.scale <= 0:
                raise ValueError("Invalid tree covariance scale")
        # Estimated retained array sizes. In-flight fits are separate.
        self.subsets = SharedCache(cache_bytes)
        self.nulls = SharedCache(cache_bytes)

    def vector(self, bits):
        data = np.frombuffer(bits.to_bytes(self.width, "little"), dtype="u1")
        return np.unpackbits(data, count=self.n, bitorder="little")

    def subset(self, mask, *, dense=False):
        indices = np.flatnonzero(self.vector(mask))
        cost = 4096 + 256*len(indices) + self.width
        if self.root is not None and not dense:
            from .tree_null import TreeAlgebra
            tree = TreeAlgebra.from_root(self.root, [self.samples[i] for i in indices])
            return (indices, None, None, tree), cost
        if self.K is None:
            sub = kinship.mrca_matrix(self.root, [self.samples[i] for i in indices])
            sub /= self.scale  # Match the dense cohort then subset normalization.
        else:
            sub = self.K[np.ix_(indices, indices)]
        scale = sub.diagonal().mean()
        if scale <= 0:
            raise ValueError("Zero tree covariance on a callable subset")
        sub /= scale
        return (indices, sub, glmm.prepare_kinship_eigensystem(sub), None), cost+2*sub.nbytes

    def effect_inputs(self, mask, stats=None):
        """Share dense inputs for effects and fallback within the same cache budget."""
        key = mask if self.root is None else ("dense", mask)
        (_, sub, eigen, _), reused = self.subsets.get(key, lambda: self.subset(mask, dense=True))
        if stats is not None:
            stats["dense_subset_hits" if reused else "dense_subset_builds"] += 1
        return sub, eigen

    def get(self, i, mask, ybits, stats):
        # Preserve the exact dense orientation for existing checkpoints.
        # Only bounded tree search uses the 0.9.5 complement symmetry.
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
                                              tree_algebra=tree,
                                              dense_fallback=lambda: self.effect_inputs(mask, stats))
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
