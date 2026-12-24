"""Intercept-adjusted working models shared by bounded discovery and effect estimation."""
from __future__ import annotations

import numpy as np


class Projection:
    """Q = inverse covariance with the intercept projected out, for one frozen fit.

    Only an anchor projection and the principal submatrix on changed samples
    are needed. Never build a full Q per pattern.
    """
    def __init__(self, cache):
        self.decomp = cache["decomp"]
        self.tau = cache["tau"]
        self.one = cache["Sinv_C"][:, 0]
        self.total = self.one.sum()
        if not np.isfinite(self.total) or self.total <= 0:
            raise ArithmeticError("Invalid intercept information")

    def apply(self, vector):
        d = self.decomp
        if hasattr(d, "tree"):
            rhs = np.ascontiguousarray(vector[:, None], dtype=float)
            solved = d.tree.apply("solve", d.weights, self.tau, rhs)[:, 0]
        else:
            solved = d.solve(vector, self.tau)
        return solved - self.one * (self.one @ vector / self.total)

    def principal(self, idx):
        d = self.decomp
        if not len(idx):
            return np.empty((0,0))
        if hasattr(d, "tree"):
            rhs = np.zeros((len(self.one), len(idx)))
            rhs[idx, np.arange(len(idx))] = 1.
            sub = d.tree.apply("solve", d.weights, self.tau, rhs)[idx]
        elif self.tau == 0:
            sub = np.diag(d.sqrt_w[idx]**2)
        else:
            rows = d.sqrt_w[idx, None]*d.eigenvectors[idx]
            sub = (rows / (1 + self.tau*d.eigenvalues)) @ rows.T
        return sub - np.outer(self.one[idx], self.one[idx])/self.total


def sparse_updates(Q, a, qa, b, X):
    """Return x'b and x'Qx for a batch near a. Share the changed-index lookup."""
    diff = X-a
    idx = np.flatnonzero(diff.any(axis=0))
    delta = diff[:, idx].astype(float)
    sub = Q.principal(idx)
    u = a @ b + delta @ b[idx]
    v = a @ qa + 2*(delta @ qa[idx]) + ((delta @ sub)*delta).sum(axis=1)
    return u, v


def centre(X):
    """Observed medoid for Hamming distance in O(group size x samples)."""
    ones = X.sum(axis=0, dtype=np.int64)
    return int(np.argmin(X @ (len(X)-2*ones)))
