"""Optional two-column PQL fit using the existing rooted-tree contrasts.

Keep this path independent of the released intercept-only null backend and
its checkpoint fingerprints. A failed fit requests a dense reference refit.
"""
import math

import numpy as np
from scipy.special import expit

from .glmm import _profile_working


class Alternative:
    """REML working likelihood for intercept plus a single binary predictor."""
    def __init__(self, tree, weights, design, z):
        self.tree = tree
        self.weights = weights
        self.data = np.column_stack((design, z))

    def point(self, tau):
        white, logdet, _, _ = self.tree.apply("white", self.weights, tau, self.data)
        C, z = white[:, :2], white[:, 2]
        info = C.T @ C
        sign, log_info = np.linalg.slogdet(info)
        if sign <= 0:
            raise np.linalg.LinAlgError("Singular fixed effects")
        beta = np.linalg.solve(info, C.T @ z)
        residual = z - C @ beta
        return float(logdet + log_info + residual @ residual), beta, info

    def objective(self, tau):
        return self.point(tau)[0]

    def materialize(self, tau):
        _, beta, info = self.point(tau)
        z = self.data[:, 2] - self.data[:, :2] @ beta
        if tau:
            solved = self.tree.apply("solve", self.weights, tau, z[:, None].copy())
            effect = tau * self.tree.apply("multiply", solved)[:, 0]
        else:
            effect = np.zeros_like(z)
        return beta, effect, np.linalg.inv(info)[1, 1]


def fit(tree, shared, x, y):
    """Full alternative PQL iterations. Never return a partial coefficient."""
    design = np.column_stack((np.ones(len(x)), x))
    mean = (y.sum() + .5) / (len(y) + 1.)
    eta = np.full(len(y), math.log(mean / (1 - mean)))
    previous, consecutive = 0., 0
    try:
        for _ in range(100):
            mu = np.clip(expit(eta), 1e-12, 1-1e-12)
            w = mu * (1-mu)
            if np.any(w < 1e-8):
                return None
            working = Alternative(tree, w, design, eta + (y-mu)/w)
            if shared:
                tau, boundary, solution = _profile_working(working, xatol=1e-8)
            else:
                tau, boundary, solution = 0., False, working.materialize(0.)
            beta, random_effect, variance = solution
            change = design @ beta + random_effect - eta
            if (np.max(np.abs(change)) <= 1e-7
                    and abs(math.log1p(tau) - math.log1p(previous)) <= math.sqrt(1e-7)):
                consecutive += 1
                if consecutive == 2:
                    if boundary or variance <= 0 or not np.isfinite([beta[1], variance]).all():
                        return None
                    return float(beta[1])
            else:
                consecutive = 0
            eta += .8 * np.clip(change, -5, 5)
            previous = tau
    except (np.linalg.LinAlgError, FloatingPointError, ValueError):
        return None
    return None
