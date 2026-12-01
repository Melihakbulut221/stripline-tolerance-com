"""Uncertainty-quantification helpers (numpy only).

Inputs live on the unit box x in [-1, 1]^d (x = +-1 at the tolerance limits). Two input laws:
  'uniform' : x ~ U(-1, 1)
  'normal3' : x ~ N(0, 1/3^2) truncated to [-1, 1]  (spec limit = 3 sigma)
Surrogate: total-degree Legendre polynomial chaos fitted by least squares (optional ridge), with
leave-one-out error from the hat matrix. Sobol first-order and total indices are computed on the
surrogate with the Saltelli/Jansen estimators (valid for any input law), and their sampling
uncertainty from bootstrap refits of the surrogate.
"""
from __future__ import annotations

import itertools

import numpy as np
from numpy.polynomial import legendre as LG
from scipy.stats import qmc, truncnorm


def multi_indices(d, p):
    out = [a for a in itertools.product(range(p + 1), repeat=d) if sum(a) <= p] if d <= 6 else None
    if out is None:                    # build incrementally for larger d
        out = [(0,) * d]
        for deg in range(1, p + 1):
            for comb in itertools.combinations_with_replacement(range(d), deg):
                a = [0] * d
                for k in comb:
                    a[k] += 1
                out.append(tuple(a))
    return np.array(sorted(set(map(tuple, out)), key=lambda a: (sum(a), [-v for v in a])))


def legendre_1d(x, p):
    """Orthonormal (w.r.t. U(-1,1)) Legendre values, shape (n, p+1)."""
    V = LG.legvander(x, p)
    return V * np.sqrt(2 * np.arange(p + 1) + 1)


def design(X, A):
    p = A.max()
    P = [legendre_1d(X[:, k], p) for k in range(X.shape[1])]
    Phi = np.ones((X.shape[0], len(A)))
    for j, a in enumerate(A):
        for k, ak in enumerate(a):
            if ak:
                Phi[:, j] *= P[k][:, ak]
    return Phi


class PCE:
    def __init__(self, d, p, ridge=0.0):
        self.d, self.p, self.ridge = d, p, ridge
        self.A = multi_indices(d, p)

    def fit(self, X, y):
        Phi = design(X, self.A)
        G = Phi.T @ Phi + self.ridge * np.eye(len(self.A))
        self.c = np.linalg.solve(G, Phi.T @ y)
        H = Phi @ np.linalg.solve(G, Phi.T)
        r = (y - Phi @ self.c) / (1 - np.clip(np.diag(H), None, 0.999))
        self.loo_rmse = float(np.sqrt(np.mean(r ** 2)))
        self.fit_rmse = float(np.sqrt(np.mean((y - Phi @ self.c) ** 2)))
        self.q2 = float(1 - np.mean(r ** 2) / np.var(y))
        return self

    def __call__(self, X):
        return design(np.atleast_2d(X), self.A) @ self.c


def sample(n, d, law, rng):
    U = rng.random((n, d))
    if law == "uniform":
        return 2 * U - 1
    if law == "normal3":
        return truncnorm.ppf(U, -3, 3) / 3.0
    raise ValueError(law)


def lhs_box(n, d, seed=0):
    return 2 * qmc.LatinHypercube(d=d, seed=seed, optimization="random-cd").random(n) - 1


def sobol_indices(f, d, law="normal3", n=2 ** 15, seed=1):
    """First-order (Saltelli 2010) and total (Jansen) indices of f on the law."""
    rng = np.random.default_rng(seed)
    A, B = sample(n, d, law, rng), sample(n, d, law, rng)
    fA, fB = f(A), f(B)
    raw_mean = float(np.mean(fA))
    f0 = np.mean(np.concatenate([fA, fB]))      # centre: the uncentred Saltelli S1 estimator has
    fA, fB = fA - f0, fB - f0                    # variance ~ mean^2 and fails when mean >> sd
    V = np.var(np.concatenate([fA, fB]))
    S1, ST = np.zeros(d), np.zeros(d)
    for i in range(d):
        ABi = A.copy(); ABi[:, i] = B[:, i]
        fABi = f(ABi) - f0
        S1[i] = np.mean(fB * (fABi - fA)) / V
        ST[i] = 0.5 * np.mean((fA - fABi) ** 2) / V
    return S1, ST, V, raw_mean, float(np.std(fA))


def pce_sobol_uniform(model):
    """Analytic Sobol indices of a Legendre PCE under the uniform law (cross-check)."""
    c, A = model.c, model.A
    V = np.sum(c[1:] ** 2)
    S1 = np.array([np.sum(c[(A[:, k] > 0) & (A.sum(1) == A[:, k])] ** 2) for k in range(model.d)]) / V
    ST = np.array([np.sum(c[A[:, k] > 0] ** 2) for k in range(model.d)]) / V
    return S1, ST, V


def sobol_groups(f, d, groups, law="normal3", n=2 ** 15, seed=3):
    """Closed first-order and total indices of groups of inputs (list of index lists)."""
    rng = np.random.default_rng(seed)
    A, B = sample(n, d, law, rng), sample(n, d, law, rng)
    fA, fB = f(A), f(B)
    f0 = np.mean(np.concatenate([fA, fB])); fA, fB = fA - f0, fB - f0
    V = np.var(np.concatenate([fA, fB]))
    out = []
    for g in groups:
        ABg = A.copy(); ABg[:, g] = B[:, g]
        fABg = f(ABg) - f0
        out.append((np.mean(fB * (fABg - fA)) / V, 0.5 * np.mean((fA - fABg) ** 2) / V))
    return np.array(out)


def quad_features(Z):
    """[1, z_i, z_i z_j] for standardised columns."""
    Z = (Z - Z.mean(0)) / Z.std(0)
    cols = [np.ones(len(Z))] + [Z[:, i] for i in range(Z.shape[1])]
    for i in range(Z.shape[1]):
        for j in range(i, Z.shape[1]):
            cols.append(Z[:, i] * Z[:, j])
    return np.column_stack(cols)


def loo_r2(F, y):
    c, *_ = np.linalg.lstsq(F, y, rcond=None)
    H = F @ np.linalg.pinv(F.T @ F) @ F.T
    r = (y - F @ c) / (1 - np.diag(H))
    return float(1 - np.mean(r ** 2) / np.var(y)), float(1 - np.mean((y - F @ c) ** 2) / np.var(y))
