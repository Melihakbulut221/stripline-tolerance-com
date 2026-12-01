"""V2: Sobol/PCE code on the Ishigami function (analytic S1 = .3139 .4424 0, ST = .5576 .4424 .2437)."""
import numpy as np, uq
def ish(X):
    x = np.pi * X
    return np.sin(x[:, 0]) + 7 * np.sin(x[:, 1]) ** 2 + 0.1 * x[:, 2] ** 4 * np.sin(x[:, 0])
S1, ST, V, m, s = uq.sobol_indices(ish, 3, "uniform", n=2 ** 17)
print("direct S1", S1.round(4), "ST", ST.round(4))
X = uq.lhs_box(400, 3); m = uq.PCE(3, 9).fit(X, ish(X))
print("PCE q2", round(m.q2, 5), "analytic", [a.round(4) for a in uq.pce_sobol_uniform(m)[:2]])
print("PCE+saltelli", [a.round(4) for a in uq.sobol_indices(m, 3, "uniform", n=2 ** 16)[:2]])
