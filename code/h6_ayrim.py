"""H6 decomposition (exploratory, added after the H6 run): apply the same direct Saltelli/Jansen estimator to
the surrogate evaluated on the identical A/B design used by v_saltelli_il.py, to separate surrogate error from
sampling error of the direct estimate. -> ../sonuclar/h6_ayrim.json"""
import json
from pathlib import Path

import numpy as np

import analiz as A
import uq

RES = Path(__file__).resolve().parent.parent / "sonuclar"


def est(Y, d):
    Y = Y - Y[:2].mean(); fA, fB = Y[0], Y[1]; V = np.var(np.concatenate([fA, fB]))
    return np.array([np.mean(fB * (Y[2 + i] - fA)) / V for i in range(d)] +
                    [0.5 * np.mean((fA - Y[2 + i]) ** 2) / V for i in range(d)])


def main():
    h = json.load(open(RES / "v_saltelli_il.json"))
    n, d = h["n"], 10
    rng = np.random.default_rng(42)                      # same draws as v_saltelli_il.py
    Aa, B = uq.sample(n, d, "normal3", rng), uq.sample(n, d, "normal3", rng)
    P = np.vstack([Aa, B] + [np.where(np.arange(d) == i, B, Aa) for i in range(d)])
    Yr = np.load(RES / "v_saltelli_il_Y.npy")
    X, Y, _ = A.load("B4"); ok = np.isfinite(Y["il_53"]); m = A.choose(X[ok], Y["il_53"][ok])
    Ys = m(P).reshape(d + 2, n)
    r, s = est(Yr, d), est(Ys, d)
    ix = A.indices(m, "normal3"); pce = np.array(ix["S1"] + ix["ST"])
    lo, hi = np.array(h["ci_lo"]), np.array(h["ci_hi"])
    out = dict(n_train=int(ok.sum()), p=int(m.p), q2=m.q2,
               same_design_maxdiff=float(np.abs(r - s).max()), surr_design_vs_large=float(np.abs(s - pce).max()),
               direct_vs_pce_maxdiff=float(np.abs(r - pce).max()),
               pce_in_ci=int(np.sum((pce >= lo - 1e-9) & (pce <= hi + 1e-9))),
               rmse_design=float(np.sqrt(np.mean((Ys - Yr) ** 2))))
    json.dump(out, open(RES / "h6_ayrim.json", "w"), indent=1)
    print(out)


if __name__ == "__main__":
    main()
