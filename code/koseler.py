"""H4: worst-case corners vs the statistical tail.

For each context, fit the COM_xt surrogate (analiz.choose), enumerate all 2^10 vertices of the
tolerance box, and take the vertex with the lowest (worst) and highest (best) predicted COM. Compare
the worst vertex with the 0.1 % quantile of the surrogate COM under normal3 (and uniform). Also the
classic impedance corners (etch bias alone at +-1, all other inputs nominal).
Writes ../sonuclar/koseler.json and the COM jobs ../sonuclar/isler/koseler.json (run with com_is.py);
after those runs, `python koseler.py check` reports the real COM at the corners.
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

import analiz as A
import girdiler as G
import is_listesi as IL
import uq

RES = Path(__file__).resolve().parent.parent / "sonuclar"
d = len(G.NAMES)
V = np.array(list(itertools.product((-1.0, 1.0), repeat=d)))


def corners():
    out, jobs = {}, []
    for s, (ctx, L) in IL.SETS.items():
        X, Y, _ = A.load(s)
        m = A.choose(X, Y["COM_xt"])
        pv = m(V)
        iw, ib = int(np.argmin(pv)), int(np.argmax(pv))
        rng = np.random.default_rng(5)
        q = {}
        for law in ("normal3", "uniform"):
            y = m(uq.sample(2 ** 20, d, law, rng))
            q[law] = dict(q001=float(np.quantile(y, 1e-3)), q01=float(np.quantile(y, 1e-2)),
                          q50=float(np.median(y)), q999=float(np.quantile(y, 1 - 1e-3)))
        zc = {}
        for sgn in (-1, 1):
            x = np.zeros(d); x[0] = sgn
            zc[f"dw{sgn:+d}"] = float(m(x)[0])
        out[s] = dict(n=len(X), p=m.p, q2=m.q2, worst=V[iw].tolist(), best=V[ib].tolist(),
                      pred_worst=float(pv[iw]), pred_best=float(pv[ib]), nominal=float(m(np.zeros(d))[0]),
                      quant=q, dw_corners=zc,
                      H4_margin_normal3=float(q["normal3"]["q001"] - pv[iw]))
        for tag, x in (("worst", V[iw]), ("best", V[ib])):
            jobs.append(IL.job(f"{s}_k{tag}", ctx, L, x))
        for sgn in (-1, 1):
            x = np.zeros(d); x[0] = sgn
            jobs.append(IL.job(f"{s}_kdw{'p' if sgn > 0 else 'm'}", ctx, L, x))
        print(f"{s}: n={len(X)} Q2={m.q2:.3f} nominal {out[s]['nominal']:.3f}  worst vertex {pv[iw]:.3f} "
              f"best {pv[ib]:.3f}  normal3 q0.1% {q['normal3']['q001']:.3f}  uniform q0.1% {q['uniform']['q001']:.3f}")
        print("   worst vertex:", dict(zip(G.NAMES, V[iw].astype(int))))
    json.dump(out, open(RES / "koseler.json", "w"), indent=1)
    json.dump(jobs, open(RES / "isler" / "koseler.json", "w"), indent=0)
    print(len(jobs), "corner jobs written")


def check():
    k = json.load(open(RES / "koseler.json"))
    for s in k:
        row = []
        for tag in ("kworst", "kbest", "kdwm", "kdwp"):
            f = RES / "com" / f"{s}_{tag}.json"
            row.append(json.load(open(f))["xt"]["COM_dB"] if f.exists() else np.nan)
        k[s]["real"] = dict(zip(("worst", "best", "dw-1", "dw+1"), row))
        k[s]["H4_margin_real"] = k[s]["quant"]["normal3"]["q001"] - row[0]
        print(f"{s}: real worst {row[0]:.3f} (pred {k[s]['pred_worst']:.3f}), best {row[1]:.3f} "
              f"(pred {k[s]['pred_best']:.3f}), dw-/+ {row[2]:.3f}/{row[3]:.3f}; "
              f"q0.1% - worst = {k[s]['H4_margin_real']:.3f} dB (H4 needs >= 0.5)")
    json.dump(k, open(RES / "koseler.json", "w"), indent=1)


if __name__ == "__main__":
    check() if len(sys.argv) > 1 and sys.argv[1] == "check" else corners()
