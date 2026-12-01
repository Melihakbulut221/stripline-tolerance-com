"""Analysis of the main campaign (notlar/03 plan). python analiz.py [B=bootstrap reps]
-> ../sonuclar/analiz.json"""
import json
import sys
from pathlib import Path

import numpy as np

import girdiler as G
import uq

RES = Path(__file__).resolve().parent.parent / "sonuclar"
SETS = ("B4", "B12", "T2")
OUTS = ("COM_xt", "COM_thru", "dXT", "zdiff", "il_27", "il_53")


def load(s):
    rows = []
    for fn in sorted((RES / "com").glob(f"{s}_[0-9]*.json")):
        r = json.load(open(fn))
        rows.append(r)
    X = np.array([r["job"]["x"] for r in rows])
    Y = dict(COM_xt=[r["xt"]["COM_dB"] for r in rows], COM_thru=[r["thru"]["COM_dB"] if r["thru"] else np.nan for r in rows])
    Y["dXT"] = list(np.array(Y["COM_xt"]) - np.array(Y["COM_thru"]))
    for k in ("zdiff", "il_27", "il_53", "dkc"):
        Y[k] = [r["scal"][k] for r in rows]
    return X, {k: np.array(v) for k, v in Y.items()}, rows


def choose(X, y):
    best = None
    for p, ridge in ((1, 0.0), (2, 0.0), (3, 1e-2)):
        if len(uq.multi_indices(X.shape[1], p)) >= 0.9 * len(y) and ridge == 0:
            continue
        m = uq.PCE(X.shape[1], p, ridge).fit(X, y)
        if best is None or m.loo_rmse < best.loo_rmse:
            best = m
    return best


def indices(m, law, n=2 ** 16):
    S1, ST, V, mu, sd = uq.sobol_indices(m, m.d, law, n=n)
    grp = uq.sobol_groups(m, m.d, [G.LOSS, G.GEO_DK], law, n=n)
    return dict(S1=S1.tolist(), ST=ST.tolist(), mean=mu, sd=sd, sumS1=float(S1.sum()),
                loss=grp[0].tolist(), geo=grp[1].tolist())


if __name__ == "__main__":
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    out = {}
    for s in SETS:
        X, Y, rows = load(s)
        if len(X) < int(__import__("os").environ.get("MINN", 30)):
            continue
        o = dict(n=len(X))
        for k in OUTS:
            ok = np.isfinite(Y[k])
            y = Y[k][ok]
            m = choose(X[ok], y)
            o[k] = dict(n=int(ok.sum()), p=int(m.p), ridge=m.ridge, loo_rmse=m.loo_rmse, q2=m.q2, sd_data=float(y.std()),
                        normal3=indices(m, "normal3"), uniform=indices(m, "uniform"))
            if B and k == "COM_xt":
                rng = np.random.default_rng(11)
                bs = []
                for b in range(B):
                    i = rng.integers(0, len(y), len(y))
                    mb = uq.PCE(X.shape[1], m.p, m.ridge).fit(X[i], y[i])
                    S1, ST, *_ = uq.sobol_indices(mb, X.shape[1], "normal3", n=2 ** 13, seed=100 + b)
                    gr = uq.sobol_groups(mb, X.shape[1], [G.LOSS, G.GEO_DK], "normal3", n=2 ** 13, seed=200 + b)
                    bs.append(np.concatenate([S1, ST, gr.ravel()]))
                bs = np.array(bs)
                o[k]["boot_lo"] = np.percentile(bs, 2.5, 0).tolist()
                o[k]["boot_hi"] = np.percentile(bs, 97.5, 0).tolist()
        # H5: COM_xt from (Zdiff, IL@26.56) quadratic
        F = uq.quad_features(np.column_stack([Y["zdiff"], Y["il_27"]]))
        o["H5"] = dict(zip(("loo_r2", "fit_r2"), uq.loo_r2(F, Y["COM_xt"])))
        F1 = uq.quad_features(Y["zdiff"][:, None]); F2 = uq.quad_features(Y["il_27"][:, None])
        o["H5_z_only"] = uq.loo_r2(F1, Y["COM_xt"])[0]; o["H5_il_only"] = uq.loo_r2(F2, Y["COM_xt"])[0]
        out[s] = o
        n3 = o["COM_xt"]["normal3"]
        print(f"{s} n={len(X)} COM_xt p={o['COM_xt']['p']} Q2={o['COM_xt']['q2']:.3f} loo={o['COM_xt']['loo_rmse']:.3f} "
              f"mean={n3['mean']:.2f} sd={n3['sd']:.3f} sumS1={n3['sumS1']:.3f} loss_ST={n3['loss'][1]:.3f} geo_ST={n3['geo'][1]:.3f}")
        print("   ST", dict(zip(G.NAMES, np.round(n3["ST"], 3))))
        print("   H5 loo R2", round(o["H5"]["loo_r2"], 3), "Z only", round(o["H5_z_only"], 3), "IL only", round(o["H5_il_only"], 3))
    json.dump(out, open(RES / "analiz.json", "w"), indent=1)
