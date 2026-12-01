"""One-dimensional roughness sweep (all other inputs nominal): COM with crosstalk vs R_q for B4 and B12,
with the linear surrogate's slope for comparison. -> makale/sekiller/tarama.pdf"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import analiz as A
import girdiler as G

RES = Path(__file__).resolve().parent.parent / "sonuclar"
FIG = Path(__file__).resolve().parent.parent / "makale" / "sekiller"
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6})
CTX = {"B4": "bare 4 in", "B12": "bare 12 in"}
COL = {"B4": "#1f77b4", "B12": "#d62728"}
RQ0, HALF = 0.12, 0.30


def sweep(s):
    xs, ys = [], []
    for k in range(13):
        f = RES / "com" / f"{s}sw_{100 + k}.json"
        if f.exists():
            r = json.load(open(f)); xs.append(r["job"]["x"][9]); ys.append(r["xt"]["COM_dB"])
    return np.array(xs), np.array(ys)


def lengths():
    rows = []
    for f in list((RES / "com").glob("Lsw_*.json")) + [RES / "com" / "B4_nom.json", RES / "com" / "B12_nom.json"]:
        r = json.load(open(f)); rows.append((r["job"]["length_in"], r["xt"]["COM_dB"], r["scal"]["il_53"], r["xt"]["VEC_dB"]))
    return np.array(sorted(rows))


def main():
    fig, axs = plt.subplots(1, 3, figsize=(7.1, 1.9), gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
    out = {}
    Lr = lengths()
    a = axs[0]
    a.plot(Lr[:, 0], Lr[:, 1], "ko-", ms=2.5, lw=0.8)
    for L, c in ((4, "B4"), (12, "B12")):
        i = np.where(Lr[:, 0] == L)[0][0]; a.plot(L, Lr[i, 1], "o", ms=4, color=COL[c])
    a.set_xlabel("trace length (in)"); a.set_ylabel("COM (dB)"); a.set_title("(a) nominal trace vs length", fontsize=8)
    t = a.secondary_xaxis("top", functions=(lambda L: np.interp(L, Lr[:, 0], Lr[:, 2]), lambda il: np.interp(il, Lr[:, 2], Lr[:, 0])))
    t.set_xlabel("IL at 53.1 GHz (dB)", fontsize=7); t.tick_params(labelsize=6.5)
    out["length"] = dict(L=Lr[:, 0].tolist(), com=Lr[:, 1].tolist(), il53=Lr[:, 2].tolist(), vec=Lr[:, 3].tolist())
    for ax, s, lab in zip(axs[1:], CTX, ("(b)", "(c)")):
        x, y = sweep(s)
        if len(x) == 0:
            continue
        X, Y, _ = A.load(s)
        m = A.choose(X, Y["COM_xt"])
        xx = np.linspace(-1, 1, 50); Z = np.zeros((50, 10)); Z[:, 9] = xx
        rq = RQ0 * (1 + HALF * x)
        ax.plot(rq, y, "o-", ms=2.5, lw=0.8, color=COL[s], label="COM runs")
        ax.plot(RQ0 * (1 + HALF * xx), m(Z), "--", lw=0.7, color="0.3", label="surrogate")
        ax.set_title(f"{lab} roughness sweep, {CTX[s]}", fontsize=8); ax.set_xlabel(r"$R_q$ ($\mu$m)")
        d = np.diff(y)
        out[s] = dict(x=x.tolist(), com=y.tolist(), slope_runs=float(np.polyfit(x, y, 1)[0]),
                      max_step=float(np.max(np.abs(d))) if len(d) else None,
                      resid_sd=float(np.std(y - np.polyval(np.polyfit(x, y, 1), x))) if len(x) > 2 else None)
    axs[1].legend(frameon=False, fontsize=6)
    fig.tight_layout(); fig.savefig(FIG / "tarama.pdf"); fig.savefig(FIG / "tarama.png", dpi=200); plt.close(fig)
    json.dump(out, open(RES / "tarama_rq.json", "w"), indent=1)
    print(json.dumps({s: {k: v for k, v in o.items() if k not in ("x",)} for s, o in out.items()}, indent=0))


if __name__ == "__main__":
    main()
