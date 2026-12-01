"""Figures from ../sonuclar/analiz.json and the run files.
  sobol.pdf : first-order and total Sobol indices of COM (normal3) per context
  dagilim.pdf: COM histograms of the surrogate (normal3) with the run values
  fab.pdf   : COM vs Zdiff coloured by IL@26.56 GHz (H5)
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import analiz as A
import girdiler as G
import uq

RES = Path(__file__).resolve().parent.parent / "sonuclar"
FIG = Path(__file__).resolve().parent.parent / "makale" / "sekiller"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6})
CTX = {"B4": "bare 4 in", "B12": "bare 12 in", "T2": "TF channel + 2 in"}
COL = {"B4": "#1f77b4", "B12": "#d62728", "T2": "#2ca02c"}


def fig_sobol(an):
    fig, ax = plt.subplots(figsize=(3.5, 2.4))
    sets = [s for s in CTX if s in an]
    x = np.arange(len(G.NAMES)); wbar = 0.8 / len(sets)
    for k, s in enumerate(sets):
        r = an[s]["COM_xt"]["normal3"]
        xs = x - 0.4 + wbar * (k + 0.5)
        ax.bar(xs, r["ST"], wbar, color=COL[s], alpha=0.35, lw=0)
        ax.bar(xs, np.clip(r["S1"], 0, None), wbar * 0.55, color=COL[s], label=CTX[s], lw=0)
        if "boot_lo" in an[s]["COM_xt"]:
            lo = np.array(an[s]["COM_xt"]["boot_lo"][10:20]); hi = np.array(an[s]["COM_xt"]["boot_hi"][10:20])
            ax.errorbar(xs, r["ST"], yerr=np.clip([np.array(r["ST"]) - lo, hi - np.array(r["ST"])], 0, None), fmt="none",
                        ecolor="k", elinewidth=0.5, capsize=1)
    ax.set_xticks(x); ax.set_xticklabels(G.LABELS, fontsize=7)
    ax.set_ylabel("Sobol index of COM"); ax.set_ylim(0, None)
    ax.legend(frameon=False, fontsize=6.5)
    fig.tight_layout(); fig.savefig(FIG / "sobol.pdf"); plt.close(fig)


def fig_fab():
    sets = [s for s in CTX if (RES / "com").glob(f"{s}_0*.json")]
    fig, axs = plt.subplots(1, 3, figsize=(7.1, 2.1), sharey=False)
    for ax, s in zip(axs, sets):
        X, Y, _ = A.load(s)
        if len(X) == 0:
            continue
        sc = ax.scatter(Y["zdiff"], Y["COM_xt"], c=Y["il_27"], s=7, cmap="viridis", lw=0)
        ax.set_title(CTX[s], fontsize=8); ax.set_xlabel(r"$Z_\mathrm{diff}$ ($\Omega$)")
        cb = fig.colorbar(sc, ax=ax, pad=0.01); cb.set_label("IL 26.6 GHz (dB)", fontsize=7)
    axs[0].set_ylabel("COM (dB)")
    fig.tight_layout(); fig.savefig(FIG / "fab.pdf"); plt.close(fig)


if __name__ == "__main__":
    an = json.load(open(RES / "analiz.json"))
    fig_sobol(an)
    fig_fab()
