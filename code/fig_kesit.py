"""Cross-section figure: (a) the nominal three-pair stripline, (b) the deforming non-uniform grid
around one trace edge at nominal and at the etch-bias / undercut limits. -> makale/sekiller/kesit.pdf"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
import numpy as np

import com_is as C
import girdiler as G
import yigin_nu as YN

FIG = Path(__file__).resolve().parent.parent / "makale" / "sekiller"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6})
um = 1e-6


def stack(x):
    st, _ = G.to_job(x)
    return C.make_stack(st)


def draw_layers(ax, st, X):
    ax.add_patch(Rectangle((0, 0), X / um, st.h_core / um, fc="#e8d9b5", ec="none"))
    ax.add_patch(Rectangle((0, st.h_core / um), X / um, (st.t + st.r) / um, fc="#f3ecd9", ec="none"))
    ax.add_patch(Rectangle((0, (st.h_core + st.t + st.r) / um), X / um,
                           (st.b - st.h_core - st.t - st.r) / um, fc="#dccb9f", ec="none"))
    for y in (0, st.b / um):
        ax.axhline(y, color="#b87333", lw=2.2)


def draw_traces(ax, st, victim=2):
    shp, _ = YN._shape(st)
    for j, steps in enumerate(shp):
        poly = [(s[0] / um, s[2] / um) for s in steps] + [(steps[-1][0] / um, steps[-1][3] / um),
                                                          (steps[-1][1] / um, steps[-1][3] / um)]
        poly += [(s[1] / um, s[3] / um) for s in reversed(steps)][1:] + [(steps[0][1] / um, steps[0][2] / um)]
        # staircase outline
        pts = []
        for s in steps:
            pts += [(s[0] / um, s[2] / um), (s[0] / um, s[3] / um)]
        for s in reversed(steps):
            pts += [(s[1] / um, s[3] / um), (s[1] / um, s[2] / um)]
        col = "#c0392b" if j in (victim, victim + 1) else "#b87333"
        ax.add_patch(Polygon(pts, closed=True, fc=col, ec="none"))


def main():
    st = stack(np.zeros(len(G.NAMES)))
    cs, X = YN.centres(st)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 1.9), gridspec_kw=dict(width_ratios=[2.3, 1]))
    draw_layers(a, st, X); draw_traces(a, st)
    a.set_xlim(cs[0] / um - 250, cs[-1] / um + 250); a.set_ylim(-15, st.b / um + 15)
    a.set_xlabel(r"$x$ ($\mu$m)"); a.set_ylabel(r"$y$ ($\mu$m)")
    a.text(cs[0] / um - 230, 45, "core", fontsize=7); a.text(cs[0] / um - 230, 170, "prepreg", fontsize=7)
    a.text(0.5 * (cs[2] + cs[3]) / um, st.b / um - 35, "victim pair", ha="center", fontsize=7, color="#c0392b")
    a.annotate("", xy=(cs[1] / um, 140), xytext=(cs[2] / um, 140), arrowprops=dict(arrowstyle="<->", lw=0.6))
    a.text(0.5 * (cs[1] + cs[2]) / um, 145, r"460 $\mu$m", ha="center", fontsize=6.5)
    a.annotate("", xy=(cs[2] / um, 140), xytext=(cs[3] / um, 140), arrowprops=dict(arrowstyle="<->", lw=0.6))
    a.text(0.5 * (cs[2] + cs[3]) / um, 145, r"292.5 $\mu$m", ha="center", fontsize=6.5)
    a.set_title("(a) nominal cross-section", fontsize=8)

    # (b) x grid lines near the left edge of the victim trace as the etch bias sweeps its range:
    # the lines move continuously and none appears or disappears (fixed topology)
    dws = np.linspace(-1, 1, 41)
    c2 = cs[2]; x_edge = c2 + 0.5 * (st.w + st.u) - st.u * 0.5 / st.nsteps   # right edge of the bottom step
    tr, edge = [], []
    for v in dws:
        x = np.zeros(10); x[0] = v
        s = stack(x)
        xs, ys, *_ = YN.build_grid(s, ref=st)
        cv = YN.centres(s)[0][2]                       # victim centre moves with w (margin + w/2): use it as origin
        tr.append(np.asarray(xs) - cv); e = YN._shape(s)[0][2][0]; edge.append(e[1] - cv)
    tr = np.array(tr)                                  # same length for every dw
    x0 = x_edge - c2                                   # nominal edge relative to the centre
    keep = np.any(np.abs(tr - x0) < 22 * um, axis=0)
    for k in np.where(keep)[0]:
        b.plot(dws * G.HALF["dw"] / um, (tr[:, k] - x0) / um, color="0.35", lw=0.45)
    b.plot(dws * G.HALF["dw"] / um, (np.array(edge) - x0) / um, color="#c0392b", lw=1.2, label="copper edge")
    b.legend(frameon=False, fontsize=6.5, loc="upper left")
    b.set_ylim(-20, 20); b.set_xlim(-G.HALF["dw"] / um, G.HALF["dw"] / um)
    b.set_xlabel(r"etch bias $\Delta w$ ($\mu$m)"); b.set_ylabel(r"$x-x_\mathrm{edge,nom}$ ($\mu$m)")
    b.set_title("(b) grid lines near a trace edge", fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "kesit.pdf"); fig.savefig(FIG / "kesit.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
