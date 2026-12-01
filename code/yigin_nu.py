"""Three edge-coupled differential striplines with manufacturing-tolerance parameters on the
non-uniform solver (kesit_nu). Same layer model as fext_makale/deneyler/yigin.py:

  core     0 .. h_core                    material 0 (uniaxial: dk_x in-plane, dk_y through-thickness)
  traces   h_core .. h_core + t           copper, trapezoid (n-step staircase), base on the core
  fill     h_core .. h_core + t + r       resin between and over the traces, material 2
  prepreg  .. b = h_core + h_pp           material 1 (h_pp = pressed thickness from the core surface)

Trace width: w = mean width; base width w + u, top width w - u (u = undercut per side, so the etch
factor is t / u). Artwork pitch is fixed: an etch bias that widens the traces narrows the gaps by
the same amount (s = pitch_s - w_mean, d = pitch_d - w_mean, measured between mean edges).

Returned tables (per unit length, f_ref): C, D{m}{x|y} (exact sensitivities), C0, L, Rgeom (Wheeler
incremental-inductance geometry factor, R = Rs * Rgeom).
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np

import kesit_nu as K

um = 1e-6
MIL = 25.4e-6
IN = 25.4e-3
CACHE = Path(__file__).with_name("onbellek")


@dataclass
class Mat:
    dk_x: float
    dk_y: float
    df: float


@dataclass
class Stack:
    core: Mat
    prepreg: Mat
    fill: Mat
    h_core: float = 100 * um
    h_pp: float = 117.5 * um
    t: float = 17.5 * um
    r: float = 7.5 * um
    w: float = 115 * um          # mean width
    u: float = 5 * um            # undercut per side (top narrower than base by 2u)
    pitch_s: float = 292.5 * um  # centre-to-centre inside a pair (w + s nominal)
    pitch_d: float = 460 * um    # centre-to-centre between neighbouring pairs' adjacent traces (w + d)
    npairs: int = 3
    nsteps: int = 3
    margin: float = 600 * um
    h_fine: float = 1.0 * um
    hx_max: float = 12 * um
    hy_max: float = 4 * um

    @property
    def b(self):
        return self.h_core + self.h_pp


def centres(st: Stack):
    xs, x = [], st.margin + 0.5 * st.w
    for p in range(st.npairs):
        xs.append(x); x += st.pitch_s
        xs.append(x)
        if p < st.npairs - 1:
            x += st.pitch_d
    return xs, x + 0.5 * st.w + st.margin


def _shape(st: Stack, delta=0.0):
    """Per trace, per step: (x_left, x_right, y_bottom, y_top). delta shrinks the copper (Wheeler)."""
    cs, X = centres(st)
    n, t = st.nsteps, st.t
    out = []
    for c in cs:
        steps = []
        for k in range(n):
            half = 0.5 * (st.w + st.u) - st.u * (k + 0.5) / n
            y0 = st.h_core + k * t / n + (delta if k == 0 else 0.0)
            y1 = st.h_core + (k + 1) * t / n - (delta if k == n - 1 else 0.0)
            steps.append((c - half + delta, c + half - delta, y0, y1))
        out.append(steps)
    return out, X


def _template(st: Stack, delta=0.0, plane_shift=0.0):
    """Break points in x and y. plane_shift moves both planes outwards (Wheeler)."""
    shp, X = _shape(st, delta)
    xb = {0.0, X}
    for steps in shp:
        for (xl, xr, _, _) in steps:
            xb.add(xl); xb.add(xr)
    ys = [st.h_core + k * st.t / st.nsteps for k in range(st.nsteps + 1)]
    yb = {0.0, st.h_core + st.t + st.r, st.b}
    yb.update(ys)
    if delta:
        yb.update([st.h_core + delta, st.h_core + st.t - delta])
    xb, yb = np.array(sorted(xb)), np.array(sorted(yb))
    if plane_shift:
        yb = np.concatenate([[-plane_shift], yb, [st.b + plane_shift]])
    return shp, xb, yb


def build_grid(st: Stack, delta=0.0, plane_shift=0.0, ref: Stack | None = None):
    """Node coordinates, fixed mask, conductor masks, cell labels. Cell counts per segment come from
    the reference stack (nominal) so that the grid deforms smoothly with the parameters."""
    shp, xb, yb = _template(st, delta, plane_shift)
    r_shp, rxb, ryb = _template(ref or st, delta, plane_shift)
    assert len(rxb) == len(xb) and len(ryb) == len(yb)
    cx = K.counts_for(rxb, st.h_fine, st.hx_max)
    cy = K.counts_for(ryb, st.h_fine, st.hy_max)
    xs, ys = K.axis(xb, cx), K.axis(yb, cy)
    ny, nx = len(ys), len(xs)
    Xn, Yn = np.meshgrid(xs, ys)
    tol = 1e-12
    fixed = np.zeros((ny, nx), bool)
    fixed[0, :] = fixed[-1, :] = True
    fixed[:, 0] = fixed[:, -1] = True
    conds = []
    for steps in shp:
        m = np.zeros((ny, nx), bool)
        for (xl, xr, y0, y1) in steps:
            m |= (Xn >= xl - tol) & (Xn <= xr + tol) & (Yn >= y0 - tol) & (Yn <= y1 + tol)
        conds.append(m)
        fixed |= m
    xc, yc = 0.5 * (xs[1:] + xs[:-1]), 0.5 * (ys[1:] + ys[:-1])
    Xc, Yc = np.meshgrid(xc, yc)
    lab = np.ones(Xc.shape, int)
    lab[Yc < st.h_core] = 0
    lab[(Yc >= st.h_core) & (Yc < st.h_core + st.t + st.r)] = 2
    return xs, ys, fixed, conds, lab


def _key(*objs):
    def conv(o):
        return asdict(o) if hasattr(o, "__dataclass_fields__") else o
    return hashlib.sha1(json.dumps([conv(o) for o in objs], sort_keys=True, default=str).encode()).hexdigest()[:16]


def tables(st: Stack, ref: Stack | None = None, delta=0.5 * um, cache=True):
    CACHE.mkdir(exist_ok=True)
    fn = CACHE / f"nu_{_key(st, ref, delta)}.npz"
    if cache and fn.exists():
        d = np.load(fn)
        return {k: d[k] for k in d.files}
    xs, ys, fixed, conds, lab = build_grid(st, ref=ref)
    mats = (st.core, st.prepreg, st.fill)
    ex = np.choose(lab, [m.dk_x for m in mats]).astype(float)
    ey = np.choose(lab, [m.dk_y for m in mats]).astype(float)
    C, D = K.sens(ex, ey, xs, ys, fixed, conds, lab)
    one = np.ones_like(ex)
    C0 = K.capacitance(one, one, xs, ys, fixed, conds)
    L = K.MU0 * K.E0 * np.linalg.inv(C0)
    xs1, ys1, f1, c1, _ = build_grid(st, delta=delta, plane_shift=delta, ref=ref)
    one1 = np.ones((len(ys1) - 1, len(xs1) - 1))
    L1 = K.MU0 * K.E0 * np.linalg.inv(K.capacitance(one1, one1, xs1, ys1, f1, c1))
    Rgeom = (L1 - L) / (K.MU0 * delta)
    out = dict(C=C, C0=C0, L=L, Rgeom=Rgeom, nodes=np.array([len(ys), len(xs)]))
    for (m, a), v in D.items():
        out[f"D{m}{a}"] = v
    if cache:
        np.savez(fn, **out)
    return out


def check_euler(st, tab):
    mats = (st.core, st.prepreg, st.fill)
    Cs = sum(mats[m].dk_x * tab[f"D{m}x"] + mats[m].dk_y * tab[f"D{m}y"] for m in range(3))
    return np.abs(Cs - tab["C"]).max() / np.abs(tab["C"]).max()
