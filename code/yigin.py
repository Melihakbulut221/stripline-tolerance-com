"""Layered stripline stack-up with three edge-coupled differential pairs -> per-unit-length tables.

Cross-section (y up, ground planes at y = 0 and y = b):
  core     0 .. h_core                       material 0 (eps_x, eps_y, Df)
  traces   h_core .. h_core + t              copper; gaps between traces filled by material 2
  fill     h_core + t .. h_core + t + r      resin-rich layer over the traces, material 2
  prepreg  .. b = h_core + h_pp              material 1
h_pp is the pressed prepreg thickness measured from the core surface (it includes t and r).
Optionally a resin-rich skin of thickness r_core at the top of the core (material 2).

Six traces: aggressor pair A1 (0, 1), victim (2, 3), aggressor pair A2 (4, 5); w = trace width,
s = gap inside a pair, d = edge gap between neighbouring pairs.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, asdict, field
from pathlib import Path

import numpy as np

import kesit_an as K

MIL = 25.4e-6
IN = 25.4e-3
CACHE = Path(__file__).with_name("onbellek")


@dataclass
class Mat:
    dk_x: float           # in-plane Dk at f_ref
    dk_y: float           # through-thickness Dk at f_ref
    df: float             # loss tangent at f_ref (both axes)


@dataclass
class Stack:
    core: Mat
    prepreg: Mat
    fill: Mat
    h_core: float = 4.5 * MIL
    h_pp: float = 4.5 * MIL
    t: float = 0.6 * MIL
    r: float = 0.0         # resin-rich layer over the traces
    r_core: float = 0.0    # resin-rich skin at the core surface (under the traces)
    w: float = 4.5 * MIL
    s: float = 5.5 * MIL
    d: float = 15.0 * MIL
    npairs: int = 3
    dx: float = 2.5e-6
    margin: float = 0.8e-3  # lateral distance from outer trace edges to the grounded side walls

    @property
    def b(self):
        return self.h_core + self.h_pp

    def traces(self, shrink=0.0):
        xs, x = [], self.margin
        for p in range(self.npairs):
            xs.append((x + shrink, self.w - 2 * shrink)); x += self.w + self.s
            xs.append((x + shrink, self.w - 2 * shrink)); x += self.w + (self.d if p < self.npairs - 1 else 0)
        return xs, x + self.margin


def _key(*objs):
    def conv(o):
        return asdict(o) if hasattr(o, "__dataclass_fields__") else o
    return hashlib.sha1(json.dumps([conv(o) for o in objs], sort_keys=True, default=str).encode()).hexdigest()[:16]


def geometry(st: Stack):
    tr, X = st.traces()
    fixed, conds, Xc, Yc = K.grid(st.dx, st.b, tr, st.t, st.h_core, X)
    lab = np.ones(Xc.shape, int)                                   # prepreg
    lab[Yc < st.h_core] = 0                                        # core
    lab[(Yc >= st.h_core) & (Yc < st.h_core + st.t + st.r)] = 2    # trace level + resin-rich layer
    if st.r_core > 0:
        lab[(Yc >= st.h_core - st.r_core) & (Yc < st.h_core)] = 2
    return fixed, conds, Xc, Yc, lab


def eps_maps(st: Stack, lab):
    mats = (st.core, st.prepreg, st.fill)
    ex = np.choose(lab, [m.dk_x for m in mats]).astype(float)
    ey = np.choose(lab, [m.dk_y for m in mats]).astype(float)
    return ex, ey


def tables(st: Stack, verbose=False):
    """C (real, f_ref), sensitivities D[(m, axis)], L, C0, Wheeler R geometry. Cached."""
    CACHE.mkdir(exist_ok=True)
    fn = CACHE / f"yig_{_key(st)}.npz"
    if fn.exists():
        d = np.load(fn)
        return {k: d[k] for k in d.files}
    fixed, conds, Xc, Yc, lab = geometry(st)
    ex, ey = eps_maps(st, lab)
    C, D = K.sens(ex, ey, fixed, conds, lab)
    one = np.ones_like(ex)
    C0 = K.capacitance(one, one, fixed, conds)
    L = K.MU0 * K.E0 * np.linalg.inv(C0)
    # Wheeler incremental inductance: traces shrink and planes recede by one cell (vacuum)
    tr1, X1 = st.traces(shrink=st.dx)
    tr1 = [(x + 0.0, w) for x, w in tr1]
    f1, c1, X1c, _ = K.grid(st.dx, st.b + 2 * st.dx, [(x, w) for x, w in tr1], st.t - 2 * st.dx,
                            st.h_core + 2 * st.dx, X1)
    one1 = np.ones(X1c.shape)
    L1 = K.MU0 * K.E0 * np.linalg.inv(K.capacitance(one1, one1, f1, c1))
    Rgeom = (L1 - L) / (K.MU0 * st.dx)
    out = dict(C=C, C0=C0, L=L, Rgeom=Rgeom)
    for (m, a), v in D.items():
        out[f"D{m}{a}"] = v
    np.savez(fn, **out)
    return out


def check_euler(st: Stack, tab):
    """sum_m eps_m D_m should reproduce C exactly."""
    mats = (st.core, st.prepreg, st.fill)
    Cs = np.zeros_like(tab["C"])
    for m in range(3):
        if f"D{m}x" in tab:
            Cs += mats[m].dk_x * tab[f"D{m}x"] + mats[m].dk_y * tab[f"D{m}y"]
    return np.abs(Cs - tab["C"]).max() / np.abs(tab["C"]).max()
