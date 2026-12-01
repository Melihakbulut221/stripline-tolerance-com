"""N-conductor uniform line: per-unit-length Z, Y over frequency, chain matrix, 2N-port S, and the
four-port THRU / FEXT / NEXT files in the 1->2 / 3->4 port order used by IEEE 802.3 COM tools.

Dielectric: every material m has a Djordjevic-Sarkar dispersion e_m(f) (normalised to 1 - j Df at
f_ref); Y(f) = j w sum_{m,a} Dk_{m,a} e_m(f) D_{m,a}, where D are the exact capacitance
sensitivities from kesit_an.sens (sum_m Dk_m D_m = C at f_ref). Conductor: Wheeler incremental
inductance with Groiss roughness, as in the fiber-weave study.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import importlib.util as _iu
_local = Path(__file__).with_name("mtl.py")       # release: copied next to this file
_spec = _iu.spec_from_file_location(
    "fw_mtl", _local if _local.exists() else
    Path(__file__).resolve().parent / "mtl.py")
M = _iu.module_from_spec(_spec); _spec.loader.exec_module(M)   # ds_material, groiss, rs (fiber-weave study)


def ds_norm(f, dk, df, f_ref=10e9):
    e = M.ds_material(f, dk, df, f_ref)
    return e / dk


def pul(f, st, tab, rq=0.2e-6, sigma=5.8e7, f_ref=10e9):
    w = 2 * np.pi * f
    mats = (st.core, st.prepreg, st.fill)
    N = tab["C"].shape[0]
    Yc = np.zeros((len(f), N, N), complex)
    for m, mat in enumerate(mats):
        if f"D{m}x" not in tab:
            continue
        e = ds_norm(f, 0.5 * (mat.dk_x + mat.dk_y), mat.df, f_ref)          # complex, 1 - j df at f_ref
        Cm = mat.dk_x * tab[f"D{m}x"] + mat.dk_y * tab[f"D{m}y"]
        Yc += e[:, None, None] * Cm[None]
    Y = 1j * w[:, None, None] * Yc
    g = M.groiss(f, rq, sigma)
    R = (M.rs(f, sigma) * g)[:, None, None] * tab["Rgeom"][None]
    Lint = (M.rs(f, sigma) / w)[:, None, None] * tab["Rgeom"][None]           # smooth-copper internal L
    Z = R + 1j * w[:, None, None] * (tab["L"][None] + Lint)
    return Z, Y


def chain(Z, Y, length):
    """Exact chain matrix of a uniform N-conductor line: [V(0); I(0)] -> [V(l); I(l)]."""
    N = Z.shape[-1]
    g2, T = np.linalg.eig(Z @ Y)
    g = np.sqrt(g2)
    g = np.where(g.real < 0, -g, g)
    Ti = np.linalg.inv(T)
    gl = g * length
    E = np.eye(N)[None]
    D = lambda v: v[..., :, None] * E
    ch = T @ D(np.cosh(gl)) @ Ti
    shg = T @ D(np.sinh(gl) / g) @ Ti
    P = np.empty(Z.shape[:-2] + (2 * N, 2 * N), complex)
    P[..., :N, :N] = ch
    P[..., :N, N:] = -shg @ Z
    P[..., N:, :N] = -Y @ shg
    P[..., N:, N:] = Y @ ch @ np.linalg.inv(Y)
    return P


def chain_to_s(P, z0=50.0):
    """2N-port S, port order [near 0..N-1, far 0..N-1], all ports z0 (single-ended)."""
    N = P.shape[-1] // 2
    P11, P12, P21, P22 = P[..., :N, :N], P[..., :N, N:], P[..., N:, :N], P[..., N:, N:]
    P12i = np.linalg.inv(P12)
    Yp = np.empty(P.shape, complex)
    Yp[..., :N, :N] = -P12i @ P11
    Yp[..., :N, N:] = P12i
    Yp[..., N:, :N] = -(P21 - P22 @ P12i @ P11)
    Yp[..., N:, N:] = -P22 @ P12i
    I = np.eye(2 * N)[None]
    return np.linalg.solve(I + z0 * Yp, I - z0 * Yp)


def four_port(S, N, src_pair, src_end, dst_pair, dst_end):
    """Sub-network in COM order [src P, dst P, src N, dst N] (other ports matched).
    pair k = conductors (2k, 2k+1); end 'n' = near (z=0), 'f' = far (z=l)."""
    idx = lambda c, e: c + (0 if e == "n" else N)
    ports = [idx(2 * src_pair, src_end), idx(2 * dst_pair, dst_end),
             idx(2 * src_pair + 1, src_end), idx(2 * dst_pair + 1, dst_end)]
    return S[..., ports, :][..., :, ports]


def sdd21(S4):
    s = S4
    return 0.5 * (s[:, 1, 0] - s[:, 1, 2] - s[:, 3, 0] + s[:, 3, 2])


def sdd11(S4):
    s = S4
    return 0.5 * (s[:, 0, 0] - s[:, 0, 2] - s[:, 2, 0] + s[:, 2, 2])


def write_s4p(fn, f, S, z0=50.0):
    import skrf as rf
    nw = rf.Network(frequency=rf.Frequency.from_f(f, unit="hz"), s=S, z0=z0)
    nw.write_touchstone(str(Path(fn).with_suffix("")), form="ri")
    return Path(fn).with_suffix(".s4p")


def modal(f0, st, tab):
    """Differential-mode characteristics of the victim pair at one frequency (lossless):
    Zdiff from the 2x2 victim sub-block (others grounded), and the quasi-TEM eigen-velocities."""
    C = tab["C"]; L = tab["L"]
    v = [2, 3]
    Cv, Lv = C[np.ix_(v, v)], L[np.ix_(v, v)]
    a = np.array([1, -1]) / np.sqrt(2)
    Zd = 2 * np.sqrt((a @ Lv @ a) / (a @ Cv @ a))
    return Zd
