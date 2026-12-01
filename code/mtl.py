"""Two-conductor (coupled pair) transmission-line cascades in chain-matrix form, and conversion to
single-ended 4-port S-parameters in the 1->2 / 3->4 port convention used by IEEE 802.3 COM tools.

Per-unit-length matrices are 2x2 at each frequency: Z = R + j w L, Y = G + j w C.
The chain matrix of a uniform segment of length l is Phi = expm(M l), M = [[0, -Z], [-Y, 0]],
mapping [V(0); I(0)] to [V(l); I(l)] (I flowing in +z).
"""
from __future__ import annotations

import numpy as np

MU0 = 4e-7 * np.pi
E0 = 8.8541878128e-12


def seg_chain(Z, Y, length):
    """Z, Y: (nf, 2, 2) complex. Returns Phi (nf, 4, 4) via eigen-decomposition of Z@Y (modal).
    Uses V-modes T: Z Y T = T diag(g^2). Then (exact for any 2x2 Z, Y):
      Phi11 = T cosh(gl) T^-1
      Phi12 = -T sinh(gl) g^-1 T^-1 Z
      Phi21 = -Y T sinh(gl) g^-1 T^-1          (Y T sinh/g T^-1 = T^-1-weighted form below)
      Phi22 = Y T cosh(gl) T^-1 Y^-1
    """
    ZY = Z @ Y
    g2, T = np.linalg.eig(ZY)
    g = np.sqrt(g2)
    g = np.where(g.real < 0, -g, g)              # decaying root
    Ti = np.linalg.inv(T)
    gl = g * length
    ch = np.cosh(gl)
    sh_g = np.sinh(gl) / g
    sh_xg = np.sinh(gl) * g
    D = lambda v: v[..., :, None] * np.eye(2)[None]
    P11 = T @ D(ch) @ Ti
    P12 = -(T @ D(sh_g) @ Ti) @ Z
    # Phi21 = -Y T sinh(gl)/g T^-1 ; use identity Y (T f(g^2) T^-1) = (Y T) f (T^-1)
    P21 = -Y @ (T @ D(sh_g) @ Ti)
    P22 = Y @ (T @ D(ch) @ Ti) @ np.linalg.inv(Y)
    Phi = np.empty(Z.shape[:-2] + (4, 4), complex)
    Phi[..., :2, :2] = P11; Phi[..., :2, 2:] = P12
    Phi[..., 2:, :2] = P21; Phi[..., 2:, 2:] = P22
    return Phi


def chain_to_s(Phi, z0=50.0):
    """Chain matrix of a 2-conductor line -> 4-port S, ports [P_near, P_far, N_near, N_far]."""
    P11, P12, P21, P22 = Phi[..., :2, :2], Phi[..., :2, 2:], Phi[..., 2:, :2], Phi[..., 2:, 2:]
    P12i = np.linalg.inv(P12)
    Y11 = -P12i @ P11
    Y12 = P12i
    Y21 = -(P21 - P22 @ P12i @ P11)
    Y22 = -P22 @ P12i
    Yp = np.empty(Phi.shape, complex)
    Yp[..., :2, :2] = Y11; Yp[..., :2, 2:] = Y12; Yp[..., 2:, :2] = Y21; Yp[..., 2:, 2:] = Y22
    I = np.eye(4)[None]
    S = np.linalg.solve(I + z0 * Yp, I - z0 * Yp)     # order [Pn, Nn, Pf, Nf]
    order = [0, 2, 1, 3]                              # -> [Pn, Pf, Nn, Nf]
    return S[..., order, :][..., :, order]


def mixed_mode(S):
    """4-port S in 1->2/3->4 order -> (Sdd21, Scd21, Sdd11). Normalised to 100/25 ohm (z0 = 50)."""
    s = S
    sdd21 = 0.5 * (s[:, 1, 0] - s[:, 1, 2] - s[:, 3, 0] + s[:, 3, 2])
    scd21 = 0.5 * (s[:, 1, 0] - s[:, 1, 2] + s[:, 3, 0] - s[:, 3, 2])
    sdd11 = 0.5 * (s[:, 0, 0] - s[:, 0, 2] - s[:, 2, 0] + s[:, 2, 2])
    return sdd21, scd21, sdd11


def ds_factor(f, f_ref, m1=1e4, m2=1e12):
    """Djordjevic-Sarkar wideband Debye shape, normalised: returns complex g(f) with
    eps(f) = eps_inf + d * g_raw(f); here we return the multiplicative dispersion of the
    *slope* term only, used by `ds_material`."""
    return np.log10((m2 + 1j * f) / (m1 + 1j * f))


def ds_material(f, dk_ref, df_ref, f_ref=10e9, m1=1e4, m2=1e12):
    """Djordjevic-Sarkar model fitted to (Dk, Df) at f_ref. Returns complex relative permittivity
    eps'(f) - j eps''(f) (engineering sign: eps = eps' (1 - j tan d))."""
    Lr = np.log10((m2 + 1j * f_ref) / (m1 + 1j * f_ref))
    # eps = einf + a * log10((m2 + jf)/(m1 + jf));  Im part: -a*Im(L) = -dk*df  (at f_ref)
    a = -(dk_ref * df_ref) / Lr.imag * (-1)   # choose sign so that tan d > 0
    a = dk_ref * df_ref / (-Lr.imag)
    einf = dk_ref - a * Lr.real
    L = np.log10((m2 + 1j * f) / (m1 + 1j * f))
    return einf + a * L


def groiss(f, rq, sigma=5.8e7):
    d = 1.0 / np.sqrt(np.pi * f * MU0 * sigma)
    return 1.0 + np.exp(-(d / (2 * rq)) ** 1.6)


def rs(f, sigma=5.8e7):
    return np.sqrt(np.pi * f * MU0 / sigma)
