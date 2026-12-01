"""Pair-level (differential) coupling metrics from the 6x6 L and C."""
import numpy as np

C_LIGHT = 299792458.0


def diff_basis(n_pairs=3):
    T = np.zeros((n_pairs, 2 * n_pairs))
    for k in range(n_pairs):
        T[k, 2 * k], T[k, 2 * k + 1] = 1.0, -1.0
    return T


def pair_LC(tab):
    """Differential-mode L and C between pairs, others' common modes left free (voltage basis
    v_d = v_P - v_N, current basis i_d = (i_P - i_N)/2)."""
    T = diff_basis(tab["C"].shape[0] // 2)
    # V = T^T? use: per pair, V_d = V_P - V_N, I_d = (I_P - I_N)/2  ->  L_d = T L T^T / 2, C_d = T C T^T / 2
    Ld = T @ tab["L"] @ T.T / 2
    Cd = T @ tab["C"] @ T.T / 2
    return Ld, Cd


def fext_delta(tab, v=1, a=0):
    """delta = kC - kL with kC = -Cd[v,a]/Cd[v,v], kL = Ld[v,a]/Ld[v,v].
    Weak-coupling far-end coefficient (time domain): FEXT(t) = -(l/2v) (kC - kL) dV/dt... we report
    delta itself (dimensionless); it is 0 for a homogeneous isotropic dielectric."""
    Ld, Cd = pair_LC(tab)
    kC = -Cd[v, a] / Cd[v, v]
    kL = Ld[v, a] / Ld[v, v]
    return kC - kL, kC, kL


def eps_eff_diff(tab, v=1):
    Ld, Cd = pair_LC(tab)
    return Ld[v, v] * Cd[v, v] * C_LIGHT ** 2


def zdiff(tab, v=1):
    Ld, Cd = pair_LC(tab)
    return 2 * np.sqrt(Ld[v, v] / Cd[v, v])
