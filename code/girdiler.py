"""Tolerance inputs: x in [-1, 1]^10 -> stack kwargs (SI) and Groiss Rq. See notlar/03_hipotezler.md."""
from __future__ import annotations

import numpy as np

um = 1e-6
NAMES = ["dw", "u", "t", "h_core", "h_pp", "RC", "dk_core", "dk_pp", "df", "rq"]
LABELS = [r"$\Delta w$", r"$u$", r"$t$", r"$h_c$", r"$h_p$", r"RC", r"$D_{k,c}$", r"$D_{k,p}$", r"$D_f$", r"$R_q$"]
LOSS = [8, 9]
GEO_DK = [0, 1, 2, 3, 4, 5, 6, 7]

NOM = dict(w=115 * um, u=5 * um, t=16 * um, h_core=100 * um, h_pp=117.5 * um, r=7.5 * um,
           pitch_s=292.5 * um, pitch_d=460 * um,
           dkz_core=3.09, dkz_pp=2.97, a=1.05, dk_fill=2.78, df=0.0015, df_fill=0.0012, rq=0.12e-6)
HALF = dict(dw=12.7 * um, u=4 * um, t=3.5 * um, h_core=10 * um, h_pp=0.05, RC=3.0,
            dk_core=0.025, dk_pp=0.025, df=0.15, rq=0.30)


def to_job(x, nom=NOM):
    x = dict(zip(NAMES, np.asarray(x, float)))
    dRC = HALF["RC"] * x["RC"]
    h_pp = nom["h_pp"] * (1 + HALF["h_pp"] * x["h_pp"]) * (1 + 0.033 * dRC)
    dkc = nom["dkz_core"] * (1 + HALF["dk_core"] * x["dk_core"])
    dkp = (nom["dkz_pp"] - 0.016 * dRC) * (1 + HALF["dk_pp"] * x["dk_pp"])
    fdf = 1 + HALF["df"] * x["df"]
    dfp = nom["df"] * fdf * (1 - 0.025 * dRC)       # Isola Tachyon 100G 1078: Df falls ~2.4 %/pt of RC
    stack = dict(core=[dkc * nom["a"], dkc, nom["df"] * fdf], prepreg=[dkp * nom["a"], dkp, dfp],
                 fill=[nom["dk_fill"], nom["dk_fill"], nom["df_fill"] * fdf],
                 w=nom["w"] + HALF["dw"] * x["dw"], u=nom["u"] + HALF["u"] * x["u"],
                 t=nom["t"] + HALF["t"] * x["t"], h_core=nom["h_core"] + HALF["h_core"] * x["h_core"],
                 h_pp=h_pp, r=nom["r"], pitch_s=nom["pitch_s"], pitch_d=nom["pitch_d"])
    rq = nom["rq"] * (1 + HALF["rq"] * x["rq"])
    return stack, rq


def ref_stack():
    return to_job(np.zeros(len(NAMES)))[0]
