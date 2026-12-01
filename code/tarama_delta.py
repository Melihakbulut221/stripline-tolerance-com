"""Sweep of the FEXT metric delta = kC - kL over material and geometry parameters (cheap: ~0.6 s per
cross-section). Grid-exact geometry (multiples of 2.5 um). Results -> ../sonuclar/tarama_delta.json.

Axes (see notlar/03 and notlar/04 for the ranges):
  anisotropy ratio a = Dk_xy/Dk_z of core and prepreg (same a for both)
  fill Dk (resin between and over the traces), isotropic
  resin-rich layer thickness r over the traces
  core/prepreg Dk_z mismatch
  pair edge gap d
"""
import itertools
import json
import sys
import time

import numpy as np

import fext_metrik as MT
import yigin as Y

um = 1e-6
# v0: generic geometry of the first mechanism sweep (sonuclar/tarama_delta.json)
BASE_V0 = dict(h_core=115 * um, h_pp=115 * um, t=15 * um, w=115 * um, s=140 * um, d=305 * um, r=0.0,
               dx=2.5 * um, margin=600 * um)
# v1: 224G host stack of notlar/02 (2x1035 core ~100 um, prepreg ~100 um over 0.5 oz traces,
# W 4.5 mil, S 7 mil -> 92.7 ohm); used for the COM study and the second sweep
BASE = dict(h_core=100 * um, h_pp=117.5 * um, t=17.5 * um, w=115 * um, s=177.5 * um, d=345 * um, r=0.0,
            dx=2.5 * um, margin=600 * um)
RQ = 0.12e-6        # Groiss RMS roughness: 1.51 dB/in at 53.125 GHz for the nominal stack (notlar/02: 1.4-1.6)


def stack(dkz_core, dkz_pp, a_core, a_pp, dk_fill, df=0.0015, df_fill=0.0012, base=None, **geo):
    g = dict(BASE if base is None else base); g.update(geo)
    return Y.Stack(core=Y.Mat(dkz_core * a_core, dkz_core, df), prepreg=Y.Mat(dkz_pp * a_pp, dkz_pp, df),
                   fill=Y.Mat(dk_fill, dk_fill, df_fill), **g)


def point(**kw):
    st = stack(**kw)
    tab = Y.tables(st)
    d, kC, kL = MT.fext_delta(tab)
    return dict(kw, delta=d, kC=kC, kL=kL, zdiff=MT.zdiff(tab), eeff=MT.eps_eff_diff(tab))
