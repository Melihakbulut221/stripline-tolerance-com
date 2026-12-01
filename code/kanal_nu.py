"""Stack sample + length -> victim THRU and two FEXT four-ports (COM port order [src P, dst P,
src N, dst N]), reusing the line model of fext_makale/deneyler/coklu.py (Djordjevic-Sarkar
dielectrics, Wheeler/Groiss conductor, exact 6-conductor chain matrix)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

FEXT = Path(__file__).resolve().parent
sys.path.insert(0, str(FEXT))
import coklu as CO          # noqa: E402
import fext_metrik as MT    # noqa: E402
import yigin_nu as YN       # noqa: E402

F = np.arange(1, 10001) * 10e6      # 10 MHz .. 100 GHz


def build(st, length, rq, ref=None, f=F, tab=None):
    tab = tab if tab is not None else YN.tables(st, ref=ref, cache=False)
    Z, Yv = CO.pul(f, st, tab, rq=rq)
    S = CO.chain_to_s(CO.chain(Z, Yv, length))
    nets = dict(thru=CO.four_port(S, 6, 1, "n", 1, "f"),
                fext0=CO.four_port(S, 6, 0, "n", 1, "f"),
                fext2=CO.four_port(S, 6, 2, "n", 1, "f"))
    return nets, tab


def scalars(tab, nets, f=F):
    """Cheap descriptors: Zdiff, eps_eff, kC-kL, |SDD21| at 26.56/53.125 GHz (dB)."""
    d, kC, kL = MT.fext_delta(tab)
    out = dict(zdiff=MT.zdiff(tab), eeff=MT.eps_eff_diff(tab), dkc=d)
    sdd = CO.sdd21(nets["thru"])
    for fx in (26.5625e9, 53.125e9):
        i = int(np.argmin(abs(f - fx)))
        out[f"il_{fx/1e9:.0f}"] = float(-20 * np.log10(abs(sdd[i])))
    return out
