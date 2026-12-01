"""Stack + length -> victim THRU, two FEXT (and optionally NEXT) four-port Touchstone files.

Victim = middle pair (1); aggressors = pairs 0 and 2. FEXT: aggressor driven at the near end
(z = 0), victim received at the far end (z = l). NEXT: aggressor driven at the far end (z = l),
victim received at the far end. Port order of every file: [src P, dst P, src N, dst N].
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import coklu as CO
import yigin as Y

F = np.arange(1, 10001) * 10e6         # 10 MHz .. 100 GHz, 10 MHz step (COM interpolates)


def build(st: Y.Stack, length, f=F, rq=0.12e-6):
    tab = Y.tables(st)
    Z, Yv = CO.pul(f, st, tab, rq=rq)
    S = CO.chain_to_s(CO.chain(Z, Yv, length))
    N = 6
    out = dict(
        thru=CO.four_port(S, N, 1, "n", 1, "f"),
        fext0=CO.four_port(S, N, 0, "n", 1, "f"),
        fext2=CO.four_port(S, N, 2, "n", 1, "f"),
        next0=CO.four_port(S, N, 0, "f", 1, "f"),
        next2=CO.four_port(S, N, 2, "f", 1, "f"),
    )
    return out, tab


def write_all(folder, st, length, f=F, rq=0.12e-6, meta=None):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    nets, tab = build(st, length, f, rq)
    files = {}
    for k, S in nets.items():
        files[k] = str(CO.write_s4p(folder / f"{k}.s4p", f, S))
    m = dict(meta or {})
    m.update(length=length, files=files)
    json.dump(m, open(folder / "meta.json", "w"), indent=1, default=str)
    return files, nets, tab
