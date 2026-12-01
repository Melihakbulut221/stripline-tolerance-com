"""Run SiCoPR (IEEE 802.3dj COM, Python port) on a THRU with optional FEXT/NEXT aggressors.

python -m sicopr <config.xlsx> <thru.s4p> [--fext f1.s4p ...] [--next n1.s4p ...]
"""
from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY = Path(os.environ.get("COM_PYTHON", ROOT / "scholar_makale" / "araclar" / ".venv" / "bin" / "python"))
CONFIG = Path(os.environ.get(
    "COM_CONFIG",
    ROOT / "scholar_makale" / "araclar" / "dis" / "SiCoPR" / "examples" / "akinwale_CR_22dB_VendorX"
    / "config_com_dj_200G_CAKR_178_PKGA_06_2_2025__Case1.xlsx"))
KEYS = ("COM_dB", "VEO_mV", "VEC_dB", "FOM_ILD", "ICN_mV", "ERL_dB")


def run(thru, fext=(), nxt=(), workdir=None, config=CONFIG, timeout=7200):
    thru = Path(thru).resolve()
    fext = [Path(x).resolve() for x in fext]
    nxt = [Path(x).resolve() for x in nxt]
    workdir = Path(workdir or thru.parent).resolve()
    cmd = [str(PY), "-m", "sicopr", str(config), str(thru)]
    if fext:
        cmd += ["--fext", *map(str, fext)]
    if nxt:
        cmd += ["--next", *map(str, nxt)]
    p = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True, timeout=timeout)
    out = p.stdout + p.stderr
    vals = {}
    for k in KEYS:
        m = re.findall(rf"^\s*{k}\s*=\s*([-\d.eE+]+)", out, re.M)
        if m:
            vals[k] = float(m[-1])
    if "COM_dB" not in vals:
        raise RuntimeError(f"COM not found for {thru}:\n{out[-3000:]}")
    return vals, out, cmd
