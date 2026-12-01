"""COM penalty of host-trace FEXT inside a margin-limited Task Force channel (added after review).

The 802.3dj CR channel of Akinwale et al. (Tx PCB 4 dB + OSFP + 22 dB cable + OSFP + Rx PCB 4 dB,
VendorX; COM 3.507 dB with its five crosstalk aggressors) is extended at the receive side by the
coupled stripline of this study (length L):
  victim THRU      = TF thru  -> our THRU
  TF aggressors    = TF xtalk -> our THRU   (they still reach the receiver through the victim trace)
  our aggressors   = TF thru  -> our FEXT   (two neighbours, launched through their own TF channel)
Baseline: THRU + 5 TF aggressors.  Test: baseline + 2 trace FEXT aggressors.
Results: ../sonuclar/tf/<key>/{meta.json, com.json}.
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import skrf as rf

import com_kos2 as CK
import coklu as CO
import is_listesi2 as IL
import kanal as KA
import tarama_delta as TD
import yigin as Y

TF = Path(os.environ.get("TF_DIR", Path(__file__).resolve().parent / "akinwale_3dj_01_2311"))
PFX = "Tx_PCB_4dB_OSFP_22dB_OSFP_4dB_PCB_Rx_TP0_TP5_VendorX_"
XT = ["xtalk1_Fext", "xtalk2_Fext", "xtalk3_Fext", "xtalk4_Next", "xtalk5_Next"]
OUT = Path(__file__).resolve().parent.parent / "sonuclar" / "tf"
um = 1e-6
ORDER = [0, 2, 1, 3]       # COM order [P_in, P_out, N_in, N_out] <-> skrf cascade order [in.., out..]


def to_cascade(S):
    return S[..., ORDER, :][..., :, ORDER]


def load_tf(name, f):
    n = rf.Network(str(TF / f"{PFX}{name}.s4p"))
    assert np.allclose(n.f[1:], f)          # TF grid is 0..100 GHz in 10 MHz steps, ours starts at 10 MHz
    return n.s[1:]


def casc(Sa, Sb, f):
    a = rf.Network(frequency=rf.Frequency.from_f(f, unit="hz"), s=to_cascade(Sa), z0=50)
    b = rf.Network(frequency=rf.Frequency.from_f(f, unit="hz"), s=to_cascade(Sb), z0=50)
    return to_cascade((a ** b).s)


def run_job(job):
    d = OUT / job["key"]
    if (d / "com.json").exists():
        return job["key"], json.load(open(d / "com.json"))
    d.mkdir(parents=True, exist_ok=True)
    f = KA.F
    st = TD.stack(**job["stack"])
    nets, tab = KA.build(st, job["length_in"] * Y.IN)
    thru_tf = load_tf("thru1", f)
    files = {}
    def w(name, S):
        files[name] = str(CO.write_s4p(d / f"{name}.s4p", f, S))
    w("thru", casc(thru_tf, nets["thru"], f))
    for x in XT:
        w(x, casc(load_tf(x, f), nets["thru"], f))
    w("fext0", casc(thru_tf, nets["fext0"], f))
    w("fext2", casc(thru_tf, nets["fext2"], f))
    fx_tf = [files[x] for x in XT if "Fext" in x]; nx_tf = [files[x] for x in XT if "Next" in x]
    res = {}
    t = time.time()
    v, out, cmd = CK.run(files["thru"], fext=fx_tf, nxt=nx_tf, workdir=d)
    res["base"] = v; res["base"]["t"] = time.time() - t
    (d / "log_base.txt").write_text(" ".join(cmd) + "\n" + out[-3000:])
    t = time.time()
    v, out, cmd = CK.run(files["thru"], fext=fx_tf + [files["fext0"], files["fext2"]], nxt=nx_tf, workdir=d)
    res["test"] = v; res["test"]["t"] = time.time() - t
    (d / "log_test.txt").write_text(" ".join(cmd) + "\n" + out[-3000:])
    res["dCOM"] = res["test"]["COM_dB"] - res["base"]["COM_dB"]
    json.dump(dict(job=job), open(d / "meta.json", "w"), indent=1, default=str)
    json.dump(res, open(d / "com.json", "w"), indent=1)
    for p in d.glob("*.s4p"):
        p.unlink()
    return job["key"], res


def jobs():
    out = []
    for name in ("iso", "fill", "fill75", "nom", "a112"):
        for dg in (230, 345):
            for L in (2, 4):
                s = dict(IL.stacks()[name]); s["d"] = dg * um
                out.append(dict(key=f"{name}_d{dg}_L{L}", stack=s, length_in=L))
    return out


if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    js = jobs()
    t0 = time.time()
    with ProcessPoolExecutor(nw) as ex:
        futs = {ex.submit(run_job, j): j["key"] for j in js}
        for i, fu in enumerate(as_completed(futs)):
            try:
                k, r = fu.result()
                print(f"[{i+1}/{len(js)}] {k} dCOM={r['dCOM']:+.3f} base={r['base']['COM_dB']:.3f} t={time.time()-t0:.0f}s", flush=True)
            except Exception as e:
                print(f"[{i+1}/{len(js)}] {futs[fu]} FAILED {e!r}", flush=True)
