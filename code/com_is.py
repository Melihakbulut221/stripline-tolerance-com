"""Run COM for a list of stack samples. python com_is.py <jobs.json> [workers]

Each job: {key, context: 'bare'|'tf', length_in, rq, stack: {...Stack kwargs in SI...}}.
  bare : the trace is the whole channel (802.3dj KR config, package A, case 1); victim THRU +
         two FEXT aggressors (neighbouring pairs).
  tf   : the trace is appended at the receive side of the Akinwale 802.3dj CR channel (VendorX,
         22 dB cable) as in fext_makale/deneyler/tf_deney.py; victim + the channel's own five
         aggressors (each through the victim trace) + the trace's two FEXT aggressors.
COM is also run on the victim alone (no crosstalk) so that loss/reflection and crosstalk parts
can be separated. Results -> ../sonuclar/com/<key>.json; touchstone files are deleted.
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

import kanal_nu as KN
import yigin_nu as YN

sys.path.insert(0, str(KN.FEXT))
import coklu as CO       # noqa: E402
import com_kos2 as CK    # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "sonuclar" / "com"
TMP = Path(__file__).resolve().parent.parent / "sonuclar" / "tmp"


def make_stack(s):
    s = dict(s)
    mats = {k: YN.Mat(*s.pop(k)) for k in ("core", "prepreg", "fill")}
    return YN.Stack(**mats, **s)


def nominal_ref(job):
    return make_stack(job["ref"]) if "ref" in job else None


N_THRU = 48   # victim-only COM (for the crosstalk part) only for the first N_THRU main samples


def needs_thru(key):
    tail = key.rsplit("_", 1)[-1]
    return not tail.isdigit() or int(tail) < N_THRU


def run_job(job):
    fo = OUT / f"{job['key']}.json"
    if fo.exists():
        return job["key"], json.load(open(fo))
    st = make_stack(job["stack"])
    t0 = time.time()
    nets, tab = KN.build(st, job["length_in"] * YN.IN, job["rq"], ref=nominal_ref(job))
    res = dict(job=job, scal={k: float(v) for k, v in KN.scalars(tab, nets).items()})
    d = TMP / job["key"]
    d.mkdir(parents=True, exist_ok=True)
    f = KN.F
    files = {}

    def w(name, S):
        files[name] = str(CO.write_s4p(d / f"{name}.s4p", f, S))

    if job["context"] == "bare":
        for k in ("thru", "fext0", "fext2"):
            w(k, nets[k])
        fx, nx = [files["fext0"], files["fext2"]], []
    elif job["context"] == "tf":
        sys.path.insert(0, str(KN.FEXT))
        import tf_deney as TF
        thru_tf = TF.load_tf("thru1", f)
        w("thru", TF.casc(thru_tf, nets["thru"], f))
        for x in TF.XT:
            w(x, TF.casc(TF.load_tf(x, f), nets["thru"], f))
        w("fext0", TF.casc(thru_tf, nets["fext0"], f))
        w("fext2", TF.casc(thru_tf, nets["fext2"], f))
        fx = [files[x] for x in TF.XT if "Fext" in x] + [files["fext0"], files["fext2"]]
        nx = [files[x] for x in TF.XT if "Next" in x]
    else:
        raise ValueError(job["context"])
    res["t_build"] = time.time() - t0
    if needs_thru(job["key"]):
        t = time.time()
        v, out, _ = CK.run(files["thru"], workdir=d)
        res["thru"] = v; res["thru"]["t"] = time.time() - t
    else:
        res["thru"] = None
    t = time.time()
    v, out, _ = CK.run(files["thru"], fext=fx, nxt=nx, workdir=d)
    res["xt"] = v; res["xt"]["t"] = time.time() - t
    if "sw_" in job["key"]:      # sweeps keep the SiCoPR log (chosen equaliser settings)
        res["xt_log"] = out[-6000:]
    if "eq_" in job["key"]:      # equaliser-search trace: every CTLE line (running best FOM per g_dc)
        res["xt_ctle"] = [l.strip() for l in out.splitlines() if l.strip().startswith("CTLE")]
    shutil.rmtree(d, ignore_errors=True)
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(fo, "w"), indent=1, default=float)
    return job["key"], res


if __name__ == "__main__":
    js = json.load(open(sys.argv[1]))
    nw = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    t0 = time.time()
    with ProcessPoolExecutor(nw) as ex:
        futs = {ex.submit(run_job, j): j["key"] for j in js}
        for i, fu in enumerate(as_completed(futs)):
            try:
                k, r = fu.result()
                print(f"[{i+1}/{len(js)}] {k} COM={r['xt']['COM_dB']:.3f} thru={(r['thru'] or {}).get('COM_dB', float('nan')):.3f} "
                      f"Z={r['scal']['zdiff']:.2f} t={time.time()-t0:.0f}s", flush=True)
            except Exception as e:
                print(f"[{i+1}/{len(js)}] {futs[fu]} FAILED {e!r}", flush=True)
