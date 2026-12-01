"""V3 / H6: direct Saltelli-Jansen Sobol indices of IL@53.125 GHz (4-in trace) on the full model
(cross-section + 6-conductor line at two frequencies), normal3 law, n base samples.
-> ../sonuclar/v_saltelli_il.json"""
import json, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import girdiler as G, uq, kanal_nu as KN, com_is as C, yigin_nu as YN

FR = np.array([26.5625e9, 53.125e9])
REF = None


def il(x):
    st, rq = G.to_job(x)
    s = C.make_stack(st); ref = C.make_stack(G.ref_stack())
    tab = YN.tables(s, ref=ref, cache=False)
    nets, _ = KN.build(s, 4 * YN.IN, rq, f=FR, tab=tab)
    sdd = KN.CO.sdd21(nets["thru"])
    return float(-20 * np.log10(abs(sdd[1])))


if __name__ == "__main__":
    n = int(sys.argv[1]); nw = int(sys.argv[2])
    d = len(G.NAMES); rng = np.random.default_rng(42)
    A, B = uq.sample(n, d, "normal3", rng), uq.sample(n, d, "normal3", rng)
    pts = [A, B] + [np.where(np.arange(d) == i, B, A) for i in range(d)]
    P = np.vstack(pts)
    t0 = time.time()
    with ProcessPoolExecutor(nw) as ex:
        y = np.array(list(ex.map(il, P, chunksize=16)))
    Y = y.reshape(d + 2, n)
    np.save("../sonuclar/v_saltelli_il_Y.npy", Y)
    Y = Y - Y[:2].mean()                 # centred estimator (uncentred S1 fails when mean >> sd)
    fA, fB = Y[0], Y[1]
    V = np.var(np.concatenate([fA, fB]))
    S1 = [float(np.mean(fB * (Y[2 + i] - fA)) / V) for i in range(d)]
    ST = [float(0.5 * np.mean((fA - Y[2 + i]) ** 2) / V) for i in range(d)]
    # bootstrap of the direct estimator
    bs = []
    for b in range(500):
        k = rng.integers(0, n, n)
        Vb = np.var(np.concatenate([fA[k], fB[k]]))
        bs.append([np.mean(fB[k] * (Y[2 + i][k] - fA[k])) / Vb for i in range(d)] +
                  [0.5 * np.mean((fA[k] - Y[2 + i][k]) ** 2) / Vb for i in range(d)])
    bs = np.array(bs)
    out = dict(n=n, estimator="centred", S1=S1, ST=ST, mean=float(y[:n].mean()), sd=float(fA.std()), t=time.time() - t0,
               ci_lo=np.percentile(bs, 2.5, 0).tolist(), ci_hi=np.percentile(bs, 97.5, 0).tolist())
    json.dump(out, open("../sonuclar/v_saltelli_il.json", "w"), indent=1)
    print(json.dumps(dict(S1=np.round(S1, 3).tolist(), ST=np.round(ST, 3).tolist(), t=out["t"])))
