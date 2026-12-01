"""Job lists: 144 LHS samples per set (B4, B12, T2) + nominal and near-nominal repeats."""
import json
from pathlib import Path
import numpy as np
import girdiler as G
import uq

SETS = {"B4": ("bare", 4), "B12": ("bare", 12), "T2": ("tf", 2)}
N = 144
OUT = Path(__file__).resolve().parent.parent / "sonuclar" / "isler"


def job(key, ctx, L, x):
    st, rq = G.to_job(x)
    return dict(key=key, context=ctx, length_in=L, rq=rq, stack=st, ref=G.ref_stack(), x=list(map(float, x)))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    X = uq.lhs_box(N, len(G.NAMES), seed=2026)
    np.save(OUT / "X_lhs.npy", X)
    js = []
    for s, (ctx, L) in SETS.items():
        js.append(job(f"{s}_nom", ctx, L, np.zeros(10)))
        rng = np.random.default_rng(7)
        for k in range(2):
            js.append(job(f"{s}_near{k}", ctx, L, 1e-3 * rng.choice([-1, 1], 10)))
    # interleave the sets so that partial results cover all three
    for i in range(N):
        for s, (ctx, L) in SETS.items():
            js.append(job(f"{s}_{i:03d}", ctx, L, X[i]))
    json.dump(js, open(OUT / "ana.json", "w"), indent=0)
    print(len(js), "jobs")
