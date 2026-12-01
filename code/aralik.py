"""How the ranking depends on the assumed input ranges (exploratory, added after the campaign).
The fitted COM surrogate of each context is re-evaluated with the roughness range narrowed so that the relative
spread of the excess conductor-loss factor (K-1 of the Groiss model) at 53.125 GHz equals the 9 % deviation of the
Huray roughness factor reported by Manukovsky and Shlepnev (scale 0.42: Rq +-12.6 % instead of +-30 %), and, separately,
with the Df lot spread halved (+-7.5 %). "smooth_share" estimates the part of the COM variance the surrogate describes:
var_surrogate / (var_surrogate + LOO_RMSE^2), assuming the rough (equaliser-step) part does not shrink with the ranges.
Only valid inside the sampled box (narrowing, never widening). -> ../sonuclar/aralik.json"""
import json
from pathlib import Path

import numpy as np

import analiz as A
import girdiler as G
import uq

RES = Path(__file__).resolve().parent.parent / "sonuclar"
SCEN = {"base": {}, "rq_meas": {9: 0.42}, "df_half": {8: 0.5}, "both": {9: 0.42, 8: 0.5}}


def main():
    out = {}
    for s in ("B4", "B12", "T2"):
        X, Y, _ = A.load(s)
        m = A.choose(X, Y["COM_xt"])
        out[s] = {}
        for name, sc in SCEN.items():
            w = np.ones(len(G.NAMES))
            for i, f in sc.items():
                w[i] = f
            f = lambda Z, w=w: m(Z * w)
            S1, ST, V, mu, sd = uq.sobol_indices(f, len(G.NAMES), "normal3", n=2 ** 16)
            grp = uq.sobol_groups(f, len(G.NAMES), [G.LOSS, G.GEO_DK], "normal3", n=2 ** 16)
            order = [G.NAMES[i] for i in np.argsort(-ST)[:4]]
            share = sd ** 2 / (sd ** 2 + m.loo_rmse ** 2)
            out[s][name] = dict(ST=ST.tolist(), sd=sd, top4=order, loss_ST=float(grp[0][1]), geo_ST=float(grp[1][1]), smooth_share=share)
            print(f"{s:4s} {name:8s} sd={sd:.3f} share={share:.2f} loss_ST={grp[0][1]:.2f} top4={order} " +
                  " ".join(f"{G.NAMES[i]}={ST[i]:.2f}" for i in np.argsort(-ST)[:4]))
    json.dump(out, open(RES / "aralik.json", "w"), indent=1)


if __name__ == "__main__":
    main()
