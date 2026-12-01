"""Numbers for the paper from the result files -> makale/sayilar.tex (macros), makale/tablo_sobol.tex,
makale/tablo_kose.tex. Missing inputs print as '--' so the paper compiles at any stage."""
import json
from pathlib import Path

import numpy as np

import analiz as A
import girdiler as G

R = Path(__file__).resolve().parent.parent
RES, PAP = R / "sonuclar", R / "makale"
CN = {"B4": "Bfour", "B12": "Btwelve", "T2": "Ttwo"}
CT = {"B4": "Bare 4\\,in", "B12": "Bare 12\\,in", "T2": "TF + 2\\,in"}
IN = {n: n.replace("_", "") for n in G.NAMES}


def ld(f):
    f = RES / f
    return json.load(open(f)) if f.exists() else {}


def f2(v, d=2):
    return "--" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f"{v:.{d}f}"


def main():
    an, ko, h6 = ld("analiz.json"), ld("koseler.json"), ld("v_saltelli_il.json")
    mac = {}
    for s, c in CN.items():
        if s not in an:
            continue
        o = an[s]; x = o["COM_xt"]; n3 = x["normal3"]
        lo, hi = np.array(x.get("boot_lo", [np.nan] * 24)), np.array(x.get("boot_hi", [np.nan] * 24))
        mac.update({f"{c}N": str(o["n"]), f"{c}P": str(x["p"]), f"{c}Qtwo": f2(x["q2"]), f"{c}Loo": f2(x["loo_rmse"], 3),
                    f"{c}Mean": f2(n3["mean"]), f"{c}Sd": f2(n3["sd"], 3), f"{c}SdU": f2(x["uniform"]["sd"], 3),
                    f"{c}SumSone": f2(n3["sumS1"]), f"{c}LossST": f2(n3["loss"][1]), f"{c}GeoST": f2(n3["geo"][1]),
                    f"{c}LossLo": f2(lo[21]), f"{c}LossHi": f2(hi[21]), f"{c}GeoLo": f2(lo[23]), f"{c}GeoHi": f2(hi[23]),
                    f"{c}HfiveR": f2(o["H5"]["loo_r2"]), f"{c}HfiveZ": f2(o["H5_z_only"]), f"{c}HfiveIL": f2(o["H5_il_only"]),
                    f"{c}ThruQtwo": f2(o["COM_thru"]["q2"]), f"{c}ThruLoss": f2(o["COM_thru"]["normal3"]["loss"][1]),
                    f"{c}ThruSd": f2(o["COM_thru"]["normal3"]["sd"], 3), f"{c}XtSd": f2(o["dXT"]["normal3"]["sd"], 3)})
        rank = np.argsort(-np.array(n3["ST"]))
        mac[f"{c}DwRank"] = str(int(np.where(rank == 0)[0][0]) + 1)
        for k in ("il_27", "il_53", "zdiff"):
            mac[f"{c}{k.replace('_', '').replace('27', 'A').replace('53', 'B')}Sd"] = f2(o[k]["normal3"]["sd"], 2)
        X, Y, _ = A.load(s)
        nom = json.load(open(RES / "com" / f"{s}_nom.json"))["xt"]["COM_dB"]
        near = [json.load(open(RES / "com" / f"{s}_near{k}.json"))["xt"]["COM_dB"] for k in (0, 1)]
        mac[f"{c}Nom"] = f2(nom); mac[f"{c}Jit"] = f2(max(abs(v - nom) for v in near), 3)
        mac[f"{c}Min"] = f2(float(np.min(Y["COM_xt"]))); mac[f"{c}Max"] = f2(float(np.max(Y["COM_xt"])))
        if s in ko:
            k = ko[s]
            mac.update({f"{c}KW": f2(k["pred_worst"]), f"{c}KB": f2(k["pred_best"]), f"{c}Qlow": f2(k["quant"]["normal3"]["q001"]),
                        f"{c}QlowU": f2(k["quant"]["uniform"]["q001"]),
                        f"{c}KWreal": f2(k.get("real", {}).get("worst")), f"{c}KBreal": f2(k.get("real", {}).get("best")),
                        f"{c}Hfour": f2(k.get("H4_margin_real", k["H4_margin_normal3"]))})
    if h6 and "B4" in an:
        p = an["B4"]["il_53"]["normal3"]
        diff = np.abs(np.r_[np.array(h6["S1"]) - p["S1"], np.array(h6["ST"]) - p["ST"]])
        mac["HsixMax"] = f2(float(diff.max()), 3); mac["HsixN"] = str(h6["n"])
        mac["HsixEvals"] = str(h6["n"] * (len(G.NAMES) + 2)); mac["HsixRqST"] = f2(h6["ST"][9])
        mac["HsixPceRqST"] = f2(p["ST"][9])
        ay = ld("h6_ayrim.json")
        if ay:
            mac["HsixSame"] = f2(ay["same_design_maxdiff"], 3); mac["HsixInCI"] = str(ay["pce_in_ci"])
            mac["HsixRmse"] = f2(ay["rmse_design"], 3)
        mac["HsixRqSone"] = f2(h6["S1"][9]); mac["HsixPceRqSone"] = f2(p["S1"][9])
        mac["HsixRqLo"] = f2(h6["ci_lo"][9]); mac["HsixRqHi"] = f2(h6["ci_hi"][9])
        h6["pce_S1"], h6["pce_ST"], h6["max_abs_diff"] = p["S1"], p["ST"], float(diff.max())
        json.dump(h6, open(RES / "v_saltelli_il.json", "w"), indent=1)
    for c in CN.values():                       # placeholders for results not yet available
        for k in ("KW", "KB", "Qlow", "QlowU", "KWreal", "KBreal", "Hfour"):
            mac.setdefault(c + k, "--")
    for k in ("HsixMax", "HsixN", "HsixEvals", "HsixRqST", "HsixPceRqST", "HsixSame", "HsixInCI", "HsixRmse", "HsixRqSone", "HsixPceRqSone", "HsixRqLo", "HsixRqHi"):
        mac.setdefault(k, "--")
    with open(PAP / "sayilar.tex", "w") as fh:
        for k, v in sorted(mac.items()):
            fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")

    # Sobol table: ST (95 % bootstrap) per input and context, groups at the bottom
    sets = [s for s in CN if s in an]
    L = ["\\begin{table}[t]\\centering\\caption{Total Sobol indices $S_T$ of COM (with crosstalk, normal law) and "
         "95\\,\\% bootstrap intervals. Bold: two largest per context.}\\label{tab:sobol}",
         "\\footnotesize\\setlength{\\tabcolsep}{3pt}\\begin{tabular}{@{}l" + "c" * len(sets) + "@{}}\\toprule",
         "Input & " + " & ".join(CT[s] for s in sets) + " \\\\\\midrule"]
    top = {s: set(np.argsort(-np.array(an[s]["COM_xt"]["normal3"]["ST"]))[:2]) for s in sets}
    for i, lab in enumerate(G.LABELS):
        row = []
        for s in sets:
            x = an[s]["COM_xt"]; v = x["normal3"]["ST"][i]
            cell = f"{v:.2f}"
            cell = f"\\textbf{{{cell}}}" if i in top[s] else cell
            if "boot_lo" in x:
                cell += f" {{\\scriptsize [{max(x['boot_lo'][10 + i], 0):.2f}, {x['boot_hi'][10 + i]:.2f}]}}"
            row.append(cell)
        L.append(lab + " & " + " & ".join(row) + " \\\\")
    L.append("\\midrule")
    for nm, j in (("Loss $\\{D_f,R_q\\}$", 21), ("Geometry $+D_k$", 23)):
        row = []
        for s in sets:
            x = an[s]["COM_xt"]; v = x["normal3"]["loss" if j == 21 else "geo"][1]
            cell = f"{v:.2f}"
            if "boot_lo" in x:
                cell += f" {{\\scriptsize [{x['boot_lo'][j]:.2f}, {x['boot_hi'][j]:.2f}]}}"
            row.append(cell)
        L.append(nm + " & " + " & ".join(row) + " \\\\")
    L.append("$\\sum S_1$ & " + " & ".join(f"{an[s]['COM_xt']['normal3']['sumS1']:.2f}" for s in sets) + " \\\\")
    L.append("Surrogate $Q^2$ & " + " & ".join(f"{an[s]['COM_xt']['q2']:.2f}" for s in sets) + " \\\\")
    L.append("\\bottomrule\\end{tabular}\\end{table}")
    (PAP / "tablo_sobol.tex").write_text("\n".join(L) + "\n")

    # hypothesis table, verdicts computed from the numbers
    def g(s, *ks):
        v = an.get(s, {})
        for k in ks:
            v = v[k]
        return v
    ok = lambda b: "pass" if b else "\\textbf{fail}"
    H = []
    if all(s in an for s in CN):
        l12, g4 = g("B12", "COM_xt", "normal3", "loss")[1], g("B4", "COM_xt", "normal3", "geo")[1]
        H.append(("H1", "loss $S_T\\ge0.5$ in B12; geometry $S_T\\ge0.5$ in B4", f"{l12:.2f}; {g4:.2f}", ok(l12 >= .5 and g4 >= .5)))
        ss = [g(s, "COM_xt", "normal3", "sumS1") for s in CN]
        H.append(("H2", "$\\sum S_1\\ge0.9$ in every context", "; ".join(f"{v:.2f}" for v in ss), ok(min(ss) >= .9)))
        rk = {s: int(mac[f"{CN[s]}DwRank"]) for s in ("B4", "T2")}
        H.append(("H3", "$\\Delta w$ in top two of $S_T$ in B4 and T2", f"rank {rk['B4']}; {rk['T2']}", ok(max(rk.values()) <= 2)))
        if all(s in ko for s in CN):
            m = [ko[s].get("H4_margin_real", np.nan) for s in CN]
            H.append(("H4", "worst corner $\\ge$0.5\\,dB below $q_{0.1\\%}$", "; ".join(f2(v) for v in m) + "\\,dB",
                      "pending" if not np.all(np.isfinite(m)) else ok(min(m) >= .5)))
        r5 = [g(s, "H5", "loo_r2") for s in CN]
        H.append(("H5", "COM from $(Z_\\mathrm{diff},\\mathrm{IL}_{26.6})$: LOO $R^2\\ge0.9$", "; ".join(f"{v:.2f}" for v in r5), ok(min(r5) >= .9)))
        if mac.get("HsixMax", "--") != "--":
            H.append(("H6", "surrogate vs direct Saltelli, IL$_{53}$: $\\le$0.03", mac["HsixMax"], ok(float(mac["HsixMax"]) <= .03)))
    T = ["\\begin{table}[t]\\centering\\caption{Hypotheses written before the runs and their outcome "
         "(values per context in the order B4; B12; T2 where three are given).}\\label{tab:hyp}",
         "\\footnotesize\\begin{tabular}{@{}lp{3.6cm}p{1.9cm}l@{}}\\toprule", "& Statement & Result & \\\\\\midrule"]
    T += [" & ".join(r) + " \\\\" for r in H]
    T.append("\\bottomrule\\end{tabular}\\end{table}")
    (PAP / "tablo_hipotez.tex").write_text("\n".join(T) + "\n")
    print(len(mac), "macros;", "tables written")


if __name__ == "__main__":
    main()
