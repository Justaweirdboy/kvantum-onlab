"""2b kiertekeles: fa-EDA vs IWS-QAOA (egyenletes kezdes), azonos TTS99-elszamolassal.
Az elszamolas az iws_analyze.tts / s_curve es az iws_eda_analyze.tts_eda masolata (nem importalom: az utobbi import kozben
fajlt ir). Az IWS-palyakat a tarolt res_p{p}_eps0.2_sc1.json-bol olvasom (csak olvasas).

    python ak_eda_an.py  -> eda_an.json, eda_tablak.md"""
import json
import math
import os
import sys

sys.dont_write_bytecode = True
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
IWS = r"C:\Users\Laszlo\kvantum-onlab\d2d_qaoa\hullam2\iws_qaoa"
PS = (4, 6, 8, 10, 12)
LN = math.log(0.01)


def tts(cost, s):
    if s <= 0:
        return math.inf
    if s >= 1 - 1e-12:
        return float(cost)
    return float(cost * LN / math.log1p(-s))


def s_curve(popt, M, warm_opt, T):
    if warm_opt:
        return 1.0
    pr = 1.0
    for t in range(T):
        pr *= (1 - min(popt[t], 1 - 1e-15)) ** M
    return 1 - pr


def tts_eda(trs, M, wd, pol, Tmax):
    best = (math.inf, None, 0.0)
    for T in range(1, Tmax + 1):
        s = np.mean([s_curve(t["popt"], M, False, T) for t in trs])
        if pol:
            cost = np.mean([T * M * (wd + 1) + sum(t["evs"][:T]) for t in trs])
        else:
            cost = np.mean([T * M * (wd + 2) for t in trs])
        v = tts(cost, float(s))
        if v < best[0]:
            best = (v, T, float(s))
    return best


def iws_tts(trs, M, w, Tmax=8):
    best = (math.inf, None)
    for T in range(1, Tmax + 1):
        s = np.mean([s_curve(t["popt"], M, t["warm_opt"], T) for t in trs])
        v = tts(np.mean([t["c0"] for t in trs]) + T * M * (w + 2), float(s))
        if v < best[0]:
            best = (v, T)
    return best


def wstar(trs, M, target):
    """A legkisebb w, amelynel az IWS TTS-e eleri a klasszikus target-et (az IWS TTS-e w-ben monoton no)."""
    if not math.isfinite(target):
        return math.inf
    if iws_tts(trs, M, 0.0)[0] >= target:
        return 0.0
    lo, hi = 0.0, 1.0
    while iws_tts(trs, M, hi)[0] < target:
        hi *= 2
        if hi > 1e9:
            return math.inf
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if iws_tts(trs, M, mid)[0] < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def fmt(v):
    if not math.isfinite(v):
        return "∞"
    return f"{v:,.0f}".replace(",", " ") if v >= 100 else f"{v:.1f}".replace(".", ",")


def pc(x):
    return f"{100*x:.1f}".replace(".", ",")


def main():
    out, lines = {}, []
    stored = json.load(open(os.path.join(IWS, "eda_analysis.json")))
    for eps in ("0.2", "0.02"):
        lines += [f"### ε = {eps.replace('.', ',')}: P(opt) %, 1. → 8. iteráció (→ 30.) | TTS99 (w = 1, T* ≤ 8) | TTS99 (T* ≤ 30)", "",
                  "| p | M | IWS r = 12 (ε = 0,2) | szorzat-EDA | Chow–Liu-EDA | MIMIC-EDA | szorzat + 1-opt | Chow–Liu + 1-opt | MIMIC + 1-opt |",
                  "|---|---|---|---|---|---|---|---|---|"]
        for p in PS:
            d = json.load(open(os.path.join(HERE, f"eda_p{p}_eps{eps}.json")))
            M = d["meta"]["M"]
            iw = json.load(open(os.path.join(IWS, "res", f"res_p{p}_eps0.2_sc1.json")))
            itr = [t for e in iw["inst"].values() for t in e["traj"] if t["type"] == "unif" and t["r"] == 12]
            itr3 = [t for e in iw["inst"].values() for t in e["traj"] if t["type"] == "unif" and t["r"] == 3]
            Pi = np.mean([t["popt"] for t in itr], axis=0)
            i1, i100 = iws_tts(itr, M, 1), iws_tts(itr, M, 100)
            row = dict(M=M, iws12=dict(p_t=Pi.tolist(), tts_w1=i1[0], T_w1=i1[1], tts_w100=i100[0]),
                       iws3=dict(tts_w1=iws_tts(itr3, M, 1)[0]))
            cells = [f"{pc(Pi[0])}→{pc(Pi[-1])} \\| {fmt(i1[0])} ({i1[1]}); w100: {fmt(i100[0])}"]
            for pol in (0, 1):
                for mdl in ("prod", "cl", "mimic"):
                    trs = [t for e in d["inst"].values() for t in e["traj"] if t["model"] == mdl and t["polish"] == pol]
                    P = np.mean([t["popt"] for t in trs], axis=0)
                    b8 = tts_eda(trs, M, 1, pol, 8)
                    b30 = tts_eda(trs, M, 1, pol, 30)
                    ws = wstar(itr, M, b8[0])
                    ws30 = wstar(itr, M, b30[0])
                    key = f"{mdl}|{pol}"
                    row[key] = dict(p_t=P.tolist(), tts8=b8[0], T8=b8[1], tts30=b30[0], T30=b30[1], wstar8=ws, wstar30=ws30)
                    if eps == "0.2" and mdl == "prod":
                        ref = stored[f"0.2|{p}|unif|{pol}"]
                        row[key]["stored_tts_w1"] = ref["tts_w1"]
                        row[key]["stored_p_t"] = ref["p_t"]
                        row[key]["max_diff_vs_stored"] = float(np.abs(P[:8] - np.array(ref["p_t"])).max())
                    cells.append(f"{pc(P[0])}→{pc(P[7])} (→{pc(P[-1])}) \\| {fmt(b8[0])} ({b8[1]}) \\| {fmt(b30[0])} ({b30[1]}); w* {fmt(ws)}")
            out[f"{eps}|{p}"] = row
            lines.append(f"| {p} | {M} | " + " | ".join(cells) + " |")
        lines.append("")
    json.dump(out, open(os.path.join(HERE, "eda_an.json"), "w", encoding="utf-8"))
    open(os.path.join(HERE, "eda_tablak.md"), "w", encoding="utf-8").write("\n".join(lines))
    print("\n".join(lines))
    for p in PS:
        r = out[f"0.2|{p}"]
        print(p, "prod vs stored maxdiff", r["prod|0"].get("max_diff_vs_stored"), r["prod|1"].get("max_diff_vs_stored"),
              "tts", r["prod|0"]["tts8"], r["prod|0"]["stored_tts_w1"], "| IWS12 w1", r["iws12"]["tts_w1"], "w100", r["iws12"]["tts_w100"])


if __name__ == "__main__":
    main()
