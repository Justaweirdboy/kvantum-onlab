import json, math, os, sys
import numpy as np
sys.argv = ["x"]
import iws_analyze as A
HERE = os.path.dirname(os.path.abspath(__file__))
TY = ["unif", "ls1opt", "sa3000", "sa200", "rand", "worst"]
def tts_eda(trs, M, wd, pol):
    best = (math.inf, None, 0)
    for T in range(1, 9):
        s = np.mean([A.s_curve(t["popt"], M, t["warm_opt"], T) for t in trs])
        if pol: cost = np.mean([t["c0"] + T * M * (wd + 1) + sum(t["evs"][:T]) for t in trs])
        else: cost = np.mean([t["c0"] + T * M * (wd + 2) for t in trs])
        v = A.tts(cost, float(s))
        if v < best[0]: best = (v, T, float(s))
    return best
res = {}; lines = []
for eps in ("0.2", "0.4"):
    lines += [f"#### e = {eps}: P(opt) % (1. -> 8. iteráció) | TTS99 w=1 (T*) ; r=0: a húzás 1 egység (klasszikus), r=0+1-opt: húzás 1 + javítás kiértékelései + frissítés 1", ""]
    lines += ["| p | melegindítás | r=0 EDA | r=0 + 1-opt | IWS r=3 | IWS r=12 |", "|---|---|---|---|---|---|"]
    for p in A.PS:
        d = json.load(open(os.path.join(HERE, "res", f"eda_p{p}_eps{eps}.json")))
        M = d["meta"]["M"]; R = A.analyse(p, eps, "1")
        for ty in TY:
            cells = []
            for pol in (0, 1):
                trs = [t for tr in d["inst"].values() for t in tr if t["type"] == ty and t["polish"] == pol]
                P = np.mean([t["popt"] for t in trs], axis=0)
                b1 = tts_eda(trs, M, 1, pol); b100 = tts_eda(trs, M, 100, pol)
                res[f"{eps}|{p}|{ty}|{pol}"] = dict(p_t=P.tolist(), tts_w1=b1[0], T1=b1[1], tts_drawW=b100[0], T100=b100[1])
                cells.append(f"{100*P[0]:.1f}->{100*P[-1]:.1f} | {A.fmt(b1[0])} ({b1[1]})")
            for r in (3, 12):
                row = R["by"][f"{ty}|{r}"]
                cells.append(f"{100*row['p_t'][0]:.1f}->{100*row['p_t'][-1]:.1f} | {A.fmt(row['tts_w1'])} ({row['Tstar_w1']}) / w100: {A.fmt(row['tts_w100'])}")
            lines.append(f"| {p} | {ty} | " + " | ".join(cells) + " |")
    lines.append("")
json.dump(res, open(os.path.join(HERE, "eda_analysis.json"), "w"))
open(os.path.join(HERE, "eda_tables.md"), "w", encoding="utf-8").write("\n".join(lines)); print("\n".join(lines))
