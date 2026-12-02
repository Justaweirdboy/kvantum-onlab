"""Alapszintek ugyanazon (futasonkenti, peldanyokra osszevont) szinten: s(n) = atlag_i [1-(1-q_i)^n]. Kimenet: blocked.json + blocked.md"""
import json, math, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LN = math.log(0.01)
def tts_pooled(qs, unit, ns):
    best = (math.inf, None)
    for n in ns:
        s = float(np.mean([1 - (1 - q) ** n for q in qs]))
        if s <= 0: continue
        v = unit * n * (LN / math.log1p(-s) if s < 1 - 1e-12 else 1.0) if s < 1 - 1e-12 else unit * n
        if v < best[0]: best = (v, n)
    return best
out = {}; rows = []
for p in (4, 6, 8, 10, 12):
    d = json.load(open(os.path.join(HERE, "res", f"res_p{p}_eps0.2_sc1.json")))
    I = d["inst"].values()
    r = {}
    for rr in ("3", "12"):
        qs = [e["q_plain"][rr] for e in I]
        for w in (1, 100):
            r[f"km{rr}_w{w}"] = tts_pooled(qs, w + 1, range(1, 3000))
    ls = [e["classical"]["ls"] for e in I]; ev = float(np.mean([e["classical"]["ls_evals"] for e in I]))
    r["ls"] = tts_pooled(ls, ev, range(1, 400))
    out[p] = r
    rows.append(f"| {p} | " + " | ".join(f"{r[k][0]:,.0f} (n={r[k][1]})".replace(",", " ") for k in ("km3_w1", "km12_w1", "km3_w100", "km12_w100", "ls")) + " |")
json.dump({str(k): v for k, v in out.items()}, open(os.path.join(HERE, "blocked.json"), "w"))
md = "| p | KM r=3 w=1 | KM r=12 w=1 | KM r=3 w=100 | KM r=12 w=100 | 1-opt |\n|---|---|---|---|---|---|\n" + "\n".join(rows)
open(os.path.join(HERE, "blocked.md"), "w", encoding="utf-8").write(md); print(md)

# azonos futas-meret: KM n = T*·M lovessel (T* az IWS (0) optimuma), s(n) peldanyokra atlagolva; + legjobb n
A = {str(p): json.load(open(os.path.join(HERE, "res", f"res_p{p}_eps0.2_sc1.json"))) for p in (4, 6, 8, 10, 12)}
import sys; sys.argv = ["x"]; import iws_analyze as AN
lines = ["| p | r | IWS(0) T*·M | IWS(0) TTS (w=1) | KM azonos n | KM n=1 | KM legjobb n |", "|---|---|---|---|---|---|---|"]
for p in (4, 6, 8, 10, 12):
    R = AN.analyse(p, "0.2", "1"); M = R["meta"]["M"]
    I = A[str(p)]["inst"].values()
    for rr in ("3", "12"):
        row = R["by"][f"unif|{rr}"]; n = row["Tstar_w1"] * M
        qs = [e["q_plain"][rr] for e in I]
        s = float(np.mean([1 - (1 - q) ** n for q in qs]))
        same = n * 2 * (LN / math.log1p(-s)) if 0 < s < 1 - 1e-12 else (n * 2 if s >= 1 - 1e-12 else math.inf)
        b = tts_pooled(qs, 2, range(1, 3000))
        lines.append(f"| {p} | {rr} | {n} | {row['tts_w1']:.0f} | {same:.0f} | {b[0]:.0f} | {b[0]:.0f} (n={b[1]}) |")
open(os.path.join(HERE, "blocked.md"), "a", encoding="utf-8").write("\n\n" + "\n".join(lines)); print("\n".join(lines))
