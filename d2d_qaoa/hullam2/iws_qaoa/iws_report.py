"""Az iws_qaoa.md tablait generalja (tables_gen.md); a szoveget kezzel irjuk. Futtatas: python iws_report.py"""
import json
import math
import os
import sys

import numpy as np

sys.argv = ["x"]
import iws_analyze as A

HERE = os.path.dirname(os.path.abspath(__file__))
PS = A.PS
main = {p: A.analyse(p, "0.2", "1") for p in PS}
fmt, pct = A.fmt, A.pct
TY = ["unif", "ls1opt", "sa3000", "sa200", "rand", "worst", "opt"]
out = []


def table(head, rows):
    out.append("| " + " | ".join(head) + " |")
    out.append("|" + "---|" * len(head))
    for r in rows:
        out.append("| " + " | ".join(r) + " |")
    out.append("")


# ---- 1. referenciak
out.append("### T1. Klasszikus és sima KM alapszintek (20 példány átlaga)\n")
rows = []
for p in PS:
    R = main[p]["ref"]
    bs = min(R["sa"], key=lambda k: R["sa"][k]["tts"])
    rows.append([str(p), str(3 * p), str(R["N"]), f"{R['n_opt_mean']:.2f}", pct(R["greedy_opt_frac"], 0), pct(R["ls"]), fmt(R["ls_evals"]),
                 fmt(R["ls_tts"]), f"{fmt(R['sa_best_tts'])} ({bs})", pct(R["q3"]), pct(R["q12"])])
table(["p", "qubit", "N=3^p", "#opt", "mohó=opt %", "1-opt P(opt)/újraind. %", "kiért./újraind.", "1-opt TTS99", "SA TTS99 (lépés)", "KM r=3 P(opt) %", "KM r=12 P(opt) %"], rows)

# ---- 2. P(opt) iteracionkent
for r in (3, 12):
    out.append(f"### T2.{r}. P(opt) % r = {r}: 0. iteráció -> 8. iteráció (T=8); szögletes zárójelben a „melegindítás != optimum” részhalmaz\n")
    rows = []
    for ty in TY:
        cells = []
        for p in PS:
            row = main[p]["by"][f"{ty}|{r}"]
            s = f"{pct(row['p_t'][0])}->{pct(row['p_t'][-1])}"
            if ty not in ("unif",) and row["p_t_nonopt"] is not None:
                s += f" [{pct(row['p_t_nonopt'][0])}->{pct(row['p_t_nonopt'][-1])}]"
            cells.append(s)
        rows.append([A.TNAME[ty]] + cells)
    rows.append([f"sima KM r={r} (nincs iteráció)"] + [pct(main[p]["ref"][f"q{r}"]) for p in PS])
    table(["melegindítás"] + [f"p={p}" for p in PS], rows)
    out.append("Melegindítás = optimum aránya %: " + "; ".join(
        f"{A.TNAME[ty].split(' (')[0] if False else ty}: " + "/".join(pct(main[p]["by"][f"{ty}|{r}"]["warm_opt_frac"], 0) for p in PS) for ty in TY if ty != "unif") + "\n")

# ---- 3. TTS
for w in (1, 100):
    for r in (3, 12):
        out.append(f"### T3. TTS99, r = {r}, w = {w} (költségegység; T* = a TTS-t minimalizáló iterációk száma)\n")
        rows = []
        for ty in TY:
            if ty == "opt":
                continue
            cells = []
            for p in PS:
                row = main[p]["by"][f"{ty}|{r}"]
                cells.append(f"{fmt(row[f'tts_w{w}'])} (T*={row[f'Tstar_w{w}']})")
            rows.append(["IWS " + A.TNAME[ty]] + cells)
        rows.append([f"sima KM r={r}"] + [fmt(main[p]["ref"][f"km_r{r}_w{w}"]) for p in PS])
        rows.append(["1-opt újraindítások"] + [fmt(main[p]["ref"]["ls_tts"]) for p in PS])
        rows.append(["SA (legjobb lépésszám)"] + [fmt(main[p]["ref"]["sa_best_tts"]) for p in PS])
        rows.append(["kimerítő felsorolás (3^p)"] + [fmt(main[p]["ref"]["N"]) for p in PS])
        table(["módszer"] + [f"p={p}" for p in PS], rows)

# ---- 4. nem-trivialis resz / trivialis hanyad
out.append("### T4. Mennyi a nyereség triviális? (r = 12, w = 1, T* mellett)\n")
rows = []
for ty in ("ls1opt", "sa3000", "sa200", "rand", "worst"):
    cells = []
    for p in PS:
        row = main[p]["by"][f"{ty}|12"]
        s = row["s_at_Tstar_w1"]
        triv = row["warm_opt_frac"]
        cells.append(f"opt={pct(triv,0)}%, s={pct(s,0)}%, triv. hányad={pct(triv/s if s>0 else None,0)}%, nem-triv. TTS={fmt(row['tts_nt_w1'])}")
    rows.append([A.TNAME[ty]] + cells)
table(["melegindítás"] + [f"p={p}" for p in PS], rows)

# ---- 5. klasszikus folytatas
out.append("### T5. Klasszikus folytatás a melegindításból (az r-től független; TTS99 kiértékelésben, P = siker/futás)\n")
rows = []
for ty in ("ls1opt", "sa3000", "sa200", "rand", "worst"):
    cells = []
    for p in PS:
        row = main[p]["by"][f"{ty}|12"]
        cells.append(f"megáll: {fmt(row['tts_class_stop'])} (P={pct(row['class_stop_success'],0)}%); +1-opt: {fmt(row['tts_polish'])} (P={pct(row['polish_success'],0)}%)")
    rows.append([A.TNAME[ty]] + cells)
table(["melegindítás"] + [f"p={p}" for p in PS], rows)

# ---- 6. Hamming
out.append("### T6. P(opt) a 8. iterációban a melegindítás–optimum Hamming-távolság szerint (r = 12, p = 12 és p = 8; 0. -> 8. iteráció, %)\n")
for p in (8, 12):
    for ty in ("ls1opt", "rand", "worst"):
        row = main[p]["by"][f"{ty}|12"]
        if "by_ham_last" in row:
            out.append(f"- p={p}, {ty}: " + "; ".join(f"d={h} (n={v['n']}): {pct(v['p_0'])}->{pct(v['p_last'])}" for h, v in row["by_ham_last"].items()))
out.append("")

# ---- 7. crossover w*
out.append("### T7. Keresztezési w*: ennél olcsóbb lövés (w < w*) esetén a módszer TTS99-e kisebb, mint a 1-opt újraindításoké (w = egy lövés ára kiértékelésben)\n")
rows = []
for name, getter in (("sima KM r=3", lambda p: ("km", 3)), ("sima KM r=12", lambda p: ("km", 12)), ("IWS (0) r=3", lambda p: ("iws", 3)), ("IWS (0) r=12", lambda p: ("iws", 12))):
    cells = []
    for p in PS:
        kind, r = getter(p)
        ls = main[p]["ref"]["ls_tts"]
        if kind == "km":
            n = A.n99(main[p]["ref"][f"q{r}"])
            cells.append(fmt(ls / n - 1))
        else:
            row = main[p]["by"][f"unif|{r}"]
            T, s = row["Tstar_w1"], row["s_at_Tstar_w1"]
            f = A.tts(1.0, s)
            cells.append(fmt(ls / (T * main[p]["meta"]["M"] * f) - 2))
    rows.append([name] + cells)
table(["módszer"] + [f"p={p}" for p in PS], rows)

# ---- 8. erzekenyseg
out.append("### T8. Érzékenység: ε és a keverő skálázása (P(opt) % a 8. iterációban, TTS99 w=1 zárójelben)\n")
cfgs = [("ε=0,2 skálázott (fő)", "0.2", "1", ""), ("ε=0,4 skálázott", "0.4", "1", ""), ("ε=0,2 NEM skálázott", "0.2", "0", "")]
rows = []
for name, e, sc, suf in cfgs:
    for ty in ("unif", "ls1opt", "rand", "worst"):
        for r in (3, 12):
            cells = []
            for p in PS:
                A.SUF = suf
                R = A.analyse(p, e, sc)
                row = R["by"].get(f"{ty}|{r}") if R else None
                cells.append("-" if not row else f"{pct(row['p_t'][-1])} ({fmt(row['tts_w1'])})")
            if any(c != "-" for c in cells):
                rows.append([name, ty, str(r)] + cells)
table(["konfiguráció", "melegindítás", "r"] + [f"p={p}" for p in PS], rows)
A.SUF = ""

# ---- 9. M-pasztazas
out.append("### T9. M-pásztázás (ε=0,2, skálázott; M lövés/iteráció; T iteráció): TTS99 w=1 (T*) és P(opt) % az utolsó iterációban\n")
rows = []
for M, T in ((10, 16), (25, 12)):
    for p in (8, 12):
        A.SUF = f"_M{M}"
        R = A.analyse(p, "0.2", "1")
        if not R:
            continue
        for ty in ("unif", "ls1opt", "worst"):
            for r in (3, 12):
                row = R["by"].get(f"{ty}|{r}")
                if row:
                    rows.append([str(M), str(p), ty, str(r), f"{fmt(row['tts_w1'])} (T*={row['Tstar_w1']})", pct(row["p_t"][-1])])
A.SUF = ""
# alap-M ugyanazokra
for p in (8, 12):
    for ty in ("unif", "ls1opt", "worst"):
        for r in (3, 12):
            row = main[p]["by"][f"{ty}|{r}"]
            rows.append([f"{main[p]['meta']['M']} (fő)", str(p), ty, str(r), f"{fmt(row['tts_w1'])} (T*={row['Tstar_w1']})", pct(row["p_t"][-1])])
table(["M", "p", "melegindítás", "r", "TTS99 (w=1)", "P(opt) % utolsó iter."], rows)

# ---- 10. r=1,2 p=4
A.SUF = "_rs1-2"
R = A.analyse(4, "0.2", "1")
if R:
    out.append("### T10. p=4 (12 qubit), r = 1, 2: P(opt) % 0. -> 8. iteráció és TTS99 (w=1, w=100)\n")
    rows = []
    for ty in ("unif", "ls1opt", "rand", "worst"):
        for r in (1, 2):
            row = R["by"][f"{ty}|{r}"]
            rows.append([ty, str(r), f"{pct(row['p_t'][0])}->{pct(row['p_t'][-1])}", f"{fmt(row['tts_w1'])} (T*={row['Tstar_w1']})", fmt(row["tts_w100"])])
    for r in (1, 2):
        rows.append(["sima KM", str(r), pct(R["ref"][f"q{r}"]), fmt(R["ref"][f"km_r{r}_w1"]), fmt(R["ref"][f"km_r{r}_w100"])])
    rows.append(["1-opt újraind.", "-", "-", fmt(R["ref"]["ls_tts"]), fmt(R["ref"]["ls_tts"])])
    table(["melegindítás", "r", "P(opt) %", "TTS99 w=1", "TTS99 w=100"], rows)
A.SUF = ""
open(os.path.join(HERE, "tables_gen.md"), "w", encoding="utf-8").write("\n".join(out))
print("\n".join(out))
