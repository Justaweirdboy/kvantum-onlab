"""Kiertekeles: res/*.json -> analysis.json es tables.txt (az md tablai). Futtatas: python iws_analyze.py [eps] [scaled]"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PS = [4, 6, 8, 10, 12]
TYPES = ["unif", "ls1opt", "sa3000", "sa200", "rand", "worst", "opt"]
TNAME = {"unif": "(0) cikk: egyenletes P0 (nincs klasszikus indítás)", "ls1opt": "(i) 1-opt lokális minimum",
         "sa3000": "(ii) SA (3000 lépés)", "sa200": "(ii') SA (200 lépés)", "rand": "(iii) véletlen érvényes",
         "worst": "(iv) legrosszabb 1-opt minimum", "opt": "(v) pontos optimum (orákulum)"}
WS = [1, 100]
RS = [3, 12]
LN = math.log(0.01)


def n99(P):
    if P <= 0:
        return math.inf
    if P >= 0.99:
        return 1.0
    return LN / math.log1p(-P)


def tts(cost, s):
    """cost * ln(0.01)/ln(1-s); s>=1 -> cost."""
    if s <= 0:
        return math.inf
    if s >= 1 - 1e-12:
        return float(cost)
    return float(cost * LN / math.log1p(-s))


SUF = ""


def load(p, eps, sc):
    f = os.path.join(HERE, "res", f"res_p{p}_eps{eps}_sc{sc}{SUF}.json")
    return json.load(open(f)) if os.path.exists(f) else None


def s_curve(popt, M, warm_opt, T):
    """s_T = 1 - prod_{t<T}(1-P_t)^M ; ha a melegindites optimum, a futas sikeres (1)."""
    if warm_opt:
        return 1.0
    pr = 1.0
    for t in range(T):
        pr *= (1 - min(popt[t], 1 - 1e-15)) ** M
    return 1 - pr


def analyse(p, eps, sc):
    d = load(p, eps, sc)
    if d is None:
        return None
    meta = d["meta"]
    global RS
    RS = [int(k) for k in meta["ramps"]]
    M, Tm = meta["M"], meta["T"]
    insts = d["inst"]
    res = dict(meta=meta, n_inst=len(insts), by={}, ref={})
    # --- klasszikus / sima KM referenciak
    cl = [e["classical"] for e in insts.values()]
    ref = dict(N=cl[0]["N"], n_opt_mean=float(np.mean([c["n_opt"] for c in cl])),
               uniform=float(np.mean([c["uniform"] for c in cl])), ls=float(np.mean([c["ls"] for c in cl])),
               ls_evals=float(np.mean([c["ls_evals"] for c in cl])),
               greedy_opt_frac=float(np.mean([e["greedy_opt"] for e in insts.values()])))
    ref["ls_tts"] = ref["ls_evals"] * n99(ref["ls"])
    ref["ls_tts_med"] = float(np.median([c["ls_evals"] * n99(c["ls"]) for c in cl]))
    best_sa, sa_tab = math.inf, {}
    for st in meta["sa_steps_sweep"]:
        sm = float(np.mean([c["sa_single"][str(st)] for c in cl]))
        sa_tab[str(st)] = dict(success=sm, tts=(st + 1) * n99(sm))
        best_sa = min(best_sa, (st + 1) * n99(sm))
    ref["sa"] = sa_tab
    ref["sa_best_tts"] = best_sa
    ref["exhaustive"] = ref["N"]
    for r in RS:
        q = [e["q_plain"][str(r)] for e in insts.values()]
        ref[f"q{r}"] = float(np.mean(q))
        for w in WS:
            ref[f"km_r{r}_w{w}"] = (w + 1) * n99(float(np.mean(q)))
            ref[f"km_r{r}_w{w}_med"] = float(np.median([(w + 1) * n99(x) for x in q]))
    res["ref"] = ref
    # --- IWS trajektoriak
    for ty in meta["types"]:
        for r in RS:
            tr = [(k, t) for k, e in insts.items() for t in e["traj"] if t["type"] == ty and t["r"] == r]
            if not tr:
                continue
            P = np.array([t["popt"] for _, t in tr])             # (n, T)
            wopt = np.array([t["warm_opt"] for _, t in tr])
            c0 = np.array([t["c0"] for _, t in tr], float)
            row = dict(n_traj=len(tr), warm_opt_frac=float(wopt.mean()),
                       p_t=P.mean(0).tolist(),
                       p_t_nonopt=(P[~wopt].mean(0).tolist() if (~wopt).any() else None),
                       c0=float(c0.mean()))
            ham = [t["warm_ham"] for _, t in tr if t["warm_ham"] is not None]
            if ham:
                hm = np.array([t["warm_ham"] for _, t in tr])
                row["by_ham_last"] = {str(h): dict(n=int((hm == h).sum()), p_last=float(P[hm == h, -1].mean()), p_0=float(P[hm == h, 0].mean()))
                                      for h in sorted(set(hm.tolist()))}
            # klasszikus folytatas a melegindites utan
            row["class_stop_success"] = float(wopt.mean())
            if ty not in ("unif",):
                pol = np.array([t["polish_opt"] for _, t in tr], float)
                pev = np.array([t["polish_ev"] for _, t in tr], float)
                row["polish_success"] = float(pol.mean())
                row["polish_cost"] = float((c0 + pev).mean())
            for w in WS:
                cit = M * (w + 2)           # minden minta: 1 lovés (w) + 1 koltseg-kiertekeles + 1 frissitesi suly
                best = (math.inf, None)
                for T in range(1, Tm + 1):
                    s = np.mean([s_curve(t["popt"], M, t["warm_opt"], T) for _, t in tr])
                    v = tts(c0.mean() + T * cit, float(s))
                    if v < best[0]:
                        best = (v, T, float(s))
                    row.setdefault(f"s_T_w{w}", []).append(float(s))
                row[f"tts_w{w}"], row[f"Tstar_w{w}"], row[f"s_at_Tstar_w{w}"] = best
                # csak a nem-triv. reszhalmaz (melegindites != optimum)
                best_nt = (math.inf, None, 0.0)
                if (~wopt).any():
                    sub = [t for _, t in tr if not t["warm_opt"]]
                    for T in range(1, Tm + 1):
                        s = np.mean([s_curve(t["popt"], M, False, T) for t in sub])
                        v = tts(np.mean([t["c0"] for t in sub]) + T * cit, float(s))
                        if v < best_nt[0]:
                            best_nt = (v, T, float(s))
                row[f"tts_nt_w{w}"], row[f"Tstar_nt_w{w}"], row[f"s_nt_at_Tstar_w{w}"] = best_nt
                # peldanyonkenti median (az instance-ra atlagolt sikeres es koltseg)
                per = []
                for k, e in insts.items():
                    sub = [t for t in e["traj"] if t["type"] == ty and t["r"] == r]
                    if not sub:
                        continue
                    T = row[f"Tstar_w{w}"]
                    s = np.mean([s_curve(t["popt"], M, t["warm_opt"], T) for t in sub])
                    per.append(tts(np.mean([t["c0"] for t in sub]) + T * cit, float(s)))
                row[f"tts_med_w{w}"] = float(np.median(per))
                # azonos loves-keret, sima KM: T*M lovés
                T = row[f"Tstar_w{w}"]
                row[f"km_same_shots_s_w{w}"] = 1 - (1 - ref[f"q{r}"]) ** (T * M)
            # osztalyozas: a klasszikus megallas TTS
            if row["class_stop_success"] > 0 and ty not in ("unif", "opt"):
                row["tts_class_stop"] = tts(row["c0"], row["class_stop_success"])
            elif ty not in ("unif", "opt"):
                row["tts_class_stop"] = math.inf
            if "polish_success" in row:
                row["tts_polish"] = tts(row["polish_cost"], row["polish_success"]) if row["polish_success"] > 0 else math.inf
            res["by"][f"{ty}|{r}"] = row
    return res


def fmt(v, d=1):
    if v is None:
        return "-"
    if isinstance(v, float) and math.isinf(v):
        return "inf"
    if abs(v) >= 1000:
        return f"{v:,.0f}".replace(",", " ")
    return f"{v:.{d}f}"


def pct(v, d=1):
    return "-" if v is None else f"{100*v:.{d}f}"


def main():
    eps = sys.argv[1] if len(sys.argv) > 1 else "0.2"
    sc = sys.argv[2] if len(sys.argv) > 2 else "1"
    global SUF
    SUF = sys.argv[3] if len(sys.argv) > 3 else ""
    allr = {p: analyse(p, eps, sc) for p in PS}
    allr = {p: v for p, v in allr.items() if v}
    json.dump({str(p): v for p, v in allr.items()}, open(os.path.join(HERE, f"analysis_eps{eps}_sc{sc}{SUF}.json"), "w"), indent=1)
    out = []
    ps = list(allr)
    out.append(f"## eps={eps}, skálázott keverő={sc}; M(p)=" + ", ".join(f"p={p}: {allr[p]['meta']['M']}" for p in ps) + f", T={allr[ps[0]]['meta']['T']}")
    out.append("")
    out.append("### Klasszikus és sima KM referenciák (példányok átlaga; TTS99 költségegységben)")
    out.append("")
    out.append("| p | qubit | N=3^p | #opt átl. | egyenletes érvényes P(opt) % | 1-opt P(opt)/újraind. % | 1-opt kiért./újraind. | 1-opt TTS | SA legjobb TTS (lépésszám) | kimerítő | " + " | ".join(f"KM r={r} P(opt)/minta %" for r in RS) + " |")
    out.append("|---|---|---|---|---|---|---|---|---|---|" + "---|" * len(RS))
    for p in ps:
        R = allr[p]["ref"]
        bs = min(R["sa"], key=lambda k: R["sa"][k]["tts"])
        out.append(f"| {p} | {3*p} | {R['N']} | {R['n_opt_mean']:.2f} | {pct(R['uniform'],3)} | {pct(R['ls'])} | {fmt(R['ls_evals'])} | {fmt(R['ls_tts'])} | {fmt(R['sa_best_tts'])} ({bs}) | {R['N']} | " + " | ".join(pct(R[f'q{r}']) for r in RS) + " |")
    for r in RS:
        out.append("")
        out.append(f"### r = {r}: iterációnkénti P(opt) %, első (t=0) -> utolsó iteráció; [zárójelben: csak a melegindítás != optimum részhalmaz]")
        out.append("")
        out.append("| melegindítás | " + " | ".join(f"p={p}" for p in ps) + " |")
        out.append("|---|" + "---|" * len(ps))
        for ty in TYPES:
            cells = []
            for p in ps:
                row = allr[p]["by"].get(f"{ty}|{r}")
                if not row:
                    cells.append("-")
                    continue
                a, b = row["p_t"][0], row["p_t"][-1]
                nt = row["p_t_nonopt"]
                s = f"{pct(a)}->{pct(b)}"
                if nt is not None and ty not in ("unif",):
                    s += f" [{pct(nt[0])}->{pct(nt[-1])}]"
                cells.append(s)
            out.append(f"| {TNAME[ty]} | " + " | ".join(cells) + " |")
        out.append(f"| sima KM (r={r}) | " + " | ".join(pct(allr[p]['ref'][f'q{r}']) for p in ps) + " |")
        out.append("")
        out.append(f"melegindítás = optimum aránya: " + "; ".join(f"{ty}: " + ", ".join(pct(allr[p]['by'][f'{ty}|{r}']['warm_opt_frac'], 0) for p in ps if f'{ty}|{r}' in allr[p]['by']) for ty in TYPES if ty not in ('unif',)))
        for w in WS:
            out.append("")
            out.append(f"### r = {r}: TTS99 (w={w}: 1 lövés = {w} egység, +1 kiértékelés, +1 frissítés; T* = az optimális iterációszám)")
            out.append("")
            out.append("| módszer | " + " | ".join(f"p={p}" for p in ps) + " |")
            out.append("|---|" + "---|" * len(ps))
            for ty in TYPES:
                if ty == "opt":
                    continue
                cells = []
                for p in ps:
                    row = allr[p]["by"].get(f"{ty}|{r}")
                    if not row:
                        cells.append("-")
                        continue
                    cells.append(f"{fmt(row[f'tts_w{w}'])} (T*={row[f'Tstar_w{w}']}; nem-triv: {fmt(row[f'tts_nt_w{w}'])})")
                out.append(f"| IWS {TNAME[ty]} | " + " | ".join(cells) + " |")
            out.append(f"| sima KM r={r} | " + " | ".join(fmt(allr[p]['ref'][f'km_r{r}_w{w}']) for p in ps) + " |")
            out.append("| 1-opt újraindítások | " + " | ".join(fmt(allr[p]['ref']['ls_tts']) for p in ps) + " |")
            out.append("| SA (legjobb lépésszám) | " + " | ".join(fmt(allr[p]['ref']['sa_best_tts']) for p in ps) + " |")
            out.append("| kimerítő (3^p) | " + " | ".join(fmt(allr[p]['ref']['N']) for p in ps) + " |")
        out.append("")
        out.append(f"### r = {r}: klasszikus folytatás a melegindításból (megállás / 1-opt-csiszolás), TTS99 kiértékelésben")
        out.append("")
        out.append("| melegindítás | " + " | ".join(f"p={p}" for p in ps) + " |")
        out.append("|---|" + "---|" * len(ps))
        for ty in ("ls1opt", "sa3000", "sa200", "rand", "worst"):
            cells = []
            for p in ps:
                row = allr[p]["by"].get(f"{ty}|{r}")
                if not row:
                    cells.append("-")
                    continue
                cells.append(f"stop: {fmt(row['tts_class_stop'])} (P={pct(row['class_stop_success'],0)}%); csiszolás: {fmt(row['tts_polish'])} (P={pct(row['polish_success'],0)}%)")
            out.append(f"| {TNAME[ty]} | " + " | ".join(cells) + " |")
        out.append("")
        out.append(f"### r = {r}: P(opt) az utolsó iterációban a melegindítás és az optimum Hamming-távolsága szerint (p=n/t0)")
        for ty in ("ls1opt", "rand", "worst"):
            for p in ps:
                row = allr[p]["by"].get(f"{ty}|{r}")
                if row and "by_ham_last" in row:
                    out.append(f"- {ty}, p={p}: " + "; ".join(f"d={h}: n={v['n']}, {pct(v['p_0'])}->{pct(v['p_last'])} %" for h, v in row["by_ham_last"].items()))
    open(os.path.join(HERE, f"tables_eps{eps}_sc{sc}{SUF}.txt"), "w", encoding="utf-8").write("\n".join(out))
    print("\n".join(out))


if __name__ == "__main__":
    main()
