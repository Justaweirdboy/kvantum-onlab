"""Elemzes: ilp_results.json + heur_results.json + qaoa_hard.json + ablak.json -> tablak.md, osszegzes.json.
Csak olvas es szamol (nincs uj kereses)."""
import math

import numpy as np

import nk_common as K

n99 = K.n99
B6 = 1e6


def fmt(x, d=1):
    if x is None or (isinstance(x, float) and (math.isnan(x))):
        return "–"
    if isinstance(x, float) and math.isinf(x):
        return "∞"
    if abs(x) >= 1e5:
        e = int(math.floor(math.log10(abs(x))))
        return f"{x / 10 ** e:.1f}·10^{e}".replace(".", ",")
    s = f"{x:,.{d}f}".replace(",", " ").replace(".", ",")
    return s


def pc(x, d=1):
    return "–" if x is None else fmt(100 * x, d) + "%"


# ----------------------------------------------------------------------------- 1. resz
def reference(r_ilp, r_heur):
    """(opt, igazolt?) — igazolt: A vagy B optimumot bizonyitott."""
    cands = []
    for m in ("A", "B"):
        x = r_ilp.get(m)
        if x and x.get("proven"):
            return float(x["fun"]), True
        if x and x.get("fun") is not None and not (isinstance(x["fun"], float) and math.isnan(x["fun"])):
            cands.append(float(x["fun"]))
    if r_heur is not None:
        cands.append(float(r_heur["best_known"]))
    return (min(cands) if cands else math.nan), False


def heur_metrics(h, opt):
    o = {}
    tol = K.HIT_TOL
    # 1-opt
    oo = h["one_opt"]
    cnt = sum(k for v, k in oo["low"] if v <= opt + tol)
    q = cnt / oo["starts"]
    E = oo["evals_per_start"]
    o["1opt_q"], o["1opt_E"], o["1opt_found"] = q, E, cnt > 0
    o["1opt_tts"] = E * n99(q) if q > 0 else math.inf
    o["1opt_q_ub"] = 3.0 / oo["starts"] if q == 0 else q
    o["1opt_P6"] = 1 - (1 - q) ** math.floor(B6 / E) if q > 0 else 0.0
    # SA
    best_tts, P6, found = math.inf, 0.0, False
    for r in h["sa"]["runs"]:
        b = np.array(r["best"])
        P = float(np.mean(b <= opt + tol))
        found |= P > 0
        if P > 0:
            best_tts = min(best_tts, (r["L"] + 1) * n99(P))
            if r["L"] + 1 <= B6:
                P6 = max(P6, 1 - (1 - P) ** math.floor(B6 / (r["L"] + 1)))
        o[f"sa_P{r['L']}"] = P
    o["sa_tts"], o["sa_P6"], o["sa_found"] = best_tts, P6, found
    # tabu
    t = h["tabu"]
    cpb = np.array(t["cp_best"])
    ev = np.array(t["cp_evals"])
    Pcp = (cpb <= opt + tol).mean(1)
    tts = [e * n99(P) for e, P in zip(ev, Pcp) if P > 0]
    o["tabu_tts"] = min(tts) if tts else math.inf
    o["tabu_P6"] = max([1 - (1 - P) ** math.floor(B6 / e) for e, P in zip(ev, Pcp) if e <= B6 and P > 0], default=0.0)
    o["tabu_found6"] = bool(any(P > 0 for e, P in zip(ev, Pcp) if e <= B6))
    o["tabu_Pend"] = float(np.mean(np.array(t["best"]) <= opt + tol))
    o["found6"] = bool(o["1opt_found"] and E <= B6) or bool(o["sa_found"]) or o["tabu_found6"]
    o["best_tts"] = min(o["1opt_tts"], o["sa_tts"], o["tabu_tts"])
    o["heur_best"] = float(h["best_known"])
    return o


def part1(ilp, heur):
    hmap = {(r["family"], r["p"], r["idx"]): r for r in heur["rows"]} if heur else {}
    groups = {}
    for r in ilp["rows"]:
        key = (r["family"], r["p"])
        h = hmap.get((r["family"], r["p"], r["idx"]))
        opt, cert = reference(r, h)
        e = dict(name=r["name"], idx=r["idx"], opt=opt, cert=cert, A=r.get("A"), B=r.get("B"),
                 lp_glob=r["lp_glob"], lp_tri=r["lp_triglob"], t_target=r.get("t_target"))
        lbs = [r["lp_triglob"]] + [r[m]["dual"] for m in ("A", "B") if r.get(m) and r[m].get("dual") is not None
                                    and not math.isnan(r[m]["dual"])]
        e["lb"] = max(lbs)
        if h is not None:
            e["heur"] = heur_metrics(h, opt)
            inc = [float(r[m]["fun"]) for m in ("A", "B") if r.get(m) and r[m].get("fun") is not None and not math.isnan(r[m]["fun"])]
            e["ilp_inc"] = min(inc) if inc else None
            e["heur_beats_ilp"] = e["ilp_inc"] is not None and h["best_known"] < e["ilp_inc"] - K.HIT_TOL
            e["ilp_beats_heur"] = e["ilp_inc"] is not None and e["ilp_inc"] < h["best_known"] - K.HIT_TOL
            m_best = [h["one_opt"]["low"][0][0], min(h["tabu"]["best"]), min(min(x["best"]) for x in h["sa"]["runs"])]
            e["methods_agree"] = all(abs(v - h["best_known"]) <= K.HIT_TOL for v in m_best)
            e["tabu_agree"] = abs(m_best[1] - h["best_known"]) <= K.HIT_TOL
        groups.setdefault(key, []).append(e)
    return groups


def table1(groups):
    lines = ["| család | p (qubit) | n | A igazolt | A csomópont, medián [max] | B igazolt | B csomópont, medián [max] | B idő, medián | "
             "LP glob / opt | LP 3szög+glob / opt | opt. elutasítás / p | = T(p) |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for (fam, p), es in sorted(groups.items(), key=lambda kv: ({"v2": 0, "hard": 1, "hardx": 2}[kv[0][0]], kv[0][1])):
        As = [e["A"] for e in es if e["A"] is not None]
        Bs = [e["B"] for e in es if e["B"] is not None]
        a_ok = f"{sum(a['proven'] for a in As)}/{len(As)}" if As else "–"
        a_n = f"{fmt(float(np.median([a['nodes'] for a in As])), 0)} [{fmt(float(max(a['nodes'] for a in As)), 0)}]" if As else "–"
        a_stop = sorted({a["stop"] for a in As if not a["proven"]})
        if a_stop:
            a_ok += " (" + ", ".join(a_stop) + ")"
        b_ok = f"{sum(b['proven'] for b in Bs)}/{len(Bs)}" if Bs else "–"
        b_stop = sorted({b["stop"] for b in Bs if not b["proven"]})
        if b_stop:
            b_ok += " (" + ", ".join(b_stop) + ")"
        b_n = f"{fmt(float(np.median([b['nodes'] for b in Bs])), 0)} [{fmt(float(max(b['nodes'] for b in Bs)), 0)}]" if Bs else "–"
        b_t = fmt(float(np.median([b["time_s"] for b in Bs])), 1) + " s" if Bs else "–"
        cert = [e for e in es if e["cert"]]
        lg = fmt(float(np.median([e["lp_glob"] / e["opt"] for e in cert])), 3) if cert else "–"
        lt = fmt(float(np.median([e["lp_tri"] / e["opt"] for e in cert])), 3) if cert else "–"
        refs = [e["B"].get("n_refused") for e in es if e["B"] is not None and e["B"].get("n_refused") is not None]
        rf = fmt(float(np.mean(refs)) / p, 2) if refs else "–"
        tt = (f"{sum(1 for e in es if e['B'] is not None and e['B'].get('n_refused') == e['t_target'] and e['B']['proven'])}/{len(Bs)}"
              if fam != "v2" and Bs else "–")
        lines.append(f"| {fam} | {p} ({3 * p}) | {len(es)} | {a_ok} | {a_n} | {b_ok} | {b_n} | {b_t} | {lg} | {lt} | {rf} | {tt} |")
    return "\n".join(lines)


def table2(groups):
    lines = ["| család | p | n (igazolt) | heurisztika megtalálja (≤ 10⁶ kiért.) | P(≤10⁶): 1-opt / SA / tabu, medián | "
             "TTS₉₉ kiért.: 1-opt / SA / tabu, medián | 1-opt q/indítás, medián | heur. < ILP-inc. / ILP-inc. < heur. | 3 módszer egyezik / tabu = legjobb | rés a korláthoz (nem igazolt), medián [max] |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for (fam, p), es in sorted(groups.items(), key=lambda kv: ({"v2": 0, "hard": 1, "hardx": 2}[kv[0][0]], kv[0][1])):
        hs = [e for e in es if "heur" in e]
        if not hs:
            continue
        cert = [e for e in hs if e["cert"]]
        found = f"{sum(e['heur']['found6'] for e in cert)}/{len(cert)}" if cert else "–"
        med = lambda k: float(np.median([e["heur"][k] for e in hs]))
        P6 = f"{pc(med('1opt_P6'), 0)} / {pc(med('sa_P6'), 0)} / {pc(med('tabu_P6'), 0)}"
        tts = f"{fmt(med('1opt_tts'), 0)} / {fmt(med('sa_tts'), 0)} / {fmt(med('tabu_tts'), 0)}"
        q = pc(med("1opt_q"), 2)
        n_inc = sum(e.get("ilp_inc") is not None for e in hs)
        beats = f"{sum(e.get('heur_beats_ilp', False) for e in hs)} / {sum(e.get('ilp_beats_heur', False) for e in hs)} (n={n_inc})"
        agree = f"{sum(e['methods_agree'] for e in hs)}/{len(hs)} / {sum(e['tabu_agree'] for e in hs)}/{len(hs)}"
        unc = [e for e in hs if not e["cert"]]
        gaps = [(e["opt"] - e["lb"]) / e["opt"] for e in unc]
        gap = f"{pc(float(np.median(gaps)), 1)} [{pc(float(max(gaps)), 1)}]" if unc else "–"
        lines.append(f"| {fam} | {p} | {len(hs)} ({len(cert)}) | {found} | {P6} | {tts} | {q} | {beats} | {agree} | {gap} |")
    return "\n".join(lines)


def frontier(groups):
    out = {}
    for fam in ("v2", "hard", "hardx"):
        ps = sorted(p for f, p in groups if f == fam)
        fa = fb = None
        for p in ps:
            es = groups[(fam, p)]
            As = [e["A"] for e in es if e["A"] is not None]
            if fa is None and As and sum(not a["proven"] for a in As) >= 0.5 * len(As):
                fa = p
            Bs = [e["B"] for e in es if e["B"] is not None]
            if fb is None and Bs and sum(not b["proven"] for b in Bs) >= 0.5 * len(Bs):
                fb = p
        k2 = {p: (all(e["heur"]["found6"] for e in groups[(fam, p)] if e["cert"] and "heur" in e),
                  sum(1 for e in groups[(fam, p)] if e["cert"] and "heur" in e)) for p in ps}
        out[fam] = dict(p_A=fa, p_B=fb, K2=k2, sizes=ps)
    return out


# ----------------------------------------------------------------------------- 2. resz
def grover(n_opt, N, r):
    return math.sin((2 * r + 1) * math.asin(math.sqrt(n_opt / N))) ** 2


def part2(qrows, heur_groups=None, w_real=None):
    RS = (3, 4, 12)
    res = {}
    for p in (4, 6, 8, 10, 12):
        R = [x for x in qrows if x["p"] == p]
        b = np.array([x["basin"] for x in R])
        Eu = np.array([x["Eu"] for x in R])
        T1 = Eu * np.array([n99(v) for v in b])
        T1_pool = Eu.mean() * n99(b.mean())
        d = dict(n=len(R), basin=float(b.mean()), Eu=float(Eu.mean()), tts_1opt_med=float(np.median(T1)), tts_1opt_pool=T1_pool)
        best_cl = None
        if heur_groups is not None and ("hard", p) in heur_groups:
            hb = {e["name"]: e["heur"]["best_tts"] for e in heur_groups[("hard", p)] if "heur" in e}
            if len(hb) == len(R):
                best_cl = np.array([min(hb[x["name"]], t) for x, t in zip(R, T1)])
                d["tts_best_med"] = float(np.median(best_cl))
        for r in RS:
            q = np.array([x[f"q{r}"] for x in R])
            h = np.array([x[f"h{r}"] for x in R])
            E = np.array([x[f"E{r}"] for x in R])
            nq = np.array([n99(v) for v in q])
            nh = np.array([n99(v) for v in h])
            w2 = T1 / nq - 2
            w1 = T1 / nq - 1
            wh = T1 / nh - E - 1
            d[r] = dict(q=float(q.mean()), q_med=float(np.median(q)), h=float(h.mean()), E=float(E.mean()),
                        w2_med=float(np.median(w2)), w2_q1=float(np.percentile(w2, 25)), w2_q3=float(np.percentile(w2, 75)),
                        w1_med=float(np.median(w1)),
                        w2_pool=T1_pool / n99(q.mean()) - 2, w1_pool=T1_pool / n99(q.mean()) - 1,
                        wh_med=float(np.median(wh)), wh_q1=float(np.percentile(wh, 25)), wh_q3=float(np.percentile(wh, 75)),
                        wh_pool=T1_pool / n99(h.mean()) - E.mean() - 1,
                        G=float(np.mean([grover(x["n_opt"], x["N"], r) for x in R])),
                        Gmax=float(np.mean([max(grover(x["n_opt"], x["N"], rr) for rr in range(0, r + 1)) for x in R])),
                        G1=grover(1, R[0]["N"], r),
                        h_over_basin_med=float(np.median(h / b)), dE_med=float(np.median(Eu - E)),
                        wh_hb1_med=float(np.median(T1 / np.array([n99(v) for v in b]) - E - 1)))
            if best_cl is not None:
                d[r]["w2_best_med"] = float(np.median(best_cl / nq - 2))
                d[r]["wh_best_med"] = float(np.median(best_cl / nh - E - 1))
        res[p] = d
    return res


def table3(p2):
    lines = ["| p (qubit) | 1-opt: P/indítás · kiért./indítás · TTS₉₉ | r | KM q (átlag) | w*, KM, (w+2): medián [IQR] · összevont | "
             "w*, (w+1) összevont | hibrid h · E[kiért.] | w*, hibrid: medián [IQR] · összevont | w*, KM vs legjobb klasszikus | hibrid: h/medence · (Eu − E), medián |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for p, d in p2.items():
        for j, r in enumerate((3, 4, 12)):
            x = d[r]
            head = (f"{p} ({3 * p}) | {pc(d['basin'])} · {fmt(d['Eu'], 0)} · {fmt(d['tts_1opt_med'], 0)}" if j == 0 else " | ")
            lines.append(f"| {head} | {r} | {pc(x['q'], 2)} | {fmt(x['w2_med'])} [{fmt(x['w2_q1'])}; {fmt(x['w2_q3'])}] · {fmt(x['w2_pool'])} | "
                         f"{fmt(x['w1_pool'])} | {pc(x['h'])} · {fmt(x['E'], 0)} | {fmt(x['wh_med'])} [{fmt(x['wh_q1'])}; {fmt(x['wh_q3'])}] · "
                         f"{fmt(x['wh_pool'])} | {fmt(x.get('w2_best_med'))} | {fmt(x['h_over_basin_med'], 2)} · {fmt(x['dE_med'], 0)} |")
    return "\n".join(lines)


def table4(p2):
    lines = ["| p | r | KM P(opt) | Grover, valódi n_opt, pontosan r kör | Grover, legjobb r' ≤ r | Grover, n_opt = 1 | KM / Grover (r kör) |",
             "|---|---|---|---|---|---|---|"]
    for p, d in p2.items():
        for r in (3, 4, 12):
            x = d[r]
            lines.append(f"| {p} | {r} | {pc(x['q'], 2)} | {pc(x['G'], 2)} | {pc(x['Gmax'], 2)} | {pc(x['G1'], 2)} | {fmt(x['q'] / x['G'], 2)} |")
    return "\n".join(lines)


def table5(abl, groups, qrows):
    """1 ms-os ablak: idok, inditasok, siker 1 ms alatt (1-opt q: hard p<=12 egzakt medence, hardx a heurisztika-futasokbol)."""
    rows = abl["rows"]
    ts = abl["meta"]["t_shot_ms"]
    lines = ["| p (qubit) | kiért./indítás | projekt: ms/indítás · µs/kiért. | vektoros, 1-es köteg: ms/indítás | vektoros, 1024-es köteg: µs/indítás · ns/kiért. | "
             "indítás 1 ms-ba: projekt / vektoros | 1-opt q/indítás (medián) | P(siker) 1 ms alatt: projekt / vektoros | w_valódi = t_lövés/t_kiért.: projekt / vektoros |",
             "|---|---|---|---|---|---|---|---|---|"]
    out = {}
    for p in sorted({r["p"] for r in rows}):
        R = [r for r in rows if r["p"] == p]
        med = lambda f: float(np.median([f(r) for r in R]))
        ev = med(lambda r: r["evals_per_start"])
        tp = med(lambda r: r["t_start_proj"])
        tpe = med(lambda r: r["t_eval_proj"])
        t1 = med(lambda r: r["t_start_vec"]["1"])
        tb = med(lambda r: r["t_start_vec"]["1024"])
        tbe = med(lambda r: r["t_eval_vec"]["1024"])
        n_p = int(med(lambda r: r["starts_in_1ms_proj"]))
        n_v = int(med(lambda r: r["starts_in_1ms_vec"]))
        fam = "hard" if p <= 12 else "hardx"
        q = None
        if groups is not None and (fam, p) in groups:
            q = float(np.median([e["heur"]["1opt_q"] for e in groups[(fam, p)] if "heur" in e]))
        if qrows and any(x["p"] == p for x in qrows):
            q = float(np.median([x["basin"] for x in qrows if x["p"] == p]))      # egzakt medence, peldanyonkent
        Pp = None if q is None else 1 - (1 - q) ** n_p
        Pv = None if q is None else 1 - (1 - q) ** n_v
        wp = (np.mean(ts) * 1e-3) / tpe
        wv = (np.mean(ts) * 1e-3) / tbe
        out[p] = dict(ev=ev, t_proj=tp, t_eval_proj=tpe, t_vec1=t1, t_vec1024=tb, t_eval_vec=tbe, n_proj=n_p, n_vec=n_v, q=q, P_proj=Pp, P_vec=Pv,
                      w_real_proj=wp, w_real_vec=wv)
        lines.append(f"| {p} ({3 * p}) | {fmt(ev, 0)} | {fmt(tp * 1e3, 2)} · {fmt(tpe * 1e6, 1)} | {fmt(t1 * 1e3, 2)} | {fmt(tb * 1e6, 1)} · {fmt(tbe * 1e9, 0)} | "
                     f"{n_p} / {n_v} | {pc(q, 2)} | {pc(Pp, 1)} / {pc(Pv, 1)} | {fmt(wp, 0)} / {fmt(wv, 0)} |")
    return "\n".join(lines), out


def main():
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    ilp = K.load_json(K.HERE + "/ilp_results.json")
    heur = K.load_json(K.HERE + "/heur_results.json")
    qh = K.load_json(K.HERE + "/qaoa_hard.json")
    abl = K.load_json(K.HERE + "/ablak.json")
    out, md = {}, []
    groups = None
    if ilp:
        groups = part1(ilp, heur)
        md += ["## T1. ILP", table1(groups), "", "## T2. Heurisztikák az igazolt optimumhoz", table2(groups), ""]
        fr = frontier(groups)
        out["frontier"] = fr
        md += ["## Határ", "```", str(fr), "```", ""]
    if qh:
        p2 = part2(qh["rows"], groups)
        out["part2"] = {str(k): {str(kk): vv for kk, vv in v.items()} for k, v in p2.items()}
        md += ["## T3. w*", table3(p2), "", "## T4. Grover", table4(p2), ""]
    if abl:
        t5, o5 = table5(abl, groups, qh["rows"] if qh else None)
        out["ablak"] = {str(k): v for k, v in o5.items()}
        md += ["## T5. 1 ms-os ablak", t5, ""]
    K.save_json(K.HERE + "/osszegzes.json", out)
    with open(K.HERE + "/tablak.md", "w", encoding="utf-8") as f:
        f.write("# Táblák (nk_report.py, automatikusan generálva)\n\n" + "\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
