"""A hid_cikk JSON-jaibol tablak (tablak.md) es osszefoglalo szamok (summary.json).

    python report.py
"""
import math
import os

import numpy as np

import hc_core as H

OUT_MD = os.path.join(H.HERE, "tablak.md")
OUT_JS = os.path.join(H.HERE, "summary.json")
SHOW_SIG = [1e-3, 10 ** -2.5, 1e-2, 10 ** -1.5, 1e-1, 10 ** -0.5]
SHOW_SIG_RAW = [1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1]


def pc(v, d=1):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "–"
    return f"{100 * v:.{d}f}".replace(".", ",")


def fs(x):
    """sigma kiirasa"""
    if x is None:
        return "–"
    if x >= 0.01:
        return f"{x:.3f}".rstrip("0").rstrip(".").replace(".", ",")
    e = math.floor(math.log10(x))
    m = x / 10 ** e
    return f"{m:.1f}e{e}".replace(".", ",")


def fcross(v):
    val, flag = v
    if flag == "<":
        return f"< {fs(val)}"
    if flag == ">":
        return f"> {fs(val)}"
    return fs(val)


def idx_of(sigs, s):
    return int(np.argmin([abs(math.log10(x) - math.log10(s)) for x in sigs]))


# ----------------------------------------------------------------------------------------------- static
def lab_of(nm):
    if nm == "g+1":
        return "γmax+1"
    return nm.replace("g", "").replace(".", ",") + "·γmax"


def static_groups(data):
    """{(fam,p,m,role): {(form,name,norm): [records]}}"""
    G = {}
    for k, r in data.items():
        key = (r["fam"], r["p"], r["m"], r["role"])
        for f in r["forms"]:
            G.setdefault(key, {}).setdefault((f["form"], f["name"], f["norm"]), []).append(dict(f, lam_min=r["lam_min"], kap_min=r["kap_min"], gmax=r["gmax"]))
    return G


def mean_curve(recs, field="p_opt"):
    return np.mean([r[field] for r in recs], 0)


def select_name(sel_forms, form, norm="dwave"):
    """A kivalaszto peldanyok atlagos gorbejebol a legnagyobb sigma90 (holtversenynel sigma50); orakulum es cikk16 nem valaszthato."""
    best = None
    for (fk, name, nm), recs in sel_forms.items():
        if fk != form or nm != norm or name in ("orakulum", "cikk16"):
            continue
        sig = recs[0]["sigmas"]
        P = mean_curve(recs)
        s90 = H.crossing(sig, P, 0.9)
        s50 = H.crossing(sig, P, 0.5)
        sc = (s90[0] if s90[1] != "<" else 0.0, s50[0] if s50[1] != "<" else 0.0)
        if best is None or sc > best[0]:
            best = (sc, name)
    return best[1] if best else None


def static_row(recs):
    sig = recs[0]["sigmas"]
    P = mean_curve(recs)
    Pv = mean_curve(recs, "p_valid")
    qP = mean_curve(recs, "q_p_opt")
    qb = recs[0]["qbits"]
    gaps = [r["gap_cost_norm"] for r in recs if r["gap_cost_norm"] is not None]
    gi = [r["gap_inval_norm"] for r in recs if r.get("gap_inval_norm") is not None]
    gapc = np.array([[np.nan if g is None else g for g in r["gap"]] for r in recs], float)
    with np.errstate(all="ignore"):
        gapm = np.nanmean(gapc, 0)
    return dict(sig=sig, P=P, Pv=Pv, gapm=gapm, s90=H.crossing(sig, P, 0.9), s50=H.crossing(sig, P, 0.5),
                b90=H.bits_needed(qb, list(qP), 0.9), q4=float(qP[qb.index(4)]) if 4 in qb else None,
                gs0=float(np.mean([r["gs0"] for r in recs])), gap_med=float(np.median(gaps)) if gaps else None,
                ginv_med=float(np.median(gi)) if gi else None, n=len(recs), T=float(np.mean([r["T"] for r in recs])))


def static_tables(data, md, summ):
    G = static_groups(data)
    sizes = sorted({(f, p, m) for (f, p, m, role) in G}, key=lambda t: (t[0], t[2], t[1]))
    fam_name = {"F1": "cikk, kvantált", "F2": "cikk, kvantálatlan", "F3": "projekt (v3)", "F4": "nehéz család"}
    chosen = {}
    for form, title in (("OH", "One-hot büntetőtaggal (OH)"), ("DW", "Domain-wall (DW)"), ("KO", "Csak a költség (KO, az érvényes térben)")):
        md += [f"### {title}", ""]
        hdr = "| család | p | m | erősség | σ₉₀ | σ₅₀ | " + " | ".join(f"P(opt) σ={fs(s)}" for s in SHOW_SIG) + " | érvényes σ=0,1 | költségrés σ=0,032 | b₉₀ | P(opt) 4 bit | rés/s (medián) |"
        md += [hdr, "|" + "---|" * (hdr.count("|") - 1)]
        for fam, p, m in sizes:
            if fam == "F2":
                continue
            sel = G.get((fam, p, m, "selection"), {})
            tst = G.get((fam, p, m, "test"), {})
            if not tst:
                continue
            names = []
            if form == "KO":
                names = [("-", "–")]
            else:
                nm = select_name(sel, form)
                if nm:
                    names.append((nm, lab_of(nm) + " (választott)"))
                if (form, "cikk16", "dwave") in tst:
                    names.append(("cikk16", "λ = 16 (cikk)"))
                if form == "OH" and ("OH", "g+1", "dwave") in tst and nm != "g+1":
                    names.append(("g+1", "γmax+1 (projekt)"))
                if (form, "orakulum", "dwave") in tst:
                    names.append(("orakulum", "1,1·min (orákulum)"))
                if form == "DW" and m == 1 and (form, "m1", "dwave") in tst:
                    names = [("m1", "bináris")]
            for nm, lab in names:
                recs = tst.get((form, nm, "dwave"))
                if not recs:
                    continue
                r = static_row(recs)
                chosen[(fam, p, m, form, nm)] = r
                cells = " | ".join(pc(r["P"][idx_of(r["sig"], s)]) for s in SHOW_SIG)
                md.append(f"| {fam_name[fam]} | {p} | {m} | {lab} | {fcross(r['s90'])} | {fcross(r['s50'])} | {cells} | "
                          f"{pc(r['Pv'][idx_of(r['sig'], 0.1)])} | {pc(r['gapm'][idx_of(r['sig'], 10 ** -1.5)])} | {r['b90'] if r['b90'] else '> 12'} | {pc(r['q4'])} | {fs(r['gap_med']) if r['gap_med'] else '–'} |")
        md.append("")
    # lambda/kappa tengely: sigma90 eronkent (teszt), F3 p=5 es F1 p=5
    md += ["### A büntetőerősség mint tengely (teszt σ₉₀, illetve a zajmentes P(opt))", ""]
    for fam, p, m in [(f, p, m) for (f, p, m) in sizes if f in ("F1", "F3", "F4") and p in (4, 5, 6)]:
        tst = G.get((fam, p, m, "test"), {})
        for form, facs in (("OH", H.LAM_FACS), ("DW", H.KAP_FACS)):
            cells = []
            for name, _ in facs:
                recs = tst.get((form, name, "dwave"))
                if recs:
                    r = static_row(recs)
                    cells.append(f"{lab_of(name)}: {fcross(r['s90'])} ({pc(r['gs0'], 0)}%)")
            if cells:
                md.append(f"- **{fam_name[fam]}, p = {p}, {form}:** " + "; ".join(cells))
    md.append("")
    # normalas-ellenorzes
    md += ["### Normálás-ellenőrzés: D-Wave (|h| ≤ 4) vs kapus (|h| ≤ 1) σ₉₀, teszt", ""]
    for fam, p, m in sizes:
        tst = G.get((fam, p, m, "test"), {})
        if not any(k[2] == "gate" for k in tst):
            continue
        cells = []
        sel = G.get((fam, p, m, "selection"), {})
        for form in ("OH", "DW", "KO"):
            nm = "-" if form == "KO" else select_name(sel, form)
            a, b = tst.get((form, nm, "dwave")), tst.get((form, nm, "gate"))
            if a and b:
                cells.append(f"{form}({nm}): {fcross(static_row(a)['s90'])} → {fcross(static_row(b)['s90'])}")
        md.append(f"- {fam_name[fam]}, p = {p}: " + "; ".join(cells))
    md.append("")
    # sigma* ~ res/s ellenorzes: peldanyonkenti sigma50 / min(res)
    md += ["### Követi-e a tűrés a normált rést? (példányonként σ₅₀ / rés, teszt, D-Wave-normálás)", ""]
    ratios = {}
    for (fam, p, m, role), forms in G.items():
        if role != "test" or fam == "F2":
            continue
        for (fk, nm, norm), recs in forms.items():
            if norm != "dwave" or nm in ("0.25g", "0.5g") and fk != "KO":
                continue
            for rr in recs:
                g = [x for x in (rr["gap_cost_norm"], rr.get("gap_inval_norm")) if x is not None and x > 0]
                if rr["gs0"] < 1 or not g:
                    continue
                s50 = H.crossing(rr["sigmas"], rr["p_opt"], 0.5)
                if s50[1] != "=":
                    continue
                ratios.setdefault(fk, []).append(s50[0] / min(g))
    for fk, v in ratios.items():
        v = np.array(v)
        md.append(f"- {fk}: medián σ₅₀/rés = {np.median(v):.3f} (10–90%: {np.quantile(v, 0.1):.3f}–{np.quantile(v, 0.9):.3f}), {len(v)} példány×erősség")
    md.append("")
    summ["static"] = {f"{k[0]}|{k[1]}|{k[2]}|{k[3]}|{k[4]}": dict(s90=v["s90"], s50=v["s50"], b90=v["b90"], gs0=v["gs0"],
                                                               P=[float(x) for x in v["P"]], sig=v["sig"]) for k, v in chosen.items()}
    summ["ratios"] = {k: float(np.median(v)) for k, v in ratios.items()}
    return G


# ----------------------------------------------------------------------------------------------- symptom
def symptom_tables(md, summ):
    d = H.load_json(os.path.join(H.HERE, "symptom.json"), {})
    if not d:
        return
    for fam, sigs in (("F2", SHOW_SIG_RAW), ("F1", SHOW_SIG)):
        md += [f"### A cikk m = 1-es tünete ({'kvantálatlan cikk-példányok, csak ahol az optimumban nincs elutasítás (mint a cikkben)' if fam == 'F2' else 'kvantált cikk-példányok'}): P(alapállapot = optimum)", ""]
        hdr = "| p | változók (OH) | elutasítás az optimumban | felírás | σ₅₀ | " + " | ".join(f"σ={fs(s)}" for s in sigs) + " |"
        md += [hdr, "|" + "---|" * (hdr.count("|") - 1)]
        for p in range(2, 20):
            recs = [v for v in d.values() if v["fam"] == fam and v["p"] == p and (fam != "F2" or v["refused_in_opt"] == 0)]
            if not recs:
                continue
            ref = np.mean([v["refused_in_opt"] for v in recs])
            for name in ("OH16", "KO"):
                fr = [f for v in recs for f in v["forms"] if f["name"] == name]
                sig = fr[0]["sigmas"]
                P = np.mean([f["p_opt"] for f in fr], 0)
                s50 = H.crossing(sig, P, 0.5)
                summ.setdefault("symptom", {})[f"{fam}|{p}|{name}"] = dict(s50=s50, P=[float(x) for x in P], sig=sig)
                md.append(f"| {p} ({len(recs)} db) | {2 * p} | {ref:.1f}".replace(".", ",") + f" | {'OH, λ = 16' if name == 'OH16' else 'KO'} | {fcross(s50)} | " +
                          " | ".join(pc(P[idx_of(sig, s)]) for s in sigs) + " |")
        md.append("")
    # OH ervenyesre szoritott kozelites vs teljes (static_results F2 m=1)
    st = H.load_json(os.path.join(H.HERE, "static_results.json"), {})
    diffs = []
    for k, r in st.items():
        if r["fam"] != "F2" or r["m"] != 1 or r["role"] != "test":
            continue
        full = [f for f in r["forms"] if f["form"] == "OH" and f["name"] == "cikk16"]
        sy = d.get(f"F2|{r['p']}|{r['seed']}")
        if not full or not sy:
            continue
        a = np.array(full[0]["p_opt"])
        b = np.array([f for f in sy["forms"] if f["name"] == "OH16"][0]["p_opt"])
        sig = np.array(full[0]["sigmas"])
        msk = sig <= 1e-2
        diffs.append(np.abs(a[msk] - b[msk]).max())
    if diffs:
        md.append(f"Az érvényesre szorított OH(16) közelítés és a teljes leszámolás legnagyobb eltérése σ ≤ 0,01-en "
                  f"(p ≤ 10, {len(diffs)} példány, eltérő zajhúzással): {max(diffs):.3f}.")
        md.append("")
        summ["symptom_approx_maxdiff"] = float(max(diffs))


# ----------------------------------------------------------------------------------------------- QAOA
def qaoa_tables(md, summ):
    d = H.load_json(os.path.join(H.HERE, "qaoa_noise.json"), {})
    if d:
        md += ["### Ideális QAOA zajos fázisszögekkel (12 qubit, p = 4, 30 tesztpéldány, kapus normálás, 50 húzás)", ""]
        sh = [0.0, 1e-2, 10 ** -1.5, 1e-1, 10 ** -0.5, 1.0]
        hdr = "| család | felírás | r | választás | " + " | ".join(f"P(opt) σ={fs(s) if s else '0'}" for s in sh) + " | σ_rel90 | érvényes σ=0 → 0,1 | utószűrt σ=0 |"
        md += [hdr, "|" + "---|" * (hdr.count("|") - 1)]
        for key, v in sorted(d.items()):
            sig = v["sigmas"]
            P = np.array(v["mean_p_opt"])
            rel = H.crossing(sig[1:], P[1:] / P[0], 0.9)
            i1 = idx_of(sig[1:], 0.1) + 1
            cells = " | ".join(pc(P[0 if s == 0 else idx_of(sig[1:], s) + 1], 2) for s in sh)
            md.append(f"| {v['fam']} | {v['method']} | {v['r']} | {v['desc']} | {cells} | {fcross(rel)} | "
                      f"{pc(v['mean_p_valid'][0])} → {pc(v['mean_p_valid'][i1])} | {pc(v['mean_p_post'][0], 2)} |")
            summ.setdefault("qaoa_noise", {})[key] = dict(P0=float(P[0]), rel90=rel, P=[float(x) for x in P], sig=sig)
        md.append("")


def paper_table(md, summ):
    q = H.load_json(os.path.join(H.HERE, "qaoa_paper.json"), {})
    t = H.load_json(os.path.join(H.HERE, "tabu_small.json"), {})
    if not (q or t):
        return
    md += ["### A cikk saját beállításai (kvantált β 1–5, γ = 15, λ = 16), m = 2, 30 tesztpéldány: P(opt) mintánként / újraindításonként", ""]
    cols = []
    rows = {}
    for p in (4, 5, 6, 7):
        tr = t.get(f"F1|p{p}")
        R = rows.setdefault(p, {})
        if tr:
            R["véletlen érvényes"] = np.mean([x["random_valid"] for x in tr])
            R["1-opt (kiosztás)"] = np.mean([x["oneopt"] for x in tr])
            R["SA (kiosztás, 3000 lépés)"] = np.mean([x["sa_assign"] for x in tr])
            for sw in (100, 1000):
                R[f"SA bitszintű, {sw} söprés"] = np.mean([x[f"sa_bit{sw}"]["p_opt"] for x in tr])
                R[f"SA bitszintű, {sw} söprés: érvényes"] = np.mean([x[f"sa_bit{sw}"]["p_valid"] for x in tr])
            for b in (100, 1000, 10000):
                R[f"tabu, {b} lépés"] = np.mean([x[f"tabu{b}"]["p_opt"] for x in tr])
        for method, lab in (("KM", "KM-QAOA"), ("PEN", "büntetőtagos QAOA, λ = 16"), ("DW", "DW-QAOA")):
            for r in (3, 6, 12):
                v = q.get(f"F1|p{p}|{method}|r{r}")
                if v:
                    R[f"{lab}, r = {r}"] = v["mean_p_opt"]
                    if method != "KM":
                        R[f"{lab}, r = {r}: érvényes"] = v["mean_p_valid"]
    for R in rows.values():
        for k in R:
            if k not in cols:
                cols.append(k)
    md += ["| módszer | p = 4 (12 qubit) | p = 5 | p = 6 | p = 7 |", "|---|---|---|---|---|"]
    for c in cols:
        md.append(f"| {c} | " + " | ".join(pc(rows[p].get(c), 2) if c in rows[p] else "–" for p in (4, 5, 6, 7)) + " |")
    md.append("")
    summ["paper_table"] = {str(p): {k: float(v) for k, v in R.items()} for p, R in rows.items()}


def tabu_paper(md, summ):
    d = H.load_json(os.path.join(H.HERE, "tabu_paper.json"), {})
    if not d:
        return
    for fam in ("F2", "F1"):
        md += [f"### Saját tabukeresés a cikk méretein ({'kvantálatlan' if fam == 'F2' else 'kvantált'}, λ = 16), 5 példány × 50 újraindítás: P(opt) újraindításonként [érvényes]", ""]
        md += ["| m | p | változók | optimum | 100 lépés | 1000 lépés | 10 000 lépés | SA bitszintű 1000 söprés | legalább egy optimum az 50-ből (10 000 lépés) |",
               "|---|---|---|---|---|---|---|---|---|"]
        for m in (1, 10, 19):
            for p in range(2, 20):
                rows = d.get(f"{fam}|m{m}|p{p}")
                if not rows:
                    continue
                cells = []
                for b in (100, 1000, 10000):
                    cells.append(f"{pc(np.mean([r[f'tabu{b}']['p_opt'] for r in rows]), 0)} [{pc(np.mean([r[f'tabu{b}']['p_valid'] for r in rows]), 0)}]")
                sa = rows[0].get("sa_bit1000")
                sa_c = f"{pc(np.mean([r['sa_bit1000']['p_opt'] for r in rows]), 0)} [{pc(np.mean([r['sa_bit1000']['p_valid'] for r in rows]), 0)}]" if sa else "–"
                anyopt = sum(r["tabu10000"]["any_opt"] for r in rows)
                md.append(f"| {m} | {p} | {p * (m + 1)} | {rows[0]['known']} | " + " | ".join(cells) + f" | {sa_c} | {anyopt}/{len(rows)} |")
                summ.setdefault("tabu_paper", {})[f"{fam}|m{m}|p{p}"] = {f"tabu{b}": float(np.mean([r[f'tabu{b}']['p_opt'] for r in rows])) for b in (100, 1000, 10000)}
        md.append("")


def main():
    md = ["# Híd a kiinduló cikkhez: táblák (a `report.py` generálja)", ""]
    summ = {}
    st = H.load_json(os.path.join(H.HERE, "static_results.json"), {})
    if st:
        md += ["## Statikus elemzés: a programozott probléma alapállapota (tökéletes megoldó), D-Wave-normálás", ""]
        static_tables(st, md, summ)
    symptom_tables(md, summ)
    md += ["## Dinamika és a cikk beállításai", ""]
    qaoa_tables(md, summ)
    paper_table(md, summ)
    tabu_paper(md, summ)
    with open(OUT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(md) + "\n")
    H.save_json(OUT_JS, summ)
    print(f"{OUT_MD} kesz ({len(md)} sor)")


if __name__ == "__main__":
    main()
