"""1. resz kiertekelese: k*(p, r), bootstrap, trend-iteletek (a terv.md szabalyai szerint), peldanyonkenti k_i,
atlagter-QAOA vs Potts-MFA azonos melysegen, Q-szabalyos erzekenyseg, az i20-i29 reszhalmaz.

    python ak_report1.py  -> part1_an.json, part1_tablak.md"""
import math
import os
import sys

sys.dont_write_bytecode = True
import json  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PS = (6, 8, 10, 12)
RS = (12, 32, 64)
K_MAX = 64
B = 2000
SEED = 20261129


def load(p, method):
    return json.load(open(os.path.join(HERE, f"part1_{method}_p{p}.json"), encoding="utf-8"))


def curves(p, method, rule):
    d = load(p, method)["depth"]
    Ds = sorted(int(k) for k in d)
    Q = np.array([d[str(D)][f"test_{rule}"]["Q"] for D in Ds])        # (nD, 20)
    return np.array(Ds), Q


def crossing(Ds, m, target, r):
    """k* = D*/r az elso atlepesnel (log D-ben linearis interpolacio). Visszaad (k, cenzura): 'L' balrol, 'R' jobbrol, '' nincs."""
    ok = np.nonzero(m >= target)[0]
    ok = ok[Ds[ok] <= K_MAX * r]
    if len(ok) == 0:
        return 2.0 * K_MAX, "R"
    j = ok[0]
    if j == 0:
        return Ds[0] / r, "L"
    d0, d1, m0, m1 = Ds[j - 1], Ds[j], m[j - 1], m[j]
    f = (target - m0) / (m1 - m0) if m1 > m0 else 1.0
    return math.exp(math.log(d0) + f * (math.log(d1) - math.log(d0))) / r, ""


def kstar_all(method, rule, sub=None, rng=None):
    """Pontbecsles es bootstrap k*-ra minden (p, r)-re. sub: tesztindex-reszhalmaz (pl. i20-i29 -> 10..19)."""
    res = {}
    boots = {}
    for p in PS:
        ex = load(p, "exact")["depth"]
        Ds, Q = curves(p, method, rule)
        idx = np.arange(Q.shape[1]) if sub is None else np.array(sub)
        for r in RS:
            if str(r) not in ex:
                continue
            qe = np.array(ex[str(r)][f"test_{rule}"]["Q"])
            k, cen = crossing(Ds, Q[:, idx].mean(1), qe[idx].mean(), r)
            # peldanyonkenti k_i
            ki = []
            for i in idx:
                kk, cc = crossing(Ds, Q[:, i], qe[i], r)
                ki.append((kk, cc))
            reached = [kk for kk, cc in ki if cc != "R"]
            res[f"{p}|{r}"] = dict(k=k, cens=cen, exact_mean=float(qe[idx].mean()),
                                   k_i_median=float(np.median([kk for kk, _ in ki])), frac_reached=len(reached) / len(ki),
                                   k_i=[[float(kk), cc] for kk, cc in ki])
            if rng is not None:
                bk = []
                for _ in range(B):
                    ii = rng.choice(idx, size=len(idx), replace=True)
                    kk, cc = crossing(Ds, Q[:, ii].mean(1), qe[ii].mean(), r)
                    bk.append(kk)
                bk = np.array(bk)
                boots[f"{p}|{r}"] = bk
                res[f"{p}|{r}"]["k_ci"] = [float(np.percentile(bk, 2.5)), float(np.percentile(bk, 97.5))]
                res[f"{p}|{r}"]["frac_R_boot"] = float(np.mean(bk >= 2 * K_MAX - 1e-9))
    # trend
    trend = {}
    for r in RS:
        pav = [p for p in PS if f"{p}|{r}" in res]
        if len(pav) < 2:
            continue
        y = np.array([math.log2(res[f"{p}|{r}"]["k"]) for p in pav])
        x = np.array(pav, float)
        b = float(np.polyfit(x, y, 1)[0])
        ent = dict(b=b, growth_6_12=2 ** (6 * b), log2k=y.tolist(), ps=pav)
        if rng is not None:
            bb = []
            for j in range(B):
                yy = np.array([math.log2(boots[f"{p}|{r}"][j]) for p in pav])
                bb.append(np.polyfit(x, yy, 1)[0])
            lo, hi = float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))
            ent.update(b_ci=[lo, hi])
            if lo > 0 and 6 * b >= 2:
                v = "nő"
            elif 6 * hi <= 1:
                v = "nem nő"
            else:
                v = "eldöntetlen"
            ent["verdict"] = v
        trend[str(r)] = ent
    if rng is not None:
        vs = [trend[str(r)]["verdict"] for r in RS if str(r) in trend]
        if vs.count("nem nő") >= 2 and "nő" not in vs:
            ov = "nem nő"
        elif vs.count("nő") >= 2 and "nem nő" not in vs:
            ov = "nő"
        else:
            ov = "eldöntetlen"
        trend["overall"] = ov
    return res, trend


def pc(x, d=2):
    return f"{100*x:.{d}f}".replace(".", ",")


def kf(k, c):
    s = f"{k:.2f}".replace(".", ",") if k < 10 else f"{k:.0f}"
    return ("≤ " + s) if c == "L" else ("> 64" if c == "R" else s)


def main():
    rng = np.random.default_rng(SEED)
    out = {}
    for method in ("mf", "mfa"):
        for rule in ("E", "Q"):
            res, trend = kstar_all(method, rule, rng=rng if rule == "E" else np.random.default_rng(SEED + 1))
            out[f"{method}|{rule}"] = dict(res=res, trend=trend)
        res, trend = kstar_all(method, "E", sub=list(range(10, 20)), rng=np.random.default_rng(SEED + 2))
        out[f"{method}|E|i20-29"] = dict(res=res, trend=trend)
    # tablak
    L = []
    L.append("### Pontos KM-QAOA a teszten (20 példány), átlagos P(opt) %")
    L.append("")
    L.append("| p | 1-opt medence | r = 12 projekt | r = 12 E | r = 32 E | r = 64 E | r = 12 Q | r = 32 Q | r = 64 Q | E-rámpa (dg, db) r = 12 / 32 / 64 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    exact_tab = {}
    for p in PS:
        e = load(p, "exact")
        dd = e["depth"]
        basin = np.mean(e["meta"]["test_basin_1opt"])
        cells = [pc(basin, 1), pc(np.mean(dd["12"]["test_project"]["Q"]))]
        cells += [pc(np.mean(dd[str(r)]["test_E"]["Q"])) if str(r) in dd else "fut" for r in RS]
        cells += [pc(np.mean(dd[str(r)]["test_Q"]["Q"])) if str(r) in dd else "fut" for r in RS]
        cells.append(" / ".join((f"({dd[str(r)]['test_E']['x']:.2f}, {dd[str(r)]['test_E']['y']:.3f})" + ("" if dd[str(r)]['search']['E']['interior'] else " perem")).replace(".", ",") if str(r) in dd else "fut" for r in RS))
        L.append(f"| {p} | " + " | ".join(cells) + f" |")
    L.append("")
    L.append("### Átlagtér-QAOA és Potts-MFA a teszten (E-szabály), átlagos P(opt) % mélységenként")
    L.append("")
    Dshow = (3, 6, 12, 24, 32, 64, 128, 256, 512, 1024, 2048, 4096)
    L.append("| p | módszer | " + " | ".join(f"D = {D}" for D in Dshow) + " |")
    L.append("|---|---|" + "---|" * len(Dshow))
    for p in PS:
        for method, nm in (("mf", "átlagtér-QAOA"), ("mfa", "Potts-MFA")):
            Ds, Q = curves(p, method, "E")
            m = dict(zip(Ds.tolist(), Q.mean(1)))
            L.append(f"| {p} | {nm} | " + " | ".join(pc(m[D], 1) for D in Dshow) + " |")
    L.append("")
    for method, nm in (("mf", "Átlagtér-QAOA"), ("mfa", "Potts-MFA")):
        for rule in ("E", "Q"):
            o = out[f"{method}|{rule}"]
            L.append(f"### {nm}: k* ({rule}-szabály), 95% bootstrap-CI; példányonkénti medián k_i és elért arány")
            L.append("")
            L.append("| p | r = 12 | r = 32 | r = 64 |")
            L.append("|---|---|---|---|")
            for p in PS:
                cells = []
                for r in RS:
                    if f"{p}|{r}" not in o["res"]:
                        cells.append("fut")
                        continue
                    e = o["res"][f"{p}|{r}"]
                    ci = e.get("k_ci", [float("nan")] * 2)
                    cells.append(f"{kf(e['k'], e['cens'])} [{kf(ci[0], '')}; {kf(ci[1], 'R' if ci[1] >= 2*K_MAX-1e-9 else '')}] · k_i {kf(e['k_i_median'], 'R' if e['k_i_median'] >= 2*K_MAX-1e-9 else '')}, {pc(e['frac_reached'], 0)}%")
                L.append(f"| {p} | " + " | ".join(cells) + " |")
            tr = o["trend"]
            L.append("| trend 6b (log₂ k*, p = 6 → 12) | " + " | ".join(
                (f"{6*tr[str(r)]['b']:+.2f} [{6*tr[str(r)]['b_ci'][0]:+.2f}; {6*tr[str(r)]['b_ci'][1]:+.2f}] → {tr[str(r)]['verdict']}" + ("" if len(tr[str(r)]['ps']) == 4 else f" (p = {', '.join(map(str, tr[str(r)]['ps']))})")).replace(".", ",") if str(r) in tr else "fut" for r in RS) + " |")
            L.append(f"\nÖsszesítve: **{tr['overall']}**.\n")
    for method, nm in (("mf", "Átlagtér-QAOA"), ("mfa", "Potts-MFA")):
        o = out[f"{method}|E|i20-29"]
        L.append(f"### {nm}, csak i20–i29 (a korábbi próbában nem látott 10 példány), E-szabály: k*")
        L.append("")
        L.append("| p | r = 12 | r = 32 | r = 64 |")
        L.append("|---|---|---|---|")
        for p in PS:
            L.append(f"| {p} | " + " | ".join((f"{kf(o['res'][f'{p}|{r}']['k'], o['res'][f'{p}|{r}']['cens'])} (pontos {pc(o['res'][f'{p}|{r}']['exact_mean'])}%)" if f"{p}|{r}" in o["res"] else "fut") for r in RS) + " |")
        L.append(f"\nTrend: " + "; ".join(f"r = {r}: 6b = {6*o['trend'][str(r)]['b']:+.2f} → {o['trend'][str(r)]['verdict']}".replace(".", ",") for r in RS if str(r) in o["trend"]) + "\n")
    # atlagter vs Potts azonos melysegen
    L.append("### Átlagtér-QAOA − Potts-MFA azonos mélységen (E-szabály), páros különbség, százalékpont (átlag ± SE)")
    L.append("")
    Dc = (12, 32, 64, 256, 1024, 4096)
    L.append("| p | " + " | ".join(f"D = {D}" for D in Dc) + " |")
    L.append("|---|" + "---|" * len(Dc))
    mvm = {}
    for p in PS:
        D1, Q1 = curves(p, "mf", "E")
        D2, Q2 = curves(p, "mfa", "E")
        cells = []
        for D in Dc:
            a = Q1[list(D1).index(D)] - Q2[list(D2).index(D)]
            mvm[f"{p}|{D}"] = [float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a)))]
            cells.append(f"{100*a.mean():+.1f} ± {100*a.std(ddof=1)/math.sqrt(len(a)):.1f}".replace(".", ","))
        L.append(f"| {p} | " + " | ".join(cells) + " |")
    out["mf_minus_mfa"] = mvm
    # mindent-vagy-semmit: a peldanyonkenti P(opt) eloszlasa
    L.append("")
    L.append("### Bimodalitás: a tesztpéldányok aránya, ahol P(opt) < 1% / 1–50% / > 50% (E-szabály)")
    L.append("")
    L.append("| p | pontos r = 64 | átlagtér D = 64 | átlagtér D = 4096 | Potts D = 64 | Potts D = 4096 |")
    L.append("|---|---|---|---|---|---|")
    for p in PS:
        dd = load(p, "exact")["depth"]
        ex = np.array(dd["64"]["test_E"]["Q"]) if "64" in dd else np.full(20, np.nan)
        D1, Q1 = curves(p, "mf", "E")
        D2, Q2 = curves(p, "mfa", "E")
        def h(q):
            return f"{np.mean(q < 0.01)*100:.0f} / {np.mean((q >= 0.01) & (q <= 0.5))*100:.0f} / {np.mean(q > 0.5)*100:.0f}"
        L.append(f"| {p} | {h(ex)} | {h(Q1[list(D1).index(64)])} | {h(Q1[list(D1).index(4096)])} | {h(Q2[list(D2).index(64)])} | {h(Q2[list(D2).index(4096)])} |")
    json.dump(out, open(os.path.join(HERE, "part1_an.json"), "w", encoding="utf-8"))
    open(os.path.join(HERE, "part1_tablak.md"), "w", encoding="utf-8").write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
