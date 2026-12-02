"""out/*.json + results_lambda/*.json -> potts_sb.json (osszegzes) es a tablak (potts_sb_tables.md)."""
import json
import numpy as np
from core import *

OUT = os.path.join(HERE, "out")
ld = lambda n: json.load(open(os.path.join(OUT, n + ".json"), encoding="utf-8"))
R = {n: ld(n) for n in ("sa_bit", "sa_reg", "sa_reg3", "bsb", "potts", "dw_sa", "dw_bsb") if os.path.exists(os.path.join(OUT, n + ".json"))}
LN = [n for n, _ in LAMS]
pct = lambda x: "–" if x is None else f"{100*x:.1f}%".replace(".", ",")
ratio = lambda a, b: "–" if not b else f"{a/b:.1f}×".replace(".", ",")
Q = json.load(open(os.path.join(ROOT, "results_lambda", "lambda_sens.json"), encoding="utf-8"))
QP = os.path.join(ROOT, "results_lambda", "lambda_penfair.json")


def best_lam(res, K, tag):
    """A kivalaszto peldanyokon legjobb lambda (a tag szerinti hangolt metrikara); visszaadja (lambda, entry)."""
    metric = "raw" if tag == "raw" else "post"
    cands = []
    for ln in LN:
        e = res.get(f"{ln}|{K}")
        if e is None:
            continue
        s = e[tag]["sel"]
        if tag == "post" and s["feas"] < MIN_VALID:
            continue
        cands.append((s[metric], ln, e[tag]))
    s, ln, e = max(cands)
    return ln, e


def nat(res, K, tag):
    return res[f"-|{K}"][tag]["test_mean"]


def block(pen, natv, K):
    """Fo ertekek egy (buntetos, nativ) parra K-n: hangolas szerinti lambda."""
    lr, er = best_lam(R[pen], K, "raw")
    lp, ep = best_lam(R[pen], K, "post")
    nr, np_ = nat(R[natv], K, "raw"), nat(R[natv], K, "post")
    return dict(pen_raw_lam=lr, pen_raw=er["test_mean"], pen_post_lam=lp, pen_post=ep["test_mean"], nat_raw=nr, nat_post=np_,
                ratio_raw=nr["raw"] / er["test_mean"]["raw"], ratio_post=np_["post"] / ep["test_mean"]["post"])


S = dict(pairs={}, qaoa={})
pairs = [("sa_bit", "sa_reg"), ("sa_bit", "sa_reg3"), ("bsb", "potts"), ("sa_bit", "potts"), ("bsb", "sa_reg")]
L = []
L.append("## F1. Fo tabla: klasszikus buntetotagos vs natív, a kivalaszto-peldanyokon hangolt (lambda, parameterek), 30 tesztpeldany atlaga\n")
L.append("`nyers-hangolt`: lambda és paraméterek a nyers P(opt)-ra hangolva; `utószűrt-hangolt`: a P(opt|érvényes)-re (érvényes arány >= 5%). Hányados: nativ / buntetotagos, a megfelelo hangolasu oszlopokban.\n")
for pen, natv in pairs:
    if pen not in R or natv not in R:
        continue
    L.append(f"### {pen} (büntetős) vs {natv} (natív)\n")
    L.append("| K | pen λ(nyers) | pen nyers P(opt) | pen érv. arány | nat nyers P(opt) | **hányados nyers** | pen λ(utószűrt) | pen P(opt\\|érv.) | pen érv. arány | nat P(opt\\|érv.)=nyers | **hányados utószűrt** |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for K in KS:
        try:
            b = block(pen, natv, K)
        except Exception:
            continue
        S["pairs"][f"{pen}|{natv}|{K}"] = b
        L.append(f"| {K} | {b['pen_raw_lam']} | {pct(b['pen_raw']['raw'])} | {pct(b['pen_raw']['feas'])} | {pct(b['nat_raw']['raw'])} | **{ratio(b['nat_raw']['raw'], b['pen_raw']['raw'])}** | "
                 f"{b['pen_post_lam']} | {pct(b['pen_post']['post'])} | {pct(b['pen_post']['feas'])} | {pct(b['nat_post']['post'])} | **{ratio(b['nat_post']['post'], b['pen_post']['post'])}** |")
    L.append("")

# lambda-racs: nyers-hangolt es utoszuro-hangolt, minden K-ra (pen modszerek)
L.append("## F2. A büntetős mintavevők teljes λ-rácsa (tesztátlag)\n")
for pen in ("sa_bit", "bsb", "dw_sa", "dw_bsb"):
    if pen not in R:
        continue
    L.append(f"### {pen}\n")
    for K in KS:
        L.append(f"K = {K}\n")
        L.append("| λ | nyers-hangolt: nyers P(opt) | érv. arány | utószűrt-hangolt: P(opt\\|érv.) | érv. arány | nyers P(opt) ugyanitt |")
        L.append("|---|---|---|---|---|---|")
        for ln in LN:
            e = R[pen].get(f"{ln}|{K}")
            if e:
                a, b = e["raw"]["test_mean"], e["post"]["test_mean"]
                L.append(f"| {ln} | {pct(a['raw'])} | {pct(a['feas'])} | {pct(b['post'])} | {pct(b['feas'])} | {pct(b['raw'])} |")
        L.append("")

# natív es kontroll
L.append("## F3. Natív mintavevők (nyers = utószűrt), tesztátlag\n")
L.append("| K | " + " | ".join(n for n in ("sa_reg", "sa_reg3", "potts") if n in R) + " |")
L.append("|---|" + "---|" * len([n for n in ("sa_reg", "sa_reg3", "potts") if n in R]))
for K in KS:
    L.append(f"| {K} | " + " | ".join(pct(nat(R[n], K, "raw")["raw"]) for n in ("sa_reg", "sa_reg3", "potts") if n in R) + " |")
L.append("")

# QAOA referencia
qe = Q["entries"]
L.append("## F4. QAOA-referencia (results_lambda/lambda_sens.json, ideális szimuláció, ugyanaz a 30 tesztpéldány)\n")
L.append("| r | KM P(opt) | pen nyers (projekt-szabály, bővített rács) | pen λ | KM/pen nyers | pen utószűrt (utószűrt szabály) | pen λ | KM/pen utószűrt |")
L.append("|---|---|---|---|---|---|---|---|")
qs = {}
for r in (3, 4, 6, 12):
    km = Q["km"][str(r)]["recomputed_mean"]
    ents = [e for k, e in qe.items() if e["r"] == r]
    er = max(ents, key=lambda e: e["sel_p_opt"])
    ep = max(ents, key=lambda e: e["sel_post"])
    qs[r] = dict(km=km, raw_lam=er["lam_name"], raw=er["test_mean"]["p_opt"], post_lam=ep["lam_name"], post=ep["test_mean"]["p_opt_given_feasible"],
                 ratio_raw=km / er["test_mean"]["p_opt"], ratio_post=km / ep["test_mean"]["p_opt_given_feasible"])
    q = qs[r]
    L.append(f"| {r} | {pct(km)} | {pct(q['raw'])} | {q['raw_lam']} | {ratio(km, q['raw'])} | {pct(q['post'])} | {q['post_lam']} | {ratio(km, q['post'])} |")
S["qaoa"] = qs
L.append("")
# teljesitmeny-illesztett K*: ahol a nativ P(opt) eleri a KM(r) erteket
L.append("## F5. Teljesítmény-illesztett összevetés: a K*, ahol a klasszikus natív mintavevő nyers P(opt)-ja eléri a QAOA-KM(r) értékét (log-K interpoláció), és a hányadosok ott\n")
L.append("| natív | r | KM(r) | K* | pen: nyers-hangolt nyers P(opt) | **hányados nyers** (QAOA ugyanott) | pen: utószűrt-hangolt P(opt\\|érv.) | **hányados utószűrt** (QAOA ugyanott) |")
L.append("|---|---|---|---|---|---|---|---|")
S["matched"] = {}


def interp(xs, ys, y0):
    lx = np.log(xs)
    for i in range(len(xs) - 1):
        if (ys[i] - y0) * (ys[i + 1] - y0) <= 0 and ys[i + 1] != ys[i]:
            t = (y0 - ys[i]) / (ys[i + 1] - ys[i])
            return float(np.exp(lx[i] + t * (lx[i + 1] - lx[i])))
    return None


for pen, natv in (("sa_bit", "sa_reg"), ("sa_bit", "sa_reg3"), ("bsb", "potts"), ("sa_bit", "potts")):
    if pen not in R or natv not in R:
        continue
    ys = [nat(R[natv], K, "raw")["raw"] for K in KS]
    for r in (3, 4, 6, 12):
        km = qs[r]["km"]
        Ks = interp(KS, ys, km)
        if Ks is None:
            L.append(f"| {natv} vs {pen} | {r} | {pct(km)} | {'<1' if ys[0] > km else '>300'} | – | – | – | – |")
            S["matched"][f"{pen}|{natv}|{r}"] = None
            continue
        # a hanyadosokat a log-K-ban ket szomszedos racspont kozott interpolaljuk
        i = max(j for j in range(len(KS) - 1) if KS[j] <= Ks)
        t = (np.log(Ks) - np.log(KS[i])) / (np.log(KS[i + 1]) - np.log(KS[i]))
        b0, b1 = block(pen, natv, KS[i]), block(pen, natv, KS[i + 1])
        mix = lambda f: float(np.exp((1 - t) * np.log(f(b0)) + t * np.log(f(b1))))
        rr, rp = mix(lambda b: b["ratio_raw"]), mix(lambda b: b["ratio_post"])
        pr, pp = mix(lambda b: b["pen_raw"]["raw"]), mix(lambda b: b["pen_post"]["post"])
        S["matched"][f"{pen}|{natv}|{r}"] = dict(K_star=Ks, ratio_raw=rr, ratio_post=rp, pen_raw=pr, pen_post=pp)
        L.append(f"| {natv} vs {pen} | {r} | {pct(km)} | {Ks:.1f} | {pct(pr)} | **{rr:.1f}×** ({qs[r]['ratio_raw']:.1f}×) | {pct(pp)} | **{rp:.1f}×** ({qs[r]['ratio_post']:.1f}×) |".replace(".", ",") )
L.append("")
# fix lambda
L.append("## F6. Rögzített eredeti λ = γmax+1 (nincs λ-választás), hangolt paraméterekkel\n")
for pen, natv in (("sa_bit", "sa_reg"), ("bsb", "potts")):
    if pen not in R:
        continue
    L.append(f"### {pen} (γmax+1) vs {natv}\n")
    L.append("| K | pen nyers P(opt) | érv. arány | nat | hányados nyers | pen P(opt\\|érv.) (utószűrt-hangolt) | hányados utószűrt |")
    L.append("|---|---|---|---|---|---|---|")
    for K in KS:
        e = R[pen][f"gmax+1|{K}"]
        n_ = nat(R[natv], K, "raw")["raw"]
        L.append(f"| {K} | {pct(e['raw']['test_mean']['raw'])} | {pct(e['raw']['test_mean']['feas'])} | {pct(n_)} | {ratio(n_, e['raw']['test_mean']['raw'])} | {pct(e['post']['test_mean']['post'])} | {ratio(n_, e['post']['test_mean']['post'])} |")
    L.append("")
# DW
if "dw_sa" in R:
    L.append("## F7. Domain-wall (2 bit/pár, 8 qubit) a büntetős szerepben, λ-ra és paraméterre hangolva; nativ referencia: sa_reg / potts\n")
    L.append("| K | módszer | λ(nyers) | nyers P(opt) | érv. arány | λ(utószűrt) | P(opt\\|érv.) | érv. arány |")
    L.append("|---|---|---|---|---|---|---|---|")
    for K in KS:
        for pen in ("sa_bit", "dw_sa", "bsb", "dw_bsb"):
            if pen in R:
                lr, er = best_lam(R[pen], K, "raw"); lp, ep = best_lam(R[pen], K, "post")
                L.append(f"| {K} | {pen} | {lr} | {pct(er['test_mean']['raw'])} | {pct(er['test_mean']['feas'])} | {lp} | {pct(ep['test_mean']['post'])} | {pct(ep['test_mean']['feas'])} |")
    L.append("")
# valasztott parameterek (nyers-hangolt, lambda-bol a legjobb), K=30 es 100
S["params"] = {}
L.append("## F8. Választott paraméterek (a nyers-hangolt legjobb λ-nál)\n")
L.append("| módszer | K | λ | paraméterek |\n|---|---|---|---|")
for pen in ("sa_bit", "bsb", "dw_sa", "dw_bsb"):
    if pen in R:
        for K in KS:
            lr, er = best_lam(R[pen], K, "raw")
            S["params"][f"{pen}|{K}"] = dict(lam=lr, params=er["params"])
            L.append(f"| {pen} | {K} | {lr} | {er['params']} |")
for n in ("sa_reg", "sa_reg3", "potts"):
    if n in R:
        for K in KS:
            S["params"][f"{n}|{K}"] = R[n][f"-|{K}"]["raw"]["params"]
            L.append(f"| {n} | {K} | – | {R[n][f'-|{K}']['raw']['params']} |")
json.dump(S, open(os.path.join(HERE, "potts_sb.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
open(os.path.join(HERE, "potts_sb_tables.md"), "w", encoding="utf-8").write("\n".join(L))
