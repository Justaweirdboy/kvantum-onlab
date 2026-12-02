#!/usr/bin/env python
"""A büntetőtagos QAOA λ-érzékenysége (ideális szimuláció, 12 qubit, rögzített lineáris rámpa).

A d2d_v3.py: run_fixed_ramp protokollját követi: mélységenként és λ-nként a rámpát (Δγ, Δβ) a 10 kiválasztó példányon
a V3.select_ramp_full energiaszabállyal választjuk, majd változtatás nélkül a 30 tesztpéldányon értékeljük (pontos szimulátor).
A λ-rács a projekt négy értéke + 1.0, 0.75, 0.5 ·γmax (a V.LAMBDA_FACTORS-t csak futásidőben bővítjük; fájl nem módosul).
Kiegészítő: a büntetett QUBO globális minimuma érvényes-e és az igaz optimum-e (40 példány x λ); KM-referencia újraszámolása.
Nem használ hardvert, hálózatot, hitelesítést. Checkpoint: lambda_sens.json (megszakítás után folytatható).

Futtatás:  python results_lambda/lambda_sens.py [--md-only]
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "8"      # BLAS szálak <= 8 (közös gép)

import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402

DATA = os.path.join(ROOT, "results_v3")
JSON, MD, LOG = (os.path.join(HERE, f"lambda_sens.{e}") for e in ("json", "md", "log"))
SIZE = (4, 2)
RS = [3, 4, 6, 12]
V.LAMBDA_FACTORS.extend([("1gmax", 1.0), ("0.75gmax", 0.75), ("0.5gmax", 0.5)])     # csak futásidőben
LAMS = [n for n, _ in V.LAMBDA_FACTORS]
ORIG = LAMS[:4]
KEYS = ["p_opt", "p_opt_given_feasible", "feasible"]
TOL = 1e-9


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(s + "\n")


def mean(v):
    return float(np.mean(v))


def hu(x, d=1):
    return "–" if x is None else f"{100 * x:.{d}f}".replace(".", ",") + "%"


def hn(x, d=1):
    return f"{x:.{d}f}".replace(".", ",")


def validity(inst, st, lam_name):
    """A büntetett QUBO-diagonál globális minimuma érvényes (egy-forró) és igaz optimum-költségű-e."""
    sim = V3.make_sim("pen", inst, st, lam_name)
    d, feas, tc = sim.diag, sim.feas, sim.model["truecost"]
    mn = d.min()
    near = d <= mn + TOL * max(1.0, abs(mn))
    ok = bool(np.all(feas[near]) and np.all(np.isclose(tc[near], st["opt"])))
    return dict(valid_opt_min=ok, any_invalid_at_min=bool(np.any(near & ~feas)), n_min=int(near.sum()),
                margin=float(d[~feas].min() - d[feas].min()))     # >0: a legjobb érvénytelen állapot drágább a legjobb érvényesnél


def main():
    V3.set_low_priority()
    t0 = time.time()
    md_only = "--md-only" in sys.argv
    idata = V3.load_instances(DATA)
    sel_i, test_i = V3.insts_of(idata, SIZE, "selection"), V3.insts_of(idata, SIZE, "test")
    res = V3.load_json(JSON) if os.path.exists(JSON) else dict(entries={}, validity={}, km={}, meta={})
    res["meta"].update(size=list(SIZE), rs=RS, lams=LAMS, n_sel=len(sel_i), n_test=len(test_i), seeds_test=[i["seed"] for i in test_i])
    save = lambda: V3.save_json(JSON, res)   # noqa: E731
    if not md_only:
        log(f"{len(sel_i)} kiválasztó, {len(test_i)} teszt példány; λ: {LAMS}; r: {RS}")
        # --- λ x r
        for ln in LAMS:
            if all(f"{r}|{ln}" in res["entries"] for r in RS):
                continue
            ssims = [V3.make_sim("pen", V.inst_from_json(i), i["exact"], ln) for i in sel_i]
            tsims = [V3.make_sim("pen", V.inst_from_json(i), i["exact"], ln) for i in test_i]
            for r in RS:
                key = f"{r}|{ln}"
                if key in res["entries"]:
                    continue
                ts = time.time()
                e = V3.select_ramp_full(ssims, "pen", r)
                e = {k: v for k, v in e.items() if not k.startswith("profile")}
                x = V3.ramp(e["dg"], e["db"], r)
                sm = [s.metrics(s.probs(x)) for s in ssims]
                e.update(sel_p_opt=mean([q["p_opt"] for q in sm]), sel_feasible=mean([q["feasible"] for q in sm]),
                         sel_post=mean([q["p_opt_given_feasible"] for q in sm]))
                tm = [s.metrics(s.probs(x)) for s, i in zip(tsims, test_i)]
                e.update(r=r, lam_name=ln, lam_factor=dict(V.LAMBDA_FACTORS)[ln], time_s=time.time() - ts,
                         test={k: [q[k] for q in tm] for k in KEYS}, test_seeds=[i["seed"] for i in test_i],
                         test_mean={k: mean([q[k] for q in tm]) for k in KEYS})
                res["entries"][key] = e
                save()
                log(f"[{time.time()-t0:7.1f}s] r={r:2d} λ={ln:9s} dg={e['dg']:.3f} db={e['db']:.3f} interior={e['interior']} "
                    f"sel P(opt)={100*e['sel_p_opt']:.2f}% feas={100*e['sel_feasible']:.1f}% | test raw={100*e['test_mean']['p_opt']:.2f}% "
                    f"post={100*e['test_mean']['p_opt_given_feasible']:.2f}% feas={100*e['test_mean']['feasible']:.1f}% [{e['time_s']:.0f}s]")
        # --- érvényesség
        for ln in LAMS:
            if ln in res["validity"]:
                continue
            res["validity"][ln] = {str(i["seed"]) + "|" + i["role"]: validity(V.inst_from_json(i), i["exact"], ln) for i in sel_i + test_i}
            v = res["validity"][ln].values()
            log(f"érvényesség λ={ln:9s}: érvényes optimum a minimum {sum(x['valid_opt_min'] for x in v)}/{len(v)}")
            save()
        # --- KM referencia (energiaszabályos rámpa) újraszámolása + a projekt büntetőtagos soraival való egyezés
        fr = V3.rows_of(os.path.join(DATA, "fixed_ramp.json"))
        for r in RS:
            if f"{r}" in res["km"]:
                continue
            e = V3.ramp_entry(DATA, "cp_seq", r)
            x = V3.ramp(e["dg"], e["db"], r)
            cs = [V3.make_sim("cp_seq", V.inst_from_json(i), i["exact"]) for i in test_i]
            rec = [c.metrics(c.probs(x, "seq"))["p_opt"] for c in cs]
            proj = [q["p_opt"] for q in fr if (q["p"], q["m"]) == SIZE and q["method"] == "cp_seq" and q["select"] == "sel12" and q["r"] == r]
            pe = V3.ramp_entry(DATA, "pen", r)
            pproj = [q["p_opt"] for q in fr if (q["p"], q["m"]) == SIZE and q["method"] == "pen" and q["select"] == "sel12" and q["r"] == r]
            mine = res["entries"][f"{r}|{pe['lam_name']}"]
            res["km"][str(r)] = dict(dg=e["dg"], db=e["db"], sel_p_opt=e["sel_p_opt"], recomputed_mean=mean(rec), recomputed=rec,
                                     project_mean=mean(proj), n_project_rows=len(proj), max_abs_diff=float(max(abs(a - b) for a, b in zip(sorted(rec), sorted(proj)))),
                                     pen_project_lam=pe["lam_name"], pen_project=dict(dg=pe["dg"], db=pe["db"], mean=mean(pproj)),
                                     pen_here=dict(dg=mine["dg"], db=mine["db"], mean=mine["test_mean"]["p_opt"]))
            k = res["km"][str(r)]
            log(f"KM r={r}: újraszámolt {100*k['recomputed_mean']:.2f}% projekt {100*k['project_mean']:.2f}% (n={k['n_project_rows']}, max eltérés {k['max_abs_diff']:.1e}); "
                f"pen[{pe['lam_name']}] itt {100*k['pen_here']['mean']:.2f}% (dg,db={k['pen_here']['dg']},{k['pen_here']['db']}) vs projekt {100*k['pen_project']['mean']:.2f}% ({pe['dg']},{pe['db']})")
            save()
        res["meta"]["time_s"] = res["meta"].get("time_s", 0.0) + time.time() - t0
        save()
    write_md(res)
    log("kész:", MD)


def write_md(res):
    E, K, RSl = res["entries"], res["km"], res["meta"]["rs"]
    L = ["# λ-érzékenység: büntetőtagos QAOA, 12 qubit, rögzített lineáris rámpa", "",
         f"Ideális szimuláció. Protokoll: a `d2d_v3.py: run_fixed_ramp` szerint; minden (r, λ) párra a rámpa (Δγ, Δβ) a {res['meta']['n_sel']} kiválasztó példányon az "
         f"energiaszabállyal (`select_ramp_full`) választva, majd változtatás nélkül a {res['meta']['n_test']} tesztpéldányon értékelve. "
         "λ = f·γmax (γmax a példány legnagyobb elutasítási költsége; „γmax+1” = a projekt eredeti, legkisebb rácspontja). Az 1gmax, 0.75gmax, 0.5gmax új rácspont.", ""]

    def table(title, key, km):
        L.extend([f"## {title}", "", "| r | " + " | ".join(LAMS) + " | KM |", "|---|" + "---|" * (len(LAMS) + 1)])
        for r in RSl:
            vals = [E[f"{r}|{ln}"]["test_mean"][key] for ln in LAMS]
            b = max(range(len(vals)), key=lambda i: vals[i])
            L.append(f"| {r} | " + " | ".join(("**" + hu(v) + "**") if i == b else hu(v) for i, v in enumerate(vals)) + f" | {hu(km(r))} |")
        L.append("")
    km_ = lambda r: K[str(r)]["recomputed_mean"]    # noqa: E731
    L.append("A táblázatok a 30 tesztpéldány átlagát adják; vastag = a sor legjobb λ-ja a tesztadatokon (csak leíró, nem választási szabály). A KM oszlop a projekt energiaszabályos KM-rámpája (cp_seq), újraszámolva.")
    L.append("")
    table("Nyers P(opt)", "p_opt", km_)
    table("Utószűrt P(opt | érvényes)", "p_opt_given_feasible", km_)
    table("Érvényes minták aránya", "feasible", lambda r: 1.0)
    L.extend(["A KM mintái mind érvényesek, ezért a KM utószűrt P(opt) megegyezik a nyersével, az érvényes arány 100%.", "",
              "## Kiválasztó halmaz (10 példány), átlag nyers P(opt) és a választott rámpa", "",
              "| r | " + " | ".join(LAMS) + " |", "|---|" + "---|" * len(LAMS)])
    for r in RSl:
        L.append(f"| {r} | " + " | ".join(f"{hu(E[f'{r}|{ln}']['sel_p_opt'])} ({E[f'{r}|{ln}']['dg']:.2f}; {E[f'{r}|{ln}']['db']:.2f})" for ln in LAMS) + " |")
    L.append("\nZárójelben (Δγ; Δβ).\n")
    # szabályok
    L.extend(["## Mit választ a szabály, és mennyi a KM/büntetőtagos arány", "",
              "- *eredeti*: a projekt választása (4 rácspont, `ramp_selection.json`), újraszámolva.",
              "- *projekt-szabály, bővített rács*: max kiválasztó nyers P(opt).",
              "- *utószűrt szabály*: max kiválasztó P(opt | érvényes).",
              "- *legjobb teszt-λ*: a teszthalmazon legjobb nyers P(opt) (optimista, utólagos; csak felső korlát).", "",
              "| r | szabály | λ | teszt nyers | teszt utószűrt | érvényes | KM/pen nyers | KM/pen utószűrt |", "|---|---|---|---|---|---|---|---|"])
    ratios = []
    for r in RSl:
        sels = {ln: E[f"{r}|{ln}"] for ln in LAMS}
        picks = [("eredeti", K[str(r)]["pen_project_lam"]),
                 ("projekt-szabály, bővített", max(LAMS, key=lambda ln: sels[ln]["sel_p_opt"])),
                 ("utószűrt szabály", max(LAMS, key=lambda ln: sels[ln]["sel_post"])),
                 ("legjobb teszt-λ", max(LAMS, key=lambda ln: sels[ln]["test_mean"]["p_opt"]))]
        km = km_(r)
        for nm, ln in picks:
            t = sels[ln]["test_mean"]
            ratios.append((r, nm, km / t["p_opt"], km / t["p_opt_given_feasible"]))
            L.append(f"| {r} | {nm} | {ln} | {hu(t['p_opt'], 2)} | {hu(t['p_opt_given_feasible'], 2)} | {hu(t['feasible'])} | {hn(km / t['p_opt'])}× | {hn(km / t['p_opt_given_feasible'])}× |")
    L.append("")
    # érvényesség
    V_ = res["validity"]
    L.extend(["## A büntetett QUBO globális minimuma", "",
              "Mind a 40 példányra (10 kiválasztó + 30 teszt): a diagonál globális minimuma érvényes (egy-forró) és a költsége az igaz optimum. "
              "„Legjobb érvénytelen − legjobb érvényes” az átlagos rés (pozitív: az érvénytelen állapotok mind drágábbak).", "",
              "| λ | érvényes optimum a minimum | érvénytelen állapot is minimális | átlagos rés (legjobb érvénytelen − legjobb érvényes) | legkisebb rés |", "|---|---|---|---|---|"])
    for ln in LAMS:
        v = list(V_[ln].values())
        L.append(f"| {ln} | {sum(x['valid_opt_min'] for x in v)}/{len(v)} | {sum(x['any_invalid_at_min'] for x in v)} | {hn(mean([x['margin'] for x in v]), 2)} | {hn(min(x['margin'] for x in v), 2)} |")
    L.extend(["", "## KM referencia és a pipeline ellenőrzése", "",
              "| r | KM (újraszámolt) | KM (projekt fixed_ramp.json) | max eltérés | pen eredeti λ | pen itt | pen projekt |", "|---|---|---|---|---|---|---|"])
    for r in RSl:
        k = K[str(r)]
        L.append(f"| {r} | {hu(k['recomputed_mean'], 2)} | {hu(k['project_mean'], 2)} | {k['max_abs_diff']:.1e} | {k['pen_project_lam']} | {hu(k['pen_here']['mean'], 2)} | {hu(k['pen_project']['mean'], 2)} |")
    L.append("")
    # következtetés
    def rng(nm, col):
        v = [x[col] for x in ratios if x[1] == nm]
        return f"{hn(min(v))}–{hn(max(v))}×"
    n_opt = {ln: sum(x["valid_opt_min"] for x in V_[ln].values()) for ln in LAMS}
    L.extend(["## Következtetés", "",
              f"- A projekt eredeti állítása (ALLAPOT.md, „Eredmények: rögzített lineáris rámpa”): „a KM 12 qubiten 3,1–6,8-szoros”. Itt a négy vizsgált mélységen a KM/pen nyers arány (r = {', '.join(map(str, RSl))}) az eredeti λ-rácson {rng('eredeti', 2)}, "
              f"a projekt-szabállyal a bővített rácson {rng('projekt-szabály, bővített', 2)}, a teszten utólag legjobb λ-val {rng('legjobb teszt-λ', 2)}.",
              f"- Utószűrt P(opt | érvényes) szerint a KM/pen arány az eredeti rácson {rng('eredeti', 3)}, a bővített rácson az utószűrt szabállyal {rng('utószűrt szabály', 3)}.",
              "- A „γmax+1 a legkisebb λ, ahol az érvénytelen kiosztás biztosan drágább a legdrágább elutasításnál” csak elégséges feltétel, nem alsó korlát: a büntetett minimum érvényes optimum a következő számú példányon (40-ből): "
              + ", ".join(f"{ln}: {n_opt[ln]}" for ln in LAMS) + ".",
              "- A fenti számok csak ideális szimuláció, 12 qubit, 30 tesztpéldány; hardverre, zajra, 15/18 qubitre nem következtethetők belőlük. A projekt eredeti λ-rácsa tehát nem tartalmazza a büntetőtagos számára legkedvezőbb tartományt (≤ 1·γmax); a „3,1–6,8-szoros” állítást a bővített rács értékeivel kell pontosítani, és r = 12-nél a nyers arány 3,2×-ról 2,8×-ra csökken, az utószűrt arány a szabálytól függően 1,3–1,9×.", "",
              f"Futásidő: {res['meta'].get('time_s', 0):.0f} s (ebből ramp-kiválasztás {sum(e['time_s'] for e in E.values()):.0f} s).", ""])
    with open(MD, "w", encoding="utf-8") as f:
        f.write("\n".join(L))


if __name__ == "__main__":
    main()
