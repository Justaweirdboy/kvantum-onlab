"""lambda_penfair.py: a büntetőtagosnak KEDVEZŐ szabály a BŐVÍTETT λ-rácson (a kritikai review F-1 pontja nyomán).

A review_v3/r5_penfair.py mintájára (azt nem módosítja): a (Δγ, Δβ, λ) hármast közvetlenül a 12 qubites KIVÁLASZTÓ
példányok átlagos P(opt)-ja választja (ugyanazon a rácson), majd a 30 TESZTpéldányon értékel. Két szabály:
  "nyers":     a kiválasztó példányok átlagos nyers P(opt)-ja (= r5_penfair szabálya),
  "utószűrt":  a kiválasztó példányok átlagos P(opt | érvényes)-e (a büntetőtagosnak még kedvezőbb a hardveres mérőszámon).
λ-rács: a projekt négy értéke + 1,0 / 0,75 / 0,5 · γmax (csak itt, futásidőben bővítve). A KM ugyanezzel a szabállyal.

    python results_lambda/lambda_penfair.py
"""
import json
import os
import sys
import time
import warnings

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "4"
warnings.simplefilter("ignore")
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402

EXTRA = [("1gmax", 1.0), ("0.75gmax", 0.75), ("0.5gmax", 0.5)]
for name, fac in EXTRA:
    if name not in dict(V.LAMBDA_FACTORS):
        V.LAMBDA_FACTORS.append((name, fac))
RS = (3, 4, 6, 8, 12)
OUT = os.path.join(HERE, "lambda_penfair.json")


def grid(sims, kind, r, dgs, dbs):
    """Rácspontonként a kiválasztó példányok átlagos nyers P(opt)-ja és átlagos P(opt | érvényes)-e."""
    ls = (np.arange(1, r + 1) - 0.5) / r
    G = np.asarray(dgs)[:, None] * ls[None, :]
    P = np.zeros((len(dgs), len(dbs)))
    Q = np.zeros((len(dgs), len(dbs)))
    for sim in sims:
        feas = getattr(sim, "feas", None)
        bsz = max(1, 32768 // sim.N)
        for j, db in enumerate(dbs):
            for a in range(0, len(G), bsz):
                pr = sim.evolve(G[a:a + bsz], db * (1 - ls), kind)
                po = pr[:, sim.is_opt].sum(1)
                pf = pr[:, feas].sum(1) if feas is not None else np.ones(len(po))
                P[a:a + bsz, j] += po
                Q[a:a + bsz, j] += po / np.maximum(pf, 1e-15)
    return P / len(sims), Q / len(sims)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    V3.set_low_priority()
    idata = V3.load_instances(os.path.join(ROOT, "results_v3"))
    S = V3.insts_of(idata, (4, 2), "selection")
    T = V3.insts_of(idata, (4, 2), "test")
    done = json.load(open(OUT, encoding="utf-8")) if os.path.exists(OUT) else {}
    t0 = time.time()
    for r in RS:
        for method in ("pen", "cp_seq"):
            key = f"{method}|r{r}"
            if key in done:
                continue
            st = V3.GRID_STEP[method]
            dgs = np.round(np.arange(st[0], 4.0 + 1e-9, st[0]), 6)
            dbs = np.round(np.arange(st[1], 1.0 + 1e-9, st[1]), 6)
            best = {"nyers": None, "utószűrt": None}
            per_lam = {}
            for ln in ([n for n, _ in V.LAMBDA_FACTORS] if method == "pen" else [None]):
                sims = [V3.make_sim(method, V.inst_from_json(i), i["exact"], ln) for i in S]
                P, Q = grid(sims, V3.kind_of(method), r, dgs, dbs)
                for rule, M in (("nyers", P), ("utószűrt", Q)):
                    a, b = np.unravel_index(M.argmax(), M.shape)
                    cand = (float(M[a, b]), float(dgs[a]), float(dbs[b]), ln)
                    per_lam.setdefault(str(ln), {})[rule] = dict(sel=cand[0], dg=cand[1], db=cand[2])
                    if best[rule] is None or cand[0] > best[rule][0]:
                        best[rule] = cand
            row = dict(method=method, r=r, per_lambda=per_lam)
            for rule, (selv, dg, db, ln) in best.items():
                tv = []
                for i in T:
                    sim = V3.make_sim(method, V.inst_from_json(i), i["exact"], ln)
                    tv.append(sim.metrics(sim.probs(V3.ramp(dg, db, r), V3.kind_of(method))))
                row[rule] = dict(lam=ln, dg=dg, db=db, sel=selv, test_p_opt=float(np.mean([x["p_opt"] for x in tv])),
                                 test_feasible=float(np.mean([x["feasible"] for x in tv])),
                                 test_post=float(np.mean([x["p_opt_given_feasible"] for x in tv])))
            done[key] = row
            json.dump(done, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
            print(f"r={r:2d} {method:6s} " + " | ".join(
                f"{rule}: λ={row[rule]['lam']} -> nyers {100*row[rule]['test_p_opt']:.2f}%, utószűrt {100*row[rule]['test_post']:.2f}%, "
                f"érvényes {100*row[rule]['test_feasible']:.1f}%" for rule in ("nyers", "utószűrt")) + f"  [{time.time()-t0:.0f}s]", flush=True)
    pct = lambda v: f"{100 * v:.1f}".replace(".", ",")      # noqa: E731
    md = ["# A büntetőtagosnak kedvező szabály a bővített λ-rácson (12 qubit, 30 tesztpéldány, ideális szimuláció)", "",
          "A (Δγ, Δβ, λ) hármast a 10 kiválasztó példány átlagos P(opt)-ja választja (`nyers`), illetve az átlagos "
          "P(opt | érvényes) (`utószűrt`); a KM-et ugyanezzel a szabállyal. λ-rács: γmax+1, 1,5 / 2 / 3 / 1,0 / 0,75 / 0,5 · γmax. "
          "Előzmény: `review_v3/r5_penfair.py` (ugyanez a régi, négyelemű rácson).", "",
          "| r | szabály | büntetőtagos: λ | nyers P(opt) | utószűrt | érvényes | KM nyers (= utószűrt) | KM/pen nyers | KM/pen utószűrt |",
          "|---|---|---|---|---|---|---|---|---|"]
    for r in RS:
        p, c = done[f"pen|r{r}"], done[f"cp_seq|r{r}"]
        for rule in ("nyers", "utószűrt"):
            pp, cc = p[rule], c[rule]
            md.append(f"| {r} | {rule} | {pp['lam']} | {pct(pp['test_p_opt'])}% | {pct(pp['test_post'])}% | {pct(pp['test_feasible'])}% | "
                      f"{pct(cc['test_p_opt'])}% | {cc['test_p_opt'] / pp['test_p_opt']:.1f}× | {cc['test_post'] / pp['test_post']:.1f}× |".replace(".", ","))
    md += ["", f"Futásidő: {time.time() - t0:.0f} s (folytatott futásnál csak az új rész)."]
    open(os.path.join(HERE, "lambda_penfair.md"), "w", encoding="utf-8").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
