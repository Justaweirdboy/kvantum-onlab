"""Terven kivuli kiegeszitesek (a tanacsado javaslatara, a terv rogzitese utan):
 (a) N mintabol legalabb egy optimum valoszinusege, 1 - (1 - q_i)^N, atlag a tesztpeldanyokon: pontos(r), atlagter es Potts
     D = r-en es D = 64 r-en, 1-opt ujrainditasok (peldanyfajl basin_opt_uniform_start). A determinisztikus karok a megoldott
     peldanyok aranyanal telitodnek-e?
 (b) Mechanizmus r = 12-n: a pontos allapot sajat marginalisainak szorzata (P_szorzat) vs az atlagter P(opt)-ja D = 12-n,
     peldanyonkent; a marginalisok elessege (regiszterenkenti max) es TV-tavolsaga.
    python ak_extra.py -> extra.json, extra_tablak.md"""
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ak_lib as A  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

PS = (6, 8, 10, 12)
NS = (1, 10, 100, 1000)


def pc(x, d=1):
    return f"{100*x:.{d}f}".replace(".", ",")


def main():
    A.low_priority()
    out, L = {}, []
    L += ["### (a) Legalább egy optimum N mintából: átlag_i [1 − (1 − q_i)^N], % (E-szabály, teszt, 20 példány)", "",
          "| p | r | N | pontos QAOA(r) | átlagtér D = r | átlagtér D = 64r | Potts D = r | Potts D = 64r | 1-opt újraindítás |",
          "|---|---|---|---|---|---|---|---|---|"]
    for p in PS:
        ex = A.load(os.path.join(HERE, f"part1_exact_p{p}.json"))
        mf = A.load(os.path.join(HERE, f"part1_mf_p{p}.json"))["depth"]
        mfa = A.load(os.path.join(HERE, f"part1_mfa_p{p}.json"))["depth"]
        basin = np.array(ex["meta"]["test_basin_1opt"])
        for r in A.RS_EXACT:
            if str(r) not in ex["depth"]:
                continue
            arms = dict(exact=np.array(ex["depth"][str(r)]["test_E"]["Q"]), mf_r=np.array(mf[str(r)]["test_E"]["Q"]),
                        mf_64r=np.array(mf[str(64 * r)]["test_E"]["Q"]), mfa_r=np.array(mfa[str(r)]["test_E"]["Q"]),
                        mfa_64r=np.array(mfa[str(64 * r)]["test_E"]["Q"]), ls=basin)
            for N in NS:
                v = {k: float(np.mean(1 - (1 - np.clip(q, 0, 1)) ** N)) for k, q in arms.items()}
                out[f"a|{p}|{r}|{N}"] = v
                L.append(f"| {p} | {r} | {N} | " + " | ".join(pc(v[k]) for k in ("exact", "mf_r", "mf_64r", "mfa_r", "mfa_64r", "ls")) + " |")
    # (b)
    L += ["", "### (b) r = 12: a pontos állapot saját marginálisainak szorzata vs az átlagtér D = 12-n (példányonként)", "",
          "| p | pontos P(opt) | P_szorzat (pontos marginálisok) | átlagtér P(opt) | Spearman(P_szorzat, átlagtér) | élesség: pontos / átlagtér | TV regiszterenként | átlagtér argmax = optimum |",
          "|---|---|---|---|---|---|---|---|"]
    for p in PS:
        ex = A.load(os.path.join(HERE, f"part1_exact_p{p}.json"))["depth"]["12"]["test_E"]
        mfr = A.load(os.path.join(HERE, f"part1_mf_p{p}.json"))["depth"]["12"]["test_E"]
        probs = [A.Prob(A.load_hard(p, i)) for i in A.TEST]
        n_mf = A.mf_qaoa(probs, [mfr["x"]], [mfr["y"]], 12)[:, 0]          # (20, p, 3)
        rows = []
        for j, pr in enumerate(probs):
            P = pr.exact_probs(ex["x"], ex["y"], 12)
            m1 = A.marginals(P, p)
            q = float(P[pr.sim.is_opt].sum())
            qp = float(pr.popt_prod(m1))
            qm = float(pr.popt_prod(n_mf[j]))
            am = n_mf[j].argmax(axis=1)
            idx = 0
            for d in am:
                idx = idx * 3 + int(d)
            rows.append((q, qp, qm, float(m1.max(1).mean()), float(n_mf[j].max(1).mean()), float(0.5 * np.abs(m1 - n_mf[j]).sum(1).mean()),
                         bool(pr.sim.is_opt[idx])))
        a = np.array(rows, dtype=float)
        rho = float(spearmanr(a[:, 1], a[:, 2]).correlation)
        out[f"b|{p}"] = dict(rows=rows, spearman=rho)
        L.append(f"| {p} | {pc(a[:,0].mean(),2)} | {pc(a[:,1].mean(),2)} | {pc(a[:,2].mean(),2)} | {rho:.2f} | {a[:,3].mean():.2f} / {a[:,4].mean():.2f} | "
                 f"{a[:,5].mean():.2f} | {int(a[:,6].sum())}/20 |".replace(".", ","))
        print(L[-1], flush=True)
    A.save(os.path.join(HERE, "extra.json"), out)
    open(os.path.join(HERE, "extra_tablak.md"), "w", encoding="utf-8").write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
