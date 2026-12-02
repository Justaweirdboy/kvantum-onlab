"""2. resz: a pontos QAOA-kimenet korrelacios rendje a tesztpeldanyokon (i10-i29).
Rampak: az 1. resz elsodleges (E) szabalyaval hangolt pontos rampa r = 12, 32, 64-en (part1_exact_p{p}.json), es a
projektrampa r = 12-n. Modellek: szorzat, Chow-Liu-fa, paros max-ent (IPF), harmadrendu max-ent (IPF, csak ha --triples).

    python ak_corr.py --p 10 --keys E12 E32 E64 proj12 [--triples] [--tol 1e-9]
Kimenet: corr_p{p}_{key}.json."""
import argparse
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ak_lib as A  # noqa: E402
import numpy as np  # noqa: E402


def ramp_of(p, key):
    d = A.load(os.path.join(HERE, f"part1_exact_p{p}.json"))["depth"]
    if key.startswith("proj"):
        r = int(key[4:])
        e = d[str(r)]["test_project"]
    else:
        r = int(key[1:])
        e = d[str(r)]["test_" + key[0]]
    return e["x"], e["y"], r, e["Q"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--keys", nargs="+", default=["E12", "E32", "E64", "proj12"])
    ap.add_argument("--triples", action="store_true")
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--max_sweeps", type=int, default=2000)
    a = ap.parse_args()
    A.low_priority()
    p = a.p
    for key in a.keys:
        path = os.path.join(HERE, f"corr_p{p}_{key}.json")
        data = A.load(path) if os.path.exists(path) else dict(meta=dict(p=p, key=key, tol=a.tol, max_sweeps=a.max_sweeps, triples=a.triples), inst={})
        dg, db, r, qstored = ramp_of(p, key)
        data["meta"].update(dg=dg, db=db, r=r)
        t0 = time.time()
        for j, i in enumerate(A.TEST):
            name = f"i{i:02d}"
            if name in data["inst"] and (not a.triples or "triple" in data["inst"][name]):
                continue
            pr = A.Prob(A.load_hard(p, i))
            P = pr.exact_probs(dg, db, r)
            q = float(P[pr.sim.is_opt].sum())
            assert abs(q - qstored[j]) < 1e-10, (q, qstored[j])
            ent = data["inst"].get(name) or {}
            if "prod" not in ent:
                m1 = A.marginals(P, p)
                m2 = A.pair_tables(P, p)
                edges, MI = A.chow_liu_edges(m1, m2, p)
                Lt = A.tree_logp_table(m1, m2, edges, p)
                Pt = np.exp(Lt)
                Pp = np.ones(1)
                for k in range(p):
                    Pp = np.multiply.outer(Pp, m1[k]).ravel()
                Qp, err, sw = A.ipf(P, p, 2, tol=a.tol, max_sweeps=a.max_sweeps)
                ent = dict(n_opt=int(pr.sim.is_opt.sum()), exact=q, prod=float(pr.popt_prod(m1)), pair_tol=a.tol,
                           tree=A.popt_tree(m1, m2, edges, pr.opt_dig), tree_tab=float(Pt[pr.sim.is_opt].sum()),
                           pair=float(Qp[pr.sim.is_opt].sum()), pair_err=err, pair_sweeps=sw,
                           kl_prod=A.kl(P, Pp), kl_tree=A.kl(P, Pt), kl_pair=A.kl(P, Qp),
                           mi_total=float(MI[np.triu_indices(p, 1)].sum()), mi_tree=float(sum(MI[e] for e in edges)),
                           E_exact=float(P @ pr.c / pr.e_w), E_prod=float(Pp @ pr.c / pr.e_w), E_tree=float(Pt @ pr.c / pr.e_w),
                           E_pair=float(Qp @ pr.c / pr.e_w))
            if a.triples and "triple" not in ent:
                Q3, err3, sw3 = A.ipf(P, p, 3, tol=a.tol, max_sweeps=a.max_sweeps)
                ent.update(triple=float(Q3[pr.sim.is_opt].sum()), triple_err=err3, triple_sweeps=sw3, triple_tol=a.tol, kl_triple=A.kl(P, Q3),
                           E_triple=float(Q3 @ pr.c / pr.e_w))
            data["inst"][name] = ent
            A.save(path, data)
            print(f"p={p} {key} {name}: pontos {100*q:.3f}% szorzat {100*ent['prod']:.3f}% fa {100*ent['tree']:.3f}% paros {100*ent['pair']:.3f}%"
                  + (f" harmas {100*ent['triple']:.3f}%" if 'triple' in ent else "") + f" [{time.time()-t0:.0f}s]", flush=True)
    print("KESZ", flush=True)


if __name__ == "__main__":
    main()
