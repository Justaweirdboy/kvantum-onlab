"""Klasszikus merce a tesztpeldanyokon (terv.md 7. pont) -> classical.json.

  python tm_classical.py --run [--sizes T2_3,L4] [--out DIR] [--n-test 30]

Peldanyonkent: optimum, n_opt, egyenletes ervenyes tipp, mohó, mohó + 1-opt, 1-opt veletlen kezdesbol (pontosan az osszes
ervenyes kezdesre atlagolva; legjobb javito lepes, dontetlen: az elso (ugynok-, opcio-sorrend), mint V.local_search),
SA 20 ujrainditas x 3000 lepes (T0 = gmax, T1 = 0,1, geometrikus; lepes: egy veletlen ugynok masik opcioja;
rng = default_rng([seed, n, p, m, 7])), ujrainditasonkenti talalati arany. Koltsegtabla az hozzarendelesi indexen.
"""
import sys

sys.dont_write_bytecode = True
import argparse  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import tm_core as C  # noqa: E402
from tm_core import tlog  # noqa: E402

SA_RESTARTS, SA_STEPS, SA_T1 = 20, 3000, 0.1


def space(inst):
    n, p, m = inst["n"], inst["p"], inst["m"]
    rad = np.array([m] * n + [m + 1] * p, dtype=np.int64)
    stride = np.ones(len(rad), dtype=np.int64)
    for a in range(len(rad) - 2, -1, -1):
        stride[a] = stride[a + 1] * rad[a + 1]
    return rad, stride


def one_opt(c, rad, stride, starts):
    """V.local_search vektorizalva: legjobb javito egylepeses csere (ugynok, opcio sorrendben az elso minimum), amig van."""
    cur = np.asarray(starts, dtype=np.int64).copy()
    moves = [(a, o) for a in range(len(rad)) for o in range(rad[a])]
    ar = np.arange(len(cur))
    while True:
        cc = c[cur]
        cand = np.full((len(cur), len(moves)), np.inf)
        nbs = []
        for t, (a, o) in enumerate(moves):
            dig = (cur // stride[a]) % rad[a]
            nb = cur + (o - dig) * stride[a]
            nbs.append(nb)
            cand[:, t] = np.where(dig != o, c[nb], np.inf)
        bt = cand.argmin(1)
        bc = cand[ar, bt]
        imp = bc < cc - 1e-12
        if not imp.any():
            return cur
        nb_best = np.stack(nbs, 1)[ar, bt]
        cur = np.where(imp, nb_best, cur)


def sa_hits(c, rad, stride, gmax, opt, rng):
    na = len(rad)
    bests = []
    for _ in range(SA_RESTARTS):
        dig = [int(rng.integers(0, int(r))) for r in rad]
        idx = int(sum(d * s for d, s in zip(dig, stride)))
        cc = c[idx]
        best = cc
        for t in range(SA_STEPS):
            T = gmax * (SA_T1 / gmax) ** (t / (SA_STEPS - 1))
            a = int(rng.integers(na))
            o = int(rng.integers(int(rad[a]) - 1))
            if o >= dig[a]:
                o += 1
            nidx = idx + (o - dig[a]) * int(stride[a])
            cn = c[nidx]
            if cn <= cc or rng.random() < math.exp(-(cn - cc) / T):
                cc, idx = cn, nidx
                dig[a] = o
                best = min(best, cc)
        bests.append(float(best))
    return bests


def classical_row(size, inst, st):
    n, p, m = inst["n"], inst["p"], inst["m"]
    A = C.all_assignments_full(n, p, m)
    c = C.all_costs_full(inst, A)
    rad, stride = space(inst)
    opt = st["opt"]
    g = C.greedy_assign_full(inst)
    gidx = int(sum(int(v) * int(s) for v, s in zip(g, stride)))
    gc = float(c[gidx])
    g1 = one_opt(c, rad, stride, [gidx])[0]
    ends = one_opt(c, rad, stride, np.arange(len(c)))
    rng = np.random.default_rng([inst["seed"], n, p, m, 7])
    sa = sa_hits(c, rad, stride, float(np.max(inst["gamma"])), opt, rng)
    return dict(size=size, seed=inst["seed"], opt=opt, n_opt=st["n_opt"], n_feas=st["n_feas"],
                p_uniform=st["n_opt"] / st["n_feas"], greedy_cost=gc, greedy_optimal=bool(gc == opt),
                greedy_1opt_cost=float(c[g1]), greedy_1opt_optimal=bool(c[g1] == opt),
                p_1opt_random_start=float(np.mean(c[ends] == opt)), n_local_minima=int(len(np.unique(ends))),
                sa_best=float(min(sa)), sa_best_optimal=bool(min(sa) == opt), sa_hit_rate=float(np.mean([b == opt for b in sa])),
                sa_restarts=SA_RESTARTS, sa_steps=SA_STEPS)


def run(out, sizes, n_test):
    path = os.path.join(out, "classical.json")
    data = C.load_json(path) if os.path.exists(path) else dict(
        meta=dict(sa=dict(restarts=SA_RESTARTS, steps=SA_STEPS, T0="gmax", T1=SA_T1, rng="default_rng([seed,n,p,m,7])")), rows=[])
    done = {(r["size"], r["seed"]) for r in data["rows"]}
    for size in sizes:
        t0 = time.time()
        if not C.get_set(out, size, "test", n_test):
            continue
        for inst, st in C.get_set(out, size, "test", n_test):
            if (size, inst["seed"]) in done:
                continue
            data["rows"].append(classical_row(size, inst, st))
            C.save_json(path, data)
        q = [r for r in data["rows"] if r["size"] == size]
        tlog(f"classical {size}: n={len(q)} uniform {np.mean([r['p_uniform'] for r in q]):.4f} greedy-opt {np.mean([r['greedy_optimal'] for r in q]):.2f} "
             f"g+1opt {np.mean([r['greedy_1opt_optimal'] for r in q]):.2f} 1opt-rand {np.mean([r['p_1opt_random_start'] for r in q]):.3f} "
             f"SA hit {np.mean([r['sa_hit_rate'] for r in q]):.3f} [{time.time()-t0:.0f}s]")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--sizes", default=None)
    ap.add_argument("--out", default=C.HERE)
    ap.add_argument("--n-test", type=int, default=30)
    a = ap.parse_args()
    if a.run:
        run(a.out, a.sizes.split(",") if a.sizes else list(C.SIZES), a.n_test)


if __name__ == "__main__":
    main()
