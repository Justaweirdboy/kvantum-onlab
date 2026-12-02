"""1. resz, heurisztikak (terv.md 3. szakasz): 1-opt ujrainditas, SA, tabu; celertek NELKUL futnak, a legjobb talalt koltsegeket
mentik, a talalatot az elemzes (nk_report.py) meri utolag az ILP-optimumhoz. Folytathato; kimenet: heur_results.json.

  python nk_heur.py --tune      # SA (f0, f1) hangolas kulon v2-magokon (2100-2102, p = 24), L = 1e4 -> sa_tune.json
  python nk_heur.py             # minden peldany (ugyanaz a lista, mint az nk_ilp.py PLAN-je)
"""
import math
import sys

import numpy as np

import nk_common as K
from nk_ilp import PLAN

OUT = K.HERE + "/heur_results.json"
TUNE = K.HERE + "/sa_tune.json"
KEEP = 20
SA_LR = [(1000, 256), (10000, 64), (100000, 16)]
TABU_R = 32


def rng_for(inst, code):
    return np.random.default_rng([int(inst["seed"]), int(inst["p"]), code, 2026])


def run_1opt(inst, rng, batch=4096, min_starts=4096, min_low=50, max_evals=2e7):
    low = {}
    starts, evals = 0, 0
    p = inst["p"]
    while True:
        A0 = rng.integers(0, K.S, (batch, p))
        Af, st, ev = K.one_opt(inst, A0)
        c = np.round(K.costs(inst, Af), 6)
        u, n = np.unique(c, return_counts=True)
        for v, k in zip(u[:KEEP], n[:KEEP]):
            low[float(v)] = low.get(float(v), 0) + int(k)
        low = dict(sorted(low.items())[:KEEP])
        starts += batch
        evals += int(ev.sum())
        lowest_n = next(iter(low.values()))
        if (starts >= min_starts and lowest_n >= min_low) or evals >= max_evals:
            break
    return dict(starts=starts, evals=evals, evals_per_start=evals / starts, low=[[v, k] for v, k in low.items()])


def run_sa(inst, rng, f0, f1, best_known):
    out = []
    S0 = K.move_scale(inst, rng)
    for L, R in SA_LR:
        if L == 100000 and out:
            prev = np.array(out[-1]["best"])
            bk = min(best_known, float(prev.min()))
            if np.mean(prev <= bk + K.HIT_TOL) >= 0.5:
                break                  # celertek nelkuli szabaly: L = 1e4 mar a legjobb ismertet adja a futasok felenel
        best, _, _ = K.sa_runs(inst, R, L, f0, f1, rng, S0=S0)
        out.append(dict(L=L, R=R, best=np.round(best, 6).tolist()))
        best_known = min(best_known, float(best.min()))
    return dict(S0=S0, f0=f0, f1=f1, runs=out)


def checkpoints(p, L):
    ev = np.unique(np.round(np.logspace(1, math.log10(1 + L * 2 * p), 40)).astype(int))
    its = np.unique(np.maximum(0, np.ceil((ev - 1) / (2 * p) - 1)).astype(int))
    return its[its < L]


def run_tabu(inst, rng):
    p = inst["p"]
    L = int(min(2e6 / (2 * p), 20000))
    cps = checkpoints(p, L)
    best, _, _, (cpi, cpb) = K.tabu_runs(inst, TABU_R, L, rng, checkpoints=list(cps) + [L - 1])
    return dict(R=TABU_R, L=L, ten=list(K.tabu_tenure(p)), cp_iter=cpi.tolist(), cp_evals=(1 + (cpi + 1) * 2 * p).tolist(),
                cp_best=np.round(cpb, 6).tolist(), best=np.round(best, 6).tolist())


def tune():
    grid = [(f0, f1) for f0 in (0.3, 1.0, 3.0) for f1 in (0.01, 0.03, 0.1)]
    insts = [K.inst_v2(24, s) for s in (2100, 2101, 2102)]
    res = {}
    for f0, f1 in grid:
        vals = []
        for inst in insts:
            rng = np.random.default_rng([int(inst["seed"]), 24, 9, 2026])
            best, _, _ = K.sa_runs(inst, 64, 10000, f0, f1, rng)
            vals.append(best)
        res[(f0, f1)] = vals
    allmin = [min(float(res[g][i].min()) for g in grid) for i in range(len(insts))]
    score = {g: float(np.mean([np.mean(res[g][i] / allmin[i]) for i in range(len(insts))])) for g in grid}
    hitf = {g: float(np.mean([np.mean(res[g][i] <= allmin[i] + K.HIT_TOL) for i in range(len(insts))])) for g in grid}
    bestg = min(grid, key=lambda g: score[g])
    for g in grid:
        K.log(f"SA hangolas f0={g[0]} f1={g[1]}: atlagos legjobb/min {score[g]:.4f}, a min-et elero futasok {hitf[g]:.3f}")
    K.save_json(TUNE, dict(grid=[list(g) for g in grid], score=[score[g] for g in grid], hit=[hitf[g] for g in grid],
                           chosen=list(bestg), instances=[i["name"] for i in insts], L=10000, R=64))
    K.log("valasztott", bestg)


def main():
    cfg = K.load_json(TUNE)
    f0, f1 = cfg["chosen"]
    data = K.load_json(OUT, dict(meta=dict(sa=dict(f0=f0, f1=f1, LR=SA_LR), tabu=dict(R=TABU_R, tenure="U[p//8, p//4]"),
                                           one_opt="egyenletes kezdes, best-improvement, d2d_v2.local_search szabaly"), rows=[]))
    have = {(r["family"], r["p"], r["idx"]) for r in data["rows"]}
    for fam, ps, idxs in PLAN:
        for p in ps:
            for idx in idxs:
                if (fam, p, idx) in have:
                    continue
                inst = K.get_inst(fam, p, idx)
                row = dict(family=fam, p=p, idx=idx, name=inst["name"])
                row["one_opt"] = run_1opt(inst, rng_for(inst, 1))
                bk = row["one_opt"]["low"][0][0]
                row["tabu"] = run_tabu(inst, rng_for(inst, 3))
                bk = min(bk, min(row["tabu"]["best"]))
                row["sa"] = run_sa(inst, rng_for(inst, 2), f0, f1, bk)
                bk = min(bk, min(min(r["best"]) for r in row["sa"]["runs"]))
                row["best_known"] = bk
                data["rows"].append(row)
                K.save_json(OUT, data)
                K.log(f"{inst['name']}: legjobb {bk} | 1-opt {row['one_opt']['low'][0]} / {row['one_opt']['starts']} ind. | tabu min {min(row['tabu']['best'])} | "
                      f"SA {[min(r['best']) for r in row['sa']['runs']]}")


if __name__ == "__main__":
    if "--tune" in sys.argv:
        tune()
    else:
        main()
