"""IWS-QAOA kiserlet: melegindites-tipusonkent iteracios palyak + klasszikus alapszintek.
Python: C:\\Users\\Laszlo\\kvantum-onlab\\.venv\\Scripts\\python.exe iws_run.py --p 4 6 8 --eps 0.2 [--scaled 1] [--n 20]
Egy folyamat, 1 BLAS-szal, alacsony prioritas. Eredmeny: res/res_p{p}_eps{eps}_sc{scaled}.json (folytathato)."""
import argparse
import json
import math
import os
import time

import numpy as np

import iws_lib as L
from iws_lib import S, V, D

HERE = os.path.dirname(os.path.abspath(__file__))
T_IT = 8
M_OF_P = {4: 10, 6: 20, 8: 50, 10: 100, 12: 100}
N_DRAW = 4
BETA_T = 15.0
SA_STEPS_SWEEP = [100, 300, 1000, 3000]
SA_REPS = 30
TYPES = ["unif", "ls1opt", "sa3000", "sa200", "rand", "worst", "opt"]
TYPE_ID = {t: i for i, t in enumerate(TYPES)}
RS = (3, 12)


def ramps_for(p, RS=RS):
    sc = json.load(open(os.path.join(L.PROJ, "results_scale", "scale_m2.json")))["ramps"]
    v3 = json.load(open(os.path.join(L.PROJ, "results_v3", "ramp_selection.json")))["entries"]
    if p == 4:   # a projekt 12 qubites teszteken a v3 rampa adja a 14,53 %-ot
        return {r: (v3[f"cp_seq|4,2|{r}"]["dg"], v3[f"cp_seq|4,2|{r}"]["db"]) for r in RS}
    return {r: (sc[str(r)]["dg"], sc[str(r)]["db"]) for r in RS}


def instances_for(p, n):
    if p == 4:
        idata = json.load(open(os.path.join(L.PROJ, "results_v3", "instances.json")))
        tests = [d for d in idata["instances"] if d["p"] == 4 and d["m"] == 2 and d["role"] == "test"][:n]
        out = []
        for d in tests:
            inst = V.inst_from_json(d)
            ref = V.make_instance_v2(4, 2, d["seed"])
            assert np.allclose(ref["beta"], inst["beta"]) and np.allclose(ref["gamma"], inst["gamma"]), d["seed"]
            out.append(inst)       # a json-bol: a szurt tesztpeldanyok
        return out
    return [V.make_instance_v2(p, 2, S.SEED_TEST + i) for i in range(n)]


def classical_block(sim, C, final, steps, nr_unused=None):
    p, m, N = sim.p, sim.m, sim.N
    hit = sim.is_opt[final]
    ev = S.ls_evals(steps, p, m)
    cb = dict(N=int(N), opt=float(sim.opt), n_opt=int(sim.is_opt.sum()), uniform=float(sim.is_opt.mean()),
              ls=float(hit.mean()), ls_evals=float(ev.mean()), n_locmin=int((final == np.arange(N)).sum()))
    # SA: 1 ujraindulas, lepesszam-pasztazas
    rng = np.random.default_rng([p, sim.inst["seed"], 99])
    sa = {}
    for st in SA_STEPS_SWEEP:
        h = 0
        for _ in range(SA_REPS):
            i, _c = L.sa_idx(sim, rng, st)
            h += bool(sim.is_opt[i])
        sa[str(st)] = h / SA_REPS
    cb["sa_single"] = sa
    return cb


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, nargs="+", required=True)
    ap.add_argument("--eps", type=float, nargs="+", default=[0.2])
    ap.add_argument("--scaled", type=int, default=1)
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--types", nargs="+", default=TYPES)
    ap.add_argument("--T", type=int, default=T_IT)
    ap.add_argument("--rs", type=int, nargs="+", default=[3, 12])
    ap.add_argument("--M", type=int, default=None)
    a = ap.parse_args()
    S.V3.set_low_priority()
    os.makedirs(os.path.join(HERE, "res"), exist_ok=True)
    for p in a.p:
        RS = tuple(a.rs)
        ramps = ramps_for(p, RS)
        M = a.M or M_OF_P[p]
        insts = instances_for(p, a.n)
        for eps in a.eps:
            path = os.path.join(HERE, "res", f"res_p{p}_eps{eps}_sc{a.scaled}" + ("" if list(a.rs) == [3, 12] else "_rs" + "-".join(map(str, a.rs))) + (f"_M{a.M}" if a.M else "") + ".json")
            data = json.load(open(path)) if os.path.exists(path) else dict(meta={}, inst={})
            data["meta"] = dict(p=p, m=2, M=M, T=a.T, eps=eps, beta_T=BETA_T, scaled=a.scaled, ramps={str(k): v for k, v in ramps.items()},
                                n=len(insts), n_draw=N_DRAW, types=a.types, sa_steps_sweep=SA_STEPS_SWEEP, sa_reps=SA_REPS)
            t0 = time.time()
            for ii, inst in enumerate(insts):
                key = str(inst["seed"])
                if key in data["inst"] and all(t in data["inst"][key].get("done", []) for t in a.types):
                    continue
                sim = L.WSim(inst)
                C = S.cost_table(inst)
                final, steps = S.ls_table(C)
                ent = data["inst"].get(key) or {}
                if "classical" not in ent:
                    ent["classical"] = classical_block(sim, C, final, steps)
                    ent["q_plain"] = {str(r): float(sim.probs(*ramps[r], r)[sim.is_opt].sum()) for r in RS}
                    ent["greedy_opt"] = bool(D.assign_cost(inst, D.greedy_assign(inst)) == sim.opt)
                ent.setdefault("traj", [])
                ent.setdefault("done", [])
                locmin = np.nonzero(final == np.arange(sim.N))[0]
                worst_idx = int(locmin[np.argmax(sim.c[locmin])])
                opt_idx = np.nonzero(sim.is_opt)[0]
                opt_dig = L.idx_digits(opt_idx, p)
                for ty in a.types:
                    if ty in ent["done"]:
                        continue
                    for d in range(N_DRAW):
                        rng = np.random.default_rng([p, inst["seed"], TYPE_ID[ty], d, int(eps * 100)])
                        if ty == "unif":
                            widx, c0 = None, 0
                        elif ty == "ls1opt":
                            widx, c0 = L.ls_index_start(C, final, steps, rng)
                        elif ty == "sa3000":
                            widx, c0 = L.sa_idx(sim, rng, 3000)
                        elif ty == "sa200":
                            widx, c0 = L.sa_idx(sim, rng, 200)
                        elif ty == "rand":
                            widx, c0 = int(rng.integers(sim.N)), 1
                        elif ty == "worst":
                            widx, c0 = worst_idx, 1          # nominalis 1: a legrosszabb minimum megtalalasat NEM terheljuk (ellenfel)
                        elif ty == "opt":
                            widx, c0 = int(rng.choice(opt_idx)), 0          # orakulum
                        if widx is None:
                            P0 = np.full((p, 3), 1 / 3)
                            w_opt, w_cost, w_ham, pol_opt, pol_ev = False, float(sim.c.mean()), None, None, 0
                        else:
                            dig = L.digits_of(widx, p)
                            P0 = L.P_from_assignment(dig, eps)
                            w_opt = bool(sim.is_opt[widx])
                            w_cost = float(sim.c[widx])
                            w_ham = int((opt_dig != dig).sum(axis=1).min())
                            pol_opt = bool(sim.is_opt[final[widx]])
                            pol_ev = int(S.ls_evals(steps[widx], p, 2))
                        for r in RS:
                            rr = np.random.default_rng([p, inst["seed"], TYPE_ID[ty], d, r, int(eps * 100), 5])
                            popt, erel, _ = L.run_iws(sim, P0, ramps[r], r, a.T, M, rr, eps, BETA_T, bool(a.scaled))
                            ent["traj"].append(dict(type=ty, draw=d, r=r, c0=int(c0), warm_opt=w_opt, warm_cost=w_cost, warm_ham=w_ham,
                                                    polish_opt=pol_opt, polish_ev=pol_ev, popt=popt, erel=erel))
                    ent["done"].append(ty)
                data["inst"][key] = ent
                if (ii + 1) % 2 == 0:
                    json.dump(data, open(path + ".tmp", "w"))
                    os.replace(path + ".tmp", path)
                print(f"p={p} eps={eps} inst {ii+1}/{len(insts)} [{time.time()-t0:.0f}s]", flush=True)
            json.dump(data, open(path + ".tmp", "w"))
            os.replace(path + ".tmp", path)
            print(f"p={p} eps={eps} KESZ {time.time()-t0:.0f}s -> {path}", flush=True)


if __name__ == "__main__":
    main()
