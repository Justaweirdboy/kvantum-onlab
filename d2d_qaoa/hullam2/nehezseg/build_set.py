"""A peldanykeszlet felepitese: p = 4, 6, 8, 10, 12, 30 peldany/meret. Minden peldany sajat JSON (QOBLIB-szeru), + index.
Teljes nehezsegi mutatok (SA, ideális LR-QAOA r=4,8,12 a projekt rogzitett rampajaval). Checkpoint: a kesz fajlokat kihagyja."""
import itertools
import json
import os
import sys
import time

import numpy as np

import nz_common as Z
import nehezseg_gen as G

OUT = os.path.join(Z.HERE, "peldanykeszlet")
SIZES = (4, 6, 8, 10, 12)
NPER = 30
MAX_OPT_LIST = 20


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def tune_sa(p):
    """SA-hangolas a csalad peldanyain, kulon magokon (4000+), p-nkent."""
    insts = []
    t = 0
    while len(insts) < 12:
        beta, pts, P, gamma, info, C = G.analyse(p, 4000 + t)
        t += 1
        if info["accepted"]:
            insts.append(C)
    best, bs = None, -1
    for f0, f1 in itertools.product((0.1, 0.25, 0.5, 1, 2, 4), (0.05, 0.1, 0.2, 0.4, 0.8)):
        if f1 > f0:
            continue
        v = []
        for i, C in enumerate(insts):
            io = C.ravel() <= C.min() + Z.TOL
            rng = np.random.default_rng([5, p, i])
            v.append(Z.sa_runs(C, io, rng, f0, f1, Z.move_scale(C, rng), R=100))
        if np.mean(v) > bs:
            best, bs = (f0, f1), float(np.mean(v))
    return best, bs


def acceptance_stats(p, upto_seed_offset):
    """Elfogadasi arany: a keszlet utolso elfogadott peldanyaig vizsgalt jeloltek alapjan (generate tries)."""
    return upto_seed_offset


def main():
    Z.low_priority()
    os.makedirs(OUT, exist_ok=True)
    ramps = Z.load_ramps()
    index_path = os.path.join(OUT, "index.json")
    index = json.load(open(index_path, encoding="utf-8")) if os.path.exists(index_path) else {}
    for p in SIZES:
        key = str(p)
        entry = index.get(key, dict(p=p, files=[], sa_cfg=None))
        if entry["sa_cfg"] is None:
            cfg, score = tune_sa(p)
            entry["sa_cfg"], entry["sa_tune_score"] = list(cfg), score
            log("SA", p, cfg, score)
        cfg = tuple(entry["sa_cfg"])
        s0 = G.seed_start(p)
        t = entry.get("next_seed_off", 0)
        tried = entry.get("tried", 0)
        while len(entry["files"]) < NPER:
            seed = s0 + t
            t += 1
            tried += 1
            beta, pts, P, gamma, info, C = G.analyse(p, seed)
            if not info["accepted"]:
                continue
            idx = len(entry["files"])
            inst = dict(p=p, m=G.M, seed=seed, beta=beta, gamma=gamma)
            row = Z.metrics(inst, ramps, cfg, seed_key=2)
            name = f"d2d_p{p:02d}_i{idx:02d}"
            optA = info["opt_assignments"]
            doc = dict(
                format="d2d-reject-hard-v1", name=name, p=p, m=G.M, qubits=3 * p,
                description="D2D channel assignment, p pairs, m=2 channels + rejection; cost = co-channel interference sum_{k<l, same channel j}(beta[k][l][j]+beta[l][k][j]) + gamma_k for each rejected pair k",
                coding="assignment[k] in 0..m-1 = channel, m = rejected",
                generator=dict(module="nehezseg_gen.py", family=G.FAMILY["name"], seed=seed, index=idx, seed_start=s0,
                               beta_rule="d2d_v2.make_instance_v2(p, 2, seed).beta", gamma_rule=G.FAMILY["gamma"],
                               target_refusals=info["t_target"], gamma_common=float(gamma[0])),
                beta=np.asarray(beta).tolist(), gamma=[float(x) for x in gamma],
                optimum=float(info["opt"]), n_optimal=info["n_opt"],
                optimal_assignments=optA[:MAX_OPT_LIST], optimal_assignments_truncated=bool(len(optA) > MAX_OPT_LIST),
                rejected_in_optimum=info["ref_min"],
                difficulty=dict(
                    refused_fraction=row["ref_mean"], n_locmin_weak=row["n_locmin"], n_locmin_strict=row["n_locmin_strict"],
                    n_locmin_suboptimal_strict=row["n_subopt_strict"], basin_opt_uniform_start=row["basin_opt"],
                    basin_opt_norefuse_start=row["basin_opt_nr"], basin_largest_suboptimal=row["basin_max_sub"],
                    oneopt_evals_mean=row["ls_evals"], sa_success_per_run_250evals=row["sa"], sa_cfg_f0_f1=list(cfg),
                    qaoa_p_opt={str(r): row[f"q{r}"] for r in Z.RS}, qaoa_basin_mass={str(r): row[f"h{r}"] for r in Z.RS},
                    qaoa_note="ideal statevector, fixed linear ramp of the project (selected at p=4), r layers, d2d_scale.Sim",
                    baselines=dict(uniform=row["b_uniform"], norefuse_guess=row["b_norefuse"], rand_pm1_best_response=row["b_br"],
                                   informed_rule=row["b_inf_rule"], informed_oracle_count=row["b_inf_oracle"])))
            with open(os.path.join(OUT, name + ".json"), "w", encoding="utf-8") as f:
                json.dump(doc, f)
            entry["files"].append(name)
            entry["next_seed_off"], entry["tried"] = t, tried
            entry.setdefault("rows", []).append(dict(name=name, seed=seed, **{k: v for k, v in row.items() if k != "time_s"}))
            index[key] = entry
            json.dump(index, open(index_path, "w", encoding="utf-8"))
            log(name, f"seed {seed} tried {tried} locmin_strict {row['n_locmin_strict']} basin {row['basin_opt']:.3f} q12 {row['q12']:.3f} sa {row['sa']:.3f}")
        entry["acceptance"] = dict(tried=tried, accepted=len(entry["files"]), rate=len(entry["files"]) / tried)
        index[key] = entry
        json.dump(index, open(index_path, "w", encoding="utf-8"))


if __name__ == "__main__":
    main()
