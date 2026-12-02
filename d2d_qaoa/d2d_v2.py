#!/usr/bin/env python
"""v2 of the D2D QAOA benchmark: harder instances, strong classical baselines, fair penalty tuning.

Imports the circuits/QUBO code from d2d_qaoa.py (v1 stays untouched and reproducible).

Usage:
    python d2d_v2.py --selftest
    python d2d_v2.py --instances     # generate + filter instances, classical baselines
    python d2d_v2.py --qaoa          # ideal-statevector QAOA on the kept instances (resumable)
    python d2d_v2.py --report        # tables + plots
    python d2d_v2.py --quick         # one size, 2 instances, r=1,2, 2 lambdas, all stages -> results_v2_quick
"""
import argparse
import itertools
import json
import math
import os
import sys
import time
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d2d_qaoa as D  # noqa: E402
from d2d_qaoa import log, save_json  # noqa: E402

ALPHA = 3.5
QLEV = 8                      # quantisation levels 1..Q
GAMMA_MULT = (1.25, 3.75)    # gamma_k ~ integer uniform in [10, 30] (calibrated, see report; spec start was [Q, 3Q] = [8, 24])
SIZES_V2 = [(4, 2), (5, 2), (6, 2)]
N_KEEP = 5
P_RAND_MAX = 0.02
SHOTS = D.SHOTS
LAMBDA_FACTORS = [("gmax+1", None), ("1.5gmax", 1.5), ("2gmax", 2.0), ("3gmax", 3.0)]
SA_RESTARTS = 20
SA_STEPS = 3000


# ----------------------------------------------------------------------------
# Instance generator v2
# ----------------------------------------------------------------------------
def make_instance_v2(p, m, seed, Q=QLEV, gamma_mult=None):
    gamma_mult = gamma_mult or GAMMA_MULT
    rng = np.random.default_rng([seed, p, m, 2])
    pts = rng.uniform(0, 500, (p, 2))
    P = rng.uniform(1, 10, p)
    h = np.clip(rng.rayleigh(1.0, (p, p, m)), 0, 1000)   # independent per ordered pair and channel
    d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
    off = ~np.eye(p, dtype=bool)
    dd = np.where(off, d, 1.0)
    raw = P[:, None, None] * h ** 2 / (dd[:, :, None] ** ALPHA)
    mask = np.broadcast_to(off[:, :, None], raw.shape)
    L = np.log10(raw[mask])                               # dB scale up to a constant factor
    lo, hi = L.min(), L.max()
    q = np.ones_like(raw) if hi == lo else np.rint(1 + (Q - 1) * (np.log10(np.where(mask, raw, 1.0)) - lo) / (hi - lo))
    beta = np.where(mask, q, 0.0)
    gamma = rng.integers(int(round(gamma_mult[0] * Q)), int(round(gamma_mult[1] * Q)) + 1, p).astype(float)
    return dict(p=p, m=m, seed=seed, beta=beta, gamma=gamma, raw=raw, pts=pts, P=P, Q=Q)


# ----------------------------------------------------------------------------
# Classical baselines
# ----------------------------------------------------------------------------
def all_assignments(p, m):
    return np.array(list(itertools.product(range(m + 1), repeat=p)), dtype=np.int64)


def all_costs(inst, A=None):
    """Vectorised cost of every assignment (rows of A); equals d2d_qaoa.assign_cost."""
    p, m, beta, gamma = inst["p"], inst["m"], inst["beta"], inst["gamma"]
    if A is None:
        A = all_assignments(p, m)
    c = np.zeros(len(A))
    for k in range(p):
        c += (A[:, k] == m) * gamma[k]
        for l in range(p):
            if l != k:
                same = (A[:, k] == A[:, l]) & (A[:, k] < m)
                c += same * beta[k, l, np.minimum(A[:, k], m - 1)]
    return c


def exact_stats(inst):
    p, m = inst["p"], inst["m"]
    A = all_assignments(p, m)
    c = all_costs(inst, A)
    opt = c.min()
    is_opt = c == opt
    norefuse = (A < m).all(1)
    n_opt, n_opt_nr = int(is_opt.sum()), int((is_opt & norefuse).sum())
    return dict(opt=float(opt), worst=float(c.max()), mean=float(c.mean()), n_opt=n_opt,
                n_feas=len(A), n_opt_norefuse=n_opt_nr, n_norefuse=int(norefuse.sum()),
                opt_assignments=A[is_opt].tolist(),
                opt_refuses=bool(n_opt_nr == 0),
                p_rand_feasible=n_opt / len(A),
                p_rand_norefuse=n_opt_nr / m ** p,
                p_rand_all_bitstrings=n_opt / 2 ** (p * (m + 1)),
                p_feasible_all_bitstrings=len(A) / 2 ** (p * (m + 1)),
                mean_rel_excess_random=float((c.mean() - opt) / opt),
                quality_random=float((c.max() - c.mean()) / (c.max() - opt)) if c.max() > opt else 1.0)


def local_search(inst, a):
    p, m = inst["p"], inst["m"]
    a = list(a)
    c = D.assign_cost(inst, a)
    while True:
        best_c, best_move = c, None
        for k in range(p):
            for j in range(m + 1):
                if j != a[k]:
                    b = a.copy()
                    b[k] = j
                    cb = D.assign_cost(inst, b)
                    if cb < best_c - 1e-12:
                        best_c, best_move = cb, (k, j)
        if best_move is None:
            return a, c
        a[best_move[0]] = best_move[1]
        c = best_c


def simulated_annealing(inst, rng, restarts=SA_RESTARTS, steps=SA_STEPS, T1=0.1):
    p, m = inst["p"], inst["m"]
    T0 = float(np.max(inst["gamma"]))
    bests = []
    for _ in range(restarts):
        a = [int(x) for x in rng.integers(0, m + 1, p)]
        c = D.assign_cost(inst, a)
        best = c
        for t in range(steps):
            T = T0 * (T1 / T0) ** (t / (steps - 1))
            k = int(rng.integers(p))
            j = int(rng.integers(m))          # new option != a[k]
            if j >= a[k]:
                j += 1
            old = a[k]
            a[k] = j
            cn = D.assign_cost(inst, a)
            if cn <= c or rng.random() < math.exp(-(cn - c) / T):
                c = cn
                best = min(best, c)
            else:
                a[k] = old
        bests.append(float(best))
    return bests


def classical_baselines(inst, st):
    p, m, seed = inst["p"], inst["m"], inst["seed"]
    ga = D.greedy_assign(inst)
    gc = D.assign_cost(inst, ga)
    la, lc = local_search(inst, ga)
    rng = np.random.default_rng([seed, p, m, 7])
    sa = simulated_annealing(inst, rng)
    opt = st["opt"]
    return dict(greedy_cost=float(gc), greedy_optimal=bool(gc == opt),
                greedy_1opt_cost=float(lc), greedy_1opt_optimal=bool(lc == opt),
                sa_best=float(min(sa)), sa_best_optimal=bool(min(sa) == opt),
                sa_restart_hit_rate=float(np.mean([b == opt for b in sa])),
                sa_restarts=SA_RESTARTS, sa_steps=SA_STEPS,
                p_rand_feasible=st["p_rand_feasible"], p_rand_norefuse=st["p_rand_norefuse"],
                p_rand_all_bitstrings=st["p_rand_all_bitstrings"])


# ----------------------------------------------------------------------------
# Stage 1: instance selection + classical baselines
# ----------------------------------------------------------------------------
def select_instances(p, m, n_keep, max_seeds=20000, gamma_mult=None):
    kept, flog = [], dict(p=p, m=m, tried=0, kept=0, rej_greedy_optimal=0, rej_p_rand=0,
                          rej_both=0, rej_total=0, scanned_opt_refuses=0, seeds_kept=[])
    seed = 0
    while len(kept) < n_keep and seed < max_seeds:
        inst = make_instance_v2(p, m, seed, gamma_mult=gamma_mult)
        st = exact_stats(inst)
        gc = D.assign_cost(inst, D.greedy_assign(inst))
        r1 = bool(gc == st["opt"])
        r2 = bool(st["p_rand_feasible"] > P_RAND_MAX)
        flog["tried"] += 1
        flog["scanned_opt_refuses"] += int(st["opt_refuses"])
        flog["rej_greedy_optimal"] += int(r1)
        flog["rej_p_rand"] += int(r2)
        flog["rej_both"] += int(r1 and r2)
        if r1 or r2:
            flog["rej_total"] += 1
        else:
            kept.append((inst, st))
            flog["seeds_kept"].append(seed)
        seed += 1
    flog["kept"] = len(kept)
    return kept, flog


def inst_to_json(inst, st):
    return dict(p=inst["p"], m=inst["m"], seed=inst["seed"], beta=inst["beta"].tolist(),
                gamma=inst["gamma"].tolist(), pts=inst["pts"].tolist(), P=inst["P"].tolist(),
                exact={k: v for k, v in st.items()})


def inst_from_json(d):
    return dict(p=d["p"], m=d["m"], seed=d["seed"], beta=np.array(d["beta"]), gamma=np.array(d["gamma"]))


def run_instances(out, sizes, n_keep):
    t0 = time.time()
    data = dict(config=dict(Q=QLEV, gamma_rule=f"γ_k egész, egyenletes eloszlású: [{GAMMA_MULT[0]}*Q, {GAMMA_MULT[1]}*Q] "
                                                f"= [{GAMMA_MULT[0]*QLEV}, {GAMMA_MULT[1]*QLEV}]",
                            quantisation="a nyers interferencia log10-értéke min-max lineárisan képezve az 1..Q egészekre (Q=8), az összes (k,l,j), k≠l hármason",
                            filter=f"megtartva, ha a mohó nem optimális és az egyenletes véletlen érvényes P(opt) ≤ {P_RAND_MAX}",
                            n_keep=n_keep, sizes=sizes),
                instances=[], filter_log=[])
    classical = dict(config=dict(sa_restarts=SA_RESTARTS, sa_steps=SA_STEPS, sa_T0="max gamma", sa_T1=0.1,
                                 sa_seed="default_rng([seed,p,m,7])"), runs=[])
    for (p, m) in sizes:
        kept, flog = select_instances(p, m, n_keep)
        data["filter_log"].append(flog)
        log(f"({p},{m}): tried {flog['tried']} seeds, kept {flog['kept']}; rejected: greedy optimal "
            f"{flog['rej_greedy_optimal']}, random P(opt)>{P_RAND_MAX} {flog['rej_p_rand']} (both {flog['rej_both']}), "
            f"total {flog['rej_total']}")
        for inst, st in kept:
            data["instances"].append(inst_to_json(inst, st))
            cb = classical_baselines(inst, st)
            cb.update(p=p, m=m, seed=inst["seed"], opt=st["opt"], n_opt=st["n_opt"], opt_refuses=st["opt_refuses"])
            classical["runs"].append(cb)
            log(f"  seed {inst['seed']}: opt={st['opt']:.0f} n_opt={st['n_opt']} refuses={st['opt_refuses']} "
                f"greedy={cb['greedy_cost']:.0f} g+1opt={cb['greedy_1opt_cost']:.0f} "
                f"SA best={cb['sa_best']:.0f} hit={cb['sa_restart_hit_rate']:.2f}")
    ks = [i["exact"]["opt_refuses"] for i in data["instances"]]
    data["refusal_in_optimum_rate_kept"] = float(np.mean(ks)) if ks else None
    tried = sum(f["tried"] for f in data["filter_log"])
    data["refusal_in_optimum_rate_scanned"] = sum(f["scanned_opt_refuses"] for f in data["filter_log"]) / max(tried, 1)
    data["wall_clock_s"] = time.time() - t0
    save_json(os.path.join(out, "instances.json"), data)
    save_json(os.path.join(out, "classical.json"), classical)
    log(f"refusal-in-optimum rate: kept {data['refusal_in_optimum_rate_kept']:.2f}, scanned "
        f"{data['refusal_in_optimum_rate_scanned']:.2f}; instances stage {data['wall_clock_s']:.1f}s")
    return data


# ----------------------------------------------------------------------------
# Stage 2: QAOA
# ----------------------------------------------------------------------------
def sim_seed(*key):
    return zlib.crc32("|".join(str(k) for k in key).encode()) % (2 ** 31)


def shot_metrics(model, st, counts):
    idx = np.array([int(k, 2) for k in counts])
    cnt = np.array(list(counts.values()), dtype=float)
    S = cnt.sum()
    feas = model["feas"][idx]
    c = model["truecost"][idx]
    opt, worst = st["opt"], st["worst"]
    nf = cnt[feas].sum()
    nopt = cnt[feas & np.isclose(c, opt)].sum()
    qual = np.where(feas, (worst - c) / (worst - opt), 0.0)
    return dict(feasible_ratio=float(nf / S), p_opt=float(nopt / S),
                p_opt_given_feasible=float(nopt / nf) if nf > 0 else None,
                mean_rel_excess=float((cnt[feas] * (c[feas] - opt) / opt).sum() / nf) if nf > 0 else None,
                quality=float((cnt * qual).sum() / S))


def exact_prob_metrics(model, st, probs):
    feas = model["feas"]
    c = model["truecost"]
    po = float(probs[feas & np.isclose(c, st["opt"])].sum())
    pf = float(probs[feas].sum())
    return dict(feasible_ratio_exact=pf, p_opt_exact=po)


def prep_circuits(model, r, sim):
    from qiskit import transpile
    qc, params = D.build_circuit(model, r)
    qp = qc.copy()
    qp.save_probabilities()
    qm = qc.copy()
    qm.measure_all()
    return (params, transpile(qp, sim, optimization_level=1, seed_transpiler=42),
            transpile(qm, sim, optimization_level=1, seed_transpiler=42))


def qaoa_run(model, st, r, sim, restarts, seed_key, rng, fixed=None):
    """Train (COBYLA multi-start, own cost) or use fixed params, then evaluate with shots."""
    from scipy.optimize import minimize
    params, tqp, tqm = prep_circuits(model, r, sim)
    diag = model["diag"]
    maxiter = 75 * 2 * r
    t0 = time.time()
    nfev, hit_max, x = 0, False, None
    if fixed is None:
        def obj(x_):
            return float(D.get_probs(sim, tqp, dict(zip(params, x_))) @ diag)
        best = None
        for _ in range(restarts):
            x0 = rng.uniform(0, math.pi, 2 * r)
            res = minimize(obj, x0, method="COBYLA", options=dict(maxiter=maxiter))
            nfev += res.nfev
            hit_max = hit_max or res.nfev >= maxiter
            if best is None or res.fun < best.fun:
                best = res
        x = best.x
        train_obj = float(best.fun)
    else:
        x = np.asarray(fixed, dtype=float)
        train_obj = float(D.get_probs(sim, tqp, dict(zip(params, x))) @ diag)
    train_time = time.time() - t0
    counts = sim.run(tqm.assign_parameters(dict(zip(params, x))), shots=SHOTS,
                     seed_simulator=sim_seed(*seed_key)).result().get_counts()
    mt = shot_metrics(model, st, counts)
    mt.update(exact_prob_metrics(model, st, D.get_probs(sim, tqp, dict(zip(params, x)))))
    mt.update(train_time=train_time, nfev=int(nfev), maxiter=maxiter, hit_maxiter=bool(hit_max),
              train_obj=train_obj, params=[float(v) for v in x], r=r)
    return mt


def ablation_run(model, st, sim, seed_key, ngrid=16):
    """CP, r=1, cost-layer angle gamma=0 (mixer only); best beta by grid on the expected cost."""
    params, tqp, tqm = prep_circuits(model, 1, sim)
    diag = model["diag"]
    grid = np.linspace(0, math.pi, ngrid, endpoint=False)
    best = min(grid, key=lambda b: float(D.get_probs(sim, tqp, dict(zip(params, [0.0, b]))) @ diag))
    x = [0.0, float(best)]
    counts = sim.run(tqm.assign_parameters(dict(zip(params, x))), shots=SHOTS,
                     seed_simulator=sim_seed(*seed_key)).result().get_counts()
    mt = shot_metrics(model, st, counts)
    mt.update(exact_prob_metrics(model, st, D.get_probs(sim, tqp, dict(zip(params, x)))))
    mt.update(params=x, r=1, grid=ngrid, nfev=0, hit_maxiter=False, train_time=0.0)
    return mt


def run_qaoa(out, rs, lam_sel, restarts, size_filter=None, max_inst=None):
    from qiskit_aer import AerSimulator
    sim = AerSimulator(method="statevector")
    with open(os.path.join(out, "instances.json"), encoding="utf-8") as f:
        idata = json.load(f)
    path = os.path.join(out, "qaoa.json")
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        log(f"resuming: {len(data['runs'])} runs already in qaoa.json")
    else:
        data = dict(config=dict(rs=rs, restarts=restarts, shots=SHOTS, maxiter_rule="75*2r",
                                lambda_rule="lambda in {gmax+1, 1.5 gmax, 2 gmax, 3 gmax}", lam_sel=lam_sel),
                    runs=[])
    done = {(x["p"], x["m"], x["seed"], x["variant"], x["r"], x.get("lam_name")) for x in data["runs"]}
    t0 = time.time()
    counts_per_size = {}
    for idict in idata["instances"]:
        p, m = idict["p"], idict["m"]
        if size_filter and (p, m) not in size_filter:
            continue
        counts_per_size[(p, m)] = counts_per_size.get((p, m), 0) + 1
        if max_inst and counts_per_size[(p, m)] > max_inst:
            continue
        inst = inst_from_json(idict)
        st = idict["exact"]
        seed = inst["seed"]
        gmax = float(inst["gamma"].max())
        lams = []
        for name, fac in LAMBDA_FACTORS:
            if name in lam_sel:
                lams.append((name, gmax + 1 if fac is None else fac * gmax))
        jobs = [("penalty", r, name, lam) for (name, lam) in lams for r in rs]
        jobs += [("cp", r, None, None) for r in rs]
        jobs += [("cp_ablation", 1, None, None)]
        for (variant, r, lam_name, lam) in jobs:
            key = (p, m, seed, variant, r, lam_name)
            if key in done:
                continue
            ts = time.time()
            rng = np.random.default_rng([seed, p, m, r, sim_seed(variant, lam_name) % 1000])
            sk = (p, m, seed, variant, r, lam_name)
            if variant == "penalty":
                model = D.build_model(inst, "penalty", lam=lam)
                res = qaoa_run(model, st, r, sim, restarts, sk, rng)
            elif variant == "cp":
                model = D.build_model(inst, "cp")
                res = qaoa_run(model, st, r, sim, restarts, sk, rng)
            else:
                model = D.build_model(inst, "cp")
                res = ablation_run(model, st, sim, sk)
            res.update(p=p, m=m, seed=seed, variant=variant, lam_name=lam_name, lam=lam, qubits=model["n"])
            data["runs"].append(res)
            data["wall_clock_s"] = data.get("wall_clock_s", 0.0)  # placeholder, updated at end
            save_json(path, data)
            log(f"[{time.time()-t0:7.1f}s] ({p},{m}) seed {seed} {variant:11s} r={r} lam={lam_name} "
                f"feas={res['feasible_ratio']:.3f} Popt={res['p_opt']:.3f} (exact {res['p_opt_exact']:.3f}) "
                f"nfev={res['nfev']} hitmax={res['hit_maxiter']} [{time.time()-ts:.1f}s]")
    data["wall_clock_s"] = data.get("wall_clock_s", 0.0) + (time.time() - t0)
    save_json(path, data)
    log(f"qaoa stage done in {time.time()-t0:.1f}s")
    return data


# ----------------------------------------------------------------------------
# Stage 3: report
# ----------------------------------------------------------------------------
LBL = {"penalty": "Büntetőtagos (legjobb λ)", "cp": "Kényszermegőrző (XY)"}
COL = {"penalty": "#2a78d6", "cp": "#eb6834"}
INK, INK2, GRID, SURF = D.INK, D.INK2, D.GRID, D.SURF


def ms1(v):
    v = np.asarray([x for x in v if x is not None], dtype=float)
    if len(v) == 0:
        return "n/a"
    return f"{v.mean():.3f} ± {v.std(ddof=1) if len(v) > 1 else 0:.3f}"


def make_report(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    with open(os.path.join(out, "instances.json"), encoding="utf-8") as f:
        idata = json.load(f)
    with open(os.path.join(out, "classical.json"), encoding="utf-8") as f:
        cdata = json.load(f)
    qpath = os.path.join(out, "qaoa.json")
    qdata = json.load(open(qpath, encoding="utf-8")) if os.path.exists(qpath) else dict(runs=[], config={})
    runs = qdata["runs"]
    cr = cdata["runs"]
    sizes = [tuple(s) for s in idata["config"]["sizes"]]
    sizes = [s for s in sizes if any(c["p"] == s[0] and c["m"] == s[1] for c in cr)]
    rs = sorted({x["r"] for x in runs if x["variant"] == "cp"})
    lam_names = [n for n, _ in LAMBDA_FACTORS if any(x.get("lam_name") == n for x in runs)]

    def cls(p, m, key):
        return [c[key] for c in cr if c["p"] == p and c["m"] == m]

    def sel(p, m, variant, r, lam=None):
        return [x for x in runs if x["p"] == p and x["m"] == m and x["variant"] == variant and x["r"] == r
                and (lam is None or x["lam_name"] == lam)]

    def best_lam(p, m, r):
        """lambda with the highest mean P(opt) at this size and r (the choice favours the baseline)."""
        cands = [(np.mean([x["p_opt"] for x in sel(p, m, "penalty", r, n)]), n) for n in lam_names
                 if sel(p, m, "penalty", r, n)]
        return max(cands)[1] if cands else None

    def best_lam_size(p, m):
        """best lambda per size (by P(opt) averaged over instances and r) - used in the headline."""
        cands = [(np.mean([x["p_opt"] for x in runs if x["p"] == p and x["m"] == m and x["variant"] == "penalty"
                           and x["lam_name"] == n]), n) for n in lam_names
                 if any(x["p"] == p and x["m"] == m and x["variant"] == "penalty" and x["lam_name"] == n for x in runs)]
        return max(cands)[1] if cands else None

    # ---------- markdown
    L = ["# D2D QAOA, v2 példányok: eredmények\n"]
    cfg = idata["config"]
    L.append(f"Példánygenerátor: {cfg['quantisation']}; {cfg['gamma_rule']}; szűrés: {cfg['filter']}.\n")
    L.append(f"Optimumban elutasítás aránya: megtartott példányokon {idata['refusal_in_optimum_rate_kept']:.2f}, "
             f"az összes átvizsgált példányon {idata['refusal_in_optimum_rate_scanned']:.2f}. "
             "(Elutasít az optimum, ha nincs elutasítás nélküli optimális kiosztás.)\n")
    L.append("## Szűrési napló\n")
    L.append("| p | m | kipróbált seed | megtartott | elvetett: mohó optimális | elvetett: véletlen P(opt) > 0,02 | mindkettő | megtartott seedek |")
    L.append("|---|---|---|---|---|---|---|---|")
    for f_ in idata["filter_log"]:
        L.append(f"| {f_['p']} | {f_['m']} | {f_['tried']} | {f_['kept']} | {f_['rej_greedy_optimal']} | "
                 f"{f_['rej_p_rand']} | {f_['rej_both']} | {f_['seeds_kept']} |")
    L.append("\n## Klasszikus alapvonalak a megtartott példányokon\n")
    L.append("Átlag ± szórás (ddof=1) 5 példányon; arányok: a példányok hányadában találja el az optimumot.\n")
    L.append("| p | m | qubit | optimum (átl.) | optimális megoldások száma (átl.) | elutasít az optimum | mohó optimális | mohó+1-opt optimális | SA legjobb optimális | SA újraindítások találati aránya | véletlen érvényes P(opt) | véletlen elutasítás nélkül P(opt) | egyenletes 2^n bitmintán P(opt) | véletlen érvényes: átl. rel. többletköltség |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for (p, m) in sizes:
        ex = [i["exact"] for i in idata["instances"] if i["p"] == p and i["m"] == m]
        L.append(f"| {p} | {m} | {p*(m+1)} | {np.mean([e['opt'] for e in ex]):.2f} | {np.mean([e['n_opt'] for e in ex]):.2f} | "
                 f"{np.mean([e['opt_refuses'] for e in ex]):.2f} | {np.mean(cls(p,m,'greedy_optimal')):.2f} | "
                 f"{np.mean(cls(p,m,'greedy_1opt_optimal')):.2f} | {np.mean(cls(p,m,'sa_best_optimal')):.2f} | "
                 f"{ms1(cls(p,m,'sa_restart_hit_rate'))} | {ms1([e['p_rand_feasible'] for e in ex])} | "
                 f"{ms1([e['p_rand_norefuse'] for e in ex])} | {ms1([e['p_rand_all_bitstrings'] for e in ex])} | "
                 f"{ms1([e['mean_rel_excess_random'] for e in ex])} |")
    L.append("\nA mohó költség az optimumhoz képest (átlagos relatív többlet):\n")
    L.append("| p | m | mohó | mohó+1-opt | SA legjobb |")
    L.append("|---|---|---|---|---|")
    for (p, m) in sizes:
        cc = [c for c in cr if c["p"] == p and c["m"] == m]
        rel = lambda key: ms1([(c[key] - c["opt"]) / c["opt"] for c in cc])
        L.append(f"| {p} | {m} | {rel('greedy_cost')} | {rel('greedy_1opt_cost')} | {rel('sa_best')} |")

    metric_cols = [("feasible_ratio", "érvényes"), ("p_opt", "P(opt)"), ("p_opt_given_feasible", "P(opt ∣ érvényes)"),
                   ("mean_rel_excess", "átl. rel. többletköltség (érvényes mintákon)"), ("quality", "minőség (régi)")]
    if runs:
        L.append("\n## QAOA (ideális statevektor, 4096 minta); minden r, átlag ± szórás (ddof=1) 5 példányon\n")
        L.append("COBYLA, 3 újraindítás, maxiter = 75·2r. A büntetőtagos változatnál minden λ külön sorban; "
                 "a λ-választás a fejléc táblában mérettől függően a legjobb átlagos P(opt)-ú (a referenciának kedvez).\n")
        hdr = "| p | m | r | változat | λ | " + " | ".join(n for _, n in metric_cols) + " | nfev (átl.) | maxiter elérve |"
        L.append(hdr)
        L.append("|" + "---|" * (hdr.count("|") - 1))
        for (p, m) in sizes:
            for r in rs:
                rows = [("penalty", n) for n in lam_names] + [("cp", None)]
                for variant, n in rows:
                    s_ = sel(p, m, variant, r, n)
                    if not s_:
                        continue
                    gm = np.mean([max(i["gamma"]) for i in idata["instances"] if i["p"] == p and i["m"] == m])
                    L.append(f"| {p} | {m} | {r} | {'Büntetőtagos' if variant=='penalty' else 'Kényszermegőrző'} | "
                             f"{n or '-'} | " + " | ".join(ms1([x[k] for x in s_]) for k, _ in metric_cols) +
                             f" | {np.mean([x['nfev'] for x in s_]):.0f} | {sum(x['hit_maxiter'] for x in s_)}/{len(s_)} |")
        L.append("\n### Fejléc: büntetőtagos legjobb λ (mérettel) vs. kényszermegőrző vs. alapvonalak, P(opt)\n")
        L.append("| p | m | r | büntető (legjobb λ) | KM | KM ablació (γ=0, r=1) | mohó | mohó+1-opt | SA újraind. találat | véletlen érvényes | véletlen elut. nélkül | 2^n bitminta |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for (p, m) in sizes:
            bl = best_lam_size(p, m)
            ab = [x for x in runs if x["p"] == p and x["m"] == m and x["variant"] == "cp_ablation"]
            ex = [i["exact"] for i in idata["instances"] if i["p"] == p and i["m"] == m]
            for r in rs:
                pe = sel(p, m, "penalty", r, bl)
                cp = sel(p, m, "cp", r)
                L.append(f"| {p} | {m} | {r} | {ms1([x['p_opt'] for x in pe])} (λ={bl}) | {ms1([x['p_opt'] for x in cp])} | "
                         f"{ms1([x['p_opt'] for x in ab]) if r == 1 else '-'} | "
                         f"{np.mean(cls(p,m,'greedy_optimal')):.2f} | {np.mean(cls(p,m,'greedy_1opt_optimal')):.2f} | "
                         f"{ms1(cls(p,m,'sa_restart_hit_rate'))} | {ms1([e['p_rand_feasible'] for e in ex])} | "
                         f"{ms1([e['p_rand_norefuse'] for e in ex])} | {ms1([e['p_rand_all_bitstrings'] for e in ex])} |")
        ab_all = [x for x in runs if x["variant"] == "cp_ablation"]
        if ab_all:
            L.append("\n### Ablació: kényszermegőrző, γ=0 (csak keverő), r=1, β rácson\n")
            L.append("| p | m | érvényes | P(opt) | P(opt) pontosan | véletlen érvényes P(opt) |")
            L.append("|---|---|---|---|---|---|")
            for (p, m) in sizes:
                ab = [x for x in ab_all if x["p"] == p and x["m"] == m]
                ex = [i["exact"] for i in idata["instances"] if i["p"] == p and i["m"] == m]
                if ab:
                    L.append(f"| {p} | {m} | {ms1([x['feasible_ratio'] for x in ab])} | {ms1([x['p_opt'] for x in ab])} | "
                             f"{ms1([x['p_opt_exact'] for x in ab])} | {ms1([e['p_rand_feasible'] for e in ex])} |")
    with open(os.path.join(out, "eredmenyek_v2.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")

    # ---------- plots
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "text.color": INK,
                         "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2})

    def style(ax, title):
        ax.set_facecolor(SURF)
        ax.set_title(title, fontsize=10, color=INK)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    if runs:
        # plot 1: P(opt), QAOA vs baselines, per size and r
        fig, ax = plt.subplots(figsize=(11.5, 4.8), facecolor=SURF)
        groups = [(p, m, r) for (p, m) in sizes for r in rs]
        x = np.arange(len(groups))
        bw = 0.38
        for vi, v in enumerate(("penalty", "cp")):
            mu, sd = [], []
            for (p, m, r) in groups:
                a = [q["p_opt"] for q in sel(p, m, v, r, best_lam_size(p, m) if v == "penalty" else None)]
                mu.append(np.mean(a) if a else 0)
                sd.append(np.std(a, ddof=1) if len(a) > 1 else 0)
            ax.bar(x + (vi - 0.5) * (bw + 0.02), mu, bw, yerr=sd, color=COL[v], edgecolor=SURF, linewidth=2,
                   error_kw=dict(ecolor=INK2, lw=1, capsize=3))
        base_style = [("greedy_optimal", "Mohó (optimális példányok aránya)", "s", "#6250d6"),
                      ("greedy_1opt_optimal", "Mohó + 1-opt (optimális példányok aránya)", "^", "#1baf7a"),
                      ("sa_restart_hit_rate", "Szimulált hűtés (újraindítások találati aránya)", "o", "#eda100")]
        for key, lab, mk, col in base_style:
            ax.plot(x, [np.mean(cls(p, m, key)) for (p, m, r) in groups], mk, color=col, ms=7, ls="none",
                    mec=INK, mew=0.6, label=lab, zorder=5)
        for key, lab, ls in [("p_rand_feasible", "Véletlen érvényes (elutasítással)", "--"),
                             ("p_rand_norefuse", "Véletlen elutasítás nélkül", ":")]:
            for gi, (p, m, r) in enumerate(groups):
                ex = [i["exact"][key] for i in idata["instances"] if i["p"] == p and i["m"] == m]
                ax.plot([gi - 0.45, gi + 0.45], [np.mean(ex)] * 2, color=INK, lw=1.4, ls=ls, zorder=4)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{p},{m} ({p*(m+1)} q)\nr={r}" for p, m, r in groups], fontsize=8)
        ax.set_ylim(0, 1.05)
        style(ax, "Az optimum megtalálása: QAOA P(opt) és klasszikus alapvonalak")
        hs = [Patch(color=COL["penalty"], label="QAOA büntetőtagos P(opt) (legjobb λ mérettel)"),
              Patch(color=COL["cp"], label="QAOA kényszermegőrző P(opt)")]
        hs += [Line2D([], [], marker=mk, color=col, ls="none", mec=INK, label=lab) for _, lab, mk, col in base_style]
        hs += [Line2D([], [], color=INK, ls="--", label="Véletlen érvényes P(opt)"),
               Line2D([], [], color=INK, ls=":", label="Véletlen elutasítás nélkül P(opt)")]
        fig.legend(handles=hs, loc="upper center", ncol=3, frameon=False, fontsize=8)
        fig.text(0.5, 0.005, "Átlag ± szórás (ddof=1) 5 példányon; a QAOA-oszlopok a mintákra vonatkoznak (4096 mérés); "
                 "az alapvonal-jelölők példányok arányai.", ha="center", fontsize=8, color=INK2)
        fig.tight_layout(rect=(0, 0.04, 1, 0.84))
        fig.savefig(os.path.join(out, "p_opt_osszehasonlitas.png"), dpi=160, facecolor=SURF)
        plt.close(fig)

        # plot 2: feasible, P(opt|feasible), mean relative excess
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), facecolor=SURF)
        for ax, (key, title) in zip(axes, [("feasible_ratio", "Érvényes minták aránya"),
                                           ("p_opt_given_feasible", "P(opt ∣ érvényes)"),
                                           ("mean_rel_excess", "Átl. relatív többletköltség (érvényes mintákon)")]):
            for vi, v in enumerate(("penalty", "cp")):
                mu, sd = [], []
                for (p, m, r) in groups:
                    a = [q[key] for q in sel(p, m, v, r, best_lam_size(p, m) if v == "penalty" else None)
                         if q[key] is not None]
                    mu.append(np.mean(a) if a else 0)
                    sd.append(np.std(a, ddof=1) if len(a) > 1 else 0)
                ax.bar(x + (vi - 0.5) * (bw + 0.02), mu, bw, yerr=sd, color=COL[v], edgecolor=SURF, linewidth=2,
                       error_kw=dict(ecolor=INK2, lw=1, capsize=3))
            if key == "p_opt_given_feasible":
                for gi, (p, m, r) in enumerate(groups):
                    ex = np.mean([i["exact"]["p_rand_feasible"] for i in idata["instances"] if i["p"] == p and i["m"] == m])
                    ax.plot([gi - 0.45, gi + 0.45], [ex] * 2, color=INK, lw=1.4, ls="--", zorder=5)
            if key == "mean_rel_excess":
                for gi, (p, m, r) in enumerate(groups):
                    ex = np.mean([i["exact"]["mean_rel_excess_random"] for i in idata["instances"] if i["p"] == p and i["m"] == m])
                    ax.plot([gi - 0.45, gi + 0.45], [ex] * 2, color=INK, lw=1.4, ls="--", zorder=5)
                cc = [(np.mean([(c["greedy_cost"] - c["opt"]) / c["opt"] for c in cr if c["p"] == p and c["m"] == m]))
                      for (p, m, r) in groups]
                ax.plot(x, cc, "s", color="#6250d6", ms=6, mec=INK, mew=0.6, zorder=6)
            ax.set_xticks(x)
            ax.set_xticklabels([f"{p},{m}\nr={r}" for p, m, r in groups], fontsize=8)
            style(ax, title)
            if key != "mean_rel_excess":
                ax.set_ylim(0, 1.05)
        hs = [Patch(color=COL["penalty"], label=LBL["penalty"]), Patch(color=COL["cp"], label=LBL["cp"]),
              Line2D([], [], color=INK, ls="--", label="Véletlen érvényes kiosztás"),
              Line2D([], [], marker="s", color="#6250d6", ls="none", mec=INK, label="Mohó (többletköltség panel)")]
        fig.legend(handles=hs, loc="upper center", ncol=4, frameon=False, fontsize=8.5)
        fig.tight_layout(rect=(0, 0, 1, 0.92))
        fig.savefig(os.path.join(out, "minoseg_reszletek.png"), dpi=160, facecolor=SURF)
        plt.close(fig)

        # plot 3: lambda sweep
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), facecolor=SURF)
        lx = np.arange(len(lam_names))
        cols = ["#2a78d6", "#eb6834", "#1baf7a"]
        for ax, (key, title) in zip(axes, [("feasible_ratio", "Érvényes minták aránya"), ("p_opt", "P(opt)")]):
            for si, (p, m) in enumerate(sizes):
                for ri, r in enumerate(rs):
                    mu = [np.mean([q[key] for q in sel(p, m, "penalty", r, n)]) if sel(p, m, "penalty", r, n) else np.nan
                          for n in lam_names]
                    ax.plot(lx, mu, marker="o", ms=5, lw=1.6, color=cols[si % 3], alpha=[0.45, 0.7, 1.0][ri % 3],
                            ls=["-", "--", ":"][ri % 3])
            ax.set_xticks(lx)
            ax.set_xticklabels(lam_names, fontsize=8)
            ax.set_xlabel("büntetősúly λ")
            ax.set_ylim(0, 1.05)
            style(ax, title)
        hs = [Line2D([], [], color=cols[si % 3], marker="o", label=f"p={p}, m={m}") for si, (p, m) in enumerate(sizes)]
        hs += [Line2D([], [], color=INK2, ls=["-", "--", ":"][ri % 3], label=f"r={r}") for ri, r in enumerate(rs)]
        fig.legend(handles=hs, loc="upper center", ncol=len(hs), frameon=False, fontsize=8)
        fig.tight_layout(rect=(0, 0, 1, 0.9))
        fig.savefig(os.path.join(out, "lambda_pasztazas.png"), dpi=160, facecolor=SURF)
        plt.close(fig)
    log("v2 report written to", out)


# ----------------------------------------------------------------------------
# Self-tests
# ----------------------------------------------------------------------------
def selftest():
    D.selftest()
    inst = make_instance_v2(4, 2, 3)
    p, m = inst["p"], inst["m"]
    assert inst["beta"].shape == (p, p, m) and inst["gamma"].shape == (p,)
    assert inst["beta"].min() == 0 and inst["beta"][inst["beta"] > 0].min() >= 1 and inst["beta"].max() <= QLEV
    assert (inst["gamma"] >= GAMMA_MULT[0] * QLEV).all() and (inst["gamma"] <= GAMMA_MULT[1] * QLEV).all()
    # v2 test A: QUBO diag == brute-force assignment cost on every feasible bitstring
    n = p * (m + 1)
    bits = D.all_bits(n)
    mdl = D.build_model(inst, "cp")
    feas_idx = np.nonzero(mdl["feas"])[0]
    assert len(feas_idx) == (m + 1) ** p
    for b in feas_idx:
        a = [int(np.argmax(bits[b, k * (m + 1):(k + 1) * (m + 1)])) for k in range(p)]
        assert abs(mdl["truecost"][b] - D.assign_cost(inst, a)) < 1e-9
    # vectorised enumeration == assign_cost; penalty QUBO minimum (lambda > gamma_max) is the feasible optimum
    A = all_assignments(p, m)
    assert np.allclose(all_costs(inst, A), [D.assign_cost(inst, a) for a in A])
    st = exact_stats(inst)
    pm = D.build_model(inst, "penalty", lam=3 * inst["gamma"].max())
    assert abs(pm["diag"].min() - st["opt"]) < 1e-9 and pm["feas"][pm["diag"].argmin()]
    # classical baselines never beat the optimum
    cb = classical_baselines(inst, st)
    assert cb["greedy_cost"] >= st["opt"] and cb["greedy_1opt_cost"] <= cb["greedy_cost"] and cb["sa_best"] >= st["opt"]
    log("v2 selftest A OK: v2 QUBO diag == brute-force assignment cost on all 81 feasible bitstrings; "
        "penalty minimum (3*gmax) == enumerated optimum")
    # v2 test B: CP feasibility exactly preserved
    from qiskit_aer import AerSimulator
    sim = AerSimulator(method="statevector")
    params, tqp, _ = prep_circuits(mdl, 2, sim)
    rng = np.random.default_rng(5)
    pr = D.get_probs(sim, tqp, dict(zip(params, rng.uniform(0, 2 * math.pi, len(params)))))
    pf = pr[mdl["feas"]].sum()
    assert abs(pf - 1) < 1e-9, pf
    log(f"v2 selftest B OK: CP feasible probability on a v2 instance (4,2), r=2: {pf:.12f}")
    log("V2 SELFTESTS PASSED")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--instances", action="store_true")
    ap.add_argument("--qaoa", action="store_true")
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--sizes", default=None, help="e.g. 4,2;5,2  (default: all v2 sizes; only for --qaoa/--instances)")
    ap.add_argument("--restarts", type=int, default=3)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = args.out or os.path.join(HERE, "results_v2_quick" if args.quick else "results_v2")
    os.makedirs(out, exist_ok=True)
    sizes = SIZES_V2
    if args.sizes:
        sizes = [tuple(int(v) for v in s.split(",")) for s in args.sizes.split(";")]
    if args.selftest:
        selftest()
        return
    if args.quick:
        selftest()
        run_instances(out, [(4, 2)], 2)
        run_qaoa(out, [1, 2], ["gmax+1", "2gmax"], args.restarts)
        make_report(out)
        return
    if not (args.instances or args.qaoa or args.report):
        ap.error("choose one of --selftest --instances --qaoa --report --quick")
    if args.instances:
        run_instances(out, sizes, N_KEEP)
    if args.qaoa:
        run_qaoa(out, [1, 2, 3], [n for n, _ in LAMBDA_FACTORS], args.restarts,
                 size_filter=set(sizes) if args.sizes else None)
    if args.report:
        make_report(out)


if __name__ == "__main__":
    main()
