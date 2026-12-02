#!/usr/bin/env python
"""Better training for CP-QAOA on the v2 instances (CVaR, linear ramp, INTERP, parameter transfer).

Imports from d2d_qaoa.py (v1 core) and d2d_v2.py. Reads results_v2/ (never writes there).

The constraint-preserving circuit lives entirely in the one-hot (feasible) subspace, of dimension
(m+1)^p (729 for 18 qubits). `CPSim` simulates it exactly in that subspace with numpy; it is validated
against the Aer statevector of the real circuit in the self-test (probabilities agree to 1e-9 on all three
sizes). The penalty variant needs the full 2^n space and still uses Aer.

Usage:
    python d2d_train.py --selftest
    python d2d_train.py --e1 [--part cp|penalty]
    python d2d_train.py --e2 [--part lr|interp]
    python d2d_train.py --e3
    python d2d_train.py --side
    python d2d_train.py --report
    python d2d_train.py --quick        # all stages, 2 sizes x 2 instances, reduced r -> results_train_quick
"""
import argparse
import json
import math
import os
import sys
import time
import zlib

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
from d2d_qaoa import log, save_json  # noqa: E402

V2DIR = os.path.join(HERE, "results_v2")
SHOTS = 4096
E1_RS = [1, 2, 3]
LR_RS = [1, 2, 3, 4, 6, 8]
INTERP_RMAX = 6
OBJECTIVES = [("energy", None), ("cvar0.25", 0.25), ("cvar0.1", 0.1)]
SIZES = [(4, 2), (5, 2), (6, 2)]


def seed_of(*key):
    return zlib.crc32("|".join(str(k) for k in key).encode()) % (2 ** 31)


# ----------------------------------------------------------------------------
# CVaR, LR schedule, INTERP
# ----------------------------------------------------------------------------
def cvar_sorted(ps, es, alpha):
    """CVaR_alpha of an energy distribution given probabilities ps and energies es sorted by energy ascending:
    mean energy over the lowest-energy alpha probability mass."""
    cum = np.cumsum(ps)
    k = int(np.searchsorted(cum, alpha, side="left"))
    k = min(k, len(ps) - 1)
    prev = cum[k - 1] if k > 0 else 0.0
    return float((np.dot(ps[:k], es[:k]) + (alpha - prev) * es[k]) / alpha)


def cvar_bruteforce(ps, es, alpha):
    pairs = sorted(zip(es, ps), key=lambda t: t[0])
    need, tot = alpha, 0.0
    for e, p in pairs:
        take = min(p, need)
        tot += take * e
        need -= take
        if need <= 1e-15:
            break
    return tot / alpha


def lr_params(dg, db, r):
    """Linear-ramp schedule: gamma_l = dg (l-0.5)/r, beta_l = db (1-(l-0.5)/r); x = [gammas, betas]."""
    ls = (np.arange(1, r + 1) - 0.5) / r
    return np.concatenate([dg * ls, db * (1 - ls)])


def interp_params(x, r):
    """Zhou et al. INTERP: depth-r optimum x=[gammas, betas] -> initial guess for depth r+1."""
    def one(v):
        v = np.concatenate([[0.0], v, [0.0]])  # v[0] and v[r+1] are the zero padding
        return np.array([((i - 1) / r) * v[i - 1] + ((r - i + 1) / r) * v[i] for i in range(1, r + 2)])
    return np.concatenate([one(x[:r]), one(x[r:])])


# ----------------------------------------------------------------------------
# Exact simulation of the CP circuit in the feasible subspace
# ----------------------------------------------------------------------------
class CPSim:
    def __init__(self, inst, st=None):
        p, m = inst["p"], inst["m"]
        s = m + 1
        self.p, self.m, self.s, self.inst = p, m, s, inst
        A = V.all_assignments(p, m)
        self.A = A
        self.c = V.all_costs(inst, A)
        const, h, Q = D.build_qubo(inst, False)
        _, hz, J = D.to_ising(const, h, Q)
        self.scale = max(np.abs(hz).max(), max((abs(v) for v in J.values()), default=0.0))
        self.edges = D.ring_edges(s)
        self.psi0 = np.ones(s ** p, dtype=complex) / math.sqrt(s ** p)
        self.order = np.argsort(self.c, kind="stable")
        self.cs = self.c[self.order]
        self.st = st or V.exact_stats(inst)
        self.is_opt = self.c == self.st["opt"]
        # bit index of every assignment in the 2^n basis of the real circuit (qubit k*s + a_k set)
        self.bit_index = (1 << (np.arange(p)[None, :] * s + A)).sum(1)

    def mixer(self, beta, exact):
        s = self.s
        if exact:  # exp(-i beta H1), H1 = single-excitation block of sum_edges (XX+YY) = 2 * ring adjacency
            H1 = np.zeros((s, s))
            for a, b in self.edges:
                H1[a, b] += 2
                H1[b, a] += 2
            return expm(-1j * beta * H1)
        M = np.eye(s, dtype=complex)  # sequential rxx(2b) ryy(2b) per edge, as in the circuit
        for a, b in self.edges:
            E = np.eye(s, dtype=complex)
            E[a, a] = E[b, b] = math.cos(2 * beta)
            E[a, b] = E[b, a] = -1j * math.sin(2 * beta)
            M = E @ M
        return M

    def probs(self, x, exact=False):
        r = len(x) // 2
        g, b = x[:r], x[r:]
        psi = self.psi0.copy()
        for l in range(r):
            psi = psi * np.exp(-1j * g[l] * self.c / self.scale)
            M = self.mixer(b[l], exact)
            t = psi.reshape((self.s,) * self.p)
            for ax in range(self.p):
                t = np.moveaxis(np.tensordot(M, t, axes=([1], [ax])), 0, ax)
            psi = t.reshape(-1)
        return psi.real ** 2 + psi.imag ** 2

    def objective(self, kind):
        if kind == "energy":
            return lambda pr: float(pr @ self.c)
        alpha = dict(OBJECTIVES)[kind]
        return lambda pr: cvar_sorted(pr[self.order], self.cs, alpha)

    def metrics(self, pr, key):
        opt = self.st["opt"]
        rel = (self.c - opt) / opt
        pr = pr / pr.sum()
        counts = np.random.default_rng(seed_of(*key)).multinomial(SHOTS, pr)
        po, pe = float(pr[self.is_opt].sum()), float(pr @ rel)
        so, se = counts[self.is_opt].sum() / SHOTS, float(counts @ rel) / SHOTS
        return dict(feasible_exact=1.0, p_opt_exact=po, p_opt_given_feasible_exact=po, mean_rel_excess_exact=pe,
                    feasible_shot=1.0, p_opt_shot=float(so), p_opt_given_feasible_shot=float(so),
                    mean_rel_excess_shot=se)


def full_space_metrics(model, st, pr, key):
    """Same metrics for the 2^n basis (penalty variant). Shots drawn from the exact probabilities."""
    opt = st["opt"]
    feas, c = model["feas"], model["truecost"]
    pr = pr / pr.sum()
    is_opt = feas & np.isclose(c, opt)
    rel = np.where(feas, (c - opt) / opt, 0.0)
    counts = np.random.default_rng(seed_of(*key)).multinomial(SHOTS, pr)
    out = {}
    for tag, w in (("exact", pr), ("shot", counts / SHOTS)):
        pf = float(w[feas].sum())
        po = float(w[is_opt].sum())
        out[f"feasible_{tag}"] = pf
        out[f"p_opt_{tag}"] = po
        out[f"p_opt_given_feasible_{tag}"] = po / pf if pf > 0 else None
        out[f"mean_rel_excess_{tag}"] = float(w @ rel) / pf if pf > 0 else None
    return out


def cobyla_multi(fun, x0s, maxiter):
    best, nfev, hit = None, 0, False
    for x0 in x0s:
        res = minimize(fun, x0, method="COBYLA", options=dict(maxiter=maxiter))
        nfev += int(res.nfev)
        hit = hit or res.nfev >= maxiter
        if best is None or res.fun < best.fun:
            best = res
    return np.asarray(best.x), float(best.fun), int(nfev), bool(hit)


# ----------------------------------------------------------------------------
# Data access
# ----------------------------------------------------------------------------
def load_v2():
    with open(os.path.join(V2DIR, "instances.json"), encoding="utf-8") as f:
        idata = json.load(f)
    with open(os.path.join(V2DIR, "classical.json"), encoding="utf-8") as f:
        cdata = json.load(f)
    with open(os.path.join(V2DIR, "qaoa.json"), encoding="utf-8") as f:
        qdata = json.load(f)
    return idata, cdata, qdata


def instances_of(idata, size, n=None):
    out = [i for i in idata["instances"] if (i["p"], i["m"]) == tuple(size)]
    return out[:n] if n else out


def best_lambda_names(qdata):
    """v2 rule: lambda with the best mean shot P(opt) per size (over instances and r)."""
    res = {}
    for (p, m) in SIZES:
        c = []
        for name, _ in V.LAMBDA_FACTORS:
            a = [x["p_opt"] for x in qdata["runs"] if x["p"] == p and x["m"] == m and x["variant"] == "penalty"
                 and x["lam_name"] == name]
            if a:
                c.append((np.mean(a), name))
        if c:
            res[(p, m)] = max(c)[1]
    return res


class Store:
    """Incremental JSON store of rows with simple resume."""

    def __init__(self, path, meta):
        self.path = path
        self.data = dict(meta=meta, rows=[])
        if os.path.exists(path):
            with open(path, encoding="utf-8") as f:
                self.data = json.load(f)
            log(f"resuming {os.path.basename(path)}: {len(self.data['rows'])} rows")
        self.done = {self.key(r) for r in self.data["rows"]}

    @staticmethod
    def key(r):
        return (r["p"], r["m"], r["seed"], r["strategy"], r["objective"], r["r"])

    def has(self, **k):
        return (k["p"], k["m"], k["seed"], k["strategy"], k["objective"], k["r"]) in self.done

    def add(self, row):
        self.data["rows"].append(row)
        self.done.add(self.key(row))
        save_json(self.path, self.data)


def fmt_row(row):
    return (f"({row['p']},{row['m']}) seed {row['seed']} {row['strategy']:12s} {row['objective']:9s} r={row['r']} "
            f"Popt={row['p_opt_exact']:.4f} (shot {row['p_opt_shot']:.4f}) nfev={row['nfev']} "
            f"hit={row['hit_maxiter']} [{row['train_time']:.1f}s]")


# ----------------------------------------------------------------------------
# E1: objectives
# ----------------------------------------------------------------------------
def run_e1_cp(out, sizes, n_inst, rs):
    idata, cdata, qdata = load_v2()
    store = Store(os.path.join(out, "e1_cp.json"), dict(rs=rs, restarts=3, maxiter_rule="75*2r",
                                                        objectives=[o for o, _ in OBJECTIVES]))
    t0 = time.time()
    for size in sizes:
        for idict in instances_of(idata, size, n_inst):
            inst = V.inst_from_json(idict)
            p, m, seed = inst["p"], inst["m"], inst["seed"]
            sim = CPSim(inst, idict["exact"])
            # v2 energy-trained reference: stored Aer-trained params evaluated exactly
            for r in rs:
                v2 = next(x for x in qdata["runs"] if (x["p"], x["m"], x["seed"], x["variant"], x["r"]) == (p, m, seed, "cp", r))
                if not store.has(p=p, m=m, seed=seed, strategy="cp_energy_v2", objective="energy", r=r):
                    x = np.array(v2["params"])
                    row = dict(p=p, m=m, seed=seed, strategy="cp_energy_v2", objective="energy", r=r, params=list(x),
                               nfev=v2["nfev"], hit_maxiter=v2["hit_maxiter"], train_time=v2["train_time"],
                               maxiter=v2["maxiter"], note="params trained in v2 with Aer; metrics recomputed exactly")
                    row.update(sim.metrics(sim.probs(x), (p, m, seed, "v2", r)))
                    store.add(row)
            for r in rs:
                rng = np.random.default_rng([seed, p, m, r, 101])
                x0s = [rng.uniform(0, math.pi, 2 * r) for _ in range(3)]   # same inits for all objectives
                for obj, _ in OBJECTIVES:
                    if store.has(p=p, m=m, seed=seed, strategy="cp_full", objective=obj, r=r):
                        continue
                    f = sim.objective(obj)
                    ts = time.time()
                    x, fv, nfev, hit = cobyla_multi(lambda z: f(sim.probs(z)), x0s, 75 * 2 * r)
                    row = dict(p=p, m=m, seed=seed, strategy="cp_full", objective=obj, r=r, params=list(x),
                               train_obj=fv, nfev=nfev, hit_maxiter=hit, maxiter=75 * 2 * r,
                               train_time=time.time() - ts)
                    row.update(sim.metrics(sim.probs(x), (p, m, seed, "cp_full", obj, r)))
                    store.add(row)
                    log(f"[{time.time()-t0:6.1f}s] " + fmt_row(row))
    log(f"E1 (CP) done in {time.time()-t0:.1f}s")


def run_e1_penalty(out, sizes, n_inst, rs):
    from qiskit_aer import AerSimulator
    aer = AerSimulator(method="statevector")
    idata, cdata, qdata = load_v2()
    lam_names = best_lambda_names(qdata)
    store = Store(os.path.join(out, "e1_penalty.json"),
                  dict(rs=rs, restarts=3, maxiter_rule="75*2r", objective="cvar0.1",
                       lambda_per_size={f"{p},{m}": n for (p, m), n in lam_names.items()}))
    t0 = time.time()
    facs = dict(V.LAMBDA_FACTORS)
    for size in sizes:
        lam_name = lam_names[tuple(size)]
        for idict in instances_of(idata, size, n_inst):
            inst = V.inst_from_json(idict)
            p, m, seed = inst["p"], inst["m"], inst["seed"]
            st = idict["exact"]
            gmax = float(inst["gamma"].max())
            lam = gmax + 1 if facs[lam_name] is None else facs[lam_name] * gmax
            model = D.build_model(inst, "penalty", lam=lam)
            order = np.argsort(model["diag"], kind="stable")
            es = model["diag"][order]
            for r in rs:
                params, tqp, _ = V.prep_circuits(model, r, aer)

                def probs(z):
                    return D.get_probs(aer, tqp, dict(zip(params, z)))
                v2 = next(x for x in qdata["runs"] if (x["p"], x["m"], x["seed"], x["variant"], x["r"], x["lam_name"])
                          == (p, m, seed, "penalty", r, lam_name))
                if not store.has(p=p, m=m, seed=seed, strategy="pen_energy_v2", objective="energy", r=r):
                    x = np.array(v2["params"])
                    row = dict(p=p, m=m, seed=seed, strategy="pen_energy_v2", objective="energy", r=r, lam_name=lam_name,
                               params=list(x), nfev=v2["nfev"], hit_maxiter=v2["hit_maxiter"],
                               train_time=v2["train_time"], maxiter=v2["maxiter"])
                    row.update(full_space_metrics(model, st, probs(x), (p, m, seed, "pen_v2", r)))
                    store.add(row)
                if store.has(p=p, m=m, seed=seed, strategy="pen_full", objective="cvar0.1", r=r):
                    continue
                rng = np.random.default_rng([seed, p, m, r, 303])
                x0s = [rng.uniform(0, math.pi, 2 * r) for _ in range(3)]
                ts = time.time()
                x, fv, nfev, hit = cobyla_multi(lambda z: cvar_sorted(probs(z)[order], es, 0.1), x0s, 75 * 2 * r)
                row = dict(p=p, m=m, seed=seed, strategy="pen_full", objective="cvar0.1", r=r, lam_name=lam_name,
                           params=list(x), train_obj=fv, nfev=nfev, hit_maxiter=hit, maxiter=75 * 2 * r,
                           train_time=time.time() - ts)
                row.update(full_space_metrics(model, st, probs(x), (p, m, seed, "pen_full", r)))
                store.add(row)
                log(f"[{time.time()-t0:6.1f}s] " + fmt_row(row) + f" lam={lam_name}")
    log(f"E1 (penalty) done in {time.time()-t0:.1f}s")


# ----------------------------------------------------------------------------
# E2: LR-QAOA and INTERP
# ----------------------------------------------------------------------------
def run_e2_lr(out, sizes, n_inst, rs):
    idata, _, _ = load_v2()
    store = Store(os.path.join(out, "e2_lr.json"), dict(rs=rs, restarts=5, maxiter=150))
    t0 = time.time()
    for size in sizes:
        for idict in instances_of(idata, size, n_inst):
            inst = V.inst_from_json(idict)
            p, m, seed = inst["p"], inst["m"], inst["seed"]
            sim = CPSim(inst, idict["exact"])
            for r in rs:
                rng = np.random.default_rng([seed, p, m, r, 202])
                x0s = [rng.uniform(0, math.pi, 2) for _ in range(5)]
                for obj in ("energy", "cvar0.1"):
                    if store.has(p=p, m=m, seed=seed, strategy="cp_lr", objective=obj, r=r):
                        continue
                    f = sim.objective(obj)
                    ts = time.time()
                    th, fv, nfev, hit = cobyla_multi(lambda z: f(sim.probs(lr_params(z[0], z[1], r))), x0s, 150)
                    x = lr_params(th[0], th[1], r)
                    row = dict(p=p, m=m, seed=seed, strategy="cp_lr", objective=obj, r=r, theta=list(th),
                               params=list(x), train_obj=fv, nfev=nfev, hit_maxiter=hit, maxiter=150,
                               train_time=time.time() - ts)
                    row.update(sim.metrics(sim.probs(x), (p, m, seed, "cp_lr", obj, r)))
                    store.add(row)
                    log(f"[{time.time()-t0:6.1f}s] " + fmt_row(row))
    log(f"E2 (LR) done in {time.time()-t0:.1f}s")


def choose_objective(out):
    """Objective with the highest mean exact P(opt) over all CP rows of E1 (all sizes, all r)."""
    with open(os.path.join(out, "e1_cp.json"), encoding="utf-8") as f:
        rows = [r for r in json.load(f)["rows"] if r["strategy"] == "cp_full"]
    sc = {o: np.mean([r["p_opt_exact"] for r in rows if r["objective"] == o]) for o, _ in OBJECTIVES}
    return max(sc, key=sc.get), sc


def run_e2_interp(out, sizes, n_inst, rmax):
    idata, _, _ = load_v2()
    obj, sc = choose_objective(out)
    log(f"INTERP objective (best mean exact P(opt) in E1): {obj}  {sc}")
    store = Store(os.path.join(out, "e2_interp.json"), dict(rmax=rmax, objective=obj, e1_scores=sc,
                                                           maxiter_rule="100*2r", init="interp(prev) + 1 random"))
    t0 = time.time()
    for size in sizes:
        for idict in instances_of(idata, size, n_inst):
            inst = V.inst_from_json(idict)
            p, m, seed = inst["p"], inst["m"], inst["seed"]
            sim = CPSim(inst, idict["exact"])
            f = sim.objective(obj)
            prev = None
            for r in range(1, rmax + 1):
                rng = np.random.default_rng([seed, p, m, r, 404])
                if prev is None:
                    x0s = [rng.uniform(0, math.pi, 2 * r) for _ in range(2)]
                else:
                    x0s = [interp_params(prev, r - 1), rng.uniform(0, math.pi, 2 * r)]
                ts = time.time()
                x, fv, nfev, hit = cobyla_multi(lambda z: f(sim.probs(z)), x0s, 100 * 2 * r)
                prev = x
                if store.has(p=p, m=m, seed=seed, strategy="cp_interp", objective=obj, r=r):
                    continue
                row = dict(p=p, m=m, seed=seed, strategy="cp_interp", objective=obj, r=r, params=list(x),
                           train_obj=fv, nfev=nfev, hit_maxiter=hit, maxiter=100 * 2 * r, train_time=time.time() - ts)
                row.update(sim.metrics(sim.probs(x), (p, m, seed, "cp_interp", obj, r)))
                store.add(row)
                log(f"[{time.time()-t0:6.1f}s] " + fmt_row(row))
    log(f"E2 (INTERP) done in {time.time()-t0:.1f}s")


# ----------------------------------------------------------------------------
# E3: transfer
# ----------------------------------------------------------------------------
def load_rows(out, name):
    path = os.path.join(out, name)
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as f:
        return json.load(f)["rows"]


def run_e3(out, src_size, tgt_sizes, n_inst):
    idata, _, _ = load_v2()
    rows = [r for r in load_rows(out, "e1_cp.json") if r["strategy"] == "cp_full"]
    rows += load_rows(out, "e2_lr.json") + load_rows(out, "e2_interp.json")
    store = Store(os.path.join(out, "e3.json"), dict(source_size=list(src_size), rule="elementwise median over source "
                                                    "instances of the trained parameters (LR: of (dgamma, dbeta))"))
    groups = {}
    for r in rows:
        if (r["p"], r["m"]) == tuple(src_size):
            groups.setdefault((r["strategy"], r["objective"], r["r"]), []).append(r)
    t0 = time.time()
    for (strat, obj, r), g in sorted(groups.items()):
        med = np.median([x["theta"] if strat == "cp_lr" else x["params"] for x in g], axis=0)
        x = lr_params(med[0], med[1], r) if strat == "cp_lr" else med
        for size in tgt_sizes:
            for idict in instances_of(idata, size, n_inst):
                inst = V.inst_from_json(idict)
                p, m, seed = inst["p"], inst["m"], inst["seed"]
                if store.has(p=p, m=m, seed=seed, strategy="tr_" + strat, objective=obj, r=r):
                    continue
                sim = CPSim(inst, idict["exact"])
                row = dict(p=p, m=m, seed=seed, strategy="tr_" + strat, objective=obj, r=r, params=list(x),
                           n_source=len(g), nfev=0, hit_maxiter=False, train_time=0.0)
                row.update(sim.metrics(sim.probs(x), (p, m, seed, "tr", strat, obj, r)))
                store.add(row)
    log(f"E3 done in {time.time()-t0:.1f}s ({len(store.data['rows'])} rows)")


# ----------------------------------------------------------------------------
# Side check: exact (W-invariant) mixer
# ----------------------------------------------------------------------------
def run_side(out, size, n_inst, rs):
    idata, _, _ = load_v2()
    store = Store(os.path.join(out, "side.json"), dict(size=list(size), restarts=3, maxiter_rule="75*2r",
                                                      objective="energy", note="numpy exact simulation; "
                                                      "seq = edge-by-edge rxx*ryy as in the circuit, exact = exp(-i b H_ring)"))
    t0 = time.time()
    for idict in instances_of(idata, size, n_inst):
        inst = V.inst_from_json(idict)
        p, m, seed = inst["p"], inst["m"], inst["seed"]
        sim = CPSim(inst, idict["exact"])
        f = sim.objective("energy")
        # gamma = 0: mixer only, grid over beta
        grid = np.linspace(0, math.pi, 16, endpoint=False)
        for tag, exact in (("side_seq", False), ("side_exact", True)):
            if not store.has(p=p, m=m, seed=seed, strategy=tag + "_abl", objective="energy", r=1):
                bs = min(grid, key=lambda b: f(sim.probs(np.array([0.0, b]), exact)))
                row = dict(p=p, m=m, seed=seed, strategy=tag + "_abl", objective="energy", r=1, params=[0.0, float(bs)],
                           nfev=0, hit_maxiter=False, train_time=0.0)
                row.update(sim.metrics(sim.probs(np.array([0.0, bs]), exact), (p, m, seed, tag + "_abl")))
                store.add(row)
        for r in rs:
            rng = np.random.default_rng([seed, p, m, r, 101])
            x0s = [rng.uniform(0, math.pi, 2 * r) for _ in range(3)]
            for tag, exact in (("side_seq", False), ("side_exact", True)):
                if store.has(p=p, m=m, seed=seed, strategy=tag, objective="energy", r=r):
                    continue
                ts = time.time()
                x, fv, nfev, hit = cobyla_multi(lambda z: f(sim.probs(z, exact)), x0s, 75 * 2 * r)
                row = dict(p=p, m=m, seed=seed, strategy=tag, objective="energy", r=r, params=list(x), train_obj=fv,
                           nfev=nfev, hit_maxiter=hit, maxiter=75 * 2 * r, train_time=time.time() - ts)
                row.update(sim.metrics(sim.probs(x, exact), (p, m, seed, tag, r)))
                store.add(row)
                log(f"[{time.time()-t0:6.1f}s] " + fmt_row(row))
    log(f"side check done in {time.time()-t0:.1f}s")


# ----------------------------------------------------------------------------
# Self-test
# ----------------------------------------------------------------------------
def selftest():
    rng = np.random.default_rng(3)
    # CVaR vs brute force (random distributions, with ties and an atom exactly at the alpha boundary)
    for _ in range(200):
        k = int(rng.integers(2, 40))
        es = rng.integers(0, 10, k).astype(float)
        ps = rng.random(k)
        ps /= ps.sum()
        o = np.argsort(es, kind="stable")
        for a in (0.05, 0.1, 0.25, 0.5, 0.9, 1.0):
            assert abs(cvar_sorted(ps[o], es[o], a) - cvar_bruteforce(ps, es, a)) < 1e-9
    ps = np.array([0.1, 0.15, 0.75])
    es = np.array([1.0, 2.0, 5.0])
    assert abs(cvar_sorted(ps, es, 0.25) - (0.1 * 1 + 0.15 * 2) / 0.25) < 1e-12   # boundary exactly at an atom
    assert abs(cvar_sorted(ps, es, 1.0) - (ps @ es)) < 1e-12
    assert abs(cvar_sorted(ps, es, 0.05) - 1.0) < 1e-12
    log("selftest 1 OK: CVaR matches brute force (200 random distributions with ties, alpha in 0.05..1; boundary cases)")
    # LR schedule
    g = lr_params(2.0, 3.0, 4)
    assert np.allclose(g[:4], 2.0 * np.array([0.125, 0.375, 0.625, 0.875]))
    assert np.allclose(g[4:], 3.0 * np.array([0.875, 0.625, 0.375, 0.125]))
    assert np.allclose(lr_params(2.0, 3.0, 1), [1.0, 1.5])
    assert (np.diff(g[:4]) > 0).all() and (np.diff(g[4:]) < 0).all()
    # INTERP: constant parameter vector stays (almost) constant in the interior; length r+1; endpoints blend with 0
    xi = interp_params(np.array([1.0, 2.0, 5.0, 4.0]), 2)
    assert len(xi) == 6
    assert np.allclose(interp_params(np.array([1.0, 2.0]), 1), [1.0, 1.0, 2.0, 2.0])
    log("selftest 2 OK: LR schedule shape (gamma ramps up, beta ramps down, mid-point rule); INTERP length")
    # W invariance of the exact mixer (full 3-qubit space) vs the sequential product
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import SparsePauliOp, Statevector
    qc = QuantumCircuit(3)
    D.w_state(qc, [0, 1, 2])
    w = Statevector(qc).data
    terms = []
    for a, b in [(0, 1), (1, 2), (2, 0)]:
        for pl in "XY":
            lab = ["I"] * 3
            lab[2 - a] = pl
            lab[2 - b] = pl      # little-endian: qubit q is character n-1-q
            terms.append("".join(lab))
    H3 = SparsePauliOp(terms).to_matrix()
    for beta in (0.3, 0.9, 1.7):
        U = expm(-1j * beta * H3)
        assert abs(abs(np.vdot(w, U @ w)) - 1) < 1e-12, "exact mixer must leave W invariant"
    # the sequential rxx*ryy product does not
    qs = QuantumCircuit(3)
    D.w_state(qs, [0, 1, 2])
    for a, b in D.ring_edges(3):
        qs.rxx(2 * 0.3, a, b)
        qs.ryy(2 * 0.3, a, b)
    ov = abs(np.vdot(w, Statevector(qs).data))
    assert ov < 1 - 1e-3, ov
    # the 3x3 single-excitation matrix used by CPSim equals the full 3-qubit exponential on one-hot states
    sim1 = CPSim.__new__(CPSim)
    sim1.s, sim1.edges = 3, D.ring_edges(3)
    M = sim1.mixer(0.9, True)
    U = expm(-1j * 0.9 * H3)
    onehot = [1, 2, 4]
    assert np.allclose(U[np.ix_(onehot, onehot)], M, atol=1e-12)
    Mseq = sim1.mixer(0.9, False)
    cs = QuantumCircuit(3)
    for a, b in D.ring_edges(3):
        cs.rxx(2 * 0.9, a, b)
        cs.ryy(2 * 0.9, a, b)
    from qiskit.quantum_info import Operator
    Us = Operator(cs).data
    assert np.allclose(Us[np.ix_(onehot, onehot)], Mseq, atol=1e-12)
    log(f"selftest 3 OK: exact mixer leaves W invariant (|<W|U|W>| = 1), sequential rxx*ryy does not "
        f"(overlap {ov:.4f} at beta=0.3); 3x3 one-hot blocks match the full 3-qubit unitaries")
    # CPSim == Aer statevector of the real circuit on all three v2 sizes
    from qiskit_aer import AerSimulator
    aer = AerSimulator(method="statevector")
    idata, _, _ = load_v2()
    for size in SIZES:
        idict = instances_of(idata, size)[0]
        inst = V.inst_from_json(idict)
        sim = CPSim(inst, idict["exact"])
        mdl = D.build_model(inst, "cp")
        for r in (1, 3):
            params, tqp, _ = V.prep_circuits(mdl, r, aer)
            x = np.random.default_rng(r).uniform(0, 2 * math.pi, 2 * r)
            pa = D.get_probs(aer, tqp, dict(zip(params, x)))
            ps = sim.probs(x)
            assert abs(pa[~mdl["feas"]].sum()) < 1e-9
            assert np.abs(pa[sim.bit_index] - ps).max() < 1e-9, np.abs(pa[sim.bit_index] - ps).max()
    log("selftest 4 OK: CPSim (feasible-subspace simulator) == Aer statevector of the real circuit, 12/15/18 qubits, r=1,3 (1e-9)")
    log("TRAIN SELFTESTS PASSED")


# ----------------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------------
STRAT_LBL = {
    ("cp_energy_v2", "energy"): "KM, energia (v2, Aer)",
    ("cp_full", "energy"): "KM, energia (újra, azonos kezdőpont)",
    ("cp_full", "cvar0.25"): "KM, CVaR 0,25",
    ("cp_full", "cvar0.1"): "KM, CVaR 0,1",
    ("cp_lr", "energy"): "KM, LR-QAOA, energia",
    ("cp_lr", "cvar0.1"): "KM, LR-QAOA, CVaR 0,1",
    ("cp_interp", "energy"): "KM, INTERP, energia",
    ("cp_interp", "cvar0.25"): "KM, INTERP, CVaR 0,25",
    ("cp_interp", "cvar0.1"): "KM, INTERP, CVaR 0,1",
    ("pen_energy_v2", "energy"): "Büntető, energia (v2, legjobb λ)",
    ("pen_full", "cvar0.1"): "Büntető, CVaR 0,1 (legjobb λ)",
}
STRAT_STYLE = {   # colour, linestyle, marker
    ("cp_energy_v2", "energy"): ("#6a6a66", "-", "o"),
    ("cp_full", "energy"): ("#2a78d6", "-", "o"),
    ("cp_full", "cvar0.25"): ("#eb6834", "-", "s"),
    ("cp_full", "cvar0.1"): ("#1baf7a", "-", "^"),
    ("cp_lr", "energy"): ("#6250d6", "--", "D"),
    ("cp_lr", "cvar0.1"): ("#e87ba4", "--", "v"),
    ("cp_interp", "energy"): ("#eda100", "-.", "P"),
    ("cp_interp", "cvar0.25"): ("#eda100", "-.", "P"),
    ("cp_interp", "cvar0.1"): ("#eda100", "-.", "P"),
    ("pen_energy_v2", "energy"): ("#6a6a66", ":", "x"),
    ("pen_full", "cvar0.1"): ("#008300", ":", "x"),
}


def ms(v):
    v = np.asarray([x for x in v if x is not None], dtype=float)
    if len(v) == 0:
        return "n/a"
    return f"{v.mean():.4f} ± {v.std(ddof=1) if len(v) > 1 else 0:.4f}"


def make_report(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    idata, cdata, _ = load_v2()
    e1 = load_rows(out, "e1_cp.json")
    pen = load_rows(out, "e1_penalty.json")
    lr = load_rows(out, "e2_lr.json")
    ip = load_rows(out, "e2_interp.json")
    e3 = load_rows(out, "e3.json")
    side = load_rows(out, "side.json")
    rows = e1 + pen + lr + ip
    sizes = sorted({(r["p"], r["m"]) for r in rows}, key=lambda s: s[0])
    ctx = dict(INK=D.INK, INK2=D.INK2, GRID=D.GRID, SURF=D.SURF)

    def sel(size, strat, obj, r, src=None):
        return [x for x in (src or rows) if (x["p"], x["m"]) == tuple(size) and x["strategy"] == strat
                and x["objective"] == obj and x["r"] == r]

    def base(size):
        ex = [i["exact"] for i in idata["instances"] if (i["p"], i["m"]) == tuple(size)]
        cc = [c for c in cdata["runs"] if (c["p"], c["m"]) == tuple(size)]
        seeds = {x["seed"] for x in rows if (x["p"], x["m"]) == tuple(size)}
        ex = [i["exact"] for i in idata["instances"] if (i["p"], i["m"]) == tuple(size) and i["seed"] in seeds] or ex
        cc = [c for c in cc if c["seed"] in seeds] or cc
        return dict(rand=np.mean([e["p_rand_feasible"] for e in ex]), norefuse=np.mean([e["p_rand_norefuse"] for e in ex]),
                    greedy=np.mean([c["greedy_optimal"] for c in cc]), g1=np.mean([c["greedy_1opt_optimal"] for c in cc]),
                    sa=np.mean([c["sa_restart_hit_rate"] for c in cc]), n=len(ex))

    L = ["# D2D QAOA: jobb tanítás a v2 példányokon\n"]
    L.append("Minden szám pontos (statevektor) valószínűség, ha nem jelöljük másként; \"mintavétel\" = 4096 minta a pontos "
             "eloszlásból, futásonkénti seeddel. Átlag ± szórás (ddof=1) a példányokon. KM = kényszermegőrző. "
             "A KM-áramkört a megengedett (egykvantumos) altérben szimuláljuk pontosan (CPSim); ez az önteszt szerint "
             "1e-9-en belül egyezik az Aer-statevektorral a valódi áramkörre. A büntetőtagos változat Aer-t használ.\n")
    L.append("## Alapvonalak\n")
    L.append("| p | m | qubit | példány | véletlen érvényes P(opt) | véletlen elutasítás nélkül P(opt) | mohó (megoldott példányok aránya) | mohó+1-opt | SA újraindítások találati aránya |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for s in sizes:
        b = base(s)
        L.append(f"| {s[0]} | {s[1]} | {s[0]*(s[1]+1)} | {b['n']} | {b['rand']:.4f} | {b['norefuse']:.4f} | "
                 f"{b['greedy']:.2f} | {b['g1']:.2f} | {b['sa']:.2f} |")

    cols = [("p_opt_exact", "P(opt)"), ("p_opt_shot", "P(opt) mintavétel"), ("p_opt_given_feasible_exact", "P(opt ∣ érvényes)"),
            ("mean_rel_excess_exact", "átl. rel. többletköltség"), ("feasible_exact", "érvényes")]
    L.append("\n## E1: célfüggvények (r = 1, 2, 3)\n")
    L.append("| p | m | r | stratégia | " + " | ".join(n for _, n in cols) + " | nfev | maxiter elérve |")
    L.append("|---|---|---|---|" + "---|" * (len(cols) + 2))
    for s in sizes:
        for r in E1_RS:
            for key in [("cp_energy_v2", "energy"), ("cp_full", "energy"), ("cp_full", "cvar0.25"), ("cp_full", "cvar0.1"),
                        ("pen_energy_v2", "energy"), ("pen_full", "cvar0.1")]:
                g = sel(s, key[0], key[1], r)
                if g:
                    L.append(f"| {s[0]} | {s[1]} | {r} | {STRAT_LBL[key]} | " + " | ".join(ms([x[k] for x in g]) for k, _ in cols) +
                             f" | {np.mean([x['nfev'] for x in g]):.0f} | {sum(x['hit_maxiter'] for x in g)}/{len(g)} |")
    L.append("\n## E2: mélység strukturált paraméterekkel (LR-QAOA, INTERP)\n")
    L.append("| p | m | r | stratégia | " + " | ".join(n for _, n in cols) + " | nfev | maxiter elérve |")
    L.append("|---|---|---|---|" + "---|" * (len(cols) + 2))
    for s in sizes:
        for r in sorted({x["r"] for x in lr + ip}):
            for key in [("cp_lr", "energy"), ("cp_lr", "cvar0.1"), ("cp_interp", "energy"), ("cp_interp", "cvar0.25"),
                        ("cp_interp", "cvar0.1"), ("cp_full", "cvar0.1")]:
                g = sel(s, key[0], key[1], r, src=lr + ip + [x for x in e1 if r in E1_RS])
                if g:
                    L.append(f"| {s[0]} | {s[1]} | {r} | {STRAT_LBL[key]} | " + " | ".join(ms([x[k] for x in g]) for k, _ in cols) +
                             f" | {np.mean([x['nfev'] for x in g]):.0f} | {sum(x['hit_maxiter'] for x in g)}/{len(g)} |")
    if ip:
        L.append(f"\nINTERP célfüggvénye: **{ip[0]['objective']}** (az E1-ben a legnagyobb átlagos pontos P(opt)-jú; "
                 "pontszámok: " + ", ".join(f"{k}: {v:.4f}" for k, v in load_meta(out, 'e2_interp.json').get('e1_scores', {}).items()) + ").")

    if e3:
        src = load_meta(out, "e3.json")["source_size"]
        L.append(f"\n## E3: paraméter-átvitel ({src[0]},{src[1]}) → nagyobb méretek (célon nincs tanítás)\n")
        L.append("Forrás: a forráspéldányokon tanult paraméterek elemenkénti mediánja (LR: (Δγ, Δβ) mediánja). "
                 "Az összehasonlítás a célméreten tanult értékkel történik (ugyanazon példányok).\n")
        L.append("| célméret | r | stratégia | átvitt P(opt) | célon tanult P(opt) | átvitt / tanult | átvitt P(opt ∣ érvényes) | véletlen érvényes P(opt) |")
        L.append("|---|---|---|---|---|---|---|---|")
        for s in sorted({(r["p"], r["m"]) for r in e3}):
            for strat in sorted({r["strategy"] for r in e3}):
                for obj in sorted({r["objective"] for r in e3 if r["strategy"] == strat}):
                    for r in sorted({x["r"] for x in e3 if x["strategy"] == strat and x["objective"] == obj}):
                        g = sel(s, strat, obj, r, src=e3)
                        base_key = strat[3:]
                        tr = [x for x in sel(s, base_key, obj, r, src=rows)]
                        if not g:
                            continue
                        mt, mtr = np.mean([x["p_opt_exact"] for x in g]), (np.mean([x["p_opt_exact"] for x in tr]) if tr else None)
                        L.append(f"| {s[0]},{s[1]} | {r} | {STRAT_LBL.get((base_key, obj), base_key + ' ' + obj)} | {ms([x['p_opt_exact'] for x in g])} | "
                                 f"{ms([x['p_opt_exact'] for x in tr]) if tr else 'nincs'} | "
                                 f"{(mt / mtr if mtr else float('nan')):.2f} | {ms([x['p_opt_given_feasible_exact'] for x in g])} | {base(s)['rand']:.4f} |")
    if side:
        L.append("\n## Mellékvizsgálat: pontos (W-invariáns) keverő vs. soros rxx·ryy, 12 qubit, energia-célfüggvény\n")
        L.append("| r | keverő | P(opt) | P(opt) mintavétel | átl. rel. többletköltség | nfev | maxiter elérve |")
        L.append("|---|---|---|---|---|---|---|")
        for (tag, name) in (("side_seq_abl", "soros, γ=0 (rács-β)"), ("side_exact_abl", "pontos, γ=0 (rács-β)")):
            g = [x for x in side if x["strategy"] == tag]
            if g:
                L.append(f"| 1 | {name} | {ms([x['p_opt_exact'] for x in g])} | {ms([x['p_opt_shot'] for x in g])} | "
                         f"{ms([x['mean_rel_excess_exact'] for x in g])} | 0 | - |")
        for r in sorted({x["r"] for x in side if x["strategy"] in ("side_seq", "side_exact")}):
            for tag, name in (("side_seq", "soros rxx·ryy (áramkör)"), ("side_exact", "pontos exp(−iβH)")):
                g = [x for x in side if x["strategy"] == tag and x["r"] == r]
                if g:
                    L.append(f"| {r} | {name} | {ms([x['p_opt_exact'] for x in g])} | {ms([x['p_opt_shot'] for x in g])} | "
                             f"{ms([x['mean_rel_excess_exact'] for x in g])} | {np.mean([x['nfev'] for x in g]):.0f} | "
                             f"{sum(x['hit_maxiter'] for x in g)}/{len(g)} |")
        b = base((4, 2))
        L.append(f"\nVéletlen érvényes P(opt) ugyanazon példányokon: {b['rand']:.4f}.")
    with open(os.path.join(out, "eredmenyek_train.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")

    # ---------------- plots
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": ctx["GRID"], "text.color": ctx["INK"],
                         "axes.labelcolor": ctx["INK2"], "xtick.color": ctx["INK2"], "ytick.color": ctx["INK2"]})
    keys = [("cp_energy_v2", "energy"), ("cp_full", "energy"), ("cp_full", "cvar0.25"), ("cp_full", "cvar0.1"),
            ("cp_lr", "energy"), ("cp_lr", "cvar0.1"), ("cp_interp", ip[0]["objective"] if ip else "energy"),
            ("pen_energy_v2", "energy"), ("pen_full", "cvar0.1")]
    fig, axes = plt.subplots(1, len(sizes), figsize=(5.2 * len(sizes), 5), facecolor=ctx["SURF"], squeeze=False)
    for ax, s in zip(axes[0], sizes):
        ax.set_facecolor(ctx["SURF"])
        b = base(s)
        for key in keys:
            pts = []
            allr = sorted({x["r"] for x in rows if (x["p"], x["m"]) == tuple(s) and x["strategy"] == key[0] and x["objective"] == key[1]})
            for r in allr:
                g = sel(s, key[0], key[1], r)
                a = [x["p_opt_exact"] for x in g]
                pts.append((r, np.mean(a), np.std(a, ddof=1) if len(a) > 1 else 0))
            if pts:
                col, ls, mk = STRAT_STYLE[key]
                rr, mu, sd = zip(*pts)
                ax.errorbar(rr, np.maximum(mu, 1e-5), yerr=None, color=col, ls=ls, marker=mk, ms=5, lw=1.5)
        ax.axhline(b["rand"], color=ctx["INK"], ls="--", lw=1.3)
        ax.axhline(b["norefuse"], color=ctx["INK"], ls=":", lw=1.3)
        ax.axhline(b["sa"], color=ctx["INK2"], ls="-.", lw=1.0)
        ax.set_yscale("log")
        ax.set_xlabel("rétegszám r")
        ax.set_title(f"p={s[0]}, m={s[1]} ({s[0]*(s[1]+1)} qubit)", fontsize=10, color=ctx["INK"])
        ax.grid(color=ctx["GRID"], lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0][0].set_ylabel("pontos P(opt), átlag a példányokon (log. skála)")
    hs = [Line2D([], [], color=STRAT_STYLE[k][0], ls=STRAT_STYLE[k][1], marker=STRAT_STYLE[k][2], label=STRAT_LBL[k]) for k in keys]
    hs += [Line2D([], [], color=ctx["INK"], ls="--", label="véletlen érvényes"),
           Line2D([], [], color=ctx["INK"], ls=":", label="véletlen elutasítás nélkül"),
           Line2D([], [], color=ctx["INK2"], ls="-.", label="SA újraindítások találati aránya")]
    fig.legend(handles=hs, loc="upper center", ncol=4, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.82))
    fig.savefig(os.path.join(out, "p_opt_vs_r.png"), dpi=160, facecolor=ctx["SURF"])
    plt.close(fig)

    if e3:
        tg = sorted({(r["p"], r["m"]) for r in e3})
        fig, axes = plt.subplots(1, len(tg), figsize=(6 * len(tg), 4.6), facecolor=ctx["SURF"], squeeze=False)
        for ax, s in zip(axes[0], tg):
            ax.set_facecolor(ctx["SURF"])
            cases = sorted({(r["strategy"][3:], r["objective"], r["r"]) for r in e3 if (r["p"], r["m"]) == s},
                           key=lambda t: (t[0], t[1], t[2]))
            cases = [c for c in cases if c[2] in (2, 3, 6)]
            x = np.arange(len(cases))
            for off, (nm, srcs, col, al) in enumerate([("átvitt", e3, "#eb6834", 1.0), ("célon tanult", rows, "#2a78d6", 0.5)]):
                mu = []
                for c in cases:
                    g = sel(s, ("tr_" + c[0]) if srcs is e3 else c[0], c[1], c[2], src=srcs)
                    mu.append(np.mean([q["p_opt_exact"] for q in g]) if g else np.nan)
                ax.bar(x + (off - 0.5) * 0.4, mu, 0.38, color=col, alpha=al, edgecolor=ctx["SURF"], linewidth=1.5)
            ax.axhline(base(s)["rand"], color=ctx["INK"], ls="--", lw=1.3)
            ax.set_xticks(x)
            ax.set_xticklabels([f"{STRAT_LBL.get((c[0], c[1]), c[0]).replace('KM, ', '')}\nr={c[2]}" for c in cases],
                               fontsize=6, rotation=70, ha="right")
            ax.set_yscale("log")
            ax.set_title(f"Átvitel → p={s[0]}, m={s[1]} ({s[0]*(s[1]+1)} qubit)", fontsize=10, color=ctx["INK"])
            ax.grid(axis="y", color=ctx["GRID"], lw=0.8)
            ax.set_axisbelow(True)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
        axes[0][0].set_ylabel("pontos P(opt) (log. skála)")
        hs = [Line2D([], [], color="#eb6834", lw=6, label="12 qubites mediánparaméter, átvitel (nincs tanítás)"),
              Line2D([], [], color="#2a78d6", lw=6, alpha=0.5, label="a célméreten tanult"),
              Line2D([], [], color=ctx["INK"], ls="--", label="véletlen érvényes")]
        fig.legend(handles=hs, loc="upper center", ncol=3, frameon=False, fontsize=8.5)
        fig.tight_layout(rect=(0, 0, 1, 0.9))
        fig.savefig(os.path.join(out, "atvitel.png"), dpi=160, facecolor=ctx["SURF"])
        plt.close(fig)
    if side:
        fig, ax = plt.subplots(figsize=(6, 4.2), facecolor=ctx["SURF"])
        ax.set_facecolor(ctx["SURF"])
        rs_ = sorted({x["r"] for x in side if x["strategy"] == "side_seq"})
        x = np.arange(len(rs_))
        for off, (tag, col, lab) in enumerate([("side_seq", "#2a78d6", "soros rxx·ryy (áramkör)"),
                                               ("side_exact", "#eb6834", "pontos exp(−iβH), W-invariáns")]):
            mu = [np.mean([q["p_opt_exact"] for q in side if q["strategy"] == tag and q["r"] == r]) for r in rs_]
            sd = [np.std([q["p_opt_exact"] for q in side if q["strategy"] == tag and q["r"] == r], ddof=1) for r in rs_]
            ax.bar(x + (off - 0.5) * 0.4, mu, 0.38, yerr=sd, color=col, edgecolor=ctx["SURF"], linewidth=2,
                   error_kw=dict(ecolor=ctx["INK2"], lw=1, capsize=3), label=lab)
        ax.axhline(base((4, 2))["rand"], color=ctx["INK"], ls="--", lw=1.3, label="véletlen érvényes")
        ax.set_xticks(x)
        ax.set_xticklabels([f"r={r}" for r in rs_])
        ax.set_ylabel("pontos P(opt)")
        ax.set_title("Keverő-összehasonlítás, 12 qubit, energia-célfüggvény", fontsize=10, color=ctx["INK"])
        ax.grid(axis="y", color=ctx["GRID"], lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(out, "keveo_osszehasonlitas.png"), dpi=160, facecolor=ctx["SURF"])
        plt.close(fig)
    log("train report written to", out)


def load_meta(out, name):
    path = os.path.join(out, name)
    if not os.path.exists(path):
        return {}
    with open(path, encoding="utf-8") as f:
        return json.load(f)["meta"]


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    for a in ("selftest", "e1", "e2", "e3", "side", "report", "quick"):
        ap.add_argument("--" + a, action="store_true")
    ap.add_argument("--part", default="all", help="e1: cp|penalty|all; e2: lr|interp|all")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = args.out or os.path.join(HERE, "results_train_quick" if args.quick else "results_train")
    os.makedirs(out, exist_ok=True)
    if args.selftest:
        selftest()
        return
    if args.quick:
        selftest()
        sizes, n, rs, lrs, rmax = SIZES[:2], 2, [1, 2], [1, 2, 4], 3
        run_e1_cp(out, sizes, n, rs)
        run_e1_penalty(out, sizes[:1], n, rs)
        run_e2_lr(out, sizes, n, lrs)
        run_e2_interp(out, sizes, n, rmax)
        run_e3(out, sizes[0], sizes[1:], n)
        run_side(out, sizes[0], n, rs)
        make_report(out)
        return
    if args.e1:
        if args.part in ("cp", "all"):
            run_e1_cp(out, SIZES, 5, E1_RS)
        if args.part in ("penalty", "all"):
            run_e1_penalty(out, SIZES, 5, E1_RS)
    if args.e2:
        if args.part in ("lr", "all"):
            run_e2_lr(out, SIZES, 5, LR_RS)
        if args.part in ("interp", "all"):
            run_e2_interp(out, SIZES, 5, INTERP_RMAX)
    if args.e3:
        run_e3(out, SIZES[0], SIZES[1:], 5)
    if args.side:
        run_side(out, SIZES[0], 5, E1_RS)
    if args.report:
        make_report(out)
    if not any([args.e1, args.e2, args.e3, args.side, args.report]):
        ap.error("choose --selftest --e1 --e2 --e3 --side --report or --quick")


if __name__ == "__main__":
    main()
