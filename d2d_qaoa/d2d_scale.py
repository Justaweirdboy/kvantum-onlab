#!/usr/bin/env python
"""Scaling study: per-sample P(opt) of the ideal constraint-preserving QAOA (fixed linear ramp, sequential ring XY
mixer, v3 sign convention) against a classical 1-opt local search, as the number of D2D pairs p grows.

Question: how does P(opt) per sample decay with p, and what depth r* would the ideal QAOA need to match ONE restart of
a random-start 1-opt local search?

Everything is exact (no sampling noise) except simulated annealing: the QAOA is a statevector in the feasible
subspace ((m+1)^p amplitudes), the local search is evaluated from EVERY start through a best-improvement pointer table.

Conventions are those of d2d_v3.py (U_C = exp(-i g C/scale), U_M = exp(-i b H_M), H_M = -sum_ring (XX+YY), W start,
ramp g_l = dg (l-1/2)/r, b_l = db (1-(l-1/2)/r)). This file only imports from d2d_qaoa / d2d_v2 / d2d_v3 and writes
to results_scale/ (or --out). Nothing here authenticates anywhere or submits anything.

Usage:
    python d2d_scale.py --selftest
    python d2d_scale.py --quick                 # tiny, -> results_scale_quick
    python d2d_scale.py --run [--m 2|3]         # full run (one process per m is the intended use)
    python d2d_scale.py --report
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    try:
        _n = int(os.environ.get(_v, "4"))
    except ValueError:
        _n = 4
    os.environ[_v] = str(max(1, min(_n, 4)))      # shared machine: at most 4 BLAS threads per process

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402
from d2d_qaoa import log  # noqa: E402

RS = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64]
PS = {2: list(range(4, 13)), 3: list(range(4, 10))}
N_TEST, N_SEL = 30, 10
SEED_TEST, SEED_SEL = 2000, 3000          # v3 used 1000..1064; test and selection seeds are disjoint from it and each other
P_SEL = 4                                 # the primary ramp is selected at p = 4 and applied unchanged to all p
TRANSFER_PS = {2: [6, 9, 12], 3: [6, 9]}
TRANSFER_RS = [4, 12, 32]
C2F_MAX_N = 600000                       # own-size reselection: coarse-to-fine grid up to this many amplitudes (all sizes here), local above
SA_RESTARTS, SA_STEPS = V.SA_RESTARTS, V.SA_STEPS
N_BOOT_FIT = 2000
REPORT_RS = [4, 12, 32, 64]
HW_COST = os.path.join(HERE, "results_v3", "hw_cost.json")


# ----------------------------------------------------------------------------
# Cost table, simulator, classical methods
# ----------------------------------------------------------------------------
def cost_table(inst):
    """Costs of all (m+1)^p assignments as a tensor of shape (m+1,)*p; C order = itertools.product order
    (pair 0 is the slowest axis), option m = refusal. Equals d2d_qaoa.assign_cost on every assignment."""
    p, m = inst["p"], inst["m"]
    s = m + 1
    beta, gamma = inst["beta"], inst["gamma"]
    c = np.zeros((s,) * p)
    for k in range(p):
        sh = [1] * p
        sh[k] = s
        g = np.zeros(s)
        g[m] = gamma[k]
        c = c + g.reshape(sh)
        for l in range(k + 1, p):
            M = np.zeros((s, s))
            for j in range(m):
                M[j, j] = beta[k, l, j] + beta[l, k, j]
            sh2 = [1] * p
            sh2[k] = s
            sh2[l] = s
            c = c + M.reshape(sh2)
    return c


def scale_of(inst):
    """Normalisation of the cost layer, identical to d2d_v3.CP3 (largest Ising coefficient of the unpenalised QUBO)."""
    const, h, Q = D.build_qubo(inst, False)
    _, hz, J = D.to_ising(const, h, Q)
    return max(np.abs(hz).max(), max((abs(v) for v in J.values()), default=0.0))


def ramp_sched(dg, db, r):
    ls = (np.arange(1, r + 1) - 0.5) / r
    return dg * ls, db * (1 - ls)


def _chunks(p, size=3):
    n = -(-p // size)
    base, extra = divmod(p, n)
    return [base + (1 if i < extra else 0) for i in range(n)]


class Sim:
    """Feasible-subspace statevector simulator of the CP circuit with the SEQUENTIAL ring mixer (v3 convention).
    Same physics as d2d_v3.CP3 (validated to ~1e-12 in the self-test) but usable up to 3^12 amplitudes: no assignment
    list, and the one-register mixer is applied to groups of 3 registers at a time as one BLAS product per group.
    Exposes the attributes d2d_v3._grid_energy needs (evolve, e_w, diag, N), so the v3 ramp selection runs on it."""

    def __init__(self, inst, c=None):
        p, m = inst["p"], inst["m"]
        self.p, self.m, self.s, self.inst = p, m, m + 1, inst
        self.c = (cost_table(inst) if c is None else c).ravel()
        self.diag = self.c
        self.N = self.c.size
        self.scale = scale_of(inst)
        self.cu, self.cinv = np.unique(self.c / self.scale, return_inverse=True)
        self.e_w = float(self.c.mean())
        self.opt = float(self.c.min())
        self.is_opt = self.c == self.opt
        self.edges = D.ring_edges(self.s)
        self.chunks = _chunks(p)

    def mixer(self, beta):
        s = self.s
        M = np.eye(s, dtype=complex)             # exp(+i beta (XX+YY)) per ring edge, in ring order
        for a, b in self.edges:
            E = np.eye(s, dtype=complex)
            E[a, a] = E[b, b] = math.cos(2 * beta)
            E[a, b] = E[b, a] = 1j * math.sin(2 * beta)
            M = E @ M
        return M

    def _mix(self, psi, beta):
        """psi: (B, N). Each step applies K = M^{(x)k} on the leading group of registers and rotates that group to the
        end ((K X)^T = X^T K^T, one gemm); with the batch axis placed last, a full cycle returns the layout (B, N)."""
        B = psi.shape[0]
        M = self.mixer(beta)
        KT = {}
        for k in set(self.chunks):
            K = M
            for _ in range(k - 1):
                K = np.kron(K, M)
            KT[k] = np.ascontiguousarray(K.T)
        x = psi.reshape(-1) if B == 1 else np.ascontiguousarray(psi.T).reshape(-1)
        for k in self.chunks:
            x = (x.reshape(self.s ** k, -1).T @ KT[k]).reshape(-1)
        return x.reshape(B, self.N)

    def evolve(self, G, betas, kind="seq", sign=1):
        """G: (B, r) gammas of B schedules sharing the betas (r,). Returns probabilities (B, N)."""
        assert kind == "seq" and sign == 1
        G = np.atleast_2d(np.asarray(G, dtype=float))
        B = G.shape[0]
        psi = np.full((B, self.N), 1 / math.sqrt(self.N), dtype=complex)
        for l in range(len(betas)):
            psi = psi * np.exp(-1j * G[:, l:l + 1] * self.cu[None, :])[:, self.cinv]
            psi = self._mix(psi, float(betas[l]))
        return psi.real ** 2 + psi.imag ** 2

    def probs(self, dg, db, r):
        g, b = ramp_sched(dg, db, r)
        return self.evolve(g[None, :], b)[0]


def ls_table(C):
    """Best-improvement 1-opt (same move order and strict tie rule as d2d_v2.local_search) from EVERY start.
    C: cost tensor. Returns final[idx] = index of the local minimum reached and steps[idx] = improving moves made."""
    p, s = C.ndim, C.shape[0]
    N = C.size
    idx = np.arange(N).reshape(C.shape)
    best = C.copy()
    nxt = idx.copy()
    strides = [s ** (p - 1 - k) for k in range(p)]
    for k in range(p):
        ak = np.arange(s).reshape([s if a == k else 1 for a in range(p)])
        for j in range(s):
            cand = np.broadcast_to(np.take(C, [j], axis=k), C.shape)
            upd = cand < best - 1e-12
            best = np.where(upd, cand, best)
            nxt = np.where(upd, idx + (j - ak) * strides[k], nxt)
    nxt = nxt.ravel()
    final = nxt.copy()
    steps = (nxt != np.arange(N)).astype(np.int64)
    while True:
        f2 = nxt[final]
        moved = f2 != final
        if not moved.any():
            break
        steps += moved
        final = f2
    return final, steps


def ls_evals(steps, p, m):
    """Cost evaluations of d2d_v2.local_search: 1 for the start + p*m neighbours in every pass, and the number of
    passes is (improving moves + 1) because the last pass only confirms the local minimum."""
    return 1 + p * m * (steps + 1)


def sa_table(inst, c, rng, restarts=SA_RESTARTS, steps=SA_STEPS, T1=0.1):
    """d2d_v2.simulated_annealing with cost-table lookups; same random stream, so the same result for the same rng."""
    p, m = inst["p"], inst["m"]
    s = m + 1
    strides = [s ** (p - 1 - k) for k in range(p)]
    T0 = float(np.max(inst["gamma"]))
    Ts = [T0 * (T1 / T0) ** (t / (steps - 1)) for t in range(steps)]
    bests = []
    for _ in range(restarts):
        a = [int(x) for x in rng.integers(0, m + 1, p)]
        idx = sum(a[k] * strides[k] for k in range(p))
        cc = float(c[idx])
        best = cc
        for t in range(steps):
            k = int(rng.integers(p))
            j = int(rng.integers(m))
            if j >= a[k]:
                j += 1
            ni = idx + (j - a[k]) * strides[k]
            cn = float(c[ni])
            if cn <= cc or rng.random() < math.exp(-(cn - cc) / Ts[t]):
                a[k] = j
                idx = ni
                cc = cn
                best = min(best, cc)
        bests.append(best)
    return bests


def norefuse_mask(p, m):
    """Boolean tensor: assignments in which no pair is refused."""
    mask = np.ones((m + 1,) * p, dtype=bool)
    for k in range(p):
        sl = [slice(None)] * p
        sl[k] = m
        mask[tuple(sl)] = False
    return mask.ravel()


# ----------------------------------------------------------------------------
# Ramp selection (v3 rule: mean <H>/<H>_W over the selection instances, no knowledge of the optimum)
# ----------------------------------------------------------------------------
def select_local_recentre(sims, r, centre, max_shift=4):
    """For sizes where a grid is too expensive: 7x7 window (0.1 x 0.05) around `centre`, re-centred on its best point
    while that lies on the window edge (at most max_shift times), then a 5x5 window (0.025 x 0.0125)."""
    cache = {}

    def e_at(g, b):
        key = (round(float(g), 6), round(float(b), 6))
        if key not in cache:
            cache[key] = float(V3._grid_energy(sims, "seq", r, [key[0]], [key[1]])[0, 0])
        return cache[key]

    def window(g, b, sg, sb, k):
        fg = np.round(g + sg * np.arange(-k, k + 1), 6)
        fb = np.round(b + sb * np.arange(-k, k + 1), 6)
        fg, fb = fg[fg > 0], fb[(fb > 0) & (fb <= V3.DB_CAP["cp_seq"])]
        E = np.array([[e_at(x, y) for y in fb] for x in fg])
        a, c = np.unravel_index(E.argmin(), E.shape)
        return fg, fb, a, c, float(E[a, c])

    g, b = centre
    shifts = 0
    while True:
        fg, fb, a, c, e = window(g, b, 0.1, 0.05, 3)
        interior = bool(0 < a < len(fg) - 1 and 0 < c < len(fb) - 1)
        g, b = float(fg[a]), float(fb[c])
        if interior or shifts >= max_shift:
            break
        shifts += 1
    cg, cb, ce = g, b, e
    fg, fb, a, c, e = window(g, b, 0.025, 0.0125, 2)
    return dict(dg=float(fg[a]), db=float(fb[c]), e_rel=e, coarse_dg=cg, coarse_db=cb, coarse_e_rel=ce, interior=interior,
                n_grid=len(cache), shifts=shifts, e_rel_centre=e_at(*centre),
                search="LOCAL: 7x7 window (0.1 x 0.05) around the p=4 ramp, re-centred while the best is on the edge, then 5x5 (0.025 x 0.0125)")


def sel_sims(p, m, n_sel):
    return [Sim(V.make_instance_v2(p, m, SEED_SEL + i)) for i in range(n_sel)]


def strip(e):
    return {k: v for k, v in e.items() if not k.startswith("profile_")}


# ----------------------------------------------------------------------------
# Run
# ----------------------------------------------------------------------------
def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def save(path, data):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f)
    os.replace(tmp, path)


def eval_instance(p, m, seed, ramps, rs):
    t0 = time.time()
    inst = V.make_instance_v2(p, m, seed)
    C = cost_table(inst)
    sim = Sim(inst, C)
    c, is_opt, N = sim.c, sim.is_opt, sim.N
    nr = norefuse_mask(p, m)
    greedy_opt = bool(D.assign_cost(inst, D.greedy_assign(inst)) == sim.opt)
    p_rand = float(is_opt.mean())
    final, steps = ls_table(C)
    hit = is_opt[final]
    ev = ls_evals(steps, p, m)
    rng = np.random.default_rng([seed, p, m, 7])            # same stream as d2d_v2.classical_baselines
    sa = sa_table(inst, c, rng)
    row = dict(p=p, m=m, seed=seed, N=int(N), opt=sim.opt, n_opt=int(is_opt.sum()),
               uniform=p_rand, uniform_nr=float(is_opt[nr].mean()),
               greedy_opt=greedy_opt, filt=bool((not greedy_opt) and p_rand <= V.P_RAND_MAX),
               opt_refuses=bool(not (is_opt & nr).any()),
               ls=float(hit.mean()), ls_evals=float(ev.mean()), ls_steps=float(steps.mean()),
               ls_nr=float(hit[nr].mean()), ls_nr_evals=float(ev[nr].mean()),
               n_locmin=int((final == np.arange(N)).sum()),
               sa=float(np.mean([b == sim.opt for b in sa])), sa_evals=float(SA_STEPS + 1), sa_restarts=len(sa))
    for r in rs:
        pr = sim.probs(ramps[str(r)]["dg"], ramps[str(r)]["db"], r)
        row[f"q{r}"] = float(pr[is_opt].sum())
        row[f"h{r}"] = float(pr[hit].sum())                  # QAOA sample followed by 1-opt (recorded, not a headline)
        row[f"e{r}"] = float(pr @ c / sim.e_w)
    row["time_s"] = time.time() - t0
    return row


def run(out, m, ps, rs, n_test, n_sel, transfer_ps, transfer_rs):
    V3.set_low_priority()
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, f"scale_m{m}.json")
    data = load(path) if os.path.exists(path) else dict(meta={}, ramps={}, rows={}, transfer={}, timing={})
    data["meta"] = dict(m=m, ps=ps, rs=rs, n_test=n_test, n_sel=n_sel, seed_test=SEED_TEST, seed_sel=SEED_SEL, p_sel=P_SEL,
                        transfer_ps=transfer_ps, transfer_rs=transfer_rs, sa_restarts=SA_RESTARTS, sa_steps=SA_STEPS,
                        threads=os.environ["OPENBLAS_NUM_THREADS"])
    T0 = time.time()

    # 1. primary ramp: v3 full grid on the p = 4 selection set, one selection per r
    sims = None
    for r in rs:
        if str(r) in data["ramps"]:
            continue
        sims = sims or sel_sims(P_SEL, m, n_sel)
        t0 = time.time()
        e = strip(V3.select_ramp_full(sims, "cp_seq", r))
        e["sel_p_opt"] = float(np.mean([s.probs(e["dg"], e["db"], r)[s.is_opt].sum() for s in sims]))
        e["time_s"] = time.time() - t0
        data["ramps"][str(r)] = e
        save(path, data)
        log(f"m={m} ramp r={r:2d}: dg={e['dg']:.3f} db={e['db']:.4f} E/E_W={e['e_rel']:.4f} interior={e['interior']} "
            f"range dg<={e['dg_range'][1]} sel P(opt)={100*e['sel_p_opt']:.1f}% [{e['time_s']:.0f}s]")
    data["timing"]["ramp_s"] = data["timing"].get("ramp_s", 0.0) + time.time() - T0

    # 2. test instances
    for p in ps:
        t0 = time.time()
        new = 0
        for i in range(n_test):
            key = f"{p}|{SEED_TEST + i}"
            if key in data["rows"] and all(f"q{r}" in data["rows"][key] for r in rs):
                continue
            data["rows"][key] = eval_instance(p, m, SEED_TEST + i, data["ramps"], rs)
            new += 1
            if time.time() - t0 > 60:
                save(path, data)
        save(path, data)
        sub = [x for x in data["rows"].values() if x["p"] == p]
        f = lambda k: 100 * np.mean([x[k] for x in sub])
        log(f"m={m} p={p:2d} N={sub[0]['N']:7d} n={len(sub)} filt={sum(x['filt'] for x in sub)} | unif {f('uniform'):.4f} LS {f('ls'):5.1f} "
            f"LSnr {f('ls_nr'):5.1f} SA {f('sa'):5.1f} | " + " ".join(f"r{r} {f(f'q{r}'):5.1f}" for r in rs)
            + f" | {new} new, {time.time()-t0:.0f}s")
        if new:
            data["timing"][f"test_p{p}_s"] = time.time() - t0

    # 3. transfer cost: reselect the ramp on own-size selection instances
    for p in transfer_ps:
        sims = None
        for r in transfer_rs:
            key = f"{p}|{r}"
            if key in data["transfer"] or str(r) not in data["ramps"]:
                continue
            sims = sims or sel_sims(p, m, n_sel)
            t0 = time.time()
            centre = (data["ramps"][str(r)]["dg"], data["ramps"][str(r)]["db"])
            if sims[0].N <= C2F_MAX_N:
                e = strip(V3.select_ramp_c2f(sims, "cp_seq", r, centre=centre))
                e["e_rel_centre"] = float(V3._grid_energy(sims, "seq", r, [centre[0]], [centre[1]])[0, 0])
            else:
                e = select_local_recentre(sims, r, centre)
            e["sel_time_s"] = time.time() - t0
            q_own, q_p4 = {}, {}
            for i in range(n_test):
                seed = SEED_TEST + i
                sim = Sim(V.make_instance_v2(p, m, seed))
                q_own[str(seed)] = float(sim.probs(e["dg"], e["db"], r)[sim.is_opt].sum())
                q_p4[str(seed)] = data["rows"][f"{p}|{seed}"][f"q{r}"]
            e.update(p=p, r=r, q_own=q_own, q_p4=q_p4, centre=list(centre), time_s=time.time() - t0)
            data["transfer"][key] = e
            save(path, data)
            log(f"m={m} transfer p={p} r={r}: own dg={e['dg']:.3f} db={e['db']:.4f} (p=4: {centre[0]:.3f}, {centre[1]:.4f}) "
                f"E/E_W {e['e_rel_centre']:.4f} -> {e['e_rel']:.4f} | test P(opt) {100*np.mean(list(q_p4.values())):.2f} -> "
                f"{100*np.mean(list(q_own.values())):.2f}% interior={e['interior']} [{e['time_s']:.0f}s]")
    data["timing"]["total_s"] = data["timing"].get("total_s", 0.0) + time.time() - T0
    save(path, data)
    log(f"m={m} done in {time.time()-T0:.0f}s -> {path}")


# ----------------------------------------------------------------------------
# Statistics
# ----------------------------------------------------------------------------
def n99(P):
    """Samples needed to see the optimum at least once with 99% probability."""
    if P <= 0:
        return math.inf
    if P >= 0.99:
        return 1.0
    return math.log(0.01) / math.log1p(-P)


def rstar(rs, q, target):
    """Smallest depth with q >= target, linear in P against log r between grid depths. inf if never reached; the first
    grid depth if already reached there."""
    for i, v in enumerate(q):
        if v >= target:
            if i == 0 or q[i] == q[i - 1]:
                return float(rs[i])
            t = (target - q[i - 1]) / (q[i] - q[i - 1])
            return float(math.exp(math.log(rs[i - 1]) + t * (math.log(rs[i]) - math.log(rs[i - 1]))))
    return math.inf


def _slope(ps, vals_by_p, idx=None, geo=False):
    y = []
    for k, p in enumerate(ps):
        v = vals_by_p[p] if idx is None else vals_by_p[p][idx[k]]
        if geo:
            if (v <= 0).any():
                return None
            y.append(np.mean(np.log2(v)))
        else:
            mu = v.mean()
            if mu <= 0:
                return None
            y.append(math.log2(mu))
    return float(np.polyfit(ps, y, 1)[0])


def slope_ci(ps, vals_by_p, geo=False, n_boot=N_BOOT_FIT, seed=12345):
    """Slope of log2 P(opt) against p (bits per added pair) with a percentile-bootstrap CI (instances resampled
    within each p). geo=False: log2 of the instance mean; geo=True: mean of log2 (geometric mean)."""
    ps = [p for p in ps if len(vals_by_p.get(p, [])) >= 5]
    if len(ps) < 3:
        return None
    vals = {p: np.asarray(vals_by_p[p], float) for p in ps}
    s0 = _slope(ps, vals, geo=geo)
    if s0 is None:
        return None
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(n_boot):
        s = _slope(ps, vals, [rng.integers(0, len(vals[p]), len(vals[p])) for p in ps], geo=geo)
        if s is not None:
            bs.append(s)
    return dict(slope=s0, lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)), ps=ps,
                n_boot_ok=len(bs))


def rstar_stats(rs, sub, base, n_boot=N_BOOT_FIT, seed=12345):
    Q = np.array([[x[f"q{r}"] for r in rs] for x in sub])
    L = np.array([x[base] for x in sub])
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(n_boot):
        i = rng.integers(0, len(sub), len(sub))
        bs.append(rstar(rs, Q[i].mean(0), L[i].mean()))
    per = [rstar(rs, Q[i], L[i]) for i in range(len(sub))]
    return dict(mean=rstar(rs, Q.mean(0), L.mean()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)),
                median_inst=float(np.median(per)), frac_inst_never=float(np.mean(np.isinf(per))),
                frac_inst_q_gt={str(r): float((Q[:, k] > L).mean()) for k, r in enumerate(rs)})


def cz_model():
    """Linear CZ(r) fits of the v3 12-qubit cost table (sequential CP circuit): pinned ring and free routing."""
    if not os.path.exists(HW_COST):
        return None
    rows = [x for x in load(HW_COST)["rows"] if x["config"] == "cp_seq"]
    fit = {}
    for routing in ("pinned", "free"):
        rr = sorted({x["r"] for x in rows if x["routing"] == routing})
        cz = [np.mean([x["cz"] for x in rows if x["routing"] == routing and x["r"] == r]) for r in rr]
        a, b = np.polyfit(rr, cz, 1)
        fit[routing] = dict(per_layer=float(a), offset=float(b), rs=rr, cz=[float(v) for v in cz],
                            n_inst=len({x["seed"] for x in rows if x["routing"] == routing}))
    return fit


def logical_2q(p, m):
    """Two-qubit gates of one logical layer: m p(p-1)/2 RZZ + (RXX + RYY) on every ring edge of every register."""
    return m * p * (p - 1) // 2 + 2 * p * len(D.ring_edges(m + 1))


METHODS = ["uniform", "uniform_nr", "ls", "ls_nr", "sa"]


def compute_stats(out):
    stats = dict(m={})
    for m in (2, 3):
        path = os.path.join(out, f"scale_m{m}.json")
        if not os.path.exists(path):
            continue
        data = load(path)
        rs = data["meta"]["rs"]
        rows = list(data["rows"].values())
        ps = sorted({x["p"] for x in rows if all(f"q{r}" in x for r in rs)})
        keys = METHODS + [f"q{r}" for r in rs]
        sm = dict(rs=rs, ps=ps, ramps=data["ramps"], timing=data["timing"], meta=data["meta"], subsets={}, transfer=[])
        for name in ("all", "filtered"):
            ss = dict(sizes={}, slopes={}, slopes_geo={})
            vals = {k: {} for k in keys}
            for p in ps:
                sub = [x for x in rows if x["p"] == p and (name == "all" or x["filt"])]
                e = dict(n=len(sub), N=(m + 1) ** p, qubits=p * (m + 1))
                if not sub:
                    ss["sizes"][str(p)] = e
                    continue
                for k in keys:
                    v = [x[k] for x in sub]
                    vals[k][p] = v
                    mu, lo, hi = V3.boot_ci(v)
                    e[k] = dict(mean=mu, lo=lo, hi=hi, n99_of_mean=n99(mu), n99_median=float(np.median([n99(a) for a in v])))
                for k, ek in (("ls", "ls_evals"), ("ls_nr", "ls_nr_evals"), ("sa", "sa_evals")):
                    e[ek] = float(np.mean([x[ek] for x in sub]))
                    e[k]["evals_to_solution_of_mean"] = e[k]["n99_of_mean"] * e[ek]
                    e[k]["evals_to_solution_median"] = float(np.median([n99(x[k]) * x[ek] for x in sub]))
                e["n_locmin"] = float(np.mean([x["n_locmin"] for x in sub]))
                e["greedy_opt"] = int(sum(x["greedy_opt"] for x in sub))
                e["opt_refuses"] = int(sum(x["opt_refuses"] for x in sub))
                e["p_rand_gt"] = int(sum(x["uniform"] > V.P_RAND_MAX for x in sub))
                if len(sub) >= 5:
                    e["rstar_ls"] = rstar_stats(rs, sub, "ls")
                    e["rstar_ls_nr"] = rstar_stats(rs, sub, "ls_nr")
                ss["sizes"][str(p)] = e
            for k in keys:
                ss["slopes"][k] = slope_ci(ps, vals[k])
                ss["slopes_geo"][k] = slope_ci(ps, vals[k], geo=True)
            sm["subsets"][name] = ss
        for key, e in sorted(data["transfer"].items(), key=lambda kv: (kv[1]["p"], kv[1]["r"])):
            for name in ("all", "filtered"):
                seeds = [str(x["seed"]) for x in rows if x["p"] == e["p"] and (name == "all" or x["filt"])]
                a = [e["q_own"][s] for s in seeds if s in e["q_own"]]
                b = [e["q_p4"][s] for s in seeds if s in e["q_own"]]
                if len(a) < 5:
                    continue
                d = V3.boot_ci(np.array(a) - np.array(b))
                sm["transfer"].append(dict(subset=name, p=e["p"], r=e["r"], n=len(a), dg=e["dg"], db=e["db"], centre=e["centre"],
                                           e_rel_p4=e["e_rel_centre"], e_rel_own=e["e_rel"], interior=e["interior"],
                                           search=e["search"], q_p4=float(np.mean(b)), q_own=float(np.mean(a)),
                                           diff=d[0], diff_lo=d[1], diff_hi=d[2], paired=V3.paired(a, b),
                                           sel_time_s=e["sel_time_s"]))
        # break-even depth with the own-size ramp, from the transfer depths only (coarse: few depths), same grid for both ramps
        sm["transfer_rstar"] = []
        tr = [x for x in sm["transfer"] if x["subset"] == "all"]
        for p in sorted({x["p"] for x in tr}):
            xs = sorted([x for x in tr if x["p"] == p], key=lambda x: x["r"])
            ls_mean = sm["subsets"]["all"]["sizes"][str(p)]["ls"]["mean"]
            trs = [x["r"] for x in xs]
            if len(trs) >= 2:
                sm["transfer_rstar"].append(dict(p=p, rs=trs, ls=ls_mean, rstar_own=rstar(trs, [x["q_own"] for x in xs], ls_mean),
                                                 rstar_p4=rstar(trs, [x["q_p4"] for x in xs], ls_mean),
                                                 rstar_p4_full=sm["subsets"]["all"]["sizes"][str(p)].get("rstar_ls", {}).get("mean")))
        stats["m"][str(m)] = sm

    # CZ estimate for r* (m = 2; 12 qubits measured in v3, 15 qubits scaled by the logical two-qubit gate count)
    fit = cz_model()
    if fit and "2" in stats["m"]:
        est = dict(fit=fit, rows=[], logical_2q={str(p): logical_2q(p, 2) for p in (4, 5)})
        for p in (4, 5):
            e = stats["m"]["2"]["subsets"]["all"]["sizes"].get(str(p), {})
            if "rstar_ls" not in e:
                continue
            f = logical_2q(p, 2) / logical_2q(4, 2)
            for base in ("rstar_ls", "rstar_ls_nr"):
                rst = e[base]["mean"]
                row = dict(p=p, qubits=3 * p, base=base, rstar=rst, scale_factor=f)
                for routing in ("pinned", "free"):
                    row[routing] = None if math.isinf(rst) else f * (fit[routing]["offset"] + fit[routing]["per_layer"] * rst)
                est["rows"].append(row)
        stats["cz"] = est
    save(os.path.join(out, "stats.json"), json.loads(json.dumps(stats).replace("Infinity", "null")))
    return stats


# ----------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------
INK, INK2, GRID, SURF = D.INK, D.INK2, D.GRID, D.SURF
Q_COL = {4: "#8ab8ec", 12: "#4f93dd", 32: "#1f66c2", 64: "#0c3c78"}      # depth = ordered quantity: one hue, light -> dark
M_COL = {2: "#2a78d6", 3: "#eb6834"}                                    # project categorical slots 1 and 2
LS_STYLE = V3.LS_STYLE


def _style(ax):
    V3._style(ax)
    ax.grid(axis="y", which="major", color=GRID, lw=0.8)


def make_plots(out, stats):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.titlesize": 11, "axes.labelsize": 10})
    made = []
    ms_ = [m for m in ("2", "3") if m in stats["m"]]
    if not ms_:
        return made

    # 1. P(opt) against p, log scale
    fig, axes = plt.subplots(1, len(ms_), figsize=(6.6 * len(ms_), 6.4), facecolor=SURF, squeeze=False)
    for ax, m in zip(axes[0], ms_):
        sm = stats["m"][m]
        sz = sm["subsets"]["all"]["sizes"]
        ps = [p for p in sm["ps"] if sz[str(p)]["n"]]
        _style(ax)

        def series(key):
            return (np.array([sz[str(p)][key]["mean"] for p in ps]), np.array([sz[str(p)][key]["lo"] for p in ps]),
                    np.array([sz[str(p)][key]["hi"] for p in ps]))
        ends = []
        for r in [r for r in REPORT_RS if r in sm["rs"]]:
            y, lo, hi = series(f"q{r}")
            ax.fill_between(ps, lo, hi, color=Q_COL[r], alpha=0.18, lw=0)
            ax.plot(ps, y, color=Q_COL[r], lw=2, marker="o", ms=6, mec=SURF, mew=1)
            ends.append((y[-1], f"QAOA r = {r}"))
        for key, ls, mk, lbl in (("ls", LS_STYLE, "s", "1-opt, egyenletes indítás"), ("ls_nr", (0, (4, 2)), "D", "1-opt, elutasítás nélküli indítás"),
                                 ("uniform", (0, (1, 2)), None, "egyenletes véletlen")):
            y, lo, hi = series(key)
            ok = y > 0
            ax.fill_between(np.array(ps)[ok], np.maximum(lo[ok], 1e-9), hi[ok], color=INK2, alpha=0.10, lw=0)
            ax.plot(np.array(ps)[ok], y[ok], color=INK2, lw=1.4, ls=ls, marker=mk, ms=5, mec=SURF, mew=1)
            ends.append((y[-1], lbl))
        ax.set_yscale("log")
        ends.sort(key=lambda t: -t[0])                       # direct labels at the right end, spread so they do not collide
        ly = [math.log10(v) for v, _ in ends]
        for i in range(1, len(ly)):
            ly[i] = min(ly[i], ly[i - 1] - 0.3)
        for (v, lbl), yy in zip(ends, ly):
            ax.annotate(lbl, (ps[-1], v), xytext=(ps[-1] + 0.25, 10 ** yy), fontsize=8, color=INK2, va="center",
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6, shrinkB=5))
        ax.set_xlim(ps[0] - 0.3, ps[-1] + 0.36 * (len(ps) + 3))
        ax.set_xticks(ps)
        ax.set_xticklabels([f"{p}\n({p*(int(m)+1)} q)" for p in ps])
        ax.set_xlabel("párok száma, p (qubit)", color=INK2)
        ax.set_title(f"m = {m} csatorna, n = {sz[str(ps[0])]['n']} szűretlen tesztpéldány méretenként", color=INK)
    axes[0][0].set_ylabel("P(optimum) mintánként / újraindításonként (log skála)", color=INK2)
    h = [Line2D([], [], color=Q_COL[r], lw=2, marker="o", ms=6, label=f"ideális CP-QAOA rámpa, r = {r}") for r in REPORT_RS]
    h += [Line2D([], [], color=INK2, lw=1.4, ls=LS_STYLE, marker="s", ms=5, label="klasszikus 1-opt, egyenletes véletlen indítás"),
          Line2D([], [], color=INK2, lw=1.4, ls=(0, (4, 2)), marker="D", ms=5, label="klasszikus 1-opt, elutasítás nélküli indítás"),
          Line2D([], [], color=INK2, lw=1.4, ls=(0, (1, 2)), label="egyenletes véletlen érvényes kiosztás")]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=8.5, labelcolor=INK)
    fig.suptitle("P(optimum) a méret függvényében: ideális (zajmentes) rögzített rámpa (p = 4-en választva) és klasszikus helyi keresés\n"
                 "sáv: 95%-os bootstrap konfidenciaintervallum a példányok fölött", color=INK, fontsize=11)
    fig.tight_layout(rect=(0, 0.1, 1, 0.91))
    fn = os.path.join(out, "p_opt_meret.png")
    fig.savefig(fn, dpi=150, facecolor=SURF)
    plt.close(fig)
    made.append(fn)

    # 2. break-even depth against p
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), facecolor=SURF, squeeze=False, sharey=True)
    rmax = max(stats["m"][m]["rs"][-1] for m in ms_)
    top = rmax * 1.45
    for ax, base, ttl in zip(axes[0], ("rstar_ls", "rstar_ls_nr"), ("egyenletes véletlen indítású 1-opt", "elutasítás nélküli indítású 1-opt")):
        _style(ax)
        for m in ms_:
            sm = stats["m"][m]
            sz = sm["subsets"]["all"]["sizes"]
            ps = [p for p in sm["ps"] if base in sz[str(p)]]
            off = -0.06 if m == "2" else 0.06
            x = np.array(ps) + off
            get = lambda k: np.array([sz[str(p)][base][k] if sz[str(p)][base][k] is not None else np.inf for p in ps], float)
            y, lo, hi = get("mean"), get("lo"), get("hi")
            fin = np.isfinite(y)
            col = M_COL[int(m)]
            ax.plot(x[fin], y[fin], color=col, lw=2, marker="o", ms=7, mec=SURF, mew=1)
            for xx, a, b, c in zip(x, y, lo, hi):
                if np.isfinite(a):
                    ax.plot([xx, xx], [b, min(c, top)], color=col, lw=1.2)
                else:
                    ax.plot([xx], [top], marker="^", ms=8, color=SURF, mec=col, mew=1.6)
            if fin.any():
                k = np.where(fin)[0][-1]
                ax.annotate(f"m = {m}", (x[k], y[k]), xytext=(8, -4), textcoords="offset points", fontsize=9, color=INK2)
            if base == "rstar_ls":                       # own-size ramp (coarse: from the transfer depths only)
                for t in sm.get("transfer_rstar", []):
                    if t["rstar_own"] is not None:
                        ax.plot([t["p"] + off], [t["rstar_own"]], marker="o", ms=8, color=SURF, mec=col, mew=1.8, zorder=5)
        ax.axhline(rmax, color=INK2, lw=1, ls=(0, (1, 2)))
        ax.text(0.01, rmax * 1.04, f"a vizsgált legnagyobb mélység (r = {rmax}); △: r* > {rmax}", transform=ax.get_yaxis_transform(),
                fontsize=8, color=INK2, va="bottom")
        ax.set_yscale("log")
        ax.set_yticks([v for v in (4, 8, 16, 32, 64) if v <= rmax])
        ax.set_yticklabels([str(v) for v in (4, 8, 16, 32, 64) if v <= rmax])
        ax.minorticks_off()
        ax.set_ylim(top=top * 1.25)
        ax.set_xlabel("párok száma, p", color=INK2)
        ax.set_title(f"viszonyítás: {ttl}", color=INK)
    axes[0][0].set_ylabel("megtérülési mélység, r* (log skála)", color=INK2)
    h = [Line2D([], [], color=M_COL[int(m)], lw=2, marker="o", ms=7, label=f"m = {m} csatorna ({int(m)+1} qubit / pár)") for m in ms_]
    h.append(Line2D([], [], color=SURF, mec=INK2, mew=1.8, marker="o", ms=8, lw=0,
                    label="üres kör (bal panel): a saját méreten újraválasztott rámpával, 3 mélységből interpolálva"))
    fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=9, labelcolor=INK)
    fig.suptitle("Megtérülési mélység: a legkisebb r, amelynél az ideális rámpa átlagos P(opt)-ja eléri a helyi keresés EGY újraindításáét\n"
                 "szűretlen tesztpéldányok; függőleges vonal: 95%-os bootstrap CI", color=INK, fontsize=11)
    fig.tight_layout(rect=(0, 0.08, 1, 0.94))
    fn = os.path.join(out, "r_csillag.png")
    fig.savefig(fn, dpi=150, facecolor=SURF)
    plt.close(fig)
    made.append(fn)
    return made


# ----------------------------------------------------------------------------
# Report (Hungarian)
# ----------------------------------------------------------------------------
def pc(e, d=1):
    return f"{100*e['mean']:.{d}f} [{100*e['lo']:.{d}f}; {100*e['hi']:.{d}f}]"


def pc_auto(e):
    d = 1 if e["mean"] >= 0.01 else (2 if e["mean"] >= 0.001 else 4)
    return pc(e, d)


def fr(v, rmax, d=1):
    return f"> {rmax}" if v is None or math.isinf(v) else (f"≤ {v:.0f}" if v <= 1 else f"{v:.{d}f}")


def fn_(v):
    if v is None or math.isinf(v):
        return "∞"
    return f"{v:.1f}" if v < 100 else f"{v:.0f}"


def sl(e):
    return "n/a" if e is None else f"{e['slope']:+.2f} [{e['lo']:+.2f}; {e['hi']:+.2f}]"


def make_report(out):
    stats = compute_stats(out)
    stats = json.loads(json.dumps(stats).replace("Infinity", "null"))
    plots = make_plots(out, stats)
    L = []
    w = L.append
    ms_ = [m for m in ("2", "3") if m in stats["m"]]
    w("# D2D csatornakiosztás – skálázási vizsgálat: az ideális CP-QAOA rámpa és a klasszikus helyi keresés a méret függvényében\n")
    w("*Ezt a fájlt a `d2d_scale.py --report` állítja elő a `scale_m2.json` / `scale_m3.json` fájlokból. Minden QAOA-szám IDEÁLIS (zajmentes), "
      "egzakt állapotvektor-érték az érvényes altérben; a helyi keresés számai is egzaktak (minden indítás felsorolva). Csak a szimulált lehűtés mintavételezett. "
      "Hardveres futás nem volt.*\n")
    w("**Kérdés.** Hogyan csökken a mintánkénti P(optimum) a párok számával az ideális, tanítás nélküli CP-rámpánál és egy egyszerű klasszikus helyi keresésnél, "
      "és mekkora r* mélység kellene ahhoz, hogy a rámpa egy mintája annyit érjen, mint a helyi keresés EGY újraindítása?\n")

    w("## 1. Módszer\n")
    for m in ms_:
        sm = stats["m"][m]
        w(f"- m = {m}: p = {sm['ps'][0]}…{sm['ps'][-1]} ({sm['ps'][0]*(int(m)+1)}…{sm['ps'][-1]*(int(m)+1)} qubit), "
          f"{sm['meta']['n_test']} SZŰRETLEN tesztpéldány méretenként (`make_instance_v2`, magok {sm['meta']['seed_test']}-től), "
          f"mélységek r ∈ {{{', '.join(str(r) for r in sm['rs'])}}}.")
    w("- A v3 szűrőjének két feltételét (a mohó nem optimális; egyenletes érvényes P(opt) ≤ 0,02) példányonként rögzítettük; minden táblázat megvan a szűrt részhalmazra is (5. szakasz).")
    w("- QAOA: one-hot regiszterek, W-kezdőállapot, sorozatos gyűrű-XY keverő, v3 előjel (`H_M = −Σ(XX+YY)`), rögzített lineáris rámpa. "
      f"**Elsődleges rámpa:** minden r-re külön (Δγ, Δβ), a p = {P_SEL}-es KIVÁLASZTÓ példányokon ({stats['m'][ms_[0]]['meta']['n_sel']} db, magok {SEED_SEL}-től, szintén szűretlen) "
      "a v3 szabályával (a `⟨H⟩/⟨H⟩_W` átlaga; 0,05 × 0,025 rács automatikus tartománybővítéssel, majd 5-ször finomabb helyi rács), és változatlanul alkalmazva minden p-re. "
      "Mélyebb r-hez nem használtunk sekélyebb rámpát.")
    w("- Klasszikus alapszintek: egyenletes véletlen érvényes kiosztás; 1-opt helyi keresés (`d2d_v2.local_search` lépésrendje: a legjobb javító egy-pár-átsorolás, elutasítással együtt) "
      "egyenletes véletlen indításból, illetve elutasítás nélküli véletlen indításból (egyenletes az m^p elutasításmentes kiosztáson) – mindkettő egzaktul, az összes indítás felsorolásával; "
      f"szimulált lehűtés a v2 beállításaival ({SA_RESTARTS} újraindítás × {SA_STEPS} lépés példányonként).")
    w("- Költségkiértékelés a helyi keresésnél: 1 + p·m·(javító lépések + 1), ahogy a `d2d_v2.local_search` ténylegesen számol (az utolsó kör csak megerősíti a helyi minimumot).")
    w("- N99 = ln 0,01 / ln(1 − P): ennyi független minta / újraindítás kell ahhoz, hogy 99% eséllyel legalább egyszer optimumot lássunk.\n")

    w("## 2. A választott rámpák (p = 4 kiválasztó halmaz)\n")
    w("| r | " + " | ".join(f"m = {m}: Δγ; Δβ; ⟨H⟩/⟨H⟩_W; kiválasztó P(opt) %; belső pont?" for m in ms_) + " |")
    w("|---|" + "---|" * len(ms_))
    all_rs = sorted({r for m in ms_ for r in stats["m"][m]["rs"]})
    for r in all_rs:
        cells = []
        for m in ms_:
            e = stats["m"][m]["ramps"].get(str(r))
            cells.append("–" if e is None else f"{e['dg']:.2f}; {e['db']:.3f}; {e['e_rel']:.3f}; {100*e['sel_p_opt']:.1f}; {'igen' if e['interior'] else 'NEM (tartományhatár)'}")
        w(f"| {r} | " + " | ".join(cells) + " |")
    w("")

    w("## 3. P(optimum) a méret függvényében – szűretlen tesztpéldányok\n")
    w("Átlag [95% bootstrap CI a példányok fölött], %. QAOA: egy minta; helyi keresés és SA: egy újraindítás.\n")
    for m in ms_:
        sm = stats["m"][m]
        sz = sm["subsets"]["all"]["sizes"]
        rr = [r for r in REPORT_RS if r in sm["rs"]]
        w(f"**m = {m}**\n")
        w("| p | qubit | érvényes kiosztás | egyenletes | " + " | ".join(f"QAOA r = {r}" for r in rr)
          + " | 1-opt, egyenletes indítás | 1-opt, elutasítás nélküli indítás | SA |")
        w("|---|---|---|---|" + "---|" * len(rr) + "---|---|---|")
        for p in sm["ps"]:
            e = sz[str(p)]
            w(f"| {p} | {e['qubits']} | {e['N']} | {pc_auto(e['uniform'])} | " + " | ".join(pc(e[f"q{r}"]) for r in rr)
              + f" | **{pc(e['ls'])}** | {pc(e['ls_nr'])} | {pc(e['sa'])} |")
        w("")
    w("![P(opt) a méret függvényében](p_opt_meret.png)\n")

    w("### Csökkenési meredekség\n")
    w("A log2 P(opt) lineáris illesztése p-re: bit / hozzáadott pár (negatívabb = gyorsabban fogy). Első érték: a példányátlag logaritmusa; zárójelben a geometriai átlagé. "
      "[95% bootstrap CI, a példányok méretenkénti újramintavételezésével.] A mély rámpák kis p-n már telítődnek (P(opt) közel 100%), ott az illesztett egyenes nem aszimptotikus kitevő.\n")
    w("| módszer | " + " | ".join(f"m = {m} (p = {stats['m'][m]['ps'][0]}…{stats['m'][m]['ps'][-1]})" for m in ms_) + " |")
    w("|---|" + "---|" * len(ms_))
    names = [("uniform", "egyenletes véletlen")] + [(f"q{r}", f"QAOA r = {r}") for r in all_rs] + \
            [("ls", "**1-opt, egyenletes indítás**"), ("ls_nr", "1-opt, elutasítás nélküli indítás"), ("sa", "SA (v2 beállítás)")]
    for k, lbl in names:
        cells = []
        for m in ms_:
            s = stats["m"][m]["subsets"]["all"]
            a, g = s["slopes"].get(k), s["slopes_geo"].get(k)
            cells.append(sl(a) + (f" ({g['slope']:+.2f})" if g else ""))
        w(f"| {lbl} | " + " | ".join(cells) + " |")
    w("")

    w("## 4. Megtérülési mélység (r*) és a megoldásig szükséges minták\n")
    w("r*: a legkisebb mélység, amelynél a QAOA példányátlagos P(opt)-ja eléri a helyi keresés egy újraindításáét (log r-ben interpolálva a vizsgált mélységek között) "
      "[95% bootstrap CI]; „példánymedián”: a példányonként számolt r* mediánja.\n")
    for m in ms_:
        sm = stats["m"][m]
        sz = sm["subsets"]["all"]["sizes"]
        rmax = sm["rs"][-1]
        w(f"**m = {m}**\n")
        w("| p | qubit | r* az egyenletes indítású 1-opt ellen | példánymedián | r* az elutasítás nélküli indítású 1-opt ellen | példánymedián | "
          + " | ".join(f"QAOA > 1-opt a példányok ennyi %-án, r = {r}" for r in REPORT_RS if r in sm["rs"]) + " |")
        w("|---|---|---|---|---|---|" + "---|" * len([r for r in REPORT_RS if r in sm["rs"]]))
        for p in sm["ps"]:
            e = sz[str(p)]
            if "rstar_ls" not in e:
                continue
            a, b = e["rstar_ls"], e["rstar_ls_nr"]
            w(f"| {p} | {e['qubits']} | **{fr(a['mean'], rmax)}** [{fr(a['lo'], rmax)}; {fr(a['hi'], rmax)}] | {fr(a['median_inst'], rmax)} | "
              f"{fr(b['mean'], rmax)} [{fr(b['lo'], rmax)}; {fr(b['hi'], rmax)}] | {fr(b['median_inst'], rmax)} | "
              + " | ".join(f"{100*a['frac_inst_q_gt'][str(r)]:.0f}" for r in REPORT_RS if r in sm["rs"]) + " |")
        w("")
    w("![r* a méret függvényében](r_csillag.png)\n")

    w("### N99 és költségkiértékelés a megoldásig\n")
    w("N99 a példányátlagos P(opt)-ból (zárójelben a példányonkénti N99 mediánja). A helyi keresésnél és az SA-nál a megoldásig szükséges költségkiértékelés = N99 × kiértékelés / újraindítás "
      "(példánymedián). Egy QAOA-minta egy teljes áramkör-futtatás; egy költségkiértékelés egy O(p) klasszikus művelet – a két oszlop nem azonos egység.\n")
    for m in ms_:
        sm = stats["m"][m]
        sz = sm["subsets"]["all"]["sizes"]
        rr = [r for r in REPORT_RS if r in sm["rs"]]
        w(f"**m = {m}**\n")
        w("| p | " + " | ".join(f"N99 QAOA r = {r}" for r in rr) + " | N99 1-opt (egyenletes) | N99 1-opt (elut. nélküli) | kiértékelés / 1-opt újraindítás (egyenletes; elut. nélküli) | "
          "1-opt: kiértékelés a megoldásig (egyenletes; elut. nélküli) | SA: P(opt) / újraindítás %; kiértékelés a megoldásig |")
        w("|---|" + "---|" * len(rr) + "---|---|---|---|---|")
        for p in sm["ps"]:
            e = sz[str(p)]
            nn = lambda k: f"{fn_(e[k]['n99_of_mean'])} ({fn_(e[k]['n99_median'])})"
            w(f"| {p} | " + " | ".join(nn(f"q{r}") for r in rr) + f" | {nn('ls')} | {nn('ls_nr')} | {e['ls_evals']:.0f}; {e['ls_nr_evals']:.0f} | "
              f"{fn_(e['ls']['evals_to_solution_median'])}; {fn_(e['ls_nr']['evals_to_solution_median'])} | "
              f"{100*e['sa']['mean']:.1f}; {fn_(e['sa']['evals_to_solution_median'])} |")
        w("")

    cz = stats.get("cz")
    if cz and cz["rows"]:
        f = cz["fit"]
        w("### CZ-BECSLÉS az r* mélységre (m = 2)\n")
        w(f"**Ez becslés, nem mérés.** A v3 `hw_cost.json` 12 qubites, sorozatos keverős CZ-számaira (FakeKingston, r = {f['pinned']['rs'][0]}…{f['pinned']['rs'][-1]}) illesztett egyenes: "
          f"rögzített gyűrűn {f['pinned']['offset']:.0f} + {f['pinned']['per_layer']:.0f}·r CZ ({f['pinned']['n_inst']} példány), szabad útválasztással "
          f"{f['free']['offset']:.0f} + {f['free']['per_layer']:.0f}·r CZ ({f['free']['n_inst']} példány), r* -ig extrapolálva (a mért tartomány r ≤ {f['pinned']['rs'][-1]}). "
          f"15 qubitre nincs mért CZ-szám: a 12 qubites egyenest a logikai kétqubites kapuk rétegenkénti számának arányával szoroztuk "
          f"({cz['logical_2q']['5']} / {cz['logical_2q']['4']}), azonos útválasztási többletet feltételezve – ez inkább alsó becslés, és 15 qubitre a „rögzített gyűrű” csak névleges.\n")
        w("| qubit | viszonyítás | r* | CZ (rögzített gyűrű meredeksége) | CZ (szabad útválasztás meredeksége) |")
        w("|---|---|---|---|---|")
        for x in cz["rows"]:
            b = "1-opt, egyenletes indítás" if x["base"] == "rstar_ls" else "1-opt, elutasítás nélküli indítás"
            czs = lambda v: "n/a (r* > 64)" if v is None else f"≈ {round(v, -1):.0f}"
            w(f"| {x['qubits']} | {b} | {fr(x['rstar'], 64)} | {czs(x['pinned'])} | {czs(x['free'])} |")
        w("\nÖsszevetésül: a v3 zajos szimulációja szerint a 12 qubites áramkörnél már r = 3–4 (kb. 400–550 CZ) mellett a zaj dönt.\n")

    w("## 5. Szűrt és szűretlen példányok (kiválasztási torzítás)\n")
    w("Szűrt = a v3 szűrőjén átmenő példányok (a mohó nem optimális ÉS egyenletes érvényes P(opt) ≤ 0,02). Átlagos P(opt) % és r*.\n")
    for m in ms_:
        sm = stats["m"][m]
        A, F = sm["subsets"]["all"]["sizes"], sm["subsets"]["filtered"]["sizes"]
        rmax = sm["rs"][-1]
        rr = [r for r in (12, 32) if r in sm["rs"]]
        w(f"**m = {m}**\n")
        w("| p | n szűrt / összes | kiesik: mohó optimális | kiesik: P(opt) > 0,02 | 1-opt (egyenletes): összes → szűrt | "
          + " | ".join(f"QAOA r = {r}: összes → szűrt" for r in rr) + " | r*: összes → szűrt |")
        w("|---|---|---|---|---|" + "---|" * len(rr) + "---|")
        for p in sm["ps"]:
            a, f_ = A[str(p)], F[str(p)]
            if f_["n"] == 0:
                w(f"| {p} | 0 / {a['n']} | {a['greedy_opt']} | {a['p_rand_gt']} | – | " + " | ".join("–" for _ in rr) + " | – |")
                continue
            rs_f = fr(f_["rstar_ls"]["mean"], rmax) if "rstar_ls" in f_ else "n/a (n < 5)"
            w(f"| {p} | {f_['n']} / {a['n']} | {a['greedy_opt']} | {a['p_rand_gt']} | {100*a['ls']['mean']:.1f} → {100*f_['ls']['mean']:.1f} | "
              + " | ".join(f"{100*a[f'q{r}']['mean']:.1f} → {100*f_[f'q{r}']['mean']:.1f}" for r in rr)
              + f" | {fr(a['rstar_ls']['mean'], rmax) if 'rstar_ls' in a else 'n/a'} → {rs_f} |")
        w("")
        sa_, sf_ = sm["subsets"]["all"]["slopes"], sm["subsets"]["filtered"]["slopes"]
        w("Meredekség (bit / pár), összes → szűrt: " + "; ".join(
            f"{lbl}: {sa_[k]['slope']:+.2f} → {sf_[k]['slope']:+.2f}" for k, lbl in
            [("ls", "1-opt"), ("ls_nr", "1-opt elut. nélküli")] + [(f"q{r}", f"QAOA r = {r}") for r in REPORT_RS if r in sm["rs"]]
            if sa_.get(k) and sf_.get(k)) + ".\n")

    w("## 6. Az átvitel ára: saját méreten újraválasztott rámpa\n")
    w("A rámpát a saját méret 10 kiválasztó példányán újraválasztottuk (ugyanaz az energia-szabály). Keresés: legfeljebb "
      f"{C2F_MAX_N} amplitúdóig durva-finom rács (v3 `select_ramp_c2f`, a p = 4-es optimumból is indítva), fölötte csak HELYI keresés a p = 4-es rámpa körül "
      "(7 × 7 ablak, szélre eső optimumnál újraközpontozva, majd 5 × 5). Ebben a futásban minden méret a durva-finom rácsot kapta (Δγ ≤ 4, Δβ ≤ 1 tartomány). "
      "A szabály az energiát minimalizálja, nem a P(opt)-ot, ezért a saját rámpa P(opt)-ja kisebb is lehet. Teszt P(opt) %, páros különbség [95% CI].\n")
    w("| m | p | qubit | r | p = 4 rámpa (Δγ; Δβ) | saját rámpa (Δγ; Δβ) | ⟨H⟩/⟨H⟩_W a kiválasztón: p = 4 → saját | teszt P(opt): p = 4 rámpa | saját rámpa | nyereség (százalékpont) | Wilcoxon p | belső pont? |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for m in ms_:
        for x in stats["m"][m]["transfer"]:
            if x["subset"] != "all":
                continue
            w(f"| {m} | {x['p']} | {x['p']*(int(m)+1)} | {x['r']} | {x['centre'][0]:.2f}; {x['centre'][1]:.3f} | {x['dg']:.2f}; {x['db']:.3f} | "
              f"{x['e_rel_p4']:.4f} → {x['e_rel_own']:.4f} | {100*x['q_p4']:.2f} | {100*x['q_own']:.2f} | "
              f"{100*x['diff']:+.2f} [{100*x['diff_lo']:+.2f}; {100*x['diff_hi']:+.2f}] | {x['paired']['wilcoxon_p']:.2g} | {'igen' if x['interior'] else 'nem'} |")
    w("")
    w("**r* a saját méreten választott rámpával** (durva: csak a három újraválasztott mélységből, log r-ben interpolálva; az egyenletes indítású 1-opt ellen). "
      "Összevetésül ugyanebből a három mélységből a p = 4-es rámpával, és a teljes mélységrácsból (4. szakasz):\n")
    w("| m | p | qubit | mélységek | r* saját rámpával | r* p = 4 rámpával (ugyanaz a 3 mélység) | r* p = 4 rámpával (teljes rács) |")
    w("|---|---|---|---|---|---|---|")
    for m in ms_:
        for x in stats["m"][m].get("transfer_rstar", []):
            rm = x["rs"][-1]
            w(f"| {m} | {x['p']} | {x['p']*(int(m)+1)} | {', '.join(str(r) for r in x['rs'])} | {fr(x['rstar_own'], rm)} | {fr(x['rstar_p4'], rm)} | {fr(x['rstar_p4_full'], 64)} |")
    w("")

    w("## 7. Futási idők\n")
    for m in ms_:
        t = stats["m"][m]["timing"]
        w(f"- m = {m}: rámpaválasztás {t.get('ramp_s', 0)/60:.1f} perc; teljes futás {t.get('total_s', 0)/60:.1f} perc "
          f"({stats['m'][m]['meta']['threads']} BLAS-szál, BelowNormal prioritás).")
    w("")
    w("## 8. Fájlok\n")
    w("- `scale_m2.json`, `scale_m3.json`: rámpák, példányonkénti sorok, átviteli változat; `stats.json`: az összesítések.")
    for fn in plots:
        w(f"- `{os.path.basename(fn)}`")
    body = "\n".join(L) + "\n"
    concl = os.path.join(out, "kovetkeztetes.md")       # hand-written reading of the tables, kept across --report runs
    if os.path.exists(concl):
        with open(concl, encoding="utf-8") as f:
            body = body.replace("## 1. Módszer\n", f.read().rstrip() + "\n\n## 1. Módszer\n", 1)
    path = os.path.join(out, "eredmenyek_scale.md")
    with open(path, "w", encoding="utf-8") as f:
        f.write(body)
    log("report ->", path, "| plots:", ", ".join(plots))
    return stats


# ----------------------------------------------------------------------------
# Self-test
# ----------------------------------------------------------------------------
def selftest():
    import itertools
    t0 = time.time()
    rng = np.random.default_rng(5)

    # 1. cost table == assign_cost (all assignments on small sizes, random ones on a large size)
    for (p, m, seed) in [(4, 2, 2000), (5, 2, 2001), (4, 3, 2002), (5, 3, 2003)]:
        inst = V.make_instance_v2(p, m, seed)
        C = cost_table(inst)
        ref = np.array([D.assign_cost(inst, a) for a in itertools.product(range(m + 1), repeat=p)])
        assert np.array_equal(C.ravel(), ref), (p, m)
        assert np.array_equal(C.ravel(), V.all_costs(inst))
    inst = V.make_instance_v2(11, 2, 2000)
    C = cost_table(inst)
    for _ in range(300):
        a = rng.integers(0, 3, 11)
        assert C[tuple(a)] == D.assign_cost(inst, list(a))
    log("selftest 1 OK: cost table == d2d_qaoa.assign_cost (4 small sizes exhaustively, 300 random assignments at p = 11)")

    # 2. ramp schedule == v3
    for r in (1, 3, 8, 64):
        g, b = ramp_sched(2.1, 0.23, r)
        assert np.allclose(np.concatenate([g, b]), V3.ramp(2.1, 0.23, r), atol=0, rtol=1e-15)
    log("selftest 2 OK: ramp schedule == d2d_v3.ramp")

    # 3. simulator == d2d_v3.CP3 (12 qubits and larger, m = 2 and 3; single and batched)
    worst = 0.0
    for (p, m, seed) in [(4, 2, 2000), (4, 2, 1013), (5, 2, 2001), (7, 2, 2002), (4, 3, 2003), (5, 3, 2004)]:
        inst = V.make_instance_v2(p, m, seed)
        sim, ref = Sim(inst), V3.CP3(inst)
        assert abs(sim.scale - ref.scale) < 1e-12 and np.array_equal(sim.c, ref.c) and abs(sim.e_w - ref.e_w) < 1e-12
        for r, dg, db in [(1, 1.8, 0.3), (8, 2.33, 0.18), (24, 3.1, 0.21)]:
            d = np.abs(sim.probs(dg, db, r) - ref.probs(V3.ramp(dg, db, r), "seq")).max()
            worst = max(worst, d)
            assert d < 1e-12, (p, m, r, d)
        G = rng.uniform(0, 3, (5, 6))
        bt = rng.uniform(0, 0.4, 6)
        d = np.abs(sim.evolve(G, bt) - ref.evolve(G, bt, "seq")).max()
        worst = max(worst, d)
        assert d < 1e-12, (p, m, "batch", d)
        assert abs(sim.evolve(G, bt).sum(1) - 1).max() < 1e-12
    log(f"selftest 3 OK: Sim == d2d_v3.CP3 on 12-21 qubit instances, m = 2 and 3, single and batched (max |dP| = {worst:.1e})")

    # 4. v3 ramp selection gives the same result on Sim as on CP3
    insts = [V.make_instance_v2(4, 2, SEED_SEL + i) for i in range(3)]
    a = V3.select_ramp_full([Sim(i) for i in insts], "cp_seq", 3)
    b = V3.select_ramp_full([V3.CP3(i) for i in insts], "cp_seq", 3)
    assert (a["dg"], a["db"]) == (b["dg"], b["db"]) and abs(a["e_rel"] - b["e_rel"]) < 1e-12
    loc = select_local_recentre([Sim(i) for i in insts], 3, (a["dg"] + 0.4, a["db"] + 0.1))
    assert loc["e_rel"] <= a["e_rel"] + 2e-4 and loc["shifts"] >= 1, loc
    log(f"selftest 4 OK: d2d_v3.select_ramp_full on Sim == on CP3 (dg {a['dg']}, db {a['db']}); the re-centring local search "
        f"finds it from an offset start (E {loc['e_rel']:.5f} vs {a['e_rel']:.5f}, {loc['shifts']} shifts)")

    # 5. vectorised local search == d2d_v2.local_search; evaluation count == d2d_v3.ls_all_starts
    for (p, m, seed) in [(4, 2, 2000), (5, 2, 2001), (4, 3, 2002)]:
        inst = V.make_instance_v2(p, m, seed)
        C = cost_table(inst)
        final, steps = ls_table(C)
        ref = V3.ls_all_starts(inst, float(C.min()))
        hit = C.ravel()[final] == C.min()
        assert abs(hit.mean() - ref["p_opt"]) < 1e-12
        assert abs(ls_evals(steps, p, m).mean() - ref["mean_cost_evals"]) < 1e-9, (ls_evals(steps, p, m).mean(), ref["mean_cost_evals"])
        assert len(set(final.tolist())) == ref["n_local_minima"]
    n_chk = 0
    for (p, m, seed) in [(8, 2, 2003), (10, 2, 2004), (7, 3, 2005)]:
        inst = V.make_instance_v2(p, m, seed)
        C = cost_table(inst)
        final, steps = ls_table(C)
        s = m + 1
        for _ in range(25):
            a = rng.integers(0, s, p)
            idx = int(sum(int(a[k]) * s ** (p - 1 - k) for k in range(p)))
            la, lc = V.local_search(inst, list(a))
            assert int(sum(int(la[k]) * s ** (p - 1 - k) for k in range(p))) == int(final[idx]) and lc == C.ravel()[final[idx]]
            n_chk += 1
        nr = norefuse_mask(p, m)
        A = np.array(list(itertools.product(range(s), repeat=p)))
        assert np.array_equal(nr, (A < m).all(1)) and nr.sum() == m ** p
    log(f"selftest 5 OK: pointer-table local search == d2d_v2.local_search (all starts on 3 small sizes incl. evaluation count and "
        f"number of local minima; {n_chk} random starts at p = 7-10: same end point); no-refusal mask checked")

    # 6. table SA == d2d_v2.simulated_annealing for the same random stream
    inst = V.make_instance_v2(5, 2, 2001)
    c = cost_table(inst).ravel()
    a = sa_table(inst, c, np.random.default_rng(11), restarts=3, steps=400)
    b = V.simulated_annealing(inst, np.random.default_rng(11), restarts=3, steps=400)
    assert a == b, (a, b)
    log("selftest 6 OK: table-lookup SA == d2d_v2.simulated_annealing (same random stream)")

    # 7. statistics helpers
    assert abs(rstar([1, 2, 4, 8], [0.1, 0.2, 0.4, 0.8], 0.3) - math.exp((math.log(2) + math.log(4)) / 2)) < 1e-12
    assert rstar([1, 2, 4], [0.5, 0.6, 0.7], 0.4) == 1.0 and math.isinf(rstar([1, 2, 4], [0.1, 0.2, 0.3], 0.4))
    assert abs(n99(0.5) - math.log(0.01) / math.log(0.5)) < 1e-12 and n99(1.0) == 1.0 and math.isinf(n99(0.0))
    vb = {p: np.full(6, 2.0 ** (-0.5 * p)) for p in (4, 5, 6, 7)}
    s = slope_ci([4, 5, 6, 7], vb, n_boot=50)
    assert abs(s["slope"] + 0.5) < 1e-12 and abs(s["lo"] + 0.5) < 1e-12
    assert logical_2q(4, 2) == 36 and _chunks(12) == [3, 3, 3, 3] and _chunks(4) == [2, 2] and sum(_chunks(7)) == 7
    log(f"selftest 7 OK: r* interpolation, N99, slope fit. ALL SELF-TESTS PASSED [{time.time()-t0:.0f}s]")


def main():
    for _st in (sys.stdout, sys.stderr):
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    for f in ("selftest", "quick", "run", "report"):
        ap.add_argument("--" + f, action="store_true")
    ap.add_argument("--out", default=None)
    ap.add_argument("--m", type=int, default=None, help="only this number of channels (2 or 3); one process per m")
    ap.add_argument("--pmax", type=int, default=None, help="drop sizes above this p")
    args = ap.parse_args()
    V3.set_low_priority()
    if args.selftest:
        selftest()
        return
    out = args.out or os.path.join(HERE, "results_scale_quick" if args.quick else "results_scale")
    if not os.path.isabs(out):
        out = os.path.join(HERE, out)
    ms = [args.m] if args.m else [2, 3]
    if args.quick:
        for m in ms:
            run(out, m, [4, 5, 6] if m == 2 else [4, 5], [1, 2, 4, 8], 2, 2, [6] if m == 2 else [5], [4])
        make_report(out)
        return
    if args.run:
        for m in ms:
            ps = [p for p in PS[m] if args.pmax is None or p <= args.pmax]
            run(out, m, ps, RS, N_TEST, N_SEL, [p for p in TRANSFER_PS[m] if p in ps], TRANSFER_RS)
    if args.report:
        make_report(out)


if __name__ == "__main__":
    main()
