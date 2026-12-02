#!/usr/bin/env python
"""QAOA demo for the D2D channel-assignment QUBO (simplified Nemkin et al., Sec. 3).

Two variants: penalty QAOA (reference) and constraint-preserving QAOA
(W-state start + ring-XY mixer, no penalty term).

Usage:
    python d2d_qaoa.py --selftest
    python d2d_qaoa.py --quick
    python d2d_qaoa.py            # full experiment
    python d2d_qaoa.py --report   # only regenerate plots/tables from results.json
"""
import argparse
import itertools
import json
import math
import os
import sys
import time

import numpy as np

GAMMA_REFUSE = 15.0
LAMBDA = 16.0
ALPHA = 3.5
SHOTS = 4096
SEED_SIM = 12345
VARIANTS = ["penalty", "cp"]
SIZES = [(3, 2), (4, 2), (5, 2), (4, 3)]
HERE = os.path.dirname(os.path.abspath(__file__))
# sha256 over qubo diag/truecost, exact_opt and greedy of the 20 v1 instances (seeds 0..4), computed
# with the code before build_qubo/assign_cost/greedy were generalised (see selftest 6)
V1_DIGESTS = {
    (3, 2): "47c8ac48ddf4e4b82896d5fb14497d4ac29c43c5cacf41c3cf13ac28098afd7b",
    (4, 2): "e019612da8423ea90da6a8e2af4e4e01a424160f82b8b26f62e8d19c787bedc8",
    (5, 2): "8558286669b9e056891ff5784355cb99c945d1e231df53e29ba16108df5f2e3d",
    (4, 3): "92ea1e08fcad473af9d1039fd681b840fe613aa25259d52e2a61923580d97b77",
}


def log(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------
# Instance, baselines
# ----------------------------------------------------------------------------
def make_instance(p, m, seed):
    rng = np.random.default_rng([seed, p, m])
    pts = rng.uniform(0, 500, (p, 2))
    P = rng.uniform(1, 10, p)
    f = np.clip(rng.rayleigh(1.0, p), 0, 1000)
    d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
    off = ~np.eye(p, dtype=bool)
    full = P[:, None] * f[:, None] ** 2 / np.where(off, d, 1.0) ** ALPHA
    raw = np.where(off, full, 0.0)
    lo, hi = raw[off].min(), raw[off].max()
    if hi == lo:
        q = np.ones((p, p))
    else:
        q = np.rint(1 + 4 * (raw - lo) / (hi - lo))
    beta = np.where(off, q, 0.0)
    return dict(p=p, m=m, seed=seed, beta=beta, raw=raw, gamma=GAMMA_REFUSE)


def _bkl(beta, k, l, j):
    """Interference k->l on channel j; beta is (p,p) (channel independent, v1) or (p,p,m)."""
    return beta[k, l] if beta.ndim == 2 else beta[k, l, j]


def _gam(inst, k):
    """Refusal cost of pair k; inst["gamma"] is a scalar (v1) or an array of shape (p,)."""
    g = inst["gamma"]
    return g if np.ndim(g) == 0 else g[k]


def assign_cost(inst, a):
    """Cost of a feasible assignment a[k] in 0..m (m = refused)."""
    p, m, beta = inst["p"], inst["m"], inst["beta"]
    c = 0.0
    for k in range(p):
        if a[k] == m:
            c += _gam(inst, k)
            continue
        for l in range(p):
            if l != k and a[l] == a[k]:
                c += _bkl(beta, k, l, a[k])
    return c


def exact_opt(inst):
    p, m = inst["p"], inst["m"]
    costs = np.array([assign_cost(inst, a) for a in itertools.product(range(m + 1), repeat=p)])
    return dict(opt=float(costs.min()), worst=float(costs.max()), mean=float(costs.mean()),
                n_opt=int((costs == costs.min()).sum()), n_feas=len(costs))


def uniform_quality(p, m, seed):
    """Quality of uniform random feasible sampling (what the W-state start alone gives)."""
    base = exact_opt(make_instance(p, m, seed))
    return (base["worst"] - base["mean"]) / (base["worst"] - base["opt"])


def greedy_assign(inst):
    """Greedy assignment: pairs by decreasing total interference, each takes its cheapest option."""
    p, m, beta = inst["p"], inst["m"], inst["beta"]
    if beta.ndim == 2:
        sym = beta + beta.T
        tot = sym.sum(1)
    else:
        sym = beta + beta.transpose(1, 0, 2)
        tot = sym.sum(2).sum(1) / m  # mean over channels
    order = np.argsort(-tot, kind="stable")
    a = [None] * p
    for k in order:
        opts = []
        for j in range(m):
            opts.append(sum(_bkl(sym, k, l, j) for l in range(p) if a[l] == j))
        opts.append(_gam(inst, k))
        a[k] = int(np.argmin(opts))
    return a


def greedy(inst):
    return assign_cost(inst, greedy_assign(inst))


# ----------------------------------------------------------------------------
# QUBO / Ising
# ----------------------------------------------------------------------------
def qidx(m, k, j):
    return k * (m + 1) + j


def build_qubo(inst, penalty, lam=None):
    """QUBO of the assignment problem. beta: (p,p) or (p,p,m); gamma: scalar or (p,); lam: penalty weight."""
    p, m, beta = inst["p"], inst["m"], inst["beta"]
    lam = LAMBDA if lam is None else lam
    n = p * (m + 1)
    h = np.zeros(n)
    Q = np.zeros((n, n))  # strictly upper triangular
    const = 0.0
    for k in range(p):
        h[qidx(m, k, m)] += _gam(inst, k)
    for k in range(p):
        for l in range(k + 1, p):
            for j in range(m):
                Q[qidx(m, k, j), qidx(m, l, j)] += _bkl(beta, k, l, j) + _bkl(beta, l, k, j)
    if penalty:
        # lambda * (sum_j x_j - 1)^2 = lambda * (1 - sum x_j + 2 sum_{i<j} x_i x_j)
        for k in range(p):
            const += lam
            for j in range(m + 1):
                h[qidx(m, k, j)] -= lam
            for i in range(m + 1):
                for j in range(i + 1, m + 1):
                    Q[qidx(m, k, i), qidx(m, k, j)] += 2 * lam
    return const, h, Q


def to_ising(const, h, Q):
    """x = (1 - Z)/2.  Returns (const, hz, J) with E = const + hz.Z + sum J ZZ."""
    n = len(h)
    c = const + h.sum() / 2
    hz = -h / 2
    J = {}
    for a in range(n):
        for b in range(a + 1, n):
            q = Q[a, b]
            if q != 0:
                c += q / 4
                hz[a] -= q / 4
                hz[b] -= q / 4
                J[(a, b)] = q / 4
    return c, hz, J


_BITS = {}


def all_bits(n):
    """bits[b, i] = value of qubit i in basis state with integer index b (little-endian)."""
    if n not in _BITS:
        _BITS[n] = ((np.arange(2 ** n)[:, None] >> np.arange(n)) & 1).astype(np.int8)
    return _BITS[n]


def qubo_diag(const, h, Q, bits):
    b = bits.astype(float)
    return const + b @ h + ((b @ Q) * b).sum(1)


def feasible_mask(inst, bits):
    p, m = inst["p"], inst["m"]
    return (bits.reshape(len(bits), p, m + 1).sum(2) == 1).all(1)


def build_model(inst, variant, lam=None):
    p, m = inst["p"], inst["m"]
    n = p * (m + 1)
    bits = all_bits(n)
    const, h, Q = build_qubo(inst, penalty=(variant == "penalty"), lam=lam)
    c0, h0, Q0 = build_qubo(inst, penalty=False)
    ic, hz, J = to_ising(const, h, Q)
    scale = max(np.abs(hz).max(), max((abs(v) for v in J.values()), default=0.0))
    return dict(n=n, p=p, m=m, variant=variant, qubo=(const, h, Q), ising=(ic, hz, J),
                scale=scale, hz_n=hz / scale, J_n={k: v / scale for k, v in J.items()},
                diag=qubo_diag(const, h, Q, bits),
                truecost=qubo_diag(c0, h0, Q0, bits),
                feas=feasible_mask(inst, bits))


# ----------------------------------------------------------------------------
# Circuits
# ----------------------------------------------------------------------------
from qiskit import QuantumCircuit, transpile  # noqa: E402
from qiskit.circuit import ParameterVector  # noqa: E402
from qiskit.transpiler import CouplingMap  # noqa: E402
from qiskit_aer import AerSimulator  # noqa: E402


def w_state(qc, qubits):
    n = len(qubits)
    qc.x(qubits[0])
    for i in range(n - 1):
        qc.cry(2 * math.acos(math.sqrt(1.0 / (n - i))), qubits[i], qubits[i + 1])
        qc.cx(qubits[i + 1], qubits[i])


def cost_layer(qc, model, g):
    for i, c in enumerate(model["hz_n"]):
        if abs(c) > 1e-12:
            qc.rz(2 * g * c, i)
    for (a, b), c in model["J_n"].items():
        qc.rzz(2 * g * c, a, b)


def ring_edges(s):
    return [(0, 1)] if s == 2 else [(i, (i + 1) % s) for i in range(s)]


def build_circuit(model, r):
    p, m, n = model["p"], model["m"], model["n"]
    gs = ParameterVector("g", r)
    bs = ParameterVector("b", r)
    qc = QuantumCircuit(n)
    if model["variant"] == "penalty":
        qc.h(range(n))
    else:
        for k in range(p):
            w_state(qc, [qidx(m, k, j) for j in range(m + 1)])
    for l in range(r):
        cost_layer(qc, model, gs[l])
        if model["variant"] == "penalty":
            for i in range(n):
                qc.rx(2 * bs[l], i)
        else:
            for k in range(p):
                for (a, b) in ring_edges(m + 1):
                    qa, qb = qidx(m, k, a), qidx(m, k, b)
                    qc.rxx(2 * bs[l], qa, qb)
                    qc.ryy(2 * bs[l], qa, qb)
    return qc, list(gs) + list(bs)


def get_probs(sim, tqc, binding):
    res = sim.run(tqc.assign_parameters(binding)).result()
    return np.asarray(res.data(0)["probabilities"])


def train_and_eval(model, inst, base, r, restarts, maxiter, sim, rng):
    from scipy.optimize import minimize
    qc, params = build_circuit(model, r)
    qp = qc.copy()
    qp.save_probabilities()
    tqc = transpile(qp, sim, optimization_level=1, seed_transpiler=42)
    qm = qc.copy()
    qm.measure_all()
    tqm = transpile(qm, sim, optimization_level=1, seed_transpiler=42)
    diag = model["diag"]

    def obj(x):
        return float(get_probs(sim, tqc, dict(zip(params, x))) @ diag)

    t0 = time.time()
    best = None
    nfev = 0
    for _ in range(restarts):
        x0 = rng.uniform(0, math.pi, 2 * r)
        res = minimize(obj, x0, method="COBYLA", options=dict(maxiter=maxiter))
        nfev += res.nfev
        if best is None or res.fun < best.fun:
            best = res
    train_time = time.time() - t0

    counts = sim.run(tqm.assign_parameters(dict(zip(params, best.x))), shots=SHOTS,
                     seed_simulator=SEED_SIM).result().get_counts()
    idx = np.array([int(k, 2) for k in counts])
    cnt = np.array(list(counts.values()), dtype=float)
    S = cnt.sum()
    feas = model["feas"][idx]
    c = model["truecost"][idx]
    opt, worst = base["opt"], base["worst"]
    if worst > opt:
        qual = np.where(feas, (worst - c) / (worst - opt), 0.0)
    else:
        qual = np.where(feas, 1.0, 0.0)
    return dict(
        feasible_ratio=float(cnt[feas].sum() / S),
        optimal_ratio=float(cnt[feas & np.isclose(c, opt)].sum() / S),
        quality=float((cnt * qual).sum() / S),
        best_found_is_optimal=bool(feas.any() and np.isclose(c[feas].min(), opt)),
        best_feasible_cost=float(c[feas].min()) if feas.any() else None,
        train_time=train_time, nfev=int(nfev), train_obj=float(best.fun),
        params=[float(v) for v in best.x],
    )


def resources(model, r):
    qc, params = build_circuit(model, r)
    vals = {pm: 0.37 + 0.11 * i for i, pm in enumerate(params)}
    t = transpile(qc.assign_parameters(vals), basis_gates=["cz", "rz", "sx", "x"],
                  coupling_map=CouplingMap.from_heavy_hex(5), optimization_level=1,
                  seed_transpiler=42)
    return dict(qubits=model["n"], depth=int(t.depth()), cz=int(t.count_ops().get("cz", 0)))


# ----------------------------------------------------------------------------
# Self-tests
# ----------------------------------------------------------------------------
def selftest():
    sim = AerSimulator(method="statevector")
    rng = np.random.default_rng(1)

    # 1. W state
    for n in (2, 3, 4):
        qc = QuantumCircuit(n)
        w_state(qc, list(range(n)))
        qc.save_probabilities()
        pr = np.asarray(sim.run(transpile(qc, sim)).result().data(0)["probabilities"])
        for i in range(2 ** n):
            exp = 1.0 / n if bin(i).count("1") == 1 else 0.0
            assert abs(pr[i] - exp) < 1e-9, (n, i, pr[i])
    log("selftest 1 OK: W state uniform on one-hot states (n=2,3,4)")

    # 2. CP circuit preserves feasibility
    inst = make_instance(3, 2, 0)
    mdl = build_model(inst, "cp")
    qc, params = build_circuit(mdl, 2)
    qc.save_probabilities()
    tq = transpile(qc, sim)
    pr = get_probs(sim, tq, dict(zip(params, rng.uniform(0, 2 * math.pi, len(params)))))
    pf = pr[mdl["feas"]].sum()
    assert abs(pf - 1) < 1e-9, pf
    log(f"selftest 2 OK: CP feasible probability = {pf:.12f}")

    # 3. Ising vs QUBO
    for pen in (False, True):
        const, h, Q = build_qubo(inst, pen)
        ic, hz, J = to_ising(const, h, Q)
        bits = all_bits(9)
        qd = qubo_diag(const, h, Q, bits)
        z = 1 - 2 * bits.astype(float)
        e = ic + z @ hz + sum(v * z[:, a] * z[:, b] for (a, b), v in J.items())
        assert np.allclose(qd, e), np.abs(qd - e).max()
    log("selftest 3 OK: Ising energies == QUBO values (penalty and plain), constant included")

    # 4. little-endian handling
    m = 2
    assign = [1, 2, 0]  # pair0 -> ch1, pair1 -> refused, pair2 -> ch0
    exp_bits = np.zeros(9, dtype=int)
    for k, j in enumerate(assign):
        exp_bits[qidx(m, k, j)] = 1
    qc = QuantumCircuit(9)
    for i in np.nonzero(exp_bits)[0]:
        qc.x(int(i))
    qc.save_probabilities()
    pr = np.asarray(sim.run(transpile(qc, sim)).result().data(0)["probabilities"])
    b = int(pr.argmax())
    assert abs(pr[b] - 1) < 1e-12
    got = np.array([(b >> i) & 1 for i in range(9)])
    assert (got == exp_bits).all()
    assert (all_bits(9)[b] == exp_bits).all()
    mdl_p = build_model(inst, "penalty")
    assert abs(mdl_p["truecost"][b] - assign_cost(inst, assign)) < 1e-9
    assert mdl_p["feas"][b]
    # measured counts key (big-endian string) must map to the same index
    qm = QuantumCircuit(9)
    for i in np.nonzero(exp_bits)[0]:
        qm.x(int(i))
    qm.measure_all()
    key = next(iter(sim.run(transpile(qm, sim), shots=1).result().get_counts()))
    assert int(key, 2) == b
    log(f"selftest 4 OK: basis state index {b}, bits {''.join(map(str, got))}, cost {assign_cost(inst, assign)}")

    # 5. enumerated optimum == brute force of penalised QUBO
    base = exact_opt(inst)
    mdl_p = build_model(inst, "penalty")
    bf = mdl_p["diag"].min()
    assert abs(bf - base["opt"]) < 1e-9, (bf, base["opt"])
    assert mdl_p["feas"][mdl_p["diag"].argmin()]
    log(f"selftest 5 OK: optimum {base['opt']} == brute-force penalised minimum {bf}")
    # 6. v1 unchanged by the generalisation: digest of qubo diag (penalty + plain), exact_opt and greedy
    #    of all 20 v1 instances, computed with the code from before the generalisation.
    import hashlib
    for (p, m), ref in V1_DIGESTS.items():
        hh = hashlib.sha256()
        for seed in range(5):
            inst_ = make_instance(p, m, seed)
            for v in VARIANTS:
                mdl = build_model(inst_, v)
                hh.update(np.ascontiguousarray(mdl["diag"], dtype=np.float64).tobytes())
                hh.update(np.ascontiguousarray(mdl["truecost"], dtype=np.float64).tobytes())
            hh.update(repr((exact_opt(inst_), greedy(inst_))).encode())
        assert hh.hexdigest() == ref, f"v1 size ({p},{m}) changed"
    log("selftest 6 OK: v1 qubo diag / exact_opt / greedy identical to pre-generalisation (20 instances)")

    # 7. generalised inputs reduce to v1: (p,p,m) beta with identical channels and per-pair gamma array
    inst3 = dict(inst)
    inst3["beta"] = np.repeat(inst["beta"][:, :, None], inst["m"], axis=2)
    inst3["gamma"] = np.full(inst["p"], inst["gamma"])
    for pen in (False, True):
        a1, a2 = build_qubo(inst, pen), build_qubo(inst3, pen)
        assert a1[0] == a2[0] and np.array_equal(a1[1], a2[1]) and np.array_equal(a1[2], a2[2])
    assert exact_opt(inst) == exact_opt(inst3) and greedy(inst) == greedy(inst3)
    log("selftest 7 OK: (p,p,m) beta and per-pair gamma reduce to v1")
    log("ALL SELFTESTS PASSED")


# ----------------------------------------------------------------------------
# Experiment
# ----------------------------------------------------------------------------
def save_json(path, data):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1)
    os.replace(tmp, path)


def run_experiment(args, out):
    sim = AerSimulator(method="statevector")
    if args.quick:
        sizes, seeds, rs, restarts = [(3, 2)], [0, 1], [1, 2], 2
    else:
        sizes, seeds, rs, restarts = SIZES, list(range(5)), [1, 2, 3], args.restarts
    maxiter = args.maxiter
    path = os.path.join(out, "results.json")
    data = dict(config=dict(quick=args.quick, sizes=sizes, seeds=seeds, rs=rs, restarts=restarts,
                            maxiter=maxiter, shots=SHOTS, gamma=GAMMA_REFUSE, lam=LAMBDA),
                instances=[], runs=[], resources=[])
    t_start = time.time()
    for (p, m) in sizes:
        for seed in seeds:
            inst = make_instance(p, m, seed)
            base = exact_opt(inst)
            g = greedy(inst)
            base.update(p=p, m=m, seed=seed, greedy=float(g),
                        p_uniform_opt=base["n_opt"] / base["n_feas"])
            data["instances"].append(base)
            log(f"[{time.time()-t_start:7.1f}s] (p={p},m={m}) seed {seed}: opt={base['opt']:.0f} "
                f"worst={base['worst']:.0f} n_opt={base['n_opt']} greedy={g:.0f}")
            for variant in VARIANTS:
                model = build_model(inst, variant)
                for r in rs:
                    rng = np.random.default_rng([seed, p, m, r, VARIANTS.index(variant)])
                    res = train_and_eval(model, inst, base, r, restarts, maxiter, sim, rng)
                    res.update(p=p, m=m, seed=seed, r=r, variant=variant, qubits=model["n"])
                    data["runs"].append(res)
                    log(f"[{time.time()-t_start:7.1f}s]   {variant:7s} r={r} "
                        f"feas={res['feasible_ratio']:.3f} opt={res['optimal_ratio']:.3f} "
                        f"qual={res['quality']:.3f} best_opt={res['best_found_is_optimal']} "
                        f"train={res['train_time']:.1f}s")
                if seed < 3:
                    for r in rs:
                        rr = resources(model, r)
                        rr.update(p=p, m=m, seed=seed, r=r, variant=variant)
                        data["resources"].append(rr)
            save_json(path, data)
    data["config"]["wall_clock_s"] = time.time() - t_start
    save_json(path, data)
    log(f"done in {data['config']['wall_clock_s']:.1f}s")
    return data


# ----------------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------------
LBL = {"penalty": "Büntetőtagos (referencia)", "cp": "Kényszermegőrző (XY)"}
COL = {"penalty": "#2a78d6", "cp": "#eb6834"}  # categorical slots 1 and 2 of the reference palette
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"


def ms(v):
    v = np.asarray(v, dtype=float)
    return f"{v.mean():.3f} ± {v.std():.3f}"


def agg(runs, key, **flt):
    return np.array([x[key] for x in runs if all(x[k] == v for k, v in flt.items())], dtype=float)


def make_report(data, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cfg, runs, inst, res = data["config"], data["runs"], data["instances"], data["resources"]
    sizes = [tuple(s) for s in cfg["sizes"]]
    rs = cfg["rs"]

    def best_r(variant, p, m):
        return max(rs, key=lambda r: agg(runs, "quality", variant=variant, p=p, m=m, r=r).mean()
                   if len(agg(runs, "quality", variant=variant, p=p, m=m, r=r)) else -1)

    uq = {(p, m): [uniform_quality(p, m, i["seed"]) for i in inst if i["p"] == p and i["m"] == m]
          for (p, m) in sizes}
    rand_base = {
        "optimal_ratio": [np.mean([i["p_uniform_opt"] for i in inst if i["p"] == p and i["m"] == m])
                          for (p, m) in sizes],
        "quality": [np.mean(uq[s]) for s in sizes],
    }

    # ---- plot 1
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "text.color": INK,
                         "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), facecolor=SURF)
    metrics = [("feasible_ratio", "Érvényes minták aránya"),
               ("optimal_ratio", "Optimális minták aránya"),
               ("quality", "Minőség (átlag, érvénytelen = 0)")]
    x = np.arange(len(sizes))
    w = 0.36
    for ax, (key, title) in zip(axes, metrics):
        ax.set_facecolor(SURF)
        for vi, v in enumerate(VARIANTS):
            means, stds = [], []
            for (p, m) in sizes:
                a = agg(runs, key, variant=v, p=p, m=m, r=best_r(v, p, m))
                means.append(a.mean() if len(a) else 0)
                stds.append(a.std() if len(a) else 0)
            ax.bar(x + (vi - 0.5) * (w + 0.02), means, w, yerr=stds, color=COL[v], label=LBL[v],
                   error_kw=dict(ecolor=INK2, lw=1, capsize=3), edgecolor=SURF, linewidth=2)
        if key in rand_base:
            ax.plot(x, rand_base[key], "D", color=INK, ms=7, label="Véletlen érvényes megoldás", zorder=5)
        ax.set_xticks(x)
        ax.set_xticklabels([f"p={p}, m={m}\n({p*(m+1)} qubit)" for p, m in sizes], fontsize=8)
        ax.set_title(title, fontsize=10, color=INK)
        ax.set_ylim(0, 1.05)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    h, l = [], []
    for ax in axes:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh)
                l.append(ll)
    fig.legend(h, l, loc="upper center", ncol=3, frameon=False, fontsize=9)
    fig.text(0.5, 0.005, "Minden (p,m)-hez és változathoz a legjobb átlagos minőségű rétegszám (r); "
             "átlag ± szórás a példányok (seed) felett.", ha="center", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 0.92))
    fig.savefig(os.path.join(out, "osszehasonlitas.png"), dpi=160, facecolor=SURF)
    plt.close(fig)

    # ---- plot 2
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), facecolor=SURF)
    alphas = {1: 0.4, 2: 0.7, 3: 1.0}
    nb = len(rs) * 2
    bw = 0.8 / nb
    for ax, (key, title) in zip(axes, [("cz", "CZ-kapuk száma"), ("depth", "Áramköri mélység")]):
        ax.set_facecolor(SURF)
        for vi, v in enumerate(VARIANTS):
            for ri, r in enumerate(rs):
                vals = [agg(res, key, variant=v, p=p, m=m, r=r).mean() for (p, m) in sizes]
                pos = x - 0.4 + bw * (vi * len(rs) + ri + 0.5)
                ax.bar(pos, vals, bw, color=COL[v], alpha=alphas.get(r, 1.0), edgecolor=SURF,
                       linewidth=1.5)
        ax.set_xticks(x)
        ax.set_xticklabels([f"p={p}, m={m}\n({p*(m+1)} qubit)" for p, m in sizes], fontsize=8)
        ax.set_title(title, fontsize=10, color=INK)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    from matplotlib.patches import Patch
    hs = [Patch(color=COL[v], label=LBL[v]) for v in VARIANTS]
    hs += [Patch(color=INK2, alpha=alphas.get(r, 1.0), label=f"r = {r}") for r in rs]
    fig.legend(handles=hs, loc="upper center", ncol=len(hs), frameon=False, fontsize=8.5)
    fig.text(0.5, 0.005, "Transzpilálás: bázis [cz, rz, sx, x], heavy-hex(5) csatolási gráf, "
             "optimalizálási szint 1; 3 példány átlaga.", ha="center", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 0.9))
    fig.savefig(os.path.join(out, "eroforras.png"), dpi=160, facecolor=SURF)
    plt.close(fig)

    # ---- markdown
    L = []
    L.append("# D2D QAOA eredmények\n")
    L.append(f"Beállítás: restarts={cfg['restarts']}, maxiter={cfg['maxiter']}, shots={cfg['shots']}, "
             f"r in {rs}, seedek: {cfg['seeds']}. Átlag ± szórás (populációs szórás, ddof=0) a seedek felett. "
             f"Futási idő: {cfg.get('wall_clock_s', float('nan')):.0f} s.\n")
    L.append("## Futtatások (változat, r)\n")
    L.append("| p | m | qubit | r | változat | érvényes | optimális | minőség | legjobb találat optimális | tanítási idő [s] |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for (p, m) in sizes:
        for r in rs:
            for v in VARIANTS:
                f = dict(variant=v, p=p, m=m, r=r)
                if not len(agg(runs, "quality", **f)):
                    continue
                L.append(f"| {p} | {m} | {p*(m+1)} | {r} | {LBL[v]} | {ms(agg(runs,'feasible_ratio',**f))} | "
                         f"{ms(agg(runs,'optimal_ratio',**f))} | {ms(agg(runs,'quality',**f))} | "
                         f"{agg(runs,'best_found_is_optimal',**f).mean():.2f} | {agg(runs,'train_time',**f).mean():.1f} |")
    L.append("\n## Legjobb r változatonként (az ábra alapja; kiválasztás: legnagyobb átlagos minőség)\n")
    L.append("| p | m | változat | legjobb r | érvényes | optimális | minőség |")
    L.append("|---|---|---|---|---|---|---|")
    for (p, m) in sizes:
        for v in VARIANTS:
            r = best_r(v, p, m)
            f = dict(variant=v, p=p, m=m, r=r)
            L.append(f"| {p} | {m} | {LBL[v]} | {r} | {ms(agg(runs,'feasible_ratio',**f))} | "
                     f"{ms(agg(runs,'optimal_ratio',**f))} | {ms(agg(runs,'quality',**f))} |")
    L.append("\n## Alapvonalak és mohó algoritmus\n")
    L.append("| p | m | optimum (átlag) | legrosszabb érvényes (átlag) | optimális megoldások száma (átlag) | véletlen P(opt) | véletlen minőség | mohó költség (átlag) | mohó rés (abs, átlag) | mohó rés (rel, átlag) | mohó optimális (arány) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for (p, m) in sizes:
        I = [i for i in inst if i["p"] == p and i["m"] == m]
        gap = np.array([i["greedy"] - i["opt"] for i in I])
        rel = np.array([(i["greedy"] - i["opt"]) / i["opt"] if i["opt"] > 0 else 0.0 for i in I])
        L.append(f"| {p} | {m} | {np.mean([i['opt'] for i in I]):.2f} | {np.mean([i['worst'] for i in I]):.2f} | "
                 f"{np.mean([i['n_opt'] for i in I]):.2f} | {np.mean([i['p_uniform_opt'] for i in I]):.3f} | "
                 f"{np.mean(uq[(p, m)]):.3f} | "
                 f"{np.mean([i['greedy'] for i in I]):.2f} | {ms(gap)} | {ms(rel)} | {(gap == 0).mean():.2f} |")
    L.append("\n## Áramköri erőforrások (transzpilált, átlag a példányokon)\n")
    L.append("| p | m | qubit | r | változat | mélység | CZ |")
    L.append("|---|---|---|---|---|---|---|")
    for (p, m) in sizes:
        for r in rs:
            for v in VARIANTS:
                f = dict(variant=v, p=p, m=m, r=r)
                if not len(agg(res, "cz", **f)):
                    continue
                L.append(f"| {p} | {m} | {p*(m+1)} | {r} | {LBL[v]} | {agg(res,'depth',**f).mean():.0f} | "
                         f"{agg(res,'cz',**f).mean():.0f} |")
    with open(os.path.join(out, "eredmenyek.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    log("report written to", out)


# ----------------------------------------------------------------------------
# Noisy evaluation of the already trained parameters (no retraining)
# ----------------------------------------------------------------------------
NOISY_MAX_N = 12
NOISY_TOL = 0.03


def pick_backend():
    import qiskit_ibm_runtime.fake_provider as fp
    for name in ("FakeKingston", "FakeMarrakesh", "FakeFez"):
        if hasattr(fp, name):
            return getattr(fp, name)(), name
    for name in dir(fp):  # closest other Heron backend
        if name.startswith("Fake") and any(s in name for s in ("Aachen", "Pittsburgh", "Torino", "Boston")):
            return getattr(fp, name)(), name
    raise RuntimeError("no Heron fake backend available")


def counts_metrics(model, base, counts):
    idx = np.array([int(k, 2) for k in counts])
    cnt = np.array(list(counts.values()), dtype=float)
    S = cnt.sum()
    feas = model["feas"][idx]
    c = model["truecost"][idx]
    opt, worst = base["opt"], base["worst"]
    if worst > opt:
        qual = np.where(feas, (worst - c) / (worst - opt), 0.0)
    else:
        qual = np.where(feas, 1.0, 0.0)
    nf = cnt[feas].sum()
    nopt = cnt[feas & np.isclose(c, opt)].sum()
    return dict(feasible_ratio=float(nf / S), optimal_ratio=float(nopt / S),
                quality=float((cnt * qual).sum() / S),
                optimal_ratio_post=float(nopt / nf) if nf > 0 else None,
                quality_post=float((cnt * qual).sum() / nf) if nf > 0 else None)


def run_noisy(args, out):
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    with open(os.path.join(out, "results.json"), encoding="utf-8") as f:
        ideal = json.load(f)
    base_of = {(i["p"], i["m"], i["seed"]): i for i in ideal["instances"]}
    fake, bname = pick_backend()
    backend_info = dict(name=bname, num_qubits=int(fake.num_qubits),
                        basis_gates=list(fake.operation_names))
    log("backend:", backend_info)
    noisy_sim = AerSimulator.from_backend(fake, method=args.noisy_method)
    clean_sim = AerSimulator(method="statevector")
    pm = generate_preset_pass_manager(optimization_level=3, backend=fake, seed_transpiler=42)
    todo = [r for r in ideal["runs"] if r["qubits"] <= NOISY_MAX_N]
    skipped = sorted({(r["p"], r["m"], r["qubits"]) for r in ideal["runs"] if r["qubits"] > NOISY_MAX_N})
    log(f"{len(todo)} runs; skipped (n > {NOISY_MAX_N} qubits): {skipped}")
    data = dict(backend=backend_info, method=args.noisy_method, shots=SHOTS, seed_simulator=SEED_SIM,
                transpile="generate_preset_pass_manager(optimization_level=3, seed_transpiler=42)",
                skipped=[dict(p=p, m=m, qubits=n, reason=f"n > {NOISY_MAX_N}") for p, m, n in skipped],
                correctness=[], runs=[])
    path = os.path.join(out, "noisy.json")

    def prep(run):
        inst = make_instance(run["p"], run["m"], run["seed"])
        model = build_model(inst, run["variant"])
        qc, params = build_circuit(model, run["r"])
        qc.measure_all()
        qc = qc.assign_parameters(dict(zip(params, run["params"])))
        return model, pm.run(qc)

    # correctness check: noiseless run of the routed circuit vs ideal results.json
    for v in VARIANTS:
        run = next(r for r in todo if r["p"] == 3 and r["m"] == 2 and r["seed"] == 0
                   and r["r"] == 2 and r["variant"] == v)
        model, tqc = prep(run)
        base = base_of[(3, 2, 0)]
        counts = clean_sim.run(tqc, shots=SHOTS, seed_simulator=SEED_SIM).result().get_counts()
        mt = counts_metrics(model, base, counts)
        df = abs(mt["feasible_ratio"] - run["feasible_ratio"])
        do = abs(mt["optimal_ratio"] - run["optimal_ratio"])
        ok = df <= NOISY_TOL and do <= NOISY_TOL
        data["correctness"].append(dict(variant=v, p=3, m=2, seed=0, r=2, ok=bool(ok),
                                        feasible_routed=mt["feasible_ratio"], feasible_ideal=run["feasible_ratio"],
                                        optimal_routed=mt["optimal_ratio"], optimal_ideal=run["optimal_ratio"],
                                        tolerance=NOISY_TOL))
        log(f"correctness {v:7s} (3,2) seed0 r=2 on {fake.num_qubits}q layout, noiseless: "
            f"feasible {mt['feasible_ratio']:.3f} vs ideal {run['feasible_ratio']:.3f}; "
            f"optimal {mt['optimal_ratio']:.3f} vs ideal {run['optimal_ratio']:.3f} -> {'OK' if ok else 'FAIL'}")
        assert ok, "bit order / routing check failed"
    save_json(path, data)

    t0 = time.time()
    for i, run in enumerate(todo):
        model, tqc = prep(run)
        base = base_of[(run["p"], run["m"], run["seed"])]
        t1 = time.time()
        counts = noisy_sim.run(tqc, shots=SHOTS, seed_simulator=SEED_SIM).result().get_counts()
        mt = counts_metrics(model, base, counts)
        ops = tqc.count_ops()
        rec = dict(p=run["p"], m=run["m"], seed=run["seed"], r=run["r"], variant=run["variant"],
                   qubits=run["qubits"], backend_cz=int(ops.get("cz", 0)), backend_depth=int(tqc.depth()),
                   sim_time=time.time() - t1, p_uniform_opt=base["p_uniform_opt"],
                   noisy=mt, ideal={k: run[k] for k in ("feasible_ratio", "optimal_ratio", "quality")})
        data["runs"].append(rec)
        save_json(path, data)
        log(f"[{time.time()-t0:6.1f}s] {i+1}/{len(todo)} (p={run['p']},m={run['m']}) seed {run['seed']} "
            f"r={run['r']} {run['variant']:7s} cz={rec['backend_cz']} depth={rec['backend_depth']} "
            f"feas {run['feasible_ratio']:.3f}->{mt['feasible_ratio']:.3f} "
            f"opt {run['optimal_ratio']:.3f}->{mt['optimal_ratio']:.3f} ({rec['sim_time']:.1f}s)")
    data["wall_clock_s"] = time.time() - t0
    save_json(path, data)
    log(f"noisy done in {data['wall_clock_s']:.1f}s")
    make_noisy_report(data, out)


def make_noisy_report(data, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    runs = data["runs"]
    b = data["backend"]
    sizes = sorted({(r["p"], r["m"]) for r in runs}, key=lambda s: s[0] * (s[1] + 1))
    rs = sorted({r["r"] for r in runs})

    def sel(p, m, r, v):
        return [x for x in runs if x["p"] == p and x["m"] == m and x["r"] == r and x["variant"] == v]

    def vals(p, m, r, v, kind, key):
        out_ = []
        for x in sel(p, m, r, v):
            if kind == "ideal" and key == "optimal_ratio_post":
                f_ = x["ideal"]["feasible_ratio"]
                if f_ > 0:
                    out_.append(x["ideal"]["optimal_ratio"] / f_)
            elif x[kind].get(key) is not None:
                out_.append(x[kind][key])
        return np.array(out_, dtype=float)

    groups = [(p, m, r) for (p, m) in sizes for r in rs]
    series = [("penalty", "ideal"), ("penalty", "noisy"), ("cp", "ideal"), ("cp", "noisy")]
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": GRID, "text.color": INK,
                         "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
    panels = [("feasible_ratio", "Érvényes minták aránya"), ("optimal_ratio", "Optimális minták aránya"),
              ("optimal_ratio_post", "Optimális arány, utószűrt (csak érvényes)")]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), facecolor=SURF)
    x = np.arange(len(groups))
    bw = 0.2
    for ax, (key, title) in zip(axes, panels):
        ax.set_facecolor(SURF)
        for si, (v, kind) in enumerate(series):
            mu, sd = [], []
            for (p, m, r) in groups:
                a = vals(p, m, r, v, kind, key)
                mu.append(a.mean() if len(a) else 0)
                sd.append(a.std() if len(a) else 0)
            ax.bar(x + (si - 1.5) * (bw + 0.01), mu, bw, yerr=sd, color=COL[v],
                   alpha=0.4 if kind == "ideal" else 1.0, edgecolor=SURF, linewidth=1.5,
                   error_kw=dict(ecolor=INK2, lw=1, capsize=2))
        if key != "feasible_ratio":
            for gi, (p, m, r) in enumerate(groups):
                pu = np.mean([i["p_uniform_opt"] for i in runs if i["p"] == p and i["m"] == m])
                ax.plot([gi - 0.45, gi + 0.45], [pu, pu], color=INK, lw=1.6, ls="--", zorder=5)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{p},{m}\nr={r}" for p, m, r in groups], fontsize=8)
        ax.set_title(title, fontsize=10, color=INK)
        ax.set_ylim(0, 1.05)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    hs = [Patch(color=COL["penalty"], alpha=0.4, label=f"{LBL['penalty']}, ideális"),
          Patch(color=COL["penalty"], label=f"{LBL['penalty']}, zajos"),
          Patch(color=COL["cp"], alpha=0.4, label=f"{LBL['cp']}, ideális"),
          Patch(color=COL["cp"], label=f"{LBL['cp']}, zajos"),
          Line2D([], [], color=INK, ls="--", label="Egyenletes véletlen (érvényes minták közül)")]
    fig.legend(handles=hs, loc="upper center", ncol=5, frameon=False, fontsize=8)
    fig.text(0.5, 0.005, f"Zajmodell: {b['name']} ({b['num_qubits']} qubit), 4096 mérés; csoportok: (p,m) és r; "
             "átlag ± szórás 5 példányon. Csak n ≤ 12 qubites méretek.", ha="center", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 0.9))
    fig.savefig(os.path.join(out, "zajos.png"), dpi=160, facecolor=SURF)
    plt.close(fig)

    L = [f"# Zajos szimuláció ({b['name']})\n",
         f"Backend: {b['name']}, {b['num_qubits']} qubit, bázis: {', '.join(b['basis_gates'])}. "
         f"Transzpilálás: {data['transpile']}. Szimuláció: AerSimulator.from_backend, módszer: {data['method']}, "
         f"{data['shots']} mérés. A 15 és 16 qubites méreteket kihagytuk (n > {NOISY_MAX_N}). "
         f"Átlag ± szórás (ddof=0) 5 seeden. Futási idő: {data.get('wall_clock_s', float('nan')):.0f} s.\n",
         "Korrektségi ellenőrzés (zajmentes, útvonalválasztott áramkör vs. ideális eredmény):\n"]
    for c in data["correctness"]:
        L.append(f"- {LBL[c['variant']]}: érvényes {c['feasible_routed']:.3f} vs {c['feasible_ideal']:.3f}, "
                 f"optimális {c['optimal_routed']:.3f} vs {c['optimal_ideal']:.3f}, tűrés {c['tolerance']}: "
                 f"{'OK' if c['ok'] else 'HIBA'}")
    L.append("\n| p | m | r | változat | CZ | mélység | érvényes (ideális) | érvényes (zajos) | optimális (ideális) | optimális (zajos) | minőség (ideális) | minőség (zajos) | utószűrt optimális | utószűrt minőség | véletlen P(opt) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for (p, m) in sizes:
        for r in rs:
            for v in VARIANTS:
                s_ = sel(p, m, r, v)
                if not s_:
                    continue

                def f(kind, key):
                    a = vals(p, m, r, v, kind, key)
                    return ms(a) if len(a) else "n/a"
                pu = np.mean([x["p_uniform_opt"] for x in s_])
                L.append(f"| {p} | {m} | {r} | {LBL[v]} | {np.mean([x['backend_cz'] for x in s_]):.0f} | "
                         f"{np.mean([x['backend_depth'] for x in s_]):.0f} | {f('ideal','feasible_ratio')} | "
                         f"{f('noisy','feasible_ratio')} | {f('ideal','optimal_ratio')} | {f('noisy','optimal_ratio')} | "
                         f"{f('ideal','quality')} | {f('noisy','quality')} | {f('noisy','optimal_ratio_post')} | "
                         f"{f('noisy','quality_post')} | {pu:.3f} |")
    with open(os.path.join(out, "eredmenyek_zajos.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    log("noisy report written to", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--report", action="store_true", help="regenerate plots/tables from results.json")
    ap.add_argument("--restarts", type=int, default=3)  # results/results.json was produced with 3
    ap.add_argument("--maxiter", type=int, default=150)
    ap.add_argument("--noisy", action="store_true", help="evaluate stored params under a fake IBM Heron noise model")
    ap.add_argument("--noisy-method", default="statevector")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    # --quick must not overwrite the full experiment's results
    args.out = args.out or os.path.join(HERE, "results_quick" if args.quick else "results")
    os.makedirs(args.out, exist_ok=True)
    if args.report:
        with open(os.path.join(args.out, "results.json"), encoding="utf-8") as f:
            make_report(json.load(f), args.out)
        return
    if args.noisy:
        run_noisy(args, args.out)
        return
    selftest()
    if args.selftest:
        return
    data = run_experiment(args, args.out)
    make_report(data, args.out)


if __name__ == "__main__":
    main()
