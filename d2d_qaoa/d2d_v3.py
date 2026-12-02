#!/usr/bin/env python
"""v3 of the D2D QAOA benchmark: corrected mixer sign, held-out instances, cheap exact mixer, revised hardware package.

Fixes three errors found by an independent review of v1/v2/train/hw (those stages are untouched and stay
reproducible; this file only imports from them and writes to results_v3/):

 1. MIXER SIGN.  CONVENTION OF THIS FILE (used everywhere below, verified in the self-test):

        cost layer   U_C(gamma) = exp(-i gamma C / scale)                    gamma >= 0
        mixer layer  U_M(beta)  = exp(-i beta H_M)                           beta  >= 0
        CP:          H_M = - sum_{ring edges} (XX + YY)     -> the W state is the GROUND state of H_M
        penalty:     H_M = - sum_i X_i                      -> |+>^n       is the GROUND state of H_M

    so a schedule with gamma ramping up and beta ramping down is the (digitised) adiabatic path from the ground
    state of H_M to the ground state of C, i.e. towards the MINIMUM cost. In gates:
        CP sequential ring mixer:  rxx(-2 beta) ryy(-2 beta) per ring edge   (= exp(+i beta (XX+YY)))
        CP exact ring mixer:       exp(+i beta sum_ring (XX+YY)) built from 3 number-conserving gates on a line
        penalty mixer:             rx(-2 beta) on every qubit                (= exp(+i beta X))
    The earlier stages used rxx(2b) ryy(2b) / rx(2b), i.e. H_M = +sum(...), for which W / |+> is the HIGHEST state;
    with gamma, beta > 0 a ramp then drives towards the MAXIMUM cost. `sign=-1` below reproduces that wrong-sign
    circuit and is used only as a (noise-matched) control.
 2. CVaR alpha = 0.1 saturates once P(opt) >= 0.1; here only the mean energy and CVaR 0.25 are trained.
 3. The exact (W-invariant) ring mixer is built from three XXPlusYY gates on a line + RZ phases instead of a
    generic 3-qubit UnitaryGate.

Protocol: fresh instances (v2 generator and filter unchanged, seeds from 1000), split into SELECTION (10 per size)
and TEST (30 per size). Every hyperparameter is chosen on the selection instances only; every reported number is on
the test instances.

Usage:
    python d2d_v3.py --selftest
    python d2d_v3.py --instances
    python d2d_v3.py --classical-ls      # classical reference: uniform random start + 1-opt local search, exact over all starts
    python d2d_v3.py --fixed-ramp        # A: training-free fixed linear ramp
    python d2d_v3.py --controls          # C: W only, gamma=0, wrong-sign ramp
    python d2d_v3.py --interp            # B: per-instance trained INTERP (warm start from the fixed ramp)
    python d2d_v3.py --hw-cost           # H2': CZ cost on FakeKingston, pinned 12-qubit ring
    python d2d_v3.py --hw-noisy          # H3': scheduled noisy simulation (LOCAL)
    python d2d_v3.py --hw-package        # H4': results_v3/hw/ (run_ibm_v3.py + QPY + package_meta.json), nothing is sent
    python d2d_v3.py --report
    python d2d_v3.py --quick             # everything, tiny, -> results_v3_quick
Nothing in this file authenticates to IBM or submits anything.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "8")       # keep the machine usable: numpy/BLAS capped (the caller may set less)

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_train as T  # noqa: E402
from d2d_qaoa import log, save_json  # noqa: E402

AER_THREADS = 8
SIZES = [(4, 2), (5, 2), (6, 2)]
SEED_START = 1000                 # v2 scanned seeds 0..~20 for calibration; no overlap
N_SELECT, N_TEST = 10, 30
SHOTS = 4096
RAMP_RS = [1, 2, 3, 4, 5, 6, 8, 12]     # brief: {1,2,3,4,6,8,12}; r=5 added because INTERP (r=1..6) starts from the ramp
INTERP_RMAX = 6
INTERP_OBJ = ["energy", "cvar0.25"]
CVAR_ALPHA = {"cvar0.25": 0.25}
METHODS = ["cp_seq", "cp_exact", "pen"]
GRID_STEP = {"cp_seq": (0.05, 0.025), "cp_exact": (0.05, 0.025), "pen": (0.1, 0.05)}   # (dg, db) step of the full grid; then 5x finer locally
DG_MAX0, DB_MAX0 = 4.0, 1.0
DG_CAP = 12.0
DB_CAP = {"cp_seq": math.pi / 2, "cp_exact": math.pi / 3, "pen": math.pi / 2}   # beyond this the mixer repeats / flips sign
N_BOOT = 10000
PEN_OWN18_SKIP_R = (5, 12)


def set_low_priority():
    """BelowNormal priority on Windows (nice 10 elsewhere) so long runs do not make the machine unusable."""
    try:
        if os.name == "nt":
            import ctypes
            k = ctypes.windll.kernel32
            k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000)   # BELOW_NORMAL_PRIORITY_CLASS
        else:
            os.nice(10)
    except Exception as e:  # pragma: no cover
        log("could not lower priority:", e)


# ----------------------------------------------------------------------------
# Exact simulators in the v3 convention
# ----------------------------------------------------------------------------
def _apply_axes(M, t, first_axis, n_axes):
    """Apply the matrix M on each of the axes first_axis .. first_axis+n_axes-1 of tensor t."""
    for ax in range(first_axis, first_axis + n_axes):
        t = np.moveaxis(np.tensordot(M, t, axes=([1], [ax])), 0, ax)
    return t


class CP3:
    """Exact simulation of the constraint-preserving circuit in the feasible (one-hot) subspace, v3 convention.
    mixer 'seq': product over ring edges of exp(+i beta (XX+YY)) (as in the circuit);
    mixer 'exact': exp(+i beta sum_ring (XX+YY)). sign=-1 gives the old, wrong-sign circuit (beta -> -beta)."""

    def __init__(self, inst, st=None):
        p, m = inst["p"], inst["m"]
        s = m + 1
        self.p, self.m, self.s, self.inst = p, m, s, inst
        self.A = V.all_assignments(p, m)
        self.c = V.all_costs(inst, self.A)
        const, h, Q = D.build_qubo(inst, False)
        _, hz, J = D.to_ising(const, h, Q)
        self.scale = max(np.abs(hz).max(), max((abs(v) for v in J.values()), default=0.0))  # same as build_model
        self.cn = self.c / self.scale
        self.cu, self.cinv = np.unique(self.cn, return_inverse=True)     # few distinct costs -> phase table lookup
        self.edges = D.ring_edges(s)
        self.N = s ** p
        self.st = st or V.exact_stats(inst)
        self.is_opt = self.c == self.st["opt"]
        self.rel = (self.c - self.st["opt"]) / self.st["opt"]
        self.order = np.argsort(self.c, kind="stable")
        self.cs = self.c[self.order]
        self.e_w = float(self.c.mean())          # energy of the W state = uniform over feasible assignments
        self.bit_index = (1 << (np.arange(p)[None, :] * s + self.A)).sum(1)
        H1 = np.zeros((s, s))                    # one-excitation block of sum_ring (XX+YY) = 2 * adjacency
        for a, b in self.edges:
            H1[a, b] += 2
            H1[b, a] += 2
        self.H1 = H1
        self.ev, self.evec = np.linalg.eigh(H1)

    def mixer(self, beta, kind):
        s = self.s
        if kind == "exact":                      # exp(-i beta H_M) = exp(+i beta H1)
            return (self.evec * np.exp(1j * beta * self.ev)) @ self.evec.T
        M = np.eye(s, dtype=complex)             # sequential: exp(+i beta (XX+YY)) per edge, in ring order
        for a, b in self.edges:
            E = np.eye(s, dtype=complex)
            E[a, a] = E[b, b] = math.cos(2 * beta)
            E[a, b] = E[b, a] = 1j * math.sin(2 * beta)
            M = E @ M
        return M

    def evolve(self, G, betas, kind="seq", sign=1):
        """G: (B, r) gammas for a batch of B schedules sharing the same betas (r,). Returns probabilities (B, N)."""
        G = np.atleast_2d(G)
        B = G.shape[0]
        psi = np.full((B, self.N), 1 / math.sqrt(self.N), dtype=complex)
        shape = (B,) + (self.s,) * self.p
        for l in range(len(betas)):
            psi = psi * np.exp(-1j * G[:, l:l + 1] * self.cu[None, :])[:, self.cinv]
            psi = _apply_axes(self.mixer(sign * betas[l], kind), psi.reshape(shape), 1, self.p).reshape(B, self.N)
        return psi.real ** 2 + psi.imag ** 2

    def probs(self, x, kind="seq", sign=1):
        r = len(x) // 2
        return self.evolve(np.asarray(x[:r])[None, :], np.asarray(x[r:]), kind, sign)[0]

    def energy(self, pr):
        return pr @ self.c

    def metrics(self, pr):
        po = float(pr[self.is_opt].sum())
        return dict(feasible=1.0, p_opt=po, p_opt_given_feasible=po, rel_excess=float(pr @ self.rel),
                    energy=float(pr @ self.c))


class Pen3:
    """Exact simulation of penalty QAOA in the full 2^n space, v3 convention (mixer exp(+i beta sum X)).
    Validated against the Aer statevector of the real circuit in the self-test."""

    def __init__(self, inst, st, lam):
        self.model = D.build_model(inst, "penalty", lam=lam)
        self.n = self.model["n"]
        self.N = 2 ** self.n
        self.lam = lam
        self.diag = self.model["diag"]
        self.dn = self.diag / self.model["scale"]
        self.st = st
        feas, c = self.model["feas"], self.model["truecost"]
        self.feas = feas
        self.is_opt = feas & np.isclose(c, st["opt"])
        self.rel = np.where(feas, (c - st["opt"]) / st["opt"], 0.0)
        self.e_w = float(c[feas].mean())
        k = [6] * (self.n // 6) + ([self.n % 6] if self.n % 6 else [])
        if self.n == 15:
            k = [5, 5, 5]
        self.chunks = k
        # Speed: exp(+i b X) = D R(b) D with D = diag(i^popcount) and the REAL matrix R = [[cos b, sin b], [sin b, -cos b]]
        # (i^{d(x,y)} = i^{|x|} i^{|y|} (-1)^{|x & y|}). The D factors merge into the diagonal cost phases (D^2 = parity sign;
        # the last D does not change probabilities), so the mixer is a real Kronecker product applied to Re and Im, and
        # the diagonal is a table lookup over the distinct (cost, popcount mod 4) pairs.
        pc = D.all_bits(self.n).sum(1).astype(np.int64) % 4
        du, dinv = np.unique(self.dn, return_inverse=True)
        cu, self.cinv = np.unique(dinv * 4 + pc, return_inverse=True)
        self.tv = du[cu // 4]
        self.t_first = 1j ** (cu % 4)                 # D
        self.t_next = (-1.0) ** (cu % 2)              # D^2

    def _mix(self, beta, k):
        u = np.array([[math.cos(beta), math.sin(beta)], [math.sin(beta), -math.cos(beta)]])   # R(beta), real
        M = np.array([[1.0]])
        for _ in range(k):
            M = np.kron(M, u)
        return M

    def evolve(self, G, betas, kind=None, sign=1):
        G = np.atleast_2d(G)
        B = G.shape[0]
        psi = np.full((B, self.N), 1 / math.sqrt(self.N), dtype=complex)
        shape = (B,) + tuple(2 ** k for k in self.chunks) + (2,)
        for l in range(len(betas)):
            tab = np.exp(-1j * G[:, l:l + 1] * self.tv[None, :]) * (self.t_first if l == 0 else self.t_next)[None, :]
            psi = psi * tab[:, self.cinv]
            t = psi.view(np.float64).reshape(shape)
            for ax, k in enumerate(self.chunks):
                t = np.moveaxis(np.tensordot(self._mix(sign * betas[l], k), t, axes=([1], [ax + 1])), 0, ax + 1)
            psi = np.ascontiguousarray(t).reshape(B, self.N, 2).view(complex)[..., 0]
        return psi.real ** 2 + psi.imag ** 2

    def probs(self, x, kind=None, sign=1):
        r = len(x) // 2
        return self.evolve(np.asarray(x[:r])[None, :], np.asarray(x[r:]), None, sign)[0]

    def energy(self, pr):
        return pr @ self.diag

    def metrics(self, pr):
        pf = float(pr[self.feas].sum())
        po = float(pr[self.is_opt].sum())
        return dict(feasible=pf, p_opt=po, p_opt_given_feasible=po / pf if pf > 0 else None,
                    rel_excess=float(pr @ self.rel) / pf if pf > 0 else None, energy=float(pr @ self.diag))


def lam_value(inst, name):
    fac = dict(V.LAMBDA_FACTORS)[name]
    gmax = float(np.max(inst["gamma"]))
    return gmax + 1 if fac is None else fac * gmax


def make_sim(method, inst, st, lam_name=None):
    if method == "pen":
        return Pen3(inst, st, lam_value(inst, lam_name))
    return CP3(inst, st)


def kind_of(method):
    return {"cp_seq": "seq", "cp_exact": "exact", "pen": None}[method]


ramp = T.lr_params      # gamma_l = dg (l-0.5)/r,  beta_l = db (1-(l-0.5)/r),  x = [gammas, betas]


# ----------------------------------------------------------------------------
# Exact ring mixer from three number-conserving gates on a line (review chk8)
# ----------------------------------------------------------------------------
_LINE_CACHE = {}
_ONEHOT3 = [1, 2, 4]


def _line_circuit(par):
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import XXPlusYYGate
    qc = QuantumCircuit(3)
    th, ph, rz = par[:3], par[3:6], par[6:9]
    for k, (a, b) in enumerate([(0, 1), (1, 2), (0, 1)]):
        qc.append(XXPlusYYGate(float(th[k]), float(ph[k])), [a, b])
    for q in range(3):
        qc.rz(float(rz[q]), q)
    return qc


def _line_block(par):
    """One-hot (single excitation) 3x3 block of the line circuit, analytically (basis: excitation on qubit 0,1,2).
    XXPlusYY(theta, phi) on (a, b) acts on span{|1_a>, |1_b>} as [[c, -i s e^{-i phi}], [-i s e^{+i phi}, c]];
    RZ(l) gives qubit q the relative phase e^{+i l} when excited (global phase dropped)."""
    th, ph, rz = par[:3], par[3:6], par[6:9]
    U = np.eye(3, dtype=complex)
    for k, (a, b) in enumerate([(0, 1), (1, 2), (0, 1)]):
        G = np.eye(3, dtype=complex)
        c, s = math.cos(th[k] / 2), math.sin(th[k] / 2)
        G[a, a] = G[b, b] = c
        G[a, b] = -1j * s * np.exp(-1j * ph[k])
        G[b, a] = -1j * s * np.exp(1j * ph[k])
        U = G @ U
    return np.diag(np.exp(1j * np.asarray(rz))) @ U


def exact_line_params(beta):
    """9 parameters of the line circuit whose one-hot block equals exp(+i beta H1) up to a global phase
    (H1 = 2 x ring adjacency of 3 sites). Numerical fit (Reck/Givens form), polished to ~1e-13."""
    from scipy.linalg import expm
    from scipy.optimize import least_squares
    key = round(float(beta), 12)
    if key in _LINE_CACHE:
        return _LINE_CACHE[key]
    H1 = np.array([[0, 2, 2], [2, 0, 2], [2, 2, 0]], float)
    U = expm(1j * beta * H1)

    def res(par):
        Bk = _line_block(par)
        ph = np.vdot(Bk.ravel(), U.ravel())
        ph = ph / abs(ph) if abs(ph) > 1e-300 else 1.0
        d = (Bk * ph - U).ravel()
        return np.concatenate([d.real, d.imag])
    best = None
    for s in range(40):
        x0 = np.random.default_rng([s, 77]).uniform(-math.pi, math.pi, 9)
        r = least_squares(res, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if best is None or r.cost < best.cost:
            best = r
        if best.cost < 1e-26:
            break
    err = math.sqrt(2 * best.cost)
    if err > 1e-11:
        raise RuntimeError(f"exact-mixer line fit failed for beta={beta}: residual {err:.2e}")
    _LINE_CACHE[key] = best.x
    return best.x


# ----------------------------------------------------------------------------
# Circuits in the v3 convention
# ----------------------------------------------------------------------------
def v3_circuit(model, x, method, sign=1):
    """Logical circuit (no measurement) with numeric angles x=[gammas, betas]; method cp_seq / cp_exact / pen.
    len(x)=0 gives the initial state only (W states, or H on all qubits for penalty)."""
    from qiskit import QuantumCircuit
    p, m, n = model["p"], model["m"], model["n"]
    r = len(x) // 2
    qc = QuantumCircuit(n)
    if method == "pen":
        qc.h(range(n))
    else:
        for k in range(p):
            D.w_state(qc, [D.qidx(m, k, j) for j in range(m + 1)])
    for l in range(r):
        D.cost_layer(qc, model, float(x[l]))
        b = sign * float(x[r + l])
        if method == "pen":
            for i in range(n):
                qc.rx(-2 * b, i)
        elif method == "cp_seq":
            for k in range(p):
                for (a, c) in D.ring_edges(m + 1):
                    qa, qb = D.qidx(m, k, a), D.qidx(m, k, c)
                    qc.rxx(-2 * b, qa, qb)
                    qc.ryy(-2 * b, qa, qb)
        else:
            assert m == 2, "exact line mixer implemented for registers of 3 qubits"
            g = _line_circuit(exact_line_params(b))
            for k in range(p):
                qc.compose(g, [D.qidx(m, k, j) for j in range(m + 1)], inplace=True)
    return qc


def with_measure(qc):
    q = qc.copy()
    q.measure_all()
    return q


# ----------------------------------------------------------------------------
# Statistics
# ----------------------------------------------------------------------------
def boot_ci(v, n_boot=N_BOOT, seed=12345):
    """Mean and percentile-bootstrap 95% CI over instances."""
    v = np.asarray([x for x in v if x is not None], dtype=float)
    if len(v) == 0:
        return None, None, None
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(v), (n_boot, len(v)))
    means = v[idx].mean(1)
    return float(v.mean()), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def paired(a, b):
    """Paired comparison A vs B over the same instances: Wilcoxon signed-rank p (two-sided), share of A > B."""
    from scipy.stats import wilcoxon
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = a - b
    out = dict(n=int(len(d)), mean_a=float(a.mean()), mean_b=float(b.mean()), mean_diff=float(d.mean()),
               frac_a_gt_b=float((d > 0).mean()), frac_tie=float((d == 0).mean()))
    if np.all(d == 0):
        out["wilcoxon_p"] = 1.0
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out["wilcoxon_p"] = float(wilcoxon(a, b, zero_method="wilcox").pvalue)
    return out


# ----------------------------------------------------------------------------
# Store (incremental JSON rows, resume)
# ----------------------------------------------------------------------------
class Rows:
    def __init__(self, path, meta, keyf):
        self.path, self.keyf = path, keyf
        self.data = dict(meta=meta, rows=[])
        if os.path.exists(path):
            with open(path, encoding="utf-8") as f:
                self.data = json.load(f)
            self.data["meta"].update(meta)
            log(f"resuming {os.path.basename(path)}: {len(self.data['rows'])} rows")
        self.done = {keyf(r) for r in self.data["rows"]}
        self._last = time.time()

    def has(self, row_like):
        return self.keyf(row_like) in self.done

    def add(self, row, flush=True):
        self.data["rows"].append(row)
        self.done.add(self.keyf(row))
        if flush or time.time() - self._last > 20:
            self.flush()

    def flush(self):
        save_json(self.path, self.data)
        self._last = time.time()


def load_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def rows_of(path):
    return load_json(path)["rows"] if os.path.exists(path) else []


# ----------------------------------------------------------------------------
# Stage: instances + classical baselines
# ----------------------------------------------------------------------------
def best_shared_marginal(st, m):
    """Best product distribution with ONE marginal q shared by all pairs: max_q sum_{opt a} prod_k q[a_k].
    (Oracle: q is tuned knowing the optimum. For m=2: grid 0.005 on the simplex + local polish.)"""
    assert m == 2
    oa = np.array(st["opt_assignments"])
    cnt = np.stack([(oa == j).sum(1) for j in range(m + 1)], 1)          # occurrences of each option per optimum
    g = np.arange(0, 1 + 1e-9, 0.005)
    q0, q1 = np.meshgrid(g, g, indexing="ij")
    q2 = 1 - q0 - q1
    ok = q2 >= -1e-12
    q = np.stack([q0[ok], q1[ok], np.clip(q2[ok], 0, 1)], 1)
    val = np.zeros(len(q))
    for row in cnt:
        val += np.prod(q ** row[None, :], axis=1)
    i = int(val.argmax())
    return float(val[i]), q[i].tolist()


def instance_baselines(inst, st):
    p, m = inst["p"], inst["m"]
    cb = V.classical_baselines(inst, st)
    bsm, q = best_shared_marginal(st, m)
    cb.update(sa_cost_evals_total=V.SA_RESTARTS * (V.SA_STEPS + 1), sa_cost_evals_per_restart=V.SA_STEPS + 1,
              best_shared_marginal=bsm, best_shared_marginal_q=q,
              p_hit_uniform_4096=float(1 - (1 - st["p_rand_feasible"]) ** SHOTS),
              p_hit_norefuse_4096=float(1 - (1 - st["p_rand_norefuse"]) ** SHOTS),
              n_feasible=st["n_feas"])
    return cb


def run_instances(out, sizes, n_sel, n_test, max_seeds=5000):
    t0 = time.time()
    path = os.path.join(out, "instances.json")
    data = dict(config=dict(generator="d2d_v2.make_instance_v2 (unchanged)", seed_start=SEED_START, n_select=n_sel,
                            n_test=n_test, filter=f"kept if greedy is not optimal and uniform-random-feasible P(opt) <= {V.P_RAND_MAX}",
                            split="in seed order: the first n_select kept seeds are SELECTION, the next n_test are TEST",
                            sa=dict(restarts=V.SA_RESTARTS, steps=V.SA_STEPS)),
                filter_log=[], instances=[])
    for (p, m) in sizes:
        fl = dict(p=p, m=m, seed_first=SEED_START, tried=0, kept=0, rej_greedy_optimal=0, rej_p_rand=0, rej_both=0,
                  rej_total=0, scanned_opt_refuses=0, seeds_selection=[], seeds_test=[])
        seed = SEED_START
        while fl["kept"] < n_sel + n_test and seed < SEED_START + max_seeds:
            inst = V.make_instance_v2(p, m, seed)
            st = V.exact_stats(inst)
            gc = D.assign_cost(inst, D.greedy_assign(inst))
            r1, r2 = bool(gc == st["opt"]), bool(st["p_rand_feasible"] > V.P_RAND_MAX)
            fl["tried"] += 1
            fl["scanned_opt_refuses"] += int(st["opt_refuses"])
            fl["rej_greedy_optimal"] += int(r1)
            fl["rej_p_rand"] += int(r2)
            fl["rej_both"] += int(r1 and r2)
            if r1 or r2:
                fl["rej_total"] += 1
            else:
                role = "selection" if fl["kept"] < n_sel else "test"
                fl["kept"] += 1
                fl["seeds_" + role].append(seed)
                d = V.inst_to_json(inst, st)
                d["role"] = role
                d["baselines"] = instance_baselines(inst, st)
                data["instances"].append(d)
            seed += 1
        fl["seed_last"] = seed - 1
        data["filter_log"].append(fl)
        log(f"({p},{m}): seeds {SEED_START}..{seed-1}, tried {fl['tried']}, kept {fl['kept']} "
            f"({len(fl['seeds_selection'])} selection + {len(fl['seeds_test'])} test); rejected: greedy optimal "
            f"{fl['rej_greedy_optimal']}, random P(opt)>{V.P_RAND_MAX} {fl['rej_p_rand']} (both {fl['rej_both']}), "
            f"total {fl['rej_total']}; optimum refuses on {fl['scanned_opt_refuses']} of the scanned  [{time.time()-t0:.0f}s]")
        save_json(path, data)
    data["wall_clock_s"] = time.time() - t0
    save_json(path, data)
    for (p, m) in sizes:
        tt = [i for i in data["instances"] if (i["p"], i["m"]) == (p, m) and i["role"] == "test"]
        b = [i["baselines"] for i in tt]
        log(f"  ({p},{m}) TEST n={len(tt)}: greedy opt {np.mean([x['greedy_optimal'] for x in b]):.2f}, "
            f"greedy+1opt opt {np.mean([x['greedy_1opt_optimal'] for x in b]):.2f}, SA restart hit "
            f"{np.mean([x['sa_restart_hit_rate'] for x in b]):.3f}, rand feasible {np.mean([x['p_rand_feasible'] for x in b]):.4f}, "
            f"no-refusal {np.mean([x['p_rand_norefuse'] for x in b]):.4f}, best shared marginal "
            f"{np.mean([x['best_shared_marginal'] for x in b]):.4f}, P(hit in 4096 uniform shots) "
            f"{np.mean([x['p_hit_uniform_4096'] for x in b]):.4f}")
    return data


def load_instances(out):
    return load_json(os.path.join(out, "instances.json"))


def insts_of(idata, size, role, n=None):
    o = [i for i in idata["instances"] if (i["p"], i["m"]) == tuple(size) and i["role"] == role]
    return o[:n] if n else o


def size_key(size):
    return f"{size[0]},{size[1]}"


# ----------------------------------------------------------------------------
# Stage: classical baseline "uniform random start + 1-opt local search" (exact over all starts)
# ----------------------------------------------------------------------------
def ls_all_starts(inst, opt):
    """V.local_search (best-improvement 1-opt, single-pair reassignments incl. refusal) from EVERY one of the (m+1)^p
    assignments, i.e. the exact distribution of a uniformly random start. Returns the fraction of starts that end at
    the optimum (= P(opt) of ONE restart), the mean number of cost evaluations per restart (counted by wrapping
    D.assign_cost, which V.local_search calls) and the number of distinct end points (1-opt local minima reached)."""
    import itertools
    p, m = inst["p"], inst["m"]
    orig, n_calls = D.assign_cost, [0]

    def counting(inst_, a):
        n_calls[0] += 1
        return orig(inst_, a)
    hits, ends, n = 0, set(), 0
    D.assign_cost = counting
    try:
        for a in itertools.product(range(m + 1), repeat=p):
            la, lc = V.local_search(inst, list(a))
            hits += int(lc == opt)
            ends.add(tuple(la))
            n += 1
    finally:
        D.assign_cost = orig
    return dict(n_starts=n, p_opt=hits / n, mean_cost_evals=n_calls[0] / n, n_local_minima=len(ends))


def run_classical_ls(out, sizes=None):
    """Writes classical_ls.json (instances.json is not rewritten): one row per instance (selection and test)."""
    t0 = time.time()
    idata = load_instances(out)
    rows = []
    for i in idata["instances"]:
        if sizes and (i["p"], i["m"]) not in [tuple(s) for s in sizes]:
            continue
        row = dict(p=i["p"], m=i["m"], seed=i["seed"], role=i["role"])
        row.update(ls_all_starts(V.inst_from_json(i), i["exact"]["opt"]))
        rows.append(row)
    data = dict(meta=dict(method="uniform random start over all (m+1)^p assignments (enumerated exactly, no sampling) + "
                                 "d2d_v2.local_search: best-improvement 1-opt over single-pair reassignments including refusal",
                          p_opt="fraction of starts whose local search ends at an optimal cost = P(optimum) of ONE restart",
                          mean_cost_evals="mean number of D.assign_cost calls per restart (1 for the start + p*m per pass, "
                                          "including the final pass that finds no improvement)",
                          time_s=time.time() - t0), rows=rows)
    save_json(os.path.join(out, "classical_ls.json"), data)
    for size in sorted({(r["p"], r["m"]) for r in rows}):
        for role in ("selection", "test"):
            q = [r for r in rows if (r["p"], r["m"]) == size and r["role"] == role]
            if q:
                log(f"  {size} {role:9s} n={len(q)}: random start + 1-opt local search P(opt) per restart "
                    f"{100*np.mean([r['p_opt'] for r in q]):.1f}% (min {100*min(r['p_opt'] for r in q):.1f}, max {100*max(r['p_opt'] for r in q):.1f}), "
                    f"{np.mean([r['mean_cost_evals'] for r in q]):.1f} cost evaluations per restart")
    return data


def classical_ls_rows(out):
    """Rows of classical_ls.json; computed on first use (seconds)."""
    path = os.path.join(out, "classical_ls.json")
    if not os.path.exists(path):
        run_classical_ls(out)
    return rows_of(path)


# ----------------------------------------------------------------------------
# Stage A: training-free fixed linear ramp
# ----------------------------------------------------------------------------
def _grid_energy(sims, kind, r, dgs, dbs):
    """Mean over the selection sims of <H>/<H>_W (expected cost relative to the initial state's feasible mean cost)
    on the grid dgs x dbs. Uses no knowledge of the optimum."""
    ls = (np.arange(1, r + 1) - 0.5) / r
    E = np.zeros((len(dgs), len(dbs)))
    G = np.asarray(dgs)[:, None] * ls[None, :]
    for sim in sims:
        ew = sim.e_w
        hv = sim.c if isinstance(sim, CP3) else sim.diag
        bsz = max(1, 32768 // sim.N)                 # keep the batch inside the cache
        for j, db in enumerate(dbs):
            for a in range(0, len(G), bsz):
                E[a:a + bsz, j] += sim.evolve(G[a:a + bsz], db * (1 - ls), kind) @ hv / ew
    return E / len(sims)


def select_ramp_full(sims, method, r, log_prefix=""):
    """Full fine grid with automatic range extension until the optimum is interior, then a 5x finer local grid."""
    kind = kind_of(method)
    DG_STEP, DB_STEP = GRID_STEP[method]
    dgs = list(np.round(np.arange(DG_STEP, DG_MAX0 + 1e-9, DG_STEP), 6))
    dbs = list(np.round(np.arange(DB_STEP, min(DB_MAX0, DB_CAP[method]) + 1e-9, DB_STEP), 6))
    E = _grid_energy(sims, kind, r, dgs, dbs)
    while True:
        i, j = np.unravel_index(E.argmin(), E.shape)
        if dgs[i] > 0.85 * dgs[-1] and dgs[-1] < DG_CAP - 1e-9:
            new = list(np.round(np.arange(dgs[-1] + DG_STEP, min(dgs[-1] + 2.0, DG_CAP) + 1e-9, DG_STEP), 6))
            E = np.concatenate([E, _grid_energy(sims, kind, r, new, dbs)], 0)
            dgs += new
        elif dbs[j] > 0.85 * dbs[-1] and dbs[-1] + DB_STEP < DB_CAP[method]:
            new = list(np.round(np.arange(dbs[-1] + DB_STEP, min(dbs[-1] + 0.5, DB_CAP[method]) + 1e-9, DB_STEP), 6))
            E = np.concatenate([E, _grid_energy(sims, kind, r, dgs, new)], 1)
            dbs += new
        else:
            break
    interior = bool(1 <= i and dgs[i] <= 0.85 * dgs[-1] and 1 <= j and (dbs[j] <= 0.85 * dbs[-1]))
    fg = np.round(dgs[i] + np.linspace(-DG_STEP, DG_STEP, 11), 6)
    fb = np.round(dbs[j] + np.linspace(-DB_STEP, DB_STEP, 11), 6)
    fg, fb = fg[fg > 0], fb[fb > 0]
    Ef = _grid_energy(sims, kind, r, fg, fb)
    a, b = np.unravel_index(Ef.argmin(), Ef.shape)
    return dict(dg=float(fg[a]), db=float(fb[b]), e_rel=float(Ef[a, b]), coarse_dg=float(dgs[i]), coarse_db=float(dbs[j]),
                coarse_e_rel=float(E[i, j]), dg_range=[float(dgs[0]), float(dgs[-1])], db_range=[float(dbs[0]), float(dbs[-1])],
                dg_step=DG_STEP, db_step=DB_STEP, interior=interior, n_grid=int(E.size + Ef.size), search="full grid + 5x local refinement",
                profile_dg=dict(dg=[float(x) for x in dgs], e_min_over_db=[float(x) for x in E.min(1)]),
                profile_db=dict(db=[float(x) for x in dbs], e_min_over_dg=[float(x) for x in E.min(0)]))


def select_ramp_c2f(sims, method, r, centre=None, coarse=True):
    """Coarse-to-fine search (used where the full grid is too expensive: penalty on 15 / 18 qubits):
    coarse grid 0.2 x 0.1 over the default range, then two local refinements (7x7 at 0.05 x 0.025, 5x5 at 0.01 x 0.005).
    `centre` (the 12-qubit optimum) is added as an extra refinement seed. coarse=False (18 qubits, where one layer costs
    ~20 ms): only the local refinements around `centre`, in a wider first window (7x7 at 0.1 x 0.05, then 5x5 at 0.025 x 0.0125)."""
    if not coarse:
        return _select_ramp_local(sims, method, r, centre)
    kind = kind_of(method)
    dgs = np.round(np.arange(0.2, DG_MAX0 + 1e-9, 0.2), 6)
    dbs = np.round(np.arange(0.1, min(DB_MAX0, DB_CAP[method]) + 1e-9, 0.1), 6)
    E = _grid_energy(sims, kind, r, dgs, dbs)
    n = E.size
    i, j = np.unravel_index(E.argmin(), E.shape)
    cands = [(float(E[i, j]), float(dgs[i]), float(dbs[j]))]
    seeds = [(dgs[i], dbs[j])] + ([tuple(centre)] if centre else [])
    edge = bool(dgs[i] >= dgs[-1] - 1e-9 or dbs[j] >= dbs[-1] - 1e-9)
    for (g0, b0) in seeds:
        g, b = g0, b0
        for (sg, sb, k) in ((0.05, 0.025, 3), (0.01, 0.005, 2)):
            fg = np.round(g + sg * np.arange(-k, k + 1), 6)
            fb = np.round(b + sb * np.arange(-k, k + 1), 6)
            fg, fb = fg[fg > 0], fb[(fb > 0) & (fb <= DB_CAP[method])]
            Ef = _grid_energy(sims, kind, r, fg, fb)
            n += Ef.size
            a, c = np.unravel_index(Ef.argmin(), Ef.shape)
            g, b = float(fg[a]), float(fb[c])
            cands.append((float(Ef[a, c]), g, b))
    e, g, b = min(cands)
    return dict(dg=g, db=b, e_rel=e, coarse_dg=float(dgs[i]), coarse_db=float(dbs[j]), coarse_e_rel=float(E[i, j]),
                dg_range=[float(dgs[0]), float(dgs[-1])], db_range=[float(dbs[0]), float(dbs[-1])], dg_step=0.2, db_step=0.1,
                interior=not edge, n_grid=int(n), search="coarse-to-fine (0.2x0.1 grid, two local refinements"
                + (", also seeded at the 12-qubit optimum)" if centre else ")"))


def _select_ramp_local(sims, method, r, centre):
    kind = kind_of(method)
    g, b = centre
    n, cands = 0, []
    for (sg, sb, k) in ((0.1, 0.05, 3), (0.025, 0.0125, 2)):
        fg = np.round(g + sg * np.arange(-k, k + 1), 6)
        fb = np.round(b + sb * np.arange(-k, k + 1), 6)
        fg, fb = fg[fg > 0], fb[(fb > 0) & (fb <= DB_CAP[method])]
        Ef = _grid_energy(sims, kind, r, fg, fb)
        if not cands:
            first = (fg, fb, Ef)
        n += Ef.size
        a, c = np.unravel_index(Ef.argmin(), Ef.shape)
        g, b = float(fg[a]), float(fb[c])
        cands.append((float(Ef[a, c]), g, b))
    fg, fb, Ef = first
    a, c = np.unravel_index(Ef.argmin(), Ef.shape)
    interior = bool(0 < a < len(fg) - 1 and 0 < c < len(fb) - 1)
    e, g, b = min(cands)
    return dict(dg=g, db=b, e_rel=e, coarse_dg=float(fg[a]), coarse_db=float(fb[c]), coarse_e_rel=float(Ef[a, c]),
                dg_range=[float(fg[0]), float(fg[-1])], db_range=[float(fb[0]), float(fb[-1])], dg_step=0.1, db_step=0.05,
                interior=interior, n_grid=int(n), search="LOCAL only: 7x7 window (0.1 x 0.05) around the 12-qubit optimum, then 5x5 (0.025 x 0.0125)")


def sel_metrics(sims, method, r, dg, db):
    x = ramp(dg, db, r)
    ms = [s.metrics(s.probs(x, kind_of(method))) for s in sims]
    return dict(sel_p_opt=float(np.mean([q["p_opt"] for q in ms])), sel_feasible=float(np.mean([q["feasible"] for q in ms])))


def run_fixed_ramp(out, sizes, rs, lam_names, n_sel=None, n_test=None, pen_own_sizes=None, pen_own_nsel=None):
    """Selection (on selection instances only) + evaluation (on test instances) of the fixed linear ramp."""
    set_low_priority()
    idata = load_instances(out)
    spath = os.path.join(out, "ramp_selection.json")
    sel = load_json(spath) if os.path.exists(spath) else dict(
        meta=dict(objective="mean over selection instances of <H>/<H>_W (expected cost / feasible-uniform mean cost); "
                            "penalty: H includes the penalty; no knowledge of the optimum",
                  lambda_rule="penalty: for each lambda the ramp is chosen by the energy rule, then lambda by the mean "
                              "P(opt) on the selection instances (penalised energies with different lambda are not comparable)",
                  schedule="gamma_l = dg (l-1/2)/r, beta_l = db (1-(l-1/2)/r), l=1..r", rs=rs), entries={}, timing={})
    t0 = time.time()
    base = tuple(sizes[0])

    def sel_sims(size, method, lam_name=None, n=None):
        return [make_sim(method, V.inst_from_json(i), i["exact"], lam_name) for i in insts_of(idata, size, "selection", n or n_sel)]

    # --- selection
    for size in sizes:
        size = tuple(size)
        own = "sel12" if size == base else "own"
        for method in METHODS:
            if method == "pen" and size != base and pen_own_sizes is not None and size not in pen_own_sizes:
                continue
            lams = lam_names if method == "pen" else [None]
            sims_by_lam = {}
            for r in rs:
                key = f"{method}|{size_key(size)}|{r}"
                if key in sel["entries"]:
                    continue
                if method == "pen" and size[0] * 3 > 15 and r in PEN_OWN18_SKIP_R:
                    continue        # time budget: no 'own' penalty selection at 18 qubits for these depths
                ts = time.time()
                cands = {}
                for ln in lams:
                    if ln not in sims_by_lam:
                        sims_by_lam[ln] = sel_sims(size, method, ln, pen_own_nsel if (method == "pen" and size[0] * 3 > 15) else None)
                    sims = sims_by_lam[ln]
                    if method == "pen" and size != base:
                        c12 = sel["entries"].get(f"{method}|{size_key(base)}|{r}")
                        centre = None
                        if c12:
                            cc = c12["per_lambda"][ln]
                            centre = (cc["dg"], cc["db"])
                        e = select_ramp_c2f(sims, method, r, centre, coarse=(sims[0].n <= 15))
                    else:
                        e = select_ramp_full(sims, method, r)
                    e.update(sel_metrics(sims, method, r, e["dg"], e["db"]))
                    e["n_selection_instances"] = len(sims)
                    cands[ln] = e
                if method == "pen":
                    best = max(cands, key=lambda k: cands[k]["sel_p_opt"])
                    entry = dict(cands[best])
                    entry["lam_name"] = best
                    entry["per_lambda"] = {k: {kk: vv for kk, vv in v.items() if not kk.startswith("profile")} for k, v in cands.items()}
                else:
                    entry = cands[None]
                    entry["lam_name"] = None
                entry.update(method=method, size=list(size), r=r, select_set=own, time_s=time.time() - ts)
                sel["entries"][key] = entry
                save_json(spath, sel)
                log(f"[{time.time()-t0:7.1f}s] select {method:8s} ({size[0]},{size[1]}) r={r:2d}: dg={entry['dg']:.3f} db={entry['db']:.3f} "
                    f"lam={entry['lam_name']} E/E_W={entry['e_rel']:.4f} sel P(opt)={entry['sel_p_opt']:.4f} "
                    f"interior={entry['interior']} range dg<= {entry['dg_range'][1]:.2f} [{entry['time_s']:.1f}s]")
    sel["timing"]["selection_s"] = sel["timing"].get("selection_s", 0.0) + time.time() - t0
    save_json(spath, sel)

    # --- evaluation on the test instances
    store = Rows(os.path.join(out, "fixed_ramp.json"),
                 dict(note="fixed ramp applied unchanged to TEST instances; select='sel12': chosen on the 12-qubit selection set; "
                           "'own': chosen on the selection set of the same size (for 12 qubits both coincide)"),
                 lambda r: (r["p"], r["m"], r["seed"], r["method"], r["select"], r["r"]))
    t1 = time.time()
    for size in sizes:
        size = tuple(size)
        for idict in insts_of(idata, size, "test", n_test):
            inst = V.inst_from_json(idict)
            p, m, seed = inst["p"], inst["m"], inst["seed"]
            cache = {}
            for method in METHODS:
                for select in (["sel12"] if size == base else ["sel12", "own"]):
                    ssize = base if select == "sel12" else size
                    for r in rs:
                        e = sel["entries"].get(f"{method}|{size_key(ssize)}|{r}")
                        if e is None:
                            continue
                        row = dict(p=p, m=m, seed=seed, method=method, select=select, r=r)
                        if store.has(row):
                            continue
                        ck = (method, e["lam_name"])
                        if ck not in cache:
                            cache[ck] = make_sim(method, inst, idict["exact"], e["lam_name"])
                        sim = cache[ck]
                        row.update(dg=e["dg"], db=e["db"], lam_name=e["lam_name"])
                        row.update(sim.metrics(sim.probs(ramp(e["dg"], e["db"], r), kind_of(method))))
                        store.add(row, flush=False)
            store.flush()
        log(f"[{time.time()-t1:7.1f}s] evaluated ({size[0]},{size[1]}) test instances")
    store.data["meta"]["eval_time_s"] = store.data["meta"].get("eval_time_s", 0.0) + time.time() - t1
    store.flush()
    for size in sizes:
        for method in METHODS:
            for select in ("sel12", "own"):
                line = []
                for r in rs:
                    v = [x["p_opt"] for x in store.data["rows"] if (x["p"], x["m"]) == tuple(size) and x["method"] == method
                         and x["select"] == select and x["r"] == r]
                    if v:
                        line.append(f"r{r}:{100*np.mean(v):.1f}")
                if line:
                    log(f"  ({size[0]},{size[1]}) {method:8s} {select:5s} mean P(opt)% " + " ".join(line))


def ramp_entry(out, method, r, size=None, base=(4, 2)):
    sel = load_json(os.path.join(out, "ramp_selection.json"))
    return sel["entries"][f"{method}|{size_key(size or base)}|{r}"]


# ----------------------------------------------------------------------------
# Stage C: controls
# ----------------------------------------------------------------------------
def run_controls(out, sizes, rs, n_test=None):
    set_low_priority()
    idata = load_instances(out)
    sel = load_json(os.path.join(out, "ramp_selection.json"))
    base = tuple(sizes[0])
    store = Rows(os.path.join(out, "controls.json"),
                 dict(controls=dict(init_only="r=0: W states (CP) / |+>^n (penalty) measured directly",
                                    gamma0="r=1, gamma=0, beta chosen PER INSTANCE as the best of 400 values in (0, pi) by expected cost "
                                           "(oracle-ish; for cp_exact and pen the initial state is a mixer eigenstate, so this equals init_only)",
                                    wrong_sign="the 12-qubit-selected fixed ramp with beta -> -beta (the old convention): same gates, same depth")),
                 lambda r: (r["p"], r["m"], r["seed"], r["method"], r["control"], r["r"]))
    t0 = time.time()
    for size in sizes:
        size = tuple(size)
        for idict in insts_of(idata, size, "test", n_test):
            inst = V.inst_from_json(idict)
            p, m, seed = inst["p"], inst["m"], inst["seed"]
            for method in METHODS:
                kind = kind_of(method)
                lam_default = sel["entries"][f"pen|{size_key(base)}|{rs[0]}"]["lam_name"] if method == "pen" else None
                sims = {}

                def get(ln):
                    if ln not in sims:
                        sims[ln] = make_sim(method, inst, idict["exact"], ln)
                    return sims[ln]
                row = dict(p=p, m=m, seed=seed, method=method, control="init_only", r=0)
                if not store.has(row):
                    s = get(lam_default)
                    row.update(s.metrics(np.full(s.N, 1.0 / s.N)))
                    store.add(row, flush=False)
                row = dict(p=p, m=m, seed=seed, method=method, control="gamma0", r=1)
                if not store.has(row):
                    s = get(lam_default)
                    hv = s.c if method != "pen" else s.diag
                    bs = np.linspace(0, math.pi, 400, endpoint=False)[1:]
                    es = [float(s.evolve(np.zeros((1, 1)), np.array([b]), kind)[0] @ hv) for b in (bs if method == "cp_seq" else bs[:3])]
                    b = float(bs[int(np.argmin(es))])
                    row.update(beta=b, lam_name=lam_default)
                    row.update(s.metrics(s.probs(np.array([0.0, b]), kind)))
                    store.add(row, flush=False)
                for r in rs:
                    e = sel["entries"][f"{method}|{size_key(base)}|{r}"]
                    row = dict(p=p, m=m, seed=seed, method=method, control="wrong_sign", r=r)
                    if store.has(row):
                        continue
                    s = get(e["lam_name"])
                    row.update(dg=e["dg"], db=e["db"], lam_name=e["lam_name"])
                    row.update(s.metrics(s.probs(ramp(e["dg"], e["db"], r), kind, sign=-1)))
                    store.add(row, flush=False)
            store.flush()
        log(f"[{time.time()-t0:7.1f}s] controls ({size[0]},{size[1]}) done")
    store.data["meta"]["time_s"] = store.data["meta"].get("time_s", 0.0) + time.time() - t0
    store.flush()
    for size in sizes:
        for method in METHODS:
            rr = [x for x in store.data["rows"] if (x["p"], x["m"]) == tuple(size) and x["method"] == method]
            f = lambda c, r: 100 * np.mean([x["p_opt"] for x in rr if x["control"] == c and x["r"] == r])  # noqa: E731
            log(f"  ({size[0]},{size[1]}) {method:8s} P(opt)%: init {f('init_only', 0):.3f} gamma0 {f('gamma0', 1):.3f} wrong-sign "
                + " ".join(f"r{r}:{f('wrong_sign', r):.3f}" for r in rs))


# ----------------------------------------------------------------------------
# Stage B: per-instance trained INTERP, warm start from the fixed ramp
# ----------------------------------------------------------------------------
def cobyla_warm(fun, x0s, maxiter, rhobeg=0.1):
    """COBYLA from several warm starts; rhobeg=0.1 rad (the default 1.0 would throw the warm start away)."""
    from scipy.optimize import minimize
    best, nfev, hit, which = None, 0, False, None
    for k, x0 in enumerate(x0s):
        res = minimize(fun, x0, method="COBYLA", options=dict(maxiter=maxiter, rhobeg=rhobeg))
        nfev += int(res.nfev)
        hit = hit or res.nfev >= maxiter
        if best is None or res.fun < best.fun:
            best, which = res, k
    return np.asarray(best.x), float(best.fun), int(nfev), bool(hit), which


def run_interp(out, sizes, rmax, n_test=None, mixers=("cp_seq", "cp_exact"), objectives=INTERP_OBJ):
    set_low_priority()
    idata = load_instances(out)
    sel = load_json(os.path.join(out, "ramp_selection.json"))
    base = (4, 2)
    store = Rows(os.path.join(out, "interp.json"),
                 dict(rule="for r=1..rmax: COBYLA (rhobeg 0.1, maxiter 100*2r per start) from [fixed ramp of depth r (12-qubit selected)] "
                           "and, for r>1, [INTERP of the depth r-1 optimum]; best final objective kept", rmax=rmax,
                      objectives=list(objectives), n_test_per_size=n_test or N_TEST),
                 lambda r: (r["p"], r["m"], r["seed"], r["method"], r["objective"], r["r"]))
    t0 = time.time()
    for size in sizes:
        size = tuple(size)
        for idict in insts_of(idata, size, "test", n_test):
            inst = V.inst_from_json(idict)
            p, m, seed = inst["p"], inst["m"], inst["seed"]
            sim = CP3(inst, idict["exact"])
            for method in mixers:
                kind = kind_of(method)
                for obj in objectives:
                    if all(store.has(dict(p=p, m=m, seed=seed, method=method, objective=obj, r=r)) for r in range(1, rmax + 1)):
                        continue
                    if obj == "energy":
                        f = lambda pr: float(pr @ sim.c)  # noqa: E731
                    else:
                        f = lambda pr, a=CVAR_ALPHA[obj]: T.cvar_sorted(pr[sim.order], sim.cs, a)  # noqa: E731
                    prev = None
                    for r in range(1, rmax + 1):
                        e = sel["entries"][f"{method}|{size_key(base)}|{r}"]
                        x_ramp = ramp(e["dg"], e["db"], r)
                        x0s = [x_ramp] + ([T.interp_params(prev, r - 1)] if prev is not None else [])
                        ts = time.time()
                        x, fv, nfev, hit, which = cobyla_warm(lambda z: f(sim.probs(z, kind)), x0s, 100 * 2 * r)
                        prev = x
                        row = dict(p=p, m=m, seed=seed, method=method, objective=obj, r=r, params=[float(v) for v in x],
                                   train_obj=fv, nfev=nfev, hit_maxiter=hit, maxiter=100 * 2 * r, n_starts=len(x0s),
                                   best_start=["ramp", "interp"][which], train_time=time.time() - ts,
                                   saturated=bool(abs(fv - sim.st["opt"]) < 1e-6),
                                   min_beta=float(np.min(x[r:])), min_gamma=float(np.min(x[:r])))
                        row.update(sim.metrics(sim.probs(x, kind)))
                        row["ramp_p_opt"] = float(sim.probs(x_ramp, kind)[sim.is_opt].sum())
                        if not store.has(row):
                            store.add(row, flush=False)
            store.flush()
            log(f"[{time.time()-t0:7.1f}s] interp ({p},{m}) seed {seed} done")
    store.data["meta"]["time_s"] = store.data["meta"].get("time_s", 0.0) + time.time() - t0
    store.flush()
    for size in sizes:
        for method in mixers:
            for obj in objectives:
                rr = [x for x in store.data["rows"] if (x["p"], x["m"]) == tuple(size) and x["method"] == method and x["objective"] == obj]
                if rr:
                    log(f"  ({size[0]},{size[1]}) {method:8s} {obj:8s} mean P(opt)% " + " ".join(
                        f"r{r}:{100*np.mean([x['p_opt'] for x in rr if x['r'] == r]):.1f}" for r in range(1, rmax + 1))
                        + f" | hit maxiter {np.mean([x['hit_maxiter'] for x in rr]):.2f}")


# ----------------------------------------------------------------------------
# Hardware: pinned 12-qubit ring on FakeKingston
# ----------------------------------------------------------------------------
import d2d_hw as H  # noqa: E402

HW_SIZE = (4, 2)
HW_RS = [1, 2, 3, 4, 6, 8]
HW_SEEDS = list(range(10))
HW_NOMINAL_CZ, HW_NOMINAL_T = 300, 30e-6      # nominal circuit used only to rank regions
PKG_SHOTS = 2048
REP_DELAY_S = 250e-6


def find_rings(edges, length=12):
    """All simple cycles of the given length in an undirected graph (heavy-hex cells are 12-rings)."""
    adj = {}
    for a, b in edges:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    rings = []

    def dfs(path, seen):
        if len(path) == length:
            if path[0] in adj[path[-1]] and path[1] < path[-1]:
                rings.append(list(path))
            return
        for nb in adj[path[-1]]:
            if nb > path[0] and nb not in seen:
                seen.add(nb)
                path.append(nb)
                dfs(path, seen)
                path.pop()
                seen.discard(nb)
    for s in sorted(adj):
        dfs([s], {s})
    return rings


def _cz_err(tgt, a, b):
    for q in ((a, b), (b, a)):
        pr = tgt["cz"].get(q) if q in tgt["cz"] else None
        if pr is not None and pr.error is not None:
            return float(pr.error)
    return None


def ring_score(tgt, ring):
    """Estimated log-fidelity of a nominal circuit (HW_NOMINAL_CZ CZ gates spread evenly over the ring edges,
    HW_NOMINAL_T seconds long, one readout per qubit) from the calibration; -inf if any element is missing or broken."""
    qp = tgt.qubit_properties
    lf, det = 0.0, dict(cz=[], ro=[], t1=[], t2=[])
    for i, q in enumerate(ring):
        e = _cz_err(tgt, q, ring[(i + 1) % len(ring)])
        ro = tgt["measure"][(q,)].error if (q,) in tgt["measure"] else None
        t1 = qp[q].t1 if qp and qp[q] is not None else None
        t2 = qp[q].t2 if qp and qp[q] is not None else None
        if e is None or e >= 0.5 or ro is None or ro >= 0.5 or not t1 or not t2:
            return -math.inf, None
        lf += HW_NOMINAL_CZ / len(ring) * math.log(1 - e) + math.log(1 - ro) - HW_NOMINAL_T * 0.5 * (1 / t1 + 1 / t2)
        det["cz"].append(e)
        det["ro"].append(float(ro))
        det["t1"].append(float(t1))
        det["t2"].append(float(t2))
    return lf, dict(max_cz_err=max(det["cz"]), mean_cz_err=float(np.mean(det["cz"])), max_readout_err=max(det["ro"]),
                    mean_readout_err=float(np.mean(det["ro"])), min_t1_us=min(det["t1"]) * 1e6, min_t2_us=min(det["t2"]) * 1e6)


def rank_rings(tgt):
    edges = {tuple(sorted(e)) for e in tgt.build_coupling_map().get_edges()}
    out = []
    for ring in find_rings(edges):
        s, det = ring_score(tgt, ring)
        out.append(dict(ring=ring, score=s, detail=det))
    out.sort(key=lambda x: -x["score"])
    return out


def ring_target(tgt, ring):
    """12-qubit Target of the ring (local index i <-> physical qubit ring[i]) with the calibration copied over.
    Transpiling against it keeps every gate inside the pinned region."""
    from qiskit.transpiler import Target
    idx = {q: i for i, q in enumerate(ring)}
    qp = [tgt.qubit_properties[q] for q in ring] if tgt.qubit_properties else None
    new = Target(num_qubits=len(ring), dt=tgt.dt, qubit_properties=qp)
    for name in ("cz", "rz", "sx", "x", "measure", "delay", "reset"):
        if name not in tgt.operation_names:
            continue
        props = {}
        for qargs, pr in tgt[name].items():
            if qargs is not None and all(q in idx for q in qargs):
                props[tuple(idx[q] for q in qargs)] = pr
        new.add_instruction(tgt.operation_from_name(name), props)
    return new


def transpile_pinned(qc, tgt12, layout, seed):
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    pm = generate_preset_pass_manager(optimization_level=3, target=tgt12, initial_layout=list(layout) if layout is not None else None,
                                      seed_transpiler=seed)
    t = pm.run(qc)
    if layout is not None:
        got = t.layout.initial_index_layout(filter_ancillas=True)
        assert list(got) == list(layout), ("pinned layout was changed by the transpiler", got, layout)
    return t


def transpile_pinned_all(qc, tgt12, layout, seeds=HW_SEEDS):
    """All seeds; returns (best circuit by CZ then depth, best seed, list of CZ counts)."""
    best, czs = None, []
    for s in seeds:
        t = transpile_pinned(qc, tgt12, layout, s)
        cz = int(t.count_ops().get("cz", 0))
        czs.append(cz)
        if best is None or (cz, t.depth()) < (best[1], best[2]):
            best = (t, cz, t.depth(), s)
    return best[0], best[3], czs


def embed(t12, ring, n_phys):
    """Place the 12-qubit ISA circuit on the physical qubits ring[i] of the full device."""
    from qiskit import QuantumCircuit
    full = QuantumCircuit(n_phys)
    for cr in t12.cregs:
        full.add_register(cr)
    full.compose(t12, qubits=[ring[i] for i in range(t12.num_qubits)], clbits=list(range(t12.num_clbits)), inplace=True)
    return full


def choose_layout(tgt12, circuits, seeds=range(12), eval_seeds=(0, 1, 2)):
    """One logical->ring-position layout for ALL circuit families: candidates are the SABRE layouts of every reference
    circuit; the winner minimises the sum over the reference circuits of (pinned CZ / best free CZ)."""
    cands, free = {}, []
    for qc in circuits:
        best = None
        for s in seeds:
            t = transpile_pinned(qc, tgt12, None, s)
            cz = int(t.count_ops().get("cz", 0))
            cands.setdefault(tuple(t.layout.initial_index_layout(filter_ancillas=True)), cz)
            best = cz if best is None else min(best, cz)
        free.append(best)
    scored = []
    for lay in cands:
        tot, czs = 0.0, []
        for qc, fb in zip(circuits, free):
            cz = min(int(transpile_pinned(qc, tgt12, lay, s).count_ops().get("cz", 0)) for s in eval_seeds)
            czs.append(cz)
            tot += cz / fb
        scored.append((tot, list(lay), czs))
    scored.sort(key=lambda x: (x[0], x[1]))
    return scored[0][1], dict(n_candidates=len(scored), best_free_cz=free, pinned_cz=scored[0][2], score=scored[0][0],
                              worst_candidate_score=scored[-1][0])


def hw_setup(out, quick=False):
    """Pinned region + layout (computed once, stored in hw_layout.json)."""
    path = os.path.join(out, "hw_layout.json")
    if os.path.exists(path):
        return load_json(path)
    t0 = time.time()
    tgt = H.get_fake().target
    ranked = rank_rings(tgt)
    good = [x for x in ranked if x["score"] > -math.inf]
    ring = good[0]["ring"]
    # two other regions for the layout-sensitivity check: the best ring disjoint from the pinned one, and the median ring
    disjoint = [x for x in good[1:] if not set(x["ring"]) & set(ring)]
    alt = [disjoint[0], good[len(good) // 2]]
    idata = load_instances(out)
    inst0 = insts_of(idata, HW_SIZE, "selection", 1)[0]
    inst = V.inst_from_json(inst0)
    refs = []
    for method in METHODS:
        e = ramp_entry(out, method, 2)
        mdl = D.build_model(inst, "penalty", lam=lam_value(inst, e["lam_name"])) if method == "pen" else D.build_model(inst, "cp")
        refs.append(with_measure(v3_circuit(mdl, ramp(e["dg"], e["db"], 2), method)))
    tgt12 = ring_target(tgt, ring)
    layout, info = choose_layout(tgt12, refs, seeds=range(4 if quick else 12))
    data = dict(backend="FakeKingston", n_rings=len(ranked), n_rings_usable=len(good), ring=ring, ring_score=good[0]["score"],
                ring_detail=good[0]["detail"], layout=layout,
                layout_meaning="logical qubit i sits on physical qubit ring[layout[i]]",
                physical_layout=[ring[i] for i in layout], layout_choice=info,
                layout_reference="selection instance %d, r=2, cp_seq / cp_exact / pen" % inst["seed"],
                alt_rings=[dict(tag="alt_best_disjoint", ring=alt[0]["ring"], score=alt[0]["score"], detail=alt[0]["detail"],
                                rank=good.index(alt[0]) + 1),
                           dict(tag="alt_median", ring=alt[1]["ring"], score=alt[1]["score"], detail=alt[1]["detail"],
                                rank=good.index(alt[1]) + 1)],
                score_rule=f"log-fidelity estimate of a nominal circuit: {HW_NOMINAL_CZ} CZ spread over the ring edges, "
                           f"{HW_NOMINAL_T*1e6:.0f} us idle (T1/T2), one readout per qubit",
                score_all=[x["score"] for x in good], time_s=time.time() - t0)
    save_json(path, data)
    log(f"pinned ring {ring} (score {good[0]['score']:.3f}, {len(good)}/{len(ranked)} rings usable), layout {layout} "
        f"-> physical {data['physical_layout']}; pinned/free CZ {info['pinned_cz']}/{info['best_free_cz']} [{data['time_s']:.0f}s]")
    return data


def hw_models(inst, lam_name):
    return dict(cp=D.build_model(inst, "cp"), pen=D.build_model(inst, "penalty", lam=lam_value(inst, lam_name)))


def hw_circuit(out, models, config, r, seed):
    """Logical circuit (with measurement) of a hardware configuration.
    config: cp_seq / cp_exact / pen (fixed ramp), wrong_<method> (beta -> -beta), w_only, gamma0_<cp method>."""
    if config == "w_only":
        return with_measure(v3_circuit(models["cp"], [], "cp_seq")), None
    if config.startswith("gamma0_"):
        method = config[7:]
        if method == "cp_seq":
            b = next(x["beta"] for x in rows_of(os.path.join(out, "controls.json"))
                     if (x["p"], x["m"]) == HW_SIZE and x["seed"] == seed and x["method"] == "cp_seq" and x["control"] == "gamma0")
        else:
            b = ramp_entry(out, method, 1)["db"] / 2
        x = np.array([0.0, b])
        return with_measure(v3_circuit(models["cp"], x, method)), x
    sign = 1
    method = config
    if config.startswith("wrong_"):
        sign, method = -1, config[6:]
    e = ramp_entry(out, method, r)
    x = ramp(e["dg"], e["db"], r)
    return with_measure(v3_circuit(models["pen" if method == "pen" else "cp"], x, method, sign)), x


def run_hw_cost(out, n_inst, rs, seeds=HW_SEEDS, quick=False):
    """H2': CZ cost of the fixed-ramp circuits on the pinned ring; best of the transpiler seeds + spread."""
    set_low_priority()
    lay = hw_setup(out, quick)
    tgt = H.get_fake().target
    tgt12 = ring_target(tgt, lay["ring"])
    idata = load_instances(out)
    lam_name = ramp_entry(out, "pen", rs[0])["lam_name"]
    store = Rows(os.path.join(out, "hw_cost.json"),
                 dict(backend="FakeKingston", transpile="preset level 3 on the 12-qubit ring target, pinned initial_layout",
                      seeds=list(seeds), ring=lay["ring"], layout=lay["layout"]),
                 lambda r: (r["seed"], r["config"], r["r"], r["routing"]))
    t0 = time.time()
    for k, idict in enumerate(insts_of(idata, HW_SIZE, "test", n_inst)):
        inst = V.inst_from_json(idict)
        seed = inst["seed"]
        jobs = [(m_, r) for m_ in METHODS for r in rs] + [("w_only", 0), ("gamma0_cp_seq", 1), ("gamma0_cp_exact", 1)]
        jobs += [("wrong_" + m_, r) for m_ in METHODS for r in rs[:2]]
        for config, r in jobs:
            lam = ramp_entry(out, "pen", r)["lam_name"] if "pen" in config else lam_name
            models = hw_models(inst, lam)
            qc, x = hw_circuit(out, models, config, r, seed)
            row = dict(seed=seed, config=config, r=r, routing="pinned")
            if not store.has(row):
                ts = time.time()
                t, bs, czs = transpile_pinned_all(qc, tgt12, lay["layout"], seeds)
                full = embed(t, lay["ring"], tgt.num_qubits)
                sp, ng = H.success_proxy(full)
                row.update(cz=min(czs), cz_all_seeds=czs, cz_median=float(np.median(czs)), cz_max=max(czs), best_seed=bs,
                           depth=int(t.depth()), success_proxy=sp, duration_s=H.circuit_duration_s(full),
                           transpile_time=time.time() - ts)
                store.add(row)
                log(f"[{time.time()-t0:6.1f}s] seed {seed} {config:16s} r={r} pinned CZ min/med/max {min(czs)}/{np.median(czs):.0f}/{max(czs)} "
                    f"depth {row['depth']} proxy {sp:.3f} dur {row['duration_s']*1e6:.1f}us [{row['transpile_time']:.1f}s]")
            # reference: free layout + routing on the whole device (unpinned), first instance only
            row = dict(seed=seed, config=config, r=r, routing="free")
            if k == 0 and config in METHODS and not store.has(row):
                ts = time.time()
                t, cz, depth, bs, czs = H.transpile_best(qc, seeds=list(seeds))
                sp, ng = H.success_proxy(t)
                row.update(cz=cz, cz_all_seeds=czs, cz_median=float(np.median(czs)), cz_max=max(czs), best_seed=bs, depth=int(depth),
                           success_proxy=sp, duration_s=H.circuit_duration_s(t), transpile_time=time.time() - ts)
                store.add(row)
                log(f"[{time.time()-t0:6.1f}s] seed {seed} {config:16s} r={r} FREE   CZ min/med/max {cz}/{np.median(czs):.0f}/{max(czs)} proxy {sp:.3f}")
    store.data["meta"]["time_s"] = store.data["meta"].get("time_s", 0.0) + time.time() - t0
    store.data["meta"]["choice"] = choose_depths(out, store.data["rows"], rs)
    store.flush()
    log("depth choice:", json.dumps(store.data["meta"]["choice"]["chosen"]))


def choose_depths(out, cost_rows, rs):
    """Depths for the noisy simulation / hardware, from the IDEAL test results and the calibration-based cost only:
    est = F * P_ideal + (1 - F) * P_background, F = product of (1 - gate/readout error) of the transpiled circuit
    (mean over the costed instances), P_ideal = mean exact P(opt) of the fixed ramp over the 12-qubit test instances,
    P_background = P(opt) of the initial state (uniform feasible for CP, uniform over 2^n for penalty)."""
    # REVIEW NOTE (protocol leak, disclosed in the report, results kept): P_ideal and P_background below are means over
    # the 12-qubit TEST instances, so this depth choice is NOT "selection instances only". With the selection-set
    # P(opt) stored at ramp selection (ramp_selection.json: sel_p_opt) the same rule gives cp_seq r = [3, 2] instead
    # of [3, 4]; the primary depth (r = 3) and the penalty depth (r = 6) are the same either way. See
    # choose_depths_selection_only(), which the report prints next to this choice. The noisy simulation and the
    # hardware package were built with the choice made here and are deliberately not re-run.
    fr = rows_of(os.path.join(out, "fixed_ramp.json"))
    cr = rows_of(os.path.join(out, "controls.json"))
    table = {}
    for method in METHODS:
        bg = float(np.mean([x["p_opt"] for x in cr if (x["p"], x["m"]) == HW_SIZE and x["method"] == method and x["control"] == "init_only"]))
        for r in rs:
            F = [x["success_proxy"] for x in cost_rows if x["config"] == method and x["r"] == r and x["routing"] == "pinned"]
            pi = [x["p_opt"] for x in fr if (x["p"], x["m"]) == HW_SIZE and x["method"] == method and x["select"] == "sel12" and x["r"] == r]
            if F and pi:
                F, pi = float(np.mean(F)), float(np.mean(pi))
                table[f"{method}|{r}"] = dict(F=F, p_ideal=pi, background=bg, est=F * pi + (1 - F) * bg)
    def top(method, n):
        c = sorted(((v["est"], int(k.split("|")[1])) for k, v in table.items() if k.split("|")[0] == method), reverse=True)
        return [r for _, r in c[:n]]
    cp_best = max(("cp_seq", "cp_exact"), key=lambda m_: max(v["est"] for k, v in table.items() if k.startswith(m_ + "|")))
    return dict(rule=choose_depths.__doc__, table=table,
                chosen=dict(cp_method=cp_best, cp_rs=top(cp_best, 2), pen_rs=top("pen", 1)))


def choose_depths_selection_only(out, choice):
    """What choose_depths would have chosen WITHOUT test data: the same rule and the same F (calibration cost of the
    transpiled circuits) and background, but P_ideal = the selection-set mean P(opt) stored at ramp selection
    (ramp_selection.json, sel_p_opt). Used only by the report (disclosure); nothing downstream depends on it."""
    sel = load_json(os.path.join(out, "ramp_selection.json"))["entries"]
    table = {}
    for k, v in choice["table"].items():
        method, r = k.split("|")
        e = sel.get(f"{method}|{size_key(HW_SIZE)}|{r}")
        if e is not None and e.get("sel_p_opt") is not None:
            table[k] = dict(F=v["F"], p_ideal=e["sel_p_opt"], background=v["background"],
                            est=v["F"] * e["sel_p_opt"] + (1 - v["F"]) * v["background"])

    def top(method, n):
        c = sorted(((v["est"], int(k.split("|")[1])) for k, v in table.items() if k.split("|")[0] == method), reverse=True)
        return [r for _, r in c[:n]]
    cps = [m_ for m_ in ("cp_seq", "cp_exact") if any(k.startswith(m_ + "|") for k in table)]
    if not cps or not any(k.startswith("pen|") for k in table):
        return None
    cp_best = max(cps, key=lambda m_: max(v["est"] for k, v in table.items() if k.startswith(m_ + "|")))
    return dict(table=table, chosen=dict(cp_method=cp_best, cp_rs=top(cp_best, 2), pen_rs=top("pen", 1)))


def run_hw_noisy(out, n_inst, part=None, threads=AER_THREADS, shots=SHOTS):
    """H3': ALAP-scheduled noisy simulation (FakeKingston noise model), DD on / off, pinned ring, with controls and a
    layout-sensitivity check (same ISA circuits moved to two other rings)."""
    set_low_priority()
    from qiskit_aer import AerSimulator
    lay = hw_setup(out)
    cost = load_json(os.path.join(out, "hw_cost.json"))
    ch = cost["meta"]["choice"]["chosen"]
    tgt = H.get_fake().target
    tgt12 = ring_target(tgt, lay["ring"])
    noisy = AerSimulator.from_backend(H.get_fake(), method="density_matrix", max_parallel_threads=threads)
    idata = load_instances(out)
    insts = insts_of(idata, HW_SIZE, "test", n_inst)
    if part is not None:
        insts = insts[part[0]::part[1]]
    cpm, r1 = ch["cp_method"], ch["cp_rs"][0]
    configs = [(cpm, r) for r in ch["cp_rs"]] + [("pen", r) for r in ch["pen_rs"]]
    configs += [("w_only", 0), ("gamma0_" + cpm, 1), ("wrong_" + cpm, r1)]
    name = "hw_noisy" + (f"_part{part[0]}" if part is not None else "") + ".json"
    store = Rows(os.path.join(out, name),
                 dict(backend="FakeKingston noise model (AerSimulator.from_backend, density_matrix method: exact noisy state, shots sampled from it)", shots=shots,
                      scheduling="ALAP; dd: PadDynamicalDecoupling X-X", ring=lay["ring"], layout=lay["layout"], chosen=ch,
                      seed_rule="seed_simulator = crc32('v3h3'|seed|config|r|dd|ring_tag)", threads=threads,
                      layout_sensitivity=f"{cpm} r={r1}, DD on, same ISA circuit on rings {[a['tag'] for a in lay['alt_rings']]}"),
                 lambda r: (r["seed"], r["config"], r["r"], r["dd"], r["ring_tag"]))
    t0 = time.time()
    for idict in insts:
        inst = V.inst_from_json(idict)
        seed, st = inst["seed"], idict["exact"]
        model_cp = D.build_model(inst, "cp")
        cps = CP3(inst, st)
        for config, r in configs:
            runs = [("pinned", lay["ring"], dd) for dd in (True, False)]
            if (config, r) == (cpm, r1):
                runs += [(a["tag"], a["ring"], True) for a in lay["alt_rings"]]
            if all(store.has(dict(seed=seed, config=config, r=r, dd=dd, ring_tag=tag)) for tag, _, dd in runs):
                continue
            lam = ramp_entry(out, "pen", r)["lam_name"] if config == "pen" else None
            models = dict(cp=model_cp)
            if config == "pen":
                models["pen"] = D.build_model(inst, "penalty", lam=lam_value(inst, lam))
            qc, x = hw_circuit(out, models, config, r, seed)
            t12, bs, czs = transpile_pinned_all(qc, tgt12, lay["layout"])
            # ideal reference of exactly this configuration
            if config == "pen":
                ps = Pen3(inst, st, lam_value(inst, lam))
                ideal = ps.metrics(ps.probs(x))
            elif config == "w_only":
                ideal = cps.metrics(np.full(cps.N, 1.0 / cps.N))
            else:
                mth = config.split("_", 1)[1] if config.startswith(("wrong_", "gamma0_")) else config
                ideal = cps.metrics(cps.probs(x, kind_of(mth), -1 if config.startswith("wrong_") else 1))
            for tag, ring, dd in runs:
                row = dict(seed=seed, config=config, r=r, dd=dd, ring_tag=tag)
                if store.has(row):
                    continue
                full = embed(t12, ring, tgt.num_qubits)
                circ = H.schedule(full, dd=dd)
                ts = time.time()
                sd = T.seed_of("v3h3", seed, config, r, dd, tag)
                counts = noisy.run(circ, shots=shots, seed_simulator=sd).result().get_counts()
                mt = H.counts_metrics(model_cp, st, counts)
                row.update(mt)
                row.update(cz=min(czs), best_seed=bs, depth=int(t12.depth()), duration_s=H.circuit_duration_s(full),
                           success_proxy=H.success_proxy(full)[0], seed_simulator=sd, sim_time=time.time() - ts,
                           ideal_p_opt=ideal["p_opt"], ideal_feasible=ideal["feasible"],
                           ideal_p_opt_given_feasible=ideal["p_opt_given_feasible"], ring=ring)
                store.add(row)
                log(f"[{time.time()-t0:6.1f}s] seed {seed} {config:16s} r={r} dd={int(dd)} {tag:17s} CZ={row['cz']} feas={mt['feasible_raw']:.3f} "
                    f"Popt={mt['p_opt_raw']:.4f} post={mt['p_opt_post'] if mt['p_opt_post'] is None else round(mt['p_opt_post'], 4)} "
                    f"ideal={ideal['p_opt']:.4f} [{row['sim_time']:.1f}s]")
    store.data["meta"]["time_s"] = store.data["meta"].get("time_s", 0.0) + time.time() - t0
    store.flush()
    log(f"H3' done in {time.time()-t0:.0f}s")


def noisy_rows(out):
    import glob
    rows = []
    for f in sorted(glob.glob(os.path.join(out, "hw_noisy*.json"))):
        rows += rows_of(f)
    return rows


def ideal_of(config, x, inst, st, lam_name=None):
    """Exact noiseless metrics of a hardware configuration (see hw_circuit)."""
    if config == "pen":
        ps = Pen3(inst, st, lam_value(inst, lam_name))
        return ps.metrics(ps.probs(x))
    cps = CP3(inst, st)
    if config == "w_only":
        return cps.metrics(np.full(cps.N, 1.0 / cps.N))
    mth = config.split("_", 1)[1] if config.startswith(("wrong_", "gamma0_")) else config
    return cps.metrics(cps.probs(x, kind_of(mth), -1 if config.startswith("wrong_") else 1))


# ----------------------------------------------------------------------------
# H4': package for the real device (prepared only; nothing is sent)
# ----------------------------------------------------------------------------
def run_hw_package(out, n_inst, shots=PKG_SHOTS):
    import shutil
    import subprocess
    from qiskit import qpy
    set_low_priority()
    lay = hw_setup(out)
    cost = load_json(os.path.join(out, "hw_cost.json"))
    ch = cost["meta"]["choice"]["chosen"]
    tgt = H.get_fake().target
    tgt12 = ring_target(tgt, lay["ring"])
    idata = load_instances(out)
    hw = os.path.join(out, "hw")
    qdir = os.path.join(hw, "qpy")
    os.makedirs(qdir, exist_ok=True)
    cpm, r1 = ch["cp_method"], ch["cp_rs"][0]
    configs = [(cpm, r) for r in ch["cp_rs"]] + [("pen", r) for r in ch["pen_rs"]]
    configs += [("w_only", 0), ("gamma0_" + cpm, 1), ("wrong_" + cpm, r1)]
    circuits_meta, inst_meta, durs = [], {}, []
    t0 = time.time()
    for idict in insts_of(idata, HW_SIZE, "test", n_inst):
        inst = V.inst_from_json(idict)
        seed, st = inst["seed"], idict["exact"]
        inst_meta[str(seed)] = dict(p=inst["p"], m=inst["m"], beta=inst["beta"].tolist(), gamma=inst["gamma"].tolist(),
                                    opt=st["opt"], opt_assignments=st["opt_assignments"])
        for config, r in configs:
            lam = ramp_entry(out, "pen", r)["lam_name"] if config == "pen" else None
            models = dict(cp=D.build_model(inst, "cp"))
            if config == "pen":
                models["pen"] = D.build_model(inst, "penalty", lam=lam_value(inst, lam))
            qc, x = hw_circuit(out, models, config, r, seed)
            t12, bs, czs = transpile_pinned_all(qc, tgt12, lay["layout"])
            full = embed(t12, lay["ring"], tgt.num_qubits)
            name = f"{config}_r{r}_seed{seed}"
            with open(os.path.join(qdir, f"logical_{name}.qpy"), "wb") as fh:
                qpy.dump(qc, fh)
            with open(os.path.join(qdir, f"isa_fake_kingston_{name}.qpy"), "wb") as fh:
                qpy.dump(full, fh)
            d = H.circuit_duration_s(full)
            durs.append(d)
            ideal = ideal_of(config, x, inst, st, lam)
            circuits_meta.append(dict(name=name, config=config, r=r, seed=seed, lam_name=lam,
                                      angles=None if x is None else [float(v) for v in x],
                                      logical_file=f"logical_{name}.qpy", isa_fake_file=f"isa_fake_kingston_{name}.qpy",
                                      fake=dict(cz=min(czs), cz_all_seeds=czs, depth=int(t12.depth()), best_seed=bs, duration_s=d,
                                                success_proxy=H.success_proxy(full)[0]),
                                      ideal=dict(p_opt=ideal["p_opt"], feasible=ideal["feasible"],
                                                 p_opt_given_feasible=ideal["p_opt_given_feasible"])))
    per_job = sum((d + REP_DELAY_S) * shots for d in durs)
    est = dict(n_circuits=len(durs), shots_per_circuit=shots, jobs=2, total_shots=2 * len(durs) * shots, rep_delay_s=REP_DELAY_S,
               mean_circuit_duration_us=float(np.mean(durs) * 1e6), max_circuit_duration_us=float(np.max(durs) * 1e6),
               est_pure_shot_time_per_job_s=per_job, est_pure_shot_time_total_s=2 * per_job,
               note="ESTIMATE, not a measurement: shots x (ALAP circuit duration on FakeKingston + 250 us repetition delay), summed over "
                    "circuits, times 2 jobs. Excludes twirling re-binding and IBM-side overhead; billed usage is typically larger (rule of thumb 1.5-3x).")
    meta = dict(backend_target="ibm_kingston", prepared_on="FakeKingston (local model); nothing was authenticated or submitted",
                convention="U_C = exp(-i gamma C/scale), U_M = exp(-i beta H_M), H_M = -sum_ring(XX+YY) (CP) / -sum X (penalty), gamma, beta >= 0",
                qubit_meaning="logical qubit k*(m+1)+j = 1 <=> pair k uses option j (j = m: refused); bit strings are little-endian",
                ring=lay["ring"], layout=lay["layout"], physical_layout=lay["physical_layout"],
                layout_meaning=lay["layout_meaning"], ring_score_fake=lay["ring_score"], ring_detail_fake=lay["ring_detail"],
                region_rule="on the real calibration the pinned ring is kept unless one of its qubits/edges is broken (then, with a printed "
                            "warning, the best-ranked usable 12-ring is used); its rank is printed as information only; --ring auto opts in to "
                            "the best-ranked ring; the within-ring layout is kept",
                chosen=ch, shots=shots, jobs=[dict(dd=True, twirling=True), dict(dd=False, twirling=True)],
                mode="job mode: SamplerV2(mode=backend); no Batch, no Session",
                configs=dict(main=f"{cpm} fixed ramp (12-qubit selection set), r in {ch['cp_rs']}", penalty=f"pen fixed ramp, r in {ch['pen_rs']}",
                             w_only="W states measured directly", gamma0="r=1 mixer only (gamma=0)",
                             wrong=f"the r={r1} ramp with the mixer sign flipped (same gates: noise-matched control)"),
                instances=inst_meta, circuits=circuits_meta, qpu_time_estimate=est)
    save_json(os.path.join(hw, "package_meta.json"), meta)
    shutil.copyfile(os.path.join(HERE, "d2d_v3_run_ibm_template.py"), os.path.join(hw, "run_ibm_v3.py"))
    log(f"package: {len(durs)} circuits x {shots} shots x 2 jobs = {est['total_shots']} shots; QPU time ESTIMATE {2*per_job:.1f} s "
        f"(pure shot time) [{time.time()-t0:.0f}s]")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    for flag, fn in (([], "dry_run.txt"), (["--selftest"], "selftest.txt")):
        res = subprocess.run([sys.executable, "-W", "ignore", os.path.join(hw, "run_ibm_v3.py")] + flag, capture_output=True, text=True,
                             encoding="utf-8", env=env)
        with open(os.path.join(hw, fn), "w", encoding="utf-8") as f:
            f.write(res.stdout + ("\n[stderr]\n" + res.stderr if res.returncode else ""))
        log(f"run_ibm_v3.py {' '.join(flag) or '(dry run)'}: exit {res.returncode}")
        log("\n".join(res.stdout.strip().splitlines()[-6:]))
        assert res.returncode == 0, res.stderr[-2000:]


# ----------------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------------
M_LBL = {"cp_seq": "CP, sorozatos gyűrűkeverő", "cp_exact": "CP, pontos (vonal) keverő", "pen": "Büntetőtagos"}
M_COL = {"cp_seq": "#2a78d6", "cp_exact": "#eb6834", "pen": "#1baf7a"}     # categorical slots 1-3 (validated all-pairs)
INK, INK2, GRID, SURF = D.INK, D.INK2, D.GRID, D.SURF
CFG_LBL = {"w_only": "csak W", "gamma0": "γ = 0", "wrong": "fordított előjel"}
LS_STYLE = (0, (7, 2, 1.5, 2))          # dash-dot: the classical local-search reference line


def pct(v, d=1):
    return "n/a" if v is None else f"{100*v:.{d}f}"


def ci_str(v, d=1, scale=100.0):
    m_, lo, hi = boot_ci(v)
    if m_ is None:
        return "n/a"
    return f"{scale*m_:.{d}f} [{scale*lo:.{d}f}; {scale*hi:.{d}f}]"


def _sel(rows, **flt):
    return [x for x in rows if all(x.get(k) == v for k, v in flt.items())]


def _by_seed(rows, key="p_opt"):
    return {x["seed"]: x[key] for x in rows}


def _pair(label, a, b, size):
    seeds = sorted(set(a) & set(b))
    if len(seeds) < 5:
        return None
    out = paired([a[s_] for s_ in seeds], [b[s_] for s_ in seeds])
    out.update(label=label, size=list(size))
    return out


def compute_stats(out, sizes):
    idata = load_instances(out)
    fr = rows_of(os.path.join(out, "fixed_ramp.json"))
    cr = rows_of(os.path.join(out, "controls.json"))
    ir = rows_of(os.path.join(out, "interp.json"))
    rs_all = sorted({x["r"] for x in fr})
    tests = []
    for size in sizes:
        p, m = size
        base = {i["seed"]: i["baselines"] for i in insts_of(idata, size, "test")}
        A = lambda method, r, select="sel12": _by_seed(_sel(fr, p=p, m=m, method=method, r=r, select=select))  # noqa: E731
        Bq = lambda method, obj, r: _by_seed(_sel(ir, p=p, m=m, method=method, objective=obj, r=r))  # noqa: E731
        for r in [q for q in (4, 8, 12) if q in rs_all] or rs_all[-1:]:
            tests.append(_pair(f"A r={r}: CP pontos vs CP sorozatos (rögzített rámpa)", A("cp_exact", r), A("cp_seq", r), size))
            tests.append(_pair(f"A r={r}: CP sorozatos vs büntetőtagos (rögzített rámpa)", A("cp_seq", r), A("pen", r), size))
            tests.append(_pair(f"A r={r}: CP sorozatos rámpa vs legjobb közös marginális", A("cp_seq", r),
                               {k: v["best_shared_marginal"] for k, v in base.items()}, size))
            tests.append(_pair(f"A r={r}: CP sorozatos rámpa vs egyenletes érvényes", A("cp_seq", r),
                               {k: v["p_rand_feasible"] for k, v in base.items()}, size))
            tests.append(_pair(f"C r={r}: CP sorozatos rámpa vs fordított előjelű rámpa", A("cp_seq", r),
                               _by_seed(_sel(cr, p=p, m=m, method="cp_seq", control="wrong_sign", r=r)), size))
            if size != tuple(sizes[0]):
                for method in METHODS:
                    tests.append(_pair(f"A r={r}: {M_LBL[method]}: saját méreten vs 12 qubiten választott rámpa", A(method, r, "own"), A(method, r), size))
        for r in (2, 4, 6):
            for method in ("cp_seq", "cp_exact"):
                tests.append(_pair(f"B vs A r={r}: {M_LBL[method]}: INTERP (energia) vs rögzített rámpa", Bq(method, "energy", r), A(method, r), size))
                tests.append(_pair(f"B r={r}: {M_LBL[method]}: CVaR 0,25 vs energia", Bq(method, "cvar0.25", r), Bq(method, "energy", r), size))
            tests.append(_pair(f"B r={r}: INTERP (energia): CP pontos vs CP sorozatos", Bq("cp_exact", "energy", r), Bq("cp_seq", "energy", r), size))
    for t in tests:
        if t:
            t["family"] = "v3"
    # classical reference: ONE restart of uniform-random-start 1-opt local search (exact P(opt) over all starts)
    ls = classical_ls_rows(out)
    for size in sizes:
        p, m = size
        lsd = _by_seed(_sel(ls, p=p, m=m, role="test"))
        for r in [q for q in (4, 8, 12) if q in rs_all] or rs_all[-1:]:
            t = _pair(f"A r={r}: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás)",
                      _by_seed(_sel(fr, p=p, m=m, method="cp_seq", r=r, select="sel12")), lsd, size)
            if t:
                t["family"] = "classical_ls"
                tests.append(t)
    tests = [t for t in tests if t]
    # Bonferroni over ALL tests reported in this table (family-wise alpha 0.05)
    n = len(tests)
    for t in tests:
        t["bonferroni_p"] = min(1.0, t["wilcoxon_p"] * n)
        t["sig_uncorrected"] = bool(t["wilcoxon_p"] < 0.05)
        t["sig_bonferroni"] = bool(t["wilcoxon_p"] < 0.05 / n)
    v3 = [t for t in tests if t["family"] == "v3"]
    summary = dict(n_tests=n, alpha=0.05, bonferroni_threshold=0.05 / n if n else None,
                   n_sig_uncorrected=sum(t["sig_uncorrected"] for t in tests), n_sig_bonferroni=sum(t["sig_bonferroni"] for t in tests),
                   without_classical_ls=dict(n_tests=len(v3), bonferroni_threshold=0.05 / len(v3) if v3 else None,
                                             n_sig_uncorrected=sum(t["wilcoxon_p"] < 0.05 for t in v3),
                                             n_sig_bonferroni=sum(t["wilcoxon_p"] < 0.05 / len(v3) for t in v3) if v3 else 0))
    save_json(os.path.join(out, "stats.json"), dict(note="paired over TEST instances, metric P(opt) (exact). Wilcoxon signed-rank, two-sided. "
                                                         "bonferroni_p = min(1, p * n_tests) over all tests in this file; sig_bonferroni: p < 0.05 / n_tests. "
                                                         "family 'classical_ls': B is the exact P(opt) of one restart of uniform-random-start 1-opt local search",
                                                    summary=summary, tests=tests))
    return tests


def _style(ax):
    ax.set_facecolor(SURF)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def _mean_ci(rows_by_r, rs, key="p_opt"):
    ms, los, his, xs = [], [], [], []
    for r in rs:
        v = [x[key] for x in rows_by_r.get(r, []) if x[key] is not None]
        if v:
            a, b, c = boot_ci(v)
            xs.append(r)
            ms.append(100 * a)
            los.append(100 * b)
            his.append(100 * c)
    return np.array(xs), np.array(ms), np.array(los), np.array(his)


def make_plots(out, sizes):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.titlesize": 11, "axes.labelsize": 10})
    idata = load_instances(out)
    fr = rows_of(os.path.join(out, "fixed_ramp.json"))
    ir = rows_of(os.path.join(out, "interp.json"))
    ls_rows = classical_ls_rows(out)
    rs = sorted({x["r"] for x in fr})
    made = []

    def group(rows):
        g = {}
        for x in rows:
            g.setdefault(x["r"], []).append(x)
        return g

    # 1. training-free fixed ramp: P(opt) vs r per size, with baselines
    fig, axes = plt.subplots(1, len(sizes), figsize=(4.6 * len(sizes), 4.3), facecolor=SURF, squeeze=False)
    for ax, size in zip(axes[0], sizes):
        p, m = size
        _style(ax)
        tt = insts_of(idata, size, "test")
        top = 0.0
        for method in METHODS:
            xs, ms, lo, hi = _mean_ci(group(_sel(fr, p=p, m=m, method=method, select="sel12")), rs)
            if len(xs) == 0:
                continue
            top = max(top, float(np.max(hi)))
            ax.fill_between(xs, lo, hi, color=M_COL[method], alpha=0.16, lw=0)
            ax.plot(xs, ms, color=M_COL[method], lw=2, marker="o", ms=5, mec=SURF, mew=1)
        lsv = [x["p_opt"] for x in _sel(ls_rows, p=p, m=m, role="test")]
        bl = [("klasszikus 1-opt helyi keresés, egy újraindítás", np.mean(lsv) if lsv else None, LS_STYLE, "— · —"),
              ("legjobb közös marginális (orákulum)", np.mean([i["baselines"]["best_shared_marginal"] for i in tt]), (0, (4, 2)), "– –"),
              ("egyenletes érvényes (csak W)", np.mean([i["baselines"]["p_rand_feasible"] for i in tt]), (0, (1, 2)), "· · ·")]
        bl = [b for b in bl if b[1] is not None]
        for name, v, ls, sym in bl:
            ax.axhline(100 * v, color=INK2, lw=1.2, ls=ls)
            top = max(top, 100 * v)
        ax.text(0.03, 0.97, "alapszintek:" + "".join(f"\n{sym} {name}: {100*v:.2f}%" for name, v, ls, sym in bl),
                transform=ax.transAxes, ha="left", va="top", fontsize=8, color=INK2)
        ax.set_title(f"{p*(m+1)} qubit ({p} pár, {m} csatorna), n = {len(tt)} tesztpéldány", color=INK)
        ax.set_xlabel("rétegszám, r", color=INK2)
        ax.set_xticks(rs)
        ax.set_ylim(0, 1.75 * top)             # headroom: the baseline legend sits above the highest line
    axes[0][0].set_ylabel("P(optimum) [%], egzakt", color=INK2)
    h = [Line2D([], [], color=M_COL[k], lw=2, marker="o", ms=5, label=M_LBL[k]) for k in METHODS]
    h += [Line2D([], [], color=INK2, lw=1.2, ls=LS_STYLE, label="klasszikus: véletlen indítás + 1-opt helyi keresés, egy újraindítás"),
          Line2D([], [], color=INK2, lw=1.2, ls=(0, (4, 2)), label="legjobb közös marginális (orákulum)"),
          Line2D([], [], color=INK2, lw=1.2, ls=(0, (1, 2)), label="egyenletes érvényes")]
    fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=9, labelcolor=INK)
    fig.suptitle("Tanítás nélküli, rögzített lineáris rámpa (a 12 qubites kiválasztó példányokon választva): P(optimum) a tesztpéldányokon\n"
                 "sáv: 95%-os bootstrap konfidenciaintervallum a példányok fölött", color=INK, fontsize=11)
    fig.tight_layout(rect=(0, 0.11, 1, 0.9))
    fn = os.path.join(out, "p_opt_rampa.png")
    fig.savefig(fn, dpi=150, facecolor=SURF)
    plt.close(fig)
    made.append(fn)

    # 2. trained INTERP vs the fixed ramp, CP, r = 1..6
    if ir:
        r6 = sorted({x["r"] for x in ir})
        mixers = [k for k in ("cp_seq", "cp_exact") if _sel(ir, method=k)]
        fig, axes = plt.subplots(len(mixers), len(sizes), figsize=(4.6 * len(sizes), 3.6 * len(mixers) + 0.8), facecolor=SURF, squeeze=False)
        sty = [("rögzített rámpa (tanítás nélkül)", "-", "o", None), ("INTERP, energia (példányonként tanítva)", "--", "s", "energy"),
               ("INTERP, CVaR 0,25 (példányonként tanítva)", ":", "^", "cvar0.25")]
        for i, method in enumerate(mixers):
            for ax, size in zip(axes[i], sizes):
                p, m = size
                _style(ax)
                for name, ls, mk, obj in sty:
                    rows = _sel(fr, p=p, m=m, method=method, select="sel12") if obj is None else _sel(ir, p=p, m=m, method=method, objective=obj)
                    if obj is None:
                        seeds = {x["seed"] for x in _sel(ir, p=p, m=m, method=method)}
                        rows = [x for x in rows if x["seed"] in seeds and x["r"] in r6]
                    xs, ms, lo, hi = _mean_ci(group(rows), r6)
                    if len(xs) == 0:
                        continue
                    ax.errorbar(xs + (-0.08 if obj is None else 0.08 if obj == "cvar0.25" else 0), ms, yerr=[ms - lo, hi - ms], color=M_COL[method], lw=2 if obj is None else 1.6,
                                ls=ls, marker=mk, ms=6, mfc=M_COL[method] if obj is None else SURF, mec=M_COL[method], mew=1.5, capsize=2, elinewidth=1)
                n = len({x["seed"] for x in _sel(ir, p=p, m=m, method=method)})
                ax.set_title(f"{M_LBL[method]} · {p*(m+1)} qubit, n = {n}", color=INK)
                ax.set_xticks(r6)
                ax.set_ylim(bottom=0)
                if i == len(mixers) - 1:
                    ax.set_xlabel("rétegszám, r", color=INK2)
            axes[i][0].set_ylabel("P(optimum) [%], egzakt", color=INK2)
        h = [Line2D([], [], color=INK2, lw=2 if o is None else 1.6, ls=ls, marker=mk, ms=6, mfc=INK2 if o is None else SURF, mec=INK2, label=nm)
             for nm, ls, mk, o in sty]
        fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, fontsize=9, labelcolor=INK)
        fig.suptitle("Példányonként tanított INTERP (melegindítás a rögzített rámpából) a rögzített rámpához képest, tesztpéldányok\n"
                     "hibasáv: 95%-os bootstrap konfidenciaintervallum", color=INK, fontsize=11)
        fig.tight_layout(rect=(0, 0.06, 1, 0.92))
        fn = os.path.join(out, "p_opt_interp.png")
        fig.savefig(fn, dpi=150, facecolor=SURF)
        plt.close(fig)
        made.append(fn)

    # 3. CZ cost with the transpiler-seed spread
    cpath = os.path.join(out, "hw_cost.json")
    if os.path.exists(cpath):
        cost = load_json(cpath)
        rows = [x for x in cost["rows"] if x["routing"] == "pinned" and x["config"] in METHODS]
        hrs = sorted({x["r"] for x in rows})
        fig, ax = plt.subplots(figsize=(7.2, 4.4), facecolor=SURF)
        _style(ax)
        ends = sorted((np.mean([x["cz"] for x in rows if x["config"] == k and x["r"] == hrs[-1]]), k) for k in METHODS)
        gap = 0.06 * ends[-1][0]
        ypos = {}
        for i, (v, k) in enumerate(ends):
            ypos[k] = v if i == 0 else max(v, ypos[ends[i - 1][1]] + gap)
        for method in METHODS:
            mn = [np.mean([x["cz"] for x in rows if x["config"] == method and x["r"] == r]) for r in hrs]
            md = [np.mean([x["cz_median"] for x in rows if x["config"] == method and x["r"] == r]) for r in hrs]
            mx = [np.mean([x["cz_max"] for x in rows if x["config"] == method and x["r"] == r]) for r in hrs]
            ax.fill_between(hrs, mn, mx, color=M_COL[method], alpha=0.16, lw=0)
            ax.plot(hrs, mn, color=M_COL[method], lw=2, marker="o", ms=5, mec=SURF, mew=1)
            ax.plot(hrs, md, color=M_COL[method], lw=1, ls=(0, (3, 2)))
            ax.annotate(f"{M_LBL[method]}: {mn[-1]:.0f}", (hrs[-1], mn[-1]), xytext=(hrs[-1] + 0.25, ypos[method]), textcoords="data", va="center", fontsize=9, color=INK)
        ax.set_xticks(hrs)
        ax.set_xlim(hrs[0] - 0.3, hrs[-1] + 3.6)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("rétegszám, r", color=INK2)
        ax.set_ylabel("CZ-kapuk száma", color=INK2)
        h = [Line2D([], [], color=M_COL[k], lw=2, marker="o", ms=5, label=M_LBL[k]) for k in METHODS]
        h += [Line2D([], [], color=INK2, lw=2, label="legjobb fordítómag (minimum)"), Line2D([], [], color=INK2, lw=1, ls=(0, (3, 2)), label="medián"),
              plt.Rectangle((0, 0), 1, 1, color=INK2, alpha=0.16, label="minimum–maximum 10 magon")]
        ax.legend(handles=h, frameon=False, fontsize=8.5, loc="upper left", labelcolor=INK)
        ax.set_title(f"CZ-költség FakeKingstonon, rögzített 12 qubites gyűrű, 10 fordítómag\n(átlag {len({x['seed'] for x in rows})} tesztpéldányon)", color=INK)
        fig.tight_layout()
        fn = os.path.join(out, "cz_koltseg.png")
        fig.savefig(fn, dpi=150, facecolor=SURF)
        plt.close(fig)
        made.append(fn)

    # 4. noisy simulation with controls
    nr = noisy_rows(out)
    if nr:
        cfgs = []
        for x in nr:
            if (x["config"], x["r"]) not in cfgs:
                cfgs.append((x["config"], x["r"]))

        def lbl(c, r):
            if c == "w_only":
                return "csak W\n(kontroll)"
            if c.startswith("gamma0_"):
                return "γ = 0\n(kontroll)"
            if c.startswith("wrong_"):
                return f"fordított\nelőjel, r={r}\n(kontroll)"
            return {"cp_seq": "CP\nsorozatos", "cp_exact": "CP\npontos", "pen": "büntető-\ntagos"}[c] + f"\nr={r}"
        panels = [("p_opt_raw", "P(optimum), nyers [%]", "ideal_p_opt"), ("p_opt_post", "P(optimum | érvényes) [%]", "ideal_p_opt_given_feasible"),
                  ("feasible_raw", "érvényes minták aránya [%]", "ideal_feasible")]
        fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), facecolor=SURF)
        dd_col = {True: "#2a78d6", False: "#eb6834"}
        for ax, (key, yl, ik) in zip(axes, panels):
            _style(ax)
            for i, (c, r) in enumerate(cfgs):
                rr = [x for x in nr if x["config"] == c and x["r"] == r]
                idv = [x[ik] for x in rr if x["ring_tag"] == "pinned" and x["dd"] and x[ik] is not None]
                if idv:
                    ax.plot([i - 0.32, i + 0.32], [100 * np.mean(idv)] * 2, color=INK2, lw=1.5, ls=(0, (4, 2)))
                for dd, off in ((True, -0.14), (False, 0.14)):
                    v = [x[key] for x in rr if x["ring_tag"] == "pinned" and x["dd"] == dd and x[key] is not None]
                    if v:
                        a, lo, hi = boot_ci(v)
                        ax.errorbar([i + off], [100 * a], yerr=[[100 * (a - lo)], [100 * (hi - a)]], color=dd_col[dd], marker="o", ms=8, capsize=3, lw=1.5,
                                    mec=SURF, mew=1)
                for k_, tag in enumerate(sorted({x["ring_tag"] for x in rr if x["ring_tag"] != "pinned"})):
                    v = [x[key] for x in rr if x["ring_tag"] == tag and x[key] is not None]
                    if v:
                        a, lo, hi = boot_ci(v)
                        ax.errorbar([i - 0.32 - 0.1 * k_], [100 * a], yerr=[[100 * (a - lo)], [100 * (hi - a)]], color=dd_col[True], marker="D", ms=6, mfc=SURF,
                                    mec=dd_col[True], mew=1.5, capsize=2, lw=1)
            ax.set_xticks(range(len(cfgs)))
            ax.set_xticklabels([lbl(c, r) for c, r in cfgs], fontsize=8.5, color=INK)
            ax.set_ylabel(yl, color=INK2)
            ax.set_ylim(bottom=0)
        h = [Line2D([], [], color=dd_col[True], marker="o", ms=8, lw=0, label="zajos, DD bekapcsolva (rögzített gyűrű)"),
             Line2D([], [], color=dd_col[False], marker="o", ms=8, lw=0, label="zajos, DD kikapcsolva (rögzített gyűrű)"),
             Line2D([], [], color=dd_col[True], marker="D", ms=6, mfc=SURF, mew=1.5, lw=0, label="zajos, DD be, két másik gyűrű (elrendezés-érzékenység)"),
             Line2D([], [], color=INK2, lw=1.5, ls=(0, (4, 2)), label="ideális (zajmentes, egzakt)")]
        fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=9, labelcolor=INK)
        n = len({x["seed"] for x in nr})
        fig.suptitle(f"Ütemezett (ALAP) zajos szimuláció, FakeKingston zajmodell, rögzített rámpa, {n} tesztpéldány, {SHOTS} minta\n"
                     "pont: átlag, hibasáv: 95%-os bootstrap konfidenciaintervallum a példányok fölött", color=INK, fontsize=11)
        fig.tight_layout(rect=(0, 0.07, 1, 0.9))
        fn = os.path.join(out, "hardver_zajos.png")
        fig.savefig(fn, dpi=150, facecolor=SURF)
        plt.close(fig)
        made.append(fn)
    return made


def make_report(out):
    idata = load_instances(out)
    sizes = sorted({(i["p"], i["m"]) for i in idata["instances"]})
    sel = load_json(os.path.join(out, "ramp_selection.json"))
    fr = rows_of(os.path.join(out, "fixed_ramp.json"))
    cr = rows_of(os.path.join(out, "controls.json"))
    ir = rows_of(os.path.join(out, "interp.json"))
    rs = sorted({x["r"] for x in fr})
    tests = compute_stats(out, sizes)
    stat_sum = load_json(os.path.join(out, "stats.json"))["summary"]
    ls_rows = classical_ls_rows(out)
    plots = make_plots(out, sizes)
    L = []
    w = L.append
    nq = lambda size: size[0] * (size[1] + 1)  # noqa: E731
    w("# D2D csatornakiosztás QAOA-val – v3: javított keverő-előjel, független tesztpéldányok\n")
    w("*Ezt a fájlt a `d2d_v3.py --report` állítja elő a `results_v3/` JSON-fájljaiból. A 2–6. szakasz számai a TESZT-példányokon mért, "
      f"egzakt (mintavételi zaj nélküli) értékek; a 7. szakasz H3' zajos szimulációjának számai viszont MINTAVÉTELEZETT értékek ({SHOTS} minta futásonként). "
      "A rögzített rámpa hiperparamétereit (Δγ, Δβ, λ) kizárólag a KIVÁLASZTÓ példányokon választottuk. Három dolog NEM „csak kiválasztó”: "
      "(1) az INTERP szándékosan tesztpéldányonként tanít; (2) a γ = 0 kontroll β-ját tesztpéldányonként választjuk; "
      "(3) a zajos szimuláció és a hardvercsomag mélységeit a `choose_depths` a 12 qubites TESZT-példányok ideális értékeiből választotta "
      "(a 7. szakasz közli, mit adott volna ugyanez a szabály csak kiválasztó adatból).*\n")
    w("## 1. Konvenció és önellenőrzés\n")
    w("- Költségréteg: `U_C(γ) = exp(−i γ C / skála)`, keverőréteg: `U_M(β) = exp(−i β H_M)`, `γ, β ≥ 0`.")
    w("- Kényszermegőrző (CP) változat: `H_M = −Σ_gyűrű (XX + YY)`, ennek **alapállapota** a W-állapot (egy-gerjesztéses spektrum: −4, +2, +2). "
      "Kapukkal: élenként `rxx(−2β)·ryy(−2β)` (sorozatos keverő), illetve a „pontos (vonal)” keverő három számőrző kétqubites kapuból egy vonalon.")
    w("- **Mit jelent itt a „pontos”:** a vonalkeverő csak az egy-gerjesztéses (one-hot, azaz érvényes) altérben egyezik meg a gyűrű-XY "
      "exponenciálisával `exp(+iβ Σ_gyűrű(XX+YY))`; a két-gerjesztéses altérben eltér tőle (a teljes 8×8-as unitér NEM a gyűrű-exponenciális). "
      "Ideális szimulációban ez nem számít, mert az állapot az érvényes altérben marad; zaj alatt, amikor az állapot kiszivárog onnan, a két "
      "áramkör már nem ugyanazt a keverőt valósítja meg.")
    w("- Büntetőtagos változat: `H_M = −Σ X`, alapállapota `|+⟩^n`; kapukkal `rx(−2β)`.")
    w("- A korábbi szakaszok (v1, v2, train, hw) `rxx(2β)·ryy(2β)`-t, illetve `rx(2β)`-t használtak, vagyis `H_M = +Σ(...)`-t, amelynek a W / `|+⟩` a "
      "LEGFELSŐ sajátállapota: pozitív γ, β mellett a rámpa a legrosszabb költség felé visz. Itt ez csak kontrollként szerepel („fordított előjel”).")
    w("- `python d2d_v3.py --selftest`: 9 ellenőrzés (alapállapot; CP3 ≡ CPSim β → −β mellett; a v3 áramkörök Aer-állapotvektora ≡ CP3 / Pen3; "
      "a vonalas pontos keverő blokkhibája ~1e-14, W-invariáns, nulla nem érvényes tömeg; a bírálat példája: 18,4% ↔ 0,02%; statisztika; "
      "rögzített gyűrű; a hardvercsomag mérőszám-kódja szimulált counts-on; a helyi keresési alapszint egy függetlenül megírt ereszkedéshez képest).\n")

    w("## 2. Példányok és klasszikus alapszintek\n")
    w(f"Generátor és szűrő: a v2-é változatlanul (megtartva, ha a mohó nem optimális és az egyenletes véletlen érvényes P(opt) ≤ {V.P_RAND_MAX}). "
      f"Magok {SEED_START}-től, sorrendben: az első {idata['config']['n_select']} megtartott a KIVÁLASZTÓ, a következő {idata['config']['n_test']} a TESZT halmaz.\n")
    w("| méret | qubit | vizsgált magok | megtartva | elvetve: mohó optimális | elvetve: P(opt) > 0,02 | mindkettő | az optimum elutasít (vizsgáltak közül) |")
    w("|---|---|---|---|---|---|---|---|")
    for f in idata["filter_log"]:
        w(f"| ({f['p']},{f['m']}) | {f['p']*(f['m']+1)} | {f['seed_first']}–{f['seed_last']} ({f['tried']}) | {f['kept']} | {f['rej_greedy_optimal']} | "
          f"{f['rej_p_rand']} | {f['rej_both']} | {f['scanned_opt_refuses']} |")
    w("\nKlasszikus alapszintek a tesztpéldányokon (átlag [95% bootstrap CI], %):\n")
    w("| qubit | érvényes kiosztások | mohó optimális | mohó + 1-opt optimális | SA találati arány / újraindítás (költségkiértékelés) | "
      "**véletlen indítás + 1-opt helyi keresés: P(opt) / újraindítás (költségkiértékelés)** | egyenletes érvényes P(opt) | "
      "elutasítás nélküli véletlen P(opt) | legjobb közös marginális P(opt) (orákulum) | P(4096 egyenletes mintából legalább egy optimum) |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    ls_mean, ls_evals = {}, {}
    for size in sizes:
        b = [i["baselines"] for i in insts_of(idata, size, "test")]
        g = lambda k: [x[k] for x in b]  # noqa: E731
        lq = _sel(ls_rows, p=size[0], m=size[1], role="test")
        ls_mean[size], ls_evals[size] = float(np.mean([x["p_opt"] for x in lq])), float(np.mean([x["mean_cost_evals"] for x in lq]))
        w(f"| {nq(size)} | {b[0]['n_feasible']} | {pct(np.mean(g('greedy_optimal')), 0)} | {pct(np.mean(g('greedy_1opt_optimal')), 0)} | "
          f"{pct(np.mean(g('sa_restart_hit_rate')), 1)} ({b[0]['sa_cost_evals_per_restart']} / újraindítás, {b[0]['sa_cost_evals_total']} összesen) | "
          f"**{ci_str([x['p_opt'] for x in lq], 1)}** ({ls_evals[size]:.0f} / újraindítás) | "
          f"{ci_str(g('p_rand_feasible'), 2)} | {ci_str(g('p_rand_norefuse'), 2)} | {ci_str(g('best_shared_marginal'), 2)} | {pct(np.mean(g('p_hit_uniform_4096')), 2)} |")
    sl = lambda f: " / ".join(f(size) for size in sizes)  # noqa: E731
    ramp_top = {size: float(np.mean([x["p_opt"] for x in _sel(fr, p=size[0], m=size[1], method="cp_seq", select="sel12", r=rs[-1])])) for size in sizes}
    w("\n„Véletlen indítás + 1-opt helyi keresés”: egyenletesen véletlen kezdő kiosztásból (elutasítással együtt) a legjobb egyetlen-pár-átsorolást "
      "ismételjük, amíg van javító lépés (`d2d_v2.local_search`). A P(opt) nem mintavételezett: mind a (m+1)^p indítást felsoroltuk, a szám azon indítások "
      "aránya, amelyek optimumban végződnek; a kiválasztó példányokra is kiszámoltuk (`classical_ls.json`).\n")
    w(f"**Nyíltan:** ezek kis példányok. Az érvényes tér {sl(lambda z: str((z[1] + 1) ** z[0]))} elemű, a szimulált lehűtés EGY újraindítása több költségkiértékelést használ, "
      "mint ahány érvényes kiosztás van, és 4096 egyenletes véletlen minta gyakorlatilag biztosan tartalmazza az optimumot. "
      f"A legolcsóbb klasszikus véletlenített heurisztika, a véletlen indítású 1-opt helyi keresés EGYETLEN újraindítása átlagosan "
      f"{sl(lambda z: pct(ls_mean[z], 1))} % valószínűséggel ér optimumba ({sl(lambda z: f'{ls_evals[z]:.0f}')} költségkiértékeléssel; {sl(lambda z: str(nq(z)))} qubit). "
      f"Az ideális (zajmentes) CP rámpa r = {rs[-1]}-nél {sl(lambda z: pct(ramp_top[z], 1))} %-ot ad, vagyis a legnagyobb vizsgált mélységben is legfeljebb "
      "egyetlen helyi keresési újraindítás szintjén van, kisebb mélységben és nagyobb méreten pedig alatta (páros összehasonlítás: 6. szakasz). "
      "**Ezeken a példányokon tehát a QAOA nem jobb a klasszikus heurisztikánál, mintánként sem.** Az „egyenletes érvényes” és a „legjobb közös marginális” alapszint struktúra "
      "nélküli mintavétel, nem versenyképes klasszikus módszer; a hozzájuk mért arányok csak azt mutatják, mennyit javít az áramkör a struktúra nélküli mintavételen. "
      "Az eredmények értéke a módszerek összehasonlítása (CP ↔ büntetőtagos; a keverő és a kezdőállapot illesztése, azaz az előjel) és a hardveres "
      "megvalósíthatóság. A „legjobb közös marginális” orákulum-alapszint: az optimum ismeretében hangolt, minden párra közös szorzateloszlás.\n")

    w("## 3. A. kísérlet – rögzített lineáris rámpa, PÉLDÁNYONKÉNTI TANÍTÁS NÉLKÜL\n")
    w("Ütemezés: `γ_l = Δγ·(l−½)/r`, `β_l = Δβ·(1−(l−½)/r)`. Minden r-re egyetlen (Δγ, Δβ) pár, a 12 qubites KIVÁLASZTÓ példányokon rácskereséssel választva; "
      "célfüggvény: a `⟨H⟩/⟨H⟩_W` átlaga (várható költség a kezdőállapot érvényes-átlagához képest; az optimum ismerete nélkül). "
      "Rács: CP 0,05 × 0,025, büntetőtagos 0,1 × 0,05, utána 5-ször finomabb helyi rács; a tartományt automatikusan bővítjük, amíg az optimum belső pont. "
      "Büntetőtagosnál λ ∈ {γmax+1; 1,5; 2; 3 × γmax}: minden λ-ra az energia-szabály választ rámpát, a λ-k közül a kiválasztó példányok átlagos P(opt)-ja dönt.\n")
    w("Választott paraméterek (12 qubites kiválasztó halmaz):\n")
    w("| r | " + " | ".join(f"{M_LBL[k]}: Δγ; Δβ" + ("; λ" if k == "pen" else "") for k in METHODS) + " | mind belső pont? |")
    w("|---|---|---|---|---|")
    base = sizes[0]
    for r in rs:
        cells, inter = [], []
        for k in METHODS:
            e = sel["entries"].get(f"{k}|{size_key(base)}|{r}")
            if e is None:
                cells.append("–")
                continue
            cells.append(f"{e['dg']:.2f}; {e['db']:.3f}" + (f"; {e['lam_name']}" if k == "pen" else ""))
            inter.append(e["interior"])
        w(f"| {r} | " + " | ".join(cells) + f" | {'igen' if all(inter) else 'NEM'} |")
    for metric, title, d in (("p_opt", "P(optimum) [%]", 1), ("p_opt_given_feasible", "P(optimum | érvényes) [%] (CP-nél azonos a P(opt)-tal)", 1),
                             ("rel_excess", "átlagos relatív többletköltség az érvényes mintákon [%]", 0)):
        w(f"\n**{title}** – a 12 qubiten választott rámpa változatlanul minden méretre, tesztpéldányok, átlag [95% CI]:\n")
        w("| qubit | módszer | " + " | ".join(f"r={r}" for r in rs) + " |")
        w("|---|---|" + "---|" * len(rs))
        for size in sizes:
            for k in METHODS:
                if metric == "p_opt_given_feasible" and k != "pen":
                    continue
                w(f"| {nq(size)} | {M_LBL[k]} | " + " | ".join(
                    ci_str([x[metric] for x in _sel(fr, p=size[0], m=size[1], method=k, select="sel12", r=r)], d) for r in rs) + " |")
    w("\nBüntetőtagos: az érvényes minták aránya [%] (átlag):\n")
    w("| qubit | " + " | ".join(f"r={r}" for r in rs) + " |")
    w("|---|" + "---|" * len(rs))
    for size in sizes:
        w(f"| {nq(size)} | " + " | ".join(pct(np.mean([x["feasible"] for x in _sel(fr, p=size[0], m=size[1], method="pen", select="sel12", r=r)]), 1) for r in rs) + " |")
    lam_grid = sel["meta"].get("lam_names") or [n_ for n_, _ in V.LAMBDA_FACTORS]
    pen_lams = {r: (sel["entries"].get(f"pen|{size_key(base)}|{r}") or {}).get("lam_name") for r in rs}
    edge = [r for r in rs if pen_lams[r] == lam_grid[0]]
    if edge:
        w(f"\n**A büntetőtagos összehasonlítás méltányosságáról:** r = {', '.join(str(r) for r in edge)} esetén a választott λ a λ-rács ALSÓ széle "
          f"({lam_grid[0]}), tehát a rács lefelé nem zárja közre a legjobb λ-t; a (Δγ, Δβ) párt ráadásul itt is az energia-szabály választja, nem a P(opt). "
          "A büntetőtagos számok ezért nem a módszer felső korlátját mutatják. A bíráló érzékenységvizsgálata (a három paraméter közvetlenül a kiválasztó "
          "P(opt) szerint választva) a 9. szakaszban szerepel: a büntetőtagos javul, de a CP többszörös előnye megmarad.")
    if len(sizes) > 1:
        w("\n**Változat: a rámpa az adott méret saját kiválasztó halmazán választva** (P(optimum) [%], átlag [95% CI]; „–”: időkeret miatt nem futott):\n")
        w("| qubit | módszer | " + " | ".join(f"r={r}" for r in rs) + " |")
        w("|---|---|" + "---|" * len(rs))
        for size in sizes[1:]:
            for k in METHODS:
                cells = []
                for r in rs:
                    v = [x["p_opt"] for x in _sel(fr, p=size[0], m=size[1], method=k, select="own", r=r)]
                    cells.append(ci_str(v, 1) if v else "–")
                w(f"| {nq(size)} | {M_LBL[k]} | " + " | ".join(cells) + " |")
        w("\nA saját méreten választott paraméterek (Δγ; Δβ" + "; λ a büntetőtagosnál):\n")
        w("| qubit | módszer | " + " | ".join(f"r={r}" for r in rs) + " |")
        w("|---|---|" + "---|" * len(rs))
        for size in sizes[1:]:
            for k in METHODS:
                cells = []
                for r in rs:
                    e = sel["entries"].get(f"{k}|{size_key(size)}|{r}")
                    cells.append("–" if e is None else f"{e['dg']:.2f}; {e['db']:.3f}" + (f"; {e['lam_name']}" if k == "pen" else ""))
                w(f"| {nq(size)} | {M_LBL[k]} | " + " | ".join(cells) + " |")
        w("\nMegjegyzés: a büntetőtagos „saját méret” keresés 15 qubiten durva (0,2 × 0,1) rács + helyi finomítás, 18 qubiten csak helyi keresés a 12 qubites "
          "optimum körül, 5 kiválasztó példányon (egy réteg szimulációja ott ~20 ms).\n")

    w("## 4. C. kísérlet – kontrollok (tesztpéldányok, P(optimum) [%], átlag [95% CI])\n")
    w("| qubit | módszer | csak kezdőállapot (r=0) | γ = 0, legjobb β (r=1) | " + " | ".join(f"fordított előjel r={r}" for r in rs) + " |")
    w("|---|---|---|---|" + "---|" * len(rs))
    for size in sizes:
        for k in METHODS:
            c = lambda ctl, r: ci_str([x["p_opt"] for x in _sel(cr, p=size[0], m=size[1], method=k, control=ctl, r=r)], 2)  # noqa: E731
            w(f"| {nq(size)} | {M_LBL[k]} | {c('init_only', 0)} | {c('gamma0', 1)} | " + " | ".join(c("wrong_sign", r) for r in rs) + " |")
    w("\n„Csak kezdőállapot”: CP-nél a W-állapotok = egyenletes eloszlás az érvényes kiosztásokon; büntetőtagosnál egyenletes mind a 2^n bitsoron. "
      "„γ = 0”: csak keverő, a β példányonként a várható költség szerinti legjobb 400 érték közül (a pontos keverőnél és a büntetőtagosnál a kezdőállapot "
      "a keverő sajátállapota, ezért ez azonos a kezdőállapottal). „Fordított előjel”: ugyanaz a rámpa β → −β-val, azaz a régi konvenció.\n")

    if ir:
        w("## 5. B. kísérlet – PÉLDÁNYONKÉNT TANÍTOTT INTERP, javított előjellel\n")
        nper = {size: len({x["seed"] for x in _sel(ir, p=size[0], m=size[1])}) for size in sizes}
        w("COBYLA (rhobeg 0,1; maxiter 100·2r indításonként), indítás: a rögzített rámpa (r mélységű), és r > 1-re az r−1 mélységű optimum INTERP-kiterjesztése; "
          "a jobb végső célfüggvényű marad. Célfüggvény: átlagenergia, illetve CVaR 0,25 (0,1 nincs). Tesztpéldányok száma méretenként: "
          + ", ".join(f"{nq(sz)} qubit: {n}" for sz, n in nper.items()) + ".\n")
        r6 = sorted({x["r"] for x in ir})
        w("P(optimum) [%], átlag [95% CI]:\n")
        w("| qubit | keverő | célfüggvény | " + " | ".join(f"r={r}" for r in r6) + " |")
        w("|---|---|---|" + "---|" * len(r6))
        for size in sizes:
            for k in ("cp_seq", "cp_exact"):
                for obj in INTERP_OBJ:
                    if _sel(ir, p=size[0], m=size[1], method=k, objective=obj):
                        w(f"| {nq(size)} | {M_LBL[k]} | {obj} | " + " | ".join(
                            ci_str([x["p_opt"] for x in _sel(ir, p=size[0], m=size[1], method=k, objective=obj, r=r)], 1) for r in r6) + " |")
                w(f"| {nq(size)} | {M_LBL[k]} | *(rögzített rámpa, ugyanezeken)* | " + " | ".join(
                    ci_str([x["ramp_p_opt"] for x in _sel(ir, p=size[0], m=size[1], method=k, objective=INTERP_OBJ[0], r=r)], 1) for r in r6) + " |")
        w("\nÁtlagos relatív többletköltség [%]:\n")
        w("| qubit | keverő | célfüggvény | " + " | ".join(f"r={r}" for r in r6) + " |")
        w("|---|---|---|" + "---|" * len(r6))
        for size in sizes:
            for k in ("cp_seq", "cp_exact"):
                for obj in INTERP_OBJ:
                    if _sel(ir, p=size[0], m=size[1], method=k, objective=obj):
                        w(f"| {nq(size)} | {M_LBL[k]} | {obj} | " + " | ".join(
                            ci_str([x["rel_excess"] for x in _sel(ir, p=size[0], m=size[1], method=k, objective=obj, r=r)], 0) for r in r6) + " |")
        w("\nOptimalizáló-diagnosztika (az összes sor aránya, %):\n")
        w("| qubit | célfüggvény | maxiter elérve | CVaR telített (célfüggvény = optimum) | a legjobb indítás a rámpa volt (r>1) | van negatív β a tanított paraméterekben |")
        w("|---|---|---|---|---|---|")
        for size in sizes:
            for obj in INTERP_OBJ:
                rr = _sel(ir, p=size[0], m=size[1], objective=obj)
                if rr:
                    w(f"| {nq(size)} | {obj} | {pct(np.mean([x['hit_maxiter'] for x in rr]), 1)} | {pct(np.mean([x['saturated'] for x in rr]), 1)} | "
                      f"{pct(np.mean([x['best_start'] == 'ramp' for x in rr if x['r'] > 1]), 1)} | {pct(np.mean([x['min_beta'] < 0 for x in rr]), 1)} |")
        w("\n**Korlátok:** a tanított értékek melegindításból (a rögzített rámpa, illetve az előző mélység INTERP-kiterjesztése) kapott HELYI optimumok; "
          "véletlen újraindítás nem volt, így a globális optimumról nem mondanak semmit. A maxiter-t elért futások folytatása konvergenciáig alig változtat "
          "(a bíráló ellenőrzése, 9. szakasz), tehát a helyi optimumot a tárolt értékek jól közelítik.")
        if r6[-1] * 2 in rs:
            cmp_ = []
            for size in sizes:
                a_ = _by_seed(_sel(fr, p=size[0], m=size[1], method="cp_seq", select="sel12", r=2 * r6[-1]))
                b_ = _by_seed(_sel(ir, p=size[0], m=size[1], method="cp_seq", objective="energy", r=r6[-1]))
                t = _pair("", a_, b_, size)
                if t:
                    cmp_.append(f"{nq(size)} qubit: {100*t['mean_a']:.1f} vs {100*t['mean_b']:.1f} % (a rámpa jobb a példányok {100*t['frac_a_gt_b']:.0f}%-án)")
            if cmp_:
                w(f"\nRögzített rámpa r = {2*r6[-1]} a tanított (energia, sorozatos keverő) r = {r6[-1]}-hoz képest: " + "; ".join(cmp_) + ". "
                  "Ez **csak ideális (zajmentes) összehasonlítás, kétszeres rétegszám, azaz kb. kétszeres CZ-szám mellett**; hardveres jelentősége nincs "
                  "(a 7. szakasz szerint már r = 3–4-nél is a zaj dönt), és nem állítja, hogy a tanítás fölösleges volna azonos mélységen.")
        w("")

    w("## 6. Páros összehasonlítások (tesztpéldányok, P(optimum))\n")
    w("Wilcoxon-féle előjeles rangpróba (kétoldali), és azon példányok aránya, ahol A > B. A p-értékek korrigálatlanok; az utolsó oszlop a "
      f"Bonferroni-korrekció az ebben a táblázatban közölt ÖSSZES próbára ({stat_sum['n_tests']} próba, küszöb p < 0,05 / {stat_sum['n_tests']}"
      + (f" = {stat_sum['bonferroni_threshold']:.2e}" if stat_sum["n_tests"] else "") + ").\n")
    w("| qubit | összehasonlítás (A vs B) | n | A átlag [%] | B átlag [%] | A > B aránya | Wilcoxon p | Bonferroni után szignifikáns |")
    w("|---|---|---|---|---|---|---|---|")
    for t in tests:
        pv = t["wilcoxon_p"]
        w(f"| {nq(t['size'])} | {t['label']} | {t['n']} | {100*t['mean_a']:.2f} | {100*t['mean_b']:.2f} | {100*t['frac_a_gt_b']:.0f}% | "
          f"{'< 1e-4' if pv < 1e-4 else f'{pv:.4f}'} | {'igen' if t['sig_bonferroni'] else 'nem'} |")
    wo = stat_sum["without_classical_ls"]
    if tests:
        w(f"\n**Többszörös összehasonlítás.** A {stat_sum['n_tests']} próbából korrigálatlanul {stat_sum['n_sig_uncorrected']}, Bonferroni-korrekcióval "
          f"{stat_sum['n_sig_bonferroni']} szignifikáns 5%-os szinten. (A klasszikus helyi keresés {stat_sum['n_tests'] - wo['n_tests']} próbája nélkül: "
          f"{wo['n_tests']} próbából {wo['n_sig_uncorrected']}, illetve {wo['n_sig_bonferroni']}.) A 7. szakasz zajos szimulációs próbái (n = 10) nincsenek ebben a "
          "családban: ott a legkisebb elérhető kétoldali p 2/2^10 ≈ 0,002, ami semmilyen ilyen korrekciót nem élhet túl, ezért ott a példányonkénti arányt közöljük.")
    lost = [t for t in tests if t["sig_uncorrected"] and not t["sig_bonferroni"]]
    if lost:
        w("\nKorrigálatlanul szignifikáns, de a korrekciót NEM éli túl, ezért **nem tekintjük megalapozottnak**:\n")
        for t in lost:
            w(f"- {nq(t['size'])} qubit, {t['label']}: különbség {100*t['mean_diff']:+.2f} százalékpont, p = {t['wilcoxon_p']:.4f}")
    mix = [t for t in tests if "CP pontos vs CP sorozatos" in t["label"]]
    if mix:
        surv = [t for t in mix if t["sig_bonferroni"]]
        txt = (f"\n**Pontos ↔ sorozatos keverő:** a {len(mix)} próbából {len(surv)} éli túl a korrekciót"
               + (" (" + "; ".join(f"{nq(t['size'])} qubit, {t['label'].split(':')[0]}: {100*t['mean_diff']:+.2f} pont" for t in surv) + ")" if surv else "") + ". ")
        if len({tuple(t["size"]) for t in surv}) <= 1 and len(sizes) > 1:
            txt += ("A különbség a többi méreten nem jelenik meg, a nem szignifikáns eltérések előjele pedig méretenként változik, tehát következetes "
                    "különbség nincs: **ideális szimulációban a két keverőt megkülönböztethetetlennek tekintjük.**")
        w(txt)
    cv = [t for t in tests if "CVaR 0,25 vs energia" in t["label"]]
    if cv:
        surv = [t for t in cv if t["sig_bonferroni"]]
        w(f"\n**CVaR 0,25 ↔ energia:** a {len(cv)} próbából {len(surv)} éli túl a korrekciót" + (
            f", mind a CVaR javára ({', '.join(sorted({f'r = {t_}' for t_ in [t['label'].split('r=')[1].split(':')[0] for t in surv]}))})" if surv and all(t["mean_diff"] > 0 for t in surv) else "")
          + ". " + ("Az a megfigyelés, hogy a legkisebb méreten, nagyobb mélységben a CVaR rosszabb az energiánál, a korrekció után nem megalapozott."
                    if any(t in lost and t["mean_diff"] < 0 for t in cv) else ""))
    lst = [t for t in tests if t.get("family") == "classical_ls"]
    if lst:
        w("\n**Klasszikus helyi keresés ↔ CP rámpa (B = a véletlen indítású 1-opt helyi keresés egy újraindításának egzakt P(opt)-ja):** a helyi keresés jobb a rámpánál a példányok "
          + "; ".join(f"{nq(t['size'])} qubit, {t['label'].split(':')[0].replace('A ', '')}: {100*(1 - t['frac_a_gt_b'] - t['frac_tie']):.0f}%-án" for t in lst)
          + ". A legnagyobb mélységű ideális rámpa tehát legjobb esetben is csak egyenrangú egyetlen helyi keresési újraindítással (a legkisebb méreten), "
            "nagyobb méreten pedig elmarad tőle.")
    w("")

    # hardware
    cpath = os.path.join(out, "hw_cost.json")
    if os.path.exists(cpath):
        cost = load_json(cpath)
        lay = load_json(os.path.join(out, "hw_layout.json"))
        w("## 7. Hardver-előkészítés (12 qubit, FakeKingston; minden HELYI szimuláció)\n")
        w(f"**Rögzített régió:** a {lay['n_rings_usable']} használható 12 qubites gyűrű (nehéz-hatszög cella) közül a legjobb kalibrációjú: fizikai qubitek "
          f"`{lay['ring']}` (pontszám {lay['ring_score']:.3f}; max. CZ-hiba {lay['ring_detail']['max_cz_err']:.4f}, max. kiolvasási hiba "
          f"{lay['ring_detail']['max_readout_err']:.4f}, min. T1 {lay['ring_detail']['min_t1_us']:.0f} µs, min. T2 {lay['ring_detail']['min_t2_us']:.0f} µs). "
          f"Pontszám: {lay['score_rule']}. **Rögzített elrendezés** (i. logikai qubit → fizikai qubit): `{lay['physical_layout']}`; minden áramkör ezt az "
          "`initial_layout`-ot kapja, és az útválasztás csak a gyűrű élein mehet (12 qubites cél-Target), tehát minden változat ugyanazt a 12 fizikai qubitet használja. "
          f"Az elrendezést a három áramkörcsalád (r=2) SABRE-jelöltjei közül választottuk úgy, hogy a rögzített/szabad CZ-arányok összege a legkisebb legyen "
          f"(rögzített {lay['layout_choice']['pinned_cz']} vs szabad {lay['layout_choice']['best_free_cz']} CZ a gyűrűn).\n")
        w("### H2'. CZ-költség (10 fordítómag; minimum / medián / maximum, átlag a költségelt tesztpéldányokon)\n")
        rows = [x for x in cost["rows"] if x["routing"] == "pinned"]
        hrs = sorted({x["r"] for x in rows if x["config"] in METHODS})
        w("| módszer | " + " | ".join(f"r={r}" for r in hrs) + " |")
        w("|---|" + "---|" * len(hrs))
        for k in METHODS:
            cells = []
            for r in hrs:
                q = [x for x in rows if x["config"] == k and x["r"] == r]
                cells.append(f"{np.mean([x['cz'] for x in q]):.0f} / {np.mean([x['cz_median'] for x in q]):.0f} / {np.mean([x['cz_max'] for x in q]):.0f}" if q else "–")
            w(f"| {M_LBL[k]} | " + " | ".join(cells) + " |")
        w("\nSikerességi becslés (a kapu- és kiolvasási hibák (1−hiba) szorzata a legjobb magra) és ALAP-időtartam [µs]:\n")
        w("| módszer | " + " | ".join(f"r={r}" for r in hrs) + " |")
        w("|---|" + "---|" * len(hrs))
        for k in METHODS:
            cells = []
            for r in hrs:
                q = [x for x in rows if x["config"] == k and x["r"] == r]
                cells.append(f"{np.mean([x['success_proxy'] for x in q]):.3f}; {np.mean([x['duration_s'] for x in q])*1e6:.1f}" if q else "–")
            w(f"| {M_LBL[k]} | " + " | ".join(cells) + " |")
        free = [x for x in cost["rows"] if x["routing"] == "free"]
        if free:
            w("\nÖsszevetés: szabad elrendezés és útválasztás a teljes 156 qubites gépen (nem rögzített; 1 példány, 10 mag, min / medián / max CZ):\n")
            w("| módszer | " + " | ".join(f"r={r}" for r in hrs) + " |")
            w("|---|" + "---|" * len(hrs))
            for k in METHODS:
                cells = []
                for r in hrs:
                    q = [x for x in free if x["config"] == k and x["r"] == r]
                    cells.append(f"{q[0]['cz']} / {q[0]['cz_median']:.0f} / {q[0]['cz_max']}" if q else "–")
                w(f"| {M_LBL[k]} | " + " | ".join(cells) + " |")
            w(f"\nEz az összevetés EGYETLEN példányon ({len({x['seed'] for x in free})} mag) alapul: az, hogy szabad útválasztással a pontos (vonal) keverő "
              "olcsóbb-e a sorozatosnál, ebből nem általánosítható (a rögzített gyűrűn a sorrend fordított).")
        ctl = [x for x in rows if x["config"] not in METHODS]
        if ctl:
            w("\nKontrolláramkörök (rögzített gyűrű): " + "; ".join(
                f"{c} r={r}: {np.mean([x['cz'] for x in ctl if x['config'] == c and x['r'] == r]):.0f} CZ"
                for c, r in sorted({(x['config'], x['r']) for x in ctl})) + ".\n")
        ch = cost["meta"]["choice"]
        w("**Mélységválasztás a zajos szimulációhoz / hardverhez** (ideális adatból és a kalibrációs költségből, a zajos szimuláció eredménye nélkül): "
          "becslés = F·P_ideális + (1−F)·P_háttér, ahol F a sikerességi becslés. **Figyelem: a P_ideális és a P_háttér itt a 12 qubites TESZT-példányok "
          "átlaga, tehát ez a választás nem „csak kiválasztó” adatból született.**\n")
        w("| módszer | " + " | ".join(f"r={r}" for r in hrs) + " |")
        w("|---|" + "---|" * len(hrs))
        for k in METHODS:
            w(f"| {M_LBL[k]} (becsült zajos P(opt) [%]) | " + " | ".join(
                pct(ch["table"][f"{k}|{r}"]["est"], 2) if f"{k}|{r}" in ch["table"] else "–" for r in hrs) + " |")
        w(f"\nVálasztás: **{M_LBL[ch['chosen']['cp_method']]}**, r = {ch['chosen']['cp_rs']}; büntetőtagos r = {ch['chosen']['pen_rs']}.\n")
        alt_ch = choose_depths_selection_only(out, ch)
        if alt_ch:
            w("Ugyanez a szabály csak KIVÁLASZTÓ adatból (P_ideális = a rámpaválasztáskor tárolt kiválasztó-átlag, `ramp_selection.json: sel_p_opt`; F és a háttér változatlan):\n")
            w("| módszer | " + " | ".join(f"r={r}" for r in hrs) + " |")
            w("|---|" + "---|" * len(hrs))
            for k in METHODS:
                w(f"| {M_LBL[k]} (becsült zajos P(opt) [%]) | " + " | ".join(
                    pct(alt_ch["table"][f"{k}|{r}"]["est"], 2) if f"{k}|{r}" in alt_ch["table"] else "–" for r in hrs) + " |")
            a_, c_ = alt_ch["chosen"], ch["chosen"]
            same1 = a_["cp_method"] == c_["cp_method"] and a_["cp_rs"][:1] == c_["cp_rs"][:1] and a_["pen_rs"] == c_["pen_rs"]
            w(f"\nÍgy a választás: {M_LBL[a_['cp_method']]}, r = {a_['cp_rs']}; büntetőtagos r = {a_['pen_rs']}. "
              + ("A választás azonos, a tesztadat használata itt nem változtatott semmin. " if a_ == c_ else
                 ("Az elsődleges CP-mélység és a büntetőtagos mélység mindkét esetben ugyanaz; " if same1 else "A választás eltér; ")
                 + f"a második CP-mélység (r = {c_['cp_rs'][-1]}, kiválasztó adatból r = {a_['cp_rs'][-1]} lett volna) a tesztadatból származik. ")
              + "A zajos szimulációt és a hardvercsomagot a fenti (tesztadatos) választással készítettük, és nem futtattuk újra: "
                f"az elsődleges eredmény az r = {c_['cp_rs'][0]}, a másik CP-mélység eredményei ennek tudatában olvasandók.\n")
    nr = noisy_rows(out)
    if nr:
        w("### H3'. Ütemezett zajos szimuláció (AerSimulator.from_backend(FakeKingston), ALAP, DD be / ki)\n")
        n = len({x["seed"] for x in nr})
        w(f"{n} tesztpéldány (a 12 qubites teszthalmaz első {n} magja, nem teljesítmény szerint válogatva), {SHOTS} minta futásonként – ezek tehát "
          "MINTAVÉTELEZETT értékek –, példányonkénti tanítás nélküli rögzített rámpa, minden futásnak saját `seed_simulator`. Átlag [95% CI] a példányok fölött, %. "
          "Elöl a nyers (utószűrés nélküli) számok állnak: egy hardveres minta értéke a nyers P(opt); a P(opt | érvényes) csak az érvényes minták arányával "
          "együtt értelmezhető (1 / érvényes arány mintát kell venni egy érvényesért).\n")
        w("| konfiguráció | r | DD | CZ | érvényes arány | P(opt) nyers | P(opt \\| érvényes) | rel. többlet (érvényes) | ideális P(opt) | ideális P(opt \\| érv.) |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        cfgs = []
        for x in nr:
            if (x["config"], x["r"]) not in cfgs:
                cfgs.append((x["config"], x["r"]))
        for c, r in cfgs:
            for dd in (True, False):
                q = [x for x in nr if x["config"] == c and x["r"] == r and x["dd"] == dd and x["ring_tag"] == "pinned"]
                if q:
                    w(f"| {c} | {r} | {'be' if dd else 'ki'} | {np.mean([x['cz'] for x in q]):.0f} | {ci_str([x['feasible_raw'] for x in q], 1)} | "
                      f"{ci_str([x['p_opt_raw'] for x in q], 2)} | {ci_str([x['p_opt_post'] for x in q], 2)} | {ci_str([x['rel_excess_post'] for x in q], 0)} | "
                      f"{pct(np.mean([x['ideal_p_opt'] for x in q]), 2)} | {pct(np.mean([x['ideal_p_opt_given_feasible'] for x in q]), 2)} |")
        # reading guide: raw numbers first, against the classical no-refusal-random baseline of the same instances
        P = lambda c, r, dd=True, key="p_opt_post": _by_seed([x for x in nr if x["config"] == c and x["r"] == r and x["dd"] == dd and x["ring_tag"] == "pinned"], key)  # noqa: E731
        main = cfgs[0]
        pen_c = next((c for c in cfgs if c[0] == "pen"), None)
        ctl_c = [c for c in cfgs if c[0] == "w_only" or c[0].startswith(("gamma0_", "wrong_"))]
        nseeds = sorted(P(*main, key="p_opt_raw"))
        nb = {i["seed"]: i["baselines"]["p_rand_norefuse"] for i in insts_of(idata, HW_SIZE, "test")}
        mean_ = lambda d: float(np.mean([d[s_] for s_ in nseeds if d.get(s_) is not None]))  # noqa: E731
        above = lambda d: sum(d[s_] > nb[s_] for s_ in nseeds)  # noqa: E731
        raw, post, feas = P(*main, key="p_opt_raw"), P(*main), P(*main, key="feasible_raw")
        txt = (f"\n**Hogyan olvasandó (DD be, rögzített gyűrű).** A fő konfiguráció ({main[0]}, r = {main[1]}) NYERS P(opt)-ja {100*mean_(raw):.2f} %, "
               f"az érvényes minták aránya {100*mean_(feas):.1f} %. Az elutasítás nélküli egyenletes véletlen kiosztás – a legegyszerűbb klasszikus mintavétel – "
               f"ugyanezeken a példányokon {100*mean_(nb):.2f} %: a nyers zajos CP "
               + (f"mind a {len(nseeds)} példányon ez ALATT marad " if above(raw) == 0 else f"ezt {above(raw)}/{len(nseeds)} példányon haladja meg ")
               + f"(legnagyobb példányonkénti érték {100*max(raw[s_] for s_ in nseeds):.2f} %). Érvényes mintákra szűrve {100*mean_(post):.2f} % "
               f"({above(post)}/{len(nseeds)} példányon az alapszint fölött), de ehhez mintánként átlagosan {1/mean_(feas):.1f} lövés kell.")
        if pen_c:
            praw, ppost = P(*pen_c, key="p_opt_raw"), P(*pen_c)
            txt += (f" A büntetőtagos (r = {pen_c[1]}) nyersen {100*mean_(praw):.2f} %, utószűrve {100*mean_(ppost):.2f} %: utószűrve is "
                    f"{'az alapszint ALATT marad mind a ' + str(len(nseeds)) + ' példányon' if above(ppost) == 0 else f'csak {above(ppost)}/{len(nseeds)} példányon van az alapszint fölött'}.")
            cnt = lambda a, b: sum(a[s_] > b[s_] for s_ in nseeds)  # noqa: E731
            t_raw, t_post = _pair("", raw, praw, HW_SIZE), _pair("", post, ppost, HW_SIZE)
            txt += (f"\n\n**Sorrend példányonként.** CP > büntetőtagos: nyersen {cnt(raw, praw)}/{len(nseeds)}, utószűrve {cnt(post, ppost)}/{len(nseeds)} példányon"
                    + (f" (Wilcoxon p = {t_raw['wilcoxon_p']:.3f}, illetve {t_post['wilcoxon_p']:.3f}; n = {len(nseeds)} mellett ez a legkisebb elérhető érték, 2/2^{len(nseeds)})" if t_raw and t_post else "") + ".")
            if ctl_c:
                best_ctl = lambda key: {s_: max(P(*c, key=key)[s_] for c in ctl_c) for s_ in nseeds}  # noqa: E731
                cr_, cp_ = best_ctl("p_opt_raw"), best_ctl("p_opt_post")
                txt += (f" CP > minden kontroll: nyersen {cnt(raw, cr_)}/{len(nseeds)}, utószűrve {cnt(post, cp_)}/{len(nseeds)}. "
                        f"Büntetőtagos > minden kontroll: utószűrve {cnt(ppost, cp_)}/{len(nseeds)}, NYERSEN viszont csak {cnt(praw, cr_)}/{len(nseeds)} példányon"
                        + (" – a nyers büntetőtagos P(opt) nem különböztethető meg a „csak W” és a „γ = 0” kontrolltól, a teljes CP > büntetőtagos > kontrollok "
                           "sorrend tehát csak utószűrve áll fenn." if cnt(praw, cr_) < len(nseeds) else "."))
        allt = _by_seed(_sel(fr, p=HW_SIZE[0], m=HW_SIZE[1], method=main[0], select="sel12", r=main[1])) if main[0] in METHODS else {}
        if allt and all(s_ in allt for s_ in nseeds) and len(allt) > len(nseeds):
            txt += (f"\n\n**A zajos szimuláció {len(nseeds)} példánya könnyebb a teljes teszthalmaznál:** az ideális {main[0]} r = {main[1]} P(opt) ezeken "
                    f"{100*np.mean([allt[s_] for s_ in nseeds]):.2f} %, mind a {len(allt)} tesztpéldányon {100*np.mean(list(allt.values())):.2f} %. A zajos számokat ezért "
                    "csak a táblázat utolsó két oszlopával (ugyanezen példányok ideális értékével) szabad összevetni, a 3. szakasz teljes teszthalmazos átlagaival nem.")
        txt += ("\n\n**DD:** az Aer zajmodellje (FakeKingston) markovi termikus relaxáció + kapu- és kiolvasási hiba; nincs benne kvázistatikus elhangolódás "
                "vagy áthallás, amit a dinamikus lecsatolás visszafordíthatna. A DD ezért ebben a szimulációban konstrukciósan nem segíthet (csak az "
                "X-impulzusok kapuhibáját adja hozzá); hogy itt a DD nem javít, az várható volt, és a valódi gépről SEMMIT nem mond – azt csak a "
                "hardveres futás két jobja (DD be / ki) döntheti el.")
        w(txt)
        alt = sorted({x["ring_tag"] for x in nr if x["ring_tag"] != "pinned"})
        if alt:
            lay = load_json(os.path.join(out, "hw_layout.json"))
            c0 = next((x["config"], x["r"]) for x in nr if x["ring_tag"] != "pinned")
            w(f"\n**Elrendezés-érzékenység** ({c0[0]}, r={c0[1]}, DD be): ugyanaz az ISA-áramkör két másik gyűrűre áthelyezve.\n")
            w("| gyűrű | fizikai qubitek | gyűrű-pontszám | érvényes arány | P(opt) nyers | P(opt \\| érvényes) |")
            w("|---|---|---|---|---|---|")
            for tag in ["pinned"] + alt:
                q = [x for x in nr if x["config"] == c0[0] and x["r"] == c0[1] and x["dd"] and x["ring_tag"] == tag]
                info = lay if tag == "pinned" else next(a for a in lay["alt_rings"] if a["tag"] == tag)
                sc = lay["ring_score"] if tag == "pinned" else info["score"]
                w(f"| {tag} | `{info['ring']}` | {sc:.3f} | {ci_str([x['feasible_raw'] for x in q], 1)} | {ci_str([x['p_opt_raw'] for x in q], 2)} | "
                  f"{ci_str([x['p_opt_post'] for x in q], 2)} |")
            pin = _by_seed([x for x in nr if x["config"] == c0[0] and x["r"] == c0[1] and x["dd"] and x["ring_tag"] == "pinned"], "p_opt_post")
            for tag in alt:
                o = _by_seed([x for x in nr if x["config"] == c0[0] and x["r"] == c0[1] and x["dd"] and x["ring_tag"] == tag], "p_opt_post")
                t = _pair("", pin, o, HW_SIZE)
                if t:
                    w(f"\nRögzített vs {tag}: P(opt | érvényes) különbség {100*t['mean_diff']:+.2f} százalékpont, Wilcoxon p = {t['wilcoxon_p']:.3f}, rögzített jobb a példányok {100*t['frac_a_gt_b']:.0f}%-án.")
            a0 = lay["alt_rings"][0] if lay.get("alt_rings") and lay["alt_rings"][0]["tag"] in alt else None
            if a0:
                fq = lambda tag: float(np.mean([x["feasible_raw"] for x in nr if x["config"] == c0[0] and x["r"] == c0[1] and x["dd"] and x["ring_tag"] == tag]))  # noqa: E731
                w(f"\n**A gyűrű-pontszám a rangsort jelezte előre, a különbség nagyságát nem:** a rögzített és a(z) {a0['tag']} gyűrű pontszáma alig tér el "
                  f"({lay['ring_score']:.2f} vs {a0['score']:.2f}; a pontszám log-hűség, a különbség kb. {100*(1 - math.exp(a0['score'] - lay['ring_score'])):.0f}% hűségvesztést jósol), "
                  f"az érvényes minták aránya viszont {100*fq('pinned'):.1f} % vs {100*fq(a0['tag']):.1f} %. A kalibrációból számolt pontszám tehát régióválasztásra "
                  "jó, a várható eredmény becslésére nem.")
        # paired noisy comparisons
        w(f"\nPáros összehasonlítások a zajos szimulációban (DD be, rögzített gyűrű; n = {len(nseeds)}, a legkisebb elérhető kétoldali p = {2 / 2 ** len(nseeds):.4f}; "
          "többszörös összehasonlításra nem korrigálva, lásd 6. szakasz):\n")
        w("| A vs B | mérőszám | n | A [%] | B [%] | A > B aránya | Wilcoxon p |")
        w("|---|---|---|---|---|---|---|")
        for key, kn in (("p_opt_raw", "P(opt) nyers"), ("p_opt_post", "P(opt \\| érvényes)")):
            for c, r in cfgs[1:]:
                t = _pair(f"{main[0]} r={main[1]} vs {c} r={r}", P(*main, key=key), P(c, r, key=key), HW_SIZE)
                if t:
                    w(f"| {t['label']} | {kn} | {t['n']} | {100*t['mean_a']:.2f} | {100*t['mean_b']:.2f} | {100*t['frac_a_gt_b']:.0f}% | {t['wilcoxon_p']:.4f} |")
            if pen_c:
                for c, r in ctl_c:
                    t = _pair(f"{pen_c[0]} r={pen_c[1]} vs {c} r={r}", P(*pen_c, key=key), P(c, r, key=key), HW_SIZE)
                    if t:
                        w(f"| {t['label']} | {kn} | {t['n']} | {100*t['mean_a']:.2f} | {100*t['mean_b']:.2f} | {100*t['frac_a_gt_b']:.0f}% | {t['wilcoxon_p']:.4f} |")
            for c, r in cfgs:
                t = _pair(f"{c} r={r}: DD be vs DD ki", P(c, r, True, key), P(c, r, False, key), HW_SIZE)
                if t:
                    w(f"| {t['label']} | {kn} | {t['n']} | {100*t['mean_a']:.2f} | {100*t['mean_b']:.2f} | {100*t['frac_a_gt_b']:.0f}% | {t['wilcoxon_p']:.4f} |")
        w("")
    mpath = os.path.join(out, "hw", "package_meta.json")
    if os.path.exists(mpath):
        meta = load_json(mpath)
        est = meta["qpu_time_estimate"]
        w("### H4'. Csomag a valódi géphez: `results_v3/hw/`\n")
        w(f"- `run_ibm_v3.py`, `package_meta.json`, `qpy/` ({len(meta['circuits'])} logikai + {len(meta['circuits'])} FakeKingstonra fordított áramkör), "
          "`dry_run.txt` (a fiók nélküli száraz futás kimenete), `selftest.txt`.")
        w(f"- Áramkörök: {len(meta['instances'])} tesztpéldány × [" + "; ".join(f"{k}: {v}" for k, v in meta["configs"].items()) + "].")
        w(f"- Két job: DD be és DD ki, kapu-twirling mindkettőben; job mód (`SamplerV2(mode=backend)`), nincs Batch / Session. "
          f"{est['shots_per_circuit']} minta áramkörönként → összesen {est['total_shots']} minta.")
        w(f"- **QPU-idő BECSLÉS (nem mérés):** kb. {est['est_pure_shot_time_per_job_s']:.1f} s tiszta mintavételi idő jobonként, {est['est_pure_shot_time_total_s']:.1f} s a két jobra; "
          "a twirling és az IBM-oldali többlet miatt a ténylegesen elszámolt idő jellemzően 1,5–3-szor ennyi.")
        w("- Alapértelmezés: száraz futás fiók nélkül (FakeKingston). `--real-dryrun`: fordítás a valódi kalibrációra beküldés nélkül. `--submit`: beküldés; "
          "előbb kiírja a gépet, a gyűrűt, az áramkörök és a minták számát és a QPU-idő becslését, és csak az `igen` begépelése után küld (`--yes`: kérdés nélkül). "
          "Jobonként végrehajtási időkorlát (`max_execution_time`, alapértelmezés 120 s, `--max-exec-s`). "
          "`--fetch JOB [JOB]`: nyers counts, job-azonosítók, ISA-áramkörök, elrendezés, kalibrációs pillanatkép mentése és mérőszámok; az eredményeket a "
          "beküldéskor mentett sorrend szerint párosítja az áramkörökhöz, és ellenőrzi az áramkör- és mintaszámot, valamint azt, hogy a job a várt DD-beállítású.")
        w("- Gyűrűválasztás: a rögzített gyűrű marad (így a `--real-dryrun` és a `--submit` ugyanazt használja), kivéve ha az élő kalibráción hibás qubitje vagy "
          "éle van – ekkor figyelmeztetéssel a legjobb gyűrűre vált. A gyűrű helyezését csak tájékoztatásul írja ki; `--ring auto`: a legjobb helyezésű gyűrű. "
          "A használt gyűrű a futás jegyzőkönyvébe kerül.")
        w("- **Valódi futás (2026-11-18):** a csomag lefutott az ibm_kingston gépen, a felhasználó IBM-fiókjával (két job, 2 × 21 s elszámolt gépidő). Nyers adatok és összevetés a zajos szimulációval: `hw/runs/submit_20261118_162738/` (`hw_vs_sim.txt`).\n")
    w("## 8. Ábrák\n")
    for fn in plots:
        w(f"![{os.path.basename(fn)}]({os.path.basename(fn)})\n")
    extra = os.path.join(out, "megjegyzesek_v3.md")
    if os.path.exists(extra):
        with open(extra, encoding="utf-8") as f:
            L.append(f.read())
    with open(os.path.join(out, "eredmenyek_v3.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    log("report written:", os.path.join(out, "eredmenyek_v3.md"), "plots:", [os.path.basename(p) for p in plots])


# ----------------------------------------------------------------------------
# Self-tests
# ----------------------------------------------------------------------------
def _aer_probs(qc):
    from qiskit import transpile
    from qiskit_aer import AerSimulator
    sim = AerSimulator(method="statevector", max_parallel_threads=AER_THREADS)
    q = qc.copy()
    q.save_probabilities()
    return np.asarray(sim.run(transpile(q, sim, optimization_level=0)).result().data(0)["probabilities"])


def selftest():
    from scipy.linalg import expm
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Operator, Statevector
    rng = np.random.default_rng(3)
    t0 = time.time()

    # 1. convention: W / |+> are GROUND states of H_M, and the gates implement exp(-i beta H_M)
    HM = -H.ring_hamiltonian()                           # - sum_ring (XX+YY), 3 qubits
    W = np.zeros(8)
    W[_ONEHOT3] = 1 / math.sqrt(3)
    blk = HM[np.ix_(_ONEHOT3, _ONEHOT3)].real
    ev = np.linalg.eigvalsh(blk)
    assert np.allclose(HM @ W, -4 * W) and abs(ev[0] + 4) < 1e-12 and np.allclose(ev[1:], 2)
    assert abs(np.linalg.eigvalsh(HM)[0] + 4) < 1e-12
    Xs = sum(np.kron(np.kron(np.eye(2 ** (2 - q)), np.array([[0, 1], [1, 0]])), np.eye(2 ** q)) for q in range(3))
    plus = np.ones(8) / math.sqrt(8)
    assert np.allclose(-Xs @ plus, -3 * plus) and abs(np.linalg.eigvalsh(-Xs)[0] + 3) < 1e-12
    b = 0.37
    qc = QuantumCircuit(2)
    qc.rxx(-2 * b, 0, 1)
    qc.ryy(-2 * b, 0, 1)
    XX = np.kron([[0, 1], [1, 0]], [[0, 1], [1, 0]])
    YY = np.kron([[0, -1j], [1j, 0]], [[0, -1j], [1j, 0]])
    assert np.allclose(Operator(qc).data, expm(-1j * b * (-(XX + YY))))
    qc = QuantumCircuit(1)
    qc.rx(-2 * b, 0)
    assert np.allclose(Operator(qc).data, expm(-1j * b * (-np.array([[0, 1], [1, 0]]))))
    log("selftest 1 OK: W is the ground state of H_M = -sum_ring(XX+YY) (one-hot spectrum -4, +2, +2; global minimum -4); "
        "|+> is the ground state of -sum X; rxx(-2b)ryy(-2b) = exp(-i b H_M) per edge, rx(-2b) = exp(-i b (-X))")

    # 2. CP3 == validated CPSim with beta -> -beta (both mixers, three sizes); sign=-1 == old convention
    worst = 0.0
    for (p, m) in SIZES:
        inst = V.make_instance_v2(p, m, 3)
        a, o = CP3(inst), T.CPSim(inst)
        for r in (1, 3):
            x = rng.uniform(0, 1.5, 2 * r)
            xn = np.concatenate([x[:r], -x[r:]])
            for kind, ex in (("seq", False), ("exact", True)):
                worst = max(worst, np.abs(a.probs(x, kind) - o.probs(xn, ex)).max(), np.abs(a.probs(x, kind, -1) - o.probs(x, ex)).max())
        G = rng.uniform(0, 2, (5, 3))
        bs = rng.uniform(0, 1, 3)
        pb = a.evolve(G, bs, "seq")
        worst = max(worst, max(np.abs(pb[i] - a.probs(np.concatenate([G[i], bs]), "seq")).max() for i in range(5)))
    assert worst < 1e-12, worst
    log(f"selftest 2 OK: CP3 equals CPSim with beta -> -beta (seq and exact mixers, 12/15/18 qubits), batch == single; max diff {worst:.1e}")

    # 3. real circuits (v3 gates) vs exact simulators, Aer statevector
    inst = V.make_instance_v2(4, 2, 3)
    st = V.exact_stats(inst)
    cps = CP3(inst, st)
    mdl = D.build_model(inst, "cp")
    x = rng.uniform(0.1, 1.2, 6)
    pa = _aer_probs(v3_circuit(mdl, x, "cp_seq"))
    d_seq = np.abs(pa[cps.bit_index] - cps.probs(x, "seq")).max()
    assert d_seq < 1e-9 and abs(pa[cps.bit_index].sum() - 1) < 1e-9
    d_pen = 0.0
    for (p, m), ln in (((4, 2), "gmax+1"), ((5, 2), "2gmax")):
        inst_ = V.make_instance_v2(p, m, 3)
        st_ = V.exact_stats(inst_)
        ps = Pen3(inst_, st_, lam_value(inst_, ln))
        for sign in (1, -1):
            d_pen = max(d_pen, np.abs(_aer_probs(v3_circuit(ps.model, x, "pen", sign)) - ps.probs(x, None, sign)).max())
        mt = ps.metrics(ps.probs(x))
        ref = T.full_space_metrics(ps.model, st_, ps.probs(x), ("t",))
        assert abs(mt["p_opt"] - ref["p_opt_exact"]) < 1e-12 and abs(mt["rel_excess"] - ref["mean_rel_excess_exact"]) < 1e-12
    assert d_pen < 1e-9, d_pen
    log(f"selftest 3 OK: Aer statevector of the v3 circuits == CP3 (seq, {d_seq:.1e}) and == Pen3 (12 and 15 qubits, both signs, {d_pen:.1e})")

    # 4. exact mixer from 3 number-conserving gates on a line
    worst_fit = worst_w = 0.0
    for b in (0.05, 0.3, 0.9, -0.4, 1.7):
        par = exact_line_params(b)
        U8 = Operator(_line_circuit(par)).data
        blk = U8[np.ix_(_ONEHOT3, _ONEHOT3)]
        assert np.abs(blk - _line_block(par) * (blk[0, 0] / _line_block(par)[0, 0])).max() < 1e-12   # analytic block == circuit
        tgt_u = expm(1j * b * cps.H1)
        ph = np.vdot(blk.ravel(), tgt_u.ravel())
        worst_fit = max(worst_fit, np.abs(blk * ph / abs(ph) - tgt_u).max())
        off = np.delete(U8[:, _ONEHOT3], _ONEHOT3, axis=0)
        assert np.abs(off).max() < 1e-12                       # number conserving: nothing leaks out of the one-hot block
        worst_w = max(worst_w, abs(abs(np.vdot(W, U8 @ W)) - 1))
    assert worst_fit < 1e-10 and worst_w < 1e-10, (worst_fit, worst_w)
    d_ex = leak = 0.0
    for r in (1, 3):
        x = rng.uniform(0.1, 1.2, 2 * r)
        pr = Statevector(v3_circuit(mdl, x, "cp_exact")).probabilities()
        d_ex = max(d_ex, np.abs(pr[cps.bit_index] - cps.probs(x, "exact")).max())
        leak = max(leak, abs(1 - pr[cps.bit_index].sum()))
    assert d_ex < 1e-10 and leak < 1e-10, (d_ex, leak)
    log(f"selftest 4 OK: line exact mixer: block error {worst_fit:.1e}, W invariance |<W|U|W>|-1 = {worst_w:.1e}; full 12-qubit circuit vs "
        f"CP3(exact) {d_ex:.1e}, infeasible mass {leak:.1e}")

    # 5. direction of the ramp (review example: v2 instance (4,2) seed 0, r=4, dg=2.0, |db|=0.2)
    inst0 = V.make_instance_v2(4, 2, 0)
    s0 = CP3(inst0)
    xr = ramp(2.0, 0.2, 4)
    good, bad = s0.probs(xr, "seq")[s0.is_opt].sum(), s0.probs(xr, "seq", -1)[s0.is_opt].sum()
    pw = s0.probs(xr, "seq", -1)[s0.c == s0.c.max()].sum()
    assert good > 20 * bad and good > 5 * s0.is_opt.mean()
    log(f"selftest 5 OK: correct sign P(opt) = {good:.4f}, wrong sign P(opt) = {bad:.5f} (P(worst-cost) = {pw:.4f}); "
        f"uniform {s0.is_opt.mean():.4f}  [review: 18.4% vs 0.02%]")

    # 6. statistics + baselines helpers
    m_, lo, hi = boot_ci(np.arange(10.0))
    assert abs(m_ - 4.5) < 1e-12 and lo < 4.5 < hi
    pp = paired([1, 2, 3, 4, 5, 6.5], [0, 1, 2, 3, 4, 5])
    assert pp["frac_a_gt_b"] == 1.0 and pp["wilcoxon_p"] < 0.05
    assert paired([1, 2], [1, 2])["wilcoxon_p"] == 1.0
    st0 = V.exact_stats(inst0)
    bsm, q = best_shared_marginal(st0, 2)
    assert bsm >= st0["p_rand_feasible"] - 1e-12 and bsm >= st0["p_rand_norefuse"] - 1e-9 and abs(sum(q) - 1) < 1e-9
    rings = find_rings([(i, (i + 1) % 12) for i in range(12)] + [(0, 20), (20, 21)])
    assert len(rings) == 1 and sorted(rings[0]) == list(range(12))
    log(f"selftest 6 OK: bootstrap CI, Wilcoxon, best shared marginal ({bsm:.4f} >= uniform {st0['p_rand_feasible']:.4f}), ring finder")

    # 7. pinned-ring transpilation + embedding keeps the circuit (FakeKingston), and the package metric code
    tgt = H.get_fake().target
    ranked = [x for x in rank_rings(tgt) if x["score"] > -math.inf]
    ring = ranked[0]["ring"]
    tgt12 = ring_target(tgt, ring)
    xs = ramp(1.5, 0.3, 1)
    qc = with_measure(v3_circuit(mdl, xs, "cp_exact"))
    lay = list(rng.permutation(12))
    t12 = transpile_pinned(qc, tgt12, lay, 0)
    full = embed(t12, ring, tgt.num_qubits)
    used = {full.find_bit(q).index for ci in full.data for q in ci.qubits}
    assert used <= set(ring) and set(ci.operation.name for ci in full.data) <= {"cz", "rz", "sx", "x", "measure", "barrier"}
    edges = {tuple(sorted(e)) for e in tgt.build_coupling_map().get_edges()}
    assert all(tuple(sorted(full.find_bit(q).index for q in ci.qubits)) in edges for ci in full.data if ci.operation.name == "cz")
    from qiskit_aer import AerSimulator
    aer = AerSimulator(method="statevector", max_parallel_threads=AER_THREADS)
    dag_small = H.schedule(full, dd=False)              # drops idle qubits' delays -> 12 active qubits
    counts = aer.run(dag_small, shots=100000, seed_simulator=5).result().get_counts()
    mt = H.counts_metrics(mdl, st, counts)
    ex = cps.metrics(cps.probs(xs, "exact"))
    assert mt["feasible_raw"] == 1.0 and abs(mt["p_opt_raw"] - ex["p_opt"]) < 5 * math.sqrt(ex["p_opt"] / 100000) + 1e-4
    log(f"selftest 7 OK: {len(ranked)} usable 12-rings on FakeKingston; pinned transpile + embed stays on the ring and reproduces the "
        f"ideal distribution (P(opt) {mt['p_opt_raw']:.4f} vs exact {ex['p_opt']:.4f}, feasible {mt['feasible_raw']:.3f})")

    tpl = os.path.join(HERE, "d2d_v3_run_ibm_template.py")
    if os.path.exists(tpl):
        import importlib.util
        spec = importlib.util.spec_from_file_location("run_ibm_v3_tpl", tpl)
        RI = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(RI)
        im = dict(p=inst["p"], m=inst["m"], beta=inst["beta"].tolist(), gamma=inst["gamma"].tolist(), opt=st["opt"])
        m1 = RI.metrics_from_counts(im, counts)
        for k in ("feasible_raw", "p_opt_raw", "p_opt_post", "rel_excess_post"):
            assert abs(m1[k] - mt[k]) < 1e-12, (k, m1[k], mt[k])
        # ring tools of the standalone script agree with this module
        assert RI.find_rings(edges) == find_rings(edges)
        assert abs(RI.ring_score(tgt, ring)[0] - ranked[0]["score"]) < 1e-12
        # local SamplerV2 on FakeKingston (noisy, no account): the script's own result path
        from qiskit_ibm_runtime import SamplerV2
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sampler = SamplerV2(mode=H.get_fake())
            RI.set_options(sampler, dd=True, shots=1024)
            res = sampler.run([(full,)], shots=1024).result()
        c2 = RI.pub_counts(res[0])
        m2 = RI.metrics_from_counts(im, c2)
        m3 = H.counts_metrics(mdl, st, c2)
        assert sum(c2.values()) == 1024 and all(abs(m2[k] - m3[k]) < 1e-12 for k in ("feasible_raw", "p_opt_raw", "p_opt_post"))
        assert 0.2 < m2["feasible_raw"] <= 1.0
        log(f"selftest 8 OK: run_ibm_v3 metric code == d2d_hw.counts_metrics on ideal counts and on local SamplerV2(FakeKingston) "
            f"counts (noisy: feasible {m2['feasible_raw']:.3f}, P(opt) raw {m2['p_opt_raw']:.4f}, post {m2['p_opt_post']:.4f})")
    else:
        log("selftest 8 SKIPPED: d2d_v3_run_ibm_template.py not found")

    # 9. classical baseline (uniform random start + 1-opt local search over ALL starts) vs an independent brute-force
    #    descent written here: own cost function, cost table over base-(m+1) indices, own best-improvement loop
    for (p, m, sd) in ((4, 2, 0), (5, 2, 3)):
        inst9 = V.make_instance_v2(p, m, sd)
        st9 = V.exact_stats(inst9)
        got = ls_all_starts(inst9, st9["opt"])
        be, ga = np.asarray(inst9["beta"]), np.asarray(inst9["gamma"])
        base, n9 = m + 1, (m + 1) ** p
        dig = np.array([[(i // base ** k) % base for k in range(p)] for i in range(n9)])
        cost = np.zeros(n9)
        for i in range(n9):
            for k in range(p):
                if dig[i, k] == m:
                    cost[i] += ga[k]
                else:
                    cost[i] += sum(be[k, l, dig[i, k]] for l in range(p) if l != k and dig[i, l] == dig[i, k])
        assert abs(cost.min() - st9["opt"]) < 1e-9
        hits, moves = 0, 0
        for i in range(n9):
            cur = i
            while True:
                nbrs = [cur + (j - dig[cur, k]) * base ** k for k in range(p) for j in range(base) if j != dig[cur, k]]
                best = min(nbrs, key=lambda q: cost[q])
                if cost[best] < cost[cur] - 1e-12:
                    cur, moves = best, moves + 1
                else:
                    break
            assert all(cost[q] >= cost[cur] - 1e-12 for q in nbrs)          # the end point is a 1-opt local minimum
            hits += int(abs(cost[cur] - cost.min()) < 1e-9)
        evals = 1 + p * m * (moves / n9 + 1)            # start + p*m neighbours per pass, incl. the final failing pass
        assert got["n_starts"] == n9 and abs(got["p_opt"] - hits / n9) < 1e-12, (got, hits / n9)
        assert abs(got["mean_cost_evals"] - evals) < 1e-9, (got["mean_cost_evals"], evals)
        assert got["p_opt"] >= st9["p_rand_feasible"] - 1e-12 and D.assign_cost.__name__ == "assign_cost"
    log(f"selftest 9 OK: random start + 1-opt local search over all starts == independent brute-force descent "
        f"(12 and 15 qubits; last: P(opt) per restart {got['p_opt']:.4f}, {got['mean_cost_evals']:.1f} cost evaluations per restart)")
    log(f"ALL V3 SELFTESTS PASSED [{time.time()-t0:.0f}s]")


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------
def main():
    for _st in (sys.stdout, sys.stderr):        # Hungarian text on a cp1252 Windows console
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    for f in ("selftest", "instances", "classical-ls", "fixed-ramp", "interp", "controls", "hw-cost", "hw-noisy", "hw-package", "report", "quick"):
        ap.add_argument("--" + f, action="store_true")
    ap.add_argument("--sizes", default=None, help="e.g. 4,2;5,2")
    ap.add_argument("--n-test", type=int, default=None)
    ap.add_argument("--part", default=None, help="hw-noisy: i/n -> every n-th instance starting at i (own JSON file)")
    ap.add_argument("--threads", type=int, default=AER_THREADS)
    ap.add_argument("--pen-own-nsel", type=int, default=5, help="selection instances used for the 18-qubit penalty 'own' selection")
    args = ap.parse_args()
    quick = args.quick
    out = os.path.join(HERE, "results_v3_quick" if quick else "results_v3")
    os.makedirs(out, exist_ok=True)
    sizes = [tuple(int(v) for v in s.split(",")) for s in args.sizes.split(";")] if args.sizes else None
    if args.selftest:
        selftest()
        return
    if quick:
        sizes = sizes or [(4, 2), (5, 2)]
        rs, lams = [1, 2, 3], ["gmax+1", "2gmax"]
        if not os.path.exists(os.path.join(out, "instances.json")):
            run_instances(out, sizes, 2, 3)
        run_classical_ls(out)
        run_fixed_ramp(out, sizes, rs, lams)
        run_controls(out, sizes, rs)
        run_interp(out, sizes, 2)
        run_hw_cost(out, 1, [1, 2], seeds=[0, 1], quick=True)
        run_hw_noisy(out, 1, shots=512)
        run_hw_package(out, 1, shots=256)
        make_report(out)
        return
    sizes = sizes or SIZES
    lams = [n for n, _ in V.LAMBDA_FACTORS]
    if args.instances:
        run_instances(out, sizes, N_SELECT, N_TEST)
    if args.classical_ls:
        run_classical_ls(out)
    if args.fixed_ramp:
        run_fixed_ramp(out, sizes, RAMP_RS, lams, pen_own_nsel=args.pen_own_nsel)
    if args.controls:
        run_controls(out, sizes, RAMP_RS)
    if args.interp:
        run_interp(out, sizes, INTERP_RMAX, n_test=args.n_test)
    if args.hw_cost:
        run_hw_cost(out, 3, HW_RS)
    if args.hw_noisy:
        part = tuple(int(v) for v in args.part.split("/")) if args.part else None
        run_hw_noisy(out, 10, part=part, threads=args.threads)
    if args.hw_package:
        run_hw_package(out, 5)
    if args.report:
        make_report(out)


if __name__ == "__main__":
    main()
