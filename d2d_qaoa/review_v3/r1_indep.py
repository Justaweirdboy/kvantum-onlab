"""Independent reproduction of headline P(opt) values. Does NOT import d2d_* modules.
Builds every circuit from the raw instance data (beta, gamma) with different gate primitives than d2d_v3:
  - W state via StatePreparation (not the cry/cx ladder)
  - cost layer via p / cp phase gates on the QUBO (not rz / rzz on the Ising form)
  - sequential mixer via XXPlusYYGate(-4 beta) (not rxx/ryy)
  - exact mixer via expm of the 8x8 Pauli Hamiltonian (not the fitted line circuit)
and simulates with Aer statevector. Compares with results_v3/fixed_ramp.json and controls.json."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "8"
import ctypes, json, math, sys
import numpy as np
if os.name == "nt":
    k = ctypes.windll.kernel32
    k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000)
from scipy.linalg import expm
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import StatePreparation, XXPlusYYGate, UnitaryGate
from qiskit_aer import AerSimulator

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results_v3")
J = lambda f: json.load(open(os.path.join(R, f), encoding="utf-8"))
idata, sel, fr, cr = J("instances.json"), J("ramp_selection.json"), J("fixed_ramp.json")["rows"], J("controls.json")["rows"]
aer = AerSimulator(method="statevector", max_parallel_threads=8)

# --- sign convention, from scratch
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); I2 = np.eye(2)
def op(P, q, n=3):
    m = np.array([[1.0]])
    for i in reversed(range(n)):       # little endian: qubit 0 is the least significant
        m = np.kron(m, P if i == q else I2)
    return m
HXY = sum(op(X, a) @ op(X, b) + op(Y, a) @ op(Y, b) for a, b in [(0, 1), (1, 2), (2, 0)])
w = np.zeros(8); w[[1, 2, 4]] = 1 / math.sqrt(3)
ev = np.linalg.eigvalsh(-HXY)
print("spectrum of -sum_ring(XX+YY), 3 qubits:", np.round(ev, 6))
print("  <W|H_M|W> =", round(float(w @ (-HXY) @ w).real, 6), " min eigenvalue (all sectors) =", round(ev.min(), 6))
onehot = [1, 2, 4]
print("  one-hot block eigenvalues:", np.round(np.linalg.eigvalsh((-HXY)[np.ix_(onehot, onehot)]), 6))


def qubo(inst, lam=None):
    p, m = inst["p"], inst["m"]; s = m + 1; n = p * s
    b, g = np.array(inst["beta"]), np.array(inst["gamma"])
    h = np.zeros(n); Q = np.zeros((n, n))
    for k in range(p):
        h[k * s + m] += g[k]
        for l in range(k + 1, p):
            for j in range(m):
                Q[k * s + j, l * s + j] += b[k, l, j] + b[l, k, j]
    if lam is not None:
        for k in range(p):
            for j in range(s):
                h[k * s + j] -= lam
                for j2 in range(j + 1, s):
                    Q[k * s + j, k * s + j2] += 2 * lam
    Qs = Q + Q.T
    hz = -(h / 2 + Qs.sum(1) / 4)
    scale = max(np.abs(hz).max(), np.abs(Q).max() / 4)
    return h, Q, scale


def true_cost_table(inst):
    """feasible mask and true cost for every basis index, straight from the definition of the problem."""
    p, m = inst["p"], inst["m"]; s = m + 1; n = p * s
    b, g = np.array(inst["beta"]), np.array(inst["gamma"])
    idx = np.arange(2 ** n)
    bits = ((idx[:, None] >> np.arange(n)) & 1).reshape(-1, p, s)
    feas = (bits.sum(2) == 1).all(1)
    a = bits.argmax(2)                      # option of each pair (valid only where feasible)
    c = np.zeros(len(idx))
    for k in range(p):
        c += np.where(a[:, k] == m, g[k], 0.0)
        for l in range(p):
            if l != k:
                same = (a[:, k] == a[:, l]) & (a[:, k] < m)
                c += np.where(same, b[k, l, np.minimum(a[:, k], m - 1)], 0.0)
    return feas, c


def circuit(inst, method, dg, db, r, lam=None, sign=1):
    p, m = inst["p"], inst["m"]; s = m + 1; n = p * s
    h, Q, scale = qubo(inst, lam if method == "pen" else None)
    qc = QuantumCircuit(n)
    if method == "pen":
        qc.h(range(n))
    else:
        amp = np.zeros(2 ** s); amp[[1 << j for j in range(s)]] = 1 / math.sqrt(s)
        for k in range(p):
            qc.append(StatePreparation(amp), range(k * s, (k + 1) * s))
    for l in range(1, r + 1):
        gam = dg * (l - 0.5) / r
        bet = sign * db * (1 - (l - 0.5) / r)
        for i in range(n):
            if h[i] != 0:
                qc.p(-gam * h[i] / scale, i)
        for a in range(n):
            for c in range(a + 1, n):
                if Q[a, c] != 0:
                    qc.cp(-gam * Q[a, c] / scale, a, c)
        if method == "pen":
            for i in range(n):
                qc.rx(-2 * bet, i)
        elif method == "cp_seq":
            for k in range(p):
                for (a, c) in [(0, 1), (1, 2), (2, 0)]:
                    qc.append(XXPlusYYGate(-4 * bet, 0.0), [k * s + a, k * s + c])
        else:
            U = UnitaryGate(expm(1j * bet * HXY))
            for k in range(p):
                qc.append(U, range(k * s, (k + 1) * s))
    return qc


def popt(inst, qc):
    feas, c = true_cost_table(inst)
    q = qc.copy(); q.save_probabilities()
    pr = aer.run(transpile(q, aer, optimization_level=0)).result().data(0)["probabilities"]
    opt = c[feas].min()
    return float(pr[feas & np.isclose(c, opt)].sum()), float(pr[feas].sum()), opt


def lam_of(inst, name):
    gmax = max(inst["gamma"])
    return {"gmax+1": gmax + 1, "1.5gmax": 1.5 * gmax, "2gmax": 2 * gmax, "3gmax": 3 * gmax}[name]


maxdiff = 0.0
for size, picks in (((4, 2), [0, 7, 19]), ((5, 2), [0, 11]), ((6, 2), [0, 23])):
    tests = [i for i in idata["instances"] if (i["p"], i["m"]) == size and i["role"] == "test"]
    for ti in picks:
        inst = tests[ti]
        for method in ("cp_seq", "cp_exact", "pen"):
            for r in (4, 12):
                if method == "pen" and size == (6, 2) and r == 12:
                    pass
                e = sel["entries"][f"{method}|4,2|{r}"]
                lam = lam_of(inst, e["lam_name"]) if method == "pen" else None
                mine, feasm, opt = popt(inst, circuit(inst, method, e["dg"], e["db"], r, lam))
                row = next(x for x in fr if (x["p"], x["m"]) == size and x["seed"] == inst["seed"] and x["method"] == method
                           and x["select"] == "sel12" and x["r"] == r)
                d = abs(mine - row["p_opt"]); maxdiff = max(maxdiff, d)
                assert abs(opt - inst["exact"]["opt"]) < 1e-9
                print(f"({size[0]},{size[1]}) seed {inst['seed']} {method:8s} r={r:2d}: independent P(opt)={mine:.6f} feasible={feasm:.4f} | "
                      f"v3 JSON P(opt)={row['p_opt']:.6f} feasible={row['feasible']:.4f} | diff {d:.1e}")
                sys.stdout.flush()
        # wrong-sign control, cp_seq r=4
        e = sel["entries"]["cp_seq|4,2|4"]
        mine, _, _ = popt(inst, circuit(inst, "cp_seq", e["dg"], e["db"], 4, sign=-1))
        row = next(x for x in cr if (x["p"], x["m"]) == size and x["seed"] == inst["seed"] and x["method"] == "cp_seq"
                   and x["control"] == "wrong_sign" and x["r"] == 4)
        d = abs(mine - row["p_opt"]); maxdiff = max(maxdiff, d)
        print(f"({size[0]},{size[1]}) seed {inst['seed']} wrong-sign cp_seq r=4: independent {mine:.6f} | v3 JSON {row['p_opt']:.6f} | diff {d:.1e}")
print("MAX ABS DIFF over all checks:", maxdiff)
