"""O3: 3 bites, vakuumos one-hot parkod, csak L(p) (n = 0): elutasitas = 000, j. csatorna = e_j (qubit 3k+j), a tobbi 4 kod tiltott.
O3-pen: |+>, rx(-2b), koltseg + lam * sum_{a<b} x_a x_b paronkent, Walsh-maximummal normalva.
O3-KM: a 4 ervenyes kod egyenletes szuperpozicioja; keverő = a c3 par-keverőjenek (M.pair_mixer_value) 8x8-ba agyazasa; koltseg scale_a-val.
Az O3-KM az ertekbazisban azonos a c3-mal (L(p)-n), tehat idealisan ugyanaz a P(opt) (selftest)."""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m3_core as M  # noqa: E402
from m3_core import C, D, np  # noqa: E402

VAL_IDX = [1, 2, 4, 0]          # ertek (0, 1, 2, elut.) -> 3 bites lokalis index (little-endian)


def nq_o3(p):
    return 3 * p


_DO = {}


def decode_o3(p):
    if p not in _DO:
        bits = D.all_bits(3 * p).astype(np.int64)
        pval = np.zeros((len(bits), p), dtype=np.int64)
        pen = np.zeros(len(bits), dtype=np.int16)
        for k in range(p):
            x = bits[:, 3 * k:3 * k + 3]
            w = x.sum(1)
            pval[:, k] = np.where(w == 0, 3, np.where(w == 1, x.argmax(1), -1))
            pen += (w * (w - 1) // 2).astype(np.int16)
        _DO[p] = (bits, pval, pen)
    return _DO[p]


def cost_diag_o3(inst):
    assert inst["n"] == 0 and inst["m"] == M.M3
    p, m = inst["p"], inst["m"]
    beta, gamma = inst["beta"], inst["gamma"]
    bits = decode_o3(p)[0].astype(float)
    Ip = [[bits[:, 3 * k + j] for j in range(m)] + [1.0 - bits[:, 3 * k:3 * k + 3].sum(1)] for k in range(p)]
    c = np.zeros(len(bits))
    for k in range(p):
        c += gamma[k] * Ip[k][m]
        for l in range(k + 1, p):
            for j in range(m):
                B = beta[k, l, j] + beta[l, k, j]
                if B != 0:
                    c += B * Ip[k][j] * Ip[l][j]
    return c


def o3_index(inst, X):
    X = np.asarray(X, dtype=np.int64)
    idx = np.zeros(len(X), dtype=np.int64)
    for k in range(inst["p"]):
        v = X[:, inst["n"] + k]
        idx += np.where(v < 3, np.left_shift(1, 3 * k + np.minimum(v, 2)), 0)
    return idx


class O3Base:
    def __init__(self, inst):
        self.inst, self.nq = inst, nq_o3(inst["p"])
        self.cost = cost_diag_o3(inst)
        self.pen = decode_o3(inst["p"])[2]
        self.feas = self.pen == 0

    def model(self, lam):
        diag = self.cost + (lam or 0.0) * self.pen
        terms, const = M.terms_of(diag, self.nq)
        return dict(n=self.nq, enc="o3", lam=lam, terms=terms, const=const, scale=M.poly_scale(terms), diag=diag,
                    truecost=self.cost, feas=self.feas)

    def sim(self, lam, st):
        return C.PenSim(self.model(lam), st, o3_index(self.inst, st["opt_assignments"]))


def o3_mixer(b):
    U = np.eye(8, dtype=complex)
    V = M.pair_mixer_value(b)
    U[np.ix_(VAL_IDX, VAL_IDX)] = V
    return U


def o3_init_vec():
    v = np.zeros(8)
    v[VAL_IDX] = 0.5
    return v


def circ_o3pen(inst, x, lam):
    from qiskit import QuantumCircuit
    mod = O3Base(inst).model(lam)
    nq = mod["n"]
    r = len(x) // 2
    qc = QuantumCircuit(nq)
    qc.h(range(nq))
    for l in range(r):
        M.poly_layer(qc, mod["terms"], float(x[l]), mod["scale"])
        for q in range(nq):
            qc.rx(-2 * float(x[r + l]), q)
    return qc


def circ_o3km(inst, x):
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import StatePreparation, UnitaryGate
    p = inst["p"]
    nq = nq_o3(p)
    r = len(x) // 2
    terms, _ = M.terms_of(cost_diag_o3(inst), nq)
    sa = C.scale_a(inst)
    qc = QuantumCircuit(nq)
    for k in range(p):
        qc.append(StatePreparation(o3_init_vec()), [3 * k, 3 * k + 1, 3 * k + 2])
    for l in range(r):
        M.poly_layer(qc, terms, float(x[l]), sa)
        U = UnitaryGate(o3_mixer(float(x[r + l])), label="mix4o3")
        for k in range(p):
            qc.append(U, [3 * k, 3 * k + 1, 3 * k + 2])
    return qc
