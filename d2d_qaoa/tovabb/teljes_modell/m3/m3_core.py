"""m = 3 teljes modell, binaris kodolas (2026-12-01, m3 vizsgalat). A kozos fajlokat csak importalja, nem modositja.

Kodolas (qubitrend little-endian, mint D.all_bits):
  felhasznalo i -> qubitek (2i, 2i+1) = (a, b); csatorna 0 = (1,0), 1 = (0,1), 2 = (0,0); (1,1) TILTOTT
      (ugyanaz a kod, mint az m = 2-es par E.ENC['bin']-je, a REF szerepet itt a 2. csatorna kapja)
  par k -> qubitek (2n+2k, 2n+2k+1); csatorna 0 = (1,0), 1 = (0,1), 2 = (1,1), elutasitas = (0,0); MIND a 4 kod ervenyes
Koltseg: a tm_core.all_costs_full (m altalanos) ugyanaz a fuggveny; a binaris polinom a felhasznaloi indikatorok affin
alakjabol (a, b, 1-a-b; a tiltott kodon ez az affin kiterjesztes) es a par-indikatorok szorzatalakjabol all (fok <= 4).
Karok:
  c3 (KM): felhasznalo init_uniform3 + 3 szintu soros gyurukeverő (E.mixer4(_seq_mixer(3, b))), par |++> + rx(-4b) qubitenkent;
           koltseg a one-hot KM skalajaval (tm_core.scale_a, mint m = 2-n)
  d3 (buntetotagos): minden qubit |+>, rx(-2b); koltseg + lam * sum_i a_i b_i, a teljes Walsh-polinom legnagyobb |egyutthatojaval normalva
"""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402

for _v in ("AER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import math  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, TM)
import tm_core as C  # noqa: E402
from tm_core import D, E, V3, load_json, save_json, tlog  # noqa: E402,F401

M3 = 3
SIZES3 = {"T2_2": (2, 2), "T2_3": (2, 3), "T3_2": (3, 2), "T2_4": (2, 4), "T3_3": (3, 3), "T4_2": (4, 2),
          "L4": (0, 4), "L5": (0, 5), "L6": (0, 6)}
U_CODE = {0: (1, 0), 1: (0, 1), 2: (0, 0)}
P_CODE = {0: (1, 0), 1: (0, 1), 2: (1, 1), 3: (0, 0)}
_PV = {(1, 0): 0, (0, 1): 1, (1, 1): 2, (0, 0): 3}


def nq3(n, p):
    return 2 * n + 2 * p


def uq(i):
    return 2 * i, 2 * i + 1


def pq(n, k):
    return 2 * n + 2 * k, 2 * n + 2 * k + 1


# ----------------------------------------------------------------------------------------------
# diagonalok
# ----------------------------------------------------------------------------------------------
_DC = {}


def decode(n, p):
    """(uval (N, n) -1 = tiltott, pval (N, p), pen (N,) = tiltott felhasznaloi kodok szama)"""
    k = (n, p)
    if k not in _DC:
        nq = nq3(n, p)
        bits = D.all_bits(nq).astype(np.int64)
        uval = np.zeros((2 ** nq, n), dtype=np.int64)
        for i in range(n):
            a, b = bits[:, 2 * i], bits[:, 2 * i + 1]
            uval[:, i] = np.where(a & b, -1, np.where(a, 0, np.where(b, 1, 2)))
        pval = np.zeros((2 ** nq, p), dtype=np.int64)
        lut = np.array([3, 0, 1, 2])            # index a + 2b: 00 -> elut., 10 -> 0, 01 -> 1, 11 -> 2
        for kk in range(p):
            a, b = bits[:, 2 * n + 2 * kk], bits[:, 2 * n + 2 * kk + 1]
            pval[:, kk] = lut[a + 2 * b]
        pen = (uval < 0).sum(1).astype(np.int16)
        _DC[k] = (bits, uval, pval, pen)
    return _DC[k]


def cost_diag3(inst):
    """a koltsegpolinom erteke minden bitsztringen (ervenyesen = all_costs_full; tiltott felhasznaloi kodon affin kiterjesztes)"""
    n, p, m = inst["n"], inst["p"], inst["m"]
    assert m == M3
    alpha, beta, gamma = inst["alpha"], inst["beta"], inst["gamma"]
    bits, uval, pval, pen = decode(n, p)
    N = len(bits)
    Iu = []
    for i in range(n):
        a, b = bits[:, 2 * i].astype(float), bits[:, 2 * i + 1].astype(float)
        Iu.append([a, b, 1.0 - a - b])
    Ip = [[(pval[:, k] == j).astype(float) for j in range(m + 1)] for k in range(p)]
    c = np.zeros(N)
    for k in range(p):
        c += gamma[k] * Ip[k][m]
        for l in range(k + 1, p):
            for j in range(m):
                B = beta[k, l, j] + beta[l, k, j]
                if B != 0:
                    c += B * Ip[k][j] * Ip[l][j]
    for i in range(n):
        for k in range(p):
            for j in range(m):
                if alpha[i, k, j] != 0:
                    c += alpha[i, k, j] * Iu[i][j] * Ip[k][j]
    return c


def walsh(diag):
    """diag(x) = sum_S w[S] prod_{i in S} z_i, z_i = 1 - 2 x_i (S bitmaszk, little-endian)"""
    w = np.array(diag, dtype=float)
    h = 1
    N = len(w)
    while h < N:
        w = w.reshape(-1, 2, h)
        a, b = w[:, 0, :].copy(), w[:, 1, :].copy()
        w[:, 0, :], w[:, 1, :] = a + b, a - b
        w = w.reshape(N)
        h *= 2
    return w / N


def terms_of(diag, nq, tol=1e-9):
    """[(qubit-tuple, egyutthato)] a nem-konstans Walsh-tagokra"""
    w = walsh(diag)
    out = []
    for S in range(1, len(w)):
        if abs(w[S]) > tol:
            out.append((tuple(i for i in range(nq) if (S >> i) & 1), float(w[S])))
    return out, float(w[0])


def poly_scale(terms):
    return max(abs(c) for _, c in terms)


def bin3_index(inst, X):
    """hozzarendelesek (K, n+p) -> bitindex"""
    n, p = inst["n"], inst["p"]
    X = np.asarray(X, dtype=np.int64)
    idx = np.zeros(len(X), dtype=np.int64)
    for i in range(n):
        ca = np.array([U_CODE[v][0] for v in range(3)])[X[:, i]]
        cb = np.array([U_CODE[v][1] for v in range(3)])[X[:, i]]
        idx += (ca << (2 * i)) + (cb << (2 * i + 1))
    for k in range(p):
        ca = np.array([P_CODE[v][0] for v in range(4)])[X[:, n + k]]
        cb = np.array([P_CODE[v][1] for v in range(4)])[X[:, n + k]]
        idx += (ca << (2 * n + 2 * k)) + (cb << (2 * n + 2 * k + 1))
    return idx


# ----------------------------------------------------------------------------------------------
# buntetotagos (d3) modell es szimulator
# ----------------------------------------------------------------------------------------------
class Bin3Base:
    def __init__(self, inst):
        n, p = inst["n"], inst["p"]
        self.inst, self.nq = inst, nq3(n, p)
        self.cost = cost_diag3(inst)
        self.pen = decode(n, p)[3]
        self.feas = self.pen == 0

    def model(self, lam):
        diag = self.cost + (lam or 0.0) * self.pen
        terms, const = terms_of(diag, self.nq)
        return dict(n=self.nq, enc="bin3", lam=lam, terms=terms, const=const, scale=poly_scale(terms), diag=diag,
                    truecost=self.cost, feas=self.feas)

    def sim(self, lam, st):
        return C.PenSim(self.model(lam), st, bin3_index(self.inst, st["opt_assignments"]))


def lam_ok(inst, lam, st):
    """a buntetett minimum ervenyes es optimalis-e (az affin kiterjesztes miatt nem automatikus)"""
    b = Bin3Base(inst)
    d = b.cost + lam * b.pen
    mn = d.min()
    arg = np.flatnonzero(np.isclose(d, mn))
    return dict(feasible_min=bool(b.feas[arg].all()), min_equals_opt=bool(np.isclose(mn, st["opt"])))


# ----------------------------------------------------------------------------------------------
# KM (c3) szimulator: a KMSim ervenyes-alteres tenzora; a par-keverő rx(-4b) x rx(-4b) az ertekbazisban
# ----------------------------------------------------------------------------------------------
def _rx(theta):
    c, s = math.cos(theta / 2), math.sin(theta / 2)
    return np.array([[c, -1j * s], [-1j * s, c]])


def pair_mixer_value(b):
    """rx(-4b) mindket par-qubiten, ertekbazisban (0, 1, 2, elut.); a kod-index a + 2b"""
    R = _rx(-4 * b)
    U = np.kron(R, R)                     # index: b-bit * 2 + a-bit (kron(R_b, R_a))
    idx = [1, 2, 3, 0]                    # ertek -> kodindex a + 2b
    return U[np.ix_(idx, idx)]


class KM3Sim(C.KMSim):
    def __init__(self, inst, st=None):
        assert inst["m"] == M3
        super().__init__(inst, st)
        self.bit_index_bin3 = bin3_index(inst, self.A)

    def evolve(self, G, betas, kind="seq", sign=1):
        G = np.atleast_2d(G)
        B = G.shape[0]
        n, p = self.n, self.p
        psi = np.full((B, self.N), 1 / math.sqrt(self.N), dtype=complex)
        shape = (B,) + self.shape
        for l in range(len(betas)):
            b = sign * betas[l]
            psi = psi * np.exp(-1j * G[:, l:l + 1] * self.cu[None, :])[:, self.cinv]
            t = psi.reshape(shape)
            if n:
                t = V3._apply_axes(C._seq_mixer(3, b), t, 1, n)
            if p:
                t = V3._apply_axes(pair_mixer_value(b), t, 1 + n, p)
            psi = t.reshape(B, self.N)
        return psi.real ** 2 + psi.imag ** 2


# ----------------------------------------------------------------------------------------------
# aramkorok
# ----------------------------------------------------------------------------------------------
def _gadget(qc, S, theta):
    """exp(-i theta/2 Z_S) letra-CX-szel"""
    if len(S) == 1:
        qc.rz(theta, S[0])
        return
    if len(S) == 2:
        qc.rzz(theta, S[0], S[1])
        return
    for a, b in zip(S[:-1], S[1:]):
        qc.cx(a, b)
    qc.rz(theta, S[-1])
    for a, b in reversed(list(zip(S[:-1], S[1:]))):
        qc.cx(a, b)


def poly_layer(qc, terms, g, scale):
    for S, c in sorted(terms, key=lambda t: (len(t[0]), t[0])):
        _gadget(qc, list(S), 2 * g * c / scale)


def circ_c3(inst, x):
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import UnitaryGate
    n, p = inst["n"], inst["p"]
    nq = nq3(n, p)
    r = len(x) // 2
    terms, _ = terms_of(cost_diag3(inst), nq)
    sa = C.scale_a(inst)
    qc = QuantumCircuit(nq)
    for i in range(n):
        E.init_uniform3(qc, *uq(i))
    for k in range(p):
        qc.h(list(pq(n, k)))
    for l in range(r):
        poly_layer(qc, terms, float(x[l]), sa)
        b = float(x[r + l])
        if n:
            U = UnitaryGate(E.mixer4(C._seq_mixer(3, b)), label="mix3")
            for i in range(n):
                qc.append(U, list(uq(i)))
        for k in range(p):
            for q in pq(n, k):
                qc.rx(-4 * b, q)
    return qc


def circ_d3(inst, x, lam):
    from qiskit import QuantumCircuit
    mod = Bin3Base(inst).model(lam)
    nq = mod["n"]
    r = len(x) // 2
    qc = QuantumCircuit(nq)
    qc.h(range(nq))
    for l in range(r):
        poly_layer(qc, mod["terms"], float(x[l]), mod["scale"])
        for q in range(nq):
            qc.rx(-2 * float(x[r + l]), q)
    return qc


# ----------------------------------------------------------------------------------------------
# peldanyok (a tm_core.select_instances_full m-altalanos; ide ir)
# ----------------------------------------------------------------------------------------------
def ensure_instances3(path, sizes, n_sel=10, n_test=30):
    data = load_json(path) if os.path.exists(path) else dict(
        config=dict(generator="tm_core.make_instance_full, m = 3", seed_start=C.SEED_START, n_select=n_sel, n_test=n_test,
                    filter=f"megtartva, ha a moho nem optimalis es p_rand_feasible <= {C.P_RAND_MAX}",
                    split="seed-sorrendben az elso n_select megtartott kivalaszto, a kovetkezo n_test teszt"),
        filter_log=[], instances=[])
    for key in sizes:
        if any(f["size"] == key for f in data["filter_log"]):
            continue
        n, p = SIZES3[key]
        insts, fl = C.select_instances_full(n, p, M3, n_sel, n_test, size=key)
        data["filter_log"].append(fl)
        data["instances"].extend(insts)
        save_json(path, data)
        tlog(f"m3 instances {key}: tried {fl['tried']}, kept {fl['kept']} (rej greedy {fl['rej_greedy_optimal']}, p_rand {fl['rej_p_rand']})")
    return data


def get_set3(path, size, role, n=None):
    d = load_json(path)
    rows = [x for x in d["instances"] if x["size"] == size and x["role"] == role]
    rows = rows[:n] if n else rows
    return [(C.inst_from_json(x), x["exact"]) for x in rows]
