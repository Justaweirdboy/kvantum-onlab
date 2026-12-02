"""olcso_kevero: olcsobb kenyszermegorzo kevero a teljes modellen (T(4,4), binaris kod, 12 qubit).

Csak importal (teljes_modell/tm_core, tm_noisy, tm_noisy2; kodolas_8q/enc8, noisy8), semmit nem modosit; ide ir.
Egy folyamat, egy szal (OMP/OPENBLAS/MKL/AER = 1).

Keverok a par-regiszteren (3 szint: ch0 = |10>, ch1 = |01>, elutasitas = |00>; a |11> nem nepesul):
  seq    : a tm1 c-kar keveroje (3 szintu XY-gyuru szorzata, egy 2q unitary, 3 CZ)
  star2  : Ta(b) * Tb(b), ket kulon 2q kapu, mindketto |11>-fazis = pi -> 1+1 CZ
  alt1   : retegenkent felvaltva Ta (l paros) / Tb (l paratlan), 1 CZ
  Ta(b)  = exp(2ib (|00><10| + h.c.)), Tb(b) = exp(2ib (|00><01| + h.c.)) a 3 szintu alteren
A felhasznaloi qubitek keveroje (rx(-4b)) es a koltsegreteg valtozatlan (C.circ_c).
"""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402

for _v in ("AER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import math  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.abspath(os.path.join(HERE, "..", "teljes_modell"))
sys.path.insert(0, TM)
import tm_core as C  # noqa: E402
from tm_core import E, V3, load_json, save_json  # noqa: E402
import tm_noisy as TN  # noqa: E402

MODEL = "T4_4"
SEEDS = list(range(10))
REF, CH0, CH1 = 2, 0, 1          # a KMSim 3 szintu sorrendje: (ch0, ch1, elutasitas); E._C_IDX = {0: 1, 1: 2, 2: 0}
KINDS = ("seq", "star2", "alt1")


def _edge(i, j):
    A = np.zeros((3, 3))
    A[i, j] = A[j, i] = 1.0
    return A


def T3(b, ch):
    """2 szintu forgatas elutasitas <-> ch a 3 szintu alteren: exp(2ib sigma_x) (mint _seq_mixer egy ele)"""
    M = np.eye(3, dtype=complex)
    M[REF, REF] = M[ch, ch] = math.cos(2 * b)
    M[REF, ch] = M[ch, REF] = 1j * math.sin(2 * b)
    return M


def mixer3_list(kind, b, layer):
    """a regiszterre egymas utan alkalmazott 3x3 matrixok listaja"""
    if kind == "seq":
        return [C._seq_mixer(3, b)]
    if kind == "star2":
        return [T3(b, CH0), T3(b, CH1)]
    if kind == "alt1":
        return [T3(b, CH0 if layer % 2 == 0 else CH1)]
    if kind == "starx":                      # pontos (nem Trotter) elutasitas-kozepu csillag, 2 CZ (|11> fazis 0)
        from scipy.linalg import expm
        return [expm(2j * b * (_edge(REF, CH0) + _edge(REF, CH1)))]
    raise ValueError(kind)


def mixer3(kind, b, layer):
    M = np.eye(3, dtype=complex)
    for X in mixer3_list(kind, b, layer):
        M = X @ M
    return M


def gates4(kind, b, layer):
    """[(4x4 unitary, label)] a 2 qubites megvalositas; a |11> fazisa pi az egyatmenetes kapuknal (1 CZ), 0 a seq-nel"""
    ph = 0.0 if kind in ("seq", "starx") else math.pi
    return [(E.mixer4(X, ph), f"{kind}{i}") for i, X in enumerate(mixer3_list(kind, b, layer))]


def circ(inst, x, kind="seq", cost=True, mix=True):
    """C.circ_c masa, cserelheto par-keverovel; cost/mix=False: a reszek elhagyasa (csak a CZ-bontashoz)."""
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import UnitaryGate
    n, p = inst["n"], inst["p"]
    r = len(x) // 2
    _, hz, J = C._ising_scale(*C.qubo_bin(inst))[0]
    sa = C.scale_a(inst)
    qc = QuantumCircuit(C.bin_qubits(n, p))
    for i in range(n):
        qc.h(i)
    for k in range(p):
        E.init_uniform3(qc, n + 2 * k, n + 2 * k + 1)
    for l in range(r):
        if cost:
            C._cost_layer(qc, hz, J, float(x[l]), sa)
        b = float(x[r + l])
        for i in range(n):
            qc.rx(-4 * b, i)
        if mix:
            for U, lab in gates4(kind, b, l):
                G = UnitaryGate(U, label=lab)
                for k in range(p):
                    qc.append(G, [n + 2 * k, n + 2 * k + 1])
    return qc


class KMSimK(C.KMSim):
    """C.KMSim, a par-regiszter keverője cserelheto (a felhasznaloi keverő valtozatlan)."""

    def __init__(self, inst, st=None, kind="seq"):
        super().__init__(inst, st)
        self.kind = kind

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
                t = V3._apply_axes(C._seq_mixer(self.m, b), t, 1, n)
            if p:
                t = V3._apply_axes(mixer3(self.kind, b, l), t, 1 + n, p)
            psi = t.reshape(B, self.N)
        return psi.real ** 2 + psi.imag ** 2


def layout_c():
    return load_json(os.path.join(TM, "noisy2", "layouts.json"))[f"{MODEL}|c"]["layout"]


def layout_d():
    return load_json(os.path.join(TM, "noisy2", "layouts.json"))[f"{MODEL}|d"]["layout"]


def cz_ring(qc, layout, seeds=SEEDS):
    t, bs, czs = V3.transpile_pinned_all(V3.with_measure(qc), TN.tgt12(), layout, seeds)
    return t, int(min(czs)), czs, int(bs)


def cz_free(qc, seeds=SEEDS):
    """minden-mindennel csatolas (utvonalazas nelkul), ugyanazzal a bazissal"""
    from qiskit import transpile
    best = None
    for s in seeds:
        t = transpile(qc, basis_gates=["cz", "rz", "sx", "x"], optimization_level=3, seed_transpiler=s)
        cz = int(t.count_ops().get("cz", 0))
        best = cz if best is None else min(best, cz)
    return best
