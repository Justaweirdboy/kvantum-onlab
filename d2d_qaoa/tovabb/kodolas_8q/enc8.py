"""Kompakt, regiszterenként 2 qubites kódolások a D2D csatornakiosztásra (p = 4, m = 2 -> 8 qubit).

Csak helyi számítás; a projekt meglévő fájljait csak olvassa (import), írni csak ebbe a mappába ír.

Kódolások (k. regiszter: a = 2k., b = 2k+1. qubit; qubit i = az egész index i. bitje, little-endian, mint D.all_bits):
  'bin'  : ch0 = (a=1,b=0), ch1 = (0,1), elutasítás = (0,0); tiltott (1,1).       -> (b) és (c)
  'dw'   : domain-wall, d0 = a = [v>=1], d1 = b = [v>=2]: ch0 = (0,0), ch1 = (1,0), elutasítás = (1,1); tiltott (0,1).  -> (d)
  'binB' : a 'dw' képe az a-qubit X-tükrözésével: ch0 = (1,0), ch1 = (0,0), elutasítás = (0,1); tiltott (1,1).
Három pont a négyzet csúcsain affin független, ezért minden opció-indikátor affin a két bitben, a költség (indikátorok
szorzata KÜLÖNBÖZŐ regiszterek között) kvadratikus. A tiltott csúcs költsége az affin kiterjesztés; a büntetőtag
lam * (a tiltott csúcs literálszorzata), szintén kvadratikus.

Szimulátorok:
  Pen8  : büntetőtagos QAOA a teljes 2^8 térben, |+>^8, keverő exp(+i beta sum X) (a v3-konvenció, mint Pen3)
  (c)   : a kényszermegőrző 3 szintű keverő az érvényes altéren ugyanaz a 3x3 mátrix, mint a one-hot KM-é
          (CP3.mixer(beta,'seq')), a költség az érvényes állapotokon azonos -> ideálisan a CP3 pontos;
          a 8 qubites áramkört a selftest a CP3-mal szemben ellenőrzi.
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import json  # noqa: E402
import math  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))          # d2d_qaoa/
sys.path.insert(0, ROOT)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402

N8 = 8
P_, M_ = 4, 2
REF = 2                      # az elutasítás opcióindexe (= m)
ENC = {
    "bin": {0: (1, 0), 1: (0, 1), REF: (0, 0)},
    "dw": {0: (0, 0), 1: (1, 0), REF: (1, 1)},
    "binB": {0: (1, 0), 1: (0, 0), REF: (0, 1)},
}
LAM_FACTORS = [0.5, 0.75, 1.0, "gmax+1", 1.25, 1.5, 2.0, 2.5, 3.0, 4.0]


def lam_name(f):
    return f if isinstance(f, str) else f"{f:g}gmax"


def lam_value(inst, f):
    gmax = float(np.max(inst["gamma"]))
    return gmax + 1.0 if f == "gmax+1" else float(f) * gmax


def forbidden(enc):
    used = set(ENC[enc].values())
    return [c for c in [(0, 0), (1, 0), (0, 1), (1, 1)] if c not in used][0]


def indicator_affine(enc):
    """{opció: (c0, ca, cb)} úgy, hogy c0 + ca*a + cb*b = [opció] a három érvényes csúcson."""
    codes = ENC[enc]
    A = np.array([[1.0, codes[u][0], codes[u][1]] for u in (0, 1, REF)])
    out = {}
    for i, v in enumerate((0, 1, REF)):
        e = np.zeros(3)
        e[i] = 1.0
        out[v] = np.linalg.solve(A, e)
    return out


def _aff(k, coef):
    """affin függvény a [1, x0..x7] bázison"""
    v = np.zeros(N8 + 1)
    v[0] = coef[0]
    v[1 + 2 * k] += coef[1]
    v[1 + 2 * k + 1] += coef[2]
    return v


def qubo8(inst, enc, lam=None):
    """(const, h, Q) a 8 qubites QUBO-hoz; Q szigorúan felső háromszög. lam=None: büntetőtag nélkül."""
    p, m, beta, gamma = inst["p"], inst["m"], inst["beta"], inst["gamma"]
    assert (p, m) == (P_, M_)
    ind = indicator_affine(enc)
    Mq = np.zeros((N8 + 1, N8 + 1))
    for k in range(p):
        Mq[0] += gamma[k] * _aff(k, ind[REF])
    for k in range(p):
        for l in range(k + 1, p):
            for j in range(m):
                B = beta[k, l, j] + beta[l, k, j]
                if B != 0:
                    Mq += B * np.outer(_aff(k, ind[j]), _aff(l, ind[j]))
    if lam is not None:
        fa, fb = forbidden(enc)
        for k in range(p):
            la = _aff(k, (0.0, 1.0, 0.0)) if fa else _aff(k, (1.0, -1.0, 0.0))
            lb = _aff(k, (0.0, 0.0, 1.0)) if fb else _aff(k, (1.0, 0.0, -1.0))
            Mq += lam * np.outer(la, lb)
    S = Mq + Mq.T
    const = Mq[0, 0]
    h = np.array([S[0, 1 + i] + Mq[1 + i, 1 + i] for i in range(N8)])
    Q = np.zeros((N8, N8))
    for i in range(N8):
        for j in range(i + 1, N8):
            Q[i, j] = S[1 + i, 1 + j]
    return const, h, Q


def decode(enc):
    """bitindex (256) -> (érvényes?, hozzárendelés (4,) vagy -1)"""
    inv = {c: v for v, c in ENC[enc].items()}
    bits = D.all_bits(N8)
    A = np.full((256, P_), -1, dtype=np.int64)
    ok = np.ones(256, bool)
    for k in range(P_):
        for i in range(256):
            c = (int(bits[i, 2 * k]), int(bits[i, 2 * k + 1]))
            if c in inv:
                A[i, k] = inv[c]
            else:
                ok[i] = False
    return ok, A


def code_index(enc, a):
    """hozzárendelés -> 8 bites index"""
    idx = 0
    for k, v in enumerate(a):
        ca, cb = ENC[enc][int(v)]
        idx |= (ca << (2 * k)) | (cb << (2 * k + 1))
    return idx


def model8(inst, enc, lam=None):
    const, h, Q = qubo8(inst, enc, lam)
    c0, h0, Q0 = qubo8(inst, enc, None)
    ic, hz, J = D.to_ising(const, h, Q)
    J = {k: v for k, v in J.items() if abs(v) > 1e-12}
    scale = max(np.abs(hz).max(), max((abs(v) for v in J.values()), default=0.0))
    bits = D.all_bits(N8)
    feas, A = decode(enc)
    return dict(n=N8, enc=enc, lam=lam, qubo=(const, h, Q), ising=(ic, hz, J), scale=scale,
                diag=D.qubo_diag(const, h, Q, bits), truecost=D.qubo_diag(c0, h0, Q0, bits), feas=feas, assign=A)


# ----------------------------------------------------------------------------------------------
# Büntetőtagos szimulátor (a V3.select_ramp_full / sel_metrics interfészével)
# ----------------------------------------------------------------------------------------------
class Pen8:
    def __init__(self, inst, st, enc, lam):
        self.model = model8(inst, enc, lam)
        self.n, self.N, self.lam, self.enc = N8, 256, lam, enc
        self.diag = self.model["diag"]
        self.dn = self.diag / self.model["scale"]
        self.st = st
        feas, c = self.model["feas"], self.model["truecost"]
        self.feas = feas
        self.is_opt = feas & np.isclose(c, st["opt"])
        self.rel = np.where(feas, (c - st["opt"]) / st["opt"], 0.0)
        self.e_w = float(c[feas].mean())
        self._mix = {}

    def mixer(self, beta):
        k = round(float(beta), 12)
        if k not in self._mix:
            u = np.array([[math.cos(beta), 1j * math.sin(beta)], [1j * math.sin(beta), math.cos(beta)]])  # exp(+i b X)
            M = np.array([[1.0 + 0j]])
            for _ in range(N8):
                M = np.kron(M, u)
            self._mix[k] = M
            if len(self._mix) > 4096:
                self._mix.clear()
        return self._mix[k]

    def evolve(self, G, betas, kind=None, sign=1):
        G = np.atleast_2d(G)
        B = G.shape[0]
        psi = np.full((B, self.N), 1 / 16.0, dtype=complex)
        for l in range(len(betas)):
            psi = psi * np.exp(-1j * G[:, l:l + 1] * self.dn[None, :])
            psi = psi @ self.mixer(sign * betas[l]).T
        return psi.real ** 2 + psi.imag ** 2

    def evolve_rows(self, G, Bt):
        """Soronként saját béták: G, Bt (B, r). A keverő qubitenként (2x2), a tenzor tengelyein."""
        G, Bt = np.atleast_2d(G), np.atleast_2d(Bt)
        B = G.shape[0]
        psi = np.full((B,) + (2,) * N8, 1 / 16.0, dtype=complex)
        # a keverő minden qubiten ugyanaz, így a tengelyek sorrendje közömbös
        for l in range(G.shape[1]):
            ph = np.exp(-1j * G[:, l][:, None] * self.dn[None, :]).reshape((B,) + (2,) * N8)
            psi = psi * ph
            c = np.cos(Bt[:, l]).reshape((B,) + (1,) * N8)
            s = 1j * np.sin(Bt[:, l]).reshape((B,) + (1,) * N8)
            for ax in range(1, N8 + 1):
                x0 = np.take(psi, 0, axis=ax)
                x1 = np.take(psi, 1, axis=ax)
                cc, ss = np.take(c, 0, axis=ax), np.take(s, 0, axis=ax)
                psi = np.stack([cc * x0 + ss * x1, ss * x0 + cc * x1], axis=ax)
        psi = psi.reshape(B, self.N)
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


def fast_grid_energy(sims, kind, r, dgs, dbs):
    """A V3._grid_energy gyors megfelelője Pen8-ra (ugyanaz a mennyiség: átlag <H>/<H>_W a dgs x dbs rácson); a teljes rács egy
    kötegben, soronkénti bétával. Más szimulátorra a V3 eredeti függvényét hívja."""
    if not all(isinstance(s, Pen8) for s in sims):
        return _ORIG_GRID(sims, kind, r, dgs, dbs)
    ls = (np.arange(1, r + 1) - 0.5) / r
    dgs, dbs = np.asarray(dgs, float), np.asarray(dbs, float)
    gg, bb = np.meshgrid(dgs, dbs, indexing="ij")
    G = gg.reshape(-1, 1) * ls[None, :]
    Bt = bb.reshape(-1, 1) * (1 - ls)[None, :]
    E = np.zeros(len(G))
    bsz = 256
    for sim in sims:
        for a in range(0, len(G), bsz):
            E[a:a + bsz] += sim.evolve_rows(G[a:a + bsz], Bt[a:a + bsz]) @ sim.diag / sim.e_w
    return (E / len(sims)).reshape(len(dgs), len(dbs))


_ORIG_GRID = V3._grid_energy


def use_fast_grid():
    V3._grid_energy = fast_grid_energy


def penalised_min_valid(inst, enc, lam):
    m = model8(inst, enc, lam)
    i = int(np.argmin(m["diag"]))
    return bool(m["feas"][i]), float(m["diag"].min()), float(m["truecost"][m["feas"]].min())


# ----------------------------------------------------------------------------------------------
# Áramkörök (v3-konvenció)
# ----------------------------------------------------------------------------------------------
def _cost_layer(qc, hz, J, g, scale):
    for i, c in enumerate(hz):
        if abs(c) > 1e-12:
            qc.rz(2 * g * c / scale, i)
    for (a, b), c in J.items():
        qc.rzz(2 * g * c / scale, a, b)


def pen8_circuit(model, x):
    """(b)/(d): H^8, r x [költség, rx(-2 beta)]; x = [gammas, betas]. Mérés nélkül."""
    from qiskit import QuantumCircuit
    r = len(x) // 2
    _, hz, J = model["ising"]
    qc = QuantumCircuit(N8)
    qc.h(range(N8))
    for l in range(r):
        _cost_layer(qc, hz, J, float(x[l]), model["scale"])
        for i in range(N8):
            qc.rx(-2 * float(x[r + l]), i)
    return qc


# (c): a 3 szintű keverő 2 qubites unitére. Opció-sorrend a CP3-ban: [ch0, ch1, ref]; 'bin' kódban az index a + 2b:
_C_IDX = {0: 1, 1: 2, REF: 0}          # ch0 -> |a=1,b=0> = 1, ch1 -> |a=0,b=1> = 2, ref -> |00> = 0; |11> = 3


def mixer4(M3, phase11=0.0):
    U = np.zeros((4, 4), dtype=complex)
    for i in range(3):
        for j in range(3):
            U[_C_IDX[i], _C_IDX[j]] = M3[i, j]
    U[3, 3] = np.exp(1j * phase11)
    return U


def init_uniform3(qc, a, b):
    """(|00> + |a=1,b=0> + |a=0,b=1>)/sqrt(3): ry a b-n, majd b=0 esetén H az a-n (1 CZ a fordítás után)."""
    qc.ry(2 * math.acos(math.sqrt(2.0 / 3.0)), b)
    qc.x(b)
    qc.ch(b, a)
    qc.x(b)


def cp8_circuit(model, x, scale_cp, kind="seq", phase11=0.0, cp3=None):
    """(c): kezdőállapot regiszterenként, r x [költség (a 12 qubites KM skálájával), 2 qubites 3 szintű keverő].
    model: model8(inst,'bin') (büntetőtag nélkül); scale_cp: a CP3.scale (a one-hot KM normálása), így a rámpa azonos."""
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import UnitaryGate
    r = len(x) // 2
    _, hz, J = model["ising"]
    qc = QuantumCircuit(N8)
    for k in range(P_):
        init_uniform3(qc, 2 * k, 2 * k + 1)
    for l in range(r):
        _cost_layer(qc, hz, J, float(x[l]), scale_cp)
        M3 = cp3.mixer(float(x[r + l]), kind)
        U = UnitaryGate(mixer4(M3, phase11), label="mix3")
        for k in range(P_):
            qc.append(U, [2 * k, 2 * k + 1])
    return qc


def with_measure(qc):
    q = qc.copy()
    q.measure_all()
    return q


# ----------------------------------------------------------------------------------------------
# Metrikák 8 qubites eloszlásból (256 elem, index = mért bitek, a k. regiszter a 2k, 2k+1 bit)
# ----------------------------------------------------------------------------------------------
def metrics8(pv, enc, opt_assign):
    feas, _ = decode(enc)
    v = float(pv[feas].sum())
    po = float(pv[code_index(enc, opt_assign)])
    return dict(valid=v, p_opt_raw=po, p_opt_post=po / v if v > 0 else float("nan"))


def counts_to_pv8(counts):
    pv = np.zeros(256)
    tot = 0
    for k, n in counts.items():
        pv[int(k.replace(" ", ""), 2)] += n
        tot += n
    return pv / tot


def load_json(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def save_json(p, d):
    tmp = p + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(d, f, indent=1, ensure_ascii=False, default=float)
    os.replace(tmp, p)


def instances(role, n=None):
    idata = V3.load_instances(os.path.join(ROOT, "results_v3"))
    return V3.insts_of(idata, (4, 2), role, n)


def cp_ramp(r, method="cp_seq"):
    return V3.ramp_entry(os.path.join(ROOT, "results_v3"), method, r)
