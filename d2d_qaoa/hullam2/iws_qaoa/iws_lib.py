"""IWS-QAOA (Bucher et al., arXiv:2604.02083) a 3 allapotu one-hot regiszterekre (k = 3: 2 csatorna + elutasitas).

Csak szimulacio. A projektfajlokat csak importalja (nem modositja), semmit nem kuld be, nem hiv kvantumplatformot.
A szimulator a d2d_scale.Sim kiterjesztese: regiszterenkent sajat torzitas P_l, igy regiszterenkent sajat 3x3 keverő.

Jeloles (cikk -> kod):
  P[l, i]          a torzitas (|W_P> = sum_i sqrt(P_i)|e_i>), alak (p, 3)
  q_ij = P_i/(P_i+P_j)
  H_ij(q)          2x2 blokk [[1-2q, -2 sqrt(q(1-q))], [-2 sqrt(q(1-q)), 2q-1]] a (e_i, e_j) bazison
  Hs_ij(q)         a skalazott blokk (III.2.3): (H+I)/s - I, s = 2 sqrt(q(1-q)); a csatolas -1 marad
  H_P              (1/(k-1)) sum_{i<j} H_ij(q_ij)       (Eq. 12)
Soros (Trotter) keverő, mint a projektben: U(b) = prod_{(i,j) in gyuru} exp(-i 2b Hs_ij(q_ij)).
P egyenletes -> q = 1/2 -> Hs = H = -sigma_x -> exp(+2ib sigma_x): pontosan a projekt Sim.mixer(b)-je.
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"                         # a gepen mas ugynokok is futnak: 1 szal / folyamat
sys.dont_write_bytecode = True                   # ne irjunk __pycache__-t a projektmappakba

import math  # noqa: E402
import itertools  # noqa: E402

import numpy as np  # noqa: E402

PROJ = r"C:\Users\Laszlo\kvantum-onlab\d2d_qaoa"
sys.path.insert(0, PROJ)
import d2d_scale as S  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_qaoa as D  # noqa: E402

K = 3
EDGES = D.ring_edges(K)          # [(0,1),(1,2),(2,0)], ugyanaz a sorrend, mint a projekt Sim.mixer-ben


# ------------------------------------------------------------------ cikk-formulak (egy regiszter)
def q_of(P, i, j):
    return P[i] / (P[i] + P[j])


def block(q, scaled=False):
    """2x2 blokk H^WS_M(q) (cikk Eq. a H_ij-hez); scaled=True: III.2.3 skalazas (csatolas = -1)."""
    s = 2.0 * math.sqrt(q * (1.0 - q))
    H = np.array([[1 - 2 * q, -s], [-s, 2 * q - 1]])
    if scaled:
        H = (H + np.eye(2)) / s - np.eye(2)
    return H


def H_edge(P, i, j, scaled=False):
    """3x3 beagyazas: H_ij(q_ij) a (e_i, e_j) alterben, 0 mashol."""
    H = np.zeros((3, 3))
    B = block(q_of(P, i, j), scaled)
    H[np.ix_([i, j], [i, j])] = B
    return H


def H_P(P, scaled=False):
    """H_P = 1/(k-1) sum_{i<j} H_ij(q_ij) az egy-gerjesztesu (3x3) blokkon. Nem-skalazottra Prop. 1: alapallapot W_P, E = -1.
    A skalazott valtozat ugyanezen (ugyanazok a sajatvektorok), de az i<j-elek eltero belso skalazasuak."""
    H = np.zeros((3, 3))
    for i in range(K):
        for j in range(i + 1, K):
            H += H_edge(P, i, j, scaled)
    return H / (K - 1)


def W_P(P):
    return np.sqrt(np.asarray(P, dtype=float))


def edge_unitaries(P, b, scaled=True):
    """Soros keverő egy regiszterre: M = E_(2,0) E_(1,2) E_(0,1), E = exp(-i 2b Hs_ij). Visszaad 3x3 komplex matrixot."""
    M = np.eye(3, dtype=complex)
    for (a, c) in EDGES:
        B = block(q_of(P, a, c), scaled)
        w, v = np.linalg.eigh(B)
        U2 = (v * np.exp(-2j * b * w)) @ v.T
        E = np.eye(3, dtype=complex)
        E[np.ix_([a, c], [a, c])] = U2
        M = E @ M
    return M


# ------------------------------------------------------------------ szimulator
class WSim(S.Sim):
    """Feasible-subspace szimulator torzitott kezdoallapottal es illesztett keverovel. A Sim-bol orokli a koltsegtablat."""

    def init_state(self, P):
        psi = np.ones(1)
        for l in range(self.p):
            psi = np.kron(psi, np.sqrt(P[l]))
        return psi.astype(complex)

    def _mix_ws(self, psi, Ps, beta, scaled):
        """psi: (N,). Csoportonkent (3 regiszter) egy BLAS-szorzat, mint Sim._mix, de regiszterenkenti matrixokkal."""
        Ms = [edge_unitaries(Ps[l], beta, scaled) for l in range(self.p)]
        x = psi
        pos = 0
        for k in self.chunks:
            Kmat = Ms[pos]
            for l in range(pos + 1, pos + k):
                Kmat = np.kron(Kmat, Ms[l])
            x = (x.reshape(self.s ** k, -1).T @ np.ascontiguousarray(Kmat.T)).reshape(-1)
            pos += k
        return x

    def probs_ws(self, P, dg, db, r, scaled=True):
        g, b = S.ramp_sched(dg, db, r)
        psi = self.init_state(P)
        for l in range(r):
            psi = psi * np.exp(-1j * g[l] * self.cu)[self.cinv]
            psi = self._mix_ws(psi, P, float(b[l]), scaled)
        return psi.real ** 2 + psi.imag ** 2


# ------------------------------------------------------------------ iteracios szabaly
def idx_digits(idx, p, s=3):
    out = np.zeros((len(idx), p), dtype=np.int64)
    rem = np.asarray(idx).copy()
    for k in range(p - 1, -1, -1):
        out[:, k] = rem % s
        rem //= s
    return out


def clamp_norm(P, eps):
    """Clamp [eps/(k-1), 1-eps] (cikk szoveg), utana soronkenti ujranormalas (a cikk nem mondja: a mi valasztasunk)."""
    P = np.clip(P, eps / (K - 1), 1.0 - eps)
    return P / P.sum(axis=1, keepdims=True)


def update_P(samples_idx, c, p, eps, beta_T):
    """Eq. (23): P_{l,i} = (1/Z_l) sum_x exp(-beta_T C(x)/Delta) x_{l,i}. Delta = max-min a mintakon (Delta=0 -> egyenletes suly).
    A C -> C - Cmin eltolas a Z_l-ben kiesik."""
    C = c[samples_idx]
    d = C.max() - C.min()
    w = np.exp(-beta_T * (C - C.min()) / d) if d > 0 else np.ones_like(C)
    dig = idx_digits(samples_idx, p)
    P = np.zeros((p, K))
    for l in range(p):
        P[l] = np.bincount(dig[:, l], weights=w, minlength=K)
    P /= P.sum(axis=1, keepdims=True)
    return clamp_norm(P, eps)


def P_from_assignment(a, eps):
    """Kiosztas -> P0 (a mi valasztasunk; a cikk egyenletes P0-bol indul): 1-eps a kijelolt opciora, eps/(k-1) a tobbire."""
    P = np.full((len(a), K), eps / (K - 1))
    P[np.arange(len(a)), a] = 1.0 - eps
    return P


def run_iws(sim, P0, ramp, r, T, M, rng, eps=0.2, beta_T=15.0, scaled=True):
    """T iteracio. Visszaad: P_t(opt) (egzakt, t = 0..T-1), E_t/E_W, es a P-k (utolso is)."""
    dg, db = ramp
    P = P0.copy()
    popt, erel, ptop = [], [], []
    for t in range(T):
        pr = sim.probs_ws(P, dg, db, r, scaled)
        pr /= pr.sum()
        popt.append(float(pr[sim.is_opt].sum()))
        erel.append(float(pr @ sim.c / sim.e_w))
        samp = rng.choice(sim.N, size=M, p=pr)
        P = update_P(samp, sim.c, sim.p, eps, beta_T)
    return popt, erel, P


# ------------------------------------------------------------------ klasszikus melegindites
def ls_index_start(C, final, steps, rng):
    idx = int(rng.integers(C.size))
    return int(final[idx]), int(S.ls_evals(steps[idx], C.ndim, C.shape[0] - 1))


def sa_idx(sim, rng, steps, T1=0.1):
    """Egy SA-ujraindulas, mint d2d_scale.sa_table, de a legjobb INDEXET adja vissza. Kiertekelesek: steps + 1."""
    p, m = sim.p, sim.m
    s = m + 1
    strides = [s ** (p - 1 - k) for k in range(p)]
    c = sim.c
    T0 = float(np.max(sim.inst["gamma"]))
    a = [int(x) for x in rng.integers(0, m + 1, p)]
    idx = sum(a[k] * strides[k] for k in range(p))
    cc = float(c[idx])
    best, bidx = cc, idx
    for t in range(steps):
        Tt = T0 * (T1 / T0) ** (t / (steps - 1))
        k = int(rng.integers(p))
        j = int(rng.integers(m))
        if j >= a[k]:
            j += 1
        ni = idx + (j - a[k]) * strides[k]
        cn = float(c[ni])
        if cn <= cc or rng.random() < math.exp(-(cn - cc) / Tt):
            a[k] = j
            idx = ni
            cc = cn
            if cc < best:
                best, bidx = cc, idx
    return bidx, steps + 1


def digits_of(idx, p, s=3):
    return idx_digits(np.array([idx]), p, s)[0]
