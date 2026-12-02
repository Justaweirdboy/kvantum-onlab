"""Klasszikus Ising/Potts-gep kontroll a D2D QAOA fo eredmenyehez: kozos mag (peldanyok, QUBO-k, mintavevok, merőszamok).

Csak olvassa a projekt fajljait (d2d_qaoa.py a QUBO-hoz, results_v3/instances.json). Hardver/halozat/hitelesites nincs.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import itertools  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import zlib  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.dont_write_bytecode = True
sys.path.insert(0, ROOT)
import d2d_qaoa as D  # noqa: E402

P_, M_ = 4, 2
N = 2 ** (P_ * (M_ + 1))
LAMS = [("0.25gmax", 0.25), ("0.5gmax", 0.5), ("0.75gmax", 0.75), ("1gmax", 1.0), ("gmax+1", None),
        ("1.5gmax", 1.5), ("2gmax", 2.0), ("3gmax", 3.0)]
KS = [1, 2, 3, 5, 10, 30, 100, 300]
MIN_VALID = 0.05          # utoszuro hangolasnal a kivalaszto atlagos ervenyes-arany ala nem megyunk (a QAOA legkisebbje 6,3%)


def set_low_priority():
    try:
        if os.name == "nt":
            import ctypes
            k = ctypes.windll.kernel32
            k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000)
    except Exception as e:  # pragma: no cover
        print("prioritas:", e)


def seed_of(*key):
    return zlib.crc32("|".join(str(k) for k in key).encode()) % (2 ** 31)


def lam_value(inst, fac):
    g = float(np.max(inst["gamma"]))
    return g + 1 if fac is None else fac * g


# ---------------------------------------------------------------- peldanyok
A81 = np.array(list(itertools.product(range(M_ + 1), repeat=P_)), dtype=np.int64)     # elso szamjegy a legnagyobb helyiertek


def all_costs81(inst):
    beta, gamma = inst["beta"], inst["gamma"]
    c = np.zeros(len(A81))
    for k in range(P_):
        c += (A81[:, k] == M_) * gamma[k]
        for l in range(P_):
            if l != k:
                same = (A81[:, k] == A81[:, l]) & (A81[:, k] < M_)
                c += same * beta[k, l, np.minimum(A81[:, k], M_ - 1)]
    return c


class Inst:
    def __init__(self, d):
        self.seed, self.role = d["seed"], d["role"]
        self.inst = dict(p=d["p"], m=d["m"], seed=d["seed"], beta=np.array(d["beta"]), gamma=np.array(d["gamma"]))
        self.opt = float(d["exact"]["opt"])
        self.c81 = all_costs81(self.inst)
        assert abs(self.c81.min() - self.opt) < 1e-9
        self.is_opt81 = np.isclose(self.c81, self.opt)
        self.gmax = float(self.inst["gamma"].max())
        self.bits = D.all_bits(P_ * (M_ + 1))
        self.feas = D.feasible_mask(self.inst, self.bits)
        c0, h0, Q0 = D.build_qubo(self.inst, penalty=False)
        self.truecost = D.qubo_diag(c0, h0, Q0, self.bits)
        self.is_opt = self.feas & np.isclose(self.truecost, self.opt)
        self.cache = {}

    def pen(self, fac):
        """Buntetotagos QUBO (const,h,Q), diag (4096), lambda."""
        if fac not in self.cache:
            lam = lam_value(self.inst, fac)
            q = D.build_qubo(self.inst, penalty=True, lam=lam)
            self.cache[fac] = (q, D.qubo_diag(*q, self.bits), lam)
        return self.cache[fac]


def load(role):
    with open(os.path.join(ROOT, "results_v3", "instances.json"), encoding="utf-8") as f:
        d = json.load(f)
    return [Inst(i) for i in d["instances"] if (i["p"], i["m"]) == (P_, M_) and i["role"] == role]


def metrics_from_dist(p, feas, is_opt):
    pf = float(p[feas].sum())
    po = float(p[is_opt].sum())
    return dict(feas=pf, raw=po, post=(po / pf if pf > 0 else 0.0))


# ---------------------------------------------------------------- Ising / ancilla
def ising_jm(q):
    """E_qubo(bits) = ic + sum hz Z + sum J ZZ (Z=+1 <-> bit 0). Visszaad: (ic, Jm (n+1)x(n+1), 0-adik = ancilla),
    ugy hogy E - ic = -1/2 s^T Jm s  s_0 = +1 mellett."""
    ic, hz, J = D.to_ising(*q)
    n = len(hz)
    Jm = np.zeros((n + 1, n + 1))
    for (a, b), v in J.items():
        Jm[a + 1, b + 1] = Jm[b + 1, a + 1] = -v
    for i in range(n):
        Jm[0, i + 1] = Jm[i + 1, 0] = -hz[i]
    return ic, Jm


# ---------------------------------------------------------------- SA (pontos Markov-lanc)
def temps(T0, T1, K):
    return T0 * (T1 / T0) ** (np.arange(K) / max(K - 1, 1))


def sa_bit_dist(diag, n, K, T0, T1):
    """Szisztematikus bitfordito Metropolis-SA pontos eloszlasa; kezdes: egyenletes az osszes bitsztringen."""
    Nn = 1 << n
    x = np.arange(Nn)
    flip = [x ^ (1 << i) for i in range(n)]
    dE = np.maximum(np.stack([diag[f] - diag for f in flip]), 0.0)
    p = np.full(Nn, 1.0 / Nn)
    for T in temps(T0, T1, K):
        acc = np.exp(-dE / T)
        for i in range(n):
            out = p * acc[i]
            p = p - out + out[flip[i]]
    return p


def _reg_nb():
    nb = []      # nb[k] = list of 2 index arrays (a masik ket ertek)
    pw = 3 ** np.arange(P_ - 1, -1, -1)
    for k in range(P_):
        L = []
        for d in (1, 2):
            a2 = A81.copy()
            a2[:, k] = (a2[:, k] + d) % 3
            L.append(a2 @ pw)
        nb.append(L)
    return nb


NB81 = _reg_nb()


def sa_reg_dist(c81, K, T0, T1):
    """Regiszterszintu SA (egy regiszter erteke a ket masik egyikere, egyenletesen javasolva), pontos eloszlas; kezdes: egyenletes a 81 ervenyes allapoton."""
    p = np.full(81, 1.0 / 81)
    dEs = [[np.maximum(c81[nb] - c81, 0.0) for nb in NB81[k]] for k in range(P_)]
    for T in temps(T0, T1, K):
        for k in range(P_):
            outs = [p * (0.5 * np.exp(-dEs[k][d] / T)) for d in range(2)]
            # a d=1 (+1) lepes inverze a d=2 (-1) lepes: a bejovo az ellentetes iranybol jon
            p = p - outs[0] - outs[1] + outs[0][NB81[k][1]] + outs[1][NB81[k][0]]
    return p


def sa_reg_mc(c81, K, T0, T1, C, rng):
    """Ugyanaz mintavetelezessel (ellenorzes)."""
    pw = 3 ** np.arange(P_ - 1, -1, -1)
    a = rng.integers(0, 3, (C, P_))
    for T in temps(T0, T1, K):
        for k in range(P_):
            new = a.copy()
            new[:, k] = (a[:, k] + rng.integers(1, 3, C)) % 3
            dE = c81[new @ pw] - c81[a @ pw]
            ok = rng.random(C) < np.exp(-np.maximum(dE, 0) / T)
            a = np.where(ok[:, None], new, a)
    return np.bincount(a @ pw, minlength=81) / C


def sa_bit_mc(diag, n, K, T0, T1, C, rng):
    x = rng.integers(0, 1 << n, C)
    for T in temps(T0, T1, K):
        for i in range(n):
            y = x ^ (1 << i)
            dE = diag[y] - diag[x]
            ok = rng.random(C) < np.exp(-np.maximum(dE, 0) / T)
            x = np.where(ok, y, x)
    return np.bincount(x, minlength=1 << n) / C


# ---------------------------------------------------------------- bSB
def bsb_samples(Jm, K, dt, a_end, q, c0mult, C, rng):
    """Ballisztikus SB (Goto 2021 szerkezete): y += [-(a0-a(t)) x + c0 J x] dt ; x += a0 y dt ; |x|>1 -> x=sign, y=0.
    a0 = 1, a(t) = a_end (t/K)^q. Az ancilla spin (0-adik) kezeli a terot. c0 = c0mult * 0.5 sqrt(N-1)/sqrt(sum J^2)
    (a keplet emlekezetbol, nem ellenorizve a cikkbol; a c0mult racs ezt hangolja). Visszaad: bit-index (C,) a 12 (vagy n) bitre."""
    n1 = Jm.shape[0]
    c0 = c0mult * 0.5 * np.sqrt(n1 - 1) / np.sqrt((Jm ** 2).sum())
    X = rng.uniform(-0.1, 0.1, (C, n1))
    Y = rng.uniform(-0.1, 0.1, (C, n1))
    for t in range(1, K + 1):
        a = a_end * (t / K) ** q
        Y += (-(1.0 - a) * X + c0 * (X @ Jm)) * dt
        X += Y * dt
        w = np.abs(X) > 1
        X = np.where(w, np.sign(X), X)
        Y = np.where(w, 0.0, Y)
    s = np.where(X * X[:, :1] >= 0, 1, -1)[:, 1:]       # a 0-adik (ancilla) elojelevel szorzunk
    bits = (s < 0).astype(np.int64)
    return bits @ (1 << np.arange(n1 - 1))


# ---------------------------------------------------------------- Potts / fazisoszcillator
def _f(theta):
    j = np.arange(3) * (2 * np.pi / 3)
    d = theta[..., None] - j
    return (1 + 2 * np.cos(d)) / 3, -(2.0 / 3) * np.sin(d)


def potts_tensors(inst):
    beta, gamma = inst["beta"], inst["gamma"]
    W = np.zeros((P_, P_, 3))
    for k in range(P_):
        for l in range(P_):
            if k != l:
                for j in range(M_):
                    W[k, l, j] = beta[k, l, j] + beta[l, k, j]
    g = np.zeros((P_, 3))
    g[:, 2] = gamma
    return W, g


def potts_energy(theta, W, g):
    F, _ = _f(theta)
    return (g * F).sum((-1, -2)) + 0.5 * np.einsum("kl j,...kj,...lj->...", W, F, F)


def potts_samples(W, g, scale, K, dt, ks, sig0, C, rng):
    """Kuramoto/Potts-gep: d theta = [-grad E/scale - 3 ks(t) sin 3 theta] dt + sig(t) sqrt(dt) xi; ks(t)=ks (t/K), sig=sig0 (1-t/K).
    E: a 3-allapotu indikator f_j(theta) = (1+2cos(theta-2 pi j/3))/3 relaxacioja. Kimenet: legkozelebbi racsfazis."""
    th = rng.uniform(0, 2 * np.pi, (C, P_))
    for t in range(1, K + 1):
        F, dF = _f(th)
        loc = g + np.einsum("klj,clj->ckj", W, F)
        grad = (loc * dF).sum(-1)
        th = th + (-grad / scale - 3 * ks * (t / K) * np.sin(3 * th)) * dt + sig0 * (1 - t / K) * np.sqrt(dt) * rng.standard_normal((C, P_))
    a = np.rint(th * 3 / (2 * np.pi)).astype(np.int64) % 3
    return a @ (3 ** np.arange(P_ - 1, -1, -1))


# ---------------------------------------------------------------- domain-wall (2 bit / par)
def _affine_mul(a, b, n):
    (ca, va), (cb, vb) = a, b
    const = ca * cb
    h = ca * vb + cb * va
    Q = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if va[i] and vb[j]:
                if i == j:
                    h[i] += va[i] * vb[j]
                else:
                    Q[min(i, j), max(i, j)] += va[i] * vb[j]
    return const, h, Q


def dw_qubo(inst, lam):
    """2 bit/par: ch0 = 1-x1, ch1 = x1-x2, elutasitas = x2; ervenytelen minta: (x1,x2)=(0,1), buntetes lam*x2*(1-x1). n=8."""
    n = 2 * P_
    beta, gamma = inst["beta"], inst["gamma"]
    def aff(c, d):
        v = np.zeros(n)
        for i, x in d.items():
            v[i] = x
        return (float(c), v)
    ch = lambda k, j: [aff(1, {2 * k: -1}), aff(0, {2 * k: 1, 2 * k + 1: -1}), aff(0, {2 * k + 1: 1})][j]
    const, h, Q = 0.0, np.zeros(n), np.zeros((n, n))
    for k in range(P_):
        r = ch(k, 2)
        h += gamma[k] * r[1]
        const += gamma[k] * r[0]
        a = aff(0, {2 * k + 1: 1}); b = aff(1, {2 * k: -1})
        c_, h_, Q_ = _affine_mul(a, b, n)
        const += lam * c_; h += lam * h_; Q += lam * Q_
    for k in range(P_):
        for l in range(k + 1, P_):
            for j in range(M_):
                c_, h_, Q_ = _affine_mul(ch(k, j), ch(l, j), n)
                w = beta[k, l, j] + beta[l, k, j]
                const += w * c_; h += w * h_; Q += w * Q_
    return const, h, Q


def dw_decode(n=2 * P_):
    bits = D.all_bits(n)
    x1, x2 = bits[:, 0::2].astype(int), bits[:, 1::2].astype(int)
    feas = ~((x1 == 0) & (x2 == 1)).any(1)
    sigma = np.where(x2 == 1, 2, np.where(x1 == 1, 1, 0))      # (0,0)->ch0, (1,0)->ch1, (1,1)->refuse
    idx = sigma @ (3 ** np.arange(P_ - 1, -1, -1))
    return bits, feas, idx


def accel_note():
    return "numpy, 1 szal"
