"""Kozos mag a kvantummal segitett MCMC-javaslat szimulaciohoz (d2d_qaoa/hullam2/mcmc). Csak szimulacio, nincs hardver.
Allapotter: 3^p ervenyes allapot (regiszterenkent one-hot, index 2 = elutasitas), a d2d_scale indexelesevel
(az 0. par a leglassabb tengely). Q[s, s'] = |<s'|U|s>|^2 (sor = kezdoallapot)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = os.environ.get("MCMC_THREADS", "2")
import sys, math, json, time
import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))          # d2d_qaoa
sys.path.insert(0, ROOT)
import d2d_scale as S      # noqa: E402
import d2d_v2 as V         # noqa: E402
import d2d_v3 as V3        # noqa: E402

M_CH = 2
TEST_SEED0, SEL_SEED0 = 5000, 3000        # teszt: sajat tartomany; kivalasztas: a projekt p=4 kivalaszto seedjei


def setup():
    try:
        V3.set_low_priority()
    except Exception:
        pass


def instance(p, seed):
    inst = V.make_instance_v2(p, M_CH, seed)
    C = S.cost_table(inst).ravel()
    return inst, C


# ---------------------------------------------------------------- regiszter-operatorok
def mixer_exact(beta):
    """exp(-i beta H_M) egy regiszteren (egy-gerjesztesu szektor): H_M = -2(J - I), valos szimmetrikus -> M = M^T."""
    A = 2.0 * (np.ones((3, 3)) - np.eye(3))
    w, v = np.linalg.eigh(A)
    return (v * np.exp(1j * beta * w)) @ v.T


def mixer_seq(beta):
    """A d2d_scale.Sim kozonseges (sorban szorzott) el-forgatasai: NEM feltetlenul szimmetrikus."""
    s = S.Sim.__new__(S.Sim)
    s.s = 3
    s.edges = S.D.ring_edges(3)
    return S.Sim.mixer(s, beta)


def chunks_of(p):
    return S._chunks(p)


def apply_regs(X, Ks, p):
    """X: (B, N) sorok = allapotvektorok. Mindegyik regiszterre a sajat 3x3 K-t (oszlopvektor-konvencio: v -> K v)."""
    B = X.shape[0]
    N = 3 ** p
    if not isinstance(Ks, list):
        Ks = [Ks] * p
    ch = chunks_of(p)
    x = np.ascontiguousarray(X.T).reshape(-1) if B > 1 else X.reshape(-1)
    pos = 0
    for k in ch:
        K = Ks[pos]
        for q in range(1, k):
            K = np.kron(K, Ks[pos + q])
        pos += k
        x = (x.reshape(3 ** k, -1).T @ np.ascontiguousarray(K.T)).reshape(-1)
    # a teljes korforgas utan a (B,N) elrendezes ujra ervenyes (mint Sim._mix-ben)
    return x.reshape(B, N)


def cost_phase(c, gamma):
    return np.exp(-1j * gamma * c)


def U_mdm(c, p, gamma, beta, mix=mixer_exact):
    """U = M D M (palindrom). Sorok: U|s>."""
    N = 3 ** p
    X = np.eye(N, dtype=complex)
    X = apply_regs(X, mix(beta), p)
    X = X * cost_phase(c, gamma)[None, :]
    X = apply_regs(X, mix(beta), p)
    return X


def U_dmd(c, p, gamma, beta, mix=mixer_exact):
    """U = D(g/2) M D(g/2): trivialis alak."""
    N = 3 ** p
    ph = cost_phase(c, gamma / 2)
    X = np.diag(ph).astype(complex)
    X = apply_regs(X, mix(beta), p)
    return X * ph[None, :]


def U_mdm_twice(c, p, gamma, beta, mix=mixer_exact):
    """(M D M)^2 -- palindrom."""
    U1 = U_mdm(c, p, gamma, beta, mix)          # sorok: U1|s>
    return U1 @ U1                               # sor-konvencio: row_s(U1 U1) -- U1 szimmetrikus, ezert U^2 is jo


def Q_of(U):
    return U.real ** 2 + U.imag ** 2


def hm_dense(p):
    h = -2.0 * (np.ones((3, 3)) - np.eye(3))
    N = 3 ** p
    H = np.zeros((N, N))
    for k in range(p):
        H += np.kron(np.kron(np.eye(3 ** k), h), np.eye(3 ** (p - k - 1)))
    return H


class Layden:
    """Egzakt idofejlodes H = a H_C/||H_C|| + (1-a) H_M, minden t-re egy eigh/alfa."""
    def __init__(self, c, p, alpha, HM=None):
        self.p = p
        HM = hm_dense(p) if HM is None else HM
        nc = np.abs(c).max()
        H = (1 - alpha) * HM
        H[np.diag_indices_from(H)] += alpha * c / nc
        self.E, self.V = np.linalg.eigh(H)

    def U(self, t):
        V, E = self.V, self.E
        cs = (V * np.cos(E * t)) @ V.T
        sn = (V * np.sin(E * t)) @ V.T
        return cs - 1j * sn

    def Q(self, t):
        V, E = self.V, self.E
        cs = (V * np.cos(E * t)) @ V.T
        sn = (V * np.sin(E * t)) @ V.T
        return cs * cs + sn * sn


def U_trotter(c, p, alpha, t, n, order=1, mix=mixer_exact):
    """Trotter-kozelites exp(-i t H), n lepessel; order=1: (D M)^n ; order=2: Strang (M/2 D M/2)^n."""
    nc = np.abs(c).max()
    dt = t / n
    N = 3 ** p
    X = np.eye(N, dtype=complex)
    ph = cost_phase(c, alpha * dt / nc)
    # exp(-i dt (1-a) H_M) = mixer_exact(beta) ahol beta = (1-a) dt
    for _ in range(n):
        if order == 1:
            X = apply_regs(X, mix((1 - alpha) * dt), p)
            X = X * ph[None, :]
        else:
            X = apply_regs(X, mix((1 - alpha) * dt / 2), p)
            X = X * ph[None, :]
            X = apply_regs(X, mix((1 - alpha) * dt / 2), p)
    return X


# ---------------------------------------------------------------- klasszikus javaslatok
def Q_uniform(p):
    N = 3 ** p
    return np.full((N, N), 1.0 / N)


def Q_local_unif(p):
    """egy veletlen regiszter egyenletes ujrasorsolasa a 3 ertekbol (a regiszter marad is lehet). Szimmetrikus."""
    N = 3 ** p
    Q = np.zeros((N, N))
    I3 = np.eye(3)
    J3 = np.ones((3, 3)) / 3
    for k in range(p):
        mats = [I3] * p
        mats[k] = J3
        K = mats[0]
        for m_ in mats[1:]:
            K = np.kron(K, m_)
        Q += K / p
    return Q


def P_heatbath(c, p, T):
    """Hofurdos (Gibbs) ujrasorsolas: lancatmenet, MH-lepes nelkul (elfogadas = 1). pi-re reverzibilis."""
    N = 3 ** p
    P = np.zeros((N, N))
    idx = np.arange(N).reshape((3,) * p)
    w = np.exp(-(c - c.min()) / T).reshape((3,) * p)
    for k in range(p):
        # a k. tengely menten normalizalas
        Z = w.sum(axis=k, keepdims=True)
        cond = w / Z                              # cond[s'] = P(s'_k | tobbi) ; cel allapot
        # P[s, s'] = (1/p) cond[s'] ha s es s' csak a k. koordinatan kulonbozik
        for j in range(3):
            # cel allapotok: k. koordinata = j
            tgt = np.take(idx, j, axis=k)         # cel indexek (a tobbi koordinata szerint)
            pr = np.take(cond, j, axis=k)
            for i in range(3):
                src = np.take(idx, i, axis=k)
                P[src.ravel(), tgt.ravel()] += pr.ravel() / p
    return P


# ---------------------------------------------------------------- MH lancok
def mh_P(Q, c, T, hastings=False):
    """Metropolis-Hastings atmenetmatrix. hastings=False: a javaslatot szimmetrikusnak vesszuk (min(1, pi'/pi)),
    ahogy a hardveren tennenk; True: min(1, pi' Q(s|s') / (pi Q(s'|s)))."""
    N = Q.shape[0]
    d = (c[None, :] - c[:, None]) / T
    if hastings:
        with np.errstate(divide="ignore", invalid="ignore"):
            lr = -d + np.log(Q.T) - np.log(Q)
        acc = np.where(np.isfinite(lr), np.exp(np.minimum(lr, 0.0)), np.where(Q > 0, 1.0, 0.0))
        acc = np.where((Q.T > 0) & (Q > 0), acc, 0.0)
    else:
        acc = np.exp(-np.maximum(d, 0.0))
    P = Q * acc
    P[np.diag_indices(N)] = 0.0
    P[np.diag_indices(N)] = 1.0 - P.sum(1)
    return P


def gap_sym(Q, c, T, resolved=1e-12):
    """Szimmetrikus Q-ra: a reverzibilis lanc spektruma a pi-szimmetrizalt S matrixbol.
    Visszaad: (delta2 = 1-lambda2, delta_abs = 1-max(lambda2,|lambda_min|), lambda_min). """
    N = Q.shape[0]
    S_ = Q * np.exp(-np.abs(c[None, :] - c[:, None]) / (2 * T))
    S_[np.diag_indices(N)] = 0.0
    P = Q * np.exp(-np.maximum(c[None, :] - c[:, None], 0.0) / T)
    P[np.diag_indices(N)] = 0.0
    S_[np.diag_indices(N)] = 1.0 - P.sum(1)
    ev = sla.eigvalsh(S_, overwrite_a=True, check_finite=False)
    l2, lmin = ev[-2], ev[0]
    return float(1 - l2), float(1 - max(l2, abs(lmin))), float(lmin)


def gap_general(P, pi):
    """Reverzibilis P (pi-re) szimmetrizalasaval. Hasznalat: heat-bath, Hastings."""
    sq = np.sqrt(pi)
    Sm = (sq[:, None] * P) / sq[None, :]
    Sm = 0.5 * (Sm + Sm.T)
    ev = sla.eigvalsh(Sm, check_finite=False)
    l2, lmin = ev[-2], ev[0]
    return float(1 - l2), float(1 - max(l2, abs(lmin))), float(lmin)


def gibbs(c, T):
    w = np.exp(-(c - c.min()) / T)
    return w / w.sum()


def stationary(P):
    """Allando eloszlas tetszoleges (nem feltetlen reverzibilis) P-re: bal sajatvektor 1-hez, linearis megoldassal."""
    N = P.shape[0]
    A = P.T - np.eye(N)
    A[-1, :] = 1.0
    b = np.zeros(N)
    b[-1] = 1.0
    pi = np.linalg.solve(A, b)
    pi = np.maximum(pi, 0)
    return pi / pi.sum()


def hitting_time(P, is_opt):
    """Varhato lepesszam az optimumhalmazig, egyenletes (az egesz terbol vett) kezdesbol. Lepes = 1 javaslat."""
    tr = ~is_opt
    A = np.eye(tr.sum()) - P[np.ix_(tr, tr)]
    h = np.linalg.solve(A, np.ones(tr.sum()))
    return float(h.sum() / len(is_opt))


# ---------------------------------------------------------------- racsok
TS = [0.25, 0.5, 1.0, 2.0, 4.0]                      # abszolut hofok a koltseg egysegeiben (legkisebb nem nulla rés = 1)
GAMMAS = [0.0, 0.05, 0.15, 0.4, 1.0, 2.0, 3.14]
BETAS = [-0.45, -0.3, -0.15, -0.07, 0.07, 0.15, 0.3, 0.45]
GRID_AB = [(g, b) for g in GAMMAS for b in BETAS]
ALPHAS = [0.6, 0.8, 0.9, 0.95, 0.98]
TIMES = [0.5, 2.0, 8.0, 30.0, 100.0]
GRID_C = [(a, t) for a in ALPHAS for t in TIMES]


def family_Q(fam, c, p, params, cache=None):
    """Q a megadott javaslatcsaladra. fam: 'a' (MDM), 'b' ((MDM)^2), 'c' (Layden egzakt; cache = Layden objektum)."""
    if fam == "a":
        return Q_of(U_mdm(c, p, *params))
    if fam == "b":
        U1 = U_mdm(c, p, *params)
        return Q_of(U1 @ U1)
    if fam == "c":
        return cache[params[0]].Q(params[1])
    raise ValueError(fam)


def gap_block(fam, c, p, grid=None, keep=None, tkeep=None):
    """Minden racspontra es hofokra a rest: tomb (len(grid), len(TS), 3) = (1-l2, 1-max|l|, l_min).
    keep: a szamolt racspontok indexei (a tobbi NaN), tkeep: a szamolt hofokok indexei (a tobbi NaN)."""
    grid = grid or (GRID_C if fam == "c" else GRID_AB)
    keep = range(len(grid)) if keep is None else keep
    tkeep = range(len(TS)) if tkeep is None else tkeep
    cache = None
    if fam == "c":
        HM = hm_dense(p)
        al_need = sorted({grid[i][0] for i in keep})
        cache = {a: Layden(c, p, a, HM) for a in al_need}
    G = np.full((len(grid), len(TS), 3), np.nan)
    for i in keep:
        Q = family_Q(fam, c, p, grid[i], cache)
        for j in tkeep:
            G[i, j] = gap_sym(Q, c, TS[j])
    return G


def classical_gaps(c, p, tkeep=None):
    tkeep = range(len(TS)) if tkeep is None else tkeep
    out = {k: [[float("nan")] * 3 for _ in TS] for k in ("egyenletes", "lokalis_egyenletes", "lokalis_hofurdo")}
    Qu, Ql = Q_uniform(p), Q_local_unif(p)
    for j in tkeep:
        T = TS[j]
        out["egyenletes"][j] = list(gap_sym(Qu, c, T))
        out["lokalis_egyenletes"][j] = list(gap_sym(Ql, c, T))
        out["lokalis_hofurdo"][j] = list(gap_general(P_heatbath(c, p, T), gibbs(c, T)))
    return out


# p=7-hez csokkentett racs (koltseg): gamma in {0,0.15,0.4,1.0}, minden beta; Layden alpha in {0.9,0.95,0.98}, t in {8,30,100}; T >= 0.5
def reduced_keep(fam):
    if fam in "ab":
        return [i for i, (g, b) in enumerate(GRID_AB) if g in (0.0, 0.15, 0.4, 1.0)]
    return [i for i, (a, t) in enumerate(GRID_C) if a in (0.9, 0.95, 0.98) and t in (8.0, 30.0, 100.0)]


REDUCED_T = [1, 2, 3, 4]
