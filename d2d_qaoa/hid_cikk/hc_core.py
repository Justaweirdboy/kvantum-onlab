"""Hid a kiindulo cikkhez: kozos mag.

Feliras (OH: one-hot + lambda, DW: domain-wall + kappa, KO: csak koltseg az ervenyes terben), peldanycsaladok,
a programozott (zajos / kvantalt) problema alapallapotanak pontos keresese.

Csak a projekt fajljait olvassa; csak a hid_cikk/ mappaba ir. Hardver, halozat, hitelesites nincs.
"""
import os
import sys

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import glob  # noqa: E402
import itertools  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import zlib  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402

PAPER_GAMMA_RAW = 0.002127      # a cikk allando gamma-ja a kvantalatlan peldanyokon
PAPER_LAMBDA = 16.0
SEL_SEEDS = list(range(5000, 5010))
TEST_SEEDS = list(range(5100, 5130))
SIG_STD = [round(10 ** (-4 + k / 4), 12) for k in range(17)]          # 1e-4 .. 1
SIG_RAW = [round(10 ** (-9 + k / 4), 15) for k in range(37)]          # 1e-9 .. 1
QBITS = list(range(2, 13))
LAM_FACS = [("0.5g", 0.5), ("0.75g", 0.75), ("1g", 1.0), ("g+1", None), ("1.5g", 1.5), ("2g", 2.0), ("3g", 3.0)]
KAP_FACS = [("0.25g", 0.25), ("0.5g", 0.5), ("0.75g", 0.75), ("1g", 1.0), ("1.5g", 1.5), ("2g", 2.0), ("3g", 3.0)]


def set_low_priority():
    try:
        if os.name == "nt":
            import ctypes
            k = ctypes.windll.kernel32
            k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000)     # BELOW_NORMAL
    except Exception:  # pragma: no cover
        pass


def seed_of(*key):
    return zlib.crc32("|".join(str(k) for k in key).encode()) % (2 ** 31)


def save_json(path, data):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f)
    os.replace(tmp, path)


def load_json(path, default=None):
    if not os.path.exists(path):
        return default
    with open(path, encoding="utf-8") as f:
        return json.load(f)


# ============================================================================ peldanyok
def paper_instance(p, m, seed, quantised=True):
    """A cikk generatora (rekonstrukcio): 500 m x 500 m, P ~ U[1,10] W, paronkent egy Rayleigh(1) fading [0,1000]-ra
    vagva, alpha = 3,5, beta_{k,l,j} = P_k f_k^2 / d_kl^alpha (csatornafuggetlen). Kvantalt: a peldany nem atloi
    beta-it linearisan 1..5 egeszekre kepezi, gamma = 15, lambda = 16. Kvantalatlan: gamma = 0,002127, lambda = 16."""
    rng = np.random.default_rng([seed, p, m, 77])
    pts = rng.uniform(0, 500, (p, 2))
    P = rng.uniform(1, 10, p)
    f = np.clip(rng.rayleigh(1.0, p), 0, 1000)
    d = np.linalg.norm(pts[:, None] - pts[None], axis=2) + np.eye(p)
    off = ~np.eye(p, dtype=bool)
    raw = P[:, None] * f[:, None] ** 2 / d ** 3.5 * off
    if quantised:
        if p > 1:
            lo, hi = raw[off].min(), raw[off].max()
            q = np.ones_like(raw) if hi == lo else np.rint(1 + 4 * (raw - lo) / (hi - lo))
        else:
            q = np.zeros_like(raw)
        b2 = q * off
        gamma = np.full(p, 15.0)
    else:
        b2 = raw
        gamma = np.full(p, PAPER_GAMMA_RAW)
    return dict(p=p, m=m, seed=seed, beta=np.repeat(b2[:, :, None], m, 2).astype(float), gamma=gamma,
                lam_paper=PAPER_LAMBDA, family="F1" if quantised else "F2")


def v3_instances(p, role):
    d = load_json(os.path.join(ROOT, "results_v3", "instances.json"))
    out = []
    for i in d["instances"]:
        if i["p"] == p and i["m"] == 2 and i["role"] == role:
            out.append(dict(p=p, m=2, seed=i["seed"], beta=np.array(i["beta"], float), gamma=np.array(i["gamma"], float),
                            family="F3"))
    return out


def hard_instances(p, role):
    out = []
    for fn in sorted(glob.glob(os.path.join(ROOT, "hullam2", "nehezseg", "peldanykeszlet", f"d2d_p{p:02d}_i*.json"))):
        e = load_json(fn)
        idx = int(e["generator"]["index"])
        r = "selection" if idx < 10 else "test"
        if r != role:
            continue
        out.append(dict(p=p, m=int(e["m"]), seed=idx, beta=np.array(e["beta"], float), gamma=np.array(e["gamma"], float),
                        family="F4", opt_file=float(e["optimum"])))
    return out


def get_instances(fam, p, m, role):
    if fam in ("F1", "F2"):
        seeds = SEL_SEEDS if role == "selection" else TEST_SEEDS
        return [paper_instance(p, m, s, quantised=(fam == "F1")) for s in seeds]
    if fam == "F3":
        assert m == 2
        return v3_instances(p, role)
    if fam == "F4":
        assert m == 2
        return hard_instances(p, role)
    raise ValueError(fam)


def exact_costs(inst):
    """Az (m+1)^p kiosztas koltsege itertools.product sorrendben (0. par a leglassabb), m = elutasitas."""
    A = V.all_assignments(inst["p"], inst["m"])
    return A, V.all_costs(inst, A)


# ============================================================================ feliras
class Form:
    """Ising-alak: E(Z) = const + sum h_i Z_i + sum J_ab Z_a Z_b, Z = +-1, a 'bit' = (1 - Z)/2.
    kind: 'oh' (minden 2^n allapot), 'dw' (minden 2^n), 'ko' (csak az ervenyes kiosztasok)."""

    def __init__(self, kind, inst, const, h, J, strength=None, label=""):
        self.kind, self.inst, self.label, self.strength = kind, inst, label, strength
        self.p, self.m = inst["p"], inst["m"]
        self.s_ = self.m + 1
        self.n = len(h)
        self.const = float(const)
        self.h = np.asarray(h, float)
        Jd = {}
        for (a, b), v in J.items():
            a, b = min(a, b), max(a, b)
            Jd[(a, b)] = Jd.get((a, b), 0.0) + v
        self.J = Jd
        tiny = 1e-14 * max(np.abs(self.h).max(initial=0), max((abs(v) for v in Jd.values()), default=0), 1e-300)
        self.hidx = np.nonzero(np.abs(self.h) > tiny)[0]
        jk = [k for k, v in Jd.items() if abs(v) > tiny]
        self.ja = np.array([k[0] for k in jk], dtype=np.int64)
        self.jb = np.array([k[1] for k in jk], dtype=np.int64)
        self.jv = np.array([Jd[k] for k in jk], float)
        self.T = len(self.hidx) + len(jk)
        self.strides = (np.array([self.s_ ** (self.p - 1 - k) for k in range(self.p)], dtype=np.int64)
                        if self.s_ ** self.p < 2 ** 62 else None)      # nagy (m+1)^p: nincs kiosztas-index

    # -- normalas
    def scale(self, norm="dwave"):
        hm = np.abs(self.h).max(initial=0.0)
        jm = np.abs(self.jv).max(initial=0.0)
        if norm == "dwave":
            return max(hm / 4.0, jm)
        if norm == "gate":
            return max(hm, jm)
        raise ValueError(norm)

    def w(self):
        """Az egyutthatok a monom-oszlopok sorrendjeben: [h(hidx)..., J...]."""
        return np.concatenate([self.h[self.hidx], self.jv])

    # -- allapotok
    def n_states(self):
        return V.all_assignments(self.p, self.m).shape[0] if self.kind == "ko" else 2 ** self.n

    def chunk_spins(self, start, stop):
        """Spin-matrix (Nc x n) es a dekodolt kiosztas-index (-1 = ervenytelen)."""
        if self.kind == "ko":
            A = self._A[start:stop]
            bits = np.zeros((len(A), self.n))
            for k in range(self.p):
                bits[np.arange(len(A)), k * self.s_ + A[:, k]] = 1.0
            return 1.0 - 2.0 * bits, np.arange(start, stop, dtype=np.int64)
        ints = np.arange(start, stop, dtype=np.int64)
        bits = ((ints[:, None] >> np.arange(self.n)) & 1).astype(np.int8)
        Z = 1.0 - 2.0 * bits
        return Z, self.decode_bits(bits, Z)

    def decode_bits(self, bits, Z):
        p, m, s = self.p, self.m, self.s_
        Nc = len(bits)
        if self.kind == "oh":
            b = bits.reshape(Nc, p, s)
            ok = (b.sum(2) == 1).all(1)
            vals = b.argmax(2)
        else:  # dw
            sp = Z.reshape(Nc, p, m)
            ch = np.concatenate([-np.ones((Nc, p, 1)), sp, np.ones((Nc, p, 1))], 2)
            walls = (ch[:, :, 1:] != ch[:, :, :-1]).sum(2)
            ok = (walls == 1).all(1)
            vals = (sp < 0).sum(2)
        idx = vals @ self.strides
        return np.where(ok, idx, -1)

    def spins_of_assignment(self, a):
        """Az a kiosztast kodolo spinvektor."""
        z = np.ones(self.n)
        if self.kind in ("oh", "ko"):
            for k, v in enumerate(a):
                z[k * self.s_ + v] = -1.0
        else:
            for k, v in enumerate(a):
                z[k * self.m: k * self.m + v] = -1.0          # v darab -1, utana +1
        return z

    def monomials(self, Z):
        if len(self.ja):
            return np.concatenate([Z[:, self.hidx], Z[:, self.ja] * Z[:, self.jb]], 1)
        return Z[:, self.hidx]

    def energy(self, Z):
        return self.const + self.monomials(Z) @ self.w()


def _attach_A(f):
    if f.kind == "ko":
        f._A = V.all_assignments(f.p, f.m)
    return f


def lam_of(inst, fac):
    g = float(np.max(inst["gamma"]))
    return g + 1.0 if fac is None else fac * g


def form_oh(inst, lam, label=None):
    c, h, Q = D.build_qubo(inst, penalty=True, lam=lam)
    ic, hz, J = D.to_ising(c, h, Q)
    return Form("oh", inst, ic, hz, J, strength=lam, label=label or f"OH lam={lam:g}")


def form_ko(inst, label="KO"):
    c, h, Q = D.build_qubo(inst, penalty=False)
    ic, hz, J = D.to_ising(c, h, Q)
    return _attach_A(Form("ko", inst, ic, hz, J, label=label))


class _Poly:
    def __init__(self, n):
        self.c, self.h, self.J = 0.0, np.zeros(n), {}

    def add_prod(self, A, B, w):
        a0, ad = A
        b0, bd = B
        self.c += w * a0 * b0
        for i, v in ad.items():
            self.h[i] += w * v * b0
        for i, v in bd.items():
            self.h[i] += w * a0 * v
        for i, v in ad.items():
            for j, u in bd.items():
                if i == j:
                    self.c += w * v * u
                else:
                    k = (min(i, j), max(i, j))
                    self.J[k] = self.J.get(k, 0.0) + w * v * u

    def add_lin(self, A, w):
        a0, ad = A
        self.c += w * a0
        for i, v in ad.items():
            self.h[i] += w * v


def _lin_sub(A, B, f):
    """f * (A - B) linearis formakra."""
    d = dict()
    for i, v in A[1].items():
        d[i] = d.get(i, 0.0) + f * v
    for i, v in B[1].items():
        d[i] = d.get(i, 0.0) - f * v
    return (f * (A[0] - B[0]), d)


def form_dw(inst, kappa, label=None):
    """Domain-wall: paronkent m spin, virtualis -1 / +1 a ket vegen. Ertek v = a -1 spinek szama (0..m-1 csatorna,
    m = elutasitas); x_{k,v} = (s_{v+1} - s_v)/2. Buntetes kappa * (falak szama - 1)."""
    p, m = inst["p"], inst["m"]
    n = p * m
    P = _Poly(n)
    xs = []
    for k in range(p):
        ch = [(-1.0, {})] + [(0.0, {k * m + t: 1.0}) for t in range(m)] + [(1.0, {})]
        xs.append([_lin_sub(ch[v + 1], ch[v], 0.5) for v in range(m + 1)])
        for t in range(m + 1):                     # kappa * (1 - s_t s_{t+1}) / 2
            P.c += kappa / 2
            P.add_prod(ch[t], ch[t + 1], -kappa / 2)
        P.c -= kappa
    beta, gamma = inst["beta"], inst["gamma"]
    for k in range(p):
        P.add_lin(xs[k][m], float(gamma[k]))
        for l in range(k + 1, p):
            for j in range(m):
                w = float(beta[k, l, j] + beta[l, k, j])
                if w != 0.0:
                    P.add_prod(xs[k][j], xs[l][j], w)
    return Form("dw", inst, P.c, P.h, P.J, strength=kappa, label=label or f"DW kap={kappa:g}")


# ============================================================================ alapallapot-kereses
def gs_ground(form, ctrue, opt, chunk=1 << 16):
    """Zajmentes alapallapot: P(opt) holtversenyre egyenletes valasztassal, ervenyes arany, minimum."""
    best, cnt, cnt_opt, cnt_val = np.inf, 0, 0, 0
    tol = 1e-12 * max(1.0, abs(form.const) + np.abs(form.w()).sum())
    N = form.n_states()
    for st in range(0, N, chunk):
        Z, idx = form.chunk_spins(st, min(N, st + chunk))
        E = form.energy(Z)
        mn = E.min()
        if mn < best - tol:
            best, cnt, cnt_opt, cnt_val = mn, 0, 0, 0
        if mn <= best + tol:
            sel = E <= best + tol
            ii = idx[sel]
            cnt += int(sel.sum())
            v = ii >= 0
            cnt_val += int(v.sum())
            cnt_opt += int((v & np.isclose(ctrue[np.where(v, ii, 0)], opt, rtol=1e-9, atol=1e-15)).sum())
    return dict(p_opt=cnt_opt / cnt, p_valid=cnt_val / cnt, emin=float(best))


def min_strength(builder, inst, ctrue, opt, lo, hi, iters=18):
    """A legkisebb buntetoerosseg, amelynel a zajmentes alapallapot (minden holtversenyes allapot) az ervenyes optimum."""
    for _ in range(iters):
        mid = (lo + hi) / 2
        g = gs_ground(builder(inst, mid), ctrue, opt)
        if g["p_opt"] == 1.0:
            hi = mid
        else:
            lo = mid
    return hi


def scan(form, ctrue, opt, opt_assign, sigmas, n_draw, rng, norm="dwave", qbits=QBITS, chunk=1 << 16):
    """Befagyasztott Gauss-zaj (sigma, normalt egysegben, minden nem nulla egyutthaton) es b bites kvantalas mellett a
    programozott problema alapallapota, pontos leszamolassal. Visszaad: P(opt), P(ervenyes), atlagos koltsegres
    (ervenyes alapallapotokon) sigma-nkent; kvantalasnal ugyanez b-nkent (holtversenynel egyenletes valasztas)."""
    s = form.scale(norm)
    w = form.w() / s
    c0 = form.const / s
    T = form.T
    Zn = rng.standard_normal((T, n_draw))
    sig = np.asarray(sigmas, float)
    K = len(sig)
    # kezdo legjobb: a zajmentes optimum allapota (pontos; ezzel a metszes a kezdetektol mukodik)
    zs = form.spins_of_assignment(opt_assign)[None, :]
    Ss = form.monomials(zs)
    E0s = float(c0 + (Ss @ w)[0])
    Ns = (Ss @ Zn)[0]
    opt_idx = int(np.asarray(opt_assign) @ form.strides)
    best_val = E0s + sig[:, None] * Ns[None, :]
    best_idx = np.full((K, n_draw), opt_idx, dtype=np.int64)
    # kvantalas
    steps = np.array([2.0 ** (1 - b) for b in qbits])
    Wq = np.round(w[:, None] / steps[None, :]) * steps[None, :]
    qbest = np.full(len(qbits), np.inf)
    qcnt = np.zeros(len(qbits))
    qopt = np.zeros(len(qbits))
    qval = np.zeros(len(qbits))
    qtol = 1e-9
    # diagnosztika
    e_valid_min, e_inval_min = np.inf, np.inf
    N = form.n_states()
    for st in range(0, N, chunk):
        Z, idx = form.chunk_spins(st, min(N, st + chunk))
        S = form.monomials(Z)
        E0 = c0 + S @ w
        val = idx >= 0
        if val.any():
            e_valid_min = min(e_valid_min, float(E0[val].min()))
        if (~val).any():
            e_inval_min = min(e_inval_min, float(E0[~val].min()))
        Nz = S @ Zn
        lowN = Nz.min(1)
        for si in range(K):
            sg = sig[si]
            thr = best_val[si].max()
            cand = np.nonzero(E0 + sg * lowN < thr)[0]
            if cand.size == 0:
                continue
            Et = E0[cand, None] + sg * Nz[cand]
            am = Et.argmin(0)
            v = Et[am, np.arange(n_draw)]
            upd = v < best_val[si]
            if upd.any():
                best_val[si, upd] = v[upd]
                best_idx[si, upd] = idx[cand[am[upd]]]
        Eq = S @ Wq
        is_opt = val & np.isclose(ctrue[np.where(val, idx, 0)], opt, rtol=1e-9, atol=1e-15)
        for bi in range(len(qbits)):
            col = Eq[:, bi]
            mn = col.min()
            if mn < qbest[bi] - qtol:
                qbest[bi], qcnt[bi], qopt[bi], qval[bi] = mn, 0, 0, 0
            if mn <= qbest[bi] + qtol:
                sel = col <= qbest[bi] + qtol
                qcnt[bi] += sel.sum()
                qopt[bi] += (sel & is_opt).sum()
                qval[bi] += (sel & val).sum()
    v = best_idx >= 0
    cc = ctrue[np.where(v, best_idx, 0)]
    isopt = v & np.isclose(cc, opt, rtol=1e-9, atol=1e-15)
    denom = opt if opt > 0 else 1.0
    gap = np.where(v, (cc - opt) / denom, np.nan)
    with np.errstate(invalid="ignore"):
        gap_mean = [float(np.nanmean(g)) if np.isfinite(g).any() else None for g in gap]
    c_sorted = np.unique(np.round(ctrue, 12))
    c2 = float(c_sorted[c_sorted > opt + 1e-12 * max(1, abs(opt))].min()) if (c_sorted > opt + 1e-12 * max(1, abs(opt))).any() else None
    return dict(label=form.label, kind=form.kind, strength=form.strength, norm=norm, n=form.n, T=T, scale=s,
                sigmas=[float(x) for x in sig], n_draw=n_draw,
                p_opt=[float(x) for x in isopt.mean(1)], p_valid=[float(x) for x in v.mean(1)], gap=gap_mean,
                qbits=list(qbits), q_p_opt=[float(x) for x in qopt / qcnt], q_p_valid=[float(x) for x in qval / qcnt],
                gap_cost_norm=(None if c2 is None else (c2 - opt) / s),
                gap_inval_norm=(None if not np.isfinite(e_inval_min) else e_inval_min - E0s),
                e_valid_min_minus_opt=e_valid_min - E0s)


def crossing(sig, P, level):
    """Az elso sigma, ahol P (a sigma-racson) 'level' ala esik; log-linearis interpolacio.
    Visszaad: (ertek, jelzo) jelzo: '=' interpolalt, '<' mar a legkisebb sigman alatta, '>' sosem esik ala."""
    sig = np.asarray(sig, float)
    P = np.asarray(P, float)
    if P[0] < level:
        return float(sig[0]), "<"
    for i in range(1, len(sig)):
        if P[i] < level:
            x0, x1 = math.log10(sig[i - 1]), math.log10(sig[i])
            y0, y1 = P[i - 1], P[i]
            t = (y0 - level) / (y0 - y1) if y0 != y1 else 0.0
            return float(10 ** (x0 + t * (x1 - x0))), "="
    return float(sig[-1]), ">"


def bits_needed(qbits, P, level):
    for b, v in zip(qbits, P):
        if v >= level and all(x >= level for x in P[qbits.index(b):]):
            return b
    return None


def n99(P):
    if P <= 0:
        return math.inf
    if P >= 1:
        return 1
    return math.ceil(math.log(0.01) / math.log(1 - P))
