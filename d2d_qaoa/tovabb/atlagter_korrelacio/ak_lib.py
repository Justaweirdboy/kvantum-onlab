"""Atlagter-QAOA (szorzatallapotu, TDVP/Hartree), Potts atlagter-hokezeles (Peterson-Soderberg), pontos QAOA (d2d_scale.Sim),
kozos rampakereso, korrelacios modellek (szorzat, Chow-Liu-fa, paros es harmadrendu max-entropia IPF-fel).

Csak szimulacio. A projektmodulokat csak importalja (nem modositja), __pycache__-t nem ir, semmit nem kuld be,
kvantumplatformot nem hiv, hitelesito adathoz nem nyul. Kimenet csak ebbe a mappaba.

Konvenciok (d2d_scale / d2d_v3): U_C = exp(-i g C/scale), U_M = exp(-i b H_M), H_M = -sum_gyuru (XX+YY) soros elsorrenddel,
W-kezdes (minden regiszter egyenletes a 3 one-hot allapoton), rampa g_l = dg (l-1/2)/r, b_l = db (1-(l-1/2)/r).
Regiszter-opcio: 0..m-1 csatorna, m = elutasitas.
"""
import os
import sys

sys.dont_write_bytecode = True
_NT = os.environ.get("AK_THREADS", "2")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = _NT

import json  # noqa: E402
import math  # noqa: E402

import numpy as np  # noqa: E402

PROJ = r"C:\Users\Laszlo\kvantum-onlab\d2d_qaoa"
sys.path.insert(0, PROJ)
import d2d_scale as S  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
HARD = os.path.join(PROJ, "hullam2", "nehezseg", "peldanykeszlet")
PS = (6, 8, 10, 12)
SEL = list(range(0, 10))          # i00-i09: rampavalaszto
TEST = list(range(10, 30))        # i10-i29: teszt (i20-i29: a korabbi probaban nem latott resz)
RS_EXACT = (12, 32, 64)
KS = (0.25, 0.5, 1, 2, 4, 8, 16, 32, 64)
K_MAX = 64


def low_priority():
    V3.set_low_priority()


def save(path, data):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f)
    os.replace(tmp, path)


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


# ----------------------------------------------------------------------------- peldanyok
def load_hard(p, i):
    with open(os.path.join(HARD, f"d2d_p{p:02d}_i{i:02d}.json"), encoding="utf-8") as f:
        d = json.load(f)
    return dict(p=d["p"], m=d["m"], beta=np.array(d["beta"], float), gamma=np.array(d["gamma"], float), name=d["name"],
                n_optimal=int(d["n_optimal"]), opt=float(d["optimum"]),
                basin=float(d["difficulty"]["basin_opt_uniform_start"]))


def idx_digits(idx, p, s=3):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.zeros((len(idx), p), dtype=np.int64)
    rem = idx.copy()
    for k in range(p - 1, -1, -1):
        out[:, k] = rem % s
        rem //= s
    return out


class Prob:
    """Egy peldany: pontos szimulator + az atlagter-modellekhez szukseges W, gamma, scale, optimum-digitek."""

    def __init__(self, inst, need_sim=True):
        self.inst = inst
        p, m = inst["p"], inst["m"]
        s = m + 1
        self.p, self.m, self.s = p, m, s
        W = np.zeros((p, p, s))
        W[:, :, :m] = inst["beta"] + inst["beta"].transpose(1, 0, 2)
        W[np.arange(p), np.arange(p), :] = 0.0
        self.W = W
        self.gamma = np.asarray(inst["gamma"], float)
        if need_sim:
            self.sim = S.Sim(inst)
            self.scale = self.sim.scale
            self.c = self.sim.c
            self.e_w = self.sim.e_w
            self.opt = self.sim.opt
            self.opt_idx = np.nonzero(self.sim.is_opt)[0]
        else:
            self.sim = None
            self.scale = S.scale_of(inst)
            C = S.cost_table(inst).ravel()
            self.c, self.e_w, self.opt = C, float(C.mean()), float(C.min())
            self.opt_idx = np.nonzero(C == self.opt)[0]
        self.opt_dig = idx_digits(self.opt_idx, p, s)

    # --- product distributions (n: (..., p, s))
    def popt_prod(self, n):
        """P(opt) egy szorzateloszlasra, az optimum-digitekbol (nem a 3^p kulso szorzatbol)."""
        g = n[..., np.arange(self.p)[None, :], self.opt_dig]          # (..., n_opt, p)
        return np.prod(g, axis=-1).sum(axis=-1)

    def energy_prod(self, n):
        """<C> szorzateloszlason: sum_k gamma_k n_km + 1/2 sum_{k!=l} sum_c W_klc n_kc n_lc."""
        lin = n[..., self.m] @ self.gamma
        quad = 0.5 * np.einsum("klc,...kc,...lc->...", self.W, n, n)
        return lin + quad

    # --- exact
    def exact_probs(self, dg, db, r):
        return self.sim.probs(dg, db, r)


def mixer_batch(betas, s=3, edges=None):
    """Vektorizalt Sim.mixer: betas (G,) -> (G, s, s), soros gyuru, E = exp(+i b (XX+YY)) elenkent."""
    if edges is None:
        edges = [(i, (i + 1) % s) for i in range(s)]
    betas = np.asarray(betas, float)
    G = len(betas)
    M = np.broadcast_to(np.eye(s, dtype=complex), (G, s, s)).copy()
    c, sn = np.cos(2 * betas), 1j * np.sin(2 * betas)
    for a, b in edges:
        E = np.broadcast_to(np.eye(s, dtype=complex), (G, s, s)).copy()
        E[:, a, a] = c
        E[:, b, b] = c
        E[:, a, b] = sn
        E[:, b, a] = sn
        M = E @ M
    return M


# ----------------------------------------------------------------------------- atlagter-QAOA
def mf_qaoa(probs, dgs, dbs, r):
    """Szorzatallapotu QAOA tobb peldanyon es rampan egyszerre.
    probs: lista Prob (azonos p, m); dgs, dbs: (G,). Visszaad: n (I, G, p, s) vegso regiszter-marginalisok.
    Retegenkent: a k. regiszter fazisa exp(-i g h_kc/scale), h_kc = sum_l W_klc n_lc + gamma_k [c = m] (a <C> gradiense,
    ami a szorzatallapotu TDVP effektiv tere; a fazisreteg n-et nem valtoztatja, igy a reteg pontosan integralt),
    utana ugyanaz a 3x3 keverő, mint a pontos szimulatorban."""
    I = len(probs)
    p, s, m = probs[0].p, probs[0].s, probs[0].m
    W = np.stack([pr.W for pr in probs])                  # (I, p, p, s)
    gam = np.stack([pr.gamma for pr in probs])            # (I, p)
    sc = np.array([pr.scale for pr in probs])[:, None, None, None]
    dgs, dbs = np.asarray(dgs, float), np.asarray(dbs, float)
    G = len(dgs)
    ls = (np.arange(1, r + 1) - 0.5) / r
    edges = probs[0].sim.edges if probs[0].sim is not None else None
    psi = np.full((I, G, p, s), 1 / math.sqrt(s), dtype=complex)
    for l in range(r):
        n = psi.real ** 2 + psi.imag ** 2
        h = np.einsum("iklc,iglc->igkc", W, n)
        h[..., m] = gam[:, None, :]
        psi = psi * np.exp(-1j * (dgs * ls[l])[None, :, None, None] * h / sc)
        Mx = mixer_batch(dbs * (1 - ls[l]), s, edges)      # (G, s, s)
        psi = np.einsum("igkc,gdc->igkd", psi, Mx)
    return psi.real ** 2 + psi.imag ** 2


# ----------------------------------------------------------------------------- Potts-MFA
def potts_mfa(probs, T0s, T1s, n):
    """Peterson-Soderberg Potts atlagter-hokezeles: n soros (Gauss-Seidel) sopres, T geometrikusan T0 -> T1, a ter a
    QAOA-val azonos normalassal (h/scale). Egyenletes indulas. Visszaad v (I, G, p, s)."""
    I = len(probs)
    p, s, m = probs[0].p, probs[0].s, probs[0].m
    W = np.stack([pr.W for pr in probs]) / np.array([pr.scale for pr in probs])[:, None, None, None]
    gam = np.stack([pr.gamma for pr in probs]) / np.array([pr.scale for pr in probs])[:, None]
    T0s, T1s = np.asarray(T0s, float), np.asarray(T1s, float)
    G = len(T0s)
    v = np.full((I, G, p, s), 1.0 / s)
    for t in range(n):
        T = T0s * (T1s / T0s) ** (t / (n - 1)) if n > 1 else T1s
        for k in range(p):
            h = np.einsum("ilc,iglc->igc", W[:, k], v)
            h[..., m] = gam[:, k][:, None]
            x = -h / T[None, :, None]
            x -= x.max(axis=-1, keepdims=True)
            e = np.exp(x)
            v[:, :, k, :] = e / e.sum(axis=-1, keepdims=True)
    return v


# ----------------------------------------------------------------------------- kozos rampakereso (log-racs)
def log_search(evalf, x0, y0, fx, fy, nx=11, ny=11, rules=("E", "Q"), max_shift=4, refine=(2, 4)):
    """Ugyanaz az eljaras minden modszerre. Durva log-racs nx x ny (lepes fx, fy szorzo) a (x0, y0) kezdoponttol;
    ha a legjobb a racs szelen van, az ablakot oda tolja (legfeljebb max_shift-szer); utana 5x5-os finomitas a lepes
    gyokevel (refine[0]), majd negyedik gyokevel (refine[1]). evalf(xs, ys) -> dict(E=(I, G), Q=(I, G)) peldanyonkent.
    rules: E = atlagos <C>/<C>_W minimalasa (optimumot nem hasznal, elsodleges); Q = atlagos P(opt) maximalasa (masodlagos).
    Visszaad: {rule: dict(x, y, val, interior, shifts, n_eval)} es a cache-t (minden kiertekelt pont peldanyonkenti ertekei)."""
    cache = {}

    def ev(pts):
        new = [pt for pt in pts if pt not in cache]
        if new:
            out = evalf(np.array([a for a, _ in new]), np.array([b for _, b in new]))
            for j, pt in enumerate(new):
                cache[pt] = (out["E"][:, j].copy(), out["Q"][:, j].copy())

    def obj(pt, rule):
        e, q = cache[pt]
        return float(e.mean()) if rule == "E" else -float(q.mean())

    def key(x, y):
        return (round(float(x), 10), round(float(y), 10))

    cx = np.log(x0) + np.log(fx) * (np.arange(nx) - 0)
    cy = np.log(y0) + np.log(fy) * (np.arange(ny) - 0)
    grid = [key(math.exp(a), math.exp(b)) for a in cx for b in cy]
    ev(grid)
    res = {}
    for rule in rules:
        lx0, ly0 = np.log(x0), np.log(y0)
        ix0, iy0 = 0, 0
        shifts = 0
        while True:
            xs = lx0 + np.log(fx) * (np.arange(nx) + ix0)
            ys = ly0 + np.log(fy) * (np.arange(ny) + iy0)
            pts = [key(math.exp(a), math.exp(b)) for a in xs for b in ys]
            ev(pts)
            vals = np.array([obj(pt, rule) for pt in pts]).reshape(nx, ny)
            a, b = np.unravel_index(np.argmin(vals), vals.shape)
            interior = bool(0 < a < nx - 1 and 0 < b < ny - 1)
            if interior or shifts >= max_shift:
                break
            ix0 += (a - nx // 2) if (a == 0 or a == nx - 1) else 0
            iy0 += (b - ny // 2) if (b == 0 or b == ny - 1) else 0
            shifts += 1
        bx, by = xs[a], ys[b]
        for div in refine:
            sx, sy = np.log(fx) / div, np.log(fy) / div
            pts = [key(math.exp(bx + sx * i), math.exp(by + sy * j)) for i in range(-2, 3) for j in range(-2, 3)]
            ev(pts)
            vals = np.array([obj(pt, rule) for pt in pts])
            best = pts[int(np.argmin(vals))]
            bx, by = math.log(best[0]), math.log(best[1])
        best = key(math.exp(bx), math.exp(by))
        res[rule] = dict(x=best[0], y=best[1], val=obj(best, rule), E_sel=float(cache[best][0].mean()),
                         Q_sel=float(cache[best][1].mean()), interior=interior, shifts=shifts)
    for rule in rules:
        res[rule]["n_eval"] = len(cache)
    return res, cache


# ----------------------------------------------------------------------------- evaluatorok a keresohoz
def eval_exact(probs, r, batch=4):
    def f(xs, ys):
        E = np.zeros((len(probs), len(xs)))
        Q = np.zeros_like(E)
        ls = (np.arange(1, r + 1) - 0.5) / r
        order = np.argsort(ys, kind="stable")
        for i, pr in enumerate(probs):
            sim = pr.sim
            j0 = 0
            while j0 < len(order):                         # azonos db-ju pontok egy batch-ben (kozos keverők)
                jj = [order[j0]]
                while j0 + len(jj) < len(order) and ys[order[j0 + len(jj)]] == ys[jj[0]] and len(jj) < batch:
                    jj.append(order[j0 + len(jj)])
                G = xs[jj][:, None] * ls[None, :]
                P = sim.evolve(G, ys[jj[0]] * (1 - ls))
                E[i, jj] = P @ sim.c / sim.e_w
                Q[i, jj] = P[:, sim.is_opt].sum(axis=1)
                j0 += len(jj)
        return dict(E=E, Q=Q)
    return f


def eval_mf(probs, r):
    def f(xs, ys):
        n = mf_qaoa(probs, xs, ys, r)
        E = np.stack([probs[i].energy_prod(n[i]) / probs[i].e_w for i in range(len(probs))])
        Q = np.stack([probs[i].popt_prod(n[i]) for i in range(len(probs))])
        return dict(E=E, Q=Q)
    return f


def eval_mfa(probs, n_sw):
    def f(xs, ys):
        v = potts_mfa(probs, xs, ys, n_sw)
        E = np.stack([probs[i].energy_prod(v[i]) / probs[i].e_w for i in range(len(probs))])
        Q = np.stack([probs[i].popt_prod(v[i]) for i in range(len(probs))])
        return dict(E=E, Q=Q)
    return f


# kozos durva racsok (log): QAOA (dg, db), Potts (T0, T1)
GRID_QAOA = dict(x0=0.25, y0=0.02, fx=math.sqrt(2), fy=math.sqrt(2))        # dg 0.25..8, db 0.02..0.64
GRID_MFA = dict(x0=0.02, y0=0.001, fx=2.0, fy=2.0)                          # T0 0.02..20.5, T1 0.001..1.02


# ----------------------------------------------------------------------------- korrelacios modellek
def marginals(P, p, s=3):
    T = P.reshape((s,) * p)
    return np.stack([T.sum(axis=tuple(a for a in range(p) if a != k)) for k in range(p)])


def pair_tables(P, p, s=3):
    T = P.reshape((s,) * p)
    out = {}
    for k in range(p):
        for l in range(k + 1, p):
            out[(k, l)] = T.sum(axis=tuple(a for a in range(p) if a not in (k, l)))
    return out


def mutual_info(J, m1, m2):
    with np.errstate(divide="ignore", invalid="ignore"):
        t = J * np.log(J / np.outer(m1, m2))
    return float(np.nansum(np.where(J > 0, t, 0.0)))


def chow_liu_edges(m1, m2, p):
    """Max. feszitofa (Prim) a paronkenti kolcsonos informacion; gyoker a 0. regiszter. Visszaad (szulo, gyerek) listat."""
    MI = np.zeros((p, p))
    for (k, l), J in m2.items():
        MI[k, l] = MI[l, k] = mutual_info(J, m1[k], m1[l])
    intree = [0]
    edges = []
    while len(intree) < p:
        best = None
        for a in intree:
            for b in range(p):
                if b in intree:
                    continue
                if best is None or MI[a, b] > MI[best]:
                    best = (a, b)
        edges.append(best)
        intree.append(best[1])
    return edges, MI


def pair_of(m2, a, b):
    """J[x_a, x_b] a paros tablakbol (barmelyik sorrendben)."""
    return m2[(a, b)] if a < b else m2[(b, a)].T


def tree_logp_table(m1, m2, edges, p, s=3):
    """log P_fa(x) teljes tablaja (3^p): P = P(x_0) prod P(x_b | x_a). Nulla marginalis -> -inf."""
    with np.errstate(divide="ignore"):
        L = np.log(m1[0]).reshape([s] + [1] * (p - 1))
        L = np.broadcast_to(L, (s,) * p).copy()
        for a, b in edges:
            J = pair_of(m2, a, b)
            cond = np.where(m1[a][:, None] > 0, J / np.maximum(m1[a][:, None], 1e-300), 0.0)
            sh = [1] * p
            sh[a] = s
            sh[b] = s
            L = L + np.log(cond).reshape(sh) if a < b else L + np.log(cond.T).reshape(sh)
    return L.ravel()


def popt_tree(m1, m2, edges, opt_dig):
    q = 0.0
    for o in opt_dig:
        v = m1[0][o[0]]
        for a, b in edges:
            J = pair_of(m2, a, b)
            v *= J[o[a], o[b]] / m1[a][o[a]] if m1[a][o[a]] > 0 else 0.0
        q += v
    return float(q)


def ipf(P, p, order=2, s=3, tol=1e-9, max_sweeps=2000, P0=None):
    """Max-entropias modell az osszes order-rendu (2: paros, 3: harmas) marginalis illesztesevel, IPF-fel a teljes 3^p
    tablan. Visszaad (Q, max marginalis-hiba, sopresek szama)."""
    import itertools
    subsets = list(itertools.combinations(range(p), order))

    def view(X, A):
        """A 3^p vektor nezete (pre, s, mid, s, ..., post) alakban: masolas nelkul, a kivalasztott tengelyek kozott osszevonva."""
        shp, keep, prev = [], [], -1
        for a in A:
            shp.append(s ** (a - prev - 1))
            shp.append(s)
            keep.append(len(shp) - 1)
            prev = a
        shp.append(s ** (p - prev - 1))
        red = tuple(i for i in range(len(shp)) if i not in keep)
        return X.reshape(shp), red

    flat = np.ascontiguousarray(P.ravel())
    targets = {}
    for A in subsets:
        Xv, red = view(flat, A)
        targets[A] = Xv.sum(axis=red)
    Q = np.full(s ** p, 1.0 / s ** p) if P0 is None else np.ascontiguousarray(P0.ravel()).copy()
    err = np.inf
    sw = 0
    for sw in range(1, max_sweeps + 1):
        err = 0.0
        for A in subsets:
            Qv, red = view(Q, A)
            cur = Qv.sum(axis=red)
            err = max(err, float(np.abs(cur - targets[A]).max()))
            with np.errstate(divide="ignore", invalid="ignore"):
                f = np.where(cur > 0, targets[A] / cur, 0.0)
            sh = [1] * Qv.ndim
            for i, ax in enumerate(sorted(set(range(Qv.ndim)) - set(red))):
                sh[ax] = s
            Qv *= f.reshape(sh)
        if err < tol:
            break
    return Q, err, sw


def kl(P, Q):
    m = P > 0
    with np.errstate(divide="ignore"):
        return float(np.sum(P[m] * (np.log(P[m]) - np.log(np.maximum(Q[m], 1e-300)))))
