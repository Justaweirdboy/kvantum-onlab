"""Kozos eszkozok a nehezseg_koltseg elemzeshez: peldanyok, vektoros koltseg/mezo, 1-opt / SA / tabu kiertekeles-szamlalassal,
linearizalt ILP (scipy.optimize.milp, HiGHS) es LP-korlatok (naiv, haromszog- es klikkvagasokkal).

Csak olvassa a projekt moduljait; minden kimenet ebbe a mappaba kerul. Hardver, halozat, hitelesito adat: nincs.
Szalak: 1 (a BLAS-t az import elott 1 szalra allitjuk; a HiGHS MIP-keresese soros).

Koltseg (a projekt d2d_qaoa.assign_cost-ja): a[k] in 0..M-1 csatorna, a[k] = M elutasitas;
  C(a) = sum_{k: a_k = M} gamma_k + sum_{k<l, a_k = a_l < M} W[k,l,a_k],   W = beta + beta^T.
Kiertekeles-szamlalas (a projekt konvencioja, d2d_scale.ls_evals): egy szomszed koltsege = 1 kiertekeles; egy 1-opt-indulas
  1 + p*M*(lepesek+1) kiertekeles; SA-lepes = 1; tabu-iteracio = p*M (teljes szomszedsag).
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import itertools  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
from scipy import sparse  # noqa: E402
from scipy.optimize import Bounds, LinearConstraint, linprog, milp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
NEHEZ = os.path.join(PROJ, "hullam2", "nehezseg")
SETDIR = os.path.join(NEHEZ, "peldanykeszlet")
sys.path.insert(0, PROJ)
sys.path.insert(0, NEHEZ)

M = 2
S = M + 1
TOL = 1e-9
HIT_TOL = 1e-6      # talalat-detektalas a lepesenkent frissitett (lebegopontos) koltsegen


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def save_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=1, default=_np_default)
    os.replace(tmp, path)


def load_json(path, default=None):
    if not os.path.exists(path):
        return default
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def _np_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def n99(P):
    """Ismetlesszam a 99%-os sikerhez; P >= 1 -> 1, P <= 0 -> inf."""
    if P >= 1:
        return 1.0
    if P <= 0:
        return math.inf
    return math.log(0.01) / math.log1p(-P)


# ----------------------------------------------------------------------------- peldanyok
def _finish(d):
    beta = np.asarray(d["beta"], dtype=float)
    d["beta"] = beta
    d["W"] = beta + beta.transpose(1, 0, 2)
    d["gamma"] = np.asarray(d["gamma"], dtype=float)
    d["p"] = int(beta.shape[0])
    return d


def inst_v2(p, seed):
    """d2d_v2.make_instance_v2(p, 2, seed) valtozatlanul (beta Q = 8, gamma egesz [10, 30])."""
    import d2d_v2 as V
    d = V.make_instance_v2(p, M, seed)
    return _finish(dict(family="v2", name=f"v2_p{p:02d}_s{seed}", seed=int(seed), beta=d["beta"], gamma=d["gamma"]))


def inst_hard(p, i):
    """A 2. hullam nehez csaladja (peldanykeszlet, p = 4..12, 30 peldany/meret)."""
    with open(os.path.join(SETDIR, f"d2d_p{p:02d}_i{i:02d}.json"), encoding="utf-8") as f:
        d = json.load(f)
    return _finish(dict(family="hard", name=d["name"], seed=int(d["generator"]["seed"]), beta=d["beta"], gamma=d["gamma"],
                        opt_ref=float(d["optimum"]), n_opt_ref=int(d["n_optimal"]), t_target=int(d["generator"]["target_refusals"])))


HARDX_FILE = os.path.join(HERE, "hardx_instances.json")


def inst_hardx(p, i):
    """A nehez csalad kiterjesztese p > 12-re (nk_gen_hardx.py; heurisztikus hull-kalibralas)."""
    d = load_json(HARDX_FILE)[str(p)][i]
    import nehezseg_gen as G
    beta, _, _ = G.make_beta(p, d["seed"])
    return _finish(dict(family="hardx", name=d["name"], seed=int(d["seed"]), beta=beta, gamma=np.full(p, d["gamma_common"]),
                        t_target=int(d["t_target"])))


def get_inst(family, p, idx):
    if family == "v2":
        return inst_v2(p, idx)
    if family == "hard":
        return inst_hard(p, idx)
    if family == "hardx":
        return inst_hardx(p, idx)
    raise ValueError(family)


def cost_granularity(inst):
    """A koltsegertekek racsa (a beta egesz; gamma racionalis): a legkisebb pozitiv kulonbseg also becslese."""
    from fractions import Fraction
    den = 1
    for g in np.unique(inst["gamma"]):
        den = math.lcm(den, Fraction(float(g)).limit_denominator(10 ** 6).denominator)
    return 1.0 / den


# ----------------------------------------------------------------------------- vektoros koltseg es mezo
def costs(inst, A):
    """A: (R, p) egesz 0..M. Visszaad: (R,) koltseg."""
    A = np.atleast_2d(np.asarray(A))
    W, g = inst["W"], inst["gamma"]
    c = (A == M).astype(float) @ g
    for j in range(M):
        X = (A == j).astype(float)
        c += 0.5 * np.einsum("rk,kl,rl->r", X, W[:, :, j], X)
    return c


def fields(inst, A):
    """H[r,k,j] = j-re lepes utani 'sajat' koltsege k-nak: sum_l W[k,l,j][a_l = j] (j < M), gamma_k (j = M).
    Delta(k: a -> b) = H[k,b] - H[k,a]."""
    W, g = inst["W"], inst["gamma"]
    R, p = A.shape
    H = np.empty((R, p, S))
    for j in range(M):
        H[:, :, j] = (A == j).astype(float) @ W[:, :, j]
    H[:, :, M] = g[None, :]
    return H


def _apply(inst, H, A, rr, k, b):
    """rr futasokban a k[i] par a A[rr,k] -> b[i]-re lep; H es A helyben frissul."""
    if rr.size == 0:
        return
    W = inst["W"]
    a = A[rr, k]
    sel = a < M
    if sel.any():
        H[rr[sel], :, a[sel]] -= W[:, k[sel], a[sel]].T
    sel = b < M
    if sel.any():
        H[rr[sel], :, b[sel]] += W[:, k[sel], b[sel]].T
    A[rr, k] = b


def one_opt(inst, A0):
    """Legjobb-javitasos 1-opt (a d2d_v2.local_search lepessorrendje: k, majd j; szigoru javitas 1e-12) R indulasbol egyszerre.
    Visszaad: (vegallapot (R,p), javito lepesek szama (R,), kiertekelesek (R,))."""
    A = np.array(A0, dtype=np.int64, copy=True)
    R, p = A.shape
    H = fields(inst, A)
    steps = np.zeros(R, dtype=np.int64)
    active = np.arange(R)
    arp = np.arange(p)
    while active.size:
        Hs = H[active]
        n = active.size
        cur = Hs[np.arange(n)[:, None], arp[None, :], A[active]]
        D = Hs - cur[:, :, None]
        D[np.arange(n)[:, None], arp[None, :], A[active]] = np.inf
        flat = D.reshape(n, -1)
        mv = flat.argmin(1)
        dv = flat[np.arange(n), mv]
        imp = dv < -1e-12
        rr = active[imp]
        _apply(inst, H, A, rr, mv[imp] // S, mv[imp] % S)
        steps[rr] += 1
        active = rr
    return A, steps, 1 + p * M * (steps + 1)


def move_scale(inst, rng, n=4000):
    """Az SA homersekleti skalaja: veletlen egy-par lepesek atlagos |Delta|-ja (mint nz_common.move_scale)."""
    p = inst["p"]
    A = rng.integers(0, S, (n, p))
    H = fields(inst, A)
    k = rng.integers(0, p, n)
    j = rng.integers(0, M, n)
    old = A[np.arange(n), k]
    j = j + (j >= old)
    d = np.abs(H[np.arange(n), k, j] - H[np.arange(n), k, old])
    return float(max(d.mean(), 1e-9))


def sa_runs(inst, R, L, f0, f1, rng, target=None, S0=None):
    """R fuggetlen SA-futas, L lepes (L kiertekeles + 1 kezdo), T geometrikusan f0*S0 -> f1*S0.
    Visszaad: (legjobb koltseg (R,), elso talalat kiertekelesszama (R,), -1 ha nincs; legjobb allapot (R,p))."""
    p = inst["p"]
    S0 = move_scale(inst, rng) if S0 is None else S0
    T0, T1 = f0 * S0, f1 * S0
    A = rng.integers(0, S, (R, p))
    H = fields(inst, A)
    c = costs(inst, A)
    best = c.copy()
    bestA = A.copy()
    ar = np.arange(R)
    hit = np.full(R, -1, dtype=np.int64)
    if target is not None:
        hit[c <= target + HIT_TOL] = 1
    lt = np.log(T1 / T0) / max(L - 1, 1)
    for t in range(L):
        T = T0 * math.exp(lt * t)
        k = rng.integers(0, p, R)
        j = rng.integers(0, M, R)
        old = A[ar, k]
        j = j + (j >= old)
        d = H[ar, k, j] - H[ar, k, old]
        acc = (d <= 0) | (rng.random(R) < np.exp(-np.maximum(d, 0) / T))
        rr = ar[acc]
        _apply(inst, H, A, rr, k[acc], j[acc])
        c[rr] += d[acc]
        better = c < best - 1e-12
        if better.any():
            best[better] = c[better]
            bestA[better] = A[better]
        if target is not None:
            newh = (hit < 0) & (c <= target + HIT_TOL)
            hit[newh] = t + 2
    return best, hit, bestA


def tabu_runs(inst, R, L, rng, target=None, ten=None, checkpoints=None):
    """R fuggetlen tabukereses, L iteracio, iteracionkent a teljes szomszedsag (p*M kiertekeles), a legjobb nem-tabu lepes
    (aspiracio: ha uj legjobbat ad). Tabu: a mozgatott par t ~ U[ten_lo, ten_hi] iteracioig nem mozdulhat. Egyenlosegnel veletlen.
    Visszaad: (legjobb koltseg, elso talalat kiertekelesszama (-1 ha nincs), legjobb allapot)."""
    p = inst["p"]
    lo, hi = ten if ten is not None else tabu_tenure(p)
    A = rng.integers(0, S, (R, p))
    H = fields(inst, A)
    c = costs(inst, A)
    best = c.copy()
    bestA = A.copy()
    ar = np.arange(R)
    arp = np.arange(p)
    until = np.zeros((R, p), dtype=np.int64)
    hit = np.full(R, -1, dtype=np.int64)
    if target is not None:
        hit[c <= target + HIT_TOL] = 1
    cps = sorted(set(int(x) for x in checkpoints if x < L)) if checkpoints is not None else []
    cp_best = []
    ci = 0
    for it in range(L):
        cur = H[ar[:, None], arp[None, :], A]
        D = H - cur[:, :, None]
        D[ar[:, None], arp[None, :], A] = np.inf
        tab = (until > it)[:, :, None]
        asp = (c[:, None, None] + D) < best[:, None, None] - 1e-12
        Dm = np.where(tab & ~asp, np.inf, D)
        flat = Dm.reshape(R, -1) + 1e-7 * rng.random((R, p * S))
        mv = flat.argmin(1)
        k, b = mv // S, mv % S
        d = D[ar, k, b]
        ok = np.isfinite(d)
        rr = ar[ok]
        _apply(inst, H, A, rr, k[ok], b[ok])
        c[rr] += d[ok]
        until[rr, k[ok]] = it + 1 + rng.integers(lo, hi + 1, rr.size)
        better = c < best - 1e-12
        if better.any():
            best[better] = c[better]
            bestA[better] = A[better]
        if target is not None:
            newh = (hit < 0) & (c <= target + HIT_TOL)
            hit[newh] = 1 + (it + 1) * p * M
        while ci < len(cps) and cps[ci] == it:
            cp_best.append(best.copy())
            ci += 1
    if checkpoints is not None:
        return best, hit, bestA, (np.array(cps), np.array(cp_best))
    return best, hit, bestA


def tabu_tenure(p):
    return max(1, p // 8), max(2, p // 4)


# ----------------------------------------------------------------------------- ILP (linearizalt) es LP-korlatok
def cut_rows(inst, pairs, nx, triangles=False, global_clique=False):
    """Valid vagasok (egesz x mellett C(t,2) >= q t - q(q+1)/2, t = a j csatornan ulok szama egy klikkben), A z <= b alakban:
       haromszog (minden k<l<n, j):  x_kj + x_lj + x_nj - y_klj - y_knj - y_lnj <= 1;
       globalis klikk (j, q = 1..p-1): q sum_k x_kj - sum_{k<l} y_klj <= q(q+1)/2."""
    p = inst["p"]
    pid = {pr: i for i, pr in enumerate(pairs)}
    rows, cols, vals, rhs = [], [], [], []
    r = 0
    if triangles:
        for k, l, n in itertools.combinations(range(p), 3):
            for j in range(M):
                rows += [r] * 6
                cols += [k * S + j, l * S + j, n * S + j, nx + pid[(k, l)] * M + j, nx + pid[(k, n)] * M + j, nx + pid[(l, n)] * M + j]
                vals += [1, 1, 1, -1, -1, -1]
                rhs.append(1.0)
                r += 1
    if global_clique:
        for j in range(M):
            for q in range(1, p):
                rows += [r] * (p + len(pairs))
                cols += [k * S + j for k in range(p)] + [nx + i * M + j for i in range(len(pairs))]
                vals += [q] * p + [-1] * len(pairs)
                rhs.append(q * (q + 1) / 2)
                r += 1
    return sparse.csr_matrix((vals, (rows, cols)), shape=(r, nx + len(pairs) * M)), np.array(rhs)


def ilp_model(inst, y_int=False, cuts=()):
    """x_{k,j} binaris (one-hot, j = M elutasitas); y_{kl,j} >= x_kj + x_lj - 1, 0 <= y <= 1 (a minimalizalas miatt y = AND).
    cuts: ('tri', 'glob') reszhalmaza -> a cut_rows vagasai elore hozzaadva (erositett modell)."""
    p, W, g = inst["p"], inst["W"], inst["gamma"]
    pairs = [(k, l) for k in range(p) for l in range(k + 1, p)]
    nx, ny = p * S, len(pairs) * M
    c = np.zeros(nx + ny)
    for k in range(p):
        c[k * S + M] = g[k]
    rows, cols, vals, lo, hi = [], [], [], [], []
    r = 0
    for k in range(p):
        rows += [r] * S
        cols += list(range(k * S, (k + 1) * S))
        vals += [1.0] * S
        lo.append(1.0)
        hi.append(1.0)
        r += 1
    for i, (k, l) in enumerate(pairs):
        for j in range(M):
            yi = nx + i * M + j
            c[yi] = W[k, l, j]
            rows += [r, r, r]
            cols += [k * S + j, l * S + j, yi]
            vals += [1.0, 1.0, -1.0]
            lo.append(-np.inf)
            hi.append(1.0)
            r += 1
    A = sparse.csr_matrix((vals, (rows, cols)), shape=(r, nx + ny))
    lo, hi = np.array(lo), np.array(hi)
    if cuts:
        Ac, bc = cut_rows(inst, pairs, nx, "tri" in cuts, "glob" in cuts)
        A = sparse.vstack([A, Ac]).tocsr()
        lo = np.r_[lo, np.full(len(bc), -np.inf)]
        hi = np.r_[hi, bc]
    integ = np.r_[np.ones(nx), np.ones(ny) if y_int else np.zeros(ny)]
    return dict(c=c, A=A, lo=lo, hi=hi, integ=integ, nx=nx, ny=ny, pairs=pairs)


def ilp_solve(inst, time_limit=300.0, y_int=False, node_limit=None, presolve=True, cuts=()):
    mdl = ilp_model(inst, y_int, cuts)
    opts = dict(time_limit=float(time_limit), mip_rel_gap=0.0, presolve=presolve, disp=False)
    if node_limit is not None:
        opts["node_limit"] = int(node_limit)
    t0, c0 = time.perf_counter(), time.process_time()
    res = milp(mdl["c"], constraints=LinearConstraint(mdl["A"], mdl["lo"], mdl["hi"]), integrality=mdl["integ"],
               bounds=Bounds(0, 1), options=opts)
    dt, dc = time.perf_counter() - t0, time.process_time() - c0
    out = dict(status=int(res.status), message=str(res.message), time_s=dt, cpu_s=dc, nodes=int(res.mip_node_count) if getattr(res, "mip_node_count", None) is not None else -1,
               dual=float(getattr(res, "mip_dual_bound", np.nan)), gap=float(getattr(res, "mip_gap", np.nan)))
    if res.x is not None:
        x = np.rint(res.x[: mdl["nx"]]).reshape(inst["p"], S)
        a = x.argmax(1)
        out["fun"] = float(res.fun)
        out["assign"] = a.tolist()
        out["cost_check"] = float(costs(inst, a[None, :])[0])
        out["n_refused"] = int((a == M).sum())
    else:
        out["fun"] = np.nan
    out["proven"] = bool(res.status == 0)
    return out


def lp_bound(inst, triangles=False, global_clique=False):
    """LP-relaxacio also korlatja (naiv: 0), opcionalisan a cut_rows vagasaival."""
    mdl = ilp_model(inst)
    p = inst["p"]
    A_ub, b_ub = [mdl["A"][p:]], [mdl["hi"][p:]]
    n_cuts = 0
    if triangles or global_clique:
        Ac, bc = cut_rows(inst, mdl["pairs"], mdl["nx"], triangles, global_clique)
        A_ub.append(Ac)
        b_ub.append(bc)
        n_cuts = len(bc)
    t0 = time.perf_counter()
    res = linprog(mdl["c"], A_ub=sparse.vstack(A_ub).tocsr(), b_ub=np.concatenate(b_ub), A_eq=mdl["A"][:p], b_eq=mdl["hi"][:p],
                  bounds=(0, 1), method="highs")
    return dict(bound=float(res.fun), status=int(res.status), time_s=time.perf_counter() - t0, n_cuts=n_cuts)
