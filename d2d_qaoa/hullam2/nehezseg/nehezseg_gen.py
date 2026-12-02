"""Determinisztikus D2D-peldanygenerator, ahol az elutasitas valoban szamit ("nehezseg" csalad).

Onallo (csak numpy). A beta a d2d_v2.make_instance_v2-vel bitre egyezik (az onteszt ellenorzi); a gamma-t NEM a [10,30] egeszekbol huzzuk,
hanem peldanyonkent kalibraljuk: kozos gamma, amelynel az optimum pontosan T(p) parat utasit el (az interferencia-koltseg lower convex hull-janak
megfelelo csucsat valasztjuk, a gamma-szakasz kozepe, igy az optimum nem degeneralt).

    T(p) = max(1, round(0.3 p)), de legfeljebb p-3      (p=4:1, 6:2, 8:2, 10:3, 12:4)
  (p-2 elutasitasnal a ket megtartott par kulon csatornan 0 koltseggel ules -> az optimum mindig 2-szeresen degeneralt: ezt kizarjuk)

Elfogadasi szuro (a kalibralt peldanyokra, a seed-ek novekvo sorrendjeben):
  F1  az optimum (majdnem) egyedi (n_opt <= 2; p=4-en az egesz-ertekű beta miatt gyakori az egyenlo koltsegu pár) es MINDEN optimum pontosan T(p) parat utasit el;
  F2  a nem-orakulumos trivialis alapvonalak gyengek: elutasitas nelkuli tipp = 0 (T>=1), '(p-1) veletlen + 1 legjobb valasz' <= 0.1 (p>=6-on T>=2 miatt 0; p=4-en T=1 mellett nem 0), es a 'gamma_k < I_k/2 -> elutasit' szabaly P(opt) <= 0.05;
  F3  az 1-opt nem trivialis: legalabb 3 szigoru lokalis minimum (minden szomszed szigoruan dragabb), es az optimum medencéje egyenletes kezdesbol <= 0.5.
Seed-ek: p-nkent 100000 + 10000 p-tol novekvo (disjunkt a v3 1000-1064, a d2d_scale 2000-2029/3000-3009 es a soproes 4000-5019 magjaitol).

Hasznalat:  python nehezseg_gen.py --selftest
            from nehezseg_gen import generate; inst = generate(8, 5)     # 8 par, 5. elfogadott peldany
"""
import itertools
import sys

import numpy as np

M = 2
ALPHA = 3.5
QLEV = 8
TOL = 1e-9
FAMILY = dict(name="d2d-reject-hard-v1", m=M, target_refusals="max(1, round(0.3 p)) <= p-3", beta="d2d_v2.make_instance_v2 (Q=8, alpha=3.5)",
              gamma="common, calibrated to the midpoint of the hull segment of T(p) refusals", asym_scale=1.0)


def target_refusals(p):
    return min(max(1, int(round(0.3 * p))), p - 3)


def seed_start(p):
    return 100000 + 10000 * p


# ---------------------------------------------------------------- beta (a make_instance_v2 masolata, numpy-only)
def make_beta(p, seed, m=M, Q=QLEV):
    rng = np.random.default_rng([seed, p, m, 2])
    pts = rng.uniform(0, 500, (p, 2))
    P = rng.uniform(1, 10, p)
    h = np.clip(rng.rayleigh(1.0, (p, p, m)), 0, 1000)
    d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
    off = ~np.eye(p, dtype=bool)
    dd = np.where(off, d, 1.0)
    raw = P[:, None, None] * h ** 2 / (dd[:, :, None] ** ALPHA)
    mask = np.broadcast_to(off[:, :, None], raw.shape)
    L = np.log10(raw[mask])
    lo, hi = L.min(), L.max()
    q = np.ones_like(raw) if hi == lo else np.rint(1 + (Q - 1) * (np.log10(np.where(mask, raw, 1.0)) - lo) / (hi - lo))
    return np.where(mask, q, 0.0), pts, P


# ---------------------------------------------------------------- koltsegtabla, optimum, 1-opt
def cost_tensor(beta, gamma):
    p, m = beta.shape[0], beta.shape[2]
    s = m + 1
    c = np.zeros((s,) * p)
    for k in range(p):
        sh = [1] * p
        sh[k] = s
        g = np.zeros(s)
        g[m] = gamma[k]
        c = c + g.reshape(sh)
        for l in range(k + 1, p):
            Mx = np.zeros((s, s))
            for j in range(m):
                Mx[j, j] = beta[k, l, j] + beta[l, k, j]
            sh2 = [1] * p
            sh2[k] = sh2[l] = s
            c = c + Mx.reshape(sh2)
    return c


def refusal_counts(p, m=M):
    idx = np.arange((m + 1) ** p)
    cnt = np.zeros(idx.size, dtype=np.int16)
    for k in range(p):
        cnt += ((idx // (m + 1) ** (p - 1 - k)) % (m + 1) == m)
    return cnt


def local_search_table(C):
    """Legjobb-javitasos 1-opt minden kezdobol (szigoru javitas, 1e-12); visszaadja a vegallapot-indexeket."""
    p, s = C.ndim, C.shape[0]
    N = C.size
    idx = np.arange(N).reshape(C.shape)
    best, nxt = C.copy(), idx.copy()
    strides = [s ** (p - 1 - k) for k in range(p)]
    for k in range(p):
        ak = np.arange(s).reshape([s if a == k else 1 for a in range(p)])
        for j in range(s):
            cand = np.broadcast_to(np.take(C, [j], axis=k), C.shape)
            upd = cand < best - 1e-12
            best = np.where(upd, cand, best)
            nxt = np.where(upd, idx + (j - ak) * strides[k], nxt)
    nxt = nxt.ravel()
    final = nxt.copy()
    while True:
        f2 = nxt[final]
        if (f2 == final).all():
            return final
        final = f2


def strict_minima(C):
    """Szigoru lokalis minimumok szama: minden szomszed szigoruan dragabb (1e-12)."""
    p, s = C.ndim, C.shape[0]
    bad = np.zeros(C.shape, dtype=bool)
    for k in range(p):
        ak = np.arange(s).reshape([s if a == k else 1 for a in range(p)])
        for j in range(s):
            cand = np.broadcast_to(np.take(C, [j], axis=k), C.shape)
            bad |= (cand <= C + 1e-12) & (ak != j)
    return int((~bad).sum())


def interference_total(beta):
    m = beta.shape[2]
    return (beta + beta.transpose(1, 0, 2)).sum(2).sum(1) / m


def hull_gamma(E, t):
    """E[r]: legolcsobb interferencia r elutasitassal. Kozos gamma, amelynel az optimum elutasitasszama t (vagy a legkozelebbi hull-csucs);
    visszaadja (gamma, elerheto t)."""
    pts = [(r, E[r]) for r in range(len(E))]
    hull = []
    for q in pts:
        while len(hull) >= 2 and (hull[-1][1] - hull[-2][1]) * (q[0] - hull[-1][0]) >= (q[1] - hull[-1][1]) * (hull[-1][0] - hull[-2][0]) - 1e-12:
            hull.pop()
        hull.append(q)
    rs = [h[0] for h in hull]
    t_eff = min(rs, key=lambda r: (abs(r - t), r))
    j = rs.index(t_eff)
    lo = 0.0 if j == len(hull) - 1 else (hull[j][1] - hull[j + 1][1]) / (hull[j + 1][0] - hull[j][0])
    hi = (hull[j - 1][1] - hull[j][1]) / (hull[j][0] - hull[j - 1][0]) if j > 0 else lo + 1.0
    return 0.5 * (lo + hi), t_eff


def analyse(p, seed):
    """Egy jelolt: kalibralt gamma + a szuro mennyisegei. Visszaad: (beta, pts, P, gamma, info, C)."""
    beta, pts, P = make_beta(p, seed)
    rc = refusal_counts(p)
    C0 = cost_tensor(beta, np.zeros(p)).ravel()
    E = np.array([C0[rc == r].min() for r in range(p + 1)])
    t = target_refusals(p)
    g, t_eff = hull_gamma(E, t)
    gamma = np.full(p, g)
    C = cost_tensor(beta, gamma)
    c = C.ravel()
    opt = float(c.min())
    is_opt = c <= opt + TOL
    ro = rc[is_opt]
    final = local_search_table(C)
    N = c.size
    lm = final == np.arange(N)
    I = interference_total(beta)
    isopt_t = is_opt.reshape(C.shape)
    R = tuple(k for k in range(p) if gamma[k] < I[k] / 2)
    sl = tuple(M if a in R else slice(0, M) for a in range(p))
    b_rule = float(np.asarray(isopt_t[sl]).mean())
    brs = []
    for k in range(p):
        slk = tuple(slice(None) if a == k else slice(0, M) for a in range(p))
        sub, so = C[slk], isopt_t[slk]
        mn = sub.min(axis=k, keepdims=True)
        tie = sub <= mn + TOL
        brs.append(float(((tie & so).sum(axis=k) / tie.sum(axis=k)).mean()))
    b_br = float(np.mean(brs))
    info = dict(n_opt=int(is_opt.sum()), ref_min=int(ro.min()), ref_max=int(ro.max()), t_target=t, t_hull=int(t_eff), opt=opt,
                n_locmin=int(lm.sum()), n_locmin_strict=strict_minima(C), basin_opt=float(is_opt[final].mean()), b_inf_rule=b_rule, b_br=b_br,
                b_norefuse=float(isopt_t[tuple(slice(0, M) for _ in range(p))].sum() / M ** p), gamma=float(g),
                opt_assignments=np.argwhere(isopt_t).tolist())
    ok = (info["n_opt"] <= 2 and info["ref_min"] == t == info["ref_max"] and t_eff == t and b_rule <= 0.05 and b_br <= 0.1 and info["b_norefuse"] == 0
          and info["n_locmin_strict"] >= 3 and info["basin_opt"] <= 0.5)
    info["accepted"] = bool(ok)
    return beta, pts, P, gamma, info, C


def generate(p, index, max_tries=100000, with_trace=False):
    """Az `index`-edik (0-tol) elfogadott peldany p parra. Determinisztikus. Visszaadja a dict-et (es a probalkozasok szamat)."""
    s0 = seed_start(p)
    acc = -1
    for t in range(max_tries):
        seed = s0 + t
        beta, pts, P, gamma, info, C = analyse(p, seed)
        if info["accepted"]:
            acc += 1
            if acc == index:
                inst = dict(p=p, m=M, seed=seed, beta=beta, gamma=gamma, pts=pts, P=P, info=info, tries=t + 1)
                return inst
    raise RuntimeError("nincs elég elfogadott példány")


def all_costs_bruteforce(beta, gamma, A):
    """Fuggetlen (d2d_v2.all_costs-szeru) koltseg az A sorain, ellenorzeshez."""
    p, m = beta.shape[0], beta.shape[2]
    c = np.zeros(len(A))
    for k in range(p):
        c += (A[:, k] == m) * gamma[k]
        for l in range(p):
            if l != k:
                same = (A[:, k] == A[:, l]) & (A[:, k] < m)
                c += same * beta[k, l, np.minimum(A[:, k], m - 1)]
    return c


def selftest():
    import os
    ok = True
    # 1) beta == make_instance_v2.beta (ha a projekt elerheto)
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.abspath(os.path.join(here, "..", "..")))
    try:
        import d2d_v2 as V
        for p, seed in [(4, 101), (6, 5003), (8, 102), (12, 7)]:
            b, _, _ = make_beta(p, seed)
            ref = V.make_instance_v2(p, M, seed)["beta"]
            d = float(np.abs(b - ref).max())
            print(f"beta p={p} seed={seed}: max|diff| = {d}")
            ok &= d == 0.0
    except ImportError:
        print("d2d_v2 nem elerheto: a beta-ellenorzes kimarad")
    # 2) determinizmus + optimum fuggetlen ellenorzes + szuro
    for p in (4, 6, 8):
        a, b = generate(p, 1), generate(p, 1)
        same = a["seed"] == b["seed"] and np.array_equal(a["beta"], b["beta"]) and np.array_equal(a["gamma"], b["gamma"])
        A = np.array(list(itertools.product(range(M + 1), repeat=p)))
        c = all_costs_bruteforce(a["beta"], a["gamma"], A)
        i = a["info"]
        match = abs(c.min() - i["opt"]) < 1e-9 and int((c <= c.min() + TOL).sum()) == i["n_opt"]
        nrefused = int((A[np.argmin(c)] == M).sum())
        print(f"p={p}: determinisztikus={same}, optimum egyezik a nyers koltseggel={match}, elutasitott parok={nrefused} (cel {i['t_target']}), "
              f"locmin={i['n_locmin']}/strict {i['n_locmin_strict']}, basin={i['basin_opt']:.3f}, probalkozas={a['tries']}")
        ok &= same and match and nrefused == i["t_target"]
    print("ONTESZT", "OK" if ok else "HIBA")
    return ok


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest() else 1)
    print(__doc__)
