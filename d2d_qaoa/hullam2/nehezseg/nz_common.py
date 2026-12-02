"""Kozos eszkozok a D2D peldanynehezseg-soproshez (hullam2/nehezseg). Csak olvassa a projekt moduljait, a kimenet ide kerul.

Szalak: legfeljebb 2 (a d2d_scale importkor min(env,4)-et enged, ezert az env-et ELOTTE 2-re allitjuk), alacsony prioritas.
Hardver, hitelesito adat, halozat: nincs.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import itertools  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, PROJ)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402
import d2d_scale as S  # noqa: E402

TOL = 1e-9
M = 2
SEED_TUNE = 4000          # SA-hangolas
SEED_SWEEP = 5000         # soproes (v3: 1000-1064, d2d_scale: 2000-2029 teszt, 3000-3009 rampavalaszto)
SEED_GEN = 7000           # peldanykeszlet (p-nkent +100000*p tolja szet)
RS = (4, 8, 12)
SA_BUDGET = 250           # koltsegkiertekelesek szama egy SA-futasban


def low_priority():
    V3.set_low_priority()


def load_ramps():
    with open(os.path.join(PROJ, "results_scale", "scale_m2.json"), encoding="utf-8") as f:
        d = json.load(f)
    return {int(r): (d["ramps"][str(r)]["dg"], d["ramps"][str(r)]["db"]) for r in RS}


# ----------------------------------------------------------------------------
# Peldanyok: parosított söprés (a beta mag-hoz kotott, csak gamma es aszimmetria valtozik)
# ----------------------------------------------------------------------------
def base_instance(p, seed):
    """make_instance_v2 valtozatlanul (beta, es az alap gamma a [10,30] egeszekbol)."""
    return V.make_instance_v2(p, M, seed)


def tot_interference(inst):
    """Osszesitett interferencia I_k = sum_l mean_j (beta[k,l,j] + beta[l,k,j])  (ugyanaz, mint a greedy_assign 'tot'-ja)."""
    sym = inst["beta"] + inst["beta"].transpose(1, 0, 2)
    return sym.sum(2).sum(1) / inst["m"]


def with_asym(inst, lam):
    """Csatorna-aszimmetria skalaja: B^j -> Bavg + lam (B^j - Bavg); lam=1 az eredeti, lam=0 csatornaszimmetrikus."""
    b = inst["beta"]
    bm = b.mean(axis=2, keepdims=True)
    out = dict(inst)
    out["beta"] = bm + lam * (b - bm)
    return out


def with_gamma(inst, gamma):
    out = dict(inst)
    out["gamma"] = np.asarray(gamma, dtype=float) * np.ones(inst["p"])
    return out


def make_point(p, seed, x, lam):
    """gamma_k = x * mean_k(I_k) * (G_k/20): x a p-vel normalalt kristaly-ter (G_k: az eredeti [10,30] egeszek)."""
    base = base_instance(p, seed)
    Ibar = float(tot_interference(base).mean())
    inst = with_asym(base, lam)
    return with_gamma(inst, x * Ibar * base["gamma"] / 20.0)


# ----------------------------------------------------------------------------
# Koltsegtabla, optimum, 1-opt
# ----------------------------------------------------------------------------
def cost_tensor(inst):
    return S.cost_table(inst)


def opt_mask(c):
    return c <= c.min() + TOL


def refusal_counts(p, m=M):
    """Elutasitott parok szama minden allapotban (C-sorrend)."""
    N = (m + 1) ** p
    idx = np.arange(N)
    cnt = np.zeros(N, dtype=np.int16)
    for k in range(p):
        cnt += ((idx // (m + 1) ** (p - 1 - k)) % (m + 1) == m)
    return cnt


def swap_perm(p, m=M):
    """A 0<->1 csatornacsere permutacioja az allapotindexeken."""
    N = (m + 1) ** p
    idx = np.arange(N)
    out = np.zeros(N, dtype=np.int64)
    for k in range(p):
        d = (idx // (m + 1) ** (p - 1 - k)) % (m + 1)
        d2 = np.where(d == 0, 1, np.where(d == 1, 0, d))
        out += d2 * (m + 1) ** (p - 1 - k)
    return out


def ls_all(C):
    """ls_table a d2d_scale-bol, de a hit-et toleranciaval szamoljuk a hivo."""
    return S.ls_table(C)


def strict_minima_mask(C):
    p, s = C.ndim, C.shape[0]
    bad = np.zeros(C.shape, dtype=bool)
    for k in range(p):
        ak = np.arange(s).reshape([s if a == k else 1 for a in range(p)])
        for j in range(s):
            cand = np.broadcast_to(np.take(C, [j], axis=k), C.shape)
            bad |= (cand <= C + 1e-12) & (ak != j)
    return (~bad).ravel()


def trivial_baselines(inst, C, is_opt_flat):
    """Egzakt trivialis alapvonalak (valoszinuseg, hogy egy minta optimum):
    uniform: n_opt/3^p; norefuse: elutasitas nelkuli veletlen tipp; br: 'p-1 veletlen + 1 legjobb valasz'
    (a valaszado par k atlagolva, elutasitas nelkuli tobbi par, a valaszado mind a 3 opcio kozul valaszt, dontetlenseg egyenletes);
    inf_rule: elutasit, ha gamma_k < I_k/2 (az elutasitas olcsobb a veletlen csatorna varhato interferenciajanal), a tobbinek veletlen csatorna;
    inf_oracle: ugyanaz az elutasitas-szamra orakulummal (az optimum elutasitott parjainak szama), a legnagyobb I_k/gamma_k parok."""
    p, m = inst["p"], inst["m"]
    s = m + 1
    isopt = is_opt_flat.reshape(C.shape)
    n_opt = int(is_opt_flat.sum())
    out = dict(uniform=n_opt / C.size)
    sl = tuple(slice(0, m) for _ in range(p))
    out["norefuse"] = float(isopt[sl].sum() / m ** p)
    brs = []
    for k in range(p):
        sl = tuple(slice(None) if a == k else slice(0, m) for a in range(p))
        sub, so = C[sl], isopt[sl]
        mn = sub.min(axis=k, keepdims=True)
        tie = sub <= mn + TOL
        brs.append(float(((tie & so).sum(axis=k) / tie.sum(axis=k)).mean()))
    out["br"] = float(np.mean(brs))
    I = tot_interference(inst)
    g = np.asarray(inst["gamma"], dtype=float)

    def guess(R):
        sl = tuple(m if a in R else slice(0, m) for a in range(p))
        return float(np.asarray(isopt[sl]).mean())
    out["inf_rule"] = guess({k for k in range(p) if g[k] < I[k] / 2})
    return out, guess, I, g


def sa_runs(C, is_opt_flat, rng, f0, f1, S0, R=200, budget=SA_BUDGET):
    """R fuggetlen SA-futas, egyenként `budget` kiertekeles (1 kezdo + budget-1 lepes); T geometrikusan f0*S0 -> f1*S0.
    Siker: a futas valamely meglatogatott allapota optimum. Visszaad: sikerarany."""
    p = C.ndim
    s = C.shape[0]
    m = s - 1
    c = C.ravel()
    w = np.array([s ** (p - 1 - k) for k in range(p)])
    a = rng.integers(0, s, (R, p))
    idx = a @ w
    cc = c[idx]
    ar = np.arange(R)
    hit = is_opt_flat[idx].copy()
    T0, T1 = f0 * S0, f1 * S0
    steps = budget - 1
    for t in range(steps):
        k = rng.integers(0, p, R)
        j = rng.integers(0, m, R)
        old = a[ar, k]
        j = j + (j >= old)
        nidx = idx + (j - old) * w[k]
        cn = c[nidx]
        Temp = T0 * (T1 / T0) ** (t / max(steps - 1, 1))
        acc = (cn <= cc) | (rng.random(R) < np.exp(-(cn - cc) / Temp))
        a[ar[acc], k[acc]] = j[acc]
        idx = np.where(acc, nidx, idx)
        cc = np.where(acc, cn, cc)
        hit |= is_opt_flat[idx]
    return float(hit.mean())


def move_scale(C, rng, n=3000):
    """Koltsegskala az SA-homersekletekhez: a veletlen egy-parnyi lepesek atlagos |delta|-ja."""
    p, s = C.ndim, C.shape[0]
    c = C.ravel()
    w = np.array([s ** (p - 1 - k) for k in range(p)])
    a = rng.integers(0, s, (n, p))
    idx = a @ w
    k = rng.integers(0, p, n)
    j = rng.integers(0, s - 1, n)
    old = a[np.arange(n), k]
    j = j + (j >= old)
    d = np.abs(c[idx + (j - old) * w[k]] - c[idx])
    return float(max(d.mean(), 1e-9))


def metrics(inst, ramps, sa_cfg, rs=RS, with_qaoa=True, seed_key=0):
    """Minden meroszam egy peldanyra."""
    t0 = time.time()
    p, m = inst["p"], inst["m"]
    s = m + 1
    C = cost_tensor(inst)
    c = C.ravel()
    N = c.size
    opt = float(c.min())
    is_opt = c <= opt + TOL
    n_opt = int(is_opt.sum())
    rc = refusal_counts(p)
    ro = rc[is_opt]
    nr = rc == 0
    row = dict(p=p, N=N, opt=opt, n_opt=n_opt,
               ref_mean=float(ro.mean() / p), ref_min=int(ro.min()), ref_max=int(ro.max()),
               opt_refuses=bool(ro.min() >= 1), opt_ref2=bool(ro.min() >= 2))
    sig = swap_perm(p)
    sym = bool(np.allclose(c, c[sig], atol=TOL, rtol=0))
    row["sym"] = sym
    if sym:
        row["n_opt_orb"] = int(len({min(i, int(sig[i])) for i in np.flatnonzero(is_opt)}))
    else:
        row["n_opt_orb"] = n_opt
    final, steps = S.ls_table(C)
    lm = final == np.arange(N)
    hit = is_opt[final]
    row["n_locmin"] = int(lm.sum())
    row["n_locmin_orb"] = int(len({min(i, int(sig[i])) for i in np.flatnonzero(lm)})) if sym else int(lm.sum())
    row["n_subopt_locmin"] = int((lm & ~is_opt).sum())
    sm = strict_minima_mask(C)
    row["n_locmin_strict"] = int(sm.sum())
    row["n_subopt_strict"] = int((sm & ~is_opt).sum())
    basin = np.bincount(final, minlength=N)
    sub = basin * (~is_opt)
    row["basin_opt"] = float(hit.mean())                      # az optimum medencéje egyenletes kezdesbol (= 1-opt P(opt))
    row["basin_opt_nr"] = float(hit[nr].mean())
    row["basin_max_sub"] = float(sub.max() / N)               # a legnagyobb nem optimalis medence
    row["ls_evals"] = float(S.ls_evals(steps, p, m).mean())
    bl, guess, I, g = trivial_baselines(inst, C, is_opt)
    row.update({"b_" + k: v for k, v in bl.items()})
    nref = int(ro.min())
    if nref >= 1:
        order = np.argsort(-(I / np.maximum(g, 1e-12)), kind="stable")
        row["b_inf_oracle"] = guess(set(int(k) for k in order[:nref]))
    else:
        row["b_inf_oracle"] = row["b_norefuse"]
    row["b_max"] = float(max(row["b_uniform"], row["b_norefuse"], row["b_br"], row["b_inf_rule"], row["b_inf_oracle"]))
    # SA (rogzitett keret, hangolt homerseklet, koltsegskalahoz kotve)
    rng = np.random.default_rng([seed_key, p, int(inst["seed"]), 91])
    S0 = move_scale(C, rng)
    row["sa"] = sa_runs(C, is_opt, rng, sa_cfg[0], sa_cfg[1], S0)
    if with_qaoa:
        sim = S.Sim(inst, C)
        for r in rs:
            dg, db = ramps[r]
            pr = sim.probs(dg, db, r)
            row[f"q{r}"] = float(pr[is_opt].sum())
            row[f"h{r}"] = float(pr[hit].sum())              # medencetomeg: egy minta az optimum medencejebe esik
            row[f"e{r}"] = float(pr @ c / c.mean())
    row["time_s"] = time.time() - t0
    return row


def ci_mean(v, nb=2000, seed=1):
    """Atlag es bootstrap 95% CI."""
    v = np.asarray(v, dtype=float)
    if len(v) == 0:
        return (float("nan"),) * 3
    rng = np.random.default_rng(seed)
    bs = rng.choice(v, (nb, len(v))).mean(1)
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))
