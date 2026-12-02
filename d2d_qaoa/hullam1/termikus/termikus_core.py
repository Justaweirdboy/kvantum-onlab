#!/usr/bin/env python
"""Thermal (pseudo-Boltzmann) analysis of the ideal CP-QAOA output distributions.

Read-only use of the project code (d2d_scale.Sim, d2d_v2, d2d_v3); writes only into this folder.
Usage:
    python termikus_core.py --family scale --ps 4 5 6   --out out_scale_p4_6.json
    python termikus_core.py --family v3
    python termikus_core.py --selftest
"""
import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "3")

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, PROJ)
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402
import d2d_scale as S  # noqa: E402

RS = [1, 2, 3, 4, 6, 8, 12]
SEED0, NTEST = 2000, 30
LOW_Q = 0.10            # low-energy window = lowest 10 % of the states by cost
TINY = 1e-6             # "far below uniform": P * N < TINY


def rule_sha():
    s = open(os.path.join(HERE, "termikus.md"), encoding="utf-8").read()
    a = s.index("<!-- REGEL-KEZDET -->")
    b = s.index("<!-- REGEL-VEGE -->")
    seg = s[a:b + len("<!-- REGEL-VEGE -->")]
    return hashlib.sha256(seg.encode("utf-8")).hexdigest(), os.path.getmtime(os.path.join(HERE, "termikus.md"))


# ----------------------------------------------------------------------------
# Boltzmann with exact density of states
# ----------------------------------------------------------------------------
def dos_of(c):
    u, inv, g = np.unique(np.round(c, 9), return_inverse=True, return_counts=True)
    return u, inv, g.astype(float)


def thermal_mean(beta, u, g, c0):
    w = np.log(g) - beta * (u - c0)
    w -= w.max()
    e = np.exp(w)
    return float((e * u).sum() / e.sum())


def solve_beta(target, u, g):
    """beta with <C>_{q_beta} = target (exponential family, monotone). Bisection on beta in units of 1/sigma_C-ish."""
    c0 = float(u.min())
    sig = math.sqrt(float((g * (u - (g * u).sum() / g.sum()) ** 2).sum() / g.sum()))
    lo, hi = -50.0 / sig, 200.0 / sig
    f = lambda b: thermal_mean(b, u, g, c0) - target
    if f(lo) < 0 or f(hi) > 0:
        return float("nan")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def thermal_popt(beta, u, g, n_opt):
    """P(opt) of q_beta with the exact DOS: n_opt exp(-beta C_opt) / Z."""
    c0 = float(u.min())
    w = np.log(g) - beta * (u - c0)
    m = w.max()
    lz = m + math.log(np.exp(w - m).sum())          # ln Z with energies shifted by C_opt
    return math.exp(math.log(n_opt) - lz)


def ols(x, y, w=None):
    """slope, intercept, R^2 (weighted if w)."""
    if w is None:
        w = np.ones_like(x)
    sw = w.sum()
    mx = (w * x).sum() / sw
    my = (w * y).sum() / sw
    sxx = (w * (x - mx) ** 2).sum()
    sxy = (w * (x - mx) * (y - my)).sum()
    syy = (w * (y - my) ** 2).sum()
    if sxx <= 0 or syy <= 0:
        return float("nan"), float("nan"), float("nan")
    b = sxy / sxx
    return float(b), float(my - b * mx), float(sxy * sxy / (sxx * syy))


def digits_of(p, s):
    n = s ** p
    idx = np.arange(n)
    D = np.empty((n, p), dtype=np.int8)
    for k in range(p):
        D[:, k] = (idx // s ** (p - 1 - k)) % s
    return D


# ----------------------------------------------------------------------------
# One instance, all depths
# ----------------------------------------------------------------------------
def instance_static(c, scale, p, s):
    u, inv, g = dos_of(c)
    opt = float(c.min())
    is_opt = np.abs(c - opt) < 1e-9
    return dict(c=c, u=u, inv=inv, g=g, opt=opt, is_opt=is_opt, n_opt=int(is_opt.sum()), scale=float(scale),
                sigma=float(c.std()), mean=float(c.mean()), p=p, s=s, N=c.size)


def analyse(st, pr, D, dist):
    """All thermal diagnostics of one distribution pr (sums to 1) on the instance described by st."""
    c, u, inv, g = st["c"], st["u"], st["inv"], st["g"]
    N, p, s = st["N"], st["p"], st["s"]
    pr = pr / pr.sum()
    popt = float(pr[st["is_opt"]].sum())
    ecost = float(pr @ c)
    out = dict(p_opt=popt, e_cost=ecost, n_zero=int((pr <= 0).sum()), n_tiny=int((pr * N < TINY).sum()))
    # --- moment-matching / ML temperature with the exact DOS
    beta = solve_beta(ecost, u, g)
    T = 1.0 / beta if beta > 0 else float("nan")
    out.update(beta_ml=beta, T_ml=T, tau_ml=T / st["sigma"], taus_ml=T / st["scale"],
               popt_own=(thermal_popt(beta, u, g, st["n_opt"]) if beta > 0 else float("nan")))
    q = np.exp(-(beta * (c - st["opt"])))
    q /= q.sum()
    pos = pr > 0
    out["kl"] = float((pr[pos] * np.log(pr[pos] / q[pos])).sum())
    lev_p = np.bincount(inv, weights=pr, minlength=len(u))
    lev_q = np.bincount(inv, weights=q, minlength=len(u))
    out["tv_levels"] = float(0.5 * np.abs(lev_p - lev_q).sum())
    # --- per-state OLS of ln P on C (all states with P > 0), + trimmed variant
    y = np.log(pr[pos])
    x = c[pos]
    b, a, r2 = ols(x, y)
    out.update(slope=b, icpt=a, r2=r2, tau_ols=(-1.0 / b / st["sigma"] if b < 0 else float("nan")))
    keep = pr * N >= TINY
    if keep.sum() >= 3 and keep.sum() < pos.sum():
        bt, at, r2t = ols(c[keep], np.log(pr[keep]))
        out.update(slope_trim=bt, r2_trim=r2t, tau_ols_trim=(-1.0 / bt / st["sigma"] if bt < 0 else float("nan")))
    else:
        out.update(slope_trim=b, r2_trim=r2, tau_ols_trim=out["tau_ols"])
    # P-weighted fit
    bw, aw, r2w = ols(x, y, pr[pos])
    out.update(slope_w=bw, r2_w=r2w, tau_w=(-1.0 / bw / st["sigma"] if bw < 0 else float("nan")))
    # low-energy window
    thr = np.quantile(c, LOW_Q)
    low = pos & (c <= thr)
    if low.sum() >= 5:
        bl, al, r2l = ols(c[low], np.log(pr[low]))
    else:
        bl = al = r2l = float("nan")
    out.update(slope_low=bl, r2_low=r2l, tau_low=(-1.0 / bl / st["sigma"] if bl < 0 else float("nan")))
    # cost-level fit: ln(mean P in level) vs level cost (each level equal weight = form of the cited papers), + count-weighted
    mp = lev_p / g
    okl = mp > 0
    bL, aL, r2L = ols(u[okl], np.log(mp[okl]))
    bLw, aLw, r2Lw = ols(u[okl], np.log(mp[okl]), g[okl])
    out.update(slope_lev=bL, r2_lev=r2L, tau_lev=(-1.0 / bL / st["sigma"] if bL < 0 else float("nan")),
               r2_lev_w=r2Lw, n_levels=int(len(u)))
    # --- optimum residuals: mean over optimal states of ln P - fit
    oi = st["is_opt"] & pos
    if oi.any():
        lp = np.log(pr[oi])
        out["res_opt"] = float((lp - (a + b * c[oi])).mean())
        out["res_opt_trim"] = float((lp - (out["slope_trim"] * c[oi] + (np.log(pr[keep]).mean() - out["slope_trim"] * c[keep].mean()))).mean()) if keep.sum() else float("nan")
        out["res_opt_w"] = float((lp - (aw + bw * c[oi])).mean())
        out["res_opt_low"] = float((lp - (al + bl * c[oi])).mean()) if not math.isnan(al) else float("nan")
        out["res_opt_lev"] = float((lp - (aL + bL * c[oi])).mean())
        # level-fit residual in terms of the level mean (comparable to the fit through ln mean P per level)
    else:
        for k in ("res_opt", "res_opt_trim", "res_opt_w", "res_opt_low", "res_opt_lev"):
            out[k] = float("nan")
    # --- Hamming structure (distance in registers to the nearest optimal assignment)
    res = np.full(N, np.nan)
    res[pos] = y - (a + b * x)
    cnt = np.bincount(dist, minlength=p + 1).astype(float)
    sm = np.bincount(dist[pos], weights=res[pos], minlength=p + 1)
    cp_ = np.bincount(dist[pos], minlength=p + 1).astype(float)
    out["res_by_d"] = [float(sm[d] / cp_[d]) if cp_[d] > 0 else None for d in range(p + 1)]
    out["n_by_d"] = [int(v) for v in cnt]
    # joint regression ln P ~ 1 + C + d
    dd = dist[pos].astype(float)
    X = np.stack([np.ones_like(x), x, dd], axis=1)
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    fit = X @ coef
    ssr = ((y - fit) ** 2).sum()
    sst = ((y - y.mean()) ** 2).sum()
    out.update(joint_c=float(coef[1]), joint_d=float(coef[2]), r2_joint=float(1 - ssr / sst),
               corr_cd=float(np.corrcoef(x, dd)[0, 1]) if x.std() > 0 and dd.std() > 0 else float("nan"))
    # scatter of ln P inside cost levels (state-weighted std), non-thermal degeneracy breaking
    lev_mean = np.bincount(inv[pos], weights=y, minlength=len(u)) / np.maximum(np.bincount(inv[pos], minlength=len(u)), 1)
    out["within_level_std"] = float(math.sqrt(((y - lev_mean[inv[pos]]) ** 2).mean()))
    # --- Kibble-Zurek style: register marginals against the (first) optimum
    ostar = int(np.argmax(st["is_opt"]))
    xs = D[ostar]
    P = pr.reshape((s,) * p)
    eps = []
    for j in range(p):
        ax = tuple(k for k in range(p) if k != j)
        mj = P.sum(axis=ax)
        eps.append(float(1.0 - mj[xs[j]]))
    out["eps"] = eps
    out["eps_mean"] = float(np.mean(eps))
    out["p_prod"] = float(np.prod(1.0 - np.array(eps)))
    out["p_first_opt"] = float(pr[ostar])
    return out


def run_instance(p, m, seed, ramps, family):
    """Distributions of all depths of one instance -> records. ramps: {r: (dg, db)}."""
    inst = V.make_instance_v2(p, m, seed)
    sim = S.Sim(inst)
    st = instance_static(sim.c, sim.scale, p, m + 1)
    D = digits_of(p, m + 1)
    dist = np.full(st["N"], p, dtype=np.int64)
    for oi in np.flatnonzero(st["is_opt"]):
        dist = np.minimum(dist, (D != D[oi]).sum(axis=1))
    rec = dict(p=p, m=m, seed=seed, family=family, N=st["N"], opt=st["opt"], n_opt=st["n_opt"], sigma=st["sigma"],
               scale=st["scale"], mean=st["mean"], dos_u=st["u"].tolist(), dos_g=st["g"].tolist(), depths={})
    for r in RS:
        dg, db = ramps[r]
        pr = sim.probs(dg, db, r)
        rec["depths"][str(r)] = analyse(st, pr, D, dist)
        rec["depths"][str(r)]["dg"], rec["depths"][str(r)]["db"] = dg, db
    return rec


def scale_ramps():
    d = json.load(open(os.path.join(PROJ, "results_scale", "scale_m2.json"), encoding="utf-8"))
    return {r: (d["ramps"][str(r)]["dg"], d["ramps"][str(r)]["db"]) for r in RS}, d


def v3_ramps():
    f = json.load(open(os.path.join(PROJ, "results_v3", "fixed_ramp.json"), encoding="utf-8"))
    out = {}
    for row in f["rows"]:
        if row["p"] == 4 and row["method"] == "cp_seq" and row["select"] == "sel12" and row["r"] in RS:
            out[row["r"]] = (row["dg"], row["db"])
    return out, f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--family", choices=["scale", "v3"], default="scale")
    ap.add_argument("--ps", type=int, nargs="*", default=[4])
    ap.add_argument("--out", default=None)
    ap.add_argument("--n", type=int, default=NTEST)
    a = ap.parse_args()
    V3.set_low_priority()
    sha, mt = rule_sha()
    res = dict(meta=dict(family=a.family, ps=a.ps, rs=RS, rule_sha256=sha, rule_mtime=mt, t_start=time.time(),
                         low_q=LOW_Q, tiny=TINY), rows=[])
    if a.family == "scale":
        ramps, _ = scale_ramps()
        res["meta"]["ramps"] = {str(k): v for k, v in ramps.items()}
        for p in a.ps:
            t0 = time.time()
            for i in range(a.n):
                res["rows"].append(run_instance(p, 2, SEED0 + i, ramps, "scale"))
            print(f"scale p={p} n={a.n} done {time.time()-t0:.0f}s", flush=True)
    else:
        ramps, _ = v3_ramps()
        res["meta"]["ramps"] = {str(k): v for k, v in ramps.items()}
        idata = V3.load_instances(os.path.join(PROJ, "results_v3"))
        for ins in V3.insts_of(idata, (4, 2), "test", a.n):
            res["rows"].append(run_instance(4, 2, ins["seed"], ramps, "v3"))
        print(f"v3 n={len(res['rows'])} done", flush=True)
    res["meta"]["t_end"] = time.time()
    out = a.out or os.path.join(HERE, f"out_{a.family}_p{'_'.join(map(str, a.ps))}.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(res, f)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main()
