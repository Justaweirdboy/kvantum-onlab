#!/usr/bin/env python
"""Optional part: thermal fit of the post-selected hardware samples (6th hardware run, KM r = 3, 15 instances) and a
Gibbs-sampler baseline at the fitted temperature. Offline analysis of an existing result file; no backend is contacted.
Bit order / validity / cost / optimum are copied from run_ibm_hw2.metrics_from_counts and assignment_cost."""
import os, sys, json, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); sys.path.insert(0, PROJ)
import numpy as np
import termikus_core as T
import d2d_scale as S

RUN = os.path.join(PROJ, "results_hw5", "hw", "runs", "submit_20261124_150528", "result_J6_newinst12__dc2pj9ts2omc738cdalg.json")
META = os.path.join(PROJ, "results_hw5", "hw", "package_meta.json")
rng = np.random.default_rng(777)


def assignment_cost(inst, a):                      # copied from run_ibm_hw2.py
    p, m = inst["p"], inst["m"]
    beta, gamma = np.array(inst["beta"]), np.array(inst["gamma"])
    c = 0.0
    for k in range(p):
        if a[k] == m:
            c += gamma[k]
            continue
        for l in range(p):
            if l != k and a[l] == a[k]:
                c += beta[k, l, a[k]]
    return c


def valid_assignments(counts, p, m):
    """(assignment tuple -> shots) of the valid samples, bit order as in metrics_from_counts; also total shots."""
    s = m + 1
    S_tot, out = 0, {}
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]
        S_tot += n
        regs = [b[k * s:(k + 1) * s] for k in range(p)]
        if all(rg.count("1") == 1 for rg in regs):
            a = tuple(rg.index("1") for rg in regs)
            out[a] = out.get(a, 0) + n
    return out, S_tot


def idx_of(a, s=3):
    i = 0
    for v in a:
        i = i * s + v
    return i


def fit_T(freq_counts, u, g, inv, c):
    """moment matching of the post-selected distribution (counts over the 81 states) -> T, tau (sigma_C units)."""
    n = freq_counts.sum()
    ec = float(freq_counts @ c / n)
    beta = T.solve_beta(ec, u, g)
    return beta


def main():
    run = json.load(open(RUN, encoding="utf-8"))
    meta = json.load(open(META, encoding="utf-8"))
    rows = []
    for c in run["circuits"]:
        if not (c["kind"] == "qaoa" and c["config"] == "cp_seq" and c["r"] == 3):
            continue
        im = meta["instances"][f"12q_{c['seed']}"]
        inst = dict(p=im["p"], m=im["m"], beta=np.array(im["beta"]), gamma=np.array(im["gamma"]))
        p, m = inst["p"], inst["m"]
        C = S.cost_table(inst).ravel()
        st = T.instance_static(C, S.scale_of(inst), p, m + 1)
        assert abs(st["opt"] - im["opt"]) < 1e-9 and st["n_opt"] == im["n_opt"]
        va, shots = valid_assignments(c["counts"], p, m)
        # reproduce the stored metrics (bit order / optimum check)
        nopt = sum(n for a, n in va.items() if abs(assignment_cost(inst, a) - im["opt"]) < 1e-9)
        nf = sum(va.values())
        assert abs(nopt / shots - c["metrics"]["p_opt_raw"]) < 1e-12 and abs(nf / shots - c["metrics"]["feasible_raw"]) < 1e-12
        assert abs(nopt / nf - c["metrics"]["p_opt_post"]) < 1e-12
        for a in list(va)[:5]:
            assert abs(assignment_cost(inst, a) - C[idx_of(a)]) < 1e-9
        cnt = np.zeros(st["N"])
        for a, n in va.items():
            cnt[idx_of(a)] += n
        # hardware fit
        beta = fit_T(cnt, st["u"], st["g"], st["inv"], C)
        Thw = 1.0 / beta
        pg = T.thermal_popt(beta, st["u"], st["g"], st["n_opt"])
        # bootstrap over the valid shots (multinomial, same number of valid shots)
        bs_T, bs_pg = [], []
        pv = cnt / cnt.sum()
        for _ in range(400):
            cb = rng.multinomial(int(cnt.sum()), pv).astype(float)
            b_ = fit_T(cb, st["u"], st["g"], st["inv"], C)
            if b_ > 0:
                bs_T.append(1 / b_ / st["sigma"]); bs_pg.append(T.thermal_popt(b_, st["u"], st["g"], st["n_opt"]))
        # ideal distribution of the same circuit (project v3 ramp r = 3, from the package) and its own thermal fit
        sim = S.Sim(inst)
        rp = meta["ramp"] if isinstance(meta["ramp"], dict) else None
        dg, db = T.v3_ramps()[0][3]
        pr = sim.probs(dg, db, 3)
        assert abs(pr[st["is_opt"]].sum() - c["ideal"]["p_opt"]) < 1e-6
        ecI = float(pr @ C); bI = T.solve_beta(ecI, st["u"], st["g"])
        # thermal fit quality on the valid hardware frequencies: OLS (counts>0 only; biased by zeros) and KL(hw||Gibbs)
        pos = cnt > 0
        b_ols, a_ols, r2 = T.ols(C[pos], np.log(pv[pos]))
        q = np.exp(-beta * (C - st["opt"])); q /= q.sum()
        kl = float((pv[pos] * np.log(pv[pos] / q[pos])).sum())
        # P(opt) on hardware vs Gibbs at T_hw (post-selected frame, and per shot: a Gibbs sampler is always valid)
        opt_post = nopt / nf
        ideal_post = float(pr[st["is_opt"]].sum())
        rows.append(dict(seed=c["seed"], n_shots=shots, n_valid=int(nf), feasible=nf / shots, n_opt=st["n_opt"],
                         p_opt_raw=nopt / shots, p_opt_post=opt_post, p_opt_ideal=ideal_post,
                         ec_hw=float(cnt @ C / cnt.sum()), ec_ideal=ecI, ec_uniform=st["mean"], opt=st["opt"], sigma=st["sigma"],
                         tau_hw=Thw / st["sigma"], tau_hw_ci=[float(np.percentile(bs_T, 2.5)), float(np.percentile(bs_T, 97.5))],
                         tau_ideal=(1 / bI) / st["sigma"],
                         p_gibbs_hw=pg, p_gibbs_hw_ci=[float(np.percentile(bs_pg, 2.5)), float(np.percentile(bs_pg, 97.5))],
                         p_gibbs_ideal=T.thermal_popt(bI, st["u"], st["g"], st["n_opt"]),
                         p_uniform=st["n_opt"] / st["N"], tau_ols_post=(-1 / b_ols / st["sigma"] if b_ols < 0 else None), r2_ols_post=r2,
                         kl_hw_gibbs=kl))
    res = dict(n=len(rows), rows=rows)
    f = lambda k: np.array([r[k] for r in rows], float)
    def gm(k):
        v = f(k); return dict(mean=float(v.mean()), sd=float(v.std(ddof=1)), lo=float(np.percentile(v, 2.5)), hi=float(np.percentile(v, 97.5)))
    res["summary"] = {k: gm(k) for k in ("feasible", "p_opt_raw", "p_opt_post", "p_opt_ideal", "tau_hw", "tau_ideal", "p_gibbs_hw",
                                          "p_gibbs_ideal", "r2_ols_post", "kl_hw_gibbs", "p_uniform")}
    res["summary"]["tau_hw_over_ideal"] = gm_ratio = dict(mean=float(np.mean(f("tau_hw") / f("tau_ideal"))))
    res["summary"]["gibbs_hw_minus_post_opt"] = dict(mean=float((f("p_gibbs_hw") - f("p_opt_post")).mean()),
        ci=[float(np.percentile([np.mean(rng.choice(f("p_gibbs_hw") - f("p_opt_post"), len(rows))) for _ in range(2000)], q_)) for q_ in (2.5, 97.5)])
    res["summary"]["frac_post_opt_below_gibbs"] = float((f("p_opt_post") < f("p_gibbs_hw")).mean())
    res["summary"]["frac_hw_inside_gibbs_ci"] = float(np.mean([r["p_gibbs_hw_ci"][0] <= r["p_opt_post"] <= r["p_gibbs_hw_ci"][1] for r in rows]))
    json.dump(res, open(os.path.join(HERE, "hw_thermal.json"), "w", encoding="utf-8"), indent=1)
    for k, v in res["summary"].items(): print(k, {a: round(b, 4) if isinstance(b, float) else b for a, b in v.items()} if isinstance(v, dict) else v)
    print("per instance tau_hw / ideal, gibbs, post:")
    for r in rows: print(r["seed"], round(r["tau_hw"], 3), round(r["tau_ideal"], 3), round(r["p_gibbs_hw"], 3), round(r["p_opt_post"], 3), round(r["p_opt_ideal"], 3), round(r["r2_ols_post"], 2))


if __name__ == "__main__":
    main()
