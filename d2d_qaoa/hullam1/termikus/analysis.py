#!/usr/bin/env python
"""Aggregation of raw/*.json into termikus.json (+ figures). Pre-registered prediction rule: see termikus.md."""
import os, sys, json, glob, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import numpy as np
import termikus_core as T

RS = T.RS
TRAIN = [4, 5, 6, 7, 8]
TEST = [10, 11, 12]
ALLP = list(range(4, 13))
rng = np.random.default_rng(12345)


def load(prefix):
    rows = []
    for f in sorted(glob.glob(os.path.join(HERE, "raw", prefix + "*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        rows += d["rows"]
    return rows


def arr(rows, r, key):
    return np.array([x["depths"][str(r)][key] if x["depths"][str(r)].get(key) is not None else np.nan for x in rows], float)


def ms(v):
    v = np.asarray(v, float); v = v[~np.isnan(v)]
    return dict(mean=float(v.mean()), sd=float(v.std(ddof=1)) if len(v) > 1 else 0.0, n=int(len(v)),
                lo=float(np.percentile(v, 2.5)), hi=float(np.percentile(v, 97.5)))


def boot_mean_ci(v, nb=2000):
    v = np.asarray(v, float); v = v[~np.isnan(v)]
    b = [rng.choice(v, len(v)).mean() for _ in range(nb)]
    return float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def slope_p(ps, ys):
    return float(np.polyfit(ps, ys, 1)[0])


def slope_boot(by_p, geo=False, ps=ALLP, nb=2000):
    """slope of log2 P(opt) vs p, project convention (arith: log2 of instance mean; geo: mean of log2)."""
    f = (lambda v: np.mean(np.log2(v))) if geo else (lambda v: math.log2(np.mean(v)))
    s0 = np.polyfit(ps, [f(by_p[p]) for p in ps], 1)[0]
    bs = []
    for _ in range(nb):
        bs.append(np.polyfit(ps, [f(rng.choice(by_p[p], len(by_p[p]))) for p in ps], 1)[0])
    return dict(slope=float(s0), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)))


def predict(rows, tau_r, norm, r, mode="transfer"):
    """P_hat_opt per instance. norm in sigma/scale/raw: T = tau_r * unit(i)."""
    out = []
    for x in rows:
        u, g = np.array(x["dos_u"]), np.array(x["dos_g"])
        unit = {"sigma": x["sigma"], "scale": x["scale"], "raw": 1.0}[norm]
        T_ = tau_r * unit
        out.append(T.thermal_popt(1.0 / T_, u, g, x["n_opt"]))
    return np.array(out)


def main():
    sha, mt = T.rule_sha()
    rows = load("scale_p")
    v3rows = load("v3_12q")
    res = dict(meta=dict(rule_sha256_now=sha, rule_mtime_now=mt, n_scale=len(rows), n_v3=len(v3rows)))
    rawsha = set()
    for f in glob.glob(os.path.join(HERE, "raw", "*.json")):
        m = json.load(open(f, encoding="utf-8"))["meta"]
        rawsha.add(m["rule_sha256"]); res["meta"].setdefault("run_mtimes", []).append(m["rule_mtime"])
    res["meta"]["rule_sha256_in_runs"] = sorted(rawsha)
    res["meta"]["rule_unchanged_since_run"] = bool(rawsha == {sha})
    byp = {p: [x for x in rows if x["p"] == p] for p in ALLP}

    # ---- A. per (p, r) tables
    keys = ["tau_ml", "taus_ml", "T_ml", "tau_ols", "tau_ols_trim", "tau_w", "tau_low", "tau_lev", "r2", "r2_trim", "r2_w", "r2_low",
            "r2_lev", "r2_lev_w", "res_opt", "res_opt_trim", "res_opt_w", "res_opt_low", "res_opt_lev", "joint_d", "joint_c",
            "r2_joint", "within_level_std", "kl", "tv_levels", "p_opt", "popt_own", "n_tiny", "n_zero", "eps_mean", "corr_cd"]
    tab = {}
    for p in ALLP:
        for r in RS:
            e = {k: ms(arr(byp[p], r, k)) for k in keys}
            ro = arr(byp[p], r, "res_opt")
            e["res_opt_frac_pos"] = float((ro > 0).mean())
            for k in ("res_opt_w", "res_opt_low", "res_opt_lev"):
                e[k + "_frac_pos"] = float((arr(byp[p], r, k) > 0).mean())
            po = arr(byp[p], r, "p_opt"); pw = arr(byp[p], r, "popt_own")
            e["log2_popt_own_over_actual"] = ms(np.log2(pw / po))
            e["popt_mean"] = float(po.mean()); e["popt_geo_log2"] = float(np.mean(np.log2(po)))
            tab[f"{p}|{r}"] = e
    res["table"] = tab

    # ---- B. drift of tau with p
    drift = {}
    for r in RS:
        d = {}
        for name, k in (("sigma", "tau_ml"), ("scale", "taus_ml"), ("raw", "T_ml"), ("ols", "tau_ols"), ("low", "tau_low"),
                        ("lev", "tau_lev"), ("w", "tau_w")):
            m = [tab[f"{p}|{r}"][k]["mean"] for p in ALLP]
            d[name] = dict(mean_by_p=m, dlnT_dp=slope_p(ALLP, np.log(m)), ratio_p12_p4=m[-1] / m[0])
            # per-instance regression for a CI
            xs = np.concatenate([[x["p"]] * 1 for x in rows]); ys = np.log(arr(rows, r, k))
            ok = ~np.isnan(ys)
            b0 = np.polyfit(xs[ok], ys[ok], 1)[0]
            bs = []
            for _ in range(500):
                ii = rng.integers(0, ok.sum(), ok.sum()); bs.append(np.polyfit(xs[ok][ii], ys[ok][ii], 1)[0])
            d[name]["dlnT_dp_inst"] = float(b0); d[name]["dlnT_dp_inst_ci"] = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
        drift[str(r)] = d
    res["drift"] = drift

    # ---- C. prediction (rule fixed in termikus.md)
    tau_tr = {}
    for norm, key in (("sigma", "tau_ml"), ("scale", "taus_ml"), ("raw", "T_ml")):
        tau_tr[norm] = {r: float(np.nanmean(np.concatenate([arr(byp[p], r, key) for p in TRAIN]))) for r in RS}
    res["tau_train"] = {n: {str(r): v for r, v in d.items()} for n, d in tau_tr.items()}
    # extrapolation variant: ln tau linear in p fitted on the per-p means of p=4..8
    extrap = {}
    for r in RS:
        m = [tab[f"{p}|{r}"]["tau_ml"]["mean"] for p in TRAIN]
        extrap[r] = np.polyfit(TRAIN, np.log(m), 1)
    pred = {}
    for p in ALLP:
        for r in RS:
            po = arr(byp[p], r, "p_opt")
            e = dict(actual_mean=float(po.mean()), actual_geo_log2=float(np.mean(np.log2(po))), role=("train" if p in TRAIN else "test" if p in TEST else "gap"))
            for norm in ("sigma", "scale", "raw"):
                ph = predict(byp[p], tau_tr[norm][r], norm, r)
                lr = np.log2(ph / po)
                e[norm] = dict(pred_mean=float(ph.mean()), ratio_of_means=float(ph.mean() / po.mean()), log2_ratio_mean=float(lr.mean()),
                               log2_ratio_sd=float(lr.std(ddof=1)), median_abs_log2=float(np.median(np.abs(lr))))
            # extrapolated tau(p)
            tau_e = math.exp(np.polyval(extrap[r], p))
            ph = predict(byp[p], tau_e, "sigma", r)
            e["extrap"] = dict(tau=tau_e, pred_mean=float(ph.mean()), ratio_of_means=float(ph.mean() / po.mean()), log2_ratio_mean=float(np.mean(np.log2(ph / po))))
            # own-T diagnostic (shape error only)
            pw = arr(byp[p], r, "popt_own")
            e["own"] = dict(pred_mean=float(pw.mean()), ratio_of_means=float(pw.mean() / po.mean()), log2_ratio_mean=float(np.mean(np.log2(pw / po))),
                            log2_ratio_sd=float(np.std(np.log2(pw / po), ddof=1)))
            pred[f"{p}|{r}"] = e
    res["prediction"] = pred
    # S1 / S2
    s1 = {}
    for norm in ("sigma", "scale", "raw", "extrap", "own"):
        ok = True; worst = 1.0
        for p in TEST:
            for r in RS:
                q = pred[f"{p}|{r}"][norm]["ratio_of_means"]
                if not (0.67 <= q <= 1.5):
                    ok = False
                worst = max(worst, q, 1 / q)
        s1[norm] = dict(passed=bool(ok), worst_factor=float(worst))
    s2 = {}
    for r in RS:
        ps8 = list(range(8, 13))
        act = slope_p(ps8, [math.log2(pred[f"{p}|{r}"]["actual_mean"]) for p in ps8])
        d = dict(actual=act)
        for norm in ("sigma", "scale", "raw", "extrap", "own"):
            d[norm] = slope_p(ps8, [math.log2(pred[f"{p}|{r}"][norm]["pred_mean"]) for p in ps8])
            d[norm + "_diff"] = d[norm] - act
        s2[str(r)] = d
    res["S1"] = s1; res["S2"] = s2
    res["S2_pass"] = {norm: bool(all(abs(s2[str(r)][norm + "_diff"]) <= 0.15 for r in RS)) for norm in ("sigma", "scale", "raw", "extrap", "own")}
    # slopes over p = 4..12 vs project convention, predicted too
    sl = {}
    for r in RS:
        by_p = {p: arr(byp[p], r, "p_opt") for p in ALLP}
        sl[str(r)] = dict(arith=slope_boot(by_p), geo=slope_boot(by_p, geo=True),
                          pred_sigma=slope_p(ALLP, [math.log2(pred[f"{p}|{r}"]["sigma"]["pred_mean"]) for p in ALLP]),
                          own=slope_p(ALLP, [math.log2(pred[f"{p}|{r}"]["own"]["pred_mean"]) for p in ALLP]))
    res["slopes_bit_per_pair"] = sl

    # ---- D. Hamming structure of residuals (all-state OLS fit)
    ham = {}
    for p in ALLP:
        for r in RS:
            M = np.full((len(byp[p]), p + 1), np.nan)
            for i, x in enumerate(byp[p]):
                v = x["depths"][str(r)]["res_by_d"]
                M[i] = [np.nan if a is None else a for a in v]
            ham[f"{p}|{r}"] = [float(np.nanmean(M[:, d])) if (~np.isnan(M[:, d])).any() else None for d in range(p + 1)]
    res["res_by_d_mean"] = ham

    # ---- E. KZ
    kz = {}
    for p in ALLP:
        uniq = [x for x in byp[p] if x["n_opt"] == 1]
        for r in RS:
            em = arr(uniq, r, "eps_mean")
            pp = arr(uniq, r, "p_prod"); po = arr(uniq, r, "p_first_opt")
            kz[f"{p}|{r}"] = dict(n_unique=len(uniq), eps_mean=float(np.mean(em)), eps_ci=boot_mean_ci(em),
                                  log2_prod_over_true=ms(np.log2(pp / po)), ratio_of_means=float(pp.mean() / po.mean()),
                                  eps_min_reg=float(np.mean([min(x["depths"][str(r)]["eps"]) for x in uniq])),
                                  eps_max_reg=float(np.mean([max(x["depths"][str(r)]["eps"]) for x in uniq])))
    res["kz"] = kz
    fits = {}
    for p in ALLP:
        d = {}
        for lab, rr in (("r1-12", RS), ("r2-12", [r for r in RS if r >= 2]), ("r4-12", [r for r in RS if r >= 4])):
            y = np.log([kz[f"{p}|{r}"]["eps_mean"] for r in rr]); x = np.log(rr)
            b, a = np.polyfit(x, y, 1)
            # bootstrap over instances (unique-opt)
            uniq = [x_ for x_ in byp[p] if x_["n_opt"] == 1]
            bs = []
            for _ in range(300):
                ii = rng.integers(0, len(uniq), len(uniq))
                ys = [np.log(np.mean([uniq[j]["depths"][str(r)]["eps_mean"] for j in ii])) for r in rr]
                bs.append(np.polyfit(x, ys, 1)[0])
            d[lab] = dict(exponent=float(-b), lo=float(-np.percentile(bs, 97.5)), hi=float(-np.percentile(bs, 2.5)))
        fits[str(p)] = d
    res["kz_fits"] = fits
    # pooled across p of eps at fixed r: eps vs p
    res["eps_vs_p_dln_dp"] = {str(r): slope_p(ALLP, [math.log(kz[f"{p}|{r}"]["eps_mean"]) for p in ALLP]) for r in RS}

    # ---- G. v3 12 qubit family
    v3 = {}
    for r in RS:
        v3[str(r)] = {k: ms(arr(v3rows, r, k)) for k in ("tau_ml", "taus_ml", "tau_ols", "r2", "r2_lev", "res_opt", "res_opt_low", "p_opt", "popt_own", "eps_mean")}
        v3[str(r)]["res_opt_frac_pos"] = float((arr(v3rows, r, "res_opt") > 0).mean())
    res["v3_12q"] = v3
    json.dump(res, open(os.path.join(HERE, "termikus.json"), "w", encoding="utf-8"), indent=1)
    return res


if __name__ == "__main__" and False:
    r = main()
    print("rule unchanged:", r["meta"]["rule_unchanged_since_run"])
    print("S1", r["S1"]); print("S2pass", r["S2_pass"])


def extra():
    """KZ product slopes, unit conversion, figures, HW merge. Appended to termikus.json."""
    res = json.load(open(os.path.join(HERE, "termikus.json"), encoding="utf-8"))
    rows = load("scale_p")
    byp = {p: [x for x in rows if x["p"] == p] for p in ALLP}
    # KZ product form: slope over p of log2 mean(prod) vs log2 mean(P_opt) on unique-optimum instances; implied eps_eff
    kzp = {}
    for r in RS:
        pp, pt, ee = [], [], []
        for p in ALLP:
            u = [x for x in byp[p] if x["n_opt"] == 1]
            pp.append(math.log2(np.mean(arr(u, r, "p_prod")))); pt.append(math.log2(np.mean(arr(u, r, "p_first_opt"))))
            ee.append(1 - np.mean(arr(u, r, "p_first_opt")) ** (1 / p))
        kzp[str(r)] = dict(slope_prod=slope_p(ALLP, pp), slope_true=slope_p(ALLP, pt), eps_eff_by_p=[float(v) for v in ee],
                           slope_from_mean_eps=float(np.mean([-math.log2(1 - res["kz"][f"{p}|{r}"]["eps_mean"]) for p in ALLP]) * -1))
    res["kz_product_slopes"] = kzp
    # ---- units
    sc = json.load(open(os.path.join(PROJ, "results_scale", "scale_m2.json"), encoding="utf-8"))
    srows = list(sc["rows"].values())
    L3 = math.log2(3)
    def sl(key):
        return slope_p(ALLP, [math.log2(np.mean([x[key] for x in srows if x["p"] == p])) for p in ALLP])
    proj = {"QAOA r=4": sl("q4"), "QAOA r=12": sl("q12"), "QAOA r=32": sl("q32"), "QAOA r=64": sl("q64"), "1-opt": sl("ls"), "SA": sl("sa")}
    unit = {k: dict(bit_per_pair=v, bit_per_searchbit=v / L3, bit_per_qubit=v / 3) for k, v in proj.items()}
    lr = {"LR-QAOA 10 layers": 0.22, "LR-QAOA 100 layers": 0.05}
    res["units"] = dict(log2_3=L3, project=unit, lr_qaoa_bit_per_vertex=lr,
                        lr_qaoa_eta_in_searchbits=lr, ratio_project_r12_over_lr10=-(unit["QAOA r=12"]["bit_per_searchbit"]) / 0.22,
                        ratio_project_r64_over_lr100=-(unit["QAOA r=64"]["bit_per_searchbit"]) / 0.05)
    # ---- figures
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    T_ = res["table"]
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for r in RS:
        ax[0].plot(ALLP, [T_[f"{p}|{r}"]["tau_ml"]["mean"] for p in ALLP], "o-", label=f"r={r}")
        ax[1].plot(ALLP, [T_[f"{p}|{r}"]["taus_ml"]["mean"] for p in ALLP], "o-")
        ax[2].plot(ALLP, [T_[f"{p}|{r}"]["T_ml"]["mean"] for p in ALLP], "o-")
    for a, t in zip(ax, ("T_ML / sigma_C", "T_ML / scale (cost layer)", "T_ML (raw cost units)")):
        a.set_xlabel("p (pairs)"); a.set_title(t); a.set_yscale("log"); a.grid(alpha=.3)
    ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_teff.png"), dpi=130); plt.close(fig)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for p in (4, 6, 8, 10, 12):
        ax[0].loglog(RS, [res["kz"][f"{p}|{r}"]["eps_mean"] for r in RS], "o-", label=f"p={p}")
    ax[0].set_xlabel("r"); ax[0].set_ylabel("mean per-register error density eps"); ax[0].legend(); ax[0].grid(alpha=.3, which="both")
    for r in (1, 4, 12):
        ax[1].semilogy(ALLP, [res["prediction"][f"{p}|{r}"]["actual_mean"] for p in ALLP], "o-", label=f"actual r={r}")
        ax[1].semilogy(ALLP, [res["prediction"][f"{p}|{r}"]["sigma"]["pred_mean"] for p in ALLP], "x--", label=f"fixed-tau pred r={r}")
    ax[1].axvspan(8.5, 9.5, color="0.9"); ax[1].set_xlabel("p"); ax[1].set_ylabel("mean P(opt)"); ax[1].legend(fontsize=6); ax[1].grid(alpha=.3, which="both")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_kz_pred.png"), dpi=130); plt.close(fig)
    hwf = os.path.join(HERE, "hw_thermal.json")
    if os.path.exists(hwf):
        res["hw"] = json.load(open(hwf, encoding="utf-8"))
    json.dump(res, open(os.path.join(HERE, "termikus.json"), "w", encoding="utf-8"), indent=1)
    return res


if __name__ == "__main__":
    r = main()
    print("rule unchanged:", r["meta"]["rule_unchanged_since_run"], "S1", {k: v["passed"] for k, v in r["S1"].items()}, "S2", r["S2_pass"])
    e = extra()
    print(json.dumps(e["units"], indent=1)); print({r: (round(v["slope_prod"], 2), round(v["slope_true"], 2)) for r, v in e["kz_product_slopes"].items()})
