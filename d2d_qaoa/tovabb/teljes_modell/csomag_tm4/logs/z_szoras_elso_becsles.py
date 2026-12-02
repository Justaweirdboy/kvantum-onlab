import json, re, numpy as np
def load(pkg, tag):
    e = json.load(open(f"{pkg}/eredmeny_{tag}.json", encoding="utf-8"))
    p = json.load(open(f"{pkg}/predictions_{tag}.json", encoding="utf-8"))["per_circuit"]
    return e, p
def calib(pkg, tag, model, km, pen):
    e, p = load(pkg, tag)
    rows = []
    for job, pc in e["per_circuit"].items():
        seeds = sorted({int(k.split("__i")[1]) for k in pc if k.startswith(model + "_" + km + "__")})
        for s in seeds:
            a, b = f"{model}_{km}__i{s}", f"{model}_{pen}__i{s}"
            rows.append((job, pc[a]["p_opt_raw"], pc[b]["p_opt_raw"], p[a]["M1"]["p_opt_raw"], p[b]["M1"]["p_opt_raw"], pc[a]["shots"]))
    r = np.array([x[1:] for x in rows]); jobs = np.array([x[0] for x in rows])
    Mk, Mp = r[:, 2].mean(), r[:, 3].mean()
    Z = r[:, 0] / Mk - r[:, 1] / Mp
    Zp = r[:, 2] / Mk - r[:, 3] / Mp
    S = r[:, 4]
    shot = (r[:, 2] * (1 - r[:, 2]) / (S * Mk**2) + r[:, 3] * (1 - r[:, 3]) / (S * Mp**2))
    # within-job pooled variance
    vw = np.mean([Z[jobs == j].var(ddof=1) for j in np.unique(jobs)])
    vp = np.mean([Zp[jobs == j].var(ddof=1) for j in np.unique(jobs)])
    ex = vw - vp - shot.mean()
    print(f"{tag} {model} {km} vs {pen}: n={len(Z)} meanZ={Z.mean():+.3f} SD_obs(within)={np.sqrt(vw):.3f} SD_M1={np.sqrt(vp):.3f} SD_shot={np.sqrt(shot.mean()):.3f} sigma_extra={np.sqrt(max(ex,0)):.3f} (var {ex:+.3f}) Mk={Mk:.4f} Mp={Mp:.4f}")
calib("csomag_tm3", "tm3", "T4_4", "c_r4", "d_0.25gmax_r4")
calib("csomag_tm3", "tm3", "L6", "c_r5", "d_0.75gmax_r6")
calib("csomag_tm3b", "tm3b", "L6", "c_r5", "d_0.75gmax_r8")
