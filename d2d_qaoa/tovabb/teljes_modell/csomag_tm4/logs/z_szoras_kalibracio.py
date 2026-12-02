"""tm4 terv 0. pont: Z-szoras kalibracioja a tm3/tm3b adatain (nyers Z_i es a hanyadosbecslo reziduuma e_i), es I. faju hiba
M1-szerinti nullszimulacioval. Utolagos (a tm3/tm3b ismert adatain), a tm4 tervezesehez. 2026-12-01."""
import json, numpy as np
from scipy import stats
def rows_of(pkg, tag, model, km, pen):
    e = json.load(open(f"{pkg}/eredmeny_{tag}.json", encoding="utf-8"))
    p = json.load(open(f"{pkg}/predictions_{tag}.json", encoding="utf-8"))["per_circuit"]
    out = []
    for job, pc in e["per_circuit"].items():
        for k in pc:
            if k.startswith(model + "_" + km + "__"):
                s = k.split("__i")[1]; a, b = f"{model}_{km}__i{s}", f"{model}_{pen}__i{s}"
                out.append((job, pc[a]["p_opt_raw"], pc[b]["p_opt_raw"], p[a]["M1"]["p_opt_raw"], p[b]["M1"]["p_opt_raw"], pc[a]["shots"]))
    jobs = np.array([x[0] for x in out]); r = np.array([x[1:] for x in out], float)
    return jobs, r[:, 0], r[:, 1], r[:, 2], r[:, 3], r[:, 4]
def stat(jobs, Pk, Pp, Mk, Mp, resid):
    mk, mp = Mk.mean(), Mp.mean()
    Z = Pk / mk - Pp / mp
    if resid:
        Rk, Rp = Pk.mean() / mk, Pp.mean() / mp
        u = (Pk - Rk * Mk) / mk - (Pp - Rp * Mp) / mp
    else:
        u = Z
    J = np.unique(jobs); m = np.mean([Z[jobs == j].mean() for j in J])
    v = [u[jobs == j].var(ddof=1) / (jobs == j).sum() for j in J]
    se = np.sqrt(np.sum(v)) / len(J)
    df = np.sum(v) ** 2 / np.sum([vi ** 2 / ((jobs == j).sum() - 1) for vi, j in zip(v, J)])
    return m, se, df, u
for pkg, tag, model, km, pen in [("csomag_tm3", "tm3", "T4_4", "c_r4", "d_0.25gmax_r4"), ("csomag_tm3", "tm3", "L6", "c_r5", "d_0.75gmax_r6"),
                                 ("csomag_tm3b", "tm3b", "L6", "c_r5", "d_0.75gmax_r8")]:
    jobs, Pk, Pp, Mk, Mp, S = rows_of(pkg, tag, model, km, pen)
    shot = np.mean(Mk * (1 - Mk) / (S * Mk.mean() ** 2) + Mp * (1 - Mp) / (S * Mp.mean() ** 2))
    for resid in (False, True):
        m, se, df, u = stat(jobs, Pk, Pp, Mk, Mp, resid)
        vw = np.mean([u[jobs == j].var(ddof=1) for j in np.unique(jobs)])
        print(f"{tag} {model} {'rezid' if resid else 'nyers'}: Zbar={m:+.3f} SE={se:.4f} t={m/se:+.2f} p={2*stats.t.sf(abs(m/se), df):.4f} "
              f"SD_within={np.sqrt(vw):.3f} SD_shot={np.sqrt(shot):.3f} sigma_extra={np.sqrt(max(vw-shot,0)):.3f}")
    # nullszimulacio: a gep = h * M1 * exp(N(0, s)) karonkent, binomialis loves; I. faju hiba a rezidualis SE-vel
    rng = np.random.default_rng(4)
    for sx in (0.0, 0.3):
        rej = [0, 0]
        for it in range(2000):
            h = rng.uniform(0.7, 1.1)
            qk = np.clip(h * Mk * np.exp(rng.normal(0, sx, len(Mk))), 0, 1); qp = np.clip(h * Mp * np.exp(rng.normal(0, sx, len(Mp))), 0, 1)
            sk = rng.binomial(S.astype(int), qk) / S; sp = rng.binomial(S.astype(int), qp) / S
            for i, resid in enumerate((False, True)):
                m, se, df, _ = stat(jobs, sk, sp, Mk, Mp, resid)
                rej[i] += 2 * stats.t.sf(abs(m / se), df) < 0.05
        print(f"   nullszim (lognorm extra {sx}): I. faju hiba nyers {rej[0]/2000:.3f}, rezid {rej[1]/2000:.3f}")
