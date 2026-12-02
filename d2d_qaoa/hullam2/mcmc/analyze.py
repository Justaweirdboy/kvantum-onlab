"""Osszesites: resttablak, kitevo-illesztes (bootstrap), talalati idok, zaj. Kimenet: results/summary.json + results/tables.md"""
import json, glob
from mcmc_core import *

R = os.path.join(HERE, "results")
LN3 = math.log(3)
PS = [3, 4, 5, 6, 7]
rng = np.random.default_rng(7)
FAM = {"a": "Q-a MDM", "b": "Q-b (MDM)^2", "c": "Q-c Layden"}
CL = {"egyenletes": "egyenletes", "lokalis_egyenletes": "lokalis (egyenletes ujrasorsolas)", "lokalis_hofurdo": "lokalis (hofurdo)"}
fixed = json.load(open(os.path.join(R, "fixed.json")))


def loadp(kind, p):
    fn = os.path.join(R, f"{kind}_p{p}.json")
    return json.load(open(fn)) if os.path.exists(fn) else {}


def fit_k(ps, vals, B=2000):
    """vals: dict p -> array(instances) of delta. log-atlag (geometriai) ~ a - k ln3 p. Bootstrap a peldanyokon."""
    ps = [p for p in ps if p in vals and len(vals[p])]
    X = np.array(ps, float)
    L = {p: np.log(np.maximum(np.array(vals[p]), 1e-300)) for p in ps}

    def slope(Ls):
        y = np.array([Ls[p].mean() for p in ps])
        return -np.polyfit(X, y, 1)[0] / LN3
    k = slope(L)
    bs = []
    for _ in range(B):
        bs.append(slope({p: L[p][rng.integers(0, len(L[p]), len(L[p]))] for p in ps}))
    return float(k), [float(np.quantile(bs, .025)), float(np.quantile(bs, .975))]


gap = {p: loadp("gap_test", p) for p in PS}
summ = {"gap": {}, "exponent": {}, "hit": {}, "noise": {}}
UNRES = 1e-10
# ---------------- rés
for ti, T in enumerate(TS):
    rows = {}
    for p in PS:
        if not gap[p]:
            continue
        keys = sorted(gap[p])
        d = {}
        def cl(v):
            return [x for x in v if np.isfinite(x)]
        for f in "abc":
            G = [np.array(gap[p][k][f]) for k in keys]           # (grid, T, 3)
            fi = fixed[f]["idx"]
            kp = reduced_keep(f)
            d[f"{f}_best"] = cl([float(np.nanmax(g[kp, ti, 1])) if np.isfinite(g[kp, ti, 1]).any() else np.nan for g in G])     # kozos reszracs minden p-re
            d[f"{f}_bestfull"] = cl([float(np.nanmax(g[:, ti, 1])) if np.isfinite(g[:, ti, 1]).any() else np.nan for g in G])
            d[f"{f}_fixed"] = cl([float(g[fi, ti, 1]) for g in G])
            d[f"{f}_fixed_l2"] = cl([float(g[fi, ti, 0]) for g in G])
            g0 = [i for i, (gg, bb) in enumerate(GRID_AB) if gg == 0.0]
            d[f"{f}_gamma0"] = cl([float(np.nanmax(g[g0, ti, 1])) if np.isfinite(g[g0, ti, 1]).any() else np.nan for g in G]) if f != "c" else []
        for cn in CL:
            d[cn] = cl([gap[p][k]["cl"][cn][ti][1] for k in keys])
            d[cn + "_l2"] = cl([gap[p][k]["cl"][cn][ti][0] for k in keys])
        rows[p] = d
    summ["gap"][str(T)] = {str(p): {k: (float(np.exp(np.mean(np.log(np.maximum(v, 1e-300))))) if len(v) else None) for k, v in d.items()} for p, d in rows.items()}
    summ["gap"][str(T) + "_n"] = {str(p): len(d["a_fixed"]) for p, d in rows.items()}
    summ["gap"][str(T) + "_min"] = {str(p): {k: (float(np.min(v)) if len(v) else None) for k, v in d.items()} for p, d in rows.items()}
    ex = {}
    for name in (rows[PS[0]].keys() if rows else []):
        vals = {p: rows[p][name] for p in rows if len(rows[p][name])}
        if len(vals) >= 3:
            ex[name] = fit_k(list(vals), vals)
    summ["exponent"][str(T)] = ex

# ---------------- talalati ido
H = {p: loadp("hit", p) for p in PS}
TH = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, float("inf")]
for p in PS:
    if not H[p]:
        continue
    keys = sorted(H[p])
    rows = {}
    cols = {}
    for k in keys:
        r = H[p][k]
        b = r["bench"]
        cols.setdefault("1-opt", []).append(b["opt1_evals_to_hit"])
        cols.setdefault("SA hangolt (L=10)", []).append(b["sa_tuned_evals_to_hit"])
        cols.setdefault("SA projekt (3000 lepes)", []).append(b["sa_proj_evals_to_hit"])
        cols.setdefault("QAOA r=3 mintavetel", []).append(b["qaoa_r3_shots_to_hit"])
        cols.setdefault("QAOA r=12 mintavetel", []).append(b["qaoa_r12_shots_to_hit"])
        cols.setdefault("egyenletes minta (N/n_opt)", []).append(b["uniform_evals"])
        for nm, key in (("MH egyenletes", "uniform"), ("MH lokalis egyenletes", "local_unif"), ("MH lokalis hofurdo", "local_hb")):
            v = np.array(r[key])
            cols.setdefault(nm + " [legjobb T]", []).append(float(v.min()))
            cols.setdefault(nm + " [T-ek]", []).append(v.tolist())
        for f in "abc":
            Hd = r[f"H_{f}"]
            arr = np.array(list(Hd.values()))                     # (settings, TH)
            fi = str(r[f"fixed_idx_{f}"])
            cols.setdefault(f"MH {FAM[f]} fixed [legjobb T]", []).append(float(np.array(Hd[fi]).min()))
            cols.setdefault(f"MH {FAM[f]} fixed [T-ek]", []).append(Hd[fi])
            cols.setdefault(f"MH {FAM[f]} racs-opt [legjobb T]", []).append(float(arr.min()))
            cols.setdefault(f"MH {FAM[f]} racs-opt [bestT]", []).append(TH[int(arr.min(0).argmin())])
    summ["hit"][str(p)] = {k: ([float(np.exp(np.mean(np.log(v)))) if k.endswith("[legjobb T]") or "[" not in k else None][0]) for k, v in cols.items()
                           if not k.endswith("[T-ek]") and not k.endswith("[bestT]")}
    summ["hit"][str(p)]["_n"] = len(keys)
    # T-profil (geometriai atlag peldanyok felett) a fix beallitasokra es klasszikusokra
    prof = {}
    for k, v in cols.items():
        if k.endswith("[T-ek]"):
            prof[k[:-6]] = np.exp(np.mean(np.log(np.array(v)), axis=0)).tolist()
    summ["hit"][str(p)]["_Tprofile"] = prof
    # hit-exponensek: kesobb
_sa = os.path.join(R, "sa_tune.json")
if os.path.exists(_sa):
    for p_, d_ in json.load(open(_sa)).items():
        if p_ in summ["hit"]:
            summ["hit"][p_]["SA ujrahangolt (p-re, kivalaszto seedeken)"] = d_["test_gm"]
summ["hit_TH"] = TH
# hit idő p-fuggese: illesztes 3^(k p)
hf = {}
names = None
for p in PS:
    if str(p) in summ["hit"]:
        names = [k for k in summ["hit"][str(p)] if not k.startswith("_")]
        break
if names:
    for nm in names:
        pts = [(p, summ["hit"][str(p)][nm]) for p in PS if str(p) in summ["hit"] and summ["hit"][str(p)].get(nm)]
        if len(pts) >= 3:
            X = np.array([a for a, _ in pts], float); Y = np.log([b for _, b in pts])
            hf[nm] = float(np.polyfit(X, Y, 1)[0] / LN3)
summ["hit_scaling_exponent_3^(k p)"] = hf

# ---------------- zaj
for p in (4, 5, 6):
    N = loadp("noise", p)
    if not N:
        continue
    agg = {}
    for f in "abc":
        for mn in next(iter(N.values()))[f]:
            for T in ("1.0", "2.0", "4.0", "8.0"):
                tvs = [N[k][f][mn][T]["tv"] for k in N]
                hits = [N[k][f][mn][T]["hit"] for k in N]
                hid = [N[k][f]["ideal"][T]["hit"] for k in N]
                va = [N[k][f][mn][T]["accept_valid"] for k in N]
                po = [N[k][f][mn][T]["p_opt_stat"] / max(N[k][f][mn][T]["p_opt_gibbs"], 1e-300) for k in N]
                agg[f"{f}|{mn}|{T}"] = dict(tv_med=float(np.median(tvs)), tv_max=float(np.max(tvs)), hit_ratio_gm=float(np.exp(np.mean(np.log(np.array(hits) / np.array(hid))))),
                                           valid_mean=float(np.mean(va)), popt_ratio_gm=float(np.exp(np.mean(np.log(po)))), n=len(N))
    summ["noise"][str(p)] = agg
fn = os.path.join(R, "noise_gate_p3.json")
if os.path.exists(fn):
    Gt = json.load(open(fn))
    g = {}
    for T in ("1.0", "2.0", "4.0", "8.0"):
        g[T] = {m: dict(tv_med=float(np.median([Gt[k][T][m]["tv"] for k in Gt])), hit_med=float(np.median([Gt[k][T][m]["hit"] for k in Gt])),
                        asym_med=float(np.median([Gt[k][T][m]["asym"] for k in Gt]))) for m in ("ideal", "endmodel", "gate")}
    g["max_abs_diff_Q_gate_vs_end"] = float(np.median([Gt[k]["max|Qgate-Qend|"] for k in Gt]))
    g["valid_gate"] = float(np.mean([Gt[k]["valid_frac_gate"] for k in Gt])); g["valid_end"] = float(np.mean([Gt[k]["valid_frac_end"] for k in Gt]))
    summ["noise"]["gate_p3"] = g
json.dump(summ, open(os.path.join(R, "summary.json"), "w"), indent=1)

# ---------------- szoveges tablak
L = []
for ti, T in enumerate(TS):
    L.append(f"\n### Res (delta_abs = 1 - max|lambda|), T = {T}, mértani átlag a példányokon\n")
    cols = ["a_best", "a_fixed", "b_best", "b_fixed", "c_best", "c_fixed", "egyenletes", "lokalis_egyenletes", "lokalis_hofurdo"]
    L.append("| p | " + " | ".join(cols) + " |")
    L.append("|---|" + "---|" * len(cols))
    for p in PS:
        d = summ["gap"][str(T)].get(str(p))
        if d:
            L.append(f"| {p} | " + " | ".join(f"{d[c]:.3g}" for c in cols) + " |") if False else L.append(f"| {p} | " + " | ".join(("-" if d[c] is None else f"{d[c]:.3g}") for c in cols) + " |")
    L.append("\nk (delta ~ 3^(-k p)), 95% bootstrap CI:\n")
    L.append("| javaslat | k | CI |")
    L.append("|---|---|---|")
    for nm, (k, ci) in summ["exponent"][str(T)].items():
        if not nm.endswith("_l2") and "gamma0" not in nm:
            L.append(f"| {nm} | {k:.3f} | [{ci[0]:.3f}, {ci[1]:.3f}] |")
# ---------------- sigma-normalizalt T
SG = {p: loadp("sigma", p) for p in PS}
TAUS = ["0.05", "0.1", "0.2", "0.4"]
summ["sigma"] = {}
for tau in TAUS:
    names = ["a", "b", "c", "gamma0_best", "egyenletes", "lokalis_egyenletes", "lokalis_hofurdo"]
    vals = {nm: {p: [SG[p][k][tau][nm] for k in SG[p]] for p in PS if SG[p]} for nm in names}
    summ["sigma"][tau] = {nm: dict(gm={str(p): float(np.exp(np.mean(np.log(np.maximum(v, 1e-300))))) for p, v in vals[nm].items()},
                                   k=fit_k(list(vals[nm]), vals[nm]) if len(vals[nm]) >= 3 else None) for nm in names}
NL = chr(10)
L.append(NL + "## T = tau * sigma_C (rogzitett beallitasok, tarsitott szamok: geometriai atlag)" + NL)
for tau in TAUS:
    L.append(NL + f"tau = {tau}" + NL)
    L.append("| javaslat | " + " | ".join(f"p={p}" for p in PS if SG[p]) + " | k [CI] |")
    L.append("|---|" + "---|" * (1 + sum(1 for p in PS if SG[p])))
    for nm, v in summ["sigma"][tau].items():
        k = v["k"]
        L.append(f"| {nm} | " + " | ".join(f"{v['gm'][str(p)]:.3g}" for p in PS if SG[p]) + (f" | {k[0]:.2f} [{k[1][0]:.2f}, {k[1][1]:.2f}] |" if k else " | - |"))
json.dump(summ, open(os.path.join(R, "summary.json"), "w"), indent=1)
open(os.path.join(R, "tables_gap.md"), "w", encoding="utf-8").write("\n".join(L))
print("\n".join(L)[:6000])
