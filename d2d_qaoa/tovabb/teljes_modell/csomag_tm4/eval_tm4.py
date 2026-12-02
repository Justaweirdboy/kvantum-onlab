#!/usr/bin/env python
"""eval_tm4.py: pre-registered evaluator of tm4 (terv_tm4.md 3., 4., 10.): does the KM extra loss vs M1 appear with 2 users (T2_5) as with 4 users (T4_4)?
Raw counts only. Jobs, models, arms, alpha come from tm4_config.json / the manifest / the frozen predictions.

Inputs: counts files as written by run_ibm_tm4.py --fetch (counts_tm4.json), circuits_manifest_tm4.json, predictions_tm4.json.
  python eval_tm4.py --counts A=COUNTS_A.json --counts B=COUNTS_B.json ... [--out eredmeny_tm4.json]   (a missing job = not complete)
  python eval_tm4.py --selftest [--dir D]                                                             (writes selftest_tm4.json into D)

Hard stop (SystemExit): predictions hash / manifest hash / config hash / arms_t25.json hash / own hash mismatch.
A job is COMPLETE only if: 'problems' key present and empty; job tags == [d2d_tm4, d2d_tm4_J, psha_a_<first32>, psha_b_<last32>]; backend ibm_kingston;
exactly the manifest's pubs (no duplicate / unknown / missing); every pub has exactly the manifest's shot count. Else the job is excluded (reasons listed).
Branches (J_c = complete jobs): >= 2 -> verdict on the complete jobs; exactly 1 -> descriptive ("egy job, nincs ítélet"); 0 -> "nincs adat".

Z_i = P_km,i / Mbar_km - P_pen,i / Mbar_pen (raw P(opt)); Mbar_a = mean frozen M1 raw P(opt) of arm a over the instances of the model's COMPLETE jobs.
Primary: Zbar_T25 (job-blocked: Zbar = (1/J) sum_j Zbar_j, SE^2 = (1/J^2) sum_j s2_j/n_j, Welch-Satterthwaite df, two-sided t, alpha 5%).
Secondary (labelled "másodlagos"): S1 Zbar_T44; S2 D = Zbar_T44 - Zbar_T25; S3 Q = Zbar_T25 - Zbar_T44/2 (SE^2 = SE^2_T25 + SE^2_T44/4).
Sensitivity ("érzékenység"): the same four tests with the residual SE (e_i, 13.4 of the terv). Reading (terv 10.): only if S1 is significantly < 0.
Decoder: 12 qubits; clbit j = j-th character of the counts key from the right. T(n,p): users clbits 0..n-1, pair k = clbits (n+2k, n+2k+1); anchor (8 qubit): pair k = (2k, 2k+1), k<4.
"""
import argparse
import hashlib
import json
import math
import os
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
CONFIG = "tm4_config.json"
TERV_MD, TERV_SHA = "terv_tm4.md", "terv_tm4.sha256"
ARMS_T25 = "arms_t25.json"
PRED_JSON, PRED_SHA, MANIFEST = "predictions_tm4.json", "predictions_tm4.sha256", "circuits_manifest_tm4.json"
ALPHA = 0.05
ANCHOR = "c8_r3__i1013"
T25, T44 = "T2_5", "T4_4"
SECONDARY = "másodlagos próba"
SENS = "érzékenység"
V_NEG = "a KM M1-en felüli többletvesztesége 2 felhasználóval is kimutatható"                       # Z_T25 < 0, rejected
V_POS = "2 felhasználóval a KM a jóslatához képest kevesebbet veszít, mint a büntetőtagos"          # Z_T25 > 0, rejected
V_NONE = "2 felhasználóval nem mutatható ki"                                                       # not an equivalence statement
V_NODATA = "nincs adat"
V_ONE = "egy job, nincs ítélet"
BR_VERDICT = "ítélet"
R_NOREP = "a T(4,4)-többletveszteség ma nem ismétlődött; a nevesített olvasat nem alkalmazható"
R_S1POS = "S1 szignifikánsan > 0: a nevesített olvasat nem alkalmazható (a terv erre az esetre nem rendelkezik)"
R_PRES = "jelenlét-jellegű: 2 felhasználóval a 4 felhasználóséhoz mérhető"
R_BOUND = "a T(4,4)-hez (több felhasználóhoz) kötött"
R_MID = "közbülső (fokozatos)"
R_NONE_FIT = "egyik nevesített hipotézis sem illik"
R_DPOS = "a felhasználószám-magyarázat ellen szól"
HYP = {"K": "K (T(4,4)-hez kötött: Z_T25 = 0)", "F": "F (fokozatos: Q = 0)", "J": "J (jelenlét: D = 0)"}


def _sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def terv_ok(here=HERE):
    """terv_tm4.sha256 (lines '<hash> *terv_tm4.md', '<hash> *tm4_config.json') must match the files; returns (terv sha, config sha)"""
    want = {}
    with open(os.path.join(here, TERV_SHA)) as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 2:
                want[p[1].lstrip("*")] = p[0].lower()
    if not (TERV_MD in want and CONFIG in want and len(want) >= 7):
        raise SystemExit(f"{TERV_SHA} must list the terv, the config and the 5 planning files; refusing.")
    for fn, w in want.items():                     # ALL listed files (terv, config, logs/ planning files)
        q = os.path.join(here, fn)
        got = _sha(q) if os.path.isfile(q) else None
        if w != got:
            raise SystemExit(f"{fn} ({got}) does not match {TERV_SHA} ({w}); refusing.")
    return want[TERV_MD], want[CONFIG]


def job_tags_for(h, j, tag):
    return [tag, f"{tag}_{j}", "psha_a_" + h[:32], "psha_b_" + h[32:]]


def fmt(v, nd=3):
    return f"{v:+.{nd}f}".replace(".", ",")


# ----------------------------------------------------------------------------------------------
# statistics (shared with pkg_tm4.py --gate)
# ----------------------------------------------------------------------------------------------
def welch(comps):
    """comps: [(variance of a (weighted) component of the estimate, dof)] -> (se, df)"""
    se2 = sum(c for c, _ in comps)
    den = sum(c * c / d for c, d in comps if c > 0)
    return math.sqrt(se2), (se2 * se2 / den if den > 0 else float("inf"))


def tests(est, se, df, alpha=ALPHA):
    from scipy.stats import t as tdist
    t = est / se if se > 0 else (math.inf if est > 0 else (-math.inf if est < 0 else 0.0))
    p = float(2 * tdist.sf(abs(t), df)) if math.isfinite(t) else (0.0 if est != 0 else 1.0)
    tc = float(tdist.ppf(1 - alpha / 2, df))
    return dict(est=est, se=se, df=df, t=t, p=p, ci95=[est - tc * se, est + tc * se], rejected=bool(p <= alpha))


def lincomb(terms):
    """terms: [(weight, [(n, mean, var) per complete job])]; est = sum_terms w * (1/J) sum_j mean_j; SE^2 = sum_terms w^2 (1/J^2) sum_j var_j / n_j; Welch df (dof n-1)"""
    J = len(terms[0][1])
    est = sum(w * sum(g[1] for g in grp) for w, grp in terms) / J
    comps = [(w * w * g[2] / (g[0] * J * J), g[0] - 1) for w, grp in terms for g in grp]
    se, df = welch(comps)
    return se, df, est


def blocked(pos, neg=(), alpha=ALPHA):
    se, df, est = lincomb([(1.0, g) for g in pos] + [(-1.0, g) for g in neg])
    return tests(est, se, df, alpha)


def power_at(est, se, df, alpha=ALPHA):
    """two-sided power of the t test at true effect est (noncentral t); NaN from scipy at huge ncp means power ~ 1"""
    from scipy import stats
    if not se > 0:
        return 1.0 if est != 0 else alpha
    tc = stats.t.ppf(1 - alpha / 2, df)
    v = float(stats.nct.sf(tc, df, est / se) + stats.nct.cdf(-tc, df, est / se))
    return 1.0 if math.isnan(v) else v


def cochran_q(ests, ses):
    from scipy.stats import chi2
    J = len(ests)
    if J < 2 or any(not s > 0 for s in ses):
        return dict(Q=None, df=J - 1, p=None)
    w = [1 / (s * s) for s in ses]
    xb = sum(wi * x for wi, x in zip(w, ests)) / sum(w)
    q = sum(wi * (x - xb) ** 2 for wi, x in zip(w, ests))
    return dict(Q=q, df=J - 1, p=float(chi2.sf(q, J - 1)))


def group_stats(d):
    n = len(d)
    mu = sum(d) / n
    return n, mu, sum((v - mu) ** 2 for v in d) / (n - 1)


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy) if sx > 0 and sy > 0 else float("nan")


def sig_label(t):
    if not t["rejected"]:
        return "nem kimutatható"
    return "szignifikánsan < 0" if t["est"] < 0 else "szignifikánsan > 0"


# ----------------------------------------------------------------------------------------------
# decoding / hashes / per job
# ----------------------------------------------------------------------------------------------
def valid_of(idx, n_users, n_pairs):
    return all(((idx >> (n_users + 2 * k)) & 3) != 3 for k in range(n_pairs))


def circuit_metrics(counts, n_users, n_pairs, opt_idx):
    n = sum(counts.values())
    nv = no = 0
    opt = set(opt_idx)
    for key, c in counts.items():
        idx = int(key.replace(" ", ""), 2)
        if valid_of(idx, n_users, n_pairs):
            nv += c
        if idx in opt:
            no += c
    return dict(shots=n, valid=nv / n, p_opt_raw=no / n, p_opt_post=(no / nv if nv else float("nan")))


def metrics_from_vector(pv, n_users, n_pairs, opt_idx):
    import numpy as np
    a = np.arange(len(pv))
    ok = np.ones(len(pv), bool)
    for k in range(n_pairs):
        ok &= ((a >> (n_users + 2 * k)) & 3) != 3
    raw = float(pv[list(opt_idx)].sum())
    v = float(pv[ok].sum())
    return dict(valid=v, p_opt_raw=raw, p_opt_post=raw / v if v > 0 else float("nan"))


def check_hashes(man_path, pred_path, check_self=False):
    d = os.path.dirname(os.path.abspath(pred_path))
    with open(os.path.join(d, PRED_SHA)) as f:
        want = f.read().split()[0].lower()
    got = _sha(pred_path)
    if got != want:
        raise SystemExit(f"{PRED_JSON} SHA-256 ({got}) does not match {PRED_SHA} ({want}); not evaluating.")
    with open(pred_path, encoding="utf-8") as f:
        rec = json.load(f)["hashes"]
    if _sha(man_path) != rec.get(MANIFEST):
        raise SystemExit(f"the manifest SHA-256 does not match the one recorded in {PRED_JSON}; not evaluating.")
    if check_self and _sha(os.path.abspath(__file__)) != rec.get("eval_tm4.py"):
        raise SystemExit(f"eval_tm4.py's own SHA-256 does not match the one recorded in {PRED_JSON}; not evaluating.")
    for fn in (CONFIG, ARMS_T25):
        cp = os.path.join(d, fn)
        if not os.path.isfile(cp) or _sha(cp) != rec.get(fn):
            raise SystemExit(f"{fn} SHA-256 does not match the one recorded in {PRED_JSON}; not evaluating.")
    return got


def spam_report(by, manifest):
    out = {}
    phys = {s["name"]: s["measured_physical_qubits"] for s in manifest["spam"]}
    for nm, want in (("spam12_zeros", "0"), ("spam12_ones", "1")):
        if nm not in by:
            continue
        counts = by[nm]
        n = sum(counts.values())
        flips = [0] * 12
        for key, c in counts.items():
            s = key.replace(" ", "")
            for j in range(12):
                if s[len(s) - 1 - j] != want:
                    flips[j] += c
        out[nm] = dict(mean_flip=sum(flips) / (12 * n), per_physical_qubit={str(phys[nm][j]): flips[j] / n for j in range(12)},
                       p_all_correct=counts.get(want * 12, 0) / n)
    return out


def check_job(cj, man, j, h, sub_id=None):
    """-> (reasons, by): reasons empty <=> the job is complete; by = circuit -> counts"""
    if cj is None:
        return ["nincs counts fájl ehhez a joghoz"], None
    reasons = []
    if "problems" not in cj:
        reasons.append("missing 'problems' key")
    elif cj["problems"]:
        reasons.append(f"fetch problems: {cj['problems']}")
    if sub_id and cj.get("job_id") != sub_id:
        reasons.append(f"job_id {cj.get('job_id')!r} differs from the local submission record's job_id {sub_id!r}")
    tg = cj.get("job_tags")
    want = job_tags_for(h, j, man["tag"])
    if not isinstance(tg, list) or sorted(tg) != sorted(want):
        reasons.append(f"job tags {tg} differ from the expected {want}")
    if cj.get("backend") != man["backend"]:
        reasons.append(f"backend {cj.get('backend')} is not {man['backend']}")
    known = {p["circuit"]: int(p["shots"]) for p in man["jobs"][j]["pubs"]}
    pubs = cj.get("pubs") or []
    if len(pubs) != len(man["jobs"][j]["pubs"]):
        reasons.append(f"{len(pubs)} pubs instead of the manifest's {len(man['jobs'][j]['pubs'])}")
    by = {}
    for p in pubs:
        if p["circuit"] in by:
            reasons.append(f"duplicate pub: {p['circuit']}")
        elif p["circuit"] not in known:
            reasons.append(f"unknown pub (not in this job's manifest): {p['circuit']}")
        else:
            by[p["circuit"]] = {k: int(v) for k, v in p["counts"].items()}
    miss = [n for n in known if n not in by]
    if miss:
        reasons.append(f"{len(miss)} missing pub(s), e.g. {miss[:3]}")
    short = {n: sum(by[n].values()) for n in known if n in by and sum(by[n].values()) != known[n]}
    if short:
        reasons.append(f"{len(short)} pub(s) with a shot total different from the manifest's: "
                       + ", ".join(f"{k}: {v} instead of {known[k]}" for k, v in list(short.items())[:5]))
    return reasons, by


def circuit_index(man):
    return {(c["model"], c["role"], c["instance"]): c["name"] for c in man["circuits"] if c.get("instance") is not None}


# ----------------------------------------------------------------------------------------------
# reading table (terv 10.), pure
# ----------------------------------------------------------------------------------------------
def reading(S1, K, F, Jt):
    """S1, K (= primary Z_T25), F (= S3, Q), Jt (= S2, D): test dicts -> (label, remaining hypotheses, extra lines). Exactly the terv's table."""
    extra = []
    if not S1["rejected"]:
        return R_NOREP, None, extra
    if S1["est"] > 0:
        return R_S1POS, None, extra
    rK, rF, rJ = K["rejected"], F["rejected"], Jt["rejected"]
    kneg = rK and K["est"] < 0
    fneg = rF and F["est"] < 0
    fpos = rF and F["est"] > 0
    jneg = rJ and Jt["est"] < 0
    if rJ and Jt["est"] > 0:
        extra.append(R_DPOS)
    if rK and rF and rJ:
        lab = R_NONE_FIT
    elif kneg and fneg and not rJ:
        lab = R_PRES
    elif jneg and fpos and not rK:
        lab = R_BOUND
    elif kneg and jneg and not rF:
        lab = R_MID
    else:
        rest = [HYP[k] for k, r in (("K", rK), ("F", rF), ("J", rJ)) if not r]
        lab = "eldöntetlen; a nem elutasított hipotézisek: " + (", ".join(rest) if rest else "nincs")
        return lab, rest, extra
    return lab, [HYP[k] for k, r in (("K", rK), ("F", rF), ("J", rJ)) if not r], extra


# ----------------------------------------------------------------------------------------------
# evaluation
# ----------------------------------------------------------------------------------------------
def job_rows(man, j, per, pc, idx):
    """{model: [dict(seed, km, pen, mkm, mpen, vkm, vpen)]}: hardware raw P(opt) and the frozen M1 raw P(opt) of the job's instances, in the manifest's seed order"""
    out = {}
    for m in man["models"]:
        rows = []
        for s in man["jobs"][j]["instances"][m]:
            a, b = idx[(m, "km", s)], idx[(m, "pen", s)]
            rows.append(dict(seed=s, km=per[a]["p_opt_raw"], pen=per[b]["p_opt_raw"], mkm=pc[a]["M1"]["p_opt_raw"], mpen=pc[b]["M1"]["p_opt_raw"],
                             vkm=per[a]["valid"], vpen=per[b]["valid"], pkm=per[a]["p_opt_post"], ppen=per[b]["p_opt_post"]))
        out[m] = rows
    return out


def boot_all(models, rows, done, Mbar, reps=2000, seed=12345):
    """job-stratified bootstrap (instances resampled within each job, numpy default_rng(12345), 2000): returns R per arm, rho per model, S2' and Zbar per model arrays"""
    import numpy as np
    rng = np.random.default_rng(seed)
    S = {m: {a: np.zeros(reps) for a in ("km", "pen")} for m in models}
    Z = {m: np.zeros(reps) for m in models}
    N = {m: 0 for m in models}
    Jc = len(done)
    for m in models:
        for j in done:
            rr = rows[j][m]
            n = len(rr)
            idx = rng.integers(0, n, (reps, n))
            km = np.array([r["km"] for r in rr], float)
            pen = np.array([r["pen"] for r in rr], float)
            S[m]["km"] += km[idx].sum(1)
            S[m]["pen"] += pen[idx].sum(1)
            z = km / Mbar[m]["km"] - pen / Mbar[m]["pen"]
            Z[m] += z[idx].mean(1) / Jc
            N[m] += n
    R = {m: {a: S[m][a] / N[m] / Mbar[m][a] for a in ("km", "pen")} for m in models}
    return R, Z


def ci(x):
    import numpy as np
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return [float(v) for v in np.percentile(x, [2.5, 97.5])] if len(x) else [None, None]


def evaluate(cjs, man, pred, h, labels=None, sub_ids=None):
    """cjs: {job letter: counts_json or None}; labels: arms_t25.json info.labels"""
    import numpy as np
    alpha = float(pred["decision_rules"]["alpha"])
    nphi = pred["decision_rules"].get("named_phi", {})
    jobs = list(man["jobs"])
    labels = list(labels or [])
    status, per_job, by_job = {}, {}, {}
    cm = {c["name"]: c for c in man["circuits"]}
    idx = circuit_index(man)
    pc = pred["per_circuit"]
    for j in jobs:
        reasons, by = check_job(cjs.get(j), man, j, h, (sub_ids or {}).get(j))
        status[j] = dict(complete=not reasons, reasons=reasons)
        if not reasons:
            by_job[j] = by
            per_job[j] = {nm: circuit_metrics(by[nm], cm[nm]["n_users"], cm[nm]["n_pairs"], cm[nm]["opt_clbit_indices"]) for nm in by if nm in cm}
    done = [j for j in jobs if status[j]["complete"]]
    res = dict(job_status=status, used_jobs=done, excluded_jobs={j: status[j]["reasons"] for j in jobs if j not in done}, labels=labels)
    if not done:
        res.update(verdict=V_NODATA, branch=V_NODATA, reason="; ".join(f"{j}: " + " | ".join(status[j]["reasons"]) for j in jobs))
        return res
    models = list(man["models"])
    rows = {j: job_rows(man, j, per_job[j], pc, idx) for j in done}
    Mbar = {m: {a: sum(r["m" + a] for j in done for r in rows[j][m]) / sum(len(rows[j][m]) for j in done) for a in ("km", "pen")} for m in models}
    Rhat = {m: {a: sum(r[a] for j in done for r in rows[j][m]) / sum(len(rows[j][m]) for j in done) / Mbar[m][a] for a in ("km", "pen")} for m in models}

    def z_of(r, m):
        return r["km"] / Mbar[m]["km"] - r["pen"] / Mbar[m]["pen"]

    def e_of(r, m):             # residual (13.4): hardware P minus Rhat * M1, normalised
        return ((r["km"] - Rhat[m]["km"] * r["mkm"]) / Mbar[m]["km"] - (r["pen"] - Rhat[m]["pen"] * r["mpen"]) / Mbar[m]["pen"])

    def zg(m, resid=False):
        out = []
        for j in done:
            z = [z_of(r, m) for r in rows[j][m]]
            n, mu, var = group_stats(z)
            if resid:
                var = group_stats([e_of(r, m) for r in rows[j][m]])[2]
            out.append((n, mu, var))
        return out

    def four(resid):
        a, b = zg(T25, resid), zg(T44, resid)
        return dict(Z_T25=blocked([a], (), alpha), Z_T44=blocked([b], (), alpha), D=blocked([b], [a], alpha),
                    Q=tests(*(lambda se, df, est: (est, se, df))(*lincomb([(1.0, a), (-0.5, b)])), alpha))
    prim, sens = four(False), four(True)
    one = len(done) == 1
    for dct, kind in ((prim, SECONDARY), (sens, SENS)):
        for k, x in dct.items():
            x.update(label=sig_label(x) if not one else "leíró (egy teljes job, címke nélkül)", kind=("elsődleges" if (dct is prim and k == "Z_T25") else kind))
    # --- descriptives
    desc = dict(arms={}, spam={}, anchor={}, per_job_Z={}, Mbar=Mbar, Rhat=Rhat)
    R, Zb = boot_all(models, rows, done, Mbar)
    for m in models:
        for a in ("km", "pen"):
            nms = [idx[(m, a, s)] for j in done for s in man["jobs"][j]["instances"][m]]
            vals = [per_job[cm[nm]["job"]][nm] for nm in nms]
            hw = [v["p_opt_raw"] for v in vals]
            pr = [pc[nm]["M1"]["p_opt_raw"] for nm in nms]
            desc["arms"][f"{m}|{a}"] = dict(arm=cm[nms[0]]["arm"], n=len(nms), mean_raw=sum(hw) / len(hw), mean_valid=sum(v["valid"] for v in vals) / len(vals),
                                            mean_post=sum(v["p_opt_post"] for v in vals) / len(vals), pred_mean_raw=sum(pr) / len(pr),
                                            R=Rhat[m][a], R_boot95=ci(R[m][a]), corr_with_pred=pearson(hw, pr))
        rho = Rhat[m]["km"] / Rhat[m]["pen"]
        allr = [r for j in done for r in rows[j][m]]
        desc["arms"][f"{m}|rho"] = dict(rho=rho, rho_boot95=ci(R[m]["km"] / R[m]["pen"]),
                                        raw_delta_km_minus_pen=sum(r["km"] - r["pen"] for r in allr) / len(allr),
                                        pred_delta_km_minus_pen=sum(r["mkm"] - r["mpen"] for r in allr) / len(allr))
        zj = []
        for j, (n, mu, var) in zip(done, zg(m)):
            zj.append(dict(job=j, n=n, Z=mu, se=math.sqrt(var / n)))
        desc["per_job_Z"][m] = dict(jobs=zj, cochran_Q=cochran_q([x["Z"] for x in zj], [x["se"] for x in zj]))
    s2p = np.log(R[T44]["km"] / R[T44]["pen"]) - np.log(R[T25]["km"] / R[T25]["pen"])
    s2p_est = math.log(Rhat[T44]["km"] / Rhat[T44]["pen"]) - math.log(Rhat[T25]["km"] / Rhat[T25]["pen"])
    s2p_ci = ci(s2p)
    s2p_sig = bool(s2p_ci[0] is not None and (s2p_ci[0] > 0 or s2p_ci[1] < 0))
    diffs = []
    if (s2p_est > 0) != (prim["D"]["est"] > 0):
        diffs.append("előjel")
    if s2p_sig != prim["D"]["rejected"]:
        diffs.append("szignifikancia")
    desc["S2prime"] = dict(est=s2p_est, ci95=s2p_ci, significant=s2p_sig, differs_from_S2=diffs,
                           note="S2' = ln rho_T44 - ln rho_T25 (rho = R_km/R_pen), job-stratified bootstrap 95%; label 'skálaérzékeny' if its sign or significance differs from S2")
    scale_label = ["skálaérzékeny"] if (diffs and not one) else []
    for j in done:
        a = per_job[j][ANCHOR]
        desc["anchor"][j] = dict(raw=a["p_opt_raw"], valid=a["valid"], pred_raw=pc.get(ANCHOR, {}).get("M1", {}).get("p_opt_raw"))
        desc["spam"][j] = spam_report(by_job[j], man)
    res.update(descriptive=desc, primary=prim, sensitivity=sens, scale_label=scale_label,
               groups={f"{m}|{j}": dict(n=g[0], mean=g[1], var=g[2]) for m in models for j, g in zip(done, zg(m))})
    # --- phi (only if S1 significantly < 0)
    if not one and prim["Z_T44"]["rejected"] and prim["Z_T44"]["est"] < 0:
        phi = prim["Z_T25"]["est"] / prim["Z_T44"]["est"]
        pb = ci(Zb[T25] / Zb[T44])
        res["phi"] = dict(est=phi, ci95=pb, named={k: dict(value=v, inside_ci95=bool(pb[0] is not None and pb[0] <= v <= pb[1])) for k, v in nphi.items()},
                          note="phi = Zbar_T25 / Zbar_T44; job-stratified bootstrap; K = 0, F = 1/2, J = 1, np_descriptive = 0.625")
    tag_labels = labels + scale_label
    for k in ("D", "Q"):
        prim[k]["labels"] = tag_labels
        sens[k]["labels"] = tag_labels
    if one:
        j = done[0]
        res.update(verdict=None, branch=V_ONE, job=j, label=V_ONE)
        return res
    t = prim["Z_T25"]
    verdict = V_NEG if t["rejected"] and t["est"] < 0 else (V_POS if t["rejected"] and t["est"] > 0 else V_NONE)
    t["verdict"] = verdict
    lab, rest, extra = reading(prim["Z_T44"], prim["Z_T25"], prim["Q"], prim["D"])
    slab, srest, sextra = reading(sens["Z_T44"], sens["Z_T25"], sens["Q"], sens["D"])
    res.update(verdict=verdict, branch=BR_VERDICT, test=t,
               reading=dict(label=lab, remaining=rest, extra=extra, labels=tag_labels, note="az összetétel mentén értendő (terv 1.); a címkék a terv 5. pontjából"),
               reading_sensitivity=dict(label=slab, remaining=srest, extra=sextra, kind=SENS))
    return res


def summary_lines(res):
    """Hungarian text summary"""
    L = []
    L.append("Jobok: " + ", ".join(f"{j}: " + ("teljes" if v["complete"] else "NEM teljes (" + " | ".join(v["reasons"])[:200] + ")") for j, v in res["job_status"].items()))
    if res["branch"] == V_NODATA:
        L.append(f"ÍTÉLET: {V_NODATA} - {res['reason'][:300]}")
        return L
    L.append(f"A kiértékelésben használt jobok: {res['used_jobs']}; kizárt: {list(res['excluded_jobs'])}")
    P, S = res["primary"], res["sensitivity"]
    names = (("Z_T25", "Z̄_T25 (elsődleges)"), ("Z_T44", "S1 Z̄_T44"), ("D", "S2 D = Z̄_T44 - Z̄_T25"), ("Q", "S3 Q = Z̄_T25 - Z̄_T44/2"))
    for k, nm in names:
        x = P[k]
        L.append(f"  {nm}: {fmt(x['est'])} (SE {x['se']:.3f}, df {x['df']:.1f}), 95% [{fmt(x['ci95'][0])}; {fmt(x['ci95'][1])}], p = {x['p']:.4g} - {x['label']}"
                 + (f" [{', '.join(x['labels'])}]" if x.get("labels") else ""))
    L.append(f"  {SENS} (reziduális SE): " + "; ".join(f"{nm.split()[0]} {fmt(S[k]['est'])} SE {S[k]['se']:.3f} p {S[k]['p']:.3g}" for k, nm in names))
    if res["branch"] == V_ONE:
        L.append(f"[{V_ONE}] job {res['job']}: leíró értékek, ítélet nélkül.")
    else:
        L.append(f"ÍTÉLET (elsődleges, terv 3.): {res['verdict']}")
        r = res["reading"]
        L.append(f"Olvasat (terv 10.): {r['label']}" + (f" | címkék: {', '.join(r['labels'])}" if r["labels"] else "") + "".join(f" | {e}" for e in r["extra"]))
        L.append(f"  {SENS}-olvasat: {res['reading_sensitivity']['label']}")
        if "phi" in res:
            ph = res["phi"]
            L.append(f"  φ = {ph['est']:.3f}, bootstrap 95% [{ph['ci95'][0]}; {ph['ci95'][1]}]; nevesített: " + ", ".join(f"{k}={v['value']} ({'benne' if v['inside_ci95'] else 'kívül'})" for k, v in ph["named"].items()))
    d = res["descriptive"]
    sp = d["S2prime"]
    L.append(f"  S2' = ln ρ_T44 - ln ρ_T25 = {sp['est']:+.3f}, 95% [{sp['ci95'][0]}; {sp['ci95'][1]}]" + (f"; eltér S2-től ({', '.join(sp['differs_from_S2'])}) -> skálaérzékeny" if sp["differs_from_S2"] else ""))
    for k, v in d["arms"].items():
        if k.endswith("|rho"):
            L.append(f"  {k}: ρ = {v['rho']:.3f} [{v['rho_boot95'][0]:.3f}; {v['rho_boot95'][1]:.3f}], nyers Δ = {v['raw_delta_km_minus_pen']:+.4f} (jósolt {v['pred_delta_km_minus_pen']:+.4f})")
        else:
            L.append(f"  {k}: nyers P(opt) {v['mean_raw']:.4f}, érvényes {v['mean_valid']:.3f}, utószűrt {v['mean_post']:.4f}, R = {v['R']:.3f} [{v['R_boot95'][0]:.3f}; {v['R_boot95'][1]:.3f}], korreláció a jóslattal {v['corr_with_pred']:.3f}")
    for m, x in d["per_job_Z"].items():
        L.append(f"  {m} jobonkénti Z̄_j: " + ", ".join(f"{z['job']} {z['Z']:+.3f}" for z in x["jobs"]) + f"; Cochran-Q {x['cochran_Q']}")
    return L


def _load(a):
    h = check_hashes(a.manifest, a.pred, check_self=True)
    with open(a.manifest, encoding="utf-8") as f:
        man = json.load(f)
    with open(a.pred, encoding="utf-8") as f:
        pred = json.load(f)
    return h, man, pred


ALLOWED_LABELS = ("CZ-ben nem illesztett", "időben nem illesztett")


def arms_labels(d):
    """info.labels of arms_t25.json, carried verbatim into the result; only the two labels of the terv (5.) are accepted"""
    p = os.path.join(d, ARMS_T25)
    if not os.path.isfile(p):
        return []
    with open(p, encoding="utf-8") as f:
        labs = list((json.load(f).get("info") or {}).get("labels") or [])
    bad = [x for x in labs if x not in ALLOWED_LABELS]
    if bad:
        raise SystemExit(f"arms_t25.json info.labels has unknown label(s) {bad}; allowed: {list(ALLOWED_LABELS)}")
    return labs


# ----------------------------------------------------------------------------------------------
# selftest
# ----------------------------------------------------------------------------------------------
def synth(man, j, qmap, rng, full_dists=None, tags=None, backend=None):
    """synthetic counts file of job j. qmap: {circuit: P(opt)} (two-key binomial) or full_dists (multinomial)"""
    pubs = []
    by = {c["name"]: c for c in man["circuits"]}
    for p in man["jobs"][j]["pubs"]:
        n, nm = p["shots"], p["circuit"]
        if nm.startswith("spam"):
            pubs.append(dict(circuit=nm, shots=n, role="spam", counts={("0" if nm.endswith("zeros") else "1") * 12: n}))
            continue
        c = by[nm]
        w = c["n_clbits"]
        if full_dists is not None:
            pv = full_dists[nm].astype(float)
            pv /= pv.sum()
            dr = rng.multinomial(n, pv)
            counts = {format(i, f"0{w}b"): int(k) for i, k in enumerate(dr) if k}
        else:
            k = int(rng.binomial(n, min(max(qmap[nm], 0.0), 1.0)))
            ko, kz = format(c["opt_clbit_indices"][0], f"0{w}b"), format(0, f"0{w}b")
            counts = {ko: k}
            counts[kz] = counts.get(kz, 0) + n - k
        pubs.append(dict(circuit=nm, shots=n, role=p["role"], counts=counts))
    return dict(job_id="synthetic", job_tags=tags, backend=backend or man["backend"], problems=[], pubs=pubs)


def _T(est, se, df=50.0, alpha=ALPHA):
    return tests(est, se, df, alpha)


def run_selftest(d=HERE):
    import copy
    import numpy as np
    mp, pj = os.path.join(d, MANIFEST), os.path.join(d, PRED_JSON)
    man = json.load(open(mp, encoding="utf-8"))
    pred = json.load(open(pj, encoding="utf-8"))
    h = check_hashes(mp, pj)
    labels = arms_labels(d)
    jobs = list(man["jobs"])
    J = len(jobs)
    tags = {j: job_tags_for(h, j, man["tag"]) for j in jobs}
    pr = pred["per_circuit"]
    dz = np.load(os.path.join(d, "distributions_tm4.npz"))
    cm = {c["name"]: c for c in man["circuits"]}
    base = {nm: pr[nm]["M1"]["p_opt_raw"] for nm in cm}
    rep = {"prediction_hash": h, "shots": man["shots_per_arm_instance"], "jobs": jobs, "labels_used": labels}
    maxdev = 0.0
    for c in man["circuits"]:
        mm = metrics_from_vector(dz[c["name"]].astype(float), c["n_users"], c["n_pairs"], c["opt_clbit_indices"])
        maxdev = max(maxdev, abs(mm["p_opt_raw"] - pr[c["name"]]["M1"]["p_opt_raw"]), abs(mm["valid"] - pr[c["name"]]["M1"]["valid"]))
    for c in man["circuits"][:: max(1, len(man["circuits"]) // 24)]:
        pv = dz[c["name"]].astype(float)
        w = c["n_clbits"]
        mm = circuit_metrics({format(i, f"0{w}b"): float(p) for i, p in enumerate(pv)}, c["n_users"], c["n_pairs"], c["opt_clbit_indices"])
        maxdev = max(maxdev, abs(mm["p_opt_raw"] / float(pv.sum()) - pr[c["name"]]["M1"]["p_opt_raw"]))
    rep["pred_vs_evaluator_max_dev"] = maxdev
    assert maxdev < 1e-6, maxdev

    def all_jobs(q, rng, full=None):
        return {j: synth(man, j, q, rng, full, tags[j]) for j in jobs}

    def ev(cjs):
        return evaluate(cjs, man, pred, h, labels)

    def ev2(cjs, sub_ids):
        return evaluate(cjs, man, pred, h, labels, sub_ids)

    def scaled(q, model, f):
        q = dict(q)
        for nm in q:
            if cm[nm].get("model") == model and cm[nm].get("role") == "km":
                q[nm] *= f
        return q
    # 0) the reading table, deterministic
    neg, pos, ns = _T(-0.3, 0.05), _T(0.3, 0.05), _T(0.0, 0.05)
    table = {"K+F rej(<0), J not": (reading(neg, neg, neg, ns)[0], R_PRES), "J rej(<0), F rej(>0), K not": (reading(neg, ns, pos, neg)[0], R_BOUND),
             "K<0, J<0 rej, F not": (reading(neg, neg, ns, neg)[0], R_MID), "all three": (reading(neg, neg, neg, neg)[0], R_NONE_FIT),
             "S1 not sig": (reading(ns, neg, neg, neg)[0], R_NOREP), "S1 > 0": (reading(pos, neg, neg, neg)[0], R_S1POS)}
    for k, (got, want) in table.items():
        assert got == want, (k, got, want)
    und = reading(neg, ns, ns, ns)
    assert und[0].startswith("eldöntetlen") and len(und[1]) == 3, und
    assert R_DPOS in reading(neg, ns, ns, pos)[2]
    rep["reading_table"] = {k: v[0] for k, v in table.items()}
    # 1) 6 complete jobs, hardware = the frozen M1 distribution (shot noise only)
    r = ev(all_jobs(None, np.random.default_rng(zlib.crc32(b"tm4-synth")), dz))
    assert r["branch"] == BR_VERDICT and r["used_jobs"] == jobs
    for k, x in r["primary"].items():
        assert abs(x["est"]) <= 4 * x["se"], (k, x["est"], x["se"])
    rep["six_jobs_from_predictions"] = dict(verdict=r["verdict"], reading=r["reading"]["label"], tests={k: dict(est=x["est"], se=x["se"], p=x["p"]) for k, x in r["primary"].items()})
    text = summary_lines(r)
    assert len(text) > 5
    # 2) null (hardware = M1 exactly, binomial): false-rejection rate of the primary test
    nrep, nrej, dev_rej = 40, 0, 0
    for sd in range(nrep):
        rg = np.random.default_rng(zlib.crc32(f"tm4-null-{sd}".encode()))
        rr = ev(all_jobs(base, rg))
        nrej += int(rr["primary"]["Z_T25"]["rejected"])
        dev_rej += int(rr["primary"]["Z_T44"]["rejected"])
    rep["null_M1"] = dict(n=nrep, false_rejections_Z_T25=nrej, false_rejections_Z_T44=dev_rej, nominal=0.05)
    assert nrej <= 6 and dev_rej <= 6, (nrej, dev_rej)
    # 3) injected effects: KM factor 0.5 on both models -> S1 significantly < 0 and the reading branch runs
    q = scaled(scaled(base, T25, 0.5), T44, 0.5)
    r3 = ev(all_jobs(q, np.random.default_rng(3)))
    assert r3["primary"]["Z_T44"]["rejected"] and r3["primary"]["Z_T44"]["est"] < 0 and "phi" in r3
    assert r3["primary"]["Z_T25"]["rejected"] and r3["verdict"] == V_NEG, r3["verdict"]
    assert not r3["primary"]["D"]["rejected"] or r3["reading"]["label"]
    rep["injected_both_0.5"] = dict(verdict=r3["verdict"], reading=r3["reading"]["label"], phi=r3["phi"]["est"], phi_ci=r3["phi"]["ci95"])
    q = scaled(base, T44, 0.5)
    r3b = ev(all_jobs(q, np.random.default_rng(4)))
    assert r3b["primary"]["Z_T44"]["rejected"] and r3b["reading"]["label"] and r3b["verdict"] in (V_NONE, V_NEG, V_POS)
    rep["injected_T44_only_0.5"] = dict(verdict=r3b["verdict"], reading=r3b["reading"]["label"])
    r3c = ev(all_jobs(scaled(base, T25, 1.6), np.random.default_rng(5)))
    assert r3c["verdict"] == V_POS, r3c["verdict"]
    # 4) incompleteness: 6 / 5 / 2 / 1 / 0 complete jobs and corrupted jobs
    ok = all_jobs(base, np.random.default_rng(7))
    last = jobs[-1]
    bshort = copy.deepcopy(ok[last])
    k = next(i for i, p in enumerate(bshort["pubs"]) if p["role"] == "arm")
    key = max(bshort["pubs"][k]["counts"], key=bshort["pubs"][k]["counts"].get)
    bshort["pubs"][k]["counts"][key] -= 16
    r5 = ev({**ok, last: bshort})
    assert r5["used_jobs"] == jobs[:-1] and last in r5["excluded_jobs"] and r5["branch"] == BR_VERDICT
    r2 = ev({jobs[0]: ok[jobs[0]], jobs[1]: ok[jobs[1]], jobs[2]: bshort})
    assert r2["branch"] == BR_VERDICT and r2["used_jobs"] == jobs[:2] and set(r2["excluded_jobs"]) == set(jobs[2:])
    r1 = ev({jobs[0]: ok[jobs[0]]})
    assert r1["branch"] == V_ONE and r1["verdict"] is None and r1["job"] == jobs[0] and "ci95" in r1["primary"]["Z_T25"] and "reading" not in r1
    r1b = ev({jobs[1]: ok[jobs[1]], jobs[0]: bshort})
    assert r1b["branch"] == V_ONE and r1b["job"] == jobs[1]
    r0 = ev({})
    assert r0["verdict"] == V_NODATA
    assert ev({jobs[0]: bshort})["verdict"] == V_NODATA
    assert len(summary_lines(r1)) > 3 and len(summary_lines(r0)) >= 2
    rep["branches"] = dict(six=r["branch"], five=dict(used=r5["used_jobs"], verdict=r5["verdict"]), two=dict(used=r2["used_jobs"], verdict=r2["verdict"]),
                           one=dict(branch=r1["branch"], Z_T25=r1["primary"]["Z_T25"]["est"]), none=r0["verdict"])
    stops = {}

    def bad(tag, mutate, key):
        b = copy.deepcopy(ok[last])
        mutate(b)
        rr = ev({**ok, last: b})
        assert not rr["job_status"][last]["complete"] and rr["used_jobs"] == jobs[:-1], tag
        assert any(key in x for x in rr["job_status"][last]["reasons"]), (tag, rr["job_status"][last]["reasons"])
        assert ev({last: b})["verdict"] == V_NODATA, tag
        stops[tag] = rr["job_status"][last]["reasons"][0][:140]
    bad("wrong job tag (hash)", lambda b: b.update(job_tags=[man["tag"], f"{man['tag']}_{last}", "psha_a_" + "0" * 32, "psha_b_" + "0" * 32]), "job tags")
    bad("swapped job letters", lambda b: b.update(job_tags=tags[jobs[0]]), "job tags")
    bad("missing pub", lambda b: b.update(pubs=b["pubs"][:-1]), "pubs instead of")
    bad("duplicate pub", lambda b: b["pubs"].append(copy.deepcopy(b["pubs"][5])), "duplicate pub")
    bad("unknown pub", lambda b: b["pubs"][7].update(circuit="unknown_pub"), "unknown pub")
    bad("non-empty problems", lambda b: b.update(problems=["x"]), "fetch problems")
    bad("missing problems key", lambda b: b.pop("problems"), "'problems'")
    bad("wrong backend", lambda b: b.update(backend="ibm_other"), "backend")
    sid = {last: "synthetic"}
    assert ev2(ok, sid)["used_jobs"] == jobs
    rj = ev2(ok, {last: "OTHER_JOB_ID"})
    assert last in rj["excluded_jobs"] and any("job_id" in x for x in rj["job_status"][last]["reasons"])
    stops["job_id differs from the submission record"] = rj["job_status"][last]["reasons"][0][:140]
    for bl in ("CZ-ben nem illesztett", "időben nem illesztett"):
        assert bl in ALLOWED_LABELS
    rep["refusals"] = stops
    with open(os.path.join(d, "selftest_tm4.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, indent=1, ensure_ascii=False, default=float)
    print(json.dumps(rep, ensure_ascii=False, indent=1, default=float)[:3500])
    print("SELFTEST tm4 OK")


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", action="append", default=[], metavar="J=PATH")
    ap.add_argument("--out", default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--dir", default=HERE)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--pred", default=None)
    a = ap.parse_args()
    if a.selftest:
        run_selftest(a.dir)
        return
    a.manifest = a.manifest or os.path.join(HERE, MANIFEST)
    a.pred = a.pred or os.path.join(HERE, PRED_JSON)
    h, man, pred = _load(a)
    print(f"hash check OK: predictions_tm4 {h[:16]}...")
    cjs = {}
    for item in a.counts:
        j, _, p = item.partition("=")
        if j not in man["jobs"] or not p:
            ap.error(f"--counts expects J=PATH with J in {list(man['jobs'])}, got {item!r}")
        if j in cjs:
            ap.error(f"job {j} given twice")
        with open(p, encoding="utf-8") as f:
            cjs[j] = json.load(f)
    import glob
    sub_ids = {}
    for sp in sorted(glob.glob(os.path.join(HERE, "runs", "submit_*", "submission.json"))):
        try:
            with open(sp, encoding="utf-8") as f:
                rec = json.load(f)
        except Exception:
            raise SystemExit(f"cannot read the submission record {sp}; refusing to evaluate (a complete job could be dropped silently).")
        if rec.get("job_id"):
            if sub_ids.get(rec.get("job"), rec["job_id"]) != rec["job_id"]:
                raise SystemExit(f"job {rec.get('job')} has several submission records with different job_ids; refusing.")
            sub_ids[rec.get("job")] = rec["job_id"]
        if rec.get("job_id") and rec.get("job") not in cjs:
            raise SystemExit(f"job {rec.get('job')} has a submission record with job_id {rec['job_id']} ({sp}) but no --counts {rec.get('job')}=PATH was given; "
                             f"refusing to drop it silently.")
    res = evaluate(cjs, man, pred, h, arms_labels(HERE), sub_ids)
    res["osszefoglalo"] = summary_lines(res)
    out = a.out or os.path.join(HERE, "eredmeny_tm4.json")
    with open(out, "w", encoding="utf-8") as f:                  # saved BEFORE printing
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print("saved:", out)
    for ln in res["osszefoglalo"]:
        print(ln)


if __name__ == "__main__":
    main()
