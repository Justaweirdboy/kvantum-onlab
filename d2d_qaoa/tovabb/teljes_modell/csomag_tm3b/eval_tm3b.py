#!/usr/bin/env python
"""eval_tm3b.py: pre-registered evaluator of tm3b (terv_tm3b.md): single model L6 (12 binary qubits), cost-matched KM (c r5) and penalty (d 0.75gmax r8)
arms plus the shallow KM arm (c r3). Primary: is the KM's machine loss relative to M1 larger than the penalty arm's, at equal CZ count?
Raw counts only. Jobs / arms / alpha come from tm3b_config.json / the manifest.

Inputs: counts files as written by run_ibm_tm3b.py --fetch (counts_tm3b.json), circuits_manifest_tm3b.json, predictions_tm3b.json.
  python eval_tm3b.py --counts A=COUNTS_A.json --counts B=... --counts C=... [--out eredmeny_tm3b.json]   (a missing job = not complete)
  python eval_tm3b.py --selftest [--dir D]                                                              (writes selftest_tm3b.json into D)

Hard stop (SystemExit): predictions / manifest / config / own-file hash mismatch; a job with a local submission record (job_id) not given via --counts.
A job is COMPLETE only if: 'problems' key present and empty; tags == [d2d_tm3b, d2d_tm3b_J, psha_a_<first32>, psha_b_<last32>]; backend ibm_kingston;
exactly the manifest's pubs (no duplicate / unknown / missing); exact shots. Otherwise reported as not complete (reasons) and excluded.
Z_i = P_km,i / Mbar_km - P_pen,i / Mbar_pen (raw hw P(opt)); Mbar_a = mean frozen M1 p_opt_raw of arm a over the instances of the COMPLETE jobs.
Zbar = mean_j Zbar_j, SE^2 = (1/J_c^2) sum_j s2_j/n_j, Welch-Satterthwaite df over J_c components, two-sided t, alpha.
  J_c >= 2: verdict (V_NEG: Zbar < 0 rejected; V_POS: Zbar > 0 rejected; else nincs kimutatható különbség); J_c == 1: descriptive, labels suppressed;
  J_c == 0: nincs adat.
Secondary ("másodlagos próba"): V_b = P_sh/Mbar_sh - P_pen/Mbar_pen, W_b = P_sh/Mbar_sh - P_km/Mbar_km (job-blocked). Decoder: L6, pair k = clbits (2k, 2k+1), k<6;
anchor (8 qubit) pair k = (2k, 2k+1), k<4; '11' invalid.
"""
import argparse
import hashlib
import json
import math
import os
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
CONFIG = "tm3b_config.json"
TERV_MD, TERV_SHA = "terv_tm3b.md", "terv_tm3b.sha256"
CFG_LINE_PREFIX = "tm3b_config.json SHA-256: "
ALPHA = 0.05
V_NEG = "azonos CZ-számnál a KM M1-hez viszonyított gépi vesztesége nagyobb, mint a büntetőtagosé (felhasználók nélkül)"     # Zbar < 0, elutasitva
V_POS = "azonos CZ-számnál a KM M1-hez viszonyított gépi vesztesége kisebb, mint a büntetőtagosé (felhasználók nélkül)"     # Zbar > 0, elutasitva
V_NONE = "nincs kimutatható különbség"
V_NODATA = "nincs adat"
V_ONE = "egy job, leíró, nincs ítélet"
BR_VERDICT = "ítélet"
ANCHOR = "c8_r3__i1013"
NOT_SIG = ("A Z̄ becslése X;  a blokkolt Welch-féle t-próba szerint nem szignifikáns (p = P). Ez nem jelenti, hogy nincs különbség: "
           "ekvivalenciát ez a próba nem vizsgál.")
KM_ROLES = ("km", "km_shallow")
HOSSZ = [0.88, 0.68]        # named Delta_len prediction "hossz": KM factor log-linear in CZ (0.88 @ 282 -> 0.68 @ 840)
CSALAD = 0.68               # named Delta_len prediction "csalad": flat 0.68 on both KM arms
RATIO_LABEL = "másodlagos próba"


def h_loglin(cz, a, b):
    return math.exp(math.log(a) + (math.log(b) - math.log(a)) * (cz - 282) / (840 - 282))


def make_factor(spec):
    """'none' -> 1; number -> flat; [a, b] -> log-linear in the circuit's CZ count (gate_tm2.h_km)"""
    if spec is None or spec == "none":
        return lambda cz: 1.0
    if isinstance(spec, (int, float)):
        v = float(spec)
        return lambda cz: v
    a, b = spec
    return lambda cz: h_loglin(cz, a, b)


def _sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load_config(here=HERE):
    with open(os.path.join(here, CONFIG), encoding="utf-8") as f:
        return json.load(f)


def validate_arms(cfg):
    """single model, exactly the three roles km, pen, km_shallow"""
    assert len(cfg["models"]) == 1, cfg["models"]
    for m in cfg["models"]:
        roles = sorted(a["role"] for a in cfg["arms"][m])
        assert roles == ["km", "km_shallow", "pen"], f"arms of {m}: roles {roles} (need km, pen, km_shallow)"
    assert 2 <= len(cfg["jobs"]) <= 8 and len(set(cfg["jobs"])) == len(cfg["jobs"]), cfg["jobs"]


def terv_ok(here=HERE):
    """terv_tm3b.md must match terv_tm3b.sha256, and tm3b_config.json's SHA-256 must equal the hex after the literal line prefix
    'tm3b_config.json SHA-256: ' in terv_tm3b.md. Returns (terv sha, config sha)."""
    with open(os.path.join(here, TERV_SHA)) as f:
        want = f.read().split()[0].lower()
    got = _sha(os.path.join(here, TERV_MD))
    if got != want:
        raise SystemExit(f"{TERV_MD} ({got}) does not match {TERV_SHA} ({want}); refusing.")
    cfg_sha = _sha(os.path.join(here, CONFIG))
    line = None
    with open(os.path.join(here, TERV_MD), encoding="utf-8") as f:
        for ln in f:
            if ln.startswith(CFG_LINE_PREFIX):
                line = ln
                break
    if line is None:
        raise SystemExit(f"{TERV_MD} has no line starting with '{CFG_LINE_PREFIX}'; refusing.")
    rest = line[len(CFG_LINE_PREFIX):].strip().strip("`*").split()
    hv = rest[0].strip("`*").lower() if rest else ""
    if hv != cfg_sha:
        raise SystemExit(f"{CONFIG} SHA-256 ({cfg_sha}) differs from the one in {TERV_MD} ({hv}); refusing.")
    return got, cfg_sha


def job_tags_for(h, j, tag):
    return [tag, f"{tag}_{j}", "psha_a_" + h[:32], "psha_b_" + h[32:]]


def fmt(v, unit=" pont"):
    return f"{100 * v:.2f}".replace(".", ",") + unit


# ----------------------------------------------------------------------------------------------
# statistics (shared with pkg_tm3b.py --gate)
# ----------------------------------------------------------------------------------------------
def welch(comps):
    """comps: [(variance of the (weighted) mean c_k, dof_k)] -> (se, df)"""
    se2 = sum(c for c, _ in comps)
    den = sum(c * c / d for c, d in comps if c > 0)
    return math.sqrt(se2), (se2 * se2 / den if den > 0 else float("inf"))


def _tests(est, se, df, alpha):
    from scipy.stats import t as tdist
    t = est / se if se > 0 else (math.inf if est > 0 else (-math.inf if est < 0 else 0.0))
    p = float(2 * tdist.sf(abs(t), df)) if math.isfinite(t) else (0.0 if est != 0 else 1.0)
    tc = float(tdist.ppf(1 - alpha / 2, df))
    return dict(est=est, se=se, df=df, t=t, p=p, ci95=[est - tc * se, est + tc * se], rejected=bool(p <= alpha))


def blocked(pos, neg=(), alpha=ALPHA):
    """Blocked contrast over jobs. pos / neg: lists of TERMS; a term is a list over the (complete) jobs of (n, mean, var), var = per-observation
    variance of that group's Delta_i. est = (1/J) sum_j (sum_pos mean - sum_neg mean); SE^2 = (1/J^2) sum_terms sum_j var/n; Welch df (dof n-1)."""
    J = len(pos[0])
    est = (sum(g[1] for term in pos for g in term) - sum(g[1] for term in neg for g in term)) / J
    comps = [(g[2] / (g[0] * J * J), g[0] - 1) for term in list(pos) + list(neg) for g in term]
    se, df = welch(comps)
    return _tests(est, se, df, alpha)


def power_at(est, se, df, alpha=ALPHA):
    """two-sided power of the t test at true effect est (noncentral t); NaN from scipy at huge ncp means power ~ 1"""
    from scipy import stats
    if not se > 0:
        return 1.0 if est != 0 else alpha
    tc = stats.t.ppf(1 - alpha / 2, df)
    v = float(stats.nct.sf(tc, df, est / se) + stats.nct.cdf(-tc, df, est / se))
    return 1.0 if math.isnan(v) else v


def with_power(t, alpha=ALPHA):
    return dict(est=t["est"], se=t["se"], df=t["df"], power=power_at(t["est"], t["se"], t["df"], alpha))


def cochran_q(ests, ses):
    """descriptive heterogeneity of per-job effects: Q = sum w (x - xbar_w)^2, w = 1/se^2, df = J-1, chi2 p"""
    from scipy.stats import chi2
    J = len(ests)
    if J < 2 or any(not s > 0 for s in ses):
        return dict(Q=None, df=J - 1, p=None)
    w = [1 / (s * s) for s in ses]
    xb = sum(wi * x for wi, x in zip(w, ests)) / sum(w)
    q = sum(wi * (x - xb) ** 2 for wi, x in zip(w, ests))
    return dict(Q=q, df=J - 1, p=float(chi2.sf(q, J - 1)))


def group_stats(d):
    """d: list of Delta_i -> (n, mean, var ddof 1)"""
    n = len(d)
    mu = sum(d) / n
    var = sum((v - mu) ** 2 for v in d) / (n - 1)
    return n, mu, var


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy) if sx > 0 and sy > 0 else float("nan")


def boot_ratio(hw, pr, reps=2000, seed=12345):
    """percentile 95% bootstrap CI of mean(hw)/mean(pred), resampling instances (numpy default_rng(12345), 2000 resamples)"""
    import numpy as np
    hw, pr = np.asarray(hw, float), np.asarray(pr, float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(hw), (reps, len(hw)))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = hw[idx].mean(1) / pr[idx].mean(1)
    lo, hi = np.percentile(r[np.isfinite(r)], [2.5, 97.5])
    return [float(lo), float(hi)]


def sig_label(t):
    if not t["rejected"]:
        return "nem kimutatható"
    return "szignifikánsan < 0" if t["est"] < 0 else "szignifikánsan > 0"


# ----------------------------------------------------------------------------------------------
# decoding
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
    """same metrics from a probability vector (numpy); used by the selftest"""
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
    shaf = os.path.join(d, "predictions_tm3b.sha256")
    with open(shaf) as f:
        want = f.read().split()[0].lower()
    got = _sha(pred_path)
    if got != want:
        raise SystemExit(f"predictions_tm3b.json SHA-256 ({got}) does not match predictions_tm3b.sha256 ({want}); not evaluating.")
    with open(pred_path, encoding="utf-8") as f:
        rec = json.load(f)["hashes"]
    if _sha(man_path) != rec.get("circuits_manifest_tm3b.json"):
        raise SystemExit("the manifest SHA-256 does not match the one recorded in predictions_tm3b.json; not evaluating.")
    if check_self and _sha(os.path.abspath(__file__)) != rec.get("eval_tm3b.py"):
        raise SystemExit("eval_tm3b.py's own SHA-256 does not match the one recorded in predictions_tm3b.json; not evaluating.")
    cp = os.path.join(d, CONFIG)
    if not os.path.isfile(cp) or _sha(cp) != rec.get(CONFIG):
        raise SystemExit("tm3b_config.json SHA-256 does not match the one recorded in predictions_tm3b.json; not evaluating.")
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


# ----------------------------------------------------------------------------------------------
# per job
# ----------------------------------------------------------------------------------------------
def check_job(cj, man, j, h):
    """-> (reasons, by): reasons empty <=> the job is complete; by = circuit -> counts"""
    if cj is None:
        return ["nincs counts fájl ehhez a joghoz"], None
    reasons = []
    if "problems" not in cj:
        reasons.append("missing 'problems' key")
    elif cj["problems"]:
        reasons.append(f"fetch problems: {cj['problems']}")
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


def job_rows(man, j, per, idx=None):
    """{model: [dict(seed, km, pen, sh|None)]} ordered by the manifest's seed order of the job (raw P(opt))"""
    idx = idx or circuit_index(man)
    out = {}
    for m in man["models"]:
        rows = []
        for s in man["jobs"][j]["instances"][m]:
            r = dict(seed=s, km=per[idx[(m, "km", s)]]["p_opt_raw"], pen=per[idx[(m, "pen", s)]]["p_opt_raw"], sh=None)
            if (m, "km_shallow", s) in idx:
                r["sh"] = per[idx[(m, "km_shallow", s)]]["p_opt_raw"]
            rows.append(r)
        out[m] = rows
    return out


def gstat(rows, a="km", b="pen"):
    return group_stats([r[a] - r[b] for r in rows])


K = {"km": "km", "pen": "pen", "km_shallow": "sh"}


def ratio_desc(roles, rows, done, Mbar, reps=2000, seed=12345):
    """R_a = (mean hw P(opt) over the complete jobs) / Mbar_a; rho = R_km/R_pen; R_sh/R_km; R_sh/R_pen; job-stratified percentile bootstrap 95% CI
    (instances resampled within each job, numpy default_rng(12345), 2000 resamples)"""
    import numpy as np
    rng = np.random.default_rng(seed)
    S = {a: np.zeros(reps) for a in roles}
    Pt = {a: 0.0 for a in roles}
    N = 0
    for j in done:
        rr = rows[j]
        n = len(rr)
        idx = rng.integers(0, n, (reps, n))
        for a in roles:
            v = np.array([r[K[a]] for r in rr], float)
            S[a] += v[idx].sum(1)
            Pt[a] += v.sum()
        N += n

    def q(get):
        R = {a: get(a) / Mbar[a] for a in roles}
        out = {f"R|{a}": R[a] for a in roles}
        out["rho_km_over_pen"] = R["km"] / R["pen"]
        out["R_sh_over_R_km"] = R["km_shallow"] / R["km"]
        out["R_sh_over_R_pen"] = R["km_shallow"] / R["pen"]
        return out
    pt, bt = q(lambda a: Pt[a] / N), q(lambda a: S[a] / N)
    return {k: dict(est=float(pt[k]), ci95=[float(x) for x in np.percentile(bt[k], [2.5, 97.5])]) for k in pt}


def evaluate(cjs, man, pred, h):
    """cjs: {job letter: counts_json or None}"""
    alpha = float(pred["decision_rules"]["alpha"])
    jobs = list(man["jobs"])
    m = man["models"][0]
    status, per_job, by_job = {}, {}, {}
    cm = {c["name"]: c for c in man["circuits"]}
    idx = circuit_index(man)
    for j in jobs:
        reasons, by = check_job(cjs.get(j), man, j, h)
        status[j] = dict(complete=not reasons, reasons=reasons)
        if not reasons:
            by_job[j] = by
            per_job[j] = {nm: circuit_metrics(by[nm], cm[nm]["n_users"], cm[nm]["n_pairs"], cm[nm]["opt_clbit_indices"]) for nm in by if nm in cm}
    done = [j for j in jobs if status[j]["complete"]]
    res = dict(job_status=status, used_jobs=done, excluded_jobs={j: status[j]["reasons"] for j in jobs if j not in done})
    if not done:
        res.update(verdict=V_NODATA, branch=V_NODATA, reason="; ".join(f"{j}: " + " | ".join(status[j]["reasons"]) for j in jobs))
        return res
    rows = {j: job_rows(man, j, per_job[j], idx)[m] for j in done}
    roles = [a["role"] for a in man["arms"][m]]
    pc = pred["per_circuit"]
    nn = sum(len(man["jobs"][j]["instances"][m]) for j in done)
    Mbar = {a: sum(pc[idx[(m, a, s)]]["M1"]["p_opt_raw"] for j in done for s in man["jobs"][j]["instances"][m]) / nn for a in roles}

    def zg(a, b):
        return [group_stats([r[K[a]] / Mbar[a] - r[K[b]] / Mbar[b] for r in rows[j]]) for j in done]

    def dg(a, b):
        return [group_stats([r[K[a]] - r[K[b]] for r in rows[j]]) for j in done]

    def lab(x):
        return sig_label(x) if len(done) >= 2 else "leíró (egy teljes job, címke nélkül)"
    zkp = zg("km", "pen")
    Z = blocked([zkp], (), alpha)
    Zj = {j: blocked([[zkp[i]]], (), alpha) for i, j in enumerate(done)}
    ratio = {"V_b": blocked([zg("km_shallow", "pen")], (), alpha), "W_b": blocked([zg("km_shallow", "km")], (), alpha)}
    for x in ratio.values():
        x.update(label=lab(x), kind=RATIO_LABEL)
    raw = {"Delta_km_minus_pen": blocked([dg("km", "pen")], (), alpha), "Delta_sh_minus_pen": blocked([dg("km_shallow", "pen")], (), alpha),
           "Delta_sh_minus_km": blocked([dg("km_shallow", "km")], (), alpha)}
    for x in raw.values():
        x["label"] = lab(x)
    desc = dict(arms={}, spam={}, anchor={}, Mbar=Mbar)
    for a in man["arms"][m]:
        nms = [c["name"] for c in man["circuits"] if c.get("model") == m and c.get("role") == a["role"] and c["job"] in done]
        vals = [per_job[cm[nm]["job"]][nm] for nm in nms]
        hw = [v["p_opt_raw"] for v in vals]
        pr = [pc[nm]["M1"]["p_opt_raw"] for nm in nms]
        mr, pm = sum(hw) / len(hw), sum(pr) / len(pr)
        desc["arms"][a["role"]] = dict(arm=a["name_prefix"], n=len(nms), mean_raw=mr, mean_valid=sum(v["valid"] for v in vals) / len(vals),
                                       mean_post=sum(v["p_opt_post"] for v in vals) / len(vals), pred_mean_raw=pm, hw_over_m1=mr / pm if pm > 0 else None,
                                       corr_with_pred=pearson(hw, pr))
    desc["ratios"] = dict(values=ratio_desc(roles, rows, done, Mbar), bootstrap="job-stratified percentile 95%, default_rng(12345), 2000")
    for j in done:
        a = per_job[j][ANCHOR]
        desc["anchor"][j] = dict(raw=a["p_opt_raw"], valid=a["valid"], pred_raw=pc.get(ANCHOR, {}).get("M1", {}).get("p_opt_raw"))
        desc["spam"][j] = spam_report(by_job[j], man)
    pz = (pred.get("summary", {}).get("blocked", {}) or {}).get("Z", {})
    desc["Z_vs_prediction"] = dict(measured=Z["est"], predicted=0.0, z_vs_pred=(Z["est"] / Z["se"]) if Z["se"] > 0 else None, predicted_se_all_jobs=pz.get("se"),
                                   note="M1 predicts Zbar = 0 by construction (Mbar over the complete jobs)")
    sec = dict(ratio_tests=ratio, raw_delta=raw, Z_j=Zj, heterogeneity=cochran_q([Zj[j]["est"] for j in done], [Zj[j]["se"] for j in done]))
    res.update(secondary=sec, descriptive=desc, groups={j: dict(n=zkp[i][0], mean=zkp[i][1], var=zkp[i][2]) for i, j in enumerate(done)},
               per_circuit={j: per_job[j] for j in done})
    if len(done) >= 2:
        verdict = V_NEG if Z["rejected"] and Z["est"] < 0 else (V_POS if Z["rejected"] and Z["est"] > 0 else V_NONE)
        Z["verdict"] = verdict
        if verdict == V_NONE:
            Z["szoveg"] = NOT_SIG.replace("X;", f"{Z['est']:+.3f};").replace("P)", f"{Z['p']:.3f})".replace(".", ","))
        res.update(verdict=verdict, branch=BR_VERDICT, test=Z)
    else:
        j = done[0]
        res.update(verdict=None, branch=V_ONE, job=j, label=V_ONE, Z_j=Zj[j])
    return res


def _load(a):
    h = check_hashes(a.manifest, a.pred, check_self=True)
    with open(a.manifest, encoding="utf-8") as f:
        man = json.load(f)
    with open(a.pred, encoding="utf-8") as f:
        pred = json.load(f)
    return h, man, pred


# ----------------------------------------------------------------------------------------------
# selftest
# ----------------------------------------------------------------------------------------------
def synth(man, j, qmap, rng, full_dists=None, tags=None, backend=None):
    """synthetic counts file of job j. qmap: {circuit: P(opt)} (two-key binomial: opt key / zero key) or full_dists (multinomial from predictions)"""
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


def run_selftest(d=HERE):
    import copy
    import shutil
    import numpy as np
    mp, pj = os.path.join(d, "circuits_manifest_tm3b.json"), os.path.join(d, "predictions_tm3b.json")
    with open(mp, encoding="utf-8") as f:
        man = json.load(f)
    with open(pj, encoding="utf-8") as f:
        pred = json.load(f)
    h = check_hashes(mp, pj)
    jobs = list(man["jobs"])
    J = len(jobs)
    m = man["models"][0]
    tags = {j: job_tags_for(h, j, man["tag"]) for j in jobs}
    pr = pred["per_circuit"]
    dz = np.load(os.path.join(d, "distributions_tm3b.npz"))
    base = {c["name"]: pr[c["name"]]["M1"]["p_opt_raw"] for c in man["circuits"]}
    cm = {c["name"]: c for c in man["circuits"]}
    rep = {"prediction_hash": h, "shots": man["shots_per_arm_instance"], "jobs": jobs}
    # 0) the evaluator's P(opt)/valid on the prediction distributions equals the prediction
    maxdev = 0.0
    for c in man["circuits"]:
        mm = metrics_from_vector(dz[c["name"]].astype(float), c["n_users"], c["n_pairs"], c["opt_clbit_indices"])
        maxdev = max(maxdev, abs(mm["p_opt_raw"] - pr[c["name"]]["M1"]["p_opt_raw"]), abs(mm["valid"] - pr[c["name"]]["M1"]["valid"]))
    for c in man["circuits"][:: max(1, len(man["circuits"]) // 24)]:           # also through the count-dict decoder (float 'counts')
        pv = dz[c["name"]].astype(float)
        w = c["n_clbits"]
        mm = circuit_metrics({format(i, f"0{w}b"): float(p) for i, p in enumerate(pv)}, c["n_users"], c["n_pairs"], c["opt_clbit_indices"])
        maxdev = max(maxdev, abs(mm["p_opt_raw"] / float(pv.sum()) - pr[c["name"]]["M1"]["p_opt_raw"]))
    rep["pred_vs_evaluator_max_dev"] = maxdev
    assert maxdev < 1e-6, maxdev
    null = dict(base)                      # M1 itself: true Zbar = 0 (Mbar = mean of the same M1 values)

    def scaled(q, f):
        q = dict(q)
        for nm in q:
            if cm[nm].get("role") == "km":
                q[nm] *= f
        return q

    def all_jobs(q, rng, full=None):
        return {j: synth(man, j, q, rng, full, tags[j]) for j in jobs}

    def ev(cjs):
        return evaluate(cjs, man, pred, h)
    # 1) from the predicted distributions: Z ~ 0, no rejection
    r = ev(all_jobs(None, np.random.default_rng(zlib.crc32(b"tm3b-synth")), dz))
    assert r["branch"] == BR_VERDICT and r["used_jobs"] == jobs
    t = r["test"]
    rep["from_predictions"] = dict(verdict=r["verdict"], Z=t["est"], se=t["se"], p=t["p"], z_vs_pred=r["descriptive"]["Z_vs_prediction"]["z_vs_pred"])
    assert abs(t["est"]) <= 3 * t["se"] and r["verdict"] == V_NONE, (t["est"], t["se"], r["verdict"])
    rt = r["secondary"]["ratio_tests"]
    rep["ratio_tests_from_predictions"] = {k: dict(est=x["est"], se=x["se"], est_over_se=x["est"] / x["se"], p=x["p"]) for k, x in rt.items()}
    for k, x in rt.items():
        assert abs(x["est"]) <= 3 * x["se"], (k, x["est"], x["se"])
    se_pred = pred["summary"]["blocked"]["Z"]["se"]
    X = max(3.0 * se_pred, 4.0 * t["se"])
    assert X < 1, X
    rep["injected_X"] = dict(X=X, over_predicted_se=X / se_pred, over_synthetic_se=X / t["se"],
                             note="max(3 x predicted SE, 4 x the SE of the synthetic data, which has no sigma_extra); km P(opt) scaled by 1 -/+ X")

    def scen(label, reps, f=None):
        out = []
        for sd in range(reps):
            rg = np.random.default_rng(zlib.crc32(f"tm3b-{label}-{sd}".encode()))
            rr = ev(all_jobs(scaled(null, f) if f is not None else dict(null), rg))
            out.append((rr["verdict"], rr["test"]["est"], rr["test"]["p"]))
        return out
    for label, f, want in (("km_scaled_down", 1 - X, V_NEG), ("km_scaled_up", 1 + X, V_POS)):
        o = scen(label, 10, f)
        k = sum(v == want for v, _, _ in o)
        rep[label] = dict(want=want, n_ok=k, n=len(o), verdicts=[v for v, _, _ in o], Z=[z for _, z, _ in o])
        assert k >= 9, (label, k)
    o = scen("null", 40)
    nfp = sum(v != V_NONE for v, _, _ in o)
    rep["null"] = dict(n_seeds=len(o), false_rejections=nfp, rate=nfp / len(o), nominal=float(pred["decision_rules"]["alpha"]), Z_mean=sum(z for _, z, _ in o) / len(o))
    assert nfp <= 3, nfp
    # 2) incompleteness
    ok = all_jobs(null, np.random.default_rng(7))
    last = jobs[-1]
    bshort = copy.deepcopy(ok[last])
    k = next(i for i, p in enumerate(bshort["pubs"]) if p["role"] == "arm")
    key = max(bshort["pubs"][k]["counts"], key=bshort["pubs"][k]["counts"].get)
    bshort["pubs"][k]["counts"][key] -= 16
    rest = J - 1
    r2 = ev({**ok, last: bshort})
    assert r2["used_jobs"] == jobs[:-1] and last in r2["excluded_jobs"] and not r2["job_status"][last]["complete"]
    assert (r2["branch"] == BR_VERDICT) if rest >= 2 else (r2["branch"] == V_ONE and r2["verdict"] is None)
    if J >= 3:                                                  # exactly two complete jobs, the rest corrupted / missing
        r2j = ev({jobs[0]: ok[jobs[0]], jobs[1]: ok[jobs[1]], jobs[2]: bshort})
        assert r2j["branch"] == BR_VERDICT and r2j["used_jobs"] == jobs[:2] and set(r2j["excluded_jobs"]) == set(jobs[2:]), r2j["used_jobs"]
        assert r2j["verdict"] in (V_NEG, V_POS, V_NONE)
        rep["two_complete_jobs"] = dict(used=r2j["used_jobs"], excluded=list(r2j["excluded_jobs"]), verdict=r2j["verdict"], Z=r2j["test"]["est"], se=r2j["test"]["se"])
    r1 = ev({jobs[0]: ok[jobs[0]]})
    assert r1["branch"] == V_ONE and r1["verdict"] is None and r1["job"] == jobs[0] and "ci95" in r1["Z_j"]
    r1b = ev({jobs[1]: ok[jobs[1]], jobs[0]: bshort})
    assert r1b["branch"] == V_ONE and r1b["job"] == jobs[1]
    r3 = ev({})
    assert r3["verdict"] == V_NODATA
    r3b = ev({jobs[0]: bshort})
    assert r3b["verdict"] == V_NODATA
    rep["incomplete"] = dict(last_job_one_pub_16_short=dict(branch=r2["branch"], used=r2["used_jobs"], excluded=r2["excluded_jobs"],
                                                            verdict=r2["verdict"]),
                             single_job=dict(branch=r1["branch"], Z_j=r1["Z_j"]["est"], ci95=r1["Z_j"]["ci95"]), none=r3["verdict"],
                             one_bad_no_other=r3b["verdict"])
    # 3) refusals: a bad job is excluded; with a good rest the verdict uses the rest; alone -> nincs adat
    stops = {}

    def bad(tag, mutate, key):
        b = copy.deepcopy(ok[last])
        mutate(b)
        rr = ev({**ok, last: b})
        assert not rr["job_status"][last]["complete"] and rr["used_jobs"] == jobs[:-1], tag
        assert (rr["branch"] == BR_VERDICT) if rest >= 2 else (rr["branch"] == V_ONE and rr["verdict"] is None), tag
        assert any(key in x for x in rr["job_status"][last]["reasons"]), (tag, rr["job_status"][last]["reasons"])
        assert ev({last: b})["verdict"] == V_NODATA, tag
        stops[tag] = rr["job_status"][last]["reasons"][0][:140]
    tg0 = tags[jobs[0]]
    bad("wrong job tag (wrong predictions hash)", lambda b: b.update(job_tags=[man["tag"], f"{man['tag']}_{last}", "psha_a_" + "0" * 32, "psha_b_" + "0" * 32]), "job tags")
    bad("wrong job tag (tag name)", lambda b: b.update(job_tags=["d2d_other"] + tags[last][1:]), "job tags")
    bad(f"swapped job letters (job {jobs[0]}'s tags on job {last}'s file)", lambda b: b.update(job_tags=tg0), "job tags")
    bad("missing pub", lambda b: b.update(pubs=b["pubs"][:-1]), "pubs instead of")
    bad("duplicate pub", lambda b: b["pubs"].append(copy.deepcopy(b["pubs"][5])), "duplicate pub")
    bad("unknown pub", lambda b: b["pubs"][7].update(circuit="unknown_pub"), "unknown pub")
    own = {q["circuit"] for q in man["jobs"][last]["pubs"]}
    bad("pub of another job", lambda b: b["pubs"][7].update(
        circuit=next(p["circuit"] for p in man["jobs"][jobs[0]]["pubs"] if p["role"] == "arm" and p["circuit"] not in own)), "unknown pub")
    bad("non-empty problems", lambda b: b.update(problems=["x"]), "fetch problems")
    bad("missing problems key", lambda b: b.pop("problems"), "'problems'")
    bad("wrong backend", lambda b: b.update(backend="ibm_other"), "backend")

    def short16(b):
        kk = next(i for i, p in enumerate(b["pubs"]) if p["role"] == "arm")
        ky = max(b["pubs"][kk]["counts"], key=b["pubs"][kk]["counts"].get)
        b["pubs"][kk]["counts"][ky] -= 16
    bad("wrong shot count", short16, "shot total")
    tmpd = os.path.join(d, "_selftest_tmp")
    os.makedirs(tmpd, exist_ok=True)
    shutil.copyfile(pj, os.path.join(tmpd, "predictions_tm3b.json"))
    with open(os.path.join(tmpd, "predictions_tm3b.sha256"), "w") as f:
        f.write("0" * 64 + "  predictions_tm3b.json\n")
    try:
        check_hashes(mp, os.path.join(tmpd, "predictions_tm3b.json"))
        raise AssertionError("did not refuse: wrong predictions hash")
    except SystemExit as e:
        stops["wrong predictions hash"] = str(e)[:140]
    shutil.rmtree(tmpd)
    rep["refusals"] = stops
    with open(os.path.join(d, "selftest_tm3b.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, indent=1, ensure_ascii=False, default=float)
    print(json.dumps({k: v for k, v in rep.items() if k != "refusals"}, ensure_ascii=False, indent=1, default=float)[:4000])
    print("refusals:", list(stops))
    print("SELFTEST tm3b OK")


def _report(res):
    print("job status:", {j: ("teljes" if v["complete"] else "NEM teljes: " + " | ".join(v["reasons"])[:300]) for j, v in res["job_status"].items()})
    if res["branch"] == V_NODATA:
        print("VERDICT:", V_NODATA, "-", res["reason"])
        return
    print("a kiértékelésben használt jobok:", res["used_jobs"], "| kizárt:", list(res["excluded_jobs"]))
    if res["branch"] == V_ONE:
        t = res["Z_j"]
        print(f"[{V_ONE}] job {res['job']}: Z_j = {t['est']:+.4f}, 95% Welch CI [{t['ci95'][0]:+.4f}; {t['ci95'][1]:+.4f}], t = {t['t']:.3f}, df = {t['df']:.1f}, p = {t['p']:.4g}")
    else:
        t = res["test"]
        print(f"Zbar = mean_j Z_j = {t['est']:+.4f}, SE {t['se']:.4f}, 95% [{t['ci95'][0]:+.4f}; {t['ci95'][1]:+.4f}], t = {t['t']:.3f}, df = {t['df']:.1f}, "
              f"p = {t['p']:.4g} -> {res['verdict']}")
        if "szoveg" in t:
            print("    " + t["szoveg"])
    sec = res["secondary"]
    for k, x in sec["ratio_tests"].items():
        print(f"  [{RATIO_LABEL}] {k}: {x['est']:+.4f} 95% [{x['ci95'][0]:+.4f}; {x['ci95'][1]:+.4f}] p = {x['p']:.4g} ({x['label']})")
    for k, x in sec["raw_delta"].items():
        print(f"  {k}: {fmt(x['est'])} 95% [{fmt(x['ci95'][0])}; {fmt(x['ci95'][1])}] p = {x['p']:.4g} ({x['label']})")
    print("  Z_j:", {j: f"{x['est']:+.4f} [{x['ci95'][0]:+.4f}; {x['ci95'][1]:+.4f}]" for j, x in sec["Z_j"].items()}, "| heterogeneity (Cochran Q):", sec["heterogeneity"])
    print("descriptive:", json.dumps(res["descriptive"], ensure_ascii=False, default=float))


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", action="append", default=[], metavar="J=PATH", help="counts file of job J (repeatable); a missing job = not complete")
    ap.add_argument("--out", default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--dir", default=HERE)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--pred", default=None)
    a = ap.parse_args()
    if a.selftest:
        run_selftest(a.dir)
        return
    a.manifest = a.manifest or os.path.join(HERE, "circuits_manifest_tm3b.json")
    a.pred = a.pred or os.path.join(HERE, "predictions_tm3b.json")
    h, man, pred = _load(a)
    print(f"hash check OK: predictions_tm3b {h[:16]}...")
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
    for sp in sorted(glob.glob(os.path.join(HERE, "runs", "submit_*", "submission.json"))):
        try:
            with open(sp, encoding="utf-8") as f:
                rec = json.load(f)
        except Exception:
            raise SystemExit(f"cannot read the submission record {sp}; refusing to evaluate (a complete job could be dropped silently).")
        if rec.get("job_id") and rec.get("job") not in cjs:
            raise SystemExit(f"job {rec.get('job')} has a submission record with job_id {rec['job_id']} ({sp}) but no --counts {rec.get('job')}=PATH was given; "
                             f"refusing to drop it silently.")
    res = evaluate(cjs, man, pred, h)
    if a.out:                                              # save first: a report-printing error must not lose the result
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=1, ensure_ascii=False, default=float)
        print("saved:", a.out)
    _report(res)


if __name__ == "__main__":
    main()
