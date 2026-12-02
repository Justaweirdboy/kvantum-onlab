#!/usr/bin/env python
"""eval_m3.py: pre-registered evaluator of the m3 machine experiment (terv_m3.md 7-8, terv_m3_kieg.md 4, terv_m3_gep.md), ported from eval_tm4.py.
One model, two arms A / B, one depth r; J jobs. Raw counts only. Jobs, arms, alpha come from m3gep_config.json / the manifest / the frozen predictions.

Inputs: counts files as written by run_ibm_m3.py --fetch (counts_m3.json), circuits_manifest_m3.json, predictions_m3.json.
  python eval_m3.py --counts A=COUNTS_A.json --counts B=COUNTS_B.json ... [--out eredmeny_m3gep.json]   (a missing job = not complete)

Hard stop (SystemExit): predictions hash / manifest hash / config hash / own hash mismatch; a submission record with job_id but no --counts for that job.
A job is COMPLETE only if: 'problems' key present and empty; job tags == [d2d_m3, d2d_m3_J, psha_a_<first32>, psha_b_<last32>]; backend as in the manifest;
exactly the manifest's pubs (no duplicate / unknown / missing); every pub has exactly the manifest's shot count. Else the job is excluded (reasons listed).
Branches (J_c = complete jobs): >= 2 -> verdict on the complete jobs; exactly 1 -> descriptive ("egy job, nincs ítélet"); 0 -> "nincs adat".

Z_i = P_A,i / Mbar_A - P_B,i / Mbar_B (raw P(opt)); Mbar = mean FROZEN M1 raw P(opt) of the arm over ALL run instances (predictions summary.Mbar_M1; cross-checked against
per_circuit; NOT recomputed on the complete jobs - deviation from eval_tm4). Primary: Zbar job-blocked (Zbar = (1/J) sum_j Zbar_j, SE^2 = (1/J^2) sum_j s2_j/n_j, Welch-Satterthwaite df,
two-sided t, alpha 5%). Reading rule (pre-registered) from the Z CI and the -0.10 margin. Secondary (descriptive): raw delta vs the frozen M1 delta, R_A, R_B, rho = R_A/R_B
(job-stratified bootstrap 95%, 10000, seed 12345), valid fractions, user-11 leakage ratio (c3 on T models), anchor, SPAM bitflips, Cochran Q.
Decoders by the manifest's 'decoder': bin3 (user i = clbits (2i, 2i+1), '11' forbidden), o3 (3-bit registers, weight <= 1), bin8 (anchor).
"""
import argparse
import glob
import hashlib
import json
import math
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
CONFIG = "m3gep_config.json"
PRED_JSON, PRED_SHA, MANIFEST = "predictions_m3.json", "predictions_m3.sha256", "circuits_manifest_m3.json"
ALPHA = 0.05
ANCHOR = "c8_r3__i1013"
BOOT_REPS, BOOT_SEED = 10000, 12345
MARGIN = -0.10
SECONDARY = "másodlagos próba"
V_NODATA = "nincs adat"
V_ONE = "egy job, nincs ítélet"
BR_VERDICT = "ítélet"
R_NONE = "nincs kimutatható M1-en felüli KM-többletveszteség (a CI kizárja a −0,10-et)"
R_YES = "van M1-en felüli KM-többletveszteség az m = 3-as áramkörön"
R_UNINF = "nem informatív (a CI a −0,10-et is tartalmazza)"
R_POS = "a KM az M1-hez mérve kevesebbet veszít, mint a büntetőtagos"          # terv_m3_gep.md 2. pont, 4. mondat (review-javítás, fagyasztás előtt)
R_POS_A = "az A kar az M1-hez mérve kevesebbet veszít, mint a B kar"
A_WORD, KM_WORD = "az A kar M1-relatív többletvesztesége", "KM-többletveszteség"


def reading_sentences(kind):
    """kind 'KM' (T models, c3 vs d3) or 'A' (L4 candidates: 'KM-többletveszteség' -> 'az A kar M1-relatív többletvesztesége')"""
    if kind == "KM":
        return dict(none=R_NONE, yes=R_YES, uninformative=R_UNINF, positive=R_POS)
    return dict(none=R_NONE.replace(KM_WORD, A_WORD), yes=R_YES.replace(KM_WORD, A_WORD), uninformative=R_UNINF, positive=R_POS_A)


def _sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def job_tags_for(h, j, tag):
    return [tag, f"{tag}_{j}", "psha_a_" + h[:32], "psha_b_" + h[32:]]


def fmt(v, nd=3):
    return f"{v:+.{nd}f}".replace(".", ",")


# ----------------------------------------------------------------------------------------------
# statistics (shared with pkg_m3.py --gate)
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


def reading(t, kind):
    """pre-registered reading of the primary Z test t (a tests() dict); returns (label, sentence)"""
    rs = reading_sentences(kind)
    if t["rejected"] and t["est"] < 0:
        return "yes", rs["yes"]
    if t["rejected"] and t["est"] > 0:
        return "positive", rs["positive"]
    if t["ci95"][0] > MARGIN:                       # the CI excludes -0.10 (it lies entirely above it) and Z is not significantly < 0
        return "none", rs["none"]
    return "uninformative", rs["uninformative"]


# ----------------------------------------------------------------------------------------------
# decoding / hashes / per job
# ----------------------------------------------------------------------------------------------
def valid_of(idx, dec, n_users, n_pairs):
    if dec == "bin3":
        return all(((idx >> (2 * i)) & 3) != 3 for i in range(n_users))
    if dec == "o3":
        return all(((idx >> (3 * k)) & 7) in (0, 1, 2, 4) for k in range(n_pairs))
    if dec == "bin8":
        return all(((idx >> (2 * k)) & 3) != 3 for k in range(n_pairs))
    raise ValueError(dec)


def circuit_metrics(counts, dec, n_users, n_pairs, opt_idx):
    n = sum(counts.values())
    nv = no = 0
    opt = set(opt_idx)
    for key, c in counts.items():
        idx = int(key.replace(" ", ""), 2)
        if valid_of(idx, dec, n_users, n_pairs):
            nv += c
        if idx in opt:
            no += c
    out = dict(shots=n, valid=nv / n, p_opt_raw=no / n, p_opt_post=(no / nv if nv else float("nan")))
    if dec == "bin3" and n_users > 0:
        out["leak11"] = 1.0 - nv / n                 # P(any user register = 11) (pairs have no forbidden code in bin3)
    return out


def metrics_from_vector(pv, dec, n_users, n_pairs, opt_idx):
    import numpy as np
    a = np.arange(len(pv))
    ok = np.ones(len(pv), bool)
    if dec == "bin3":
        for i in range(n_users):
            ok &= ((a >> (2 * i)) & 3) != 3
    elif dec == "o3":
        for k in range(n_pairs):
            ok &= np.isin((a >> (3 * k)) & 7, (0, 1, 2, 4))
    else:
        for k in range(n_pairs):
            ok &= ((a >> (2 * k)) & 3) != 3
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
    if check_self and _sha(os.path.abspath(__file__)) != rec.get("eval_m3.py"):
        raise SystemExit(f"eval_m3.py's own SHA-256 does not match the one recorded in {PRED_JSON}; not evaluating.")
    cp = os.path.join(d, CONFIG)
    if not os.path.isfile(cp) or _sha(cp) != rec.get(CONFIG):
        raise SystemExit(f"{CONFIG} SHA-256 does not match the one recorded in {PRED_JSON}; not evaluating.")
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
    """(role 'A'/'B', seed) -> circuit name"""
    return {(c["role"], c["instance"]): c["name"] for c in man["circuits"] if c.get("role") in ("A", "B") and c.get("instance") is not None}


# ----------------------------------------------------------------------------------------------
# evaluation
# ----------------------------------------------------------------------------------------------
def job_rows(man, j, per, pc, idx):
    """[dict(seed, a, b, ma, mb, va, vb, ...)]: hardware raw P(opt) and the frozen M1 raw P(opt) of the job's instances, in the manifest's seed order"""
    rows = []
    for s in man["jobs"][j]["instances"]:
        a, b = idx[("A", s)], idx[("B", s)]
        rows.append(dict(seed=s, a=per[a]["p_opt_raw"], b=per[b]["p_opt_raw"], ma=pc[a]["M1"]["p_opt_raw"], mb=pc[b]["M1"]["p_opt_raw"],
                         va=per[a]["valid"], vb=per[b]["valid"], mva=pc[a]["M1"]["valid"], mvb=pc[b]["M1"]["valid"],
                         pa=per[a]["p_opt_post"], pb=per[b]["p_opt_post"], la=per[a].get("leak11"), lb=per[b].get("leak11"),
                         mla=pc[a]["M1"].get("leak11"), mlb=pc[b]["M1"].get("leak11")))
    return rows


def boot_all(rows, done, Mm, reps=BOOT_REPS, seed=BOOT_SEED):
    """job-stratified bootstrap (instances resampled within each job, numpy default_rng(12345), 10000): R_A, R_B arrays (hardware mean / frozen M1 mean on the used instances)"""
    import numpy as np
    rng = np.random.default_rng(seed)
    SA, SB = np.zeros(reps), np.zeros(reps)
    N = 0
    for j in done:
        rr = rows[j]
        n = len(rr)
        ix = rng.integers(0, n, (reps, n))
        SA += np.array([r["a"] for r in rr], float)[ix].sum(1)
        SB += np.array([r["b"] for r in rr], float)[ix].sum(1)
        N += n
    return SA / N / Mm["A"], SB / N / Mm["B"]


def ci(x):
    import numpy as np
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return [float(v) for v in np.percentile(x, [2.5, 97.5])] if len(x) else [None, None]


def evaluate(cjs, man, pred, h, sub_ids=None):
    """cjs: {job letter: counts_json or None}"""
    alpha = float(pred["decision_rules"]["alpha"])
    jobs = list(man["jobs"])
    kind = pred["decision_rules"]["reading_kind"]
    assert pred["decision_rules"]["reading"] == reading_sentences(kind), "the reading sentences in the frozen predictions differ from the evaluator's"
    status, per_job, by_job = {}, {}, {}
    cm = {c["name"]: c for c in man["circuits"]}
    idx = circuit_index(man)
    pc = pred["per_circuit"]
    for j in jobs:
        reasons, by = check_job(cjs.get(j), man, j, h, (sub_ids or {}).get(j))
        status[j] = dict(complete=not reasons, reasons=reasons)
        if not reasons:
            by_job[j] = by
            per_job[j] = {nm: circuit_metrics(by[nm], cm[nm]["decoder"], cm[nm]["n_users"], cm[nm]["n_pairs"], cm[nm]["opt_clbit_indices"]) for nm in by if nm in cm}
    done = [j for j in jobs if status[j]["complete"]]
    res = dict(job_status=status, used_jobs=done, excluded_jobs={j: status[j]["reasons"] for j in jobs if j not in done},
               model=man["model"], arms=man["arms"], r=man["r"], reading_kind=kind)
    if not done:
        res.update(verdict=V_NODATA, branch=V_NODATA, reason="; ".join(f"{j}: " + " | ".join(status[j]["reasons"]) for j in jobs))
        return res
    # frozen Mbar (all run instances); cross-check against the per-circuit predictions
    Mbar = {r: float(pred["summary"]["Mbar_M1"][r]) for r in ("A", "B")}
    allseeds = [s for j in jobs for s in man["jobs"][j]["instances"]]
    for r in ("A", "B"):
        chk = sum(pc[idx[(r, s)]]["M1"]["p_opt_raw"] for s in allseeds) / len(allseeds)
        if abs(chk - Mbar[r]) > 1e-9:
            raise SystemExit(f"frozen Mbar_{r} ({Mbar[r]}) differs from the mean of the per-circuit M1 predictions ({chk}); not evaluating.")
    rows = {j: job_rows(man, j, per_job[j], pc, idx) for j in done}
    allr = [r for j in done for r in rows[j]]
    Mm = {"A": sum(r["ma"] for r in allr) / len(allr), "B": sum(r["mb"] for r in allr) / len(allr)}      # frozen M1 means on the used instances
    Rhat = {"A": sum(r["a"] for r in allr) / len(allr) / Mm["A"], "B": sum(r["b"] for r in allr) / len(allr) / Mm["B"]}

    def z_of(r):
        return r["a"] / Mbar["A"] - r["b"] / Mbar["B"]
    zg = [group_stats([z_of(r) for r in rows[j]]) for j in done]
    prim = blocked([zg], (), alpha)
    one = len(done) == 1
    prim.update(label=sig_label(prim) if not one else "leíró (egy teljes job, címke nélkül)", kind="elsődleges")
    # --- secondary (descriptive): raw delta vs the frozen M1 delta, job-blocked on d_i = (A - B)_i - (M1_A - M1_B)_i
    dg = [group_stats([(r["a"] - r["b"]) - (r["ma"] - r["mb"]) for r in rows[j]]) for j in done]
    dt = blocked([dg], (), alpha)
    dt["z"] = dt["t"]
    dt["raw_delta_A_minus_B"] = sum(r["a"] - r["b"] for r in allr) / len(allr)
    dt["M1_delta_A_minus_B"] = sum(r["ma"] - r["mb"] for r in allr) / len(allr)
    dt["kind"] = SECONDARY
    desc = dict(Mbar_frozen=Mbar, M1_mean_on_used=Mm, Rhat=Rhat, delta=dt, arms={}, spam={}, anchor={}, per_job_Z={}, leak11={})
    RA, RB = boot_all(rows, done, Mm)
    for r, arm in (("A", man["arms"]["A"]), ("B", man["arms"]["B"])):
        nms = [idx[(r, s)] for j in done for s in man["jobs"][j]["instances"]]
        vals = [per_job[cm[nm]["job"]][nm] for nm in nms]
        hw = [v["p_opt_raw"] for v in vals]
        pr = [pc[nm]["M1"]["p_opt_raw"] for nm in nms]
        desc["arms"][r] = dict(arm=arm, n=len(nms), mean_raw=sum(hw) / len(hw), mean_valid=sum(v["valid"] for v in vals) / len(vals),
                               mean_post=sum(v["p_opt_post"] for v in vals) / len(vals), pred_mean_raw=sum(pr) / len(pr),
                               pred_mean_valid=sum(pc[nm]["M1"]["valid"] for nm in nms) / len(nms),
                               R=Rhat[r], R_boot95=ci(RA if r == "A" else RB), corr_with_pred=pearson(hw, pr))
        if arm == "c3" and cm[nms[0]]["n_users"] > 0:                      # user-11 leakage: machine / M1 (c3 on T models)
            lm = sum(v["leak11"] for v in vals) / len(vals)
            l1 = sum(pc[nm]["M1"]["leak11"] for nm in nms) / len(nms)
            desc["leak11"][r] = dict(machine=lm, M1=l1, ratio=(lm / l1 if l1 > 0 else None))
    rho_b = RA / RB
    desc["rho"] = dict(rho=Rhat["A"] / Rhat["B"], rho_boot95=ci(rho_b), note="rho = R_A / R_B; job-stratified bootstrap 95% (10000, seed 12345)")
    zj = [dict(job=j, n=n, Z=mu, se=math.sqrt(var / n)) for j, (n, mu, var) in zip(done, zg)]
    desc["per_job_Z"] = dict(jobs=zj, cochran_Q=cochran_q([x["Z"] for x in zj], [x["se"] for x in zj]))
    for j in done:
        a = per_job[j][ANCHOR]
        desc["anchor"][j] = dict(raw=a["p_opt_raw"], valid=a["valid"], pred_raw=pc.get(ANCHOR, {}).get("M1", {}).get("p_opt_raw"),
                                 pred_valid=pc.get(ANCHOR, {}).get("M1", {}).get("valid"))
        desc["spam"][j] = spam_report(by_job[j], man)
    res.update(descriptive=desc, primary=prim, groups={j: dict(n=g[0], mean=g[1], var=g[2]) for j, g in zip(done, zg)})
    if one:
        res.update(verdict=None, branch=V_ONE, job=done[0], label=V_ONE)
        return res
    lab, sent = reading(prim, kind)
    res.update(verdict=prim["label"], branch=BR_VERDICT, reading=dict(label=lab, sentence=sent, margin=MARGIN, ci95=prim["ci95"], kind=kind))
    return res


def summary_lines(res):
    """Hungarian text summary"""
    L = ["Jobok: " + ", ".join(f"{j}: " + ("teljes" if v["complete"] else "NEM teljes (" + " | ".join(v["reasons"])[:200] + ")") for j, v in res["job_status"].items())]
    if res["branch"] == V_NODATA:
        L.append(f"ÍTÉLET: {V_NODATA} - {res['reason'][:300]}")
        return L
    L.append(f"A kiértékelésben használt jobok: {res['used_jobs']}; kizárt: {list(res['excluded_jobs'])}")
    x = res["primary"]
    L.append(f"  Z̄ (elsődleges; {res['model']}, A = {res['arms']['A']}, B = {res['arms']['B']}, r = {res['r']}): {fmt(x['est'])} (SE {x['se']:.3f}, df {x['df']:.1f}), "
             f"95% [{fmt(x['ci95'][0])}; {fmt(x['ci95'][1])}], p = {x['p']:.4g} - {x['label']}")
    if res["branch"] == V_ONE:
        L.append(f"[{V_ONE}] job {res['job']}: leíró értékek, ítélet nélkül.")
    else:
        L.append(f"ÍTÉLET (elsődleges): Z̄ {res['verdict']}")
        L.append(f"Olvasat (előre rögzített szabály): {res['reading']['sentence']}")
    d = res["descriptive"]
    dl = d["delta"]
    L.append(f"  {SECONDARY}: nyers Δ = P_A - P_B = {dl['raw_delta_A_minus_B']:+.4f}, jósolt (M1) Δ = {dl['M1_delta_A_minus_B']:+.4f}, eltérés {dl['est']:+.4f} (SE {dl['se']:.4f}, z = {dl['z']:.2f}, p = {dl['p']:.3g})")
    rh = d["rho"]
    L.append(f"  R_A = {d['Rhat']['A']:.3f} [{d['arms']['A']['R_boot95'][0]:.3f}; {d['arms']['A']['R_boot95'][1]:.3f}], R_B = {d['Rhat']['B']:.3f} "
             f"[{d['arms']['B']['R_boot95'][0]:.3f}; {d['arms']['B']['R_boot95'][1]:.3f}], ρ = R_A/R_B = {rh['rho']:.3f} [{rh['rho_boot95'][0]:.3f}; {rh['rho_boot95'][1]:.3f}]")
    for r, v in d["arms"].items():
        L.append(f"  {r} ({v['arm']}): nyers P(opt) {v['mean_raw']:.4f} (M1 {v['pred_mean_raw']:.4f}), érvényes {v['mean_valid']:.3f} (M1 {v['pred_mean_valid']:.3f}), "
                 f"utószűrt {v['mean_post']:.4f}, korreláció a jóslattal {v['corr_with_pred']:.3f}")
    for r, v in d["leak11"].items():
        L.append(f"  felhasználói 11-szivárgás ({r}): gép {v['machine']:.4f}, M1 {v['M1']:.4f}, gép/M1 = " + (f"{v['ratio']:.3f}" if v["ratio"] is not None else "n.a."))
    L.append("  horgony P(opt) jobonként (gép / M1): " + ", ".join(f"{j} {a['raw']:.4f}/{(a['pred_raw'] if a['pred_raw'] is not None else float('nan')):.4f}" for j, a in d["anchor"].items()))
    L.append("  SPAM bitflip (átlag, 0 / 1): " + ", ".join(f"{j} " + "/".join(f"{s[k]['mean_flip']:.4f}" for k in ("spam12_zeros", "spam12_ones") if k in s) for j, s in d["spam"].items()))
    x = d["per_job_Z"]
    L.append("  jobonkénti Z̄_j: " + ", ".join(f"{z['job']} {z['Z']:+.3f}" for z in x["jobs"]) + f"; Cochran-Q {x['cochran_Q']}")
    return L


def load_run_context(man, pred_path, here=HERE):
    """submission records of the package: {job: job_id}; a record with job_id but no counts is checked in main()"""
    sub_ids = {}
    for sp in sorted(glob.glob(os.path.join(here, "runs", "submit_*", "submission.json"))):
        try:
            with open(sp, encoding="utf-8") as f:
                rec = json.load(f)
        except Exception:
            raise SystemExit(f"cannot read the submission record {sp}; refusing to evaluate (a complete job could be dropped silently).")
        if rec.get("job_id"):
            if sub_ids.get(rec.get("job"), rec["job_id"]) != rec["job_id"]:
                raise SystemExit(f"job {rec.get('job')} has several submission records with different job_ids; refusing.")
            sub_ids[rec.get("job")] = rec["job_id"]
    return sub_ids


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", action="append", default=[], metavar="J=PATH")
    ap.add_argument("--out", default=None)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--pred", default=None)
    a = ap.parse_args()
    a.manifest = a.manifest or os.path.join(HERE, MANIFEST)
    a.pred = a.pred or os.path.join(HERE, PRED_JSON)
    h = check_hashes(a.manifest, a.pred, check_self=True)
    with open(a.manifest, encoding="utf-8") as f:
        man = json.load(f)
    with open(a.pred, encoding="utf-8") as f:
        pred = json.load(f)
    print(f"hash check OK: predictions_m3 {h[:16]}...")
    cjs = {}
    for item in a.counts:
        j, _, p = item.partition("=")
        if j not in man["jobs"] or not p:
            ap.error(f"--counts expects J=PATH with J in {list(man['jobs'])}, got {item!r}")
        if j in cjs:
            ap.error(f"job {j} given twice")
        with open(p, encoding="utf-8") as f:
            cjs[j] = json.load(f)
    sub_ids = load_run_context(man, a.pred)
    for j, jid in sub_ids.items():
        if j not in cjs:
            raise SystemExit(f"job {j} has a submission record with job_id {jid} but no --counts {j}=PATH was given; refusing to drop it silently.")
    res = evaluate(cjs, man, pred, h, sub_ids)
    out = a.out or os.path.join(HERE, "eredmeny_m3gep.json")
    with open(out, "w", encoding="utf-8") as f:                  # saved BEFORE any text is built or printed
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print("saved:", out)
    try:
        res["osszefoglalo"] = summary_lines(res)
    except Exception as e:                                       # a printing/formatting error must never lose the result
        res["osszefoglalo"] = [f"az összefoglaló készítése hibára futott ({e!r}); a számszerű eredmény a fájlban van"]
    with open(out, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    for ln in res["osszefoglalo"]:
        print(ln)


if __name__ == "__main__":
    main()

# tampered
