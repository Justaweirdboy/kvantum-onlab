#!/usr/bin/env python
"""eval_tm2b.py: pre-registered evaluator of tm2b (terv_tm2b.md): does adding users (T(2,3) vs L(4), 8 binary qubits) change the KM advantage? Raw counts only.

Inputs: counts files of job A and job B as written by run_ibm_tm2b.py --fetch (counts_tm2b.json), circuits_manifest_tm2b.json, predictions_tm2b.json.
  python eval_tm2b.py --a COUNTS_A.json --b COUNTS_B.json [--out eredmeny_tm2b.json]     (either may be omitted = job missing)
  python eval_tm2b.py --selftest [--dir D]                                               (writes selftest_tm2b.json into D)

Hard stop (SystemExit): predictions hash / manifest hash mismatch.
A job is COMPLETE only if: 'problems' key present and empty; job tags == [d2d_tm2b, d2d_tm2b_J, psha_a_.., psha_b_..]; backend ibm_kingston; exactly the
manifest's pubs (no duplicate / unknown / missing); every pub has exactly the manifest's shot count. Otherwise the job is reported as not complete (reasons listed).
Branches:
  both jobs complete        -> verdict (blocked Welch rule, two-sided alpha 5%):
                               "a felhasználók hozzáadása csökkenti a KM előnyét" (I > 0, rejected) / "a felhasználók hozzáadása növeli a KM előnyét" (I < 0, rejected)
                               / "nincs kimutatható különbség" (not an equivalence statement)
  exactly one job complete  -> "egy job, leíró, nincs ítélet": that job's I_j with its 95% Welch CI, no verdict
  none                      -> "nincs adat"
Delta_i = P_KM,i - P_pen,i (raw P(opt)); I_j = mean Delta_L,j - mean Delta_T,j; I = (I_A + I_B)/2; SE^2 = 1/4 sum_j (s2_L,j/n + s2_T,j/n);
Welch-Satterthwaite df over the four components.
Decoder bin8: clbit j = j-th character of the counts key from the right; T2_3: users clbits 0,1, pair k = clbits (2+2k, 3+2k); L4/anchor: pair k = (2k, 2k+1); '11' forbidden.
"""
import argparse
import hashlib
import json
import math
import os
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "d2d_tm2b"
BACKEND = "ibm_kingston"
ALPHA = 0.05
V_DEC = "a felhasználók hozzáadása csökkenti a KM előnyét"
V_INC = "a felhasználók hozzáadása növeli a KM előnyét"
V_NONE = "nincs kimutatható különbség"
V_NODATA = "nincs adat"
V_ONE = "egy job, leíró, nincs ítélet"
MODELS = ("T2_3", "L4")
ANCHOR = "c8_r3__i1013"
NOT_SIG = ("Az I becslése X pont; a blokkolt Welch-féle t-próba szerint nem szignifikáns (p = P). Ez nem jelenti, hogy nincs különbség: "
           "ekvivalenciát ez a próba nem vizsgál.")


def _sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def job_tags_for(h, j):
    return [TAG, f"{TAG}_{j}", "psha_a_" + h[:32], "psha_b_" + h[32:]]


def fmt(v, unit=" pont"):
    return f"{100 * v:.2f}".replace(".", ",") + unit


# ----------------------------------------------------------------------------------------------
# statistics
# ----------------------------------------------------------------------------------------------
def welch(comps):
    """comps: [(weighted variance of the mean c_k, dof_k)] -> (se, df)"""
    se2 = sum(c for c, _ in comps)
    den = sum(c * c / d for c, d in comps if c > 0)
    return math.sqrt(se2), (se2 * se2 / den if den > 0 else float("inf"))


def _tests(est, se, df, alpha):
    from scipy.stats import t as tdist
    t = est / se if se > 0 else (math.inf if est > 0 else (-math.inf if est < 0 else 0.0))
    p = float(2 * tdist.sf(abs(t), df)) if math.isfinite(t) else (0.0 if est != 0 else 1.0)
    tc = float(tdist.ppf(1 - alpha / 2, df))
    return dict(est=est, se=se, df=df, t=t, p=p, ci95=[est - tc * se, est + tc * se], rejected=bool(p <= alpha))


def blocked_summary(g, alpha=ALPHA, with_power=False):
    """g[f'{model}|{job}'] = (n, mean, var). Returns I (blocked), Delta_T, Delta_L (blocked), per-job I_j, I_A - I_B."""
    from scipy import stats
    out = {}
    comps = [(0.25 * g[f"{m}|{j}"][2] / g[f"{m}|{j}"][0], g[f"{m}|{j}"][0] - 1) for m in MODELS for j in "AB"]
    I = 0.5 * sum(g[f"L4|{j}"][1] - g[f"T2_3|{j}"][1] for j in "AB")
    se, df = welch(comps)
    out["I"] = _tests(I, se, df, alpha)
    if with_power and se > 0:
        tc = stats.t.ppf(1 - alpha / 2, df)
        out["I"]["power_at_I"] = float(stats.nct.sf(tc, df, I / se) + stats.nct.cdf(-tc, df, I / se))
    for m in MODELS:
        cm = [(0.25 * g[f"{m}|{j}"][2] / g[f"{m}|{j}"][0], g[f"{m}|{j}"][0] - 1) for j in "AB"]
        se_m, df_m = welch(cm)
        out["Delta_" + m] = _tests(0.5 * sum(g[f"{m}|{j}"][1] for j in "AB"), se_m, df_m, alpha)
    for j in "AB":
        cj = [(g[f"{m}|{j}"][2] / g[f"{m}|{j}"][0], g[f"{m}|{j}"][0] - 1) for m in MODELS]
        se_j, df_j = welch(cj)
        out[f"I_{j}"] = _tests(g[f"L4|{j}"][1] - g[f"T2_3|{j}"][1], se_j, df_j, alpha)
    cd = [(g[f"{m}|{j}"][2] / g[f"{m}|{j}"][0], g[f"{m}|{j}"][0] - 1) for m in MODELS for j in "AB"]
    se_d, df_d = welch(cd)
    out["I_A_minus_I_B"] = _tests(out["I_A"]["est"] - out["I_B"]["est"], se_d, df_d, alpha)
    return out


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


def check_hashes(man_path, pred_path):
    shaf = os.path.join(os.path.dirname(os.path.abspath(pred_path)), "predictions_tm2b.sha256")
    want = open(shaf).read().split()[0].lower()
    got = _sha(pred_path)
    if got != want:
        raise SystemExit(f"predictions_tm2b.json SHA-256 ({got}) does not match predictions_tm2b.sha256 ({want}); not evaluating.")
    rec = json.load(open(pred_path, encoding="utf-8"))["hashes"]
    if _sha(man_path) != rec.get("circuits_manifest_tm2b.json"):
        raise SystemExit("the manifest SHA-256 does not match the one recorded in predictions_tm2b.json; not evaluating.")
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
    want = job_tags_for(h, j)
    if not isinstance(tg, list) or sorted(tg) != sorted(want):
        reasons.append(f"job tags {tg} differ from the expected {want}")
    if cj.get("backend") != BACKEND:
        reasons.append(f"backend {cj.get('backend')} is not {BACKEND}")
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


def job_deltas(man, j, per):
    """{model: [(seed, P_c, P_d)]} ordered by seed"""
    cm = {(c.get("model"), c.get("fam"), c.get("instance")): c["name"] for c in man["circuits"]}
    out = {}
    for m in MODELS:
        out[m] = [(s, per[cm[(m, "c", s)]]["p_opt_raw"], per[cm[(m, "d", s)]]["p_opt_raw"]) for s in man["jobs"][j]["instances"][m]]
    return out


def group_stats(rows):
    n = len(rows)
    d = [a - b for _, a, b in rows]
    mu = sum(d) / n
    var = sum((v - mu) ** 2 for v in d) / (n - 1)
    return n, mu, var


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy) if sx > 0 and sy > 0 else float("nan")


def evaluate(cjs, man, pred, h):
    """cjs: {'A': counts_json or None, 'B': ...}"""
    alpha = float(pred["decision_rules"]["alpha"])
    status, per_job, by_job = {}, {}, {}
    cm = {c["name"]: c for c in man["circuits"]}
    for j in "AB":
        reasons, by = check_job(cjs.get(j), man, j, h)
        status[j] = dict(complete=not reasons, reasons=reasons)
        if not reasons:
            by_job[j] = by
            per_job[j] = {nm: circuit_metrics(by[nm], cm[nm]["n_users"], cm[nm]["n_pairs"], cm[nm]["opt_clbit_indices"])
                          for nm in by if nm in cm}
    done = [j for j in "AB" if status[j]["complete"]]
    res = dict(job_status=status)
    if not done:
        res.update(verdict=V_NODATA, branch=V_NODATA,
                   reason="; ".join(f"{j}: " + " | ".join(status[j]["reasons"]) for j in "AB"))
        return res
    g = {}
    for j in done:
        dl = job_deltas(man, j, per_job[j])
        for m in MODELS:
            g[f"{m}|{j}"] = group_stats(dl[m])
    desc = dict(arms={}, spam={}, anchor={})
    for m in MODELS:
        for f in man["arms"][m]:
            arm = f["name_prefix"]
            nms = [c["name"] for c in man["circuits"] if c.get("arm") == arm and c["job"] in done]
            vals = {nm: per_job[cm[nm]["job"]][nm] for nm in nms}
            mr = sum(v["p_opt_raw"] for v in vals.values()) / len(vals)
            pm = sum(pred["per_circuit"][nm]["M1"]["p_opt_raw"] for nm in nms) / len(nms)
            desc["arms"][arm] = dict(n=len(nms), mean_raw=mr, mean_valid=sum(v["valid"] for v in vals.values()) / len(vals),
                                     mean_post=sum(v["p_opt_post"] for v in vals.values()) / len(vals), pred_mean_raw=pm,
                                     hw_over_m1=mr / pm if pm > 0 else None,
                                     corr_with_pred=pearson([vals[nm]["p_opt_raw"] for nm in nms], [pred["per_circuit"][nm]["M1"]["p_opt_raw"] for nm in nms]))
    for j in done:
        a = per_job[j][ANCHOR]
        desc["anchor"][j] = dict(raw=a["p_opt_raw"], valid=a["valid"], pred_raw=pred["per_circuit"].get(ANCHOR, {}).get("M1", {}).get("p_opt_raw"))
        desc["spam"][j] = spam_report(by_job[j], man)
    if len(done) == 2:
        bs = blocked_summary(g, alpha)
        t = bs["I"]
        verdict = V_DEC if t["rejected"] and t["est"] > 0 else (V_INC if t["rejected"] and t["est"] < 0 else V_NONE)
        t["verdict"] = verdict
        if verdict == V_NONE:
            t["szoveg"] = NOT_SIG.replace("X pont", fmt(t["est"])).replace("P)", f"{t['p']:.3f})".replace(".", ","))
        pj = pred.get("summary", {}).get("blocked", {})
        desc["I_vs_prediction"] = dict(measured=t["est"], predicted=pj.get("I", {}).get("est"), predicted_se=pj.get("I", {}).get("se"),
                                       z_vs_pred=((t["est"] - pj["I"]["est"]) / t["se"]) if pj.get("I") and t["se"] > 0 else None)
        res.update(verdict=verdict, branch="ítélet", test=t, blocked=bs, groups={k: dict(n=v[0], mean=v[1], var=v[2]) for k, v in g.items()}, descriptive=desc)
    else:
        j = done[0]
        cj_ = [(g[f"{m}|{j}"][2] / g[f"{m}|{j}"][0], g[f"{m}|{j}"][0] - 1) for m in MODELS]
        se, df = welch(cj_)
        tt = _tests(g[f"L4|{j}"][1] - g[f"T2_3|{j}"][1], se, df, alpha)
        res.update(verdict=None, branch=V_ONE, job=j, label=V_ONE, I_j=tt,
                   groups={k: dict(n=v[0], mean=v[1], var=v[2]) for k, v in g.items()}, descriptive=desc,
                   other_job_reasons=status["B" if j == "A" else "A"]["reasons"])
    res["per_circuit"] = {j: per_job[j] for j in done}
    return res


def _load(a):
    h = check_hashes(a.manifest, a.pred)
    return h, json.load(open(a.manifest, encoding="utf-8")), json.load(open(a.pred, encoding="utf-8"))


# ----------------------------------------------------------------------------------------------
# selftest
# ----------------------------------------------------------------------------------------------
def synth(man, j, qmap, rng, full_dists=None, tags=None, backend=BACKEND):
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
    return dict(job_id="synthetic", job_tags=tags, backend=backend, problems=[], pubs=pubs)


def run_selftest(d=HERE):
    import copy
    import numpy as np
    mp, pj = os.path.join(d, "circuits_manifest_tm2b.json"), os.path.join(d, "predictions_tm2b.json")
    man = json.load(open(mp, encoding="utf-8"))
    pred = json.load(open(pj, encoding="utf-8"))
    h = check_hashes(mp, pj)
    tags = {j: job_tags_for(h, j) for j in "AB"}
    pr = pred["per_circuit"]
    dz = np.load(os.path.join(d, "distributions_tm2b.npz"))
    base = {c["name"]: pr[c["name"]]["M1"]["p_opt_raw"] for c in man["circuits"]}
    rep = {"prediction_hash": h, "shots": man["shots_per_arm_instance"]}
    cm = {c["name"]: c for c in man["circuits"]}
    # null-adjusted base: blocked mean Delta_T = Delta_L = 0 exactly (KM arms shifted), so true I = 0 with the M1 spread
    idx = {(c.get("model"), c.get("fam"), c.get("instance")): c["name"] for c in man["circuits"]}
    shift0 = {}
    for m in MODELS:
        dl = [base[idx[(m, "c", s)]] - base[idx[(m, "d", s)]] for j in "AB" for s in man["jobs"][j]["instances"][m]]
        shift0[m] = sum(dl) / len(dl)             # balanced design: pooled mean = blocked mean
    null = {nm: (v - shift0[cm[nm]["model"]] if cm[nm]["model"] in MODELS and cm[nm].get("fam") == "c" else v) for nm, v in base.items()}

    def both(q, rng, full=None):
        return {j: synth(man, j, q, rng, full, tags[j]) for j in "AB"}

    def ev(cjs):
        return evaluate(cjs, man, pred, h)
    # 1) from the predicted distributions
    r = ev(both(None, np.random.default_rng(zlib.crc32(b"tm2b-synth")), dz))
    assert r["branch"] == "ítélet"
    z = r["descriptive"]["I_vs_prediction"]["z_vs_pred"]
    rep["from_predictions"] = dict(verdict=r["verdict"], I=r["test"]["est"], p=r["test"]["p"], predicted_I=r["descriptive"]["I_vs_prediction"]["predicted"], z_vs_pred=z)
    assert abs(z) < 4, z
    # I equals the raw difference of the 86 + 86 means (balanced design)
    allL = [x for j in "AB" for x in [r["groups"][f"L4|{j}"]["mean"]]]
    allT = [x for j in "AB" for x in [r["groups"][f"T2_3|{j}"]["mean"]]]
    assert abs(r["test"]["est"] - (sum(allL) / 2 - sum(allT) / 2)) < 1e-12

    def scen(label, reps, shift_model=None, shift=0.0):
        out = []
        for sd in range(reps):
            rg = np.random.default_rng(zlib.crc32(f"tm2b-{label}-{sd}".encode()))
            q = dict(null)
            if shift_model:
                for nm in q:
                    if cm[nm].get("fam") == "c" and cm[nm]["model"] == shift_model:
                        q[nm] += shift
            rr = ev(both(q, rg))
            out.append((rr["verdict"], rr["test"]["est"], rr["test"]["p"]))
        return out
    for label, model, want in (("L_km_plus_2pt", "L4", V_DEC), ("T_km_plus_2pt", "T2_3", V_INC)):
        o = scen(label, 10, model, 0.02)
        k = sum(v == want for v, _, _ in o)
        rep[label] = dict(want=want, n_ok=k, n=len(o), verdicts=[v for v, _, _ in o], I=[m for _, m, _ in o])
        assert k >= 9, (label, k)
    o = scen("null", 40)
    fp = sum(v != V_NONE for v, _, _ in o) / len(o)
    rep["null"] = dict(n_seeds=len(o), false_positive_rate=fp, nominal=ALPHA, I_mean=sum(m for _, m, _ in o) / len(o))
    assert fp <= 0.15, fp
    # 2) incompleteness
    ok = both(null, np.random.default_rng(7))
    r1 = ev({"A": ok["A"], "B": None})
    assert r1["branch"] == V_ONE and r1["verdict"] is None and r1["job"] == "A" and "ci95" in r1["I_j"]
    bshort = copy.deepcopy(ok["B"])
    k = next(i for i, p in enumerate(bshort["pubs"]) if p["role"] == "arm")
    key = max(bshort["pubs"][k]["counts"], key=bshort["pubs"][k]["counts"].get)
    bshort["pubs"][k]["counts"][key] -= 16
    r2 = ev({"A": ok["A"], "B": bshort})
    assert r2["branch"] == V_ONE and r2["verdict"] is None and not r2["job_status"]["B"]["complete"]
    r2b = ev({"A": None, "B": ok["B"]})
    assert r2b["branch"] == V_ONE and r2b["job"] == "B"
    r3 = ev({"A": None, "B": None})
    assert r3["verdict"] == V_NODATA
    r3b = ev({"A": bshort, "B": None})
    assert r3b["verdict"] == V_NODATA
    rep["one_job"] = dict(missing_B=dict(branch=r1["branch"], I_j=r1["I_j"]["est"], ci95=r1["I_j"]["ci95"]),
                          B_one_pub_16_short=dict(branch=r2["branch"], reasons=r2["job_status"]["B"]["reasons"]),
                          missing_A=r2b["branch"], none=r3["verdict"], A_short_B_missing=r3b["verdict"])
    # 3) refusals: a bad job is not complete; with a good partner -> one-job branch; both bad -> nincs adat
    stops = {}

    def bad(tag, mutate, key):
        b = copy.deepcopy(ok["B"])
        mutate(b)
        r = ev({"A": ok["A"], "B": b})
        assert r["branch"] == V_ONE and r["verdict"] is None and not r["job_status"]["B"]["complete"], tag
        assert any(key in x for x in r["job_status"]["B"]["reasons"]), (tag, r["job_status"]["B"]["reasons"])
        rb = ev({"A": {**copy.deepcopy(ok["A"]), "problems": ["x"]}, "B": b})
        assert rb["verdict"] == V_NODATA, tag
        stops[tag] = r["job_status"]["B"]["reasons"][0][:140]
    bad("wrong job tag (wrong predictions hash)", lambda b: b.update(job_tags=[TAG, f"{TAG}_B", "psha_a_" + "0" * 32, "psha_b_" + "0" * 32]), "job tags")
    bad("wrong job tag (tag name)", lambda b: b.update(job_tags=["d2d_other"] + tags["B"][1:]), "job tags")
    bad("job A's file as job B (tag d2d_tm2b_A)", lambda b: b.update(job_tags=tags["A"]), "job tags")
    bad("wrong pub count (one missing)", lambda b: b.update(pubs=b["pubs"][:-1]), "pubs instead of")
    bad("wrong pub count (duplicate)", lambda b: b["pubs"].append(copy.deepcopy(b["pubs"][5])), "duplicate pub")
    bad("unknown pub", lambda b: b["pubs"][7].update(circuit="unknown_pub"), "unknown pub")
    bad("pub of the other job", lambda b: b["pubs"][7].update(circuit=next(p["circuit"] for p in man["jobs"]["A"]["pubs"] if p["role"] == "arm" and p["circuit"] not in
                                                                         {q["circuit"] for q in man["jobs"]["B"]["pubs"]})), "unknown pub")
    bad("non-empty problems", lambda b: b.update(problems=["x"]), "fetch problems")
    bad("missing problems key", lambda b: b.pop("problems"), "'problems'")
    bad("wrong backend", lambda b: b.update(backend="ibm_other"), "backend")
    import shutil
    tmpd = os.path.join(d, "_selftest_tmp")
    os.makedirs(tmpd, exist_ok=True)
    shutil.copyfile(pj, os.path.join(tmpd, "predictions_tm2b.json"))
    with open(os.path.join(tmpd, "predictions_tm2b.sha256"), "w") as f:
        f.write("0" * 64 + "  predictions_tm2b.json\n")
    try:
        check_hashes(mp, os.path.join(tmpd, "predictions_tm2b.json"))
        raise AssertionError("did not refuse: wrong predictions hash")
    except SystemExit as e:
        stops["wrong predictions hash"] = str(e)[:140]
    shutil.rmtree(tmpd)
    rep["refusals"] = stops
    with open(os.path.join(d, "selftest_tm2b.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, indent=1, ensure_ascii=False, default=float)
    print(json.dumps({k: v for k, v in rep.items() if k != "refusals"}, ensure_ascii=False, indent=1, default=float)[:3500])
    print("refusals:", list(stops))
    print("SELFTEST tm2b OK")


def _report(res):
    print("job status:", {j: ("teljes" if v["complete"] else "NEM teljes: " + " | ".join(v["reasons"])[:300]) for j, v in res["job_status"].items()})
    if res["branch"] == V_NODATA:
        print("VERDICT:", V_NODATA, "-", res["reason"])
        return
    if res["branch"] == V_ONE:
        t = res["I_j"]
        print(f"[{V_ONE}] job {res['job']}: I_j = {fmt(t['est'])}, 95% Welch CI [{fmt(t['ci95'][0])}; {fmt(t['ci95'][1])}], t = {t['t']:.3f}, df = {t['df']:.1f}, p = {t['p']:.4g}")
    else:
        t = res["test"]
        print(f"I = (I_A+I_B)/2 = {fmt(t['est'])}, SE {fmt(t['se'])}, 95% [{fmt(t['ci95'][0])}; {fmt(t['ci95'][1])}], t = {t['t']:.3f}, df = {t['df']:.1f}, "
              f"p = {t['p']:.4g} -> {res['verdict']}")
        if "szoveg" in t:
            print("    " + t["szoveg"])
        for k in ("Delta_T2_3", "Delta_L4", "I_A", "I_B", "I_A_minus_I_B"):
            x = res["blocked"][k]
            print(f"  {k}: {fmt(x['est'])} 95% [{fmt(x['ci95'][0])}; {fmt(x['ci95'][1])}]")
    print("descriptive:", json.dumps(res["descriptive"], ensure_ascii=False, default=float))


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", default=None, help="counts file of job A")
    ap.add_argument("--b", default=None, help="counts file of job B")
    ap.add_argument("--out", default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--dir", default=HERE)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--pred", default=None)
    a = ap.parse_args()
    if a.selftest:
        run_selftest(a.dir)
        return
    a.manifest = a.manifest or os.path.join(HERE, "circuits_manifest_tm2b.json")
    a.pred = a.pred or os.path.join(HERE, "predictions_tm2b.json")
    h, man, pred = _load(a)
    print(f"hash check OK: predictions_tm2b {h[:16]}...")
    cjs = {j: (json.load(open(p, encoding="utf-8")) if p else None) for j, p in (("A", a.a), ("B", a.b))}
    res = evaluate(cjs, man, pred, h)
    _report(res)
    if a.out:
        json.dump(res, open(a.out, "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=float)
        print("saved:", a.out)


if __name__ == "__main__":
    main()
