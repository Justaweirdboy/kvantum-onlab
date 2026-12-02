#!/usr/bin/env python
"""eval_tm1.py: pre-registered evaluator of the tm1 experiment (T(4,4): KM c_r4 vs penalty d_r4). Works on raw counts only, no correction.

Input: the runner's --fetch output (runs/fetch_<job>/counts_tm1.json), circuits_manifest_tm1.json and predictions_tm1.json.
REFUSES (no evaluation, SystemExit) if: a hash does not match; 'problems' is missing or non-empty; job tags are not the expected ones
(d2d_tm1 + predictions hash) or the backend is wrong; the number of pubs differs from the manifest; a pub appears twice or is unknown or missing;
the number of instances is not the fixed N.
Verdict "nincs adat" (no data) if any pub's shot total differs from the manifest's shot count (partial / incomplete job).
Decision: Delta_i = P_c,i - P_d,i (raw P(opt)); paired two-sided t-test (df = N-1) at alpha = 5%:
  "a KM jobb" / "a büntetőtagos jobb" / "nincs kimutatható különbség" (not an equivalence statement).
Decoder bin12: clbit j = j-th character of the counts key from the right; pair k = clbits (4+2k, 5+2k), '11' forbidden; optimal = any optimal assignment.
Usage: python eval_tm1.py COUNTS.json [--out eredmeny_tm1.json]   |   python eval_tm1.py --selftest
"""
import argparse
import hashlib
import json
import math
import os
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "d2d_tm1"
BACKEND = "ibm_kingston"
ALPHA = 0.05
V_KM, V_PEN, V_NONE, V_NODATA = "a KM jobb", "a büntetőtagos jobb", "nincs kimutatható különbség", "nincs adat"
ANCHOR = "c8_r3__i1013"
ANCHOR_EARLIER = [0.101171875, 0.1025390625, 0.11328125, 0.1191]      # runs 10-13 (descriptive)
NOT_SIG = ("A Δ példányátlaga X pont; a párosított t-próba szerint nem szignifikáns (p = P). Ez nem jelenti, hogy a két kar egyforma: "
           "ekvivalenciát ez a próba nem vizsgál.")


# Descriptive reference points of terv_tm1_kieg.md (hashed supplement); outside the decision rule, NO equivalence rule.
M1_POINT_DELTA = 0.0              # M1 point prediction: Delta ~ 0 (the actual M1 mean Delta is read from predictions_tm1.json)
CZ_CURVE_DELTAS = (0.0024, 0.0035)   # CZ-survival-curve point predictions: +0.24 pt (curve x 0.7) and +0.35 pt (curve), terv_tm1_kieg.md section 2
NECESSITY_BAND = (-0.0013, 0.0011)   # necessity band [-0.13, +0.11] pt, terv_tm1_kieg.md section 1
SIGN_SENTENCE = "a sáv előjelét ez a futás nem tudja eldönteni"


def kieg_report(test, pred):
    lo, hi = test["ci95"]
    inside = lambda x: lo <= x <= hi          # noqa: E731
    covers = lo <= NECESSITY_BAND[0] and hi >= NECESSITY_BAND[1]
    return dict(mean_delta_pt=100 * test["mean"], ci95_pt=[100 * lo, 100 * hi], ci_contains_zero_M1=inside(M1_POINT_DELTA),
                m1_mean_delta_pt=100 * pred["summary"]["delta"]["mean"] if pred.get("summary", {}).get("delta") else None,
                ci_contains_curve_024=inside(CZ_CURVE_DELTAS[0]), ci_contains_curve_035=inside(CZ_CURVE_DELTAS[1]),
                ci_covers_necessity_band=covers, sentence=("„" + SIGN_SENTENCE + "”") if covers else None)


def _sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def job_tags_for(h):
    return [TAG, "psha_a_" + h[:32], "psha_b_" + h[32:]]


def valid_of(idx, decoder):
    if decoder == "bin12":
        return all(((idx >> (4 + 2 * k)) & 3) != 3 for k in range(4))
    if decoder == "bin8":
        return all(((idx >> (2 * k)) & 3) != 3 for k in range(4))
    raise ValueError(decoder)


def circuit_metrics(counts, decoder, opt_idx):
    n = sum(counts.values())
    nv = no = 0
    opt = set(opt_idx)
    for key, c in counts.items():
        idx = int(key.replace(" ", ""), 2)
        if valid_of(idx, decoder):
            nv += c
        if idx in opt:
            no += c
    return dict(shots=n, valid=nv / n, p_opt_raw=no / n, p_opt_post=(no / nv if nv else float("nan")))


def check_hashes(man_path, pred_path):
    shaf = os.path.join(os.path.dirname(os.path.abspath(pred_path)), "predictions_tm1.sha256")
    want = open(shaf).read().split()[0].lower()
    got = _sha(pred_path)
    if got != want:
        raise SystemExit(f"predictions_tm1.json SHA-256 ({got}) does not match predictions_tm1.sha256 ({want}); not evaluating.")
    rec = json.load(open(pred_path, encoding="utf-8"))["hashes"]
    if _sha(man_path) != rec.get("circuits_manifest_tm1.json"):
        raise SystemExit("the manifest SHA-256 does not match the one recorded in predictions_tm1.json; not evaluating.")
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


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy) if sx > 0 and sy > 0 else float("nan")


def fmt(v, unit=" pont"):
    return f"{100 * v:.2f}".replace(".", ",") + unit


def evaluate(counts_json, manifest, pred, expect_tags=None):
    if "problems" not in counts_json:
        raise SystemExit("the counts file has no 'problems' key; not evaluating.")
    if counts_json["problems"]:
        raise SystemExit(f"the fetch reported problems: {counts_json['problems']}; not evaluating.")
    if expect_tags is not None:
        tg = counts_json.get("job_tags")
        if not isinstance(tg, list) or sorted(tg) != sorted(expect_tags):
            raise SystemExit(f"job tags {tg} differ from the expected {expect_tags}; not evaluating.")
        if counts_json.get("backend") != BACKEND:
            raise SystemExit(f"backend {counts_json.get('backend')} is not {BACKEND}; not evaluating.")
    known = {p["circuit"]: int(p["shots"]) for p in manifest["pubs"]}
    if len(counts_json["pubs"]) != len(manifest["pubs"]):
        raise SystemExit(f"{len(counts_json['pubs'])} pubs instead of the manifest's {len(manifest['pubs'])}; not evaluating.")
    by = {}
    for p in counts_json["pubs"]:
        if p["circuit"] in by:
            raise SystemExit(f"duplicate pub in counts: {p['circuit']}; not evaluating.")
        if p["circuit"] not in known:
            raise SystemExit(f"unknown pub in counts (not in the manifest): {p['circuit']}; not evaluating.")
        by[p["circuit"]] = {k: int(v) for k, v in p["counts"].items()}
    for nm in known:
        if nm not in by:
            raise SystemExit(f"missing pub in counts: {nm}; not evaluating.")
    insts = list(manifest["instances"])
    N = int(pred["decision_rules"]["N"])
    if len(insts) != N or manifest["n_instances"] != N:
        raise SystemExit(f"instance count {len(insts)} is not the fixed N = {N}; not evaluating.")
    short = {nm: sum(by[nm].values()) for nm, sh in known.items() if sum(by[nm].values()) != sh}
    if short:
        return dict(verdict=V_NODATA, reason=f"{len(short)} pub(s) with a shot total different from the manifest's: "
                    + ", ".join(f"{k}: {v} instead of {known[k]}" for k, v in list(short.items())[:5]), short_pubs=short)
    cm = {c["name"]: c for c in manifest["circuits"]}
    per = {nm: circuit_metrics(by[nm], c["decoder"], c["opt_clbit_indices"]) for nm, c in cm.items()}
    pc = [per[f"c_r4__i{s}"]["p_opt_raw"] for s in insts]
    pd = [per[f"d_r4__i{s}"]["p_opt_raw"] for s in insts]
    d = [a - b for a, b in zip(pc, pd)]
    m = sum(d) / N
    sd = math.sqrt(sum((v - m) ** 2 for v in d) / (N - 1))
    se = sd / math.sqrt(N)
    from scipy.stats import t as tdist
    t = m / se if se > 0 else (math.inf if m > 0 else (-math.inf if m < 0 else 0.0))
    p = float(2 * tdist.sf(abs(t), N - 1)) if math.isfinite(t) else (0.0 if m != 0 else 1.0)
    tc = float(tdist.ppf(0.975, N - 1))
    rej = p <= float(pred["decision_rules"]["alpha"])
    verdict = V_KM if rej and m > 0 else (V_PEN if rej and m < 0 else V_NONE)
    test = dict(mean=m, sd=sd, se=se, t=t, p=p, df=N - 1, ci95=[m - tc * se, m + tc * se], n_pos=sum(1 for v in d if v > 0), n_neg=sum(1 for v in d if v < 0),
                rejected=rej, verdict=verdict)
    if verdict == V_NONE:
        test["szoveg"] = NOT_SIG.replace("X pont", fmt(m)).replace("P)", f"{p:.3f})".replace(".", ","))
    summ = pred.get("summary", {})
    desc = {}
    for arm, vals in (("c_r4", pc), ("d_r4", pd)):
        rows = [per[f"{arm}__i{s}"] for s in insts]
        mr = sum(vals) / N
        pm = summ.get(arm, {}).get("mean_raw")
        pi = [pred["per_circuit"][f"{arm}__i{s}"]["M1"]["p_opt_raw"] for s in insts]
        desc[arm] = dict(mean_raw=mr, mean_valid=sum(x["valid"] for x in rows) / N, mean_post=sum(x["p_opt_post"] for x in rows) / N,
                         hw_over_m1=(mr / pm) if pm else None, pred_mean_raw=pm, pred_mean_valid=summ.get(arm, {}).get("mean_valid"),
                         corr_with_pred=pearson(vals, pi))
    desc["ratio_c_over_d"] = desc["c_r4"]["mean_raw"] / desc["d_r4"]["mean_raw"] if desc["d_r4"]["mean_raw"] > 0 else None
    pdm = summ.get("delta", {})
    desc["delta_vs_prediction"] = dict(measured=m, predicted=pdm.get("mean"), predicted_sd_incl_shot=pdm.get("sd_incl_shot"), measured_sd=sd,
                                       z_vs_pred=((m - pdm["mean"]) / se) if pdm.get("mean") is not None and se > 0 else None)
    an = per.get(ANCHOR)
    if an:
        desc["anchor_c8_1013"] = dict(raw=an["p_opt_raw"], valid=an["valid"], earlier=ANCHOR_EARLIER,
                                      pred_raw=pred["per_circuit"].get(ANCHOR, {}).get("M1", {}).get("p_opt_raw"))
    desc["spam"] = spam_report(by, manifest)
    desc["kieg"] = kieg_report(test, pred)
    return dict(verdict=verdict, test=test, descriptive=desc, per_circuit=per)


def _load(a):
    h = check_hashes(a.manifest, a.pred)
    return h, json.load(open(a.manifest, encoding="utf-8")), json.load(open(a.pred, encoding="utf-8"))


# ----------------------------------------------------------------------------------------------
def synth(man, qc, qd, rng, full_dists=None, tags=None, pred_hash=None):
    """synthetic counts json. qc/qd: {seed: P(opt)} two-key binomial model (opt key / zero key), or full_dists (multinomial from npz)."""
    import numpy as np
    pubs = []
    by = {c["name"]: c for c in man["circuits"]}
    for p in man["pubs"]:
        n = p["shots"]
        nm = p["circuit"]
        if nm.startswith("spam"):
            pubs.append(dict(circuit=nm, shots=n, role="spam", counts={("0" if nm.endswith("zeros") else "1") * 12: n}))
            continue
        c = by[nm]
        if full_dists is not None:
            pv = full_dists[nm].astype(float)
            pv /= pv.sum()
            dr = rng.multinomial(n, pv)
            width = c["n_clbits"]
            counts = {format(i, f"0{width}b"): int(k) for i, k in enumerate(dr) if k}
        else:
            q = qc[c["instance"]] if c["arm"] == "c_r4" else qd[c["instance"]] if c["arm"] == "d_r4" else 0.1
            q = min(max(q, 0.0), 1.0)
            k = int(rng.binomial(n, q))
            counts = {format(c["opt_clbit_indices"][0], f"0{c['n_clbits']}b"): k, format(0, f"0{c['n_clbits']}b"): n - k}
        pubs.append(dict(circuit=nm, shots=n, role=p["role"], counts=counts))
    return dict(job_id="synthetic", job_tags=tags, backend=BACKEND, problems=[], pubs=pubs)


def run_selftest():
    import copy
    import numpy as np
    man = json.load(open(os.path.join(HERE, "circuits_manifest_tm1.json"), encoding="utf-8"))
    pj = os.path.join(HERE, "predictions_tm1.json")
    pred = json.load(open(pj, encoding="utf-8"))
    h = check_hashes(os.path.join(HERE, "circuits_manifest_tm1.json"), pj)
    tags = job_tags_for(h)
    insts = man["instances"]
    pr = pred["per_circuit"]
    pc = {s: pr[f"c_r4__i{s}"]["M1"]["p_opt_raw"] for s in insts}
    pd = {s: pr[f"d_r4__i{s}"]["M1"]["p_opt_raw"] for s in insts}
    base_common = {s: (pc[s] + pd[s]) / 2 for s in insts}
    dz = np.load(os.path.join(HERE, "distributions_tm1.npz"))
    rep = {"prediction_hash": h, "n_instances": len(insts), "shots": man["shots_per_arm_instance"]}

    def ev(cj):
        return evaluate(cj, man, pred, expect_tags=tags)

    # 1) synthetic from the predicted full distributions (plausible outcome)
    rng = np.random.default_rng(zlib.crc32(b"tm1-synth"))
    r = ev(synth(man, None, None, rng, full_dists=dz, tags=tags))
    t = r["test"]
    pm = pred["summary"]["delta"]["mean"]
    z = (t["mean"] - pm) / t["se"]
    rep["from_predictions"] = dict(verdict=r["verdict"], mean=t["mean"], p=t["p"], predicted_mean=pm, z_vs_pred=z,
                                   desc={k: r["descriptive"][k] for k in ("c_r4", "d_r4")})
    assert abs(z) < 4, z
    # 2) injected shifts; 3) null; repeated over seeds
    def scen(shift, label, reps):
        out = []
        for sd in range(reps):
            rg = np.random.default_rng(zlib.crc32(f"tm1-{label}-{sd}".encode()))
            if label == "null":
                qc, qd = base_common, base_common
            else:
                qc = {s: pc[s] + (shift if shift > 0 else 0.0) for s in insts}
                qd = {s: pd[s] + (-shift if shift < 0 else 0.0) for s in insts}
            rr = ev(synth(man, qc, qd, rg, tags=tags))
            out.append((rr["verdict"], rr["test"]["mean"], rr["test"]["p"]))
        return out
    for label, shift, want in (("km_plus_0.5pt", 0.005, V_KM), ("pen_plus_0.5pt", -0.005, V_PEN)):
        o = scen(shift, label, 10)
        frac = sum(v == want for v, _, _ in o) / len(o)
        rep[label] = dict(want=want, fraction=frac, verdicts=[v for v, _, _ in o], means=[m for _, m, _ in o])
        assert frac >= 0.8, (label, frac)
    # sentence check: Delta_hat ~ 0 -> sentence present; Delta_hat = +0.5 pt -> absent.
    # The true Delta_i spread is the planned between-instance SD (0.708 pt), so the CI width is the planned ~0.4 pt.
    def spread_scen(sd, shift, tag):
        rg = np.random.default_rng(zlib.crc32(f"tm1-{tag}-{sd}".encode()))
        z = rg.normal(0.0, 0.00708, len(insts))
        qc = {s: max(base_common[s] + z[i] / 2 + shift / 2, 0.0) for i, s in enumerate(insts)}
        qd = {s: max(base_common[s] - z[i] / 2 - shift / 2, 0.0) for i, s in enumerate(insts)}
        return ev(synth(man, qc, qd, rg, tags=tags))
    sent, absent = [], []
    for sd in range(400):
        rr = spread_scen(sd, 0.0, "sent0")
        if abs(rr["test"]["mean"]) < 0.0004:
            sent.append((rr["test"]["mean"], rr["descriptive"]["kieg"]))
            if len(sent) >= 3:
                break
    assert len(sent) == 3 and all(k["sentence"] == "„" + SIGN_SENTENCE + "”" for _, k in sent), sent
    n_cov = 0
    n0 = 60
    for sd in range(n0):
        n_cov += spread_scen(sd, 0.0, "sentfrac")["descriptive"]["kieg"]["ci_covers_necessity_band"]
    for sd in range(5):
        rr = spread_scen(sd, 0.005, "sent05")
        k = rr["descriptive"]["kieg"]
        absent.append((rr["test"]["mean"], k))
        assert k["sentence"] is None and not k["ci_covers_necessity_band"] and rr["verdict"] == V_KM, (rr["test"]["mean"], k)
    rep["sign_sentence"] = dict(delta0=[dict(mean_pt=100 * m, ci_pt=k["ci95_pt"], sentence=k["sentence"]) for m, k in sent],
                                fraction_covering_band_at_true_delta0=n_cov / n0,
                                delta_plus_0_5pt=[dict(mean_pt=100 * m, ci_pt=k["ci95_pt"], sentence=k["sentence"], contains_024=k["ci_contains_curve_024"],
                                                       contains_035=k["ci_contains_curve_035"]) for m, k in absent])
    o = scen(0.0, "null", 40)
    frac = sum(v == V_NONE for v, _, _ in o) / len(o)
    rep["null"] = dict(want=V_NONE, fraction=frac, n_seeds=len(o), false_positive_rate=1 - frac)
    assert frac >= 0.85, frac
    # 4) partial job: one pub short by 16 shots -> nincs adat
    rg = np.random.default_rng(1)
    cj = synth(man, pc, pd, rg, tags=tags)
    k = next(i for i, p in enumerate(cj["pubs"]) if p["role"] == "arm")
    key = max(cj["pubs"][k]["counts"], key=cj["pubs"][k]["counts"].get)
    cj["pubs"][k]["counts"][key] -= 16
    r = ev(cj)
    rep["partial_pub_16_short"] = dict(verdict=r["verdict"], reason=r.get("reason"))
    assert r["verdict"] == V_NODATA
    # 5) refusals
    stops = {}

    def expect_stop(tag, fn):
        try:
            fn()
        except SystemExit as e:
            stops[tag] = str(e)[:160]
            return
        raise AssertionError("did not refuse: " + tag)
    base = synth(man, pc, pd, np.random.default_rng(2), tags=tags)
    bt = copy.deepcopy(base); bt["job_tags"] = [TAG, "psha_a_" + "0" * 32, "psha_b_" + "0" * 32]
    expect_stop("wrong job tag (wrong predictions hash)", lambda: ev(bt))
    bt2 = copy.deepcopy(base); bt2["job_tags"] = ["d2d_other"] + tags[1:]
    expect_stop("wrong job tag (tag name)", lambda: ev(bt2))
    bp = copy.deepcopy(base); bp["pubs"] = bp["pubs"][:-1]
    expect_stop("wrong pub count (one missing)", lambda: ev(bp))
    bq = copy.deepcopy(base); bq["pubs"].append(copy.deepcopy(bq["pubs"][5]))
    expect_stop("wrong pub count (one extra, duplicate)", lambda: ev(bq))
    bu = copy.deepcopy(base); bu["pubs"][7]["circuit"] = "unknown_pub"
    expect_stop("unknown pub", lambda: ev(bu))
    bpr = copy.deepcopy(base); bpr["problems"] = ["x"]
    expect_stop("non-empty problems", lambda: ev(bpr))
    bnp = copy.deepcopy(base); del bnp["problems"]
    expect_stop("missing problems key", lambda: ev(bnp))
    bb = copy.deepcopy(base); bb["backend"] = "ibm_other"
    expect_stop("wrong backend", lambda: ev(bb))
    import shutil
    tmpd = os.path.join(HERE, "_selftest_tmp")
    os.makedirs(tmpd, exist_ok=True)
    shutil.copyfile(pj, os.path.join(tmpd, "predictions_tm1.json"))
    with open(os.path.join(tmpd, "predictions_tm1.sha256"), "w") as f:
        f.write("0" * 64 + "  predictions_tm1.json\n")
    expect_stop("wrong predictions hash", lambda: check_hashes(os.path.join(HERE, "circuits_manifest_tm1.json"), os.path.join(tmpd, "predictions_tm1.json")))
    shutil.rmtree(tmpd)
    rep["refusals"] = stops
    with open(os.path.join(HERE, "selftest_tm1.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, indent=1, ensure_ascii=False, default=float)
    print(json.dumps({k: v for k, v in rep.items() if k not in ("from_predictions",)}, ensure_ascii=False, indent=1, default=float)[:3500])
    print("from_predictions:", rep["from_predictions"]["verdict"], f"mean {100*rep['from_predictions']['mean']:.3f} pt vs predicted {100*pm:.3f} pt (z={z:.2f})")
    print("SELFTEST tm1 OK")


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("counts", nargs="?")
    ap.add_argument("--out", default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--manifest", default=os.path.join(HERE, "circuits_manifest_tm1.json"))
    ap.add_argument("--pred", default=os.path.join(HERE, "predictions_tm1.json"))
    a = ap.parse_args()
    if a.selftest:
        run_selftest()
        return
    if not a.counts:
        ap.error("counts file required (or --selftest)")
    h, man, pred = _load(a)
    print(f"hash check OK: predictions_tm1 {h[:16]}...")
    res = evaluate(json.load(open(a.counts, encoding="utf-8")), man, pred, expect_tags=job_tags_for(h))
    if res["verdict"] == V_NODATA:
        print("VERDICT:", V_NODATA, "-", res["reason"])
    else:
        t = res["test"]
        print(f"Delta = P_c - P_d: {fmt(t['mean'])}, sd {fmt(t['sd'])}, 95% [{fmt(t['ci95'][0])}; {fmt(t['ci95'][1])}], t = {t['t']:.3f}, "
              f"p = {t['p']:.4g} -> {res['verdict']} ({t['n_pos']} instances with Delta > 0)")
        if "szoveg" in t:
            print("    " + t["szoveg"])
        k = res["descriptive"]["kieg"]
        print(f"[leíró, a döntésen kívül] átlag Δ {k['mean_delta_pt']:.3f} pont, 95% CI [{k['ci95_pt'][0]:.3f}; {k['ci95_pt'][1]:.3f}]; "
              f"az M1 Δ-átlaga {k['m1_mean_delta_pt']:.3f} pont; a CI tartalmazza: 0 (M1) {k['ci_contains_zero_M1']}, +0,24 {k['ci_contains_curve_024']}, "
              f"+0,35 {k['ci_contains_curve_035']}; lefedi a [-0,13; +0,11] sávot: {k['ci_covers_necessity_band']}")
        if k["sentence"]:
            print(k["sentence"])
        print("descriptive:", json.dumps(res["descriptive"], ensure_ascii=False, default=float))
    if a.out:
        json.dump(res, open(a.out, "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=float)
        print("saved:", a.out)


if __name__ == "__main__":
    main()
