#!/usr/bin/env python
"""selftest_m3gep.py: synthetic-counts self test of eval_m3.py (5/4/1/0 complete jobs, one broken job, hash/guard behaviour) on a TINY scratch package.
  python selftest_m3gep.py --dir SCRATCH_DIR      (SCRATCH_DIR/smoke must hold the finished `pkg_m3.py --smoke` package; run it first - it is the only heavy step)
Everything is written into SCRATCH_DIR only. The synthetic 5-job package aliases the smoke circuits' predicted distributions (the evaluator needs no qpy).
Checks: pkg --smoke package: run_ibm_m3.py --verify / --dry-run (FakeKingston), submit refused (smoke config); synthetic package: hash checks, 5/4/1/0 complete jobs,
broken jobs (tags, pubs, shots, problems, backend, job_id), result file always written, reading-rule branches, null rejection rate, injected effect,
submission-record-without-counts refusal, eval self-hash refusal.
"""
import copy
import json
import os
import shutil
import subprocess
import sys
import zlib

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import eval_m3 as EVH  # noqa: E402   (only for the shared pure functions; the package copy is the one under test)


def sha(p):
    with open(p, "rb") as f:
        import hashlib
        return hashlib.sha256(f.read()).hexdigest()


def run(cmd, cwd, ok=True):
    r = subprocess.run([sys.executable, "-B"] + cmd, cwd=cwd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if ok and r.returncode != 0:
        raise AssertionError(f"{cmd} failed ({r.returncode}):\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    return r


def load_eval(d):
    import importlib.util
    spec = importlib.util.spec_from_file_location("eval_m3_pkg", os.path.join(d, "eval_m3.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def make_synth_package(smoke, d, J=5, n_per=12):
    """5 jobs x n_per instances; distributions aliased (cyclic) from the smoke package; config / manifest / predictions / hashes consistent"""
    os.makedirs(d, exist_ok=True)
    for f in ("eval_m3.py", "run_ibm_m3.py", "pkg_m3.py"):
        shutil.copyfile(os.path.join(HERE, f), os.path.join(d, f))
    man0 = json.load(open(os.path.join(smoke, "circuits_manifest_m3.json"), encoding="utf-8"))
    pred0 = json.load(open(os.path.join(smoke, "predictions_m3.json"), encoding="utf-8"))
    dz0 = np.load(os.path.join(smoke, "distributions_m3.npz"))
    cfg = json.load(open(os.path.join(smoke, "m3gep_config.json"), encoding="utf-8"))
    cfg.update(jobs=[chr(65 + k) for k in range(J)], n_per_job=n_per, tag="d2d_m3_synth")
    json.dump(cfg, open(os.path.join(d, "m3gep_config.json"), "w", encoding="utf-8"), indent=1)
    base = {}
    for c in man0["circuits"]:
        if c["role"] in ("A", "B"):
            base.setdefault(c["role"], []).append(c)
    anchor = [c for c in man0["circuits"] if c["name"] == "c8_r3__i1013"][0]
    circuits, per, dists, jobs = [anchor], {anchor["name"]: pred0["per_circuit"][anchor["name"]]}, {anchor["name"]: dz0[anchor["name"]]}, {}
    k = 0
    for ji, j in enumerate(cfg["jobs"]):
        seeds, order = [], {}
        pubs = [dict(circuit="spam12_zeros", role="spam", shots=512), dict(circuit="spam12_ones", role="spam", shots=512), dict(circuit="c8_r3__i1013", role="anchor", shots=512)]
        for i in range(n_per):
            s = 900000 + k
            k += 1
            seeds.append(s)
            roles = ["A", "B"] if i % 2 == 0 else ["B", "A"]
            order[str(s)] = roles
            for role in ("A", "B"):
                src = base[role][s % len(base[role])]
                nm = f"SYN_{role}_i{s}"
                cc = dict(src, name=nm, instance=s, seed=s, job=j, qpy_file=f"qpy/{nm}.qpy", qpy_sha256="0" * 64)
                circuits.append(cc)
                per[nm] = dict(pred0["per_circuit"][src["name"]], qpy_sha256="0" * 64)
                dists[nm] = dz0[src["name"]]
            for role in roles:
                pubs.append(dict(circuit=f"SYN_{role}_i{s}", role="arm", shots=man0["shots_per_arm_instance"], arm_role=role, seed=s))
        jobs[j] = dict(pubs=pubs, n_pubs=len(pubs), total_shots=sum(p["shots"] for p in pubs), instances=seeds, arm_order=order, tag=f"d2d_m3_synth_{j}", billed_estimate_s=20.0)
    man = dict(man0, tag="d2d_m3_synth", jobs=jobs, circuits=circuits, config=cfg)
    json.dump(man, open(os.path.join(d, "circuits_manifest_m3.json"), "w", encoding="utf-8"))
    np.savez_compressed(os.path.join(d, "distributions_m3.npz"), **dists)
    seeds_all = [s for j in cfg["jobs"] for s in jobs[j]["instances"]]
    idx = EVH.circuit_index(man)
    Mb = {r: float(np.mean([per[idx[(r, s)]]["M1"]["p_opt_raw"] for s in seeds_all])) for r in ("A", "B")}
    pred = dict(pred0, per_circuit=per, summary=dict(pred0["summary"], Mbar_M1=Mb), jobs={j: dict(instances=jobs[j]["instances"]) for j in jobs})
    pred["hashes"] = {"circuits_manifest_m3.json": sha(os.path.join(d, "circuits_manifest_m3.json")), "m3gep_config.json": sha(os.path.join(d, "m3gep_config.json")),
                      "eval_m3.py": sha(os.path.join(d, "eval_m3.py"))}
    pred["decision_rules"] = dict(pred0["decision_rules"], jobs=cfg["jobs"])
    json.dump(pred, open(os.path.join(d, "predictions_m3.json"), "w", encoding="utf-8"))
    open(os.path.join(d, "predictions_m3.sha256"), "w").write(f"{sha(os.path.join(d, 'predictions_m3.json'))}  predictions_m3.json\n")
    return man, pred


def synth_counts(man, j, rng, qmap=None, dists=None, tags=None, backend=None):
    pubs = []
    by = {c["name"]: c for c in man["circuits"]}
    for p in man["jobs"][j]["pubs"]:
        n, nm = p["shots"], p["circuit"]
        if nm.startswith("spam"):
            pubs.append(dict(circuit=nm, shots=n, role="spam", counts={("0" if nm.endswith("zeros") else "1") * 12: n}))
            continue
        c = by[nm]
        pv = dists[nm].astype(float)
        if qmap and qmap.get(c["role"], 1.0) != 1.0:           # scale the optimal mass of that arm (hardware loses/gains P(opt)); the rest is renormalised
            f = qmap[c["role"]]
            opt = np.zeros(len(pv), bool)
            opt[c["opt_clbit_indices"]] = True
            po = min(pv[opt].sum() * f, 0.999)
            pv = np.where(opt, pv * (po / pv[opt].sum()), pv * ((1 - po) / pv[~opt].sum()))
        pv /= pv.sum()
        dr = rng.multinomial(n, pv)
        w = c["n_clbits"]
        pubs.append(dict(circuit=nm, shots=n, role=p["role"], counts={format(i, f"0{w}b"): int(k) for i, k in enumerate(dr) if k}))
    return dict(job_id="synthetic_" + j, job_tags=tags, backend=backend or man["backend"], problems=[], pubs=pubs)


def main():
    import argparse
    for st in (sys.stdout, sys.stderr):
        st.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    a = ap.parse_args()
    root = os.path.abspath(a.dir)
    smoke = os.path.join(root, "smoke")
    assert os.path.isfile(os.path.join(smoke, "predictions_m3.json")), "run `pkg_m3.py --smoke DIR/smoke` first"
    rep = {}
    # --- 1) the smoke package: verify, dry-run, submit refused
    r = run(["run_ibm_m3.py", "--verify"], smoke)
    rep["smoke_verify"] = r.stdout.strip().splitlines()[-1][:120]
    r = run(["run_ibm_m3.py", "--dry-run", "A"], smoke)
    assert "nincs probléma" in r.stdout, r.stdout[-1500:]
    rep["smoke_dry_run"] = "ok (FakeKingston)"
    r = run(["run_ibm_m3.py", "--submit", "A", "--max-exec", "20", "--yes", "--account", "uj"], smoke, ok=False)
    assert r.returncode != 0 and "smoke" in (r.stdout + r.stderr), (r.stdout, r.stderr)
    assert not os.path.exists(os.path.join(smoke, "runs")), "a refused submit must leave no runs/ files"
    r = run(["run_ibm_m3.py", "--submit", "A", "--yes", "--account", "uj"], smoke, ok=False)
    assert r.returncode != 0, "--max-exec is required"
    rep["smoke_submit_refused"] = True
    # tamper test: a changed package file must fail --verify
    tq = [f for f in os.listdir(os.path.join(smoke, "qpy")) if f.startswith("T2_3") or f.startswith("T")][0]
    pth = os.path.join(smoke, "qpy", tq)
    bak = open(pth, "rb").read()
    open(pth, "ab").write(b"x")
    r = run(["run_ibm_m3.py", "--verify"], smoke, ok=False)
    open(pth, "wb").write(bak)
    assert r.returncode != 0
    run(["run_ibm_m3.py", "--verify"], smoke)
    rep["tamper_detected"] = True
    # --- 2) synthetic 5-job package
    d = os.path.join(root, "synth")
    if os.path.exists(d):
        shutil.rmtree(d)
    man, pred = make_synth_package(smoke, d)
    EV = load_eval(d)
    h = EV.check_hashes(os.path.join(d, "circuits_manifest_m3.json"), os.path.join(d, "predictions_m3.json"), check_self=False)
    jobs = list(man["jobs"])
    dz = dict(np.load(os.path.join(d, "distributions_m3.npz")))
    tags = {j: EV.job_tags_for(h, j, man["tag"]) for j in jobs}
    kind = pred["decision_rules"]["reading_kind"]

    def mk(rng, qmap=None, js=None):
        return {j: synth_counts(man, j, rng, qmap, dz, tags[j]) for j in (js or jobs)}

    def ev(cjs, sub=None):
        return EV.evaluate(cjs, man, pred, h, sub)
    # reading rule, deterministic
    T = lambda est, lo, hi, rej: dict(est=est, ci95=[lo, hi], rejected=rej)       # noqa: E731
    assert EV.reading(T(-0.3, -0.4, -0.2, True), kind)[0] == "yes"
    assert EV.reading(T(0.0, -0.05, 0.05, False), kind) == ("none", EV.reading_sentences(kind)["none"])
    assert EV.reading(T(-0.08, -0.25, 0.09, False), kind)[0] == "uninformative"
    assert EV.reading(T(0.2, 0.1, 0.3, True), kind) == ("positive", EV.reading_sentences(kind)["positive"])
    assert EV.reading(T(-0.3, -0.4, -0.2, True), "A")[1] == "van M1-en felüli az A kar M1-relatív többletvesztesége az m = 3-as áramkörön"
    rep["reading_rule"] = "ok"
    # all 5 complete, hardware = frozen M1 (shot noise only)
    ok = mk(np.random.default_rng(zlib.crc32(b"m3-synth")))
    r5 = ev(ok)
    assert r5["branch"] == EV.BR_VERDICT and r5["used_jobs"] == jobs and abs(r5["primary"]["est"]) <= 4 * r5["primary"]["se"], r5["primary"]
    rep["five_jobs"] = dict(Z=r5["primary"]["est"], se=r5["primary"]["se"], ci=r5["primary"]["ci95"], reading=r5["reading"]["label"])
    assert len(EV.summary_lines(r5)) > 8
    # null rate (hardware = M1 + shot noise): false rejections of the primary Z test
    nrej, nrep = 0, 40
    for sd in range(nrep):
        rr = ev(mk(np.random.default_rng(zlib.crc32(f"null-{sd}".encode()))))
        nrej += int(rr["primary"]["rejected"])
    rep["null"] = dict(n=nrep, false_rejections=nrej)
    assert nrej <= 6, nrej
    # injected effect: arm A loses 40% of its optimal mass -> significantly < 0 -> "yes"
    r3 = ev(mk(np.random.default_rng(3), {"A": 0.6}))
    assert r3["primary"]["rejected"] and r3["primary"]["est"] < 0 and r3["reading"]["label"] == "yes" and r3["verdict"] == "szignifikánsan < 0", r3["primary"]
    rep["injected_A_0.6"] = dict(Z=r3["primary"]["est"], reading=r3["reading"]["sentence"])
    # 4 / 1 / 0 complete jobs and corrupted jobs
    last = jobs[-1]
    bshort = copy.deepcopy(ok[last])
    k = next(i for i, p in enumerate(bshort["pubs"]) if p["role"] == "arm")
    key = max(bshort["pubs"][k]["counts"], key=bshort["pubs"][k]["counts"].get)
    bshort["pubs"][k]["counts"][key] -= 16
    r4 = ev({**ok, last: bshort})
    assert r4["used_jobs"] == jobs[:-1] and last in r4["excluded_jobs"] and r4["branch"] == EV.BR_VERDICT
    r1 = ev({jobs[0]: ok[jobs[0]], jobs[1]: bshort})
    assert r1["branch"] == EV.V_ONE and r1["verdict"] is None and r1["job"] == jobs[0] and "reading" not in r1 and "ci95" in r1["primary"]
    assert len(EV.summary_lines(r1)) > 3
    r0 = ev({})
    assert r0["verdict"] == EV.V_NODATA and len(EV.summary_lines(r0)) >= 2
    assert ev({jobs[0]: bshort})["verdict"] == EV.V_NODATA
    rep["branches"] = dict(five=r5["branch"], four=dict(used=r4["used_jobs"], reading=r4["reading"]["label"]), one=dict(branch=r1["branch"], Z=r1["primary"]["est"]), none=r0["verdict"])
    stops = {}

    def bad(tag, mutate, keytxt):
        b = copy.deepcopy(ok[last])
        mutate(b)
        rr = ev({**ok, last: b})
        assert not rr["job_status"][last]["complete"] and rr["used_jobs"] == jobs[:-1], tag
        assert any(keytxt in x for x in rr["job_status"][last]["reasons"]), (tag, rr["job_status"][last]["reasons"])
        stops[tag] = rr["job_status"][last]["reasons"][0][:120]
    bad("wrong job tag (hash)", lambda b: b.update(job_tags=[man["tag"], f"{man['tag']}_{last}", "psha_a_" + "0" * 32, "psha_b_" + "0" * 32]), "job tags")
    bad("swapped job letters", lambda b: b.update(job_tags=tags[jobs[0]]), "job tags")
    bad("missing pub", lambda b: b.update(pubs=b["pubs"][:-1]), "pubs instead of")
    bad("duplicate pub", lambda b: b["pubs"].append(copy.deepcopy(b["pubs"][5])), "duplicate pub")
    bad("unknown pub", lambda b: b["pubs"][7].update(circuit="unknown_pub"), "unknown pub")
    bad("non-empty problems", lambda b: b.update(problems=["x"]), "fetch problems")
    bad("missing problems key", lambda b: b.pop("problems"), "'problems'")
    bad("wrong backend", lambda b: b.update(backend="ibm_other"), "backend")
    rj = ev(ok, {last: "OTHER_JOB_ID"})
    assert last in rj["excluded_jobs"] and any("job_id" in x for x in rj["job_status"][last]["reasons"])
    assert ev(ok, {last: "synthetic_" + last})["used_jobs"] == jobs
    rep["refusals"] = stops
    # --- 3) CLI: the result file is always written; submission record without counts is refused; self-hash refusal
    cd = os.path.join(d, "cli")
    os.makedirs(cd, exist_ok=True)
    paths = []
    for j in jobs[:4] + [jobs[4]]:
        p = os.path.join(cd, f"counts_{j}.json")
        json.dump(ok[j] if j != jobs[4] else bshort, open(p, "w"))
        paths.append(f"{j}={p}")
    outp = os.path.join(d, "eredmeny_m3gep.json")
    r = run(["eval_m3.py", "--out", outp] + sum([["--counts", x] for x in paths], []), d)
    res = json.load(open(outp, encoding="utf-8"))
    assert res["branch"] == EV.BR_VERDICT and res["used_jobs"] == jobs[:4] and res["osszefoglalo"], res.keys()
    assert "Z̄" in r.stdout
    rep["cli_four_jobs"] = res["reading"]["sentence"]
    os.remove(outp)
    r = run(["eval_m3.py", "--out", outp], d)                                       # no counts at all -> nincs adat, file written
    assert json.load(open(outp, encoding="utf-8"))["verdict"] == EV.V_NODATA
    os.makedirs(os.path.join(d, "runs", "submit_B_x"), exist_ok=True)
    json.dump(dict(job="B", job_id="J123"), open(os.path.join(d, "runs", "submit_B_x", "submission.json"), "w"))
    os.remove(outp)
    r = run(["eval_m3.py", "--out", outp, "--counts", f"A={os.path.join(cd, 'counts_A.json')}"], d, ok=False)
    assert r.returncode != 0 and "submission record" in (r.stdout + r.stderr) and not os.path.exists(outp)
    shutil.rmtree(os.path.join(d, "runs"))
    open(os.path.join(d, "eval_m3.py"), "a").write("\n# tampered\n")
    r = run(["eval_m3.py", "--out", outp], d, ok=False)
    assert r.returncode != 0 and "own SHA-256" in (r.stdout + r.stderr)
    rep["cli_guards"] = "ok"
    json.dump(rep, open(os.path.join(root, "selftest_m3gep_scratch.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=float)
    print(json.dumps(rep, indent=1, ensure_ascii=False, default=float))
    print("SELFTEST m3gep OK")


if __name__ == "__main__":
    main()
