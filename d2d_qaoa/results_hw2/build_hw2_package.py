#!/usr/bin/env python
"""Builds the run-2 hardware package in results_hw2/hw/ (logical QPY files, package_meta.json, run_ibm_hw2.py copied from
d2d_hw2_template.py, dry_run.txt, selftest.txt). LOCAL ONLY: nothing is authenticated or submitted.

    python results_hw2/build_hw2_package.py            # build + dry run + self-test
    python results_hw2/build_hw2_package.py --no-test  # build + dry run only

Content (see the docstring of d2d_hw2_template.py for the arms):
  12 qubits: the 5 run-1 test instances x {cp_seq r=1,2,3,4,6; pen r=3,6; w_only; gamma0; wrong-sign r=3} on the v3 pinned
             ring and layout (results_v3/hw_layout.json, read only), 5 SPAM circuits, 2 W + delay circuits.
  15 qubits: the first 5 v3 15-qubit test instances x {cp_seq r=2,3; wrong-sign r=3; w_only} + 2 SPAM circuits on a pinned
             connected 15-qubit region. Heavy-hex has no 15-ring, so the candidates are "a 12-ring + 3 attached qubits".
             Region rule (deterministic): (1) rank all candidates by the nominal-circuit calibration score
             (run_ibm_hw2.region_score) on FakeKingston carrying the calibration saved with the run-1 job;
             (2) for the best N1 candidates transpile the reference circuit (selection instance, cp_seq r=2, free layout
             inside the region) and estimate log-fidelity = sum over its CZ gates of log(1 - e_cz) + sum_q log(1 - readout);
             (3) the best estimate is pinned, the next best from other rings are kept as fallbacks; each stored region
             gets its own layout from d2d_v3.choose_layout on the same selection-instance reference circuit.
"""
import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import time
import warnings

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
V3OUT = os.path.join(ROOT, "results_v3")
HW = os.path.join(HERE, "hw")
RUN1 = os.path.join(V3OUT, "hw", "runs", "submit_20261118_162738")
sys.path.insert(0, ROOT)
import importlib.util  # noqa: E402

import numpy as np  # noqa: E402

import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402
from d2d_noise_model import calibrated_fake  # noqa: E402

SEEDS12 = [1013, 1016, 1019, 1020, 1021]                      # the run-1 instances
CONF12 = [("cp_seq", 1), ("cp_seq", 2), ("cp_seq", 3), ("cp_seq", 4), ("cp_seq", 6), ("pen", 3), ("pen", 6),
          ("w_only", 0), ("gamma0_cp_seq", 1), ("wrong_cp_seq", 3)]
CONF_ARMS = [("cp_seq", 3), ("gamma0_cp_seq", 1), ("w_only", 0)]
CONF15 = [("cp_seq", 2), ("cp_seq", 3), ("wrong_cp_seq", 3), ("w_only", 0)]
N15 = 5
SHOTS12, SHOTS15 = 2048, 4096
N1, N_STORE = 60, 6
OPT_A = dict(dd=False, dd_sequence=None, twirling=True)


def log(*a):
    print(*a, flush=True)


def load_runner():
    spec = importlib.util.spec_from_file_location("run_ibm_hw2_template", os.path.join(ROOT, "d2d_hw2_template.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def spam_circuit(n, bits):
    from qiskit import QuantumCircuit
    qc = QuantumCircuit(n)
    for i, b in enumerate(bits):
        if b:
            qc.x(i)
    qc.measure_all()
    return qc


def choose_region15(R, tgt, ref):
    """See the module docstring. Returns (list of stored candidates, log dict)."""
    edges = R.coupling_edges(tgt)
    adj = {}
    for a, b in edges:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    cands = {}
    for ring in R.find_rings(edges, 12):
        def rec(cur, added):
            if len(added) == 3:
                cands.setdefault(frozenset(cur), (ring, sorted(added)))
                return
            for q in sorted(set().union(*[adj[x] for x in cur]) - cur):
                rec(cur | {q}, added | {q})
        rec(set(ring), frozenset())
    scored = []
    for key, (ring, ext) in cands.items():
        qs = list(ring) + ext
        s, det = R.region_score(tgt, qs, edges)
        if s > -math.inf:
            scored.append((s, qs, ring, det))
    scored.sort(key=lambda x: (-x[0], x[1]))
    log(f"15-qubit candidates (12-ring + 3 attached qubits): {len(cands)}, usable {len(scored)}; stage 2 on the best {N1}")
    stage2 = []
    for s, qs, ring, det in scored[:N1]:
        t15 = R.region_target(tgt, qs)
        best = None
        for sd in range(6):
            t = V3.transpile_pinned(ref, t15, None, sd)
            cz = int(t.count_ops().get("cz", 0))
            if best is None or cz < best[0]:
                best = (cz, t)
        lf = 0.0
        for ci in best[1].data:
            if ci.operation.name == "cz":
                a, b = (qs[best[1].find_bit(q).index] for q in ci.qubits)
                lf += math.log(1 - R._cz_err(tgt, a, b))
        lf += sum(math.log(1 - tgt["measure"][(q,)].error) for q in qs)
        stage2.append(dict(qubits=qs, ring=ring, nominal_score=s, ref_cz_free=best[0], est_logF=lf, detail=det))
    stage2.sort(key=lambda x: (-x["est_logF"], x["qubits"]))
    chosen, rings_used = [stage2[0]], [sorted(stage2[0]["ring"])]
    for c in stage2[1:]:
        if len(chosen) >= N_STORE:
            break
        if sorted(c["ring"]) not in rings_used:              # fallbacks come from other rings
            chosen.append(c)
            rings_used.append(sorted(c["ring"]))
    for c in chosen:
        t15 = R.region_target(tgt, c["qubits"])
        lay, info = V3.choose_layout(t15, [ref], seeds=range(12))
        c["layout"] = lay
        c["layout_choice"] = info
        log(f"  region {c['qubits']}: est. logF {c['est_logF']:.3f}, nominal score {c['nominal_score']:.3f}, free CZ {c['ref_cz_free']}, "
            f"pinned-layout CZ {info['pinned_cz']}")
    return chosen, dict(n_candidates=len(cands), n_usable=len(scored), n_stage2=len(stage2),
                        stage2_best=[dict(qubits=x["qubits"], est_logF=x["est_logF"], ref_cz_free=x["ref_cz_free"]) for x in stage2[:10]],
                        ref_cz_free_range=[min(x["ref_cz_free"] for x in stage2), max(x["ref_cz_free"] for x in stage2)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-test", action="store_true")
    args = ap.parse_args()
    R0 = load_runner()
    R0.set_low_priority()
    warnings.simplefilter("ignore")
    from qiskit import qpy
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    t0 = time.time()
    R = R0
    qdir = os.path.join(HW, "qpy")
    os.makedirs(qdir, exist_ok=True)
    idata = V3.load_instances(V3OUT)
    lay = V3.hw_setup(V3OUT)                                   # reads results_v3/hw_layout.json (exists; not modified)
    circuits, instances, logical = {}, {}, {}

    def add(name, qc, **kw):
        fn = f"logical_{name}.qpy"
        with open(os.path.join(qdir, fn), "wb") as fh:
            qpy.dump(qc, fh)
        logical[name] = qc
        circuits[name] = dict(name=name, logical_file=fn, **kw)

    def add_qaoa(idict, configs, prefix):
        inst = V.inst_from_json(idict)
        seed, st = inst["seed"], idict["exact"]
        n = inst["p"] * (inst["m"] + 1)
        ikey = f"{n}q_{seed}"
        instances[ikey] = dict(p=inst["p"], m=inst["m"], seed=seed, beta=inst["beta"].tolist(), gamma=inst["gamma"].tolist(),
                               opt=st["opt"], opt_assignments=st["opt_assignments"], n_opt=st["n_opt"], n_feasible=st["n_feas"])
        names = []
        for config, r in configs:
            lam = V3.ramp_entry(V3OUT, "pen", r)["lam_name"] if config == "pen" else None
            models = dict(cp=D.build_model(inst, "cp"))
            if config == "pen":
                models["pen"] = D.build_model(inst, "penalty", lam=V3.lam_value(inst, lam))
            qc, x = V3.hw_circuit(V3OUT, models, config, r, seed)
            ideal = V3.ideal_of(config, x, inst, st, lam)
            name = f"{prefix}{config}_r{r}_seed{seed}"
            add(name, qc, kind="qaoa", config=config, r=r, seed=seed, inst=ikey, p=inst["p"], m=inst["m"], lam_name=lam,
                angles=None if x is None else [float(v) for v in x],
                ideal=dict(p_opt=ideal["p_opt"], feasible=ideal["feasible"], p_opt_given_feasible=ideal["p_opt_given_feasible"]))
            names.append(name)
        return names

    # ---- 12 qubits
    i12 = {i["seed"]: i for i in V3.insts_of(idata, (4, 2), "test")}
    assert [i["seed"] for i in V3.insts_of(idata, (4, 2), "test", 5)] == SEEDS12
    main12 = []
    for s in SEEDS12:
        main12 += add_qaoa(i12[s], CONF12, "")
    spam12 = []
    for tag, bits in [("zeros", [0] * 12), ("ones", [1] * 12)] + [(f"onehot{j}", [1 if i % 3 == j else 0 for i in range(12)]) for j in range(3)]:
        nme = f"spam12_{tag}"
        add(nme, spam_circuit(12, bits), kind="spam", config=f"spam_{tag}", r=0, seed=None, inst=None, p=4, m=2, spam_bits=bits)
        spam12.append(nme)
    wdel = []
    for r in (3, 4):
        nme = f"wdelay12_match_r{r}"
        circuits[nme] = dict(name=nme, logical_file=None, kind="w_delay", config=f"w_delay_r{r}", r=0, seed=None, inst=None, p=4, m=2,
                             base=f"w_only_r0_seed{SEEDS12[0]}", match=["cp_seq", r])
        wdel.append(nme)
    arm_circs = [n for n in main12 if (circuits[n]["config"], circuits[n]["r"]) in CONF_ARMS] + spam12[:2]

    # ---- 15 qubits: region on FakeKingston + the calibration saved with the run-1 job
    with open(os.path.join(RUN1, "result_dbus7qlarooc73fki3fg.json"), encoding="utf-8") as fh:
        cal = json.load(fh)["calibration_at_job_time"]
    calfake, _, n_upd = calibrated_fake(cal)
    sel15 = V3.insts_of(idata, (5, 2), "selection", 1)[0]
    inst_sel = V.inst_from_json(sel15)
    e2 = V3.ramp_entry(V3OUT, "cp_seq", 2)
    ref = V3.with_measure(V3.v3_circuit(D.build_model(inst_sel, "cp"), V3.ramp(e2["dg"], e2["db"], 2), "cp_seq"))
    cand15, reglog = choose_region15(R, calfake.target, ref)
    q15 = []
    for idict in V3.insts_of(idata, (5, 2), "test", N15):
        q15 += add_qaoa(idict, CONF15, "q15_")
    spam15 = []
    for tag, bits in (("zeros", [0] * 15), ("ones", [1] * 15)):
        nme = f"spam15_{tag}"
        add(nme, spam_circuit(15, bits), kind="spam", config=f"spam_{tag}", r=0, seed=None, inst=None, p=5, m=2, spam_bits=bits)
        spam15.append(nme)

    jobs = [dict(arm="J1_main12", region="ring12", shots=SHOTS12, options=OPT_A, circuits=main12 + spam12 + wdel,
                 purpose="main 12-qubit job: depth sweep, penalty, controls, SPAM, W + delay"),
            dict(arm="J2_A1", region="ring12", shots=SHOTS12, options=OPT_A, circuits=arm_circs, purpose="reference arm (no DD, twirling)"),
            dict(arm="J2_xpxm", region="ring12", shots=SHOTS12, options=dict(dd=True, dd_sequence="XpXm", twirling=True), circuits=arm_circs,
                 purpose="DD XpXm + twirling"),
            dict(arm="J2_xy4", region="ring12", shots=SHOTS12, options=dict(dd=True, dd_sequence="XY4", twirling=True), circuits=arm_circs,
                 purpose="DD XY4 + twirling"),
            dict(arm="J2_notwirl", region="ring12", shots=SHOTS12, options=dict(dd=False, dd_sequence=None, twirling=False), circuits=arm_circs,
                 purpose="no DD, no twirling"),
            dict(arm="J2_A2", region="ring12", shots=SHOTS12, options=OPT_A, circuits=arm_circs,
                 purpose="A/A repeat of J2_A1, submitted last of the J2 arms so the pair brackets them in time"),
            dict(arm="J3_q15", region="reg15", shots=SHOTS15, options=OPT_A, circuits=q15 + spam15, purpose="15 qubits")]
    fake_tgt = FakeKingston().target
    regions = dict(
        ring12=dict(kind="ring", n=12, qubits=lay["ring"], layout=lay["layout"], physical_layout=lay["physical_layout"],
                    score_fake_v3=lay["ring_score"], source="results_v3/hw_layout.json (the run-1 ring and layout)"),
        reg15=dict(kind="candidates", n=15,
                   candidates=[dict(qubits=c["qubits"], layout=c["layout"], physical_layout=[c["qubits"][i] for i in c["layout"]],
                                    ring=c["ring"], extra=c["qubits"][12:], est_logF=c["est_logF"], nominal_score=c["nominal_score"],
                                    ref_cz_free=c["ref_cz_free"], ref_cz_pinned_layout=c["layout_choice"]["pinned_cz"][0],
                                    score_on_plain_fake=R.region_score(fake_tgt, c["qubits"])[0], detail=c["detail"]) for c in cand15],
                   selection=reglog, calibration_used=f"FakeKingston + calibration saved with run-1 job dbus7qlarooc73fki3fg "
                                                      f"(last_update {cal['last_update_date']}; {n_upd} gate entries updated)",
                   layout_reference=f"selection instance {inst_sel['seed']} (15 qubits), cp_seq r=2",
                   rule="see the docstring of results_hw2/build_hw2_package.py"))
    meta = dict(backend_target="ibm_kingston", prepared_on="FakeKingston (local model); nothing was authenticated or submitted",
                built_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                convention="U_C = exp(-i gamma C/scale), U_M = exp(-i beta H_M), H_M = -sum_ring(XX+YY) (CP) / -sum X (penalty), gamma, beta >= 0",
                qubit_meaning="logical qubit k*(m+1)+j = 1 <=> pair k uses option j (j = m: refused); bit strings are little-endian",
                ramp="the fixed linear ramp chosen on the 12-qubit selection set (results_v3/ramp_selection.json), also for 15 qubits",
                mode="job mode: SamplerV2(mode=backend), one job per arm; no Batch, no Session",
                regions=regions, instances=instances, circuits=circuits, jobs=jobs)
    # ---- FakeKingston transpile through the runner's own code path (CZ counts, durations)
    isa, stats, infos = R.build_isa(FakeKingston(), meta, logical, jobs)
    for n, s in stats.items():
        circuits[n]["fake"] = {k: s[k] for k in ("cz", "cz_all_seeds", "depth", "best_seed", "duration_s", "meas_phys")}
    for n in wdel:
        c = circuits[n]
        c["base_duration_fake_s"] = stats[c["base"]]["duration_s"]
        c["match_duration_fake_s"] = stats[n]["matched_duration_s"]
        c["fake"]["delay_dt"] = stats[n]["delay_dt"]
    plan = R.make_plan(meta, jobs, stats)
    meta["qpu_time_estimate"] = dict(
        rule=f"billed ~ max({R.BILL_SLOPE} x model + {R.BILL_FIXED} s, {R.BILL_PROP} x model) per job; model = shots x (circuit duration + 250 us)",
        note="ESTIMATE from ONE measured job of run 1 (model 16.27 s -> billed 21 s); FakeKingston durations",
        per_arm=[dict(arm=p["arm"], n_circuits=p["n_circuits"], shots=p["shots"], model_s=p["model_s"], billed_est_s=p["billed_est_s"],
                      max_exec_s=p["max_exec_s"]) for p in plan],
        total_billed_est_s=sum(p["billed_est_s"] for p in plan), total_model_s=sum(p["model_s"] for p in plan))
    R.save_json(os.path.join(HW, "package_meta.json"), meta)
    shutil.copyfile(os.path.join(ROOT, "d2d_hw2_template.py"), os.path.join(HW, "run_ibm_hw2.py"))
    log(f"package: {len(circuits)} circuits, {len(jobs)} arms, estimated billed total {meta['qpu_time_estimate']['total_billed_est_s']:.0f} s "
        f"[{time.time() - t0:.0f}s]")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    for flag, fn in (([], "dry_run.txt"),) + (() if args.no_test else ((["--selftest"], "selftest.txt"),)):
        res = subprocess.run([sys.executable, "-W", "ignore", os.path.join(HW, "run_ibm_hw2.py")] + flag, capture_output=True, text=True,
                             encoding="utf-8", env=env)
        with open(os.path.join(HW, fn), "w", encoding="utf-8") as f:
            f.write(res.stdout + ("\n[stderr]\n" + res.stderr if res.returncode else ""))
        log(f"run_ibm_hw2.py {' '.join(flag) or '(dry run)'}: exit {res.returncode}")
        log("\n".join(res.stdout.strip().splitlines()[-14:]))
        assert res.returncode == 0, res.stderr[-3000:]


if __name__ == "__main__":
    main()
