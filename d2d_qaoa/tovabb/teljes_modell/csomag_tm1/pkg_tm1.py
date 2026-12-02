"""tm1: full cellular D2D model T(4,4) (4 users + 4 D2D pairs, m=2), binary encoding, 12 qubits on the 12-qubit ring:
c_r4 (constraint-preserving KM) vs d_r4 (penalty, lambda = 0.25 gmax) on IBM hardware. Submits nothing; no QiskitRuntimeService.

Phase 1 (pre-registration inputs):
  python pkg_tm1.py --costs       # compile + render both arms on the first T4_4 selection instance (seed 1000) -> costs_tm1.json
  python pkg_tm1.py --instances   # 86 fresh T(4,4) instances from seed 5000 -> instances_tm1.json
  python pkg_tm1.py --power       # paired-t power table (N = 86, 43) -> power_tm1.json
Phase 2 (the plan terv_tm1.md is written/hashed by the coordinator, never here): --build --predict --freeze --rehash
(the evaluator selftest is eval_tm1.py --selftest)

Writes ONLY inside this folder. Nothing here writes into kodolas_8q or the teljes_modell top level.
"""
import hashlib
import json
import math
import os
import sys
import time

sys.dont_write_bytecode = True
for _v in ("AER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.abspath(os.path.join(HERE, ".."))                      # teljes_modell
K8 = os.path.abspath(os.path.join(TM, "..", "kodolas_8q"))
sys.path.insert(0, TM)
sys.path.insert(0, K8)
import numpy as np  # noqa: E402

import tm_core as C  # noqa: E402
import tm_noisy as TN  # noqa: E402
import tm_noisy2 as T2  # noqa: E402
from tm_core import E, V3, load_json, save_json  # noqa: E402

QPYD = os.path.join(HERE, "qpy")
ISAD = os.path.join(HERE, "isa")
FETCH13 = os.path.join(K8, "csomag4", "runs", "fetch_dc6aj6mq4uuc73abamk0")
ANCHOR_SRC = os.path.join(K8, "csomag", "qpy", "c8_r3__i1013.qpy")
TAG = "d2d_tm1"
MODEL = "T4_4"
R = 4
LAM = "0.25gmax"
N_INST = 86
SEED0 = 5000
SPAM_SHOTS = 512
ANCHOR_SHOTS = 512
SPAM_DUR_S = 3e-6
BUDGET_S = 40.0
MAX_PUBS = 175
REP_DELAY_S = 250e-6
ALPHA = 0.05
ARMS = ["c_r4", "d_r4"]
SIGMA_B = (0.00708, 0.875 * 0.00708)
P_SHOT = 0.875 * 0.0110
DELTAS = (0.0, 0.0005, 0.0010, 0.0013, 0.0020, 0.0030, 0.0050, 0.0100)
NS = (86, 43)
_T = {}


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def williams(k):
    """Williams balance for 2 arms: instance k (0-based, instance order) runs c then d if k even, d then c if odd."""
    return [0, 1] if k % 2 == 0 else [1, 0]


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


# ----------------------------------------------------------------------------------------------
# M1 with the 13th-run calibration (calibration_at_job_time + SPAM from counts_8q4.json)
# ----------------------------------------------------------------------------------------------
def m1_run13():
    import noisy8 as N
    import pkg8q3 as P3
    if "run13" not in N._CAL:
        cj = load_json(os.path.join(FETCH13, "job_meta.json"))["calibration_at_job_time"]
        N._CAL["run13"] = N.C.Cal(cj, P3.spam_from(os.path.join(FETCH13, "counts_8q4.json")), N.RING)
    return N


def logical_nomeasure(idict, fam):
    """(logical circuit without measure, with measure) - the exact logic of tm_noisy2.logical / ramp_c / ramp_d (M1 tuning)"""
    inst = C.inst_from_json(idict)
    return T2.logical(inst, MODEL, fam, LAM if fam == "d" else None, R)


def layout_of(fam):
    return load_json(os.path.join(TM, "noisy2", "layouts.json"))[f"{MODEL}|{fam}"]["layout"]


def compile_render(idict, fam, name):
    """transpile (min CZ over seeds 0..9, pinned layout), ALAP schedule with run13 gate times, 156-qubit ISA with 16 dt delays"""
    import pkg8
    N = m1_run13()
    qc, qcm = logical_nomeasure(idict, fam)
    t, bs, czs = V3.transpile_pinned_all(qcm, TN.tgt12(), layout_of(fam), list(range(10)))
    ops, perm = N.local_ops(t)
    sch = N.C.to_sched(ops, N.cal("run13"))
    full = pkg8.render8(ops, perm, name, sch)
    ops2, perm2 = N.extract_full(full)
    assert perm2 == perm
    assert float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - N.marginal(N.C.ideal_probs(ops), perm)).max()) < 1e-9
    # also: the ISA realises the logical circuit (same check as tm_noisy2.one)
    pid = TN.ideal_vec(qc)
    assert float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - pid).max()) < 1e-6
    return t, full, czs, bs


def anchor_duration_us():
    from qiskit import qpy
    tgt = V3.H.get_fake().target
    with open(ANCHOR_SRC, "rb") as f:
        a = qpy.load(f)[0]
    return float(a.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6)


def est_shots(dur_c_us, dur_d_us, dur_anchor_us, n_inst=N_INST):
    per = (dur_c_us + dur_d_us) * 1e-6 + 2 * REP_DELAY_S
    fixed = 2 * SPAM_SHOTS * (SPAM_DUR_S + REP_DELAY_S) + ANCHOR_SHOTS * (dur_anchor_us * 1e-6 + REP_DELAY_S)
    n = 8192
    while True:
        m = fixed + n_inst * n * per
        b = billed(m)
        if b <= BUDGET_S:
            return n, m, b
        n -= 16


def run_costs():
    tgt = V3.H.get_fake().target
    sel = C.get_set(TM, MODEL, "selection", 1)[0]
    idict = dict(sel[0], exact=sel[1])      # inst_from_json dict (the compile path needs only alpha/beta/gamma/seed)
    assert idict["seed"] == 1000, idict["seed"]
    out = {}
    for fam, arm in (("c", "c_r4"), ("d", "d_r4")):
        t, full, czs, bs = compile_render(idict, fam, f"cost_{arm}")
        n_delay_not16 = int(sum(1 for ci in full.data if ci.operation.name == "delay" and ci.operation.duration % 16))
        out[arm] = dict(cz=int(min(czs)), cz_all_seeds=[int(c) for c in czs], duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
                        proxy=float(V3.H.success_proxy(full)[0]), n_delay_not16=n_delay_not16, layout=layout_of(fam))
        print(arm, out[arm], flush=True)
    da = anchor_duration_us()
    n, m, b = est_shots(out["c_r4"]["duration_us"], out["d_r4"]["duration_us"], da)
    res = dict(instance=idict["seed"], arms=out, anchor_duration_us=da, anchor_sha256=sha(ANCHOR_SRC), cal="run13",
               est_shots_per_arm_instance=n, est_model_time_s=m, est_billed_s=b, n_pubs=3 + 2 * N_INST, budget_s=BUDGET_S)
    save_json(os.path.join(HERE, "costs_tm1.json"), res)
    print(f"anchor {da:.3f} us; shots/arm/inst {n}; model {m:.3f} s; billed {b:.3f} s; pubs {res['n_pubs']}")


# ----------------------------------------------------------------------------------------------
# Instances
# ----------------------------------------------------------------------------------------------
def run_instances():
    n, p, m = C.SIZES[MODEL][0], C.SIZES[MODEL][1], C.M2
    assert (n, p, m) == (4, 4, 2)
    old = load_json(os.path.join(TM, "instances.json"))
    old_seeds = sorted({d["seed"] for d in old["instances"]})
    log = dict(rule="seeds from 5000 in order; keep if greedy is not optimal and p_rand_feasible <= P_RAND_MAX (tm_core.select_instances_full / ensure_instances)",
               n=n, p=p, m=m, seed_first=SEED0, p_rand_max=C.P_RAND_MAX, tried=0, kept=0, rej_greedy_optimal=0, rej_p_rand=0, rej_both=0,
               rej_total=0, scanned_opt_refuses=0, kept_opt_refuses=0, kept_n_opt_gt1=0)
    pool = []
    seed = SEED0
    while len(pool) < N_INST:
        inst = C.make_instance_full(n, p, m, seed)
        st = C.exact_stats_full(inst)
        gc = C.assign_cost_full(inst, C.greedy_assign_full(inst))
        r1, r2 = bool(gc == st["opt"]), bool(st["p_rand_feasible"] > C.P_RAND_MAX)
        log["tried"] += 1
        log["scanned_opt_refuses"] += int(st["opt_refuses"])
        log["rej_greedy_optimal"] += int(r1)
        log["rej_p_rand"] += int(r2)
        log["rej_both"] += int(r1 and r2)
        if r1 or r2:
            log["rej_total"] += 1
        else:
            d = C.inst_to_json(inst, st, role="tm1", size=MODEL)
            d["pool_index"] = len(pool)
            pool.append(d)
            log["kept"] += 1
            log["kept_opt_refuses"] += int(st["opt_refuses"])
            log["kept_n_opt_gt1"] += int(st["n_opt"] > 1)
        seed += 1
    log["seed_last"] = seed - 1
    seeds = [x["seed"] for x in pool]
    assert len(set(seeds)) == N_INST and not (set(seeds) & set(old_seeds)), set(seeds) & set(old_seeds)
    assert min(seeds) >= SEED0 > max(old_seeds)
    log["old_seed_min"], log["old_seed_max"], log["n_old_seeds"] = min(old_seeds), max(old_seeds), len(old_seeds)
    log["no_overlap_with_instances_json"] = True
    save_json(os.path.join(HERE, "instances_tm1.json"),
              dict(rule=log["rule"], tag=TAG, excluded_instances_json_seeds=old_seeds, filter_log=log, seeds=seeds, pool=pool))
    print(json.dumps(log, indent=1))
    print(seeds)


def chosen_instances():
    return load_json(os.path.join(HERE, "instances_tm1.json"))["pool"][:N_INST]


# ----------------------------------------------------------------------------------------------
# Power: paired two-sided t-test on Delta_i = P_c,i - P_d,i (noncentral t, exact)
# ----------------------------------------------------------------------------------------------
def power_t(delta, sigma, N, alpha=ALPHA):
    from scipy.stats import nct, t as tdist
    df = N - 1
    tc = tdist.ppf(1 - alpha / 2, df)
    ncp = abs(delta) / (sigma / math.sqrt(N))
    v = float(nct.sf(tc, df, ncp) + nct.cdf(-tc, df, ncp))
    return 1.0 if math.isnan(v) else v      # scipy's nct returns NaN for very large ncp (power ~ 1)


def mdd80(sigma, N):
    from scipy.optimize import brentq
    return float(brentq(lambda d: power_t(d, sigma, N) - 0.8, 1e-6, 1.0))


def run_power():
    co = load_json(os.path.join(HERE, "costs_tm1.json"))
    n = co["est_shots_per_arm_instance"]
    s_shot2 = (P_SHOT * (1 - P_SHOT) * 2) / n
    out = dict(test="paired two-sided t, alpha=0.05, noncentral t (exact)", shots_per_arm_instance=n, p_shot=P_SHOT,
               sigma_shot=math.sqrt(s_shot2), est_billed_s=co["est_billed_s"], est_model_time_s=co["est_model_time_s"], n_pubs=co["n_pubs"],
               deltas=list(DELTAS), table={}, mdd80={})
    for sb in SIGMA_B:
        sd = math.sqrt(sb ** 2 + s_shot2)
        for N in NS:
            out["table"][f"sigma_b={sb:.6f}|N={N}"] = dict(sigma_b=sb, sigma_delta=sd, N=N,
                                                         power={str(d): power_t(d, sd, N) for d in DELTAS})
            out["mdd80"][f"sigma_b={sb:.6f}|N={N}"] = mdd80(sd, N)
    save_json(os.path.join(HERE, "power_tm1.json"), out)
    print(json.dumps(out, indent=1))



# ----------------------------------------------------------------------------------------------
# Phase 2: decoder, build, predict, freeze
# ----------------------------------------------------------------------------------------------
def valid_mask(nq=12, n_pairs=4, n_users=4):
    """12-bit decoder: pair k occupies clbits (n+2k, n+2k+1); '11' is forbidden (identical to BinBase.feas)"""
    a = np.arange(1 << nq)
    ok = np.ones(len(a), bool)
    for k in range(n_pairs):
        ok &= ((a >> (n_users + 2 * k)) & 3) != 3
    return ok


def opt_indices(idict):
    inst = C.inst_from_json(idict)
    return [int(v) for v in np.unique(C.bin_index(inst, np.array(idict["exact"]["opt_assignments"])))]


def measured_phys(full):
    m = {}
    for ci in full.data:
        if ci.operation.name == "measure":
            m[full.find_bit(ci.clbits[0]).index] = full.find_bit(ci.qubits[0]).index
    return [m[j] for j in range(len(m))]


def _build_one(args):
    from qiskit import qpy
    idict, fam = args
    arm = f"{fam}_r{R}"
    name = f"{arm}__i{idict['seed']}"
    t, full, czs, bs = compile_render(idict, fam, name)
    with open(os.path.join(ISAD, name + "_t12.qpy"), "wb") as f:
        qpy.dump(t, f)
    with open(os.path.join(QPYD, name + ".qpy"), "wb") as f:
        qpy.dump(full, f)
    tgt = V3.H.get_fake().target
    oc = full.count_ops()
    return dict(name=name, arm=arm, fam=fam, instance=idict["seed"], cz_all_seeds=[int(c) for c in czs], best_tseed=int(bs),
                n_cz=int(oc.get("cz", 0)), n_1q_pulses=int(oc.get("sx", 0) + oc.get("x", 0)), n_clbits=full.num_clbits,
                duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
                n_delay_not16=int(sum(1 for ci in full.data if ci.operation.name == "delay" and ci.operation.duration % 16)),
                measured_physical_qubits=measured_phys(full))


def terv_ok():
    want = open(os.path.join(HERE, "terv_tm1.sha256")).read().split()[0].lower()
    got = sha(os.path.join(HERE, "terv_tm1.md"))
    if got != want:
        raise SystemExit(f"terv_tm1.md ({got}) does not match terv_tm1.sha256 ({want}); refusing.")
    return got


def kieg_ok():
    want = open(os.path.join(HERE, "terv_tm1_kieg.sha256")).read().split()[0].lower()
    got = sha(os.path.join(HERE, "terv_tm1_kieg.md"))
    if got != want:
        raise SystemExit(f"terv_tm1_kieg.md ({got}) does not match terv_tm1_kieg.sha256 ({want}); refusing.")
    return got


def run_patch_kieg():
    """the supplement was hashed while the build was already running: record its hash in the (not yet frozen) manifest"""
    assert not os.path.exists(os.path.join(HERE, "predictions_tm1.json"))
    pm = os.path.join(HERE, "circuits_manifest_tm1.json")
    man = load_json(pm)
    man["terv_tm1_kieg_sha256"] = kieg_ok()
    save_json(pm, man)
    print("manifest: terv_tm1_kieg_sha256 =", man["terv_tm1_kieg_sha256"])


def run_build(workers=3):
    import shutil
    from concurrent.futures import ProcessPoolExecutor
    from qiskit import qpy
    terv = terv_ok()
    assert workers <= 3
    os.makedirs(QPYD, exist_ok=True)
    os.makedirs(ISAD, exist_ok=True)
    inst = chosen_instances()
    assert len(inst) == N_INST
    # sanity: the 12-bit decoder equals BinBase.feas
    assert bool((C.BinBase(C.inst_from_json(inst[0])).feas == valid_mask()).all())
    jobs = [(x, fam) for x in inst for fam in ("c", "d")]
    t0 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, rr in enumerate(ex.map(_build_one, jobs)):
            res[rr["name"]] = rr
            if k % 20 == 0:
                print(f"[{time.time()-t0:6.0f}s] built {k+1}/{len(jobs)} {rr['name']}", flush=True)
    print(f"compile done [{time.time()-t0:.0f}s]")
    # SPAM (byte-identical copies of the earlier package) and anchor
    man1 = load_json(os.path.join(K8, "csomag", "circuits_manifest.json"))
    spam = []
    for s in man1["spam"]:
        dst = os.path.join(QPYD, os.path.basename(s["qpy_file"]))
        shutil.copyfile(os.path.join(K8, "csomag", s["qpy_file"]), dst)
        assert sha(dst) == s["qpy_sha256"]
        with open(dst, "rb") as f:
            sq = qpy.load(f)[0]
        spam.append(dict(arm="spam", name=s["name"], qpy_file="qpy/" + os.path.basename(dst), qpy_sha256=sha(dst), shots=SPAM_SHOTS,
                         duration_us=SPAM_DUR_S * 1e6, measured_physical_qubits=measured_phys(sq),
                         source="kodolas_8q/csomag/qpy (byte-identical)"))
    c1 = [c for c in man1["circuits"] if c["name"] == "c8_r3__i1013"][0]
    adst = os.path.join(QPYD, "c8_r3__i1013.qpy")
    shutil.copyfile(ANCHOR_SRC, adst)
    assert sha(adst) == sha(ANCHOR_SRC) == c1["qpy_sha256"], "anchor copy is not byte-identical"
    with open(adst, "rb") as f:
        aq = qpy.load(f)[0]
    tgt = V3.H.get_fake().target
    adur = float(aq.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6)
    anchor = dict(name="c8_r3__i1013", arm="anchor_c8_1013", decoder="bin8", opt_clbit_indices=[int(c1["opt_clbit_index"])],
                  opt_assignment=c1["opt_assignment"], qpy_file="qpy/c8_r3__i1013.qpy", qpy_sha256=sha(adst), n_cz=c1.get("n_cz"),
                  duration_us=adur, n_clbits=aq.num_clbits, measured_physical_qubits=measured_phys(aq),
                  source="kodolas_8q/csomag/qpy/c8_r3__i1013.qpy (byte-identical)")
    circuits = [anchor]
    for x in inst:
        oi = opt_indices(x)
        for fam in ("c", "d"):
            nm = f"{fam}_r{R}__i{x['seed']}"
            rr = res[nm]
            circuits.append(dict(name=nm, arm=rr["arm"], fam=fam, r=R, lam=LAM if fam == "d" else None, instance=x["seed"], decoder="bin12",
                                 opt_assignments=x["exact"]["opt_assignments"], opt_clbit_indices=oi, n_opt=x["exact"]["n_opt"],
                                 qpy_file=f"qpy/{nm}.qpy", qpy_sha256=sha(os.path.join(QPYD, nm + ".qpy")), n_cz=rr["n_cz"],
                                 cz_all_seeds=rr["cz_all_seeds"], n_1q_pulses=rr["n_1q_pulses"], n_clbits=rr["n_clbits"],
                                 measured_physical_qubits=rr["measured_physical_qubits"], duration_us=rr["duration_us"],
                                 n_delay_not16=rr["n_delay_not16"], layout=layout_of(fam),
                                 source="isa/ (level 3, 10 seeds, pinned layout, min CZ) + ALAP 16 dt (pkg8.render8, run13 gate times)"))
    dur = {c["name"]: c["duration_us"] * 1e-6 for c in circuits}

    def plan(n):
        pubs = [dict(circuit="spam12_zeros", role="spam", shots=SPAM_SHOTS), dict(circuit="spam12_ones", role="spam", shots=SPAM_SHOTS),
                dict(circuit="c8_r3__i1013", role="anchor", shots=ANCHOR_SHOTS)]
        for k, x in enumerate(inst):
            for j in williams(k):
                pubs.append(dict(circuit=f"{'cd'[j]}_r{R}__i{x['seed']}", role="arm", shots=n))
        m = sum(p["shots"] * (dur.get(p["circuit"], SPAM_DUR_S) + REP_DELAY_S) for p in pubs)
        return pubs, m, billed(m)
    n = 8192
    pubs, m, b = plan(n)
    while b > BUDGET_S:
        n -= 16
        pubs, m, b = plan(n)
    assert len(pubs) <= MAX_PUBS and n % 16 == 0
    man = dict(backend="ibm_kingston", experiment="tm1", tag=TAG, instances=[x["seed"] for x in inst], n_instances=len(inst),
               shots_per_arm_instance=n, arms_list=ARMS, model=MODEL, r=R, lam=LAM, williams={str(x["seed"]): ["c_r4", "d_r4"] if k % 2 == 0 else ["d_r4", "c_r4"]
                                                                                          for k, x in enumerate(inst)},
               circuits=circuits, spam=spam, pubs=pubs, total_shots=int(sum(p["shots"] for p in pubs)), model_time_s=m, billed_estimate_s=b,
               budget_s=BUDGET_S, ring12=load_json(os.path.join(C.ROOT, "results_v3", "hw_layout.json"))["ring"],
               runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
               decoders={"bin12": "n=4 users (clbit i), 4 pairs (clbits 4+2k, 5+2k); pair '11' forbidden; optimal = any of the instance's optimal assignments (tm_core.bin_index)",
                         "bin8": "anchor only: 4 x 2 bit, '11' forbidden"},
               clbit_convention="counts key character j from the right = clbit j = logical qubit j",
               terv_tm1_sha256=terv, terv_tm1_kieg_sha256=kieg_ok(), anchor_sha256=sha(adst))
    save_json(os.path.join(HERE, "circuits_manifest_tm1.json"), man)
    for fam in "cd":
        cc = [c for c in circuits if c.get("fam") == fam]
        print(fam, "CZ", min(c["n_cz"] for c in cc), max(c["n_cz"] for c in cc), "us", round(min(c["duration_us"] for c in cc), 2),
              round(max(c["duration_us"] for c in cc), 2), "delays not16", sum(c["n_delay_not16"] for c in cc))
    print(f"shots/arm/inst {n}, {len(pubs)} pubs, {man['total_shots']} shots, model {m:.3f} s, billed {b:.3f} s")


def _pred_one(c):
    from qiskit import qpy
    N = m1_run13()
    with open(os.path.join(HERE, c["qpy_file"]), "rb") as f:
        full = qpy.load(f)[0]
    ops, perm = N.extract_full(full)
    q, info = N.sim_m1(ops, perm, "run13", N.m1_params())
    pv = N.marginal(q, perm)
    pid = N.marginal(N.C.ideal_probs(ops), perm)
    nb = len(perm)
    if c["decoder"] == "bin12":
        ok = valid_mask()
    else:
        ok = np.array([all(((i >> (2 * k)) & 3) != 3 for k in range(4)) for i in range(1 << nb)])

    def met(p):
        raw = float(p[c["opt_clbit_indices"]].sum())
        v = float(p[ok].sum())
        return dict(p_opt_raw=raw, valid=v, p_opt_post=raw / v if v > 0 else float("nan"))
    return c["name"], met(pv), met(pid), float(info["dur_us"]), pv.astype(np.float32)


def run_predict(workers=3):
    from concurrent.futures import ProcessPoolExecutor
    assert workers <= 3
    man = load_json(os.path.join(HERE, "circuits_manifest_tm1.json"))
    assert man["terv_tm1_sha256"] == terv_ok()
    t0 = time.time()
    out, dists = {}, {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, (name, m, mi, dur, pv) in enumerate(ex.map(_pred_one, man["circuits"])):
            out[name] = dict(M1=m, ideal=mi, M1_dur_us=dur)
            dists[name] = pv
            if k % 5 == 0:
                print(f"[{time.time()-t0:6.0f}s] {k+1}/{len(man['circuits'])} {name} M1 raw {100*m['p_opt_raw']:.2f}% valid {100*m['valid']:.1f}%", flush=True)
    np.savez_compressed(os.path.join(HERE, "distributions_tm1.npz"), **dists)
    save_json(os.path.join(HERE, "pred_raw_tm1.json"), dict(per_circuit=out, time_s=time.time() - t0))
    print("predict done", f"{time.time()-t0:.0f}s")


def pred_summary(man, raw):
    insts, n = man["instances"], man["shots_per_arm_instance"]
    summ = {}
    for arm in ARMS:
        v = np.array([raw[f"{arm}__i{s}"]["M1"]["p_opt_raw"] for s in insts])
        summ[arm] = dict(mean_raw=float(v.mean()), sd_raw=float(v.std(ddof=1)),
                         mean_valid=float(np.mean([raw[f"{arm}__i{s}"]["M1"]["valid"] for s in insts])),
                         mean_post=float(np.mean([raw[f"{arm}__i{s}"]["M1"]["p_opt_post"] for s in insts])),
                         mean_ideal=float(np.mean([raw[f"{arm}__i{s}"]["ideal"]["p_opt_raw"] for s in insts])))
    pc = np.array([raw[f"c_r4__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    pd_ = np.array([raw[f"d_r4__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    d = pc - pd_
    shot_var = float(np.mean(pc * (1 - pc) + pd_ * (1 - pd_)) / n)
    summ["delta"] = dict(mean=float(d.mean()), sd_between=float(d.std(ddof=1)), shot_sd=math.sqrt(shot_var),
                         sd_incl_shot=math.sqrt(float(d.var(ddof=1)) + shot_var), n_pos=int((d > 0).sum()),
                         se_incl_shot=math.sqrt(float(d.var(ddof=1)) + shot_var) / math.sqrt(len(d)))
    return summ


def hashable_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d not in ("runs", "__pycache__", "_selftest_tmp")]
        for f in files:
            if f == "hashes_tm1.sha256":
                continue
            if f.endswith((".qpy", ".json", ".py", ".md", ".npz", ".sha256")):
                out.append(os.path.relpath(os.path.join(root, f), HERE).replace("\\", "/"))
    return sorted(out)


def write_hashes():
    with open(os.path.join(HERE, "hashes_tm1.sha256"), "w", newline="\n") as f:
        for rel in hashable_files():
            f.write(f"{sha(os.path.join(HERE, rel))}  {rel}\n")


def run_rehash():
    """rewrite hashes_tm1.sha256 only (after selftest_tm1.json etc.); predictions must be unchanged"""
    want = open(os.path.join(HERE, "predictions_tm1.sha256")).read().split()[0]
    assert sha(os.path.join(HERE, "predictions_tm1.json")) == want
    write_hashes()
    print("hashes_tm1.sha256 rewritten,", len(hashable_files()), "files")


def run_freeze():
    pj = os.path.join(HERE, "predictions_tm1.json")
    if os.path.exists(pj):
        raise SystemExit("predictions_tm1.json is already frozen")
    terv = terv_ok()
    kieg = kieg_ok()
    man = load_json(os.path.join(HERE, "circuits_manifest_tm1.json"))
    assert man["terv_tm1_sha256"] == terv and man["terv_tm1_kieg_sha256"] == kieg
    raw = load_json(os.path.join(HERE, "pred_raw_tm1.json"))["per_circuit"]
    summ = pred_summary(man, raw)
    files = ["terv_tm1.md", "terv_tm1.sha256", "terv_tm1_kieg.md", "terv_tm1_kieg.sha256", "circuits_manifest_tm1.json", "eval_tm1.py", "run_ibm_tm1.py", "pkg_tm1.py", "distributions_tm1.npz",
             "pred_raw_tm1.json", "costs_tm1.json", "instances_tm1.json", "power_tm1.json"] + [c["qpy_file"] for c in man["circuits"]] + \
        [s["qpy_file"] for s in man["spam"]]
    mf = {}
    for rel in ("pkg8q3.py", "pkg8.py", "noisy8.py", "enc8.py"):
        mf["kodolas_8q/" + rel] = sha(os.path.join(K8, rel))
    for rel in ("tm_core.py", "tm_noisy.py", "tm_noisy2.py", "sel_km.json", "sel_penbin.json", "noisy2/layouts.json", "instances.json"):
        mf["teljes_modell/" + rel] = sha(os.path.join(TM, rel))
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        mf[rel] = sha(os.path.join(C.ROOT, rel))
    for rel in ("job_meta.json", "counts_8q4.json"):
        mf["kodolas_8q/csomag4/runs/fetch_dc6aj6mq4uuc73abamk0/" + rel] = sha(os.path.join(FETCH13, rel))
    pred = dict(title="tm1: T(4,4) KM (c_r4) vs penalty (d_r4, lambda=0.25 gmax) on hardware; pre-registered descriptive prediction",
                status="frozen BEFORE any hardware data; submission is decided by the parent session",
                terv=dict(terv_tm1_md=terv, terv_tm1_kieg_md=kieg), instances=man["instances"], n_instances=len(man["instances"]), arms=ARMS,
                shots_per_arm_instance=man["shots_per_arm_instance"],
                budget=dict(model_time_s=man["model_time_s"], billed_estimate_s=man["billed_estimate_s"], budget_s=BUDGET_S,
                            n_pubs=len(man["pubs"]), total_shots=man["total_shots"]),
                decision_rules=dict(N=len(man["instances"]), alpha=ALPHA, method="paired two-sided t-test on Delta_i = P_c,i - P_d,i (raw P(opt)), df = N-1",
                                    outcomes=["a KM jobb", "a büntetőtagos jobb", "nincs kimutatható különbség"], no_data="nincs adat",
                                    completeness="every pub must have exactly the manifest's shot count; otherwise nincs adat"),
                model=dict(name="M1 (fit_M1.json), central", calibration="13th Kingston run (dc6aj6mq4uuc73abamk0) calibration_at_job_time + SPAM (counts_8q4.json)"),
                summary=summ, per_circuit=raw, power=load_json(os.path.join(HERE, "power_tm1.json")),
                hashes={f: sha(os.path.join(HERE, f)) for f in files}, model_files=mf)
    save_json(pj, pred)
    h = sha(pj)
    with open(os.path.join(HERE, "predictions_tm1.sha256"), "w", newline="\n") as f:
        f.write(f"{h}  predictions_tm1.json\n")
    write_hashes()
    print("predictions_tm1.json", h)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--costs" in a:
        run_costs()
    if "--instances" in a:
        run_instances()
    if "--power" in a:
        run_power()
    if "--build" in a:
        run_build()
    if "--predict" in a:
        run_predict()
    if "--freeze" in a:
        run_freeze()
    if "--patch-kieg" in a:
        run_patch_kieg()
    if "--rehash" in a:
        run_rehash()
