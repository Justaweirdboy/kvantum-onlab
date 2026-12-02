"""tm2b: pre-registered two-job IBM package (terv_tm2b.md): 8 binary qubits, T(2,3) and L(4), KM (c) vs penalty (d) arms,
172 instances (86 T2_3 + 86 L4) split over job A / job B (43 + 43 each), plus SPAM and the c8 anchor in both jobs.
Submits nothing; no QiskitRuntimeService. Writes ONLY inside this folder (or an explicit scratch dir for --smoke).

  python pkg_tm2b.py --build                        # compile + render all circuits, manifest (refuses if terv_tm2b.md != terv_tm2b.sha256)
  python pkg_tm2b.py --predict [--part k --nparts K]  # M1 (run-14 calibration) on the built ISAs; parts write separate raw files
  python pkg_tm2b.py --merge-pred                   # merge the part files -> pred_raw_tm2b.json, distributions_tm2b.npz
  python pkg_tm2b.py --freeze                       # predictions_tm2b.json/.sha256, hashes_tm2b.sha256
  python pkg_tm2b.py --rehash                       # rewrite hashes_tm2b.sha256 only (after selftest_tm2b.json)
  python pkg_tm2b.py --smoke SCRATCHDIR             # compile 2 circuits through the build path into SCRATCHDIR (not the package)
Run with OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1.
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
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import tm_core as C  # noqa: E402
import tm_noisy as TN  # noqa: E402
from tm_core import V3, load_json, save_json  # noqa: E402
import eval_tm2b as EV  # noqa: E402  (light: stdlib only at import time)

QPYD = os.path.join(HERE, "qpy")
ISAD = os.path.join(HERE, "isa")
FETCH14 = os.path.join(TM, "csomag_tm1", "runs", "fetch_dc6nopeq4uuc73abt9b0")
ANCHOR_SRC = os.path.join(K8, "csomag", "qpy", "c8_r3__i1013.qpy")
ANCHOR_SHA = "d435c01a4246d1316925efd5c239d1674bdd454968b41dcf91c6b8287b243cc2"
TAG = "d2d_tm2b"
SPAM_SHOTS = 512
ANCHOR_SHOTS = 512
SPAM_DUR_S = 3e-6
BUDGET_JOB_S = 22.0
MAX_PUBS = 300
REP_DELAY_S = 250e-6
ALPHA = 0.05
SIGMA_EXTRA = 0.0313
MODELS = ("T2_3", "L4")
ARMS = {"T2_3": (("c", 4), ("d", 4)), "L4": (("c", 3), ("d", 6))}
NPAIRS = {"T2_3": 3, "L4": 4}
NUSERS = {"T2_3": 2, "L4": 0}
CAL = "run14"
TERV_MD, TERV_SHA = "terv_tm2b.md", "terv_tm2b.sha256"
MANIFEST = "circuits_manifest_tm2b.json"


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


def williams(k):
    """instance k (0-based within its group in its job): c,d if even, d,c if odd"""
    return ["c", "d"] if k % 2 == 0 else ["d", "c"]


def cname(model, fam, r, seed):
    return f"{model}_{fam}_r{r}__i{seed}"


def terv_ok():
    want = open(os.path.join(HERE, TERV_SHA)).read().split()[0].lower()
    got = sha(os.path.join(HERE, TERV_MD))
    if got != want:
        raise SystemExit(f"{TERV_MD} ({got}) does not match {TERV_SHA} ({want}); refusing.")
    return got


# ----------------------------------------------------------------------------------------------
# M1 with the run-14 calibration
# ----------------------------------------------------------------------------------------------
def m1_run14():
    import noisy8 as N
    import pkg8q3 as P3
    if CAL not in N._CAL:
        cj = load_json(os.path.join(FETCH14, "job_meta.json"))["calibration_at_job_time"]
        N._CAL[CAL] = N.C.Cal(cj, P3.spam_from(os.path.join(FETCH14, "counts_tm1.json")), N.RING)
    return N


# ----------------------------------------------------------------------------------------------
# Decoder
# ----------------------------------------------------------------------------------------------
def valid_mask(n_users, n_pairs, nq=8):
    """bin8: users = clbits 0..n_users-1 (1 bit each, no invalid codeword); pair k = clbits (n_users+2k, n_users+2k+1), '11' forbidden"""
    assert n_users + 2 * n_pairs == nq
    a = np.arange(1 << nq)
    ok = np.ones(len(a), bool)
    for k in range(n_pairs):
        ok &= ((a >> (n_users + 2 * k)) & 3) != 3
    return ok


def opt_indices(idict):
    inst = C.inst_from_json(idict)
    return [int(v) for v in np.unique(C.bin_index(inst, np.array(idict["exact"]["opt_assignments"])))]


def check_decoder(idict, model):
    inst = C.inst_from_json(idict)
    base = C.BinBase(inst)
    vm = valid_mask(NUSERS[model], NPAIRS[model])
    assert base.nq == 8 and bool((base.feas == vm).all()), f"decoder != BinBase.feas for {model} i{idict['seed']}"
    oi = opt_indices(idict)
    assert all(vm[i] for i in oi), "optimal index outside the valid set"
    return oi


# ----------------------------------------------------------------------------------------------
# Instances / jobs
# ----------------------------------------------------------------------------------------------
def load_instances():
    d = load_json(os.path.join(HERE, "instances.json"))["instances"]
    groups = {}
    for m in MODELS:
        g = sorted([x for x in d if x["size"] == m], key=lambda x: x["seed"])
        assert len(g) == 86 and len({x["seed"] for x in g}) == 86, m
        for k, x in enumerate(g):
            assert x["job"] == ("A" if k % 2 == 0 else "B"), (m, x["seed"], x["job"])
        groups[m] = g
    return groups


def job_groups(groups):
    """{job: {model: [instance dict, ...] ordered by seed}}"""
    out = {}
    for j in "AB":
        out[j] = {m: [x for x in groups[m] if x["job"] == j] for m in MODELS}
        assert all(len(v) == 43 for v in out[j].values())
    return out


# ----------------------------------------------------------------------------------------------
# Compile
# ----------------------------------------------------------------------------------------------
def compile_render(idict, model, fam, r, name):
    """transpile (min CZ over seeds 0..9, pinned section-8 layout), ALAP schedule with run-14 gate times, 156-qubit ISA with 16 dt delays"""
    import pkg8
    N = m1_run14()
    inst = C.inst_from_json(idict)
    qc, qcm = TN.logical(inst, model, fam, r)
    lay = TN.get_layout(model, fam)            # reads noisy/layouts.json (all four keys already exist)
    t, bs, czs = V3.transpile_pinned_all(qcm, TN.tgt12(), lay, list(range(10)))
    ops, perm = N.local_ops(t)
    sch = N.C.to_sched(ops, N.cal(CAL))
    full = pkg8.render8(ops, perm, name, sch)
    ops2, perm2 = N.extract_full(full)
    assert perm2 == perm and len(perm) == 8 and full.num_clbits == 8
    assert float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - N.marginal(N.C.ideal_probs(ops), perm)).max()) < 1e-9
    pid = TN.ideal_vec(qc)
    assert float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - pid).max()) < 1e-6
    return t, full, czs, bs, lay


def measured_phys(full):
    m = {}
    for ci in full.data:
        if ci.operation.name == "measure":
            m[full.find_bit(ci.clbits[0]).index] = full.find_bit(ci.qubits[0]).index
    return [m[j] for j in range(len(m))]


def _build_one(args):
    from qiskit import qpy
    idict, model, fam, r, qdir, idir = args
    name = cname(model, fam, r, idict["seed"])
    t, full, czs, bs, lay = compile_render(idict, model, fam, r, name)
    with open(os.path.join(idir, name + "_t12.qpy"), "wb") as f:
        qpy.dump(t, f)
    with open(os.path.join(qdir, name + ".qpy"), "wb") as f:
        qpy.dump(full, f)
    tgt = V3.H.get_fake().target
    oc = full.count_ops()
    return dict(name=name, n_cz=int(oc.get("cz", 0)), cz_all_seeds=[int(c) for c in czs], best_tseed=int(bs),
                n_1q_pulses=int(oc.get("sx", 0) + oc.get("x", 0)), n_clbits=full.num_clbits,
                duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
                n_delay_not16=int(sum(1 for ci in full.data if ci.operation.name == "delay" and ci.operation.duration % 16)),
                measured_physical_qubits=measured_phys(full), layout=[int(v) for v in lay])


def run_smoke(outdir):
    """compile T2_3 c (first T instance) and L4 d (first L instance) through the build path into outdir; asserts must pass"""
    qdir, idir = os.path.join(outdir, "qpy"), os.path.join(outdir, "isa")
    os.makedirs(qdir, exist_ok=True)
    os.makedirs(idir, exist_ok=True)
    groups = load_instances()
    for m, (fam, r) in (("T2_3", ARMS["T2_3"][0]), ("L4", ARMS["L4"][1])):
        x = groups[m][0]
        oi = check_decoder(x, m)
        t0 = time.time()
        res = _build_one((x, m, fam, r, qdir, idir))
        print(f"{res['name']}: CZ {res['n_cz']} dur {res['duration_us']:.2f} us clbits {res['n_clbits']} delays!=16dt {res['n_delay_not16']} "
              f"opt_idx {oi} layout {res['layout']} [{time.time()-t0:.0f}s]", flush=True)
        assert res["n_delay_not16"] == 0 and res["n_clbits"] == 8


def run_build(workers=7):
    import shutil
    from concurrent.futures import ProcessPoolExecutor
    from qiskit import qpy
    terv = terv_ok()
    assert workers <= 7
    os.makedirs(QPYD, exist_ok=True)
    os.makedirs(ISAD, exist_ok=True)
    groups = load_instances()
    jg = job_groups(groups)
    allinst = [(m, x) for m in MODELS for x in groups[m]]
    for m, x in allinst:
        check_decoder(x, m)
    work = [(x, m, fam, r, QPYD, ISAD) for m, x in allinst for fam, r in ARMS[m]]
    t0 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, rr in enumerate(ex.map(_build_one, work)):
            res[rr["name"]] = rr
            if k % 20 == 0:
                print(f"[{time.time()-t0:6.0f}s] built {k+1}/{len(work)} {rr['name']}", flush=True)
    print(f"compile done [{time.time()-t0:.0f}s]")
    # SPAM + anchor: byte-identical copies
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
    assert [s["name"] for s in spam] == ["spam12_zeros", "spam12_ones"]
    c1 = [c for c in man1["circuits"] if c["name"] == "c8_r3__i1013"][0]
    adst = os.path.join(QPYD, "c8_r3__i1013.qpy")
    shutil.copyfile(ANCHOR_SRC, adst)
    assert sha(adst) == sha(ANCHOR_SRC) == ANCHOR_SHA == c1["qpy_sha256"], "anchor copy is not byte-identical"
    with open(adst, "rb") as f:
        aq = qpy.load(f)[0]
    tgt = V3.H.get_fake().target
    adur = float(aq.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6)
    anchor = dict(name="c8_r3__i1013", model="anchor", arm="anchor_c8_1013", job="both", decoder="bin8", n_users=0, n_pairs=4,
                  opt_clbit_indices=[int(c1["opt_clbit_index"])], opt_assignment=c1["opt_assignment"], qpy_file="qpy/c8_r3__i1013.qpy",
                  qpy_sha256=sha(adst), n_cz=c1.get("n_cz"), duration_us=adur, n_clbits=aq.num_clbits, measured_physical_qubits=measured_phys(aq),
                  source="kodolas_8q/csomag/qpy/c8_r3__i1013.qpy (byte-identical)")
    assert anchor["n_clbits"] == 8
    circuits = [anchor]
    for m, x in allinst:
        oi = opt_indices(x)
        for fam, r in ARMS[m]:
            nm = cname(m, fam, r, x["seed"])
            rr = res[nm]
            circuits.append(dict(name=nm, model=m, arm=f"{m}_{fam}_r{r}", fam=fam, r=r, instance=x["seed"], job=x["job"], origin=x.get("origin"),
                                 decoder="bin8", n_users=NUSERS[m], n_pairs=NPAIRS[m], opt_clbit_indices=oi, n_opt=x["exact"]["n_opt"],
                                 qpy_file=f"qpy/{nm}.qpy", qpy_sha256=sha(os.path.join(QPYD, nm + ".qpy")), n_cz=rr["n_cz"],
                                 cz_all_seeds=rr["cz_all_seeds"], n_1q_pulses=rr["n_1q_pulses"], n_clbits=rr["n_clbits"],
                                 measured_physical_qubits=rr["measured_physical_qubits"], duration_us=rr["duration_us"],
                                 n_delay_not16=rr["n_delay_not16"], layout=rr["layout"],
                                 source=f"isa/ (level 3, 10 seeds, pinned section-8 layout, min CZ) + ALAP 16 dt (pkg8.render8, {CAL} gate times)"))
    dur = {c["name"]: c["duration_us"] * 1e-6 for c in circuits}

    def job_pubs(j, n):
        pubs = [dict(circuit="spam12_zeros", role="spam", shots=SPAM_SHOTS), dict(circuit="spam12_ones", role="spam", shots=SPAM_SHOTS),
                dict(circuit="c8_r3__i1013", role="anchor", shots=ANCHOR_SHOTS)]
        for k in range(43):
            for m in MODELS:
                x = jg[j][m][k]
                for f in williams(k):
                    r = dict(ARMS[m])[f]
                    pubs.append(dict(circuit=cname(m, f, r, x["seed"]), role="arm", shots=n))
        m_ = sum(p["shots"] * (dur.get(p["circuit"], SPAM_DUR_S) + REP_DELAY_S) for p in pubs)
        return pubs, m_, billed(m_)
    n = 8192
    while max(job_pubs(j, n)[2] for j in "AB") > BUDGET_JOB_S:
        n -= 16
    assert n % 16 == 0 and n > 0
    jobs = {}
    for j in "AB":
        pubs, m_, b = job_pubs(j, n)
        assert len(pubs) == 175 <= MAX_PUBS and len({p["circuit"] for p in pubs}) == 175
        jobs[j] = dict(pubs=pubs, n_pubs=len(pubs), total_shots=int(sum(p["shots"] for p in pubs)), model_time_s=m_, billed_estimate_s=b,
                       instances={m: [x["seed"] for x in jg[j][m]] for m in MODELS}, tag=f"{TAG}_{j}")
    man = dict(backend="ibm_kingston", experiment="tm2b", tag=TAG, shots_per_arm_instance=n, models=list(MODELS),
               arms={m: [dict(fam=f, r=r, name_prefix=f"{m}_{f}_r{r}") for f, r in ARMS[m]] for m in MODELS},
               calibration=CAL, jobs=jobs, circuits=circuits, spam=spam, budget_job_s=BUDGET_JOB_S,
               ring12=load_json(os.path.join(C.ROOT, "results_v3", "hw_layout.json"))["ring"],
               runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
               decoders={"bin8": "clbit j = logical qubit j (counts key char j from the right); T2_3: users clbits 0,1, pair k = clbits (2+2k, 3+2k), k<3; "
                                 "L4 and anchor: pair k = clbits (2k, 2k+1), k<4; '11' forbidden (= tm_core.BinBase.feas); optimal = any optimal assignment (tm_core.bin_index)"},
               clbit_convention="counts key character j from the right = clbit j = logical qubit j",
               terv_tm2b_sha256=terv, anchor_sha256=ANCHOR_SHA)
    save_json(os.path.join(HERE, MANIFEST), man)
    for m in MODELS:
        for fam, r in ARMS[m]:
            cc = [c for c in circuits if c.get("model") == m and c.get("fam") == fam]
            print(m, fam, f"r{r}", "CZ", min(c["n_cz"] for c in cc), max(c["n_cz"] for c in cc), "us", round(min(c["duration_us"] for c in cc), 2),
                  round(max(c["duration_us"] for c in cc), 2), "delays not16", sum(c["n_delay_not16"] for c in cc))
    print(f"shots/arm/inst {n}; " + "; ".join(f"job {j}: {jobs[j]['n_pubs']} pubs, {jobs[j]['total_shots']} shots, model {jobs[j]['model_time_s']:.3f} s, "
                                                 f"billed {jobs[j]['billed_estimate_s']:.3f} s" for j in "AB"))


# ----------------------------------------------------------------------------------------------
# Predict (M1, run-14 calibration)
# ----------------------------------------------------------------------------------------------
def _pred_one(c):
    from qiskit import qpy
    N = m1_run14()
    with open(os.path.join(HERE, c["qpy_file"]), "rb") as f:
        full = qpy.load(f)[0]
    ops, perm = N.extract_full(full)
    q, info = N.sim_m1(ops, perm, CAL, N.m1_params())
    pv = N.marginal(q, perm)
    pid = N.marginal(N.C.ideal_probs(ops), perm)
    ok = valid_mask(c["n_users"], c["n_pairs"], len(perm))

    def met(p):
        raw = float(p[c["opt_clbit_indices"]].sum())
        v = float(p[ok].sum())
        return dict(p_opt_raw=raw, valid=v, p_opt_post=raw / v if v > 0 else float("nan"))
    return c["name"], met(pv), met(pid), float(info["dur_us"]), pv.astype(np.float32)


def run_predict(part=None, nparts=None, workers=1):
    from concurrent.futures import ProcessPoolExecutor
    assert workers <= 7
    man = load_json(os.path.join(HERE, MANIFEST))
    assert man["terv_tm2b_sha256"] == terv_ok()
    circ = man["circuits"]
    sfx = ""
    if part is not None:
        assert nparts and 0 <= part < nparts
        circ = circ[part::nparts]
        sfx = f"_p{part}"
    pj = os.path.join(HERE, f"pred_raw_tm2b{sfx}.json")
    pn = os.path.join(HERE, f"distributions_tm2b{sfx}.npz")
    out = load_json(pj)["per_circuit"] if os.path.exists(pj) else {}
    dists = dict(np.load(pn)) if os.path.exists(pn) and out else {}
    todo = [c for c in circ if c["name"] not in out]
    print(f"{len(circ)} circuits in this part, {len(todo)} to do", flush=True)
    t0 = time.time()

    def save():
        np.savez_compressed(pn, **dists)
        save_json(pj, dict(per_circuit=out, time_s=time.time() - t0))
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            it = ex.map(_pred_one, todo)
            for k, res in enumerate(it):
                _store(out, dists, res, k, t0)
                if k % 10 == 9:
                    save()
    else:
        for k, c in enumerate(todo):
            _store(out, dists, _pred_one(c), k, t0)
            if k % 10 == 9:
                save()
    save()
    print("predict done", f"{time.time()-t0:.0f}s")


def _store(out, dists, res, k, t0):
    name, m, mi, dur, pv = res
    out[name] = dict(M1=m, ideal=mi, M1_dur_us=dur)
    dists[name] = pv
    print(f"[{time.time()-t0:6.0f}s] {k+1} {name} M1 raw {100*m['p_opt_raw']:.2f}% valid {100*m['valid']:.1f}%", flush=True)


def run_merge_pred():
    import glob
    import shutil
    man = load_json(os.path.join(HERE, MANIFEST))
    out, dists = {}, {}
    parts = sorted(glob.glob(os.path.join(HERE, "pred_raw_tm2b_p*.json")))
    assert parts, "no part files"
    for p in parts:
        out.update(load_json(p)["per_circuit"])
        dists.update(dict(np.load(p.replace("pred_raw_tm2b_p", "distributions_tm2b_p").replace(".json", ".npz"))))
    names = [c["name"] for c in man["circuits"]]
    miss = [n for n in names if n not in out or n not in dists]
    assert not miss, f"missing {len(miss)} circuits, e.g. {miss[:3]}"
    assert set(out) == set(names)
    np.savez_compressed(os.path.join(HERE, "distributions_tm2b.npz"), **{n: dists[n] for n in names})
    save_json(os.path.join(HERE, "pred_raw_tm2b.json"), dict(per_circuit={n: out[n] for n in names}, merged_from=[os.path.basename(p) for p in parts]))
    lg = os.path.join(HERE, "logs", "pred_parts")
    os.makedirs(lg, exist_ok=True)
    for p in parts:
        for q in (p, p.replace("pred_raw_tm2b_p", "distributions_tm2b_p").replace(".json", ".npz")):
            shutil.move(q, os.path.join(lg, os.path.basename(q)))
    print(f"merged {len(names)} circuits from {len(parts)} parts")


def pred_summary(man, raw):
    """per-arm means, per-job and pooled Delta_T, Delta_L, I with the blocked SE (shot variance included at the manifest shots)"""
    n = man["shots_per_arm_instance"]
    cm = {c["name"]: c for c in man["circuits"]}
    summ = {"arms": {}}
    for m in MODELS:
        for fam, r in ARMS[m]:
            nm = f"{m}_{fam}_r{r}"
            rows = [raw[c["name"]] for c in cm.values() if c.get("arm") == nm]
            summ["arms"][nm] = dict(n=len(rows), mean_raw=float(np.mean([x["M1"]["p_opt_raw"] for x in rows])),
                                    mean_valid=float(np.mean([x["M1"]["valid"] for x in rows])),
                                    mean_post=float(np.mean([x["M1"]["p_opt_post"] for x in rows])),
                                    mean_ideal=float(np.mean([x["ideal"]["p_opt_raw"] for x in rows])))
    groups = {}
    for j in "AB":
        for m in MODELS:
            ds, sv = [], []
            for s in man["jobs"][j]["instances"][m]:
                pc = raw[cname(m, "c", dict(ARMS[m])["c"], s)]["M1"]["p_opt_raw"]
                pd_ = raw[cname(m, "d", dict(ARMS[m])["d"], s)]["M1"]["p_opt_raw"]
                ds.append(pc - pd_)
                sv.append((pc * (1 - pc) + pd_ * (1 - pd_)) / n)
            ds = np.array(ds)
            groups[(m, j)] = dict(n=len(ds), mean=float(ds.mean()), var=float(ds.var(ddof=1)) + float(np.mean(sv)), var_between=float(ds.var(ddof=1)),
                                  shot_var=float(np.mean(sv)))
    summ["groups"] = {f"{m}|{j}": v for (m, j), v in groups.items()}
    summ["blocked"] = EV.blocked_summary({f"{k[0]}|{k[1]}": (v["n"], v["mean"], v["var"]) for k, v in groups.items()}, ALPHA)
    summ["blocked_sigma_extra"] = EV.blocked_summary({f"{k[0]}|{k[1]}": (v["n"], v["mean"], v["var"] + SIGMA_EXTRA ** 2) for k, v in groups.items()}, ALPHA,
                                                      with_power=True)
    a = raw.get("c8_r3__i1013")
    summ["anchor"] = dict(M1_p_opt_raw=a["M1"]["p_opt_raw"], M1_valid=a["M1"]["valid"], ideal=a["ideal"]["p_opt_raw"]) if a else None
    return summ


# ----------------------------------------------------------------------------------------------
# Freeze / hashes
# ----------------------------------------------------------------------------------------------
HASH_FILE = "hashes_tm2b.sha256"


def hashable_files():
    out = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d not in ("runs", "logs", "gate", "__pycache__", "_selftest_tmp")]
        for f in files:
            if f == HASH_FILE:
                continue
            if f.endswith((".qpy", ".json", ".py", ".md", ".npz", ".sha256")):
                out.append(os.path.relpath(os.path.join(root, f), HERE).replace("\\", "/"))
    return sorted(out)


def write_hashes():
    with open(os.path.join(HERE, HASH_FILE), "w", newline="\n") as f:
        for rel in hashable_files():
            f.write(f"{sha(os.path.join(HERE, rel))}  {rel}\n")


def run_rehash():
    want = open(os.path.join(HERE, "predictions_tm2b.sha256")).read().split()[0]
    assert sha(os.path.join(HERE, "predictions_tm2b.json")) == want
    write_hashes()
    print(f"{HASH_FILE} rewritten,", len(hashable_files()), "files")


def run_freeze():
    pj = os.path.join(HERE, "predictions_tm2b.json")
    if os.path.exists(pj):
        raise SystemExit("predictions_tm2b.json is already frozen")
    terv = terv_ok()
    man = load_json(os.path.join(HERE, MANIFEST))
    assert man["terv_tm2b_sha256"] == terv
    raw = load_json(os.path.join(HERE, "pred_raw_tm2b.json"))["per_circuit"]
    assert set(raw) == {c["name"] for c in man["circuits"]}
    summ = pred_summary(man, raw)
    files = [TERV_MD, TERV_SHA, MANIFEST, "eval_tm2b.py", "run_ibm_tm2b.py", "pkg_tm2b.py", "distributions_tm2b.npz", "pred_raw_tm2b.json", "instances.json"] + \
        [c["qpy_file"] for c in man["circuits"]] + [s["qpy_file"] for s in man["spam"]]
    mf = {}
    for rel in ("pkg8q3.py", "pkg8.py", "noisy8.py", "enc8.py"):
        mf["kodolas_8q/" + rel] = sha(os.path.join(K8, rel))
    for rel in ("tm_core.py", "tm_noisy.py", "sel_km.json", "sel_penbin.json", "noisy/layouts.json"):
        mf["teljes_modell/" + rel] = sha(os.path.join(TM, rel))
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        mf[rel] = sha(os.path.join(C.ROOT, rel))
    for rel in ("job_meta.json", "counts_tm1.json"):
        mf["teljes_modell/csomag_tm1/runs/fetch_dc6nopeq4uuc73abt9b0/" + rel] = sha(os.path.join(FETCH14, rel))
    pred = dict(title="tm2b: effect of adding users on the KM advantage, 8 binary qubits, two jobs; pre-registered descriptive M1 prediction",
                status="frozen BEFORE any hardware data; submission is decided by the parent session",
                terv=dict(terv_tm2b_md=terv), jobs={j: dict(instances=man["jobs"][j]["instances"], n_pubs=man["jobs"][j]["n_pubs"],
                                                            total_shots=man["jobs"][j]["total_shots"],
                                                            billed_estimate_s=man["jobs"][j]["billed_estimate_s"]) for j in "AB"},
                shots_per_arm_instance=man["shots_per_arm_instance"],
                decision_rules=dict(alpha=ALPHA, n_per_group_job=43, method="I = (I_A + I_B)/2, I_j = mean Delta_L,j - mean Delta_T,j, Delta_i = P_KM - P_pen (raw P(opt)); "
                                    "SE^2 = 1/4 sum_j (s2_L,j/43 + s2_T,j/43); Welch-Satterthwaite df over the four variance components; two-sided t, alpha 5%",
                                    outcomes=["a felhasználók hozzáadása csökkenti a KM előnyét", "a felhasználók hozzáadása növeli a KM előnyét",
                                              "nincs kimutatható különbség"], no_data="nincs adat",
                                    completeness="verdict only if both jobs are complete (every pub exactly the manifest's shots, empty problems, correct tags); "
                                                 "exactly one complete job: descriptive branch only"),
                model=dict(name="M1 (fit_M1.json), central", calibration="14th Kingston run (dc6nopeq4uuc73abt9b0) calibration_at_job_time + SPAM (counts_tm1.json)"),
                summary=summ, per_circuit=raw, hashes={f: sha(os.path.join(HERE, f)) for f in files}, model_files=mf)
    save_json(pj, pred)
    h = sha(pj)
    with open(os.path.join(HERE, "predictions_tm2b.sha256"), "w", newline="\n") as f:
        f.write(f"{h}  predictions_tm2b.json\n")
    write_hashes()
    print("predictions_tm2b.json", h)
    print(json.dumps({k: summ[k] for k in ("arms", "blocked", "blocked_sigma_extra", "anchor")}, indent=1, default=float))


if __name__ == "__main__":
    a = sys.argv[1:]

    def opt(flag):
        return int(a[a.index(flag) + 1]) if flag in a else None
    if "--smoke" in a:
        run_smoke(a[a.index("--smoke") + 1])
    if "--build" in a:
        run_build()
    if "--predict" in a:
        run_predict(opt("--part"), opt("--nparts"), opt("--workers") or 1)
    if "--merge-pred" in a:
        run_merge_pred()
    if "--freeze" in a:
        run_freeze()
    if "--rehash" in a:
        run_rehash()
