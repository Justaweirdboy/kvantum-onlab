"""tm3: pre-registered IBM package (terv_tm3.md): does adding users change the KM advantage? Full model T4_4 (4 users + 4 D2D pairs) vs stripped L6
(6 pairs), both 12 binary qubits on the 12-qubit ring, KM (family c) vs penalty (family d) arms, J jobs (config: tm3_config.json) with SPAM and the
8-qubit c8 anchor in every job. Submits nothing; no QiskitRuntimeService. Writes ONLY inside this folder (or an explicit scratch dir for
--smoke / --regress). Everything is read from tm3_config.json; its SHA-256 must equal the hex after 'tm3_config.json SHA-256: ' in terv_tm3.md.

  python pkg_tm3.py --instances                       # fresh instances (seed_start per model), job assignment, overlap scan -> instances.json
  python pkg_tm3.py --regress DIR                     # tm1 seed-5000 T4_4 instance through the tm3 compile path vs the tm1 predictions (scratch DIR)
  python pkg_tm3.py --smoke DIR                       # first T4_4 and first L6 instance, all their arms, into scratch DIR
  python pkg_tm3.py --build [--workers K]             # compile + render everything, manifest (needs terv_tm3.md + .sha256 + config match)
  python pkg_tm3.py --predict [--part k --nparts K]   # M1 (run-15 calibration) on the built ISAs; parts write separate raw files
  python pkg_tm3.py --merge-pred                      # merge the part files -> pred_raw_tm3.json, distributions_tm3.npz
  python pkg_tm3.py --gate                            # power on the merged predictions -> gate_tm3.json (GO / NO-GO)
  python pkg_tm3.py --freeze                          # only if the gate says GO: predictions_tm3.json/.sha256, hashes_tm3.sha256
  python pkg_tm3.py --rehash                          # rewrite hashes_tm3.sha256 only (after selftest_tm3.json)
Run with OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1.
"""
import argparse
import fnmatch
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

import eval_tm3 as EV  # noqa: E402  (light: stdlib only at import time)
import tm_core as C  # noqa: E402
from tm_core import V3, load_json, save_json  # noqa: E402

QPYD = os.path.join(HERE, "qpy")
ISAD = os.path.join(HERE, "isa")
ANCHOR_SRC = os.path.join(K8, "csomag", "qpy", "c8_r3__i1013.qpy")
ANCHOR_SHA = "d435c01a4246d1316925efd5c239d1674bdd454968b41dcf91c6b8287b243cc2"
ANCHOR = EV.ANCHOR
CONFIG, TERV_MD, TERV_SHA = EV.CONFIG, EV.TERV_MD, EV.TERV_SHA
MANIFEST = "circuits_manifest_tm3.json"
GATE_JSON = "gate_tm3.json"
PRED_JSON, PRED_SHA = "predictions_tm3.json", "predictions_tm3.sha256"
HASH_FILE = "hashes_tm3.sha256"
HOSSZ, CSALAD = EV.HOSSZ, EV.CSALAD      # named Delta_len predictions (shared with the evaluator)
KIEG_MD, KIEG_SHA = "terv_tm3_kieg.md", "terv_tm3_kieg.sha256"
PERMS3 = (("km", "pen", "km_shallow"), ("pen", "km_shallow", "km"), ("km_shallow", "km", "pen"),
          ("km_shallow", "pen", "km"), ("pen", "km", "km_shallow"), ("km", "km_shallow", "pen"))


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def cfg():
    c = EV.load_config(HERE)
    EV.validate_arms(c)
    return c


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


def arm_order(k, roles):
    """balanced order of an instance's arms: 2 arms: even k (km, pen), odd k (pen, km); 3 arms: cycle k % 6 through the 6 permutations"""
    if len(roles) == 2:
        assert set(roles) == {"km", "pen"}, roles
        return ["km", "pen"] if k % 2 == 0 else ["pen", "km"]
    assert set(roles) == {"km", "pen", "km_shallow"}, roles
    return list(PERMS3[k % 6])


def cname(model, fam, lam, r, seed):
    return f"{model}_{fam}{'_' + lam if fam == 'd' else ''}_r{r}__i{seed}"


def prefix(model, a):
    return f"{model}_{a['fam']}{'_' + a['lam'] if a['fam'] == 'd' else ''}_r{a['r']}"


def terv_ok():
    return EV.terv_ok(HERE)


def assign_jobs(insts, jobs):
    """instances (any order) -> sorted by seed, k-th gets jobs[k % J]"""
    out = sorted(insts, key=lambda x: x["seed"])
    for k, d in enumerate(out):
        d["job"] = jobs[k % len(jobs)]
    return out


# ----------------------------------------------------------------------------------------------
# M1 with the run-15 calibration
# ----------------------------------------------------------------------------------------------
def fetch_dir(c):
    return os.path.abspath(os.path.join(HERE, c["calibration"]["fetch_dir"]))


def m1_cal():
    import noisy8 as N
    import pkg8q3 as P3
    c = cfg()["calibration"]
    name = c["name"]
    if name not in N._CAL:
        fd = fetch_dir(cfg())
        cj = load_json(os.path.join(fd, c["job_meta"]))["calibration_at_job_time"]
        N._CAL[name] = N.C.Cal(cj, P3.spam_from(os.path.join(fd, c["counts"])), N.RING)     # spam_from reads pubs[].circuit/counts (checked)
    return N


# ----------------------------------------------------------------------------------------------
# Decoder
# ----------------------------------------------------------------------------------------------
def valid_mask(n_users, n_pairs, nq=12):
    """users = clbits 0..n_users-1 (1 bit each); pair k = clbits (n_users+2k, n_users+2k+1), '11' forbidden"""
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
    assert (idict["n"], idict["p"]) == C.SIZES[model], (model, idict["n"], idict["p"])
    inst = C.inst_from_json(idict)
    base = C.BinBase(inst)
    vm = valid_mask(idict["n"], idict["p"], 12)
    assert base.nq == 12 and bool((base.feas == vm).all()), f"decoder != BinBase.feas for {model} i{idict['seed']}"
    oi = opt_indices(idict)
    assert all(vm[i] for i in oi), "optimal index outside the valid set"
    return oi


# ----------------------------------------------------------------------------------------------
# Instances: selection, job assignment, overlap scan
# ----------------------------------------------------------------------------------------------
def _size_by_np():
    return {tuple(v): k for k, v in C.SIZES.items()}


def _size_of(d, default):
    s = d.get("size")
    if s in C.SIZES:
        return s
    if "p" in d:
        return _size_by_np().get((d.get("n", 0), d["p"]), default)
    return default


def extract_pairs(obj, default_size):
    """(size, seed) pairs of one parsed instances*/circuits_manifest* json. Fields handled: 'instances' / 'pool' (list of instance dicts or ints),
    'seeds' (ints), 'circuits'[*].instance (+ circuit 'model'), 'jobs'[J]['instances'][model] (seed lists). Size: entry 'size' > (n, p) of the entry
    (n absent = 0) > file-level 'model' > default_size ('L4' under kodolas_8q = the 8-qubit pair-only packages, else '?')."""
    out = set()
    if not isinstance(obj, dict):
        return out
    fsize = obj["model"] if obj.get("model") in C.SIZES else default_size
    have_dicts = False
    for key in ("instances", "pool"):
        v = obj.get(key)
        if isinstance(v, list):
            for x in v:
                if isinstance(x, dict) and "seed" in x:
                    out.add((_size_of(x, fsize), int(x["seed"])))
                    have_dicts = True
                elif isinstance(x, int):
                    out.add((fsize, int(x)))
    if isinstance(obj.get("seeds"), list) and not have_dicts:       # a bare seed list duplicates the pool; use it only when there is no pool
        out |= {(fsize, int(s)) for s in obj["seeds"] if isinstance(s, int)}
    for c in obj.get("circuits") or []:
        if isinstance(c, dict) and c.get("instance") is not None:
            out.add((c["model"] if c.get("model") in C.SIZES else fsize, int(c["instance"])))
    if isinstance(obj.get("jobs"), dict):
        for jv in obj["jobs"].values():
            ins = jv.get("instances") if isinstance(jv, dict) else None
            if isinstance(ins, dict):
                for m, ss in ins.items():
                    out |= {(m if m in C.SIZES else fsize, int(s)) for s in ss}
    return out


def scan_used(roots, extra_files=()):
    """every instances*.json / circuits_manifest*.json under the roots (recursive) + the extra files -> (set of (size, seed), scanned list)"""
    files = []
    for root in roots:
        for dp, dn, fn in os.walk(root):
            dn[:] = [d for d in dn if d != "__pycache__"]
            for f in fn:
                if fnmatch.fnmatch(f, "instances*.json") or fnmatch.fnmatch(f, "circuits_manifest*.json"):
                    files.append(os.path.join(dp, f))
    files += [p for p in extra_files if os.path.isfile(p)]
    used, scanned = set(), []
    for p in sorted(set(files)):
        default = "L4" if os.path.abspath(p).startswith(K8 + os.sep) else "?"
        pairs = extract_pairs(load_json(p), default)
        used |= pairs
        sizes = {}
        for s, _ in pairs:
            sizes[s] = sizes.get(s, 0) + 1
        scanned.append(dict(file=os.path.relpath(p, TM).replace("\\", "/"), n_pairs=len(pairs), by_size=sizes))
    return used, scanned


def check_overlap(new, used):
    """new, used: sets of (size, seed). Same-size overlap (a '?'-sized used entry counts as every size) must be empty; raw-seed overlaps with
    another size are informational."""
    same = sorted(p for p in new if p in used or ("?", p[1]) in used)
    other = sorted({sd for s, sd in new if any(s2 != s and sd2 == sd for s2, sd2 in used)})
    return same, other


def scan_roots():
    return [os.path.join(TM, d) for d in ("csomag_tm1", "csomag_tm2", "csomag_tm2b")] + [K8], [os.path.join(TM, "instances.json")]


def run_instances():
    terv_ok()                       # a friss peldanyok csak a hash-elt terv utan keszulhetnek (terv_tm3.md)
    if os.path.exists(os.path.join(HERE, "instances.json")):
        raise SystemExit("instances.json mar letezik; nem generalom ujra.")
    c = cfg()
    jobs, n_per = c["jobs"], c["n_per_job"]
    J = len(jobs)
    out, logs = [], []
    for m in c["models"]:
        C.SEED_START = int(c["seed_start"][m])
        nn, pp = C.SIZES[m]
        insts, fl = C.select_instances_full(nn, pp, C.M2, 0, J * n_per, size=m)
        assert fl["complete"] and len(insts) == J * n_per, (m, fl)
        out += assign_jobs(insts, jobs)
        for d in insts:
            d["role"] = "test"
        logs.append(fl)
        C.tlog(f"{m}: tried {fl['tried']}, kept {fl['kept']}, seeds {fl['seed_first']}..{fl['seed_last']}")
    roots, extra = scan_roots()
    used, scanned = scan_used(roots, extra)
    new = {(d["size"], d["seed"]) for d in out}
    assert len(new) == len(out)
    same, other = check_overlap(new, used)
    print("scanned files:")
    for s in scanned:
        print(f"  {s['file']}: {s['n_pairs']} (size, seed) pairs {s['by_size']}")
    print(f"used (size, seed) pairs in total: {len(used)}; same-size overlap with tm3 instances: {len(same)}; "
          f"raw seed numbers also used by another size (info): {len(other)} {other[:10]}")
    assert not same, f"same-size overlap with previously used instances: {same[:10]}"
    own_raw = sorted({sd for s, sd in new if any(s2 != s and sd2 == sd for s2, sd2 in new)})
    print(f"raw seed numbers shared between the two tm3 models (info; different (n, p) -> different instances): {len(own_raw)}")
    C.save_json(os.path.join(HERE, "instances.json"), dict(
        config=c, config_sha256=sha(os.path.join(HERE, CONFIG)), filter_log=logs,
        overlap=dict(files_scanned=scanned, n_used_pairs=len(used), same_size_overlap=[list(p) for p in same],
                     raw_seed_overlap_other_sizes=other, raw_seed_shared_between_tm3_models=len(own_raw),
                     note="sizes of kodolas_8q entries without 'size'/'model' assumed L4 (8-qubit pair-only packages); unknown sizes '?' count as every size"),
        instances=out))


def load_instances(c=None):
    c = c or cfg()
    d = load_json(os.path.join(HERE, "instances.json"))
    pc = d["config"]
    for k in ("jobs", "n_per_job", "models", "seed_start"):
        assert pc[k] == c[k], f"instances.json was generated with a different {k}: {pc[k]} vs {c[k]}"
    J, n_per = len(c["jobs"]), c["n_per_job"]
    groups = {}
    for m in c["models"]:
        g = sorted([x for x in d["instances"] if x["size"] == m], key=lambda x: x["seed"])
        assert len(g) == J * n_per and len({x["seed"] for x in g}) == len(g), m
        for k, x in enumerate(g):
            assert x["job"] == c["jobs"][k % J], (m, x["seed"], x["job"])
        groups[m] = g
    return groups


def job_groups(groups, c):
    """{job: {model: [instance dict, ...] ordered by seed}}"""
    out = {}
    for j in c["jobs"]:
        out[j] = {m: [x for x in groups[m] if x["job"] == j] for m in c["models"]}
        assert all(len(v) == c["n_per_job"] for v in out[j].values())
    return out


# ----------------------------------------------------------------------------------------------
# Compile
# ----------------------------------------------------------------------------------------------
def layout_of(model, fam):
    return load_json(os.path.join(TM, "noisy2", "layouts.json"))[f"{model}|{fam}"]["layout"]


def check_ramps(c):
    """READ-ONLY ramp lookup: raise (never compute / write) if a ramp is missing"""
    import tm_noisy2 as T2
    for m in c["models"]:
        for a in c["arms"][m]:
            fam, lam, r = a["fam"], a["lam"], a["r"]
            if fam == "c":
                if f"{m}|{r}" not in T2.sels()[0]:
                    raise SystemExit(f"ramp missing: sel_km.json has no {m}|{r}; ramps are never computed here")
                continue
            if lam not in T2.LAMF:
                raise SystemExit(f"unknown lambda {lam!r} for {m} (not in tm_noisy2.LAMF {sorted(T2.LAMF)})")
            e = T2.sels()[1].get(f"{m}|{r}")
            if e and lam in e.get("per_lambda", {}):
                continue
            p = os.path.join(T2.ND, "ramps_extra.json")
            d = load_json(p) if os.path.exists(p) else {}
            if f"{m}|{lam}|{r}" not in d:
                raise SystemExit(f"ramp missing: neither sel_penbin.json per_lambda nor noisy2/ramps_extra.json has {m}|{lam}|{r}; never computed here")
    for m in c["models"]:
        for fam in ("c", "d"):
            layout_of(m, fam)


def compile_render(idict, model, fam, lam, r, name):
    """logical circuit via tm_noisy2.logical (exact tm_noisy2 logic; ramps read-only, checked before), transpile (min CZ over seeds 0..9, pinned
    noisy2 layout), ALAP schedule with the run-15 gate times, 156-qubit ISA with 16 dt delays"""
    import pkg8
    import tm_noisy as TN
    import tm_noisy2 as T2
    N = m1_cal()
    cal = cfg()["calibration"]["name"]
    inst = C.inst_from_json(idict)
    qc, qcm = T2.logical(inst, model, fam, lam if fam == "d" else None, r)
    lay = layout_of(model, fam)
    t, bs, czs = V3.transpile_pinned_all(qcm, TN.tgt12(), lay, list(range(10)))
    ops, perm = N.local_ops(t)
    sch = N.C.to_sched(ops, N.cal(cal))
    full = pkg8.render8(ops, perm, name, sch)
    ops2, perm2 = N.extract_full(full)
    assert perm2 == perm and len(perm) == 12 and full.num_clbits == 12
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
    idict, model, fam, lam, r, qdir, idir = args
    name = cname(model, fam, lam, r, idict["seed"])
    t, full, czs, bs, lay = compile_render(idict, model, fam, lam, r, name)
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


def _scratch(outdir):
    qdir, idir = os.path.join(outdir, "qpy"), os.path.join(outdir, "isa")
    os.makedirs(qdir, exist_ok=True)
    os.makedirs(idir, exist_ok=True)
    return qdir, idir


def run_smoke(outdir):
    """compile the first T4_4 and first L6 instance, all their arms, through the build path into outdir; asserts must pass"""
    c = cfg()
    check_ramps(c)
    qdir, idir = _scratch(outdir)
    groups = load_instances(c)
    for m in c["models"]:
        x = groups[m][0]
        oi = check_decoder(x, m)
        for a in c["arms"][m]:
            t0 = time.time()
            res = _build_one((x, m, a["fam"], a["lam"], a["r"], qdir, idir))
            print(f"{res['name']} ({a['role']}): CZ {res['n_cz']} dur {res['duration_us']:.2f} us clbits {res['n_clbits']} "
                  f"delays!=16dt {res['n_delay_not16']} opt_idx {oi} layout {res['layout']} [{time.time()-t0:.0f}s]", flush=True)
            assert res["n_delay_not16"] == 0 and res["n_clbits"] == 12


def run_regress(outdir):
    """tm1's seed-5000 T4_4 instance through the tm3 path (c r4, d 0.25gmax r4): ideal P(opt) must equal predictions_tm1.json and the CZ count the
    tm1 manifest's; durations are reported only (gate times come from the run-15 calibration here, run 13 there)"""
    qdir, idir = _scratch(outdir)
    t1 = os.path.join(TM, "csomag_tm1")
    pool = load_json(os.path.join(t1, "instances_tm1.json"))["pool"]
    x = [d for d in pool if d["seed"] == 5000][0]
    pred = load_json(os.path.join(t1, "predictions_tm1.json"))["per_circuit"]
    man = {cc["name"]: cc for cc in load_json(os.path.join(t1, "circuits_manifest_tm1.json"))["circuits"]}
    oi = check_decoder(x, "T4_4")
    N = m1_cal()
    from qiskit import qpy
    for fam, lam, r, tname in (("c", None, 4, "c_r4__i5000"), ("d", "0.25gmax", 4, "d_r4__i5000")):
        t0 = time.time()
        res = _build_one((x, "T4_4", fam, lam, r, qdir, idir))
        with open(os.path.join(qdir, res["name"] + ".qpy"), "rb") as f:
            full = qpy.load(f)[0]
        ops, perm = N.extract_full(full)
        pid = N.marginal(N.C.ideal_probs(ops), perm)
        p = float(pid[oi].sum())
        want = pred[tname]["ideal"]["p_opt_raw"]
        assert abs(p - want) <= 1e-9, f"{res['name']}: ideal P(opt) {p} != tm1 {want}"
        assert res["n_cz"] == man[tname]["n_cz"], f"{res['name']}: CZ {res['n_cz']} != tm1 {man[tname]['n_cz']}"
        print(f"{res['name']}: ideal P(opt) {p:.12f} == tm1 {want:.12f}; CZ {res['n_cz']} == tm1 {man[tname]['n_cz']}; duration {res['duration_us']:.3f} us "
              f"(tm1 {man[tname]['duration_us']:.3f} us, run-13 gate times) [{time.time()-t0:.0f}s]", flush=True)
    print("REGRESS OK")


# ----------------------------------------------------------------------------------------------
# Job plan (pure)
# ----------------------------------------------------------------------------------------------
def job_pubs(c, seeds_by_model, dur, n):
    """pubs of one job at n shots per arm-instance; model time = sum shots * (duration + rep_delay), SPAM duration spam_dur_s"""
    pubs = [dict(circuit="spam12_zeros", role="spam", shots=c["spam_shots"]), dict(circuit="spam12_ones", role="spam", shots=c["spam_shots"]),
            dict(circuit=ANCHOR, role="anchor", shots=c["anchor_shots"])]
    for k in range(c["n_per_job"]):
        for m in c["models"]:
            s = seeds_by_model[m][k]
            arms = {a["role"]: a for a in c["arms"][m]}
            for role in arm_order(k, [a["role"] for a in c["arms"][m]]):
                a = arms[role]
                pubs.append(dict(circuit=cname(m, a["fam"], a["lam"], a["r"], s), role="arm", shots=n))
    m_ = sum(p["shots"] * (dur.get(p["circuit"], c["spam_dur_s"]) + c["rep_delay_s"]) for p in pubs)
    return pubs, m_, billed(m_)


def choose_shots(c, seeds_by_job, dur):
    """largest multiple of 16 <= shots_cap such that EVERY job's billed estimate <= budget_job_s"""
    n = int(c["shots_cap"]) // 16 * 16
    while n > 0 and max(job_pubs(c, seeds_by_job[j], dur, n)[2] for j in c["jobs"]) > c["budget_job_s"]:
        n -= 16
    if n <= 0:
        raise SystemExit("no shot count fits the per-job budget")
    return n


def run_build(workers=7):
    import shutil
    from concurrent.futures import ProcessPoolExecutor
    from qiskit import qpy
    terv, cfg_sha = terv_ok()
    c = cfg()
    assert workers <= 7
    check_ramps(c)
    os.makedirs(QPYD, exist_ok=True)
    os.makedirs(ISAD, exist_ok=True)
    groups = load_instances(c)
    jg = job_groups(groups, c)
    allinst = [(m, x) for m in c["models"] for x in groups[m]]
    for m, x in allinst:
        check_decoder(x, m)
    work = [(x, m, a["fam"], a["lam"], a["r"], QPYD, ISAD) for m, x in allinst for a in c["arms"][m]]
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
        spam.append(dict(arm="spam", name=s["name"], qpy_file="qpy/" + os.path.basename(dst), qpy_sha256=sha(dst), shots=c["spam_shots"],
                         duration_us=c["spam_dur_s"] * 1e6, measured_physical_qubits=measured_phys(sq),
                         source="kodolas_8q/csomag/qpy (byte-identical)"))
    assert [s["name"] for s in spam] == ["spam12_zeros", "spam12_ones"]
    c1 = [cc for cc in man1["circuits"] if cc["name"] == ANCHOR][0]
    adst = os.path.join(QPYD, ANCHOR + ".qpy")
    shutil.copyfile(ANCHOR_SRC, adst)
    assert sha(adst) == sha(ANCHOR_SRC) == ANCHOR_SHA == c1["qpy_sha256"], "anchor copy is not byte-identical"
    with open(adst, "rb") as f:
        aq = qpy.load(f)[0]
    tgt = V3.H.get_fake().target
    adur = float(aq.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6)
    anchor = dict(name=ANCHOR, model="anchor", arm="anchor_c8_1013", job="both", decoder="bin8", n_users=0, n_pairs=4, nq=8,
                  opt_clbit_indices=[int(c1["opt_clbit_index"])], opt_assignment=c1["opt_assignment"], qpy_file=f"qpy/{ANCHOR}.qpy",
                  qpy_sha256=sha(adst), n_cz=c1.get("n_cz"), duration_us=adur, n_clbits=aq.num_clbits, measured_physical_qubits=measured_phys(aq),
                  source="kodolas_8q/csomag/qpy/c8_r3__i1013.qpy (byte-identical)")
    assert anchor["n_clbits"] == 8
    circuits = [anchor]
    for m, x in allinst:
        oi = check_decoder(x, m)
        for a in c["arms"][m]:
            nm = cname(m, a["fam"], a["lam"], a["r"], x["seed"])
            rr = res[nm]
            circuits.append(dict(name=nm, model=m, role=a["role"], fam=a["fam"], lam=a["lam"], r=a["r"], arm=prefix(m, a), instance=x["seed"],
                                 job=x["job"], decoder="bin12", n_users=x["n"], n_pairs=x["p"], nq=12, opt_clbit_indices=oi,
                                 n_opt=x["exact"]["n_opt"], qpy_file=f"qpy/{nm}.qpy", qpy_sha256=sha(os.path.join(QPYD, nm + ".qpy")),
                                 n_cz=rr["n_cz"], cz_all_seeds=rr["cz_all_seeds"], n_1q_pulses=rr["n_1q_pulses"], n_clbits=rr["n_clbits"],
                                 measured_physical_qubits=rr["measured_physical_qubits"], duration_us=rr["duration_us"],
                                 n_delay_not16=rr["n_delay_not16"], layout=rr["layout"],
                                 source=f"isa/ (level 3, 10 seeds, pinned noisy2 layout, min CZ) + ALAP 16 dt (pkg8.render8, {c['calibration']['name']} gate times)"))
    for cc in circuits[1:]:
        assert cc["n_delay_not16"] == 0 and cc["n_clbits"] == 12, cc["name"]
    dur = {cc["name"]: cc["duration_us"] * 1e-6 for cc in circuits}
    seeds_by_job = {j: {m: [x["seed"] for x in jg[j][m]] for m in c["models"]} for j in c["jobs"]}
    n = choose_shots(c, seeds_by_job, dur)
    jobs, tot_billed = {}, 0.0
    for j in c["jobs"]:
        pubs, m_, b = job_pubs(c, seeds_by_job[j], dur, n)
        assert len(pubs) <= c["max_pubs"] and len({p["circuit"] for p in pubs}) == len(pubs), (j, len(pubs))
        assert b <= c["budget_job_s"]
        tot_billed += b
        jobs[j] = dict(pubs=pubs, n_pubs=len(pubs), total_shots=int(sum(p["shots"] for p in pubs)), model_time_s=m_, billed_estimate_s=b,
                       instances=seeds_by_job[j], tag=f"{c['tag']}_{j}")
    assert tot_billed <= c["qpu_total_cap_s"], f"sum of the billed estimates {tot_billed:.1f} s exceeds qpu_total_cap_s {c['qpu_total_cap_s']}"
    fd = fetch_dir(c)
    man = dict(backend=c["backend"], experiment=c["experiment"], tag=c["tag"], config=c, shots_per_arm_instance=n, models=list(c["models"]),
               arms={m: [dict(a, name_prefix=prefix(m, a)) for a in c["arms"][m]] for m in c["models"]},
               calibration=dict(c["calibration"], job_meta_sha256=sha(os.path.join(fd, c["calibration"]["job_meta"])),
                                counts_sha256=sha(os.path.join(fd, c["calibration"]["counts"]))),
               jobs=jobs, circuits=circuits, spam=spam, budget_job_s=c["budget_job_s"], qpu_total_cap_s=c["qpu_total_cap_s"],
               billed_total_estimate_s=tot_billed, ring12=load_json(os.path.join(C.ROOT, "results_v3", "hw_layout.json"))["ring"],
               runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
               decoders={"bin12": "clbit j = logical qubit j (counts key character j from the right); T4_4: users clbits 0..3, pair k = clbits (4+2k, 5+2k), k<4; "
                                  "L6: pair k = clbits (2k, 2k+1), k<6; pair '11' forbidden (= tm_core.BinBase.feas, asserted per instance); optimal = any optimal "
                                  "assignment (tm_core.bin_index)",
                         "bin8": "anchor only: pair k = clbits (2k, 2k+1), k<4; '11' forbidden"},
               order_rule="pubs: spam0, spam1, anchor, then for k in range(n_per_job): for model in models: that job's k-th instance of the model, its arms in a "
                          "balanced order (2 arms: even k km,pen / odd k pen,km; 3 arms: k%6 through [km,pen,sh],[pen,sh,km],[sh,km,pen],[sh,pen,km],[pen,km,sh],[km,sh,pen])",
               clbit_convention="counts key character j from the right = clbit j = logical qubit j",
               terv_tm3_sha256=terv, tm3_config_sha256=cfg_sha, anchor_sha256=ANCHOR_SHA)
    save_json(os.path.join(HERE, MANIFEST), man)
    for m in c["models"]:
        for a in c["arms"][m]:
            cc = [x for x in circuits if x.get("model") == m and x.get("role") == a["role"]]
            print(m, a["role"], prefix(m, a), "CZ", min(x["n_cz"] for x in cc), max(x["n_cz"] for x in cc), "us", round(min(x["duration_us"] for x in cc), 2),
                  round(max(x["duration_us"] for x in cc), 2), "delays not16", sum(x["n_delay_not16"] for x in cc))
    print(f"shots/arm/inst {n}; " + "; ".join(f"job {j}: {jobs[j]['n_pubs']} pubs, {jobs[j]['total_shots']} shots, model {jobs[j]['model_time_s']:.3f} s, "
                                                 f"billed {jobs[j]['billed_estimate_s']:.3f} s" for j in c["jobs"]) + f"; total billed {tot_billed:.1f} s")


# ----------------------------------------------------------------------------------------------
# Predict (M1, run-15 calibration)
# ----------------------------------------------------------------------------------------------
def _pred_one(cc):
    from qiskit import qpy
    N = m1_cal()
    cal = cfg()["calibration"]["name"]
    with open(os.path.join(HERE, cc["qpy_file"]), "rb") as f:
        full = qpy.load(f)[0]
    ops, perm = N.extract_full(full)
    q, info = N.sim_m1(ops, perm, cal, N.m1_params())
    pv = N.marginal(q, perm)
    pid = N.marginal(N.C.ideal_probs(ops), perm)
    ok = valid_mask(cc["n_users"], cc["n_pairs"], len(perm))

    def met(p):
        raw = float(p[cc["opt_clbit_indices"]].sum())
        v = float(p[ok].sum())
        return dict(p_opt_raw=raw, valid=v, p_opt_post=raw / v if v > 0 else float("nan"))
    return cc["name"], met(pv), met(pid), float(info["dur_us"]), pv.astype(np.float32)


def _store(out, dists, res, k, t0):
    name, m, mi, dur, pv = res
    out[name] = dict(M1=m, ideal=mi, M1_dur_us=dur)
    dists[name] = pv
    print(f"[{time.time()-t0:6.0f}s] {k+1} {name} M1 raw {100*m['p_opt_raw']:.2f}% valid {100*m['valid']:.1f}%", flush=True)


def run_predict(part=None, nparts=None, workers=1):
    from concurrent.futures import ProcessPoolExecutor
    assert workers <= 7
    man = load_json(os.path.join(HERE, MANIFEST))
    assert man["terv_tm3_sha256"] == terv_ok()[0]
    circ = man["circuits"]
    sfx = ""
    if part is not None:
        assert nparts and 0 <= part < nparts
        circ = circ[part::nparts]
        sfx = f"_p{part}"
    pj = os.path.join(HERE, f"pred_raw_tm3{sfx}.json")
    pn = os.path.join(HERE, f"distributions_tm3{sfx}.npz")
    out = load_json(pj)["per_circuit"] if os.path.exists(pj) else {}
    dists = dict(np.load(pn)) if os.path.exists(pn) and out else {}
    todo = [cc for cc in circ if cc["name"] not in out]
    print(f"{len(circ)} circuits in this part, {len(todo)} to do", flush=True)
    t0 = time.time()

    def save():
        np.savez_compressed(pn, **dists)
        save_json(pj, dict(per_circuit=out, time_s=time.time() - t0))
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for k, res in enumerate(ex.map(_pred_one, todo)):
                _store(out, dists, res, k, t0)
                if k % 10 == 9:
                    save()
    else:
        for k, cc in enumerate(todo):
            _store(out, dists, _pred_one(cc), k, t0)
            if k % 10 == 9:
                save()
    save()
    print("predict done", f"{time.time()-t0:.0f}s")


def run_merge_pred():
    import glob
    import shutil
    man = load_json(os.path.join(HERE, MANIFEST))
    out, dists = {}, {}
    parts = sorted(glob.glob(os.path.join(HERE, "pred_raw_tm3_p*.json")))
    assert parts, "no part files"
    for p in parts:
        out.update(load_json(p)["per_circuit"])
        dists.update(dict(np.load(p.replace("pred_raw_tm3_p", "distributions_tm3_p").replace(".json", ".npz"))))
    names = [cc["name"] for cc in man["circuits"]]
    miss = [n for n in names if n not in out or n not in dists]
    assert not miss, f"missing {len(miss)} circuits, e.g. {miss[:3]}"
    assert set(out) == set(names)
    np.savez_compressed(os.path.join(HERE, "distributions_tm3.npz"), **{n: dists[n] for n in names})
    save_json(os.path.join(HERE, "pred_raw_tm3.json"), dict(per_circuit={n: out[n] for n in names}, merged_from=[os.path.basename(p) for p in parts]))
    lg = os.path.join(HERE, "logs", "pred_parts")
    os.makedirs(lg, exist_ok=True)
    for p in parts:
        for q in (p, p.replace("pred_raw_tm3_p", "distributions_tm3_p").replace(".json", ".npz")):
            shutil.move(q, os.path.join(lg, os.path.basename(q)))
    print(f"merged {len(names)} circuits from {len(parts)} parts")


# ----------------------------------------------------------------------------------------------
# Gate: power of the blocked interaction test on the M1 predictions under the scenarios (pure given man, raw, cfg)
# ----------------------------------------------------------------------------------------------
h_loglin, make_factor = EV.h_loglin, EV.make_factor      # one implementation for gate and evaluator


def gate_compute(man, raw, c):
    shots = man["shots_per_arm_instance"]
    alpha = float(c["alpha"])
    jobs = list(man["jobs"])
    T, L = c["models"]
    cm = {x["name"]: x for x in man["circuits"]}
    idx = EV.circuit_index(man)
    P0 = {nm: raw[nm]["M1"]["p_opt_raw"] for nm in cm}
    roles = {m: [a["role"] for a in c["arms"][m]] for m in c["models"]}
    pbar = {m: float(np.mean([P0[nm] for nm, x in cm.items() if x.get("model") == m and x.get("role") in ("km", "pen")])) for m in c["models"]}

    def extra(m, sT):
        return sT if m == T else sT * max(1.0, pbar[m] / pbar[T])

    def arr(m, j, role, kmf, penf):
        f = penf if role == "pen" else kmf
        v = []
        for s in man["jobs"][j]["instances"][m]:
            nm = idx[(m, role, s)]
            v.append(min(max(P0[nm] * f(cm[nm]["n_cz"]), 0.0), 1.0))
        return np.array(v)

    def grp(a, b, ex):
        d = a - b
        sv = float(np.mean((a * (1 - a) + b * (1 - b)) / shots))
        vb = float(d.var(ddof=1))
        return (len(d), float(d.mean()), vb + sv + ex * ex), dict(n=len(d), mean=float(d.mean()), var_between=vb, shot_var=sv, extra=ex)

    def stats(kmf, penf, sT):
        g, det = {}, {}
        for m in c["models"]:
            for j in jobs:
                g[(m, j)], det[f"{m}|{j}"] = grp(arr(m, j, "km", kmf, penf), arr(m, j, "pen", kmf, penf), extra(m, sT))
        out = {"I": EV.with_power(EV.blocked([[g[(L, j)] for j in jobs]], [[g[(T, j)] for j in jobs]], alpha), alpha)}
        for m in c["models"]:
            out[f"Delta_{m}"] = EV.with_power(EV.blocked([[g[(m, j)] for j in jobs]], (), alpha), alpha)
        return out, det

    def shallow(kmf, penf, sT, pairs):
        """pairs: {'Delta_T2': ('km_shallow', 'pen'), 'Delta_len': ('km_shallow', 'km')}"""
        res = {}
        for m in c["models"]:
            if "km_shallow" not in roles[m]:
                continue
            res[m] = {}
            for k, (ra, rb) in pairs.items():
                gg = [grp(arr(m, j, ra, kmf, penf), arr(m, j, rb, kmf, penf), extra(m, sT))[0] for j in jobs]
                res[m][k] = EV.with_power(EV.blocked([gg], (), alpha), alpha)
        return res
    sP, sQ = float(c["sigma_extra_T"]), float(c["sigma_extra_pess"])
    out = dict(shots=shots, jobs=jobs, alpha=alpha, models=list(c["models"]), P_bar_M1=pbar,
               sigma_extra=dict(primary={m: extra(m, sP) for m in c["models"]}, pess={m: extra(m, sQ) for m in c["models"]},
                                pure={m: 0.0 for m in c["models"]}),
               scenarios={})
    for sn, sp in c["scenarios"].items():
        kmf, penf = make_factor(sp["km"]), make_factor(sp["pen"])
        prim, det = stats(kmf, penf, sP)
        pess, _ = stats(kmf, penf, sQ)
        pure, _ = stats(kmf, penf, 0.0)
        res = dict(primary=prim, pess=pess, pure=pure,
                   shallow=shallow(kmf, penf, sP, {"Delta_T2": ("km_shallow", "pen"), "Delta_len": ("km_shallow", "km")}))
        if sn == "M1":
            out["groups_M1"] = det
        out["scenarios"][sn] = res
    out["delta_len_named"] = {}
    for nm, spec in (("hossz", HOSSZ), ("csalad", CSALAD)):
        r = shallow(make_factor(spec), make_factor("none"), sP, {"Delta_len": ("km_shallow", "km")})
        out["delta_len_named"][nm] = {m: v["Delta_len"] for m, v in r.items()}
    gc = c["gate"]
    p1 = out["scenarios"]["M1"]["primary"]["I"]["power"]
    low = {s: out["scenarios"][s]["primary"]["I"]["power"] for s in gc["low_scenarios"]}
    out["gate"] = dict(power_M1=p1, power_low=low, power_M1_min=gc["power_M1_min"], power_low_min=gc["power_low_min"],
                       go=bool(p1 >= gc["power_M1_min"] and min(low.values()) >= gc["power_low_min"]))
    return out


def run_gate():
    terv, cfg_sha = terv_ok()
    c = cfg()
    man = load_json(os.path.join(HERE, MANIFEST))
    assert man["terv_tm3_sha256"] == terv and man["tm3_config_sha256"] == cfg_sha
    raw = load_json(os.path.join(HERE, "pred_raw_tm3.json"))["per_circuit"]
    assert set(raw) == {x["name"] for x in man["circuits"]}
    g = gate_compute(man, raw, c)
    g.update(manifest_sha256=sha(os.path.join(HERE, MANIFEST)), config_sha256=cfg_sha, pred_raw_sha256=sha(os.path.join(HERE, "pred_raw_tm3.json")))
    save_json(os.path.join(HERE, GATE_JSON), g)
    print_gate(g)


def print_gate(g):
    T, L = g["models"]
    print(f"shots {g['shots']}, jobs {g['jobs']}, P_bar(M1) {g['P_bar_M1']}, sigma_extra primary {g['sigma_extra']['primary']}")
    for sn, res in g["scenarios"].items():
        row = [f"{sn:16s}"]
        for v in ("primary", "pess", "pure"):
            i = res[v]["I"]
            row.append(f"{v}: I {100*i['est']:+.2f} SE {100*i['se']:.2f} df {i['df']:.0f} pow {i['power']:.2f}")
        p = res["primary"]
        row.append(f"| dT {100*p['Delta_'+T]['est']:+.2f} (pow {p['Delta_'+T]['power']:.2f}) dL {100*p['Delta_'+L]['est']:+.2f} (pow {p['Delta_'+L]['power']:.2f})")
        print(" ".join(row))
        for m, s in res["shallow"].items():
            print(f"{'':16s} {m}: " + ", ".join(f"{k} {100*x['est']:+.2f} SE {100*x['se']:.2f} pow {x['power']:.2f}" for k, x in s.items()))
    for nm, d in g["delta_len_named"].items():
        for m, x in d.items():
            print(f"Delta_len '{nm}' {m}: {100*x['est']:+.2f} SE {100*x['se']:.2f} pow {x['power']:.2f}")
    gt = g["gate"]
    print(f"GATE: power(M1) {gt['power_M1']:.2f} (>= {gt['power_M1_min']}), low {gt['power_low']} (>= {gt['power_low_min']}) -> {'GO' if gt['go'] else 'NO-GO'}")


# ----------------------------------------------------------------------------------------------
# Freeze / hashes
# ----------------------------------------------------------------------------------------------
def pred_summary(man, raw, gate, c):
    arms = {}
    for m in c["models"]:
        for a in c["arms"][m]:
            rows = [raw[x["name"]] for x in man["circuits"] if x.get("model") == m and x.get("role") == a["role"]]
            arms[f"{m}|{a['role']}"] = dict(arm=prefix(m, a), n=len(rows), mean_raw=float(np.mean([x["M1"]["p_opt_raw"] for x in rows])),
                                            mean_valid=float(np.mean([x["M1"]["valid"] for x in rows])),
                                            mean_post=float(np.mean([x["M1"]["p_opt_post"] for x in rows])),
                                            mean_ideal=float(np.mean([x["ideal"]["p_opt_raw"] for x in rows])))
    a8 = raw.get(ANCHOR)
    return dict(arms=arms, groups=gate["groups_M1"], blocked=gate["scenarios"]["M1"]["primary"], gate=gate,
                anchor=dict(M1_p_opt_raw=a8["M1"]["p_opt_raw"], M1_valid=a8["M1"]["valid"], ideal=a8["ideal"]["p_opt_raw"]) if a8 else None)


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
    with open(os.path.join(HERE, PRED_SHA)) as f:
        want = f.read().split()[0]
    assert sha(os.path.join(HERE, PRED_JSON)) == want
    write_hashes()
    print(f"{HASH_FILE} rewritten,", len(hashable_files()), "files")


def run_freeze():
    pj = os.path.join(HERE, PRED_JSON)
    if os.path.exists(pj):
        raise SystemExit("predictions_tm3.json is already frozen")
    terv, cfg_sha = terv_ok()
    kp, ks = os.path.join(HERE, KIEG_MD), os.path.join(HERE, KIEG_SHA)
    if not (os.path.isfile(kp) and os.path.isfile(ks)):
        raise SystemExit(f"{KIEG_MD} and {KIEG_SHA} are required for the freeze; not freezing.")
    kieg = sha(kp)
    if kieg != open(ks).read().split()[0].lower():
        raise SystemExit(f"{KIEG_MD} ({kieg}) does not match {KIEG_SHA}; not freezing.")
    c = cfg()
    man = load_json(os.path.join(HERE, MANIFEST))
    assert man["terv_tm3_sha256"] == terv and man["tm3_config_sha256"] == cfg_sha
    gp = os.path.join(HERE, GATE_JSON)
    if not os.path.exists(gp):
        raise SystemExit("gate_tm3.json is missing: run --gate first; not freezing.")
    gate = load_json(gp)
    if not gate.get("gate", {}).get("go"):
        raise SystemExit("the gate says NO-GO; not freezing.")
    for k, p in (("manifest_sha256", MANIFEST), ("config_sha256", CONFIG), ("pred_raw_sha256", "pred_raw_tm3.json")):
        if gate.get(k) != sha(os.path.join(HERE, p)):
            raise SystemExit(f"gate_tm3.json is stale ({k} differs from the current {p}); rerun --gate. Not freezing.")
    raw = load_json(os.path.join(HERE, "pred_raw_tm3.json"))["per_circuit"]
    assert set(raw) == {x["name"] for x in man["circuits"]}
    summ = pred_summary(man, raw, gate, c)
    files = [TERV_MD, TERV_SHA, KIEG_MD, KIEG_SHA, CONFIG, MANIFEST, GATE_JSON, "eval_tm3.py", "run_ibm_tm3.py", "pkg_tm3.py", "distributions_tm3.npz", "pred_raw_tm3.json",
             "instances.json"] + [x["qpy_file"] for x in man["circuits"]] + [s["qpy_file"] for s in man["spam"]]
    mf = {}
    for rel in ("pkg8q3.py", "pkg8.py", "noisy8.py", "enc8.py"):
        mf["kodolas_8q/" + rel] = sha(os.path.join(K8, rel))
    for rel in ("tm_core.py", "tm_noisy.py", "tm_noisy2.py", "sel_km.json", "sel_penbin.json", "noisy2/layouts.json", "noisy2/ramps_extra.json"):
        p = os.path.join(TM, rel)
        if os.path.exists(p):
            mf["teljes_modell/" + rel] = sha(p)
        else:
            assert rel == "noisy2/ramps_extra.json", rel
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        mf[rel] = sha(os.path.join(C.ROOT, rel))
    fd = fetch_dir(c)
    for k in ("job_meta", "counts"):
        p = os.path.join(fd, c["calibration"][k])
        mf[os.path.relpath(p, os.path.join(TM, "..")).replace("\\", "/")] = sha(p)
    n_per, jobs = c["n_per_job"], c["jobs"]
    pred = dict(title="tm3: effect of adding users on the KM advantage, T4_4 vs L6 (12 binary qubits each), J jobs; pre-registered descriptive M1 prediction",
                status="frozen BEFORE any hardware data; submission is decided by the parent session",
                terv=dict(terv_tm3_md=terv, terv_tm3_kieg_md=kieg, tm3_config_sha256=cfg_sha),
                jobs={j: dict(instances=man["jobs"][j]["instances"], n_pubs=man["jobs"][j]["n_pubs"], total_shots=man["jobs"][j]["total_shots"],
                              billed_estimate_s=man["jobs"][j]["billed_estimate_s"]) for j in jobs},
                shots_per_arm_instance=man["shots_per_arm_instance"],
                decision_rules=dict(alpha=c["alpha"], n_per_group_job=n_per, jobs=jobs,
                                    method="I = mean over the complete jobs of I_j, I_j = mean Delta_L,j - mean Delta_T,j, Delta_i = P_KM - P_pen (raw P(opt)); "
                                           "SE^2 = 1/J_c^2 sum_j sum_m s2_{m,j}/n_{m,j}; Welch-Satterthwaite df over the 2 J_c components; two-sided t, alpha 5%",
                                    secondary_ratio_tests="másodlagos próba (no verdict): Mbar_{m,a} = mean frozen M1 p_opt_raw of arm role a over the instances of the complete jobs; "
                                                          "Z_i = P_km,i/Mbar_km - P_pen,i/Mbar_pen per instance (raw hw P(opt)); Z_T, Z_L blocked over the complete jobs, "
                                                          "Z_L - Z_T two-sample like I; W_i = P_sh,i/Mbar_sh - P_km,i/Mbar_km (model with km_shallow) -> W_T; "
                                                          "descriptive R_{m,a} = mean hw P / Mbar, rho_m = R_km/R_pen, rho_L/rho_T, R_sh/R_km with a job-stratified bootstrap 95% CI",
                                    outcomes=[EV.V_DEC, EV.V_INC, EV.V_NONE], no_data=EV.V_NODATA, one_job=EV.V_ONE,
                                    completeness="a job counts only if every pub has exactly the manifest's shots, empty problems, correct tags; >= 2 complete jobs: "
                                                 "verdict over the complete jobs; exactly one: descriptive branch only; none: nincs adat"),
                model=dict(name="M1 (fit_M1.json), central", calibration=f"{c['calibration']['name']}: {c['calibration']['fetch_dir']} calibration_at_job_time + SPAM"),
                summary=summ, per_circuit=raw, hashes={f: sha(os.path.join(HERE, f)) for f in files}, model_files=mf)
    save_json(pj, pred)
    h = sha(pj)
    with open(os.path.join(HERE, PRED_SHA), "w", newline="\n") as f:
        f.write(f"{h}  {PRED_JSON}\n")
    write_hashes()
    print(PRED_JSON, h)
    print(json.dumps({k: summ[k] for k in ("arms", "blocked", "anchor")}, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--instances", action="store_true")
    ap.add_argument("--smoke", metavar="DIR")
    ap.add_argument("--regress", metavar="DIR")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--predict", action="store_true")
    ap.add_argument("--part", type=int, default=None)
    ap.add_argument("--nparts", type=int, default=None)
    ap.add_argument("--merge-pred", action="store_true")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--rehash", action="store_true")
    a = ap.parse_args()
    if a.workers is not None and not (1 <= a.workers <= 7):
        ap.error("--workers must be 1..7")
    if a.instances:
        run_instances()
    if a.regress:
        run_regress(a.regress)
    if a.smoke:
        run_smoke(a.smoke)
    if a.build:
        run_build(a.workers or 7)
    if a.predict:
        run_predict(a.part, a.nparts, a.workers or 1)
    if a.merge_pred:
        run_merge_pred()
    if a.gate:
        run_gate()
    if a.freeze:
        run_freeze()
    if a.rehash:
        run_rehash()


if __name__ == "__main__":
    main()
