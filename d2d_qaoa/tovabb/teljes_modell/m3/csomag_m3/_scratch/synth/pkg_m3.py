"""m3gep: pre-registered IBM package for ONE m = 3 candidate (terv_m3.md 7-8, terv_m3_kieg.md 4; machine plan terv_m3_gep.md), ported from pkg_tm4.py.
One model (config "model", e.g. T2_3), two arms A and B (e.g. c3 / d3, or c3 / o3km|o3pen on L4), one common depth r, J jobs (default A-E) with fresh instances.
Primary contrast Z_i = P_A,i / Mbar_A - P_B,i / Mbar_B (raw hardware P(opt); Mbar = mean frozen M1 raw P(opt) of the arm over ALL run instances).
Submits nothing; no QiskitRuntimeService. Writes ONLY inside this folder (or the explicit scratch DIR of --smoke). Shared files (tm_core, tm_noisy*, noisy2/*,
sel_*.json, instances.json, kodolas_8q/*, m3/*.py|json, m3/noisy/*) are only READ: m3_noisy.get_layout/get_isa/one/log are NEVER called (they write into m3/noisy).

  python pkg_m3.py --instances                         # fresh instances from seed_start, job blocks (seed order), overlap scan on (n, p, m, seed) -> instances_m3gep.json
  python pkg_m3.py --build [--workers K]               # compile + render (resumable), manifest; needs terv_m3_gep.md (written before the build)
  python pkg_m3.py --predict [--part k --nparts n]     # M1 (q1 calibration, fit_M1 params, as m3_noisy.one) on every manifest circuit (anchor included)
  python pkg_m3.py --merge-pred                        # part files -> pred_raw_m3.json, distributions_m3.npz
  python pkg_m3.py --gate [--claude-usage-pct X] [--qpu-remaining S]   # power etc. on the RUN instances -> gate_m3.json, logs/gate_m3.log
  python pkg_m3.py --freeze --review-ok                # only if the gate's machine conditions are GO: predictions_m3.json/.sha256, hashes_m3.sha256
  python pkg_m3.py --rehash                            # rewrite hashes_m3.sha256 only
  python pkg_m3.py --smoke DIR                         # 1 job x 2 instances end-to-end into the scratch package DIR (relaxed scratch config, dummy terv_m3_gep.md)
Run with OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1.
"""
import argparse
import fnmatch
import hashlib
import json
import math
import os
import shutil
import sys
import time

sys.dont_write_bytecode = True
for _v in ("AER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))                   # m3/csomag_m3
M3D = os.path.abspath(os.path.join(HERE, ".."))                     # m3
TM = os.path.abspath(os.path.join(M3D, ".."))                       # teljes_modell
K8 = os.path.abspath(os.path.join(TM, "..", "kodolas_8q"))
sys.path.insert(0, M3D)
sys.path.insert(0, TM)
sys.path.insert(0, K8)
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import m3_core as M  # noqa: E402
import m3_noisy as MN  # noqa: E402   (read-only use: logical, sel_entry; its writers are never called)
import m3_o3 as O  # noqa: E402
import tm_core as C  # noqa: E402
from tm_core import V3, load_json, save_json  # noqa: E402

PKG = HERE                       # package directory (the scratch DIR for --smoke)
CONFIG = "m3gep_config.json"
TERV_MD, TERV_SHA = "terv_m3.md", "terv_m3.sha256"                   # in m3/
KIEG_MD, KIEG_SHA = "terv_m3_kieg.md", "terv_m3_kieg.sha256"         # in m3/
GEP_MD = "terv_m3_gep.md"                                            # in the package; written (and hashed) before the build
M3_CODE = ("m3_core.py", "m3_o3.py", "m3_noisy.py", "m3_gate.py")    # the m3 code files this package uses (hashes checked against terv_m3(_kieg).sha256)
INSTANCES, MANIFEST = "instances_m3gep.json", "circuits_manifest_m3.json"
PRED_RAW, DISTS = "pred_raw_m3.json", "distributions_m3.npz"
GATE_JSON = "gate_m3.json"
PRED_JSON, PRED_SHA, HASH_FILE = "predictions_m3.json", "predictions_m3.sha256", "hashes_m3.sha256"
ANCHOR_SRC = os.path.join(K8, "csomag", "qpy", "c8_r3__i1013.qpy")
ANCHOR_SHA = "d435c01a4246d1316925efd5c239d1674bdd454968b41dcf91c6b8287b243cc2"
ANCHOR = "c8_r3__i1013"
CAL = "q1"                       # M1 calibration (as m3_noisy.one); also the ALAP gate times of the render
ARMS = ("c3", "d3", "o3km", "o3pen")
ROLES = ("A", "B")

sys.path.insert(0, HERE)


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def P(*a):
    return os.path.join(PKG, *a)


def tee(path, s):
    print(s, flush=True)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "a", encoding="utf-8") as f:
        f.write(s + "\n")


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


# ----------------------------------------------------------------------------------------------
# config, hashes of the planning files
# ----------------------------------------------------------------------------------------------
def cfg():
    with open(P(CONFIG), encoding="utf-8") as f:
        c = json.load(f)
    assert c["model"] in M.SIZES3, c["model"]
    assert c["arm_a"] in ARMS and c["arm_b"] in ARMS and c["arm_a"] != c["arm_b"], (c["arm_a"], c["arm_b"])
    assert isinstance(c["r"], int) and c["r"] >= 1
    assert 1 <= len(c["jobs"]) <= 8 and c["n_per_job"] >= 2, "job-blocked variance needs >= 2 instances per job"
    assert c["shots_per_arm_instance"] % 16 == 0 and c["spam_shots"] % 16 == 0 and c["anchor_shots"] % 16 == 0
    n, p = M.SIZES3[c["model"]]
    if any(a.startswith("o3") for a in (c["arm_a"], c["arm_b"])):
        assert n == 0, "o3 arms exist only for L(p) models (n = 0)"
    return c


def reading_kind(c):
    """'KM' wording for the T-model c3-vs-d3 candidates, 'A' wording (the A arm's M1-relative extra loss) otherwise"""
    return "KM" if (c["model"].startswith("T") and c["arm_a"] == "c3" and c["arm_b"] == "d3") else "A"


def find_sha_lines(path):
    want = {}
    with open(path, encoding="utf-8") as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 2:
                want[p[1].lstrip("*")] = p[0].lower()
    return want


def terv_ok(gep=True):
    """terv_m3.md / terv_m3_kieg.md and the m3 code files this package uses must match terv_m3.sha256 / terv_m3_kieg.sha256 (the later list overrides);
    terv_m3_gep.md must exist in the package. Returns the hashes."""
    want = find_sha_lines(os.path.join(M3D, TERV_SHA))
    want.update(find_sha_lines(os.path.join(M3D, KIEG_SHA)))
    for fn in (TERV_MD, KIEG_MD) + M3_CODE:
        if fn not in want:
            raise SystemExit(f"{fn} is not listed in {TERV_SHA}/{KIEG_SHA}; refusing.")
        got = sha(os.path.join(M3D, fn)) if os.path.isfile(os.path.join(M3D, fn)) else None
        if got != want[fn]:
            raise SystemExit(f"{fn} ({got}) does not match the registered hash ({want[fn]}); refusing.")
    out = dict(terv=want[TERV_MD], kieg=want[KIEG_MD], gep=None, cfg=sha(P(CONFIG)))
    if gep:
        if not os.path.isfile(P(GEP_MD)):
            raise SystemExit(f"{GEP_MD} is missing in {PKG}: the machine plan is written and hashed BEFORE --build / --predict; refusing.")
        out["gep"] = sha(P(GEP_MD))
    return out


# ----------------------------------------------------------------------------------------------
# decoders (dispatch on the arm's encoding)
# ----------------------------------------------------------------------------------------------
def enc_of(arm):
    return "bin3" if arm in ("c3", "d3") else "o3"


def nq_of(model, arm):
    n, p = M.SIZES3[model]
    return M.nq3(n, p) if enc_of(arm) == "bin3" else O.nq_o3(p)


def valid_mask(dec, n, p, nq):
    """bin3: user i = bits (2i, 2i+1), '11' forbidden, pairs all valid; o3: each 3-bit register weight <= 1; bin8 (anchor): pair k = (2k, 2k+1), '11' forbidden"""
    a = np.arange(1 << nq)
    ok = np.ones(len(a), bool)
    if dec == "bin3":
        assert nq == 2 * n + 2 * p
        for i in range(n):
            ok &= ((a >> (2 * i)) & 3) != 3
    elif dec == "o3":
        assert nq == 3 * p and n == 0
        for k in range(p):
            ok &= np.isin((a >> (3 * k)) & 7, (0, 1, 2, 4))
    elif dec == "bin8":
        assert nq == 8
        for k in range(p):
            ok &= ((a >> (2 * k)) & 3) != 3
    else:
        raise ValueError(dec)
    return ok


def check_decoder(idict, model, arm):
    """mask == Bin3Base.feas / O3Base.feas; optimal indices from bin3_index / o3_index; all optimal indices valid"""
    inst = C.inst_from_json(idict)
    n, p = M.SIZES3[model]
    assert (idict["n"], idict["p"], idict["m"]) == (n, p, 3), (model, idict["n"], idict["p"], idict["m"])
    dec = enc_of(arm)
    base = M.Bin3Base(inst) if dec == "bin3" else O.O3Base(inst)
    vm = valid_mask(dec, n, p, base.nq)
    assert bool((base.feas == vm).all()), f"decoder != Base.feas for {model}/{arm} i{idict['seed']}"
    X = np.array(idict["exact"]["opt_assignments"])
    oi = [int(v) for v in np.unique(M.bin3_index(inst, X) if dec == "bin3" else O.o3_index(inst, X))]
    assert all(vm[i] for i in oi), "optimal index outside the valid set"
    return oi, base.nq


# ----------------------------------------------------------------------------------------------
# layouts / ramps (READ ONLY; the m3_noisy writers are never called)
# ----------------------------------------------------------------------------------------------
LAYOUTS = os.path.join(M3D, "noisy", "layouts.json")


def layout_of(model, arm):
    shared = model.startswith("T") and arm in ("c3", "d3")          # as m3_noisy.get_layout: the T models' two arms share one layout
    k = f"{model}|c3+d3" if shared else f"{model}|{arm}"
    d = load_json(LAYOUTS)
    if k not in d:
        raise SystemExit(f"layout key {k!r} is missing from {LAYOUTS}; it is never created here (it would be written into m3/noisy); run m3_noisy first. Stopping.")
    return d[k]["layout"]


def sel_path(model, arm):
    return os.path.join(M3D, f"sel_{'c3' if arm == 'o3km' else arm}_{model}.json")


def check_arms(c):
    for arm in (c["arm_a"], c["arm_b"]):
        if not os.path.isfile(sel_path(c["model"], arm)):
            raise SystemExit(f"ramp file {sel_path(c['model'], arm)} missing")
        e = MN.sel_entry(c["model"], arm, c["r"])
        assert "dg" in e and "db" in e and (arm not in ("d3", "o3pen") or "lam_f" in e), (arm, e)
        layout_of(c["model"], arm)


# ----------------------------------------------------------------------------------------------
# Instances: selection, job blocks, overlap scan on (n, p, m, seed)
# ----------------------------------------------------------------------------------------------
def _np_of_size(s):
    for tab in (M.SIZES3, C.SIZES):
        if s in tab:
            return tuple(tab[s])
    return None


def extract_keys(obj, default_m, default_size_hint=None):
    """(n, p, m, seed) keys of one parsed instances*/circuits_manifest* json; None for n/p/m = unknown (matches anything with the same seed)"""
    out = set()
    if not isinstance(obj, dict):
        return out
    fsize = obj.get("model") if isinstance(obj.get("model"), str) else default_size_hint

    def key(d, seed, size_fallback):
        n = d.get("n") if isinstance(d.get("n"), int) else None
        p = d.get("p") if isinstance(d.get("p"), int) else None
        if n is None or p is None:
            np_ = _np_of_size(d.get("size") or d.get("model") or size_fallback)
            n, p = np_ if np_ else (None, None)
        m = d.get("m") if isinstance(d.get("m"), int) else default_m
        return (n, p, m, int(seed))
    for k in ("instances", "pool"):
        v = obj.get(k)
        if isinstance(v, list):
            for x in v:
                if isinstance(x, dict) and "seed" in x:
                    out.add(key(x, x["seed"], fsize))
                elif isinstance(x, int):
                    out.add(key({}, x, fsize))
    if isinstance(obj.get("seeds"), list):
        out |= {key({}, s, fsize) for s in obj["seeds"] if isinstance(s, int)}
    for cc in obj.get("circuits") or []:
        if isinstance(cc, dict) and cc.get("instance") is not None:
            out.add(key(cc, cc["instance"], fsize))
    if isinstance(obj.get("jobs"), dict):
        for jv in obj["jobs"].values():
            ins = jv.get("instances") if isinstance(jv, dict) else None
            if isinstance(ins, dict):
                for mname, ss in ins.items():
                    out |= {key({"model": mname}, s, fsize) for s in ss if isinstance(s, int)}
            elif isinstance(ins, list):
                out |= {key({}, s, fsize) for s in ins if isinstance(s, int)}
    return out


def scan_used(roots, exclude_dirs=()):
    files = []
    ex = [os.path.abspath(e) for e in exclude_dirs]
    for root in roots:
        for dp, dn, fn in os.walk(root):
            dn[:] = [d for d in dn if d != "__pycache__" and not any(os.path.abspath(os.path.join(dp, d)) == e for e in ex)]
            for f in fn:
                if fnmatch.fnmatch(f, "instances*.json") or fnmatch.fnmatch(f, "circuits_manifest*.json"):
                    files.append(os.path.join(dp, f))
    used, scanned = set(), []
    for p in sorted(set(files)):
        ap = os.path.abspath(p)
        default_m = 3 if ap.startswith(M3D + os.sep) else 2
        hint = "L4" if ap.startswith(K8 + os.sep) else None
        try:
            keys = extract_keys(load_json(p), default_m, hint)
        except Exception as e:                                       # an unreadable file must not silently pass
            raise SystemExit(f"cannot read {p} for the overlap scan: {e!r}")
        used |= keys
        scanned.append(dict(file=os.path.relpath(p, os.path.join(TM, "..")).replace("\\", "/"), n_keys=len(keys)))
    return used, scanned


def check_overlap(new, used):
    """new: {(n, p, m, seed)}; exact overlap, plus unknown-size entries (None) count as a match on the seed (conservative)"""
    same = sorted(k for k in new if k in used or any(u[3] == k[3] and (u[0] is None or u[1] is None) and u[2] in (None, k[2]) for u in used))
    other = sorted({k[3] for k in new if any(u[3] == k[3] and u[:3] != k[:3] for u in used)})
    return same, other


def run_instances():
    terv_ok(gep=False)
    ip = P(INSTANCES)
    if os.path.exists(ip):
        raise SystemExit(f"{INSTANCES} already exists; not regenerating.")
    lg = P("logs", "instances_m3gep.log")
    c = cfg()
    jobs, n_per = c["jobs"], c["n_per_job"]
    need = len(jobs) * n_per
    C.SEED_START = int(c["seed_start"])
    n, p = M.SIZES3[c["model"]]
    t0 = time.time()
    insts, fl = C.select_instances_full(n, p, M.M3, 0, need, size=c["model"])
    assert fl["complete"] and len(insts) == need, fl
    insts = sorted(insts, key=lambda x: x["seed"])
    for k, d in enumerate(insts):                               # contiguous blocks in seed order
        d["job"] = jobs[k // n_per]
        d["k_in_job"] = k % n_per
        d["arm_order"] = ["A", "B"] if (k % n_per) % 2 == 0 else ["B", "A"]
        d["role"] = "test"
    tee(lg, f"{c['model']}: n={n} p={p} m=3 seed_start {C.SEED_START}; tried {fl['tried']}, kept {fl['kept']} (rej greedy-optimal {fl['rej_greedy_optimal']}, "
            f"rej p_rand {fl['rej_p_rand']}, both {fl['rej_both']}), seeds {fl['seed_first']}..{fl['seed_last']} [{time.time()-t0:.0f}s]")
    used, scanned = scan_used([TM, K8], exclude_dirs=[HERE, PKG])
    new = {(d["n"], d["p"], d["m"], d["seed"]) for d in insts}
    assert len(new) == len(insts)
    same, other = check_overlap(new, used)
    tee(lg, f"scanned {len(scanned)} files; used (n, p, m, seed) keys: {len(used)}; overlap with the new instances: {len(same)}; "
            f"raw seed numbers also used under another (n, p, m) (info): {len(other)} {other[:10]}")
    for s in scanned:
        tee(lg, f"  {s['file']}: {s['n_keys']}")
    assert not same, f"overlap with previously used instances: {same[:10]}"
    tee(lg, "jobs: " + str({j: sum(1 for d in insts if d['job'] == j) for j in jobs}))
    save_json(ip, dict(config=c, config_sha256=sha(P(CONFIG)), filter_log=[fl],
                       overlap=dict(files_scanned=scanned, n_used_keys=len(used), overlap_n_p_m_seed=[list(k) for k in same], raw_seed_overlap_other_keys=other,
                                    note="key (n, p, m, seed); entries without size info count as a match on the seed; csomag_m3 itself is not scanned"),
                       instances=insts))
    tee(lg, f"{INSTANCES} written")


def load_instances(c):
    d = load_json(P(INSTANCES))
    pc = d["config"]
    for k in ("model", "jobs", "n_per_job", "seed_start"):
        assert pc[k] == c[k], f"{INSTANCES} was generated with a different {k}: {pc[k]} vs {c[k]}"
    g = sorted(d["instances"], key=lambda x: x["seed"])
    assert len(g) == len(c["jobs"]) * c["n_per_job"] and len({x["seed"] for x in g}) == len(g)
    for k, x in enumerate(g):
        assert x["job"] == c["jobs"][k // c["n_per_job"]] and x["arm_order"] == (["A", "B"] if (k % c["n_per_job"]) % 2 == 0 else ["B", "A"]), (x["seed"], x["job"])
    return g


# ----------------------------------------------------------------------------------------------
# Compile
# ----------------------------------------------------------------------------------------------
def cname(model, arm, r, seed):
    return f"{model}_{arm}_r{r}__i{seed}"


def compile_render(idict, model, arm, r, name):
    """logical circuit via m3_noisy.logical, transpile (min CZ over seeds 0..9, pinned layout read from m3/noisy/layouts.json), ALAP schedule with the q1 gate times,
    156-qubit ISA with 16 dt delays (pkg8.render8), ideal check < 1e-6 against Statevector(logical)"""
    import noisy8 as N8
    import pkg8
    import tm_noisy as TN
    from qiskit.quantum_info import Statevector
    inst = C.inst_from_json(idict)
    qc = MN.logical(model, arm, inst, r)
    lay = layout_of(model, arm)
    t, bs, czs = V3.transpile_pinned_all(V3.with_measure(qc), TN.tgt12(), lay, list(range(10)))
    ops, perm = N8.local_ops(t)
    sch = N8.C.to_sched(ops, N8.cal(CAL))
    full = pkg8.render8(ops, perm, name, sch)
    ops2, perm2 = N8.extract_full(full)
    nq = nq_of(model, arm)
    assert perm2 == perm and len(perm) == nq and full.num_clbits == nq, (len(perm), nq)
    assert float(np.abs(N8.marginal(N8.C.ideal_probs(ops2), perm2) - N8.marginal(N8.C.ideal_probs(ops), perm)).max()) < 1e-9
    pid = np.abs(Statevector(qc).data) ** 2
    dev = float(np.abs(N8.marginal(N8.C.ideal_probs(ops2), perm2) - pid).max())
    assert dev < 1e-6, f"{name}: ideal deviation {dev}"
    return t, full, czs, bs, lay, dev


def measured_phys(full):
    m = {}
    for ci in full.data:
        if ci.operation.name == "measure":
            m[full.find_bit(ci.clbits[0]).index] = full.find_bit(ci.qubits[0]).index
    return [m[j] for j in range(len(m))]


def build_key(idict, model, arm, r, name):
    """SHA-256 of everything the circuit is computed from (instance, ramp entry, layouts.json entry, sel file, m3 code, name): stale meta/qpy of changed inputs are never reused"""
    lay = layout_of(model, arm)
    code = {f: sha(os.path.join(M3D, f)) for f in M3_CODE}
    return hashlib.sha256(json.dumps([idict, MN.sel_entry(model, arm, r), lay, sha(sel_path(model, arm)), sha(LAYOUTS), code, name, CAL],
                                     sort_keys=True, default=float).encode()).hexdigest()


def _build_one(args):
    from qiskit import qpy
    idict, model, arm, r, qdir, idir = args
    name = cname(model, arm, r, idict["seed"])
    mp = os.path.join(idir, name + "_meta.json")
    pq, pt = os.path.join(qdir, name + ".qpy"), os.path.join(idir, name + "_t.qpy")
    key = build_key(idict, model, arm, r, name)
    if os.path.exists(mp) and os.path.exists(pq) and os.path.exists(pt):
        old = load_json(mp)
        if old.get("build_key") == key and old.get("qpy_sha256") == sha(pq) and old.get("t_sha256") == sha(pt):
            return old                                              # finished earlier with identical inputs and intact files (resumable build)
    t, full, czs, bs, lay, dev = compile_render(idict, model, arm, r, name)
    with open(pt, "wb") as f:
        qpy.dump(t, f)
    with open(pq, "wb") as f:
        qpy.dump(full, f)
    tgt = V3.H.get_fake().target
    oc = full.count_ops()
    res = dict(name=name, n_cz=int(oc.get("cz", 0)), cz_all_seeds=[int(c) for c in czs], best_tseed=int(bs),
               n_1q_pulses=int(oc.get("sx", 0) + oc.get("x", 0)), n_clbits=full.num_clbits,
               duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
               n_delay_not16=int(sum(1 for ci in full.data if ci.operation.name == "delay" and ci.operation.duration % 16)),
               measured_physical_qubits=measured_phys(full), layout=[int(v) for v in lay], ideal_dev=dev,
               build_key=key, qpy_sha256=sha(pq), t_sha256=sha(pt))
    save_json(mp, res)                                              # written last: marks the circuit as finished
    return res


# ----------------------------------------------------------------------------------------------
# Job plan (pure)
# ----------------------------------------------------------------------------------------------
def job_pubs(c, order, dur):
    """pubs of one job: spam0, spam1, anchor, then the job's instances in seed order, arms in the instance's order (A,B / B,A alternating).
    order: [(seed, [roles])]; dur: circuit name -> seconds"""
    shots = int(c["shots_per_arm_instance"])
    pubs = [dict(circuit="spam12_zeros", role="spam", shots=c["spam_shots"]), dict(circuit="spam12_ones", role="spam", shots=c["spam_shots"]),
            dict(circuit=ANCHOR, role="anchor", shots=c["anchor_shots"])]
    arm_of = {"A": c["arm_a"], "B": c["arm_b"]}
    for seed, roles in order:
        for role in roles:
            pubs.append(dict(circuit=cname(c["model"], arm_of[role], c["r"], seed), role="arm", shots=shots, arm_role=role, seed=seed))
    m_ = sum(p["shots"] * (dur.get(p["circuit"], c["spam_dur_s"]) + c["rep_delay_s"]) for p in pubs)
    return pubs, m_, billed(m_)


def circuit_entry(c, role, x, rr, qd):
    arm = c["arm_a"] if role == "A" else c["arm_b"]
    nm = cname(c["model"], arm, c["r"], x["seed"])
    oi, nq = check_decoder(x, c["model"], arm)
    n, p = M.SIZES3[c["model"]]
    return dict(name=nm, model=c["model"], role=role, arm=arm, r=c["r"], instance=x["seed"], seed=x["seed"], job=x["job"], decoder=enc_of(arm),
                n_users=n, n_pairs=p, nq=nq, opt_clbit_indices=oi, n_opt=int(x["exact"]["n_opt"]), rand_p_opt=int(x["exact"]["n_opt"]) / 2 ** nq,
                qpy_file=f"qpy/{nm}.qpy", qpy_sha256=sha(os.path.join(qd, nm + ".qpy")), n_cz=rr["n_cz"], cz_all_seeds=rr["cz_all_seeds"],
                n_1q_pulses=rr["n_1q_pulses"], n_clbits=rr["n_clbits"], measured_physical_qubits=rr["measured_physical_qubits"],
                duration_us=rr["duration_us"], n_delay_not16=rr["n_delay_not16"], layout=rr["layout"],
                source=f"isa/ (level 3, 10 seeds, pinned layout from m3/noisy/layouts.json, min CZ) + ALAP 16 dt (pkg8.render8, {CAL} gate times)")


def assemble(c, insts, res, tv):
    from qiskit import qpy
    qd = P("qpy")
    os.makedirs(qd, exist_ok=True)
    man1 = load_json(os.path.join(K8, "csomag", "circuits_manifest.json"))
    spam = []
    for s in man1["spam"]:                                          # SPAM + anchor: byte-identical copies
        dst = os.path.join(qd, os.path.basename(s["qpy_file"]))
        shutil.copyfile(os.path.join(K8, "csomag", s["qpy_file"]), dst)
        assert sha(dst) == s["qpy_sha256"]
        with open(dst, "rb") as f:
            sq = qpy.load(f)[0]
        spam.append(dict(arm="spam", name=s["name"], qpy_file="qpy/" + os.path.basename(dst), qpy_sha256=sha(dst), shots=c["spam_shots"],
                         duration_us=c["spam_dur_s"] * 1e6, measured_physical_qubits=measured_phys(sq), source="kodolas_8q/csomag/qpy (byte-identical)"))
    assert [s["name"] for s in spam] == ["spam12_zeros", "spam12_ones"]
    c1 = [cc for cc in man1["circuits"] if cc["name"] == ANCHOR][0]
    adst = os.path.join(qd, ANCHOR + ".qpy")
    shutil.copyfile(ANCHOR_SRC, adst)
    assert sha(adst) == sha(ANCHOR_SRC) == ANCHOR_SHA == c1["qpy_sha256"], "anchor copy is not byte-identical"
    with open(adst, "rb") as f:
        aq = qpy.load(f)[0]
    tgt = V3.H.get_fake().target
    anchor = dict(name=ANCHOR, model="anchor", role="anchor", arm="anchor_c8_1013", job="all", decoder="bin8", n_users=0, n_pairs=4, nq=8,
                  opt_clbit_indices=[int(c1["opt_clbit_index"])], opt_assignment=c1["opt_assignment"], qpy_file=f"qpy/{ANCHOR}.qpy",
                  qpy_sha256=sha(adst), n_cz=c1.get("n_cz"), duration_us=float(aq.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
                  n_clbits=aq.num_clbits, measured_physical_qubits=measured_phys(aq), source="kodolas_8q/csomag/qpy/c8_r3__i1013.qpy (byte-identical)")
    assert anchor["n_clbits"] == 8
    circuits = [anchor]
    for x in insts:
        for role in ROLES:
            arm = c["arm_a"] if role == "A" else c["arm_b"]
            circuits.append(circuit_entry(c, role, x, res[cname(c["model"], arm, c["r"], x["seed"])], qd))
    for cc in circuits[1:]:
        assert cc["n_delay_not16"] == 0 and cc["n_clbits"] == cc["nq"], cc["name"]
    dur = {cc["name"]: cc["duration_us"] * 1e-6 for cc in circuits}
    jobs, tot_billed, min_exec = {}, 0.0, 0
    for j in c["jobs"]:
        ji = [x for x in insts if x["job"] == j]
        order = [(x["seed"], x["arm_order"]) for x in ji]
        pubs, m_, b = job_pubs(c, order, dur)
        assert len(pubs) <= c["max_pubs"] and len({p["circuit"] for p in pubs}) == len(pubs), (j, len(pubs))
        if b > c["budget_job_s"]:
            per = (b - 0) / max(1, len(ji))
            raise SystemExit(f"job {j}: estimated billed time {b:.2f} s exceeds budget_job_s {c['budget_job_s']} s with {len(ji)} instances x {c['shots_per_arm_instance']} shots "
                             f"(shots are fixed; ~{per:.2f} s per instance): reduce n_per_job and regenerate the instances; nothing written.")
        tot_billed += b
        min_exec += int(math.ceil(b)) + 2
        jobs[j] = dict(pubs=pubs, n_pubs=len(pubs), total_shots=int(sum(p["shots"] for p in pubs)), model_time_s=m_, billed_estimate_s=b,
                       instances=[x["seed"] for x in ji], arm_order={str(x["seed"]): x["arm_order"] for x in ji}, tag=f"{c['tag']}_{j}",
                       cz_by_role={r: sum(cc["n_cz"] for cc in circuits[1:] if cc["role"] == r and cc["job"] == j) for r in ROLES},
                       duration_us_by_role={r: sum(cc["duration_us"] for cc in circuits[1:] if cc["role"] == r and cc["job"] == j) for r in ROLES})
    assert tot_billed <= c["qpu_total_cap_s"], f"sum of the billed estimates {tot_billed:.1f} s exceeds qpu_total_cap_s {c['qpu_total_cap_s']}"
    if min_exec > c["qpu_total_cap_s"]:
        print(f"WARNING: sum over the jobs of (ceil(billed)+2) = {min_exec} s exceeds qpu_total_cap_s {c['qpu_total_cap_s']} s: the submit guard (cumulative max-exec) "
              f"will refuse the last job(s); lower n_per_job or raise the cap in the (pre-registered) config.", flush=True)
    ext = {f: sha(os.path.join(M3D, f)) for f in (TERV_MD, KIEG_MD) + M3_CODE}
    ext["noisy/layouts.json"] = sha(LAYOUTS)
    for arm in (c["arm_a"], c["arm_b"]):
        ext[os.path.basename(sel_path(c["model"], arm))] = sha(sel_path(c["model"], arm))
    return dict(backend=c["backend"], experiment="m3gep", tag=c["tag"], config=c, model=c["model"], r=c["r"],
                arms={"A": c["arm_a"], "B": c["arm_b"]}, shots_per_arm_instance=int(c["shots_per_arm_instance"]),
                calibration=dict(name=CAL, source="noisy8.cal('q1') + fit_M1.json params (as m3_noisy.one)"),
                jobs=jobs, circuits=circuits, spam=spam, budget_job_s=c["budget_job_s"], max_exec_s=c["max_exec_s"], qpu_total_cap_s=c["qpu_total_cap_s"],
                billed_total_estimate_s=tot_billed, min_max_exec_sum_s=min_exec, ring12=load_json(os.path.join(C.ROOT, "results_v3", "hw_layout.json"))["ring"],
                runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
                decoders={"bin3": "clbit j = logical qubit j (counts key character j from the right); user i = clbits (2i, 2i+1), '11' forbidden; pair k = clbits (2n+2k, 2n+2k+1), all codes valid "
                                  "(= m3_core.Bin3Base.feas, asserted per instance); optimal = any optimal assignment (m3_core.bin3_index)",
                          "o3": "clbit 3k+j = pair k channel j; register weight <= 1 valid (= m3_o3.O3Base.feas, asserted); optimal via m3_o3.o3_index",
                          "bin8": "anchor only: pair k = clbits (2k, 2k+1), k<4; '11' forbidden"},
                order_rule="pubs: spam0, spam1, anchor, then the job's instances in seed order; arms (A,B) for even within-job index, (B,A) for odd",
                clbit_convention="counts key character j from the right = clbit j = logical qubit j",
                terv_m3_sha256=tv["terv"], terv_m3_kieg_sha256=tv["kieg"], terv_m3_gep_sha256=tv["gep"], m3gep_config_sha256=tv["cfg"],
                external_hashes=ext, anchor_sha256=ANCHOR_SHA)


def run_build(workers=1):
    from concurrent.futures import ProcessPoolExecutor
    tv = terv_ok()
    c = cfg()
    assert 1 <= workers <= 7
    check_arms(c)
    insts = load_instances(c)
    for x in insts:
        for arm in (c["arm_a"], c["arm_b"]):
            check_decoder(x, c["model"], arm)
    qd, idir = P("qpy"), P("isa")
    os.makedirs(qd, exist_ok=True)
    os.makedirs(idir, exist_ok=True)
    work = [(x, c["model"], arm, c["r"], qd, idir) for x in insts for arm in (c["arm_a"], c["arm_b"])]
    t0 = time.time()
    res = {}
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for k, rr in enumerate(ex.map(_build_one, work)):
                res[rr["name"]] = rr
                if k % 20 == 0:
                    print(f"[{time.time()-t0:6.0f}s] built {k+1}/{len(work)} {rr['name']}", flush=True)
    else:
        for k, w in enumerate(work):
            rr = _build_one(w)
            res[rr["name"]] = rr
            print(f"[{time.time()-t0:6.0f}s] built {k+1}/{len(work)} {rr['name']} CZ {rr['n_cz']} {rr['duration_us']:.2f} us", flush=True)
    print(f"compile done [{time.time()-t0:.0f}s]")
    for role, arm in (("A", c["arm_a"]), ("B", c["arm_b"])):
        rows = [r_ for n_, r_ in res.items() if n_.startswith(f"{c['model']}_{arm}_r{c['r']}__")]
        print(role, arm, "n", len(rows), "CZ", min(x["n_cz"] for x in rows), max(x["n_cz"] for x in rows), "us",
              round(min(x["duration_us"] for x in rows), 2), round(max(x["duration_us"] for x in rows), 2), "delays not16", sum(x["n_delay_not16"] for x in rows))
    man = assemble(c, insts, res, tv)
    save_json(P(MANIFEST), man)
    print(f"shots/arm/inst {man['shots_per_arm_instance']}; " + "; ".join(f"job {j}: {v['n_pubs']} pubs, {v['total_shots']} shots, model {v['model_time_s']:.3f} s, "
                                                                           f"billed {v['billed_estimate_s']:.3f} s" for j, v in man["jobs"].items())
          + f"; total billed {man['billed_total_estimate_s']:.1f} s")


# ----------------------------------------------------------------------------------------------
# Predict (M1: noisy8.sim_m1, q1, fit_M1 params, exactly as m3_noisy.one)
# ----------------------------------------------------------------------------------------------
def _pred_one(args):
    from qiskit import qpy
    import noisy8 as N8
    cc, path = args
    with open(path, "rb") as f:
        full = qpy.load(f)[0]
    ops, perm = N8.extract_full(full)
    q, info = N8.sim_m1(ops, perm, CAL, N8.m1_params())
    pv = N8.marginal(q, perm)
    pid = N8.marginal(N8.C.ideal_probs(ops), perm)
    ok = valid_mask(cc["decoder"], cc["n_users"], cc["n_pairs"], len(perm))

    def met(p):
        raw = float(p[cc["opt_clbit_indices"]].sum())
        v = float(p[ok].sum())
        d = dict(p_opt_raw=raw, valid=v, p_opt_post=raw / v if v > 0 else float("nan"))
        if cc["decoder"] == "bin3" and cc["n_users"] > 0:
            d["leak11"] = 1.0 - v                                      # P(any user register = 11) (pairs have no forbidden code in bin3)
        return d
    return cc["name"], met(pv), met(pid), float(info["dur_us"]), pv.astype(np.float32), sha(path)


def _store(out, dists, res, k, t0):
    name, m, mi, dur, pv, qsha = res
    out[name] = dict(M1=m, ideal=mi, M1_dur_us=dur, qpy_sha256=qsha)
    dists[name] = pv
    print(f"[{time.time()-t0:6.0f}s] {k+1} {name} M1 raw {100*m['p_opt_raw']:.2f}% valid {100*m['valid']:.1f}%", flush=True)


def run_predict(part=None, nparts=None, workers=1):
    from concurrent.futures import ProcessPoolExecutor
    assert 1 <= workers <= 7
    man = load_json(P(MANIFEST))
    tv = terv_ok()
    assert man["terv_m3_sha256"] == tv["terv"] and man["terv_m3_kieg_sha256"] == tv["kieg"] and man["terv_m3_gep_sha256"] == tv["gep"] and man["m3gep_config_sha256"] == tv["cfg"]
    circ = man["circuits"]
    sfx = ""
    if part is not None:
        assert nparts and 0 <= part < nparts
        circ = circ[part::nparts]
        sfx = f"_p{part}"
    pj, pn = P(f"pred_raw_m3{sfx}.json"), P(f"distributions_m3{sfx}.npz")
    out = load_json(pj)["per_circuit"] if os.path.exists(pj) else {}
    dists = dict(np.load(pn)) if os.path.exists(pn) and out else {}
    todo = [cc for cc in circ if cc["name"] not in out or out[cc["name"]].get("qpy_sha256") != cc["qpy_sha256"]]      # stale / unhashed rows are recomputed
    print(f"{len(circ)} circuits in this part, {len(todo)} to do", flush=True)
    t0 = time.time()

    def save():
        np.savez_compressed(pn, **dists)
        save_json(pj, dict(per_circuit=out, time_s=time.time() - t0))
    args = [(cc, P(cc["qpy_file"])) for cc in todo]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for k, res in enumerate(ex.map(_pred_one, args)):
                _store(out, dists, res, k, t0)
                if k % 10 == 9:
                    save()
    else:
        for k, a in enumerate(args):
            _store(out, dists, _pred_one(a), k, t0)
            if k % 10 == 9:
                save()
    save()
    print("predict done", f"{time.time()-t0:.0f}s")


def check_pred_sha(man, raw):
    bad = [cc["name"] for cc in man["circuits"] if raw.get(cc["name"], {}).get("qpy_sha256") != cc["qpy_sha256"]]
    if bad:
        raise SystemExit(f"{len(bad)} prediction row(s) are missing or computed from a different qpy than the manifest's (e.g. {bad[:3]}); rerun --predict for them.")


def run_merge_pred():
    import glob
    man = load_json(P(MANIFEST))
    names = [cc["name"] for cc in man["circuits"]]
    parts = sorted(glob.glob(P("pred_raw_m3_p*.json")))
    if not parts:
        if not os.path.exists(P(PRED_RAW)):
            raise SystemExit("no part files and no pred_raw_m3.json")
        out = load_json(P(PRED_RAW))["per_circuit"]
        check_pred_sha(man, out)
        assert set(out) == set(names)
        print("no part files; pred_raw_m3.json already complete and consistent with the manifest")
        return
    out, dists = {}, {}
    for p in parts:
        out.update(load_json(p)["per_circuit"])
        dists.update(dict(np.load(p.replace("pred_raw_m3_p", "distributions_m3_p").replace(".json", ".npz"))))
    miss = [n for n in names if n not in out or n not in dists]
    assert not miss, f"missing {len(miss)} circuits, e.g. {miss[:3]}"
    assert set(out) == set(names)
    check_pred_sha(man, out)
    np.savez_compressed(P(DISTS), **{n: dists[n] for n in names})
    save_json(P(PRED_RAW), dict(per_circuit={n: out[n] for n in names}, merged_from=[os.path.basename(p) for p in parts]))
    lg = P("logs", "pred_parts")
    os.makedirs(lg, exist_ok=True)
    for p in parts:
        for q in (p, p.replace("pred_raw_m3_p", "distributions_m3_p").replace(".json", ".npz")):
            shutil.move(q, os.path.join(lg, os.path.basename(q)))
    print(f"merged {len(names)} circuits from {len(parts)} parts")


# ----------------------------------------------------------------------------------------------
# Gate (terv_m3.md 7., on the RUN instances); Freeze / hashes
# ----------------------------------------------------------------------------------------------
LOG_FILES = ()


def gate_compute(man, raw, c, usage_pct=None, qpu_remaining=None):
    """Var(Z_i) per job = Var_i(Z_i^M1) (between instances in the job, ddof 1) + mean binomial shot variance (M1 P's, manifest shots, both arms, / Mbar^2) + sigma_extra^2;
    job-blocked SE and Welch-Satterthwaite df (eval_m3.lincomb = the evaluator's own test), noncentral t, two-sided alpha. DECIDING statistic: the job-blocked one.
    For comparison (m3_gate.py's pooled form): SE = sqrt(Var/N), df = N - J."""
    import eval_m3 as EV
    shots = man["shots_per_arm_instance"]
    alpha = float(c["alpha"])
    jobs = list(man["jobs"])
    idx = EV.circuit_index(man)
    cm = {x["name"]: x for x in man["circuits"]}
    Pm = {x["name"]: raw[x["name"]]["M1"]["p_opt_raw"] for x in man["circuits"]}
    seeds = [s for j in jobs for s in man["jobs"][j]["instances"]]
    Mbar = {r: float(np.mean([Pm[idx[(r, s)]] for s in seeds])) for r in ROLES}
    N, J = len(seeds), len(jobs)

    def zs(s):
        return Pm[idx[("A", s)]] / Mbar["A"] - Pm[idx[("B", s)]] / Mbar["B"]

    def shotv(s):
        pa, pb = Pm[idx[("A", s)]], Pm[idx[("B", s)]]
        return pa * (1 - pa) / shots / Mbar["A"] ** 2 + pb * (1 - pb) / shots / Mbar["B"] ** 2

    def block(sx):
        g, det = [], {}
        for j in jobs:
            ss = man["jobs"][j]["instances"]
            z = np.array([zs(s) for s in ss])
            vb = float(z.var(ddof=1))
            sv = float(np.mean([shotv(s) for s in ss]))
            g.append((len(ss), float(z.mean()), vb + sv + sx * sx))
            det[j] = dict(n=len(ss), var_between_M1=vb, shot_var=sv, sigma_extra=sx, var_total=vb + sv + sx * sx, mean_Z_M1=float(z.mean()))
        se, df, est = EV.lincomb([(1.0, g)])
        zall = np.array([zs(s) for s in seeds])
        shot = float(np.mean([shotv(s) for s in seeds]))
        se_p = math.sqrt((float(zall.var(ddof=1)) + shot + sx * sx) / N)
        df_p = max(N - J, 1)
        pw = lambda e, se_, df_: EV.power_at(e, se_, df_, alpha)          # noqa: E731
        gc = c["gate"]
        out = dict(sigma_extra_Z=sx, se=se, df=df, Zbar_M1=est,
                   power={"-0.20": pw(gc["Z_alt_main"], se, df), "-0.10": pw(gc["Z_alt_half"], se, df)},
                   power_at_half_M1_Zbar=pw(est / 2, se, df),
                   pooled_m3_gate_form=dict(se=se_p, df=df_p, power={"-0.20": pw(gc["Z_alt_main"], se_p, df_p), "-0.10": pw(gc["Z_alt_half"], se_p, df_p)}))
        return out, det
    sx0 = float(c["sigma_extra_Z"])
    prim, det = block(sx0)
    sens = {f"sigma_extra_{s}": block(float(s))[0] for s in c["sigma_extra_Z_sens"]}
    gc = c["gate"]
    p20, p10 = prim["power"]["-0.20"], prim["power"]["-0.10"]
    cond1 = bool(p20 >= gc["power_main_min"] and p10 >= gc["power_half_min"])
    mean_p = {r: Mbar[r] for r in ROLES}
    mean_rand = {r: float(np.mean([cm[idx[(r, s)]]["rand_p_opt"] for s in seeds])) for r in ROLES}
    fl = c["floor"]
    floor_ok = bool(all(mean_p[r] >= fl["p_min"] and mean_p[r] >= fl["rand_mult"] * mean_rand[r] for r in ROLES))
    umax = float(gc["claude_usage_max_pct"])
    cond2 = None if usage_pct is None else bool(usage_pct < umax)
    cap = None if qpu_remaining is None else min(float(c["qpu_total_cap_s"]), float(qpu_remaining) - 30.0)
    cond_qpu = None if cap is None else bool(man["billed_total_estimate_s"] <= cap)
    go = bool(cond1 and floor_ok and cond2 is True and cond_qpu is True)
    return dict(shots=shots, jobs=jobs, alpha=alpha, N=N, J=J, Mbar_M1=Mbar, primary=prim, sensitivity=sens, groups_M1=det,
                floor=dict(mean_M1=mean_p, mean_rand=mean_rand, p_min=fl["p_min"], rand_mult=fl["rand_mult"], ok=floor_ok),
                gate=dict(power_at_m0_20=p20, power_at_m0_10=p10, power_at_half_M1_Zbar=prim["power_at_half_M1_Zbar"], min_main=gc["power_main_min"], min_half=gc["power_half_min"],
                          cond1_power=cond1, cond_floor=floor_ok, claude_usage_pct=usage_pct, claude_usage_max_pct=umax, cond2_usage=cond2,
                          qpu_remaining_s=qpu_remaining, qpu_cap_used_s=cap, billed_total_estimate_s=man["billed_total_estimate_s"], cond_qpu=cond_qpu,
                          cond_review="nem ez a program dönti el (a freeze --review-ok jelzőjével rögzítendő)",
                          decides="a munkabeli (job-blokkolt) lincomb-próba = az értékelő próbája; a pooled forma csak összehasonlítás",
                          go_machine_conditions=go))


def print_gate(g, log=None):
    def say(s):
        print(s)
        if log:
            with open(log, "a", encoding="utf-8") as f:
                f.write(s + "\n")
    say(f"lövés/kar-példány {g['shots']}, jobok {g['jobs']}, N = {g['N']}, M̄(M1) {g['Mbar_M1']}")

    def row(tag, b):
        pp = b["pooled_m3_gate_form"]
        say(f"  {tag}: job-blokkolt SE {b['se']:.4f} df {b['df']:.1f} erő(-0,20) {b['power']['-0.20']:.3f} erő(-0,10) {b['power']['-0.10']:.3f}; "
            f"erő a jósolt Z̄/2-nél ({b['Zbar_M1']/2:+.4f}): {b['power_at_half_M1_Zbar']:.3f}; [pooled m3_gate-forma: SE {pp['se']:.4f} df {pp['df']} "
            f"erő {pp['power']['-0.20']:.3f}/{pp['power']['-0.10']:.3f}]")
    row(f"σ_extra,Z = {g['primary']['sigma_extra_Z']} (elsődleges)", g["primary"])
    for k, b in g["sensitivity"].items():
        row(f"érzékenység {k}", b)
    fl = g["floor"]
    say(f"padló: M1-átlag {fl['mean_M1']} (>= {fl['p_min']} és >= {fl['rand_mult']} x {fl['mean_rand']}) -> {'teljesül' if fl['ok'] else 'NEM teljesül'}")
    gt = g["gate"]
    say(f"KAPU: erő(-0,20) = {gt['power_at_m0_20']:.3f} (>= {gt['min_main']}), erő(-0,10) = {gt['power_at_m0_10']:.3f} (>= {gt['min_half']}) -> 1. feltétel "
        f"{'teljesül' if gt['cond1_power'] else 'NEM teljesül'}; Claude-használat {gt['claude_usage_pct']} % (< {gt['claude_usage_max_pct']} kell) -> "
        f"{'teljesül' if gt['cond2_usage'] else ('NEM teljesül' if gt['cond2_usage'] is False else 'nincs megadva')}; "
        f"QPU: becsült {gt['billed_total_estimate_s']:.1f} s <= {gt['qpu_cap_used_s']} -> "
        f"{'teljesül' if gt['cond_qpu'] else ('NEM teljesül' if gt['cond_qpu'] is False else 'nincs megadva (--qpu-remaining)')}; review: {gt['cond_review']}")
    say(f"gépi feltételek: {'GO' if gt['go_machine_conditions'] else 'NO-GO'}")


def run_gate(usage_pct=None, qpu_remaining=None):
    tv = terv_ok()
    c = cfg()
    man = load_json(P(MANIFEST))
    assert man["terv_m3_sha256"] == tv["terv"] and man["m3gep_config_sha256"] == tv["cfg"] and man["terv_m3_gep_sha256"] == tv["gep"]
    raw = load_json(P(PRED_RAW))["per_circuit"]
    assert set(raw) == {x["name"] for x in man["circuits"]}
    check_pred_sha(man, raw)
    g = gate_compute(man, raw, c, usage_pct, qpu_remaining)
    g.update(manifest_sha256=sha(P(MANIFEST)), config_sha256=tv["cfg"], pred_raw_sha256=sha(P(PRED_RAW)), terv_m3_gep_sha256=tv["gep"])
    save_json(P(GATE_JSON), g)
    lg = P("logs", "gate_m3.log")
    os.makedirs(os.path.dirname(lg), exist_ok=True)
    with open(lg, "w", encoding="utf-8") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    print_gate(g, lg)


def hashable_files():
    out = []
    for root, dirs, files in os.walk(PKG):
        dirs[:] = [d for d in dirs if d not in ("runs", "logs", "gate", "__pycache__", "_selftest_tmp", "_scratch")]
        for f in files:
            if f in (HASH_FILE, "eredmeny_m3gep.json"):
                continue
            if f.endswith((".qpy", ".json", ".py", ".md", ".npz", ".sha256")):
                out.append(os.path.relpath(os.path.join(root, f), PKG).replace("\\", "/"))
    return sorted(set(out))


def write_hashes():
    with open(P(HASH_FILE), "w", newline="\n") as f:
        for rel in hashable_files():
            f.write(f"{sha(P(rel))}  {rel}\n")


def no_submissions():
    import glob
    ex = glob.glob(P("runs", "submit_*"))
    if ex:
        raise SystemExit(f"runs/ already holds submission records / locks ({[os.path.basename(x) for x in ex][:4]}): no rehash / freeze after a submission; refusing.")


def run_rehash():
    no_submissions()
    with open(P(PRED_SHA)) as f:
        want = f.read().split()[0]
    assert sha(P(PRED_JSON)) == want
    write_hashes()
    print(f"{HASH_FILE} rewritten,", len(hashable_files()), "files")


def external_files(man):
    """files outside the package whose hashes are frozen (keys: 'M3/<name>' relative to m3/, 'TM/<name>' relative to teljes_modell/, 'K8/<name>' relative to kodolas_8q/)"""
    ext = {}
    for f in (TERV_MD, KIEG_MD) + M3_CODE + ("noisy/layouts.json",):
        ext["M3/" + f] = sha(os.path.join(M3D, f))
    for f in set(man["external_hashes"]):
        if f.startswith("sel_"):
            ext["M3/" + f] = sha(os.path.join(M3D, f))
    for f in ("tm_core.py", "tm_noisy.py", "tm_noisy2.py"):
        ext["TM/" + f] = sha(os.path.join(TM, f))
    for f in ("pkg8q3.py", "pkg8.py", "noisy8.py", "enc8.py"):
        ext["K8/" + f] = sha(os.path.join(K8, f))
    ext["K8/csomag/circuits_manifest.json"] = sha(os.path.join(K8, "csomag", "circuits_manifest.json"))
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        ext["ROOT/" + rel] = sha(os.path.join(C.ROOT, rel))
    return ext


def pred_summary(man, raw, gate):
    arms = {}
    for r in ROLES:
        rows = [raw[x["name"]] for x in man["circuits"] if x.get("role") == r]
        d = dict(arm=man["arms"][r], n=len(rows), mean_raw=float(np.mean([x["M1"]["p_opt_raw"] for x in rows])), mean_valid=float(np.mean([x["M1"]["valid"] for x in rows])),
                 mean_post=float(np.mean([x["M1"]["p_opt_post"] for x in rows])), mean_ideal=float(np.mean([x["ideal"]["p_opt_raw"] for x in rows])))
        if "leak11" in rows[0]["M1"]:
            d["mean_leak11"] = float(np.mean([x["M1"]["leak11"] for x in rows]))
            d["mean_leak11_ideal"] = float(np.mean([x["ideal"]["leak11"] for x in rows]))
        arms[r] = d
    a8 = raw.get(ANCHOR)
    return dict(arms=arms, Mbar_M1=gate["Mbar_M1"], groups=gate["groups_M1"], gate=gate,
                anchor=dict(M1_p_opt_raw=a8["M1"]["p_opt_raw"], M1_valid=a8["M1"]["valid"], ideal=a8["ideal"]["p_opt_raw"]) if a8 else None)


def reading_sentences(c):
    kind = reading_kind(c)
    none = "nincs kimutatható M1-en felüli KM-többletveszteség (a CI kizárja a −0,10-et)"
    yes = "van M1-en felüli KM-többletveszteség az m = 3-as áramkörön"
    if kind == "A":
        none, yes = none.replace("KM-többletveszteség", "az A kar M1-relatív többletvesztesége"), yes.replace("KM-többletveszteség", "az A kar M1-relatív többletvesztesége")
    pos = "a KM az M1-hez mérve kevesebbet veszít, mint a büntetőtagos" if kind != "A" else "az A kar az M1-hez mérve kevesebbet veszít, mint a B kar"
    return dict(none=none, yes=yes, uninformative="nem informatív (a CI a −0,10-et is tartalmazza)", positive=pos)


def run_freeze(review_ok=False):
    if os.path.exists(P(PRED_JSON)):
        raise SystemExit("predictions_m3.json is already frozen")
    no_submissions()
    if not review_ok:
        raise SystemExit("--review-ok is required (the review condition of the gate is decided outside this program); not freezing.")
    tv = terv_ok()
    c = cfg()
    man = load_json(P(MANIFEST))
    assert man["terv_m3_sha256"] == tv["terv"] and man["m3gep_config_sha256"] == tv["cfg"] and man["terv_m3_gep_sha256"] == tv["gep"]
    if not os.path.exists(P(GATE_JSON)):
        raise SystemExit("gate_m3.json is missing: run --gate first; not freezing.")
    gate = load_json(P(GATE_JSON))
    if not gate.get("gate", {}).get("go_machine_conditions"):
        raise SystemExit("the gate (power, floor, Claude-usage, QPU conditions) says NO-GO; not freezing.")
    for k, p in (("manifest_sha256", MANIFEST), ("config_sha256", CONFIG), ("pred_raw_sha256", PRED_RAW), ("terv_m3_gep_sha256", GEP_MD)):
        if gate.get(k) != sha(P(p)):
            raise SystemExit(f"gate_m3.json is stale ({k} differs from the current {p}); rerun --gate. Not freezing.")
    raw = load_json(P(PRED_RAW))["per_circuit"]
    assert set(raw) == {x["name"] for x in man["circuits"]}
    check_pred_sha(man, raw)
    summ = pred_summary(man, raw, gate)
    files = [CONFIG, GEP_MD, MANIFEST, GATE_JSON, "eval_m3.py", "run_ibm_m3.py", "pkg_m3.py", DISTS, PRED_RAW, INSTANCES] + [x["qpy_file"] for x in man["circuits"]] + \
            [s["qpy_file"] for s in man["spam"]]
    jobs = c["jobs"]
    pred = dict(title=f"m3gep: {c['model']} {c['arm_a']} (A) vs {c['arm_b']} (B), r = {c['r']}, {len(jobs)} jobs; pre-registered descriptive M1 prediction",
                status="frozen BEFORE any hardware data; submission is decided by the parent session",
                terv=dict(terv_m3_md=tv["terv"], terv_m3_kieg_md=tv["kieg"], terv_m3_gep_md=tv["gep"], m3gep_config_sha256=tv["cfg"]),
                jobs={j: dict(instances=man["jobs"][j]["instances"], n_pubs=man["jobs"][j]["n_pubs"], total_shots=man["jobs"][j]["total_shots"],
                              billed_estimate_s=man["jobs"][j]["billed_estimate_s"]) for j in jobs},
                shots_per_arm_instance=man["shots_per_arm_instance"],
                decision_rules=dict(alpha=c["alpha"], jobs=jobs, n_per_job=c["n_per_job"], model=c["model"], arm_a=c["arm_a"], arm_b=c["arm_b"], r=c["r"], reading_kind=reading_kind(c),
                                    method="Z_i = P_A,i/Mbar_A - P_B,i/Mbar_B (raw hw P(opt)); Mbar = mean frozen M1 raw P(opt) of the arm over ALL run instances (summary.Mbar_M1); "
                                           "primary: Zbar job-blocked (Zbar = mean_j Zbar_j, SE^2 = 1/J^2 sum_j s2_j/n_j), Welch-Satterthwaite df, two-sided t, alpha 5%",
                                    reading=reading_sentences(c), reading_rule="Z significantly < 0 -> yes; Z significantly > 0 -> positive; else CI excludes -0.10 -> none; else uninformative",
                                    no_data="nincs adat", one_job="egy job, nincs ítélet",
                                    completeness="a job counts only if every pub has exactly the manifest's shots, empty problems, correct tags; >= 2 complete jobs: verdict; exactly one: descriptive; none: nincs adat"),
                model=dict(name="M1 (fit_M1.json), central", calibration=f"{CAL}: noisy8.cal('q1') (8. kingstoni futas) + fit_M1 params, as m3_noisy.one"),
                summary=summ, per_circuit=raw, hashes={f: sha(P(f)) for f in files}, external_hashes=external_files(man), trial_package=bool(c.get("smoke")))
    save_json(P(PRED_JSON), pred)
    h = sha(P(PRED_JSON))
    with open(P(PRED_SHA), "w", newline="\n") as f:
        f.write(f"{h}  {PRED_JSON}\n")
    write_hashes()
    print(PRED_JSON, h)
    print(json.dumps({k: summ[k] for k in ("arms", "Mbar_M1", "anchor")}, indent=1, default=float))


# ----------------------------------------------------------------------------------------------
# Smoke: 1 job x 2 instances end-to-end into a scratch package DIR (relaxed config, dummy terv_m3_gep.md; never a real package)
# ----------------------------------------------------------------------------------------------
def run_smoke(outdir):
    global PKG
    outdir = os.path.abspath(outdir)
    if os.path.normcase(outdir) == os.path.normcase(HERE):
        raise SystemExit("--smoke DIR must be a scratch directory, not the package folder")
    os.makedirs(outdir, exist_ok=True)
    real = json.load(open(os.path.join(HERE, CONFIG), encoding="utf-8"))
    sc = dict(real, jobs=["A"], n_per_job=2, tag="d2d_m3_smoke", smoke=True, seed_start=real["seed_start"],
              floor=dict(p_min=0.0, rand_mult=0.0), gate=dict(real["gate"], power_main_min=0.0, power_half_min=0.0))
    for f in ("pkg_m3.py", "eval_m3.py", "run_ibm_m3.py"):
        shutil.copyfile(os.path.join(HERE, f), os.path.join(outdir, f))
    with open(os.path.join(outdir, CONFIG), "w", encoding="utf-8") as f:
        json.dump(sc, f, indent=1, ensure_ascii=False)
    with open(os.path.join(outdir, GEP_MD), "w", encoding="utf-8") as f:
        f.write("DUMMY terv_m3_gep.md of a smoke package (not a real machine plan)\n")
    PKG = outdir
    t0 = time.time()
    if not os.path.exists(P(INSTANCES)):
        run_instances()
    run_build(1)
    run_predict(None, None, 1)
    run_merge_pred()
    run_gate(0.0, 1000.0)
    if not os.path.exists(P(PRED_JSON)):
        run_freeze(True)
    print(f"SMOKE OK [{time.time()-t0:.0f}s] -> {outdir}")


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--instances", action="store_true")
    ap.add_argument("--smoke", metavar="DIR")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--predict", action="store_true")
    ap.add_argument("--part", type=int, default=None)
    ap.add_argument("--nparts", type=int, default=None)
    ap.add_argument("--merge-pred", action="store_true")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--claude-usage-pct", type=float, default=None)
    ap.add_argument("--qpu-remaining", type=float, default=None, help="QPU seconds left on the account; the cap used is min(qpu_total_cap_s, S - 30)")
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--review-ok", action="store_true", help="the review condition of the gate is satisfied (decided outside this program)")
    ap.add_argument("--rehash", action="store_true")
    a = ap.parse_args()
    if a.workers is not None and not (1 <= a.workers <= 7):
        ap.error("--workers must be 1..7")
    if a.smoke:
        run_smoke(a.smoke)
        return
    if a.instances:
        run_instances()
    if a.build:
        run_build(a.workers or 1)
    if a.predict:
        run_predict(a.part, a.nparts, a.workers or 1)
    if a.merge_pred:
        run_merge_pred()
    if a.gate:
        run_gate(a.claude_usage_pct, a.qpu_remaining)
    if a.freeze:
        run_freeze(a.review_ok)
    if a.rehash:
        run_rehash()


if __name__ == "__main__":
    main()
