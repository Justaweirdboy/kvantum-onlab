"""tm4: pre-registered IBM package (terv_tm4.md): does the KM extra loss vs M1 appear with 2 users (T2_5: 2 users + 5 pairs) as with 4 users (T4_4: 4 users +
4 pairs)? Both 12 binary qubits on the 12-qubit ring, KM (family c) vs penalty (family d) arms, 6 jobs (A-F), SPAM + 8-qubit c8 anchor in every job.
Submits nothing; no QiskitRuntimeService. Writes ONLY inside this folder (or an explicit scratch dir for --smoke / --regress / predict trials).
Shared files (tm_core, tm_noisy*, noisy2/*, sel_*.json, instances.json, kodolas_8q/*) are only READ; T2_5 entries come from hangolas/ (read only).
Model T2_5 is registered at run time (C.SIZES monkeypatch); ramps / layouts are resolved by a read-only union (T2_5 -> hangolas/, rest -> shared files).

  python pkg_tm4.py --instances                          # fresh instances (336 T2_5 from seed 9000, 180 T4_4 from seed 10000), job assignment, overlap scan
  python pkg_tm4.py --regress DIR                        # tm3 seed-7000 T4_4 instance through the tm4 path vs tm3 CZ / ideal P(opt) (scratch DIR)
  python pkg_tm4.py --smoke DIR [--arms-file F]          # first T2_5 and first T4_4 instance, all arms, into scratch DIR (F: test arms file)
  python pkg_tm4.py --build [--only T4_4] [--workers K]  # compile + render (skips finished circuits); T2_5 needs arms_t25.json; manifest only without --only
  python pkg_tm4.py --predict [--part k --nparts 7]      # M1 (run-15 calibration) on the built ISAs; parts write separate raw files
  python pkg_tm4.py --merge-pred                         # merge the part files -> pred_raw_tm4.json, distributions_tm4.npz
  python pkg_tm4.py --gate [--claude-usage-pct X]        # terv 9.: power on pred_raw_tm4.json -> gate_tm4.json (+ logs/gate_tm4.log)
  python pkg_tm4.py --freeze --review-ok                 # only if the gate's machine conditions are GO: predictions_tm4.json/.sha256, hashes_tm4.sha256
  python pkg_tm4.py --rehash                             # rewrite hashes_tm4.sha256 only (after selftest_tm4.json)
Optional for --predict: --manifest PATH --outdir DIR (trial on a scratch manifest, output to DIR).
Run with OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1.
"""
import argparse
import fnmatch
import hashlib
import json
import os
import sys
import time

sys.dont_write_bytecode = True
for _v in ("AER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.abspath(os.path.join(HERE, ".."))                      # teljes_modell
K8 = os.path.abspath(os.path.join(TM, "..", "kodolas_8q"))
HANG = os.path.join(HERE, "hangolas")
sys.path.insert(0, TM)
sys.path.insert(0, K8)
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import tm_core as C  # noqa: E402
from tm_core import V3, load_json, save_json  # noqa: E402

C.SIZES["T2_5"] = (2, 5)          # run-time registration (shared tm_core.py is not modified)

QPYD = os.path.join(HERE, "qpy")
ISAD = os.path.join(HERE, "isa")
ANCHOR_SRC = os.path.join(K8, "csomag", "qpy", "c8_r3__i1013.qpy")
ANCHOR_SHA = "d435c01a4246d1316925efd5c239d1674bdd454968b41dcf91c6b8287b243cc2"
ANCHOR = "c8_r3__i1013"
CONFIG, TERV_MD, TERV_SHA = "tm4_config.json", "terv_tm4.md", "terv_tm4.sha256"
KIEG_MD, KIEG_JSON, KIEG_SHA = "terv_tm4_kieg.md", "terv_tm4_kieg.json", "terv_tm4_kieg.sha256"   # 2026-12-01 21:32: Claude-kuszob 37 -> 47


def kieg_claude_max(gc):
    """(kuszob, forras): a terv_tm4_kieg.json erteke, ha a terv_tm4_kieg.sha256 mindket sora egyezik; kulonben hiba (nem esik vissza csendben)"""
    want = {}
    with open(os.path.join(PKG, KIEG_SHA), encoding="utf-8") as f:
        for ln in f:
            if ln.strip():
                h, name = ln.split(None, 1)
                want[name.strip().lstrip("*")] = h.lower()
    assert set(want) == {KIEG_MD, KIEG_JSON}, want
    for name, h in want.items():
        assert sha(os.path.join(PKG, name)) == h, f"{name} hash elter"
    k = load_json(os.path.join(PKG, KIEG_JSON))
    return float(k["claude_usage_max_pct"]), f"{KIEG_JSON} (felulirja a config {gc['claude_usage_max_pct']}-at)"


KIEG2_MD, KIEG2_JSON, KIEG2_SHA = "terv_tm4_kieg2.md", "terv_tm4_kieg2.json", "terv_tm4_kieg2.sha256"  # 2026-12-02 02:21: loves 448 -> 576, QPU-keret 200 -> 240 s
KIEG2_KEYS = ("shots_per_arm_instance", "budget_job_s", "max_exec_s", "qpu_total_cap_s")


def kieg2():
    """a terv_tm4_kieg2.json felulirasai (lovesszam, budget_job_s, max_exec_s, qpu_total_cap_s), csak ha a terv_tm4_kieg2.sha256 MINDEN sora egyezik;
    hiany vagy elteres: SystemExit (nincs csendes visszaeses a config 448 / 33 / 200 ertekeire)"""
    want = {}
    p = os.path.join(HERE, KIEG2_SHA)
    if not os.path.isfile(p):
        raise SystemExit(f"{KIEG2_SHA} hianyzik; leallok (a kieg2 kotelezo).")
    with open(p, encoding="utf-8") as f:
        for ln in f:
            if ln.strip():
                h, name = ln.split(None, 1)
                want[name.strip().lstrip("*")] = h.lower()
    if not (KIEG2_MD in want and KIEG2_JSON in want and len(want) == 7):
        raise SystemExit(f"{KIEG2_SHA}: a kieg2 md, json es az 5 bizonyitek-fajl kell (kapott: {sorted(want)}); leallok.")
    for name, h in want.items():
        q = os.path.join(HERE, name)
        if not os.path.isfile(q) or sha(q) != h:
            raise SystemExit(f"{name}: nem egyezik a {KIEG2_SHA}-ban rogzitett hash-sel; leallok.")
    k = load_json(os.path.join(HERE, KIEG2_JSON))
    out = {x: k[x] for x in KIEG2_KEYS}
    out.update(kieg2_md_sha256=want[KIEG2_MD], kieg2_json_sha256=want[KIEG2_JSON])
    return out


ARMS_T25 = "arms_t25.json"
MANIFEST = "circuits_manifest_tm4.json"
LOGD = os.path.join(HERE, "logs")


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def tee(path, s):
    print(s, flush=True)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "a", encoding="utf-8") as f:
        f.write(s + "\n")


def terv_ok():
    """terv_tm4.sha256 (2 lines: '<hash> *terv_tm4.md', '<hash> *tm4_config.json') must match the files. Returns (terv sha, config sha)."""
    want = {}
    with open(os.path.join(HERE, TERV_SHA)) as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 2:
                want[p[1].lstrip("*")] = p[0].lower()
    if not (TERV_MD in want and CONFIG in want and len(want) >= 7):
        raise SystemExit(f"{TERV_SHA} must list the terv, the config and the 5 planning files; refusing.")
    for fn, w in want.items():                     # ALL listed files (terv, config, logs/ planning files)
        q = os.path.join(HERE, fn)
        got = sha(q) if os.path.isfile(q) else None
        if w != got:
            raise SystemExit(f"{fn} ({got}) does not match {TERV_SHA} ({w}); refusing.")
    return want[TERV_MD], want[CONFIG]


def cfg(arms_file=None, need_t25=False):
    """config with the arms resolved: T4_4 from the config, T2_5 from arms_t25.json (or --arms-file); None when absent and not needed"""
    with open(os.path.join(HERE, CONFIG), encoding="utf-8") as f:
        c = json.load(f)
    assert len(c["models"]) == 2 and 2 <= len(c["jobs"]) <= 8
    k2 = kieg2()                                   # terv_tm4_kieg2 (2026-12-02 02:21): a config lovesszam- es QPU-keret-ertekei helyett
    c["shots_cap"] = int(k2["shots_per_arm_instance"])
    c["budget_job_s"] = float(k2["budget_job_s"])
    c["max_exec_s"] = int(k2["max_exec_s"])
    c["qpu_total_cap_s"] = float(k2["qpu_total_cap_s"])
    assert c["shots_cap"] % 16 == 0 and c["max_exec_s"] * len(c["jobs"]) <= c["qpu_total_cap_s"] <= 240.0, k2
    c["kieg2"] = k2
    arms = {"T4_4": c["arms"]["T4_4"]}
    p = arms_file or os.path.join(HERE, ARMS_T25)
    if os.path.isfile(p):
        a = load_json(p)
        arms["T2_5"] = [dict(role="km", fam=a["km"]["fam"], lam=a["km"].get("lam"), r=int(a["km"]["r"])),
                        dict(role="pen", fam=a["pen"]["fam"], lam=a["pen"].get("lam"), r=int(a["pen"]["r"]))]
        assert arms["T2_5"][0]["fam"] == "c" and arms["T2_5"][1]["fam"] == "d" and arms["T2_5"][1]["lam"], arms["T2_5"]
    elif need_t25:
        raise SystemExit(f"{p} missing: the T2_5 arms are written after the tuning; T2_5 circuits are not built before.")
    else:
        arms["T2_5"] = None
    for m, al in arms.items():
        if al is not None:
            assert sorted(a["role"] for a in al) == ["km", "pen"], (m, al)
    c["arms"] = arms
    c["arms_file"] = p if arms["T2_5"] else None
    return c


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


def arm_order(k):
    """k = within-job per-model index: even (km, pen), odd (pen, km)"""
    return ["km", "pen"] if k % 2 == 0 else ["pen", "km"]


def cname(model, fam, lam, r, seed):
    return f"{model}_{fam}{'_' + lam if fam == 'd' else ''}_r{r}__i{seed}"


def prefix(model, a):
    return f"{model}_{a['fam']}{'_' + a['lam'] if a['fam'] == 'd' else ''}_r{a['r']}"


def assign_jobs(insts, jobs):
    out = sorted(insts, key=lambda x: x["seed"])
    for k, d in enumerate(out):
        d["job"] = jobs[k % len(jobs)]
    return out


def position_models(n_pos, n_t44):
    """i = 0..n_pos-1: T4_4 if floor((i+1)*n_t44/n_pos) > floor(i*n_t44/n_pos), else T2_5"""
    return ["T4_4" if ((i + 1) * n_t44) // n_pos > (i * n_t44) // n_pos else "T2_5" for i in range(n_pos)]


# ----------------------------------------------------------------------------------------------
# Read-only union of shared / hangolas tables (ramps, layouts); patched into tm_noisy2 (module attributes only, nothing written)
# ----------------------------------------------------------------------------------------------
_U = {}


def _src(model):
    """(sel_km, sel_penbin, ramps_extra, layouts) paths of a model: T2_5 -> hangolas, else shared"""
    if model == "T2_5":
        return (os.path.join(HANG, "sel_km.json"), os.path.join(HANG, "sel_penbin.json"),
                os.path.join(HANG, "noisy2", "ramps_extra.json"), os.path.join(HANG, "noisy2", "layouts.json"))
    return (os.path.join(TM, "sel_km.json"), os.path.join(TM, "sel_penbin.json"),
            os.path.join(TM, "noisy2", "ramps_extra.json"), os.path.join(TM, "noisy2", "layouts.json"))


def _tab(path, entries):
    if path not in _U:
        d = load_json(path) if os.path.exists(path) else {}
        _U[path] = d["entries"] if entries else d
    return _U[path]


def union_ramp_c(model, r):
    e = _tab(_src(model)[0], True).get(f"{model}|{r}")
    if e is None:
        raise SystemExit(f"ramp missing: sel_km.json ({_src(model)[0]}) has no {model}|{r}; ramps are never computed here")
    return e["dg"], e["db"]


def union_ramp_d(model, lam, r):
    e = _tab(_src(model)[1], True).get(f"{model}|{r}")
    if e and lam in e.get("per_lambda", {}):
        v = e["per_lambda"][lam]
        return v["dg"], v["db"]
    x = _tab(_src(model)[2], False).get(f"{model}|{lam}|{r}")
    if x is None:
        raise SystemExit(f"ramp missing: neither sel_penbin.json per_lambda nor ramps_extra.json has {model}|{lam}|{r}; never computed here")
    return x["dg"], x["db"]


def layout_of(model, fam):
    d = _tab(_src(model)[3], False)
    if f"{model}|{fam}" not in d:
        raise SystemExit(f"layout missing: {_src(model)[3]} has no {model}|{fam}")
    return d[f"{model}|{fam}"]["layout"]


def patch_noisy2():
    import tm_noisy2 as T2
    T2.ramp_c, T2.ramp_d = union_ramp_c, union_ramp_d
    return T2


def check_ramps(c, models=None):
    T2 = patch_noisy2()
    for m in models or c["models"]:
        for a in c["arms"][m]:
            if a["fam"] == "d" and a["lam"] not in T2.LAMF:
                raise SystemExit(f"unknown lambda {a['lam']!r} for {m} (not in tm_noisy2.LAMF {sorted(T2.LAMF)})")
            union_ramp_c(m, a["r"]) if a["fam"] == "c" else union_ramp_d(m, a["lam"], a["r"])
        for fam in ("c", "d"):
            layout_of(m, fam)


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
        N._CAL[name] = N.C.Cal(cj, P3.spam_from(os.path.join(fd, c["counts"])), N.RING)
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
    """(size, seed) pairs of one parsed instances*/circuits_manifest* json (same rules as pkg_tm3)"""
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
    if isinstance(obj.get("seeds"), list) and not have_dicts:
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
    same = sorted(p for p in new if p in used or ("?", p[1]) in used)
    other = sorted({sd for s, sd in new if any(s2 != s and sd2 == sd for s2, sd2 in used)})
    return same, other


def scan_roots():
    roots = [os.path.join(TM, d) for d in ("csomag_tm1", "csomag_tm2", "csomag_tm2b", "csomag_tm3", "csomag_tm3b")] + [K8]
    extra = [os.path.join(TM, "instances.json"), os.path.join(HANG, "instances.json")]
    return roots, extra


def run_instances():
    terv_ok()
    if os.path.exists(os.path.join(HERE, "instances.json")):
        raise SystemExit("instances.json already exists; not regenerating.")
    lg = os.path.join(LOGD, "instances_tm4.log")
    c = cfg()
    jobs, n_per = c["jobs"], c["n_per_job"]
    J = len(jobs)
    out, logs = [], []
    for m in c["models"]:
        C.SEED_START = int(c["seed_start"][m])
        nn, pp = C.SIZES[m]
        need = J * n_per[m]
        t0 = time.time()
        insts, fl = C.select_instances_full(nn, pp, C.M2, 0, need, size=m)
        assert fl["complete"] and len(insts) == need, (m, fl)
        out += assign_jobs(insts, jobs)
        for d in insts:
            d["role"] = "test"
        logs.append(fl)
        tee(lg, f"{m}: n={nn} p={pp} seed_start {C.SEED_START}; tried {fl['tried']}, kept {fl['kept']} (rej greedy-optimal {fl['rej_greedy_optimal']}, "
                f"rej p_rand {fl['rej_p_rand']}, both {fl['rej_both']}), seeds {fl['seed_first']}..{fl['seed_last']} [{time.time()-t0:.0f}s]")
    roots, extra = scan_roots()
    used, scanned = scan_used(roots, extra)
    new = {(d["size"], d["seed"]) for d in out}
    assert len(new) == len(out)
    same, other = check_overlap(new, used)
    tee(lg, "scanned files:")
    for s in scanned:
        tee(lg, f"  {s['file']}: {s['n_pairs']} (size, seed) pairs {s['by_size']}")
    tee(lg, f"used (size, seed) pairs in total: {len(used)}; same-model overlap with the new instances: {len(same)}; "
            f"raw seed numbers also used by another size (info): {len(other)} {other[:10]}")
    assert not same, f"overlap with previously used instances: {same[:10]}"
    for m in c["models"]:
        cnt = {}
        for d in out:
            if d["size"] == m:
                cnt[d["job"]] = cnt.get(d["job"], 0) + 1
        tee(lg, f"{m}: {sum(cnt.values())} instances; per job {cnt}")
    C.save_json(os.path.join(HERE, "instances.json"), dict(
        config=c, config_sha256=sha(os.path.join(HERE, CONFIG)), filter_log=logs,
        overlap=dict(files_scanned=scanned, n_used_pairs=len(used), same_size_overlap=[list(p) for p in same],
                     raw_seed_overlap_other_sizes=other,
                     note="key (model, seed); sizes of kodolas_8q entries without 'size'/'model' assumed L4; unknown sizes '?' count as every size"),
        instances=out))
    tee(lg, "instances.json written")


def load_instances(c):
    d = load_json(os.path.join(HERE, "instances.json"))
    pc = d["config"]
    for k in ("jobs", "n_per_job", "models", "seed_start"):
        assert pc[k] == c[k], f"instances.json was generated with a different {k}: {pc[k]} vs {c[k]}"
    J = len(c["jobs"])
    groups = {}
    for m in c["models"]:
        g = sorted([x for x in d["instances"] if x["size"] == m], key=lambda x: x["seed"])
        assert len(g) == J * c["n_per_job"][m] and len({x["seed"] for x in g}) == len(g), m
        for k, x in enumerate(g):
            assert x["job"] == c["jobs"][k % J], (m, x["seed"], x["job"])
        groups[m] = g
    return groups


def job_groups(groups, c):
    out = {}
    for j in c["jobs"]:
        out[j] = {m: [x for x in groups[m] if x["job"] == j] for m in c["models"]}
        assert all(len(out[j][m]) == c["n_per_job"][m] for m in c["models"])
    return out


# ----------------------------------------------------------------------------------------------
# Compile
# ----------------------------------------------------------------------------------------------
def compile_render(idict, model, fam, lam, r, name):
    """logical circuit via tm_noisy2.logical (read-only union ramps), transpile (min CZ over seeds 0..9, pinned layout of the model/family),
    ALAP schedule with the run-15 gate times, 156-qubit ISA with 16 dt delays, ideal check < 1e-6 (as pkg_tm3)"""
    import pkg8
    import tm_noisy as TN
    T2 = patch_noisy2()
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
    dev = float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - pid).max())
    assert dev < 1e-6, f"{name}: ideal deviation {dev}"
    return t, full, czs, bs, lay, dev


def measured_phys(full):
    m = {}
    for ci in full.data:
        if ci.operation.name == "measure":
            m[full.find_bit(ci.clbits[0]).index] = full.find_bit(ci.qubits[0]).index
    return [m[j] for j in range(len(m))]


def build_key(idict, model, fam, lam, r, name):
    """SHA-256 of everything the circuit is computed from (instance, ramp, layout, name): a stale meta/qpy of changed inputs is never reused"""
    ramp = union_ramp_c(model, r) if fam == "c" else union_ramp_d(model, lam, r)
    return hashlib.sha256(json.dumps([idict, list(ramp), layout_of(model, fam), name], sort_keys=True, default=float).encode()).hexdigest()


def _build_one(args):
    from qiskit import qpy
    idict, model, fam, lam, r, qdir, idir = args
    name = cname(model, fam, lam, r, idict["seed"])
    mp = os.path.join(idir, name + "_meta.json")
    pq, pt = os.path.join(qdir, name + ".qpy"), os.path.join(idir, name + "_t12.qpy")
    key = build_key(idict, model, fam, lam, r, name)
    if os.path.exists(mp) and os.path.exists(pq) and os.path.exists(pt):
        old = load_json(mp)
        if old.get("build_key") == key and old.get("qpy_sha256") == sha(pq) and old.get("t12_sha256") == sha(pt):
            return old                                              # finished earlier with identical inputs and intact files (resumable build)
    t, full, czs, bs, lay, dev = compile_render(idict, model, fam, lam, r, name)
    with open(os.path.join(idir, name + "_t12.qpy"), "wb") as f:
        qpy.dump(t, f)
    with open(os.path.join(qdir, name + ".qpy"), "wb") as f:
        qpy.dump(full, f)
    tgt = V3.H.get_fake().target
    oc = full.count_ops()
    res = dict(name=name, n_cz=int(oc.get("cz", 0)), cz_all_seeds=[int(c) for c in czs], best_tseed=int(bs),
               n_1q_pulses=int(oc.get("sx", 0) + oc.get("x", 0)), n_clbits=full.num_clbits,
               duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
               n_delay_not16=int(sum(1 for ci in full.data if ci.operation.name == "delay" and ci.operation.duration % 16)),
               measured_physical_qubits=measured_phys(full), layout=[int(v) for v in lay], ideal_dev=dev,
               build_key=key, qpy_sha256=sha(pq), t12_sha256=sha(pt))
    save_json(mp, res)                                              # written last: marks the circuit as finished
    return res


def _scratch(outdir):
    qdir, idir = os.path.join(outdir, "qpy"), os.path.join(outdir, "isa")
    os.makedirs(qdir, exist_ok=True)
    os.makedirs(idir, exist_ok=True)
    return qdir, idir


def run_smoke(outdir, arms_file=None):
    """first instance of each model (T2_5 needs arms_t25.json or --arms-file), all arms, through the build path into outdir"""
    c = cfg(arms_file, need_t25=True)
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
                  f"delays!=16dt {res['n_delay_not16']} ideal dev {res['ideal_dev']:.1e} opt_idx {oi} layout {res['layout']} [{time.time()-t0:.0f}s]", flush=True)
            assert res["n_delay_not16"] == 0 and res["n_clbits"] == 12


def run_regress(outdir):
    """tm3's seed-7000 T4_4 instance through the tm4 path (c r4, d 0.25gmax r4): CZ and ideal P(opt) must equal the tm3 manifest / predictions_tm3.json"""
    lg = os.path.join(LOGD, "regresszio_tm4.log")
    qdir, idir = _scratch(outdir)
    t3 = os.path.join(TM, "csomag_tm3")
    x = [d for d in load_json(os.path.join(t3, "instances.json"))["instances"] if d["size"] == "T4_4" and d["seed"] == 7000][0]
    pred = load_json(os.path.join(t3, "predictions_tm3.json"))["per_circuit"]
    man = {cc["name"]: cc for cc in load_json(os.path.join(t3, "circuits_manifest_tm3.json"))["circuits"]}
    oi = check_decoder(x, "T4_4")
    N = m1_cal()
    from qiskit import qpy
    ok = True
    for fam, lam, r, want_cz in (("c", None, 4, 840), ("d", "0.25gmax", 4, 854)):
        t0 = time.time()
        res = _build_one((x, "T4_4", fam, lam, r, qdir, idir))
        with open(os.path.join(qdir, res["name"] + ".qpy"), "rb") as f:
            full = qpy.load(f)[0]
        ops, perm = N.extract_full(full)
        pid = N.marginal(N.C.ideal_probs(ops), perm)
        p = float(pid[oi].sum())
        want = pred[res["name"]]["ideal"]["p_opt_raw"]
        good = abs(p - want) <= 1e-9 and res["n_cz"] == man[res["name"]]["n_cz"] == want_cz
        ok &= good
        tee(lg, f"{res['name']}: CZ {res['n_cz']} (tm3 {man[res['name']]['n_cz']}, expected {want_cz}); ideal P(opt) {p:.12f} vs tm3 {want:.12f} "
                f"(|diff| {abs(p-want):.2e}); duration {res['duration_us']:.3f} us (tm3 {man[res['name']]['duration_us']:.3f}); ideal dev {res['ideal_dev']:.1e} "
                f"-> {'OK' if good else 'MISMATCH'} [{time.time()-t0:.0f}s]")
    tee(lg, "REGRESS OK" if ok else "REGRESS FAILED")
    if not ok:
        raise SystemExit(1)


# ----------------------------------------------------------------------------------------------
# Job plan (pure)
# ----------------------------------------------------------------------------------------------
def job_pubs(c, seeds_by_model, dur, n):
    """pubs of one job at n shots per arm-instance: spam0, spam1, anchor, then 86 positions (T4_4/T2_5 rule), arms by the within-job per-model index parity"""
    pubs = [dict(circuit="spam12_zeros", role="spam", shots=c["spam_shots"]), dict(circuit="spam12_ones", role="spam", shots=c["spam_shots"]),
            dict(circuit=ANCHOR, role="anchor", shots=c["anchor_shots"])]
    n_pos = sum(len(v) for v in seeds_by_model.values())
    seq = position_models(n_pos, len(seeds_by_model["T4_4"]))
    kk = {m: 0 for m in c["models"]}
    for m in seq:
        k = kk[m]
        kk[m] += 1
        s = seeds_by_model[m][k]
        arms = {a["role"]: a for a in c["arms"][m]}
        for role in arm_order(k):
            a = arms[role]
            pubs.append(dict(circuit=cname(m, a["fam"], a["lam"], a["r"], s), role="arm", shots=n, model=m, arm_role=role, seed=s))
    assert kk == {m: len(seeds_by_model[m]) for m in c["models"]}
    m_ = sum(p["shots"] * (dur.get(p["circuit"], c["spam_dur_s"]) + c["rep_delay_s"]) for p in pubs)
    return pubs, m_, billed(m_)


def choose_shots(c, seeds_by_job, dur):
    n = int(c["shots_cap"]) // 16 * 16
    while n > 0 and max(job_pubs(c, seeds_by_job[j], dur, n)[2] for j in c["jobs"]) > c["budget_job_s"]:
        n -= 16
    if n <= 0:
        raise SystemExit("no shot count fits the per-job budget")
    return n


def circuit_entry(m, a, x, rr, c, qd=QPYD):
    nm = cname(m, a["fam"], a["lam"], a["r"], x["seed"])
    return dict(name=nm, model=m, role=a["role"], fam=a["fam"], lam=a["lam"], r=a["r"], arm=prefix(m, a), instance=x["seed"], seed=x["seed"],
                job=x["job"], decoder="bin12", n_users=x["n"], n_pairs=x["p"], nq=12, opt_clbit_indices=check_decoder(x, m),
                n_opt=x["exact"]["n_opt"], qpy_file=f"qpy/{nm}.qpy", qpy_sha256=sha(os.path.join(qd, nm + ".qpy")),
                n_cz=rr["n_cz"], cz_all_seeds=rr["cz_all_seeds"], n_1q_pulses=rr["n_1q_pulses"], n_clbits=rr["n_clbits"],
                measured_physical_qubits=rr["measured_physical_qubits"], duration_us=rr["duration_us"],
                n_delay_not16=rr["n_delay_not16"], layout=rr["layout"],
                source=f"isa/ (level 3, 10 seeds, pinned layout, min CZ) + ALAP 16 dt (pkg8.render8, {c['calibration']['name']} gate times)")


def assemble(c, groups, res, pkg, terv, cfg_sha, models=None):
    """manifest dict from the built circuits' meta (res: name -> meta); SPAM / anchor byte-identical copies go to pkg/qpy"""
    import shutil
    from qiskit import qpy
    models = models or list(c["models"])
    qd = os.path.join(pkg, "qpy")
    os.makedirs(qd, exist_ok=True)
    allinst = [(m, x) for m in models for x in groups[m]]
    jg = job_groups(groups, c)
    # SPAM + anchor: byte-identical copies
    man1 = load_json(os.path.join(K8, "csomag", "circuits_manifest.json"))
    spam = []
    for s in man1["spam"]:
        dst = os.path.join(qd, os.path.basename(s["qpy_file"]))
        shutil.copyfile(os.path.join(K8, "csomag", s["qpy_file"]), dst)
        assert sha(dst) == s["qpy_sha256"]
        with open(dst, "rb") as f:
            sq = qpy.load(f)[0]
        spam.append(dict(arm="spam", name=s["name"], qpy_file="qpy/" + os.path.basename(dst), qpy_sha256=sha(dst), shots=c["spam_shots"],
                         duration_us=c["spam_dur_s"] * 1e6, measured_physical_qubits=measured_phys(sq),
                         source="kodolas_8q/csomag/qpy (byte-identical)"))
    assert [s["name"] for s in spam] == ["spam12_zeros", "spam12_ones"]
    c1 = [cc for cc in man1["circuits"] if cc["name"] == ANCHOR][0]
    adst = os.path.join(qd, ANCHOR + ".qpy")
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
        for a in c["arms"][m]:
            circuits.append(circuit_entry(m, a, x, res[cname(m, a["fam"], a["lam"], a["r"], x["seed"])], c, qd))
    for cc in circuits[1:]:
        assert cc["n_delay_not16"] == 0 and cc["n_clbits"] == 12, cc["name"]
    dur = {cc["name"]: cc["duration_us"] * 1e-6 for cc in circuits}
    seeds_by_job = {j: {m: [x["seed"] for x in jg[j][m]] for m in c["models"]} for j in c["jobs"]}
    n = choose_shots(c, seeds_by_job, dur)
    assert n == int(c["kieg2"]["shots_per_arm_instance"]), f"a kieg2 lovesszama ({c['kieg2']['shots_per_arm_instance']}) nem fer a job-keretbe (valasztott: {n})"
    jobs, tot_billed = {}, 0.0
    for j in c["jobs"]:
        pubs, m_, b = job_pubs(c, seeds_by_job[j], dur, n)
        assert len(pubs) == 175 and len(pubs) <= c["max_pubs"] and len({p["circuit"] for p in pubs}) == len(pubs), (j, len(pubs))
        assert b <= c["budget_job_s"]
        tot_billed += b
        jobs[j] = dict(pubs=pubs, n_pubs=len(pubs), total_shots=int(sum(p["shots"] for p in pubs)), model_time_s=m_, billed_estimate_s=b,
                       instances=seeds_by_job[j], tag=f"{c['tag']}_{j}",
                       cz_by_model={m: sum(cc["n_cz"] for cc in circuits[1:] if cc["model"] == m and cc["job"] == j) for m in c["models"]},
                       duration_us_by_model={m: sum(cc["duration_us"] for cc in circuits[1:] if cc["model"] == m and cc["job"] == j) for m in c["models"]})
    assert tot_billed <= c["qpu_total_cap_s"], f"sum of the billed estimates {tot_billed:.1f} s exceeds qpu_total_cap_s"
    fd = fetch_dir(c)
    man = dict(backend=c["backend"], experiment=c["experiment"], tag=c["tag"], config=c, shots_per_arm_instance=n,
               models=list(c["models"]), arms={m: [dict(a, name_prefix=prefix(m, a)) for a in c["arms"][m]] for m in c["models"]},
               arms_t25_sha256=sha(c["arms_file"]) if c["arms_file"] else None,
               calibration=dict(c["calibration"], job_meta_sha256=sha(os.path.join(fd, c["calibration"]["job_meta"])),
                                counts_sha256=sha(os.path.join(fd, c["calibration"]["counts"]))),
               jobs=jobs, circuits=circuits, spam=spam, budget_job_s=c["budget_job_s"], max_exec_s=c["max_exec_s"], qpu_total_cap_s=c["qpu_total_cap_s"],
               billed_total_estimate_s=tot_billed, ring12=load_json(os.path.join(C.ROOT, "results_v3", "hw_layout.json"))["ring"],
               runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
               decoders={"bin12": "clbit j = logical qubit j (counts key character j from the right); T(n,p): users clbits 0..n-1, pair k = clbits (n+2k, n+2k+1); "
                                  "pair '11' forbidden (= tm_core.BinBase.feas, asserted per instance); optimal = any optimal assignment (tm_core.bin_index)",
                         "bin8": "anchor only: pair k = clbits (2k, 2k+1), k<4; '11' forbidden"},
               order_rule="pubs: spam0, spam1, anchor, then positions i=0..85: T4_4 if floor((i+1)*30/86) > floor(i*30/86) else T2_5; that job's next instance of the "
                          "model (seed order); arms by the within-job per-model index parity (even km,pen / odd pen,km)",
               clbit_convention="counts key character j from the right = clbit j = logical qubit j",
               terv_tm4_sha256=terv, tm4_config_sha256=cfg_sha, anchor_sha256=ANCHOR_SHA)
    return man


def run_build(workers=7, only=None):
    import shutil
    from concurrent.futures import ProcessPoolExecutor
    from qiskit import qpy
    terv, cfg_sha = terv_ok()
    c = cfg(need_t25=(only != "T4_4"))
    assert workers <= 7
    models = [only] if only else list(c["models"])
    check_ramps(c, models)
    os.makedirs(QPYD, exist_ok=True)
    os.makedirs(ISAD, exist_ok=True)
    groups = load_instances(c)
    allinst = [(m, x) for m in models for x in groups[m]]
    for m, x in allinst:
        check_decoder(x, m)
    work = [(x, m, a["fam"], a["lam"], a["r"], QPYD, ISAD) for m, x in allinst for a in c["arms"][m]]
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
    for m in models:
        for a in c["arms"][m]:
            rows = [r for n_, r in res.items() if n_.startswith(prefix(m, a) + "__")]
            print(m, a["role"], prefix(m, a), "n", len(rows), "CZ", min(x["n_cz"] for x in rows), max(x["n_cz"] for x in rows), "us",
                  round(min(x["duration_us"] for x in rows), 2), round(max(x["duration_us"] for x in rows), 2),
                  "delays not16", sum(x["n_delay_not16"] for x in rows))
    if only:
        print(f"--only {only}: no manifest written")
        return
    man = assemble(c, groups, res, HERE, terv, cfg_sha, models)
    save_json(os.path.join(HERE, MANIFEST), man)
    jobs, n, tot_billed = man["jobs"], man["shots_per_arm_instance"], man["billed_total_estimate_s"]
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
    return cc["name"], met(pv), met(pid), float(info["dur_us"]), pv.astype(np.float32), sha(os.path.join(HERE, cc["qpy_file"]))


def _store(out, dists, res, k, t0):
    name, m, mi, dur, pv, qsha = res
    out[name] = dict(M1=m, ideal=mi, M1_dur_us=dur, qpy_sha256=qsha)
    dists[name] = pv
    print(f"[{time.time()-t0:6.0f}s] {k+1} {name} M1 raw {100*m['p_opt_raw']:.2f}% valid {100*m['valid']:.1f}%", flush=True)


def run_predict(part=None, nparts=None, workers=1, manifest=None, outdir=None):
    from concurrent.futures import ProcessPoolExecutor
    assert workers <= 7
    od = outdir or HERE
    os.makedirs(od, exist_ok=True)
    man = load_json(manifest or os.path.join(HERE, MANIFEST))
    if not manifest:
        assert man["terv_tm4_sha256"] == terv_ok()[0]
    circ = man["circuits"]
    sfx = ""
    if part is not None:
        assert nparts and 0 <= part < nparts
        circ = circ[part::nparts]
        sfx = f"_p{part}"
    pj = os.path.join(od, f"pred_raw_tm4{sfx}.json")
    pn = os.path.join(od, f"distributions_tm4{sfx}.npz")
    out = load_json(pj)["per_circuit"] if os.path.exists(pj) else {}
    dists = dict(np.load(pn)) if os.path.exists(pn) and out else {}
    todo = [cc for cc in circ if cc["name"] not in out or out[cc["name"]].get("qpy_sha256") != cc["qpy_sha256"]]      # stale / unhashed rows are recomputed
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


def check_pred_sha(man, raw):
    """every manifest circuit's prediction row must carry the qpy SHA-256 of the circuit in the manifest (no stale M1 rows)"""
    bad = [cc["name"] for cc in man["circuits"] if raw.get(cc["name"], {}).get("qpy_sha256") != cc["qpy_sha256"]]
    if bad:
        raise SystemExit(f"{len(bad)} prediction row(s) are missing or computed from a different qpy than the manifest's (e.g. {bad[:3]}); rerun --predict for them.")


def run_merge_pred():
    import glob
    import shutil
    man = load_json(os.path.join(HERE, MANIFEST))
    out, dists = {}, {}
    parts = sorted(glob.glob(os.path.join(HERE, "pred_raw_tm4_p*.json")))
    assert parts, "no part files"
    for p in parts:
        out.update(load_json(p)["per_circuit"])
        dists.update(dict(np.load(p.replace("pred_raw_tm4_p", "distributions_tm4_p").replace(".json", ".npz"))))
    names = [cc["name"] for cc in man["circuits"]]
    miss = [n for n in names if n not in out or n not in dists]
    assert not miss, f"missing {len(miss)} circuits, e.g. {miss[:3]}"
    assert set(out) == set(names)
    check_pred_sha(man, out)
    np.savez_compressed(os.path.join(HERE, "distributions_tm4.npz"), **{n: dists[n] for n in names})
    save_json(os.path.join(HERE, "pred_raw_tm4.json"), dict(per_circuit={n: out[n] for n in names}, merged_from=[os.path.basename(p) for p in parts]))
    lg = os.path.join(HERE, "logs", "pred_parts")
    os.makedirs(lg, exist_ok=True)
    for p in parts:
        for q in (p, p.replace("pred_raw_tm4_p", "distributions_tm4_p").replace(".json", ".npz")):
            shutil.move(q, os.path.join(lg, os.path.basename(q)))
    print(f"merged {len(names)} circuits from {len(parts)} parts")


# ----------------------------------------------------------------------------------------------
# Gate (terv 9.): power of the Z tests on the merged M1 predictions; Freeze / hashes (terv 11.)
# ----------------------------------------------------------------------------------------------
PKG = HERE                    # package directory of gate / freeze / rehash (--dir only for trial packages)
GATE_JSON = "gate_tm4.json"
PRED_JSON, PRED_SHA = "predictions_tm4.json", "predictions_tm4.sha256"
HASH_FILE = "hashes_tm4.sha256"
LOG_FILES = ("logs/z_szoras_kalibracio.py", "logs/z_szoras_kalibracio.out", "logs/tervezesi_ero.py", "logs/terv_tm4_vazlat_fable_elott.md",
             "logs/kozos_fajlok_elotte.sha256", "logs/lovesszam_kieg2.py", "logs/lovesszam_kieg2.out", "logs/gate_tm4_nogo_0204.json",
             "logs/gate_tm4_nogo_0204.log", "logs/circuits_manifest_tm4_448_nogo_0204.json")


def gate_compute(man, raw, c, usage_pct=None):
    """Var(Z_i) per model and job = Var_i(Z_i^M1) (between instances, ddof 1) + mean binomial shot variance (M1 P's, manifest shots, both arms, / Mbar^2) + sigma_extra^2;
    job-blocked SE, Welch-Satterthwaite df, noncentral t, two-sided alpha. Mbar = mean M1 raw P(opt) of the arm over ALL instances of the model."""
    import eval_tm4 as EV
    shots = man["shots_per_arm_instance"]
    alpha = float(c["alpha"])
    jobs = list(man["jobs"])
    T, S = "T2_5", "T4_4"
    idx = EV.circuit_index(man)
    P = {x["name"]: raw[x["name"]]["M1"]["p_opt_raw"] for x in man["circuits"]}
    Mbar = {m: {a: float(np.mean([P[idx[(m, a, s)]] for j in jobs for s in man["jobs"][j]["instances"][m]])) for a in ("km", "pen")} for m in (T, S)}

    def groups(m, sx):
        g, det = [], {}
        for j in jobs:
            ss = man["jobs"][j]["instances"][m]
            pk = np.array([P[idx[(m, "km", s)]] for s in ss])
            pp = np.array([P[idx[(m, "pen", s)]] for s in ss])
            z = pk / Mbar[m]["km"] - pp / Mbar[m]["pen"]
            vb = float(z.var(ddof=1))
            sv = float(np.mean(pk * (1 - pk) / shots / Mbar[m]["km"] ** 2 + pp * (1 - pp) / shots / Mbar[m]["pen"] ** 2))
            g.append((len(ss), 0.0, vb + sv + sx * sx))
            det[f"{m}|{j}"] = dict(n=len(ss), var_between_M1=vb, shot_var=sv, sigma_extra=sx, var_total=vb + sv + sx * sx, mean_Z_M1=float(z.mean()))
        return g, det

    def block(sx):
        g25, d25 = groups(T, sx)
        g44, d44 = groups(S, sx)
        se25, df25, _ = EV.lincomb([(1.0, g25)])
        se44, df44, _ = EV.lincomb([(1.0, g44)])
        seD, dfD, _ = EV.lincomb([(1.0, g44), (-1.0, g25)])
        seQ, dfQ, _ = EV.lincomb([(1.0, g25), (-0.5, g44)])
        pw = lambda se, df, e: EV.power_at(e, se, df, alpha)          # noqa: E731
        out = dict(sigma_extra_Z=sx,
                   Z_T25=dict(se=se25, df=df25, power={"-0.20": pw(se25, df25, -0.20), "-0.10": pw(se25, df25, -0.10)}),
                   S1_Z_T44=dict(se=se44, df=df44, power={"-0.20": pw(se44, df44, -0.20), "-0.10": pw(se44, df44, -0.10)}),
                   S2_D=dict(se=seD, df=dfD, power={"0.10": pw(seD, dfD, 0.10), "0.20": pw(seD, dfD, 0.20)}),
                   S3_Q=dict(se=seQ, df=dfQ, power={"0.10": pw(seQ, dfQ, 0.10), "0.20": pw(seQ, dfQ, 0.20)}))
        return out, {**d25, **d44}
    sx0 = float(c["sigma_extra_Z"])
    prim, det = block(sx0)
    sens = {f"sigma_extra_{s}": block(float(s))[0] for s in c["sigma_extra_Z_sens"]}
    gc = c["gate"]
    p20, p10 = prim["Z_T25"]["power"]["-0.20"], prim["Z_T25"]["power"]["-0.10"]
    cond1 = bool(p20 >= gc["power_main_min"] and p10 >= gc["power_half_min"])
    umax, usrc = kieg_claude_max(gc)
    cond2 = None if usage_pct is None else bool(usage_pct < umax)
    out = dict(shots=shots, jobs=jobs, alpha=alpha, Mbar_M1=Mbar, primary=prim, sensitivity=sens, groups_M1=det,
               gate=dict(power_Z_T25_at_m0_20=p20, power_Z_T25_at_m0_10=p10, min_main=gc["power_main_min"], min_half=gc["power_half_min"], cond1_power=cond1,
                         claude_usage_pct=usage_pct, claude_usage_max_pct=umax, claude_usage_max_source=usrc, cond2_usage=cond2,
                         cond3_review="nem ez a program dönti el (a freeze --review-ok jelzőjével rögzítendő)",
                         go_machine_conditions=bool(cond1 and cond2 is True)))
    return out


def print_gate(g, log=None):
    def say(s):
        print(s)
        if log:
            tee(log, s) if False else open(log, "a", encoding="utf-8").write(s + "\n")
    say(f"lövés/kar-példány {g['shots']}, jobok {g['jobs']}, M̄(M1) {g['Mbar_M1']}")

    def row(tag, b):
        say(f"  {tag}: " + "; ".join(f"{k} SE {v['se']:.4f} df {v['df']:.0f} erő " + "/".join(f"{e}:{p:.3f}" for e, p in v["power"].items())
                                       for k, v in b.items() if isinstance(v, dict)))
    row(f"σ_extra,Z = {g['primary']['sigma_extra_Z']} (elsődleges)", g["primary"])
    for k, b in g["sensitivity"].items():
        row(f"érzékenység {k}", b)
    gt = g["gate"]
    say(f"KAPU: erő(Z_T25 = -0,20) = {gt['power_Z_T25_at_m0_20']:.3f} (>= {gt['min_main']}), erő(-0,10) = {gt['power_Z_T25_at_m0_10']:.3f} (>= {gt['min_half']}) -> 1. feltétel "
        f"{'teljesül' if gt['cond1_power'] else 'NEM teljesül'}; Claude-használat {gt['claude_usage_pct']} % (< {gt['claude_usage_max_pct']} kell) -> "
        f"{'teljesül' if gt['cond2_usage'] else ('NEM teljesül' if gt['cond2_usage'] is False else 'nincs megadva')}; review: {gt['cond3_review']}")
    say(f"gépi feltételek (1 és 2): {'GO' if gt['go_machine_conditions'] else 'NO-GO'}")


def kieg2_manifest_ok(man, c):
    """a manifest a kieg2 szerint epult: lovesszam, a harom keret es a kieg2 hash-ei egyeznek; kulonben SystemExit (futtasd ujra a --build-et)"""
    k2 = c["kieg2"]
    ok = (man["shots_per_arm_instance"] == int(k2["shots_per_arm_instance"]) and man.get("config", {}).get("kieg2") == k2
          and man["max_exec_s"] == c["max_exec_s"] and man["qpu_total_cap_s"] == c["qpu_total_cap_s"] and man["budget_job_s"] == c["budget_job_s"]
          and all(p["shots"] == man["shots_per_arm_instance"] for j in man["jobs"] for p in man["jobs"][j]["pubs"] if p["role"] == "arm"))
    if not ok:
        raise SystemExit("a manifest nem a terv_tm4_kieg2 szerinti (lovesszam / keretek / kieg2-hash); futtasd ujra a --build-et.")


def run_gate(usage_pct=None):
    terv, cfg_sha = terv_ok()
    c = cfg(os.path.join(PKG, ARMS_T25), need_t25=True)
    man = load_json(os.path.join(PKG, MANIFEST))
    assert man["terv_tm4_sha256"] == terv and man["tm4_config_sha256"] == cfg_sha
    kieg2_manifest_ok(man, c)
    raw = load_json(os.path.join(PKG, "pred_raw_tm4.json"))["per_circuit"]
    assert set(raw) == {x["name"] for x in man["circuits"]}
    check_pred_sha(man, raw)
    g = gate_compute(man, raw, c, usage_pct)
    g.update(manifest_sha256=sha(os.path.join(PKG, MANIFEST)), config_sha256=cfg_sha, pred_raw_sha256=sha(os.path.join(PKG, "pred_raw_tm4.json")),
             arms_t25_sha256=sha(os.path.join(PKG, ARMS_T25)))
    save_json(os.path.join(PKG, GATE_JSON), g)
    lg = os.path.join(PKG, "logs", "gate_tm4.log")
    os.makedirs(os.path.dirname(lg), exist_ok=True)
    with open(lg, "w", encoding="utf-8") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    print_gate(g, lg)


def hashable_files():
    out = []
    for root, dirs, files in os.walk(PKG):
        dirs[:] = [d for d in dirs if d not in ("runs", "logs", "gate", "__pycache__", "_selftest_tmp")]
        for f in files:
            if f in (HASH_FILE, "eredmeny_tm4.json"):
                continue
            if f.endswith((".qpy", ".json", ".py", ".md", ".npz", ".sha256")):
                out.append(os.path.relpath(os.path.join(root, f), PKG).replace("\\", "/"))
    out += [x for x in LOG_FILES if os.path.isfile(os.path.join(PKG, x))]
    return sorted(set(out))


def write_hashes():
    with open(os.path.join(PKG, HASH_FILE), "w", newline="\n") as f:
        for rel in hashable_files():
            f.write(f"{sha(os.path.join(PKG, rel))}  {rel}\n")


def no_submissions():
    import glob
    ex = glob.glob(os.path.join(PKG, "runs", "submit_*"))
    if ex:
        raise SystemExit(f"runs/ already holds submission records / locks ({[os.path.basename(x) for x in ex][:4]}): no rehash / freeze after a submission; refusing.")


def run_rehash():
    no_submissions()
    with open(os.path.join(PKG, PRED_SHA)) as f:
        want = f.read().split()[0]
    assert sha(os.path.join(PKG, PRED_JSON)) == want
    write_hashes()
    print(f"{HASH_FILE} rewritten,", len(hashable_files()), "files")


def model_files(c):
    """relative paths that TM/ellenoriz_model_files.py resolves under tovabb/ or d2d_qaoa/"""
    mf = {}
    for rel in ("pkg8q3.py", "pkg8.py", "noisy8.py", "enc8.py"):
        mf["kodolas_8q/" + rel] = sha(os.path.join(K8, rel))
    for rel in ("tm_core.py", "tm_noisy.py", "tm_noisy2.py", "sel_km.json", "sel_penbin.json", "noisy2/layouts.json", "noisy2/ramps_extra.json"):
        p = os.path.join(TM, rel)
        if os.path.exists(p):
            mf["teljes_modell/" + rel] = sha(p)
        else:
            assert rel == "noisy2/ramps_extra.json", rel
    for rel in ("sel_km.json", "sel_penbin.json", "instances.json", "noisy2/layouts.json", "noisy2/ramps_extra.json",
                "noisy2_T2_5.json", "valaszt_t25.py", "tm4_t25.py", "ext_check.py"):
        p = os.path.join(HANG, rel)
        assert os.path.exists(p), p
        mf["teljes_modell/csomag_tm4/hangolas/" + rel] = sha(p)
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        mf[rel] = sha(os.path.join(C.ROOT, rel))
    fd = fetch_dir(c)
    for k in ("job_meta", "counts"):
        p = os.path.join(fd, c["calibration"][k])
        mf[os.path.relpath(p, os.path.join(TM, "..")).replace("\\", "/")] = sha(p)
    return mf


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
    return dict(arms=arms, Mbar_M1=gate["Mbar_M1"], groups=gate["groups_M1"], gate=gate,
                anchor=dict(M1_p_opt_raw=a8["M1"]["p_opt_raw"], M1_valid=a8["M1"]["valid"], ideal=a8["ideal"]["p_opt_raw"]) if a8 else None)


def run_freeze(review_ok=False):
    pj = os.path.join(PKG, PRED_JSON)
    if os.path.exists(pj):
        raise SystemExit("predictions_tm4.json is already frozen")
    no_submissions()
    if not review_ok:
        raise SystemExit("--review-ok is required (the review condition of the gate is decided outside this program); not freezing.")
    terv, cfg_sha = terv_ok()
    c = cfg(os.path.join(PKG, ARMS_T25), need_t25=True)
    man = load_json(os.path.join(PKG, MANIFEST))
    assert man["terv_tm4_sha256"] == terv and man["tm4_config_sha256"] == cfg_sha
    kieg2_manifest_ok(man, c)
    gp = os.path.join(PKG, GATE_JSON)
    if not os.path.exists(gp):
        raise SystemExit("gate_tm4.json is missing: run --gate first; not freezing.")
    gate = load_json(gp)
    if not gate.get("gate", {}).get("go_machine_conditions"):
        raise SystemExit("the gate (power and Claude-usage conditions) says NO-GO; not freezing.")
    for k, p in (("manifest_sha256", MANIFEST), ("config_sha256", CONFIG), ("pred_raw_sha256", "pred_raw_tm4.json"), ("arms_t25_sha256", ARMS_T25)):
        if gate.get(k) != sha(os.path.join(PKG, p)):
            raise SystemExit(f"gate_tm4.json is stale ({k} differs from the current {p}); rerun --gate. Not freezing.")
    raw = load_json(os.path.join(PKG, "pred_raw_tm4.json"))["per_circuit"]
    assert set(raw) == {x["name"] for x in man["circuits"]}
    check_pred_sha(man, raw)
    summ = pred_summary(man, raw, gate, c)
    files = [TERV_MD, TERV_SHA, CONFIG, KIEG_MD, KIEG_JSON, KIEG_SHA, KIEG2_MD, KIEG2_JSON, KIEG2_SHA, "logs/lovesszam_kieg2.py", "logs/lovesszam_kieg2.out",
             "logs/gate_tm4_nogo_0204.json", "logs/gate_tm4_nogo_0204.log", "logs/circuits_manifest_tm4_448_nogo_0204.json", ARMS_T25, MANIFEST, GATE_JSON, "eval_tm4.py", "run_ibm_tm4.py", "pkg_tm4.py", "distributions_tm4.npz", "pred_raw_tm4.json",
             "instances.json", "hangolas/noisy2_T2_5.json", "hangolas/valaszt_t25.py", "hangolas/tm4_t25.py", "hangolas/ext_check.py"] + [x["qpy_file"] for x in man["circuits"]] + [s["qpy_file"] for s in man["spam"]]
    jobs = c["jobs"]
    pred = dict(title="tm4: KM extra loss vs M1 with 2 users (T2_5) vs 4 users (T4_4), 12 binary qubits, 6 jobs; pre-registered descriptive M1 prediction",
                status="frozen BEFORE any hardware data; submission is decided by the parent session",
                terv=dict(terv_tm4_md=terv, tm4_config_sha256=cfg_sha, arms_t25_sha256=sha(os.path.join(PKG, ARMS_T25)),
                          terv_tm4_kieg_md=sha(os.path.join(PKG, KIEG_MD)), terv_tm4_kieg_json=sha(os.path.join(PKG, KIEG_JSON)),
                          terv_tm4_kieg2_md=sha(os.path.join(PKG, KIEG2_MD)), terv_tm4_kieg2_json=sha(os.path.join(PKG, KIEG2_JSON)),
                          kieg2_note="2026-12-02 02:21: a 02:04-es kapu NO-GO volt (448 loves); a lovesszam 576-ra emelve kizarolag az M1-josbol, gepi adat nelkul"),
                jobs={j: dict(instances=man["jobs"][j]["instances"], n_pubs=man["jobs"][j]["n_pubs"], total_shots=man["jobs"][j]["total_shots"],
                              billed_estimate_s=man["jobs"][j]["billed_estimate_s"]) for j in jobs},
                shots_per_arm_instance=man["shots_per_arm_instance"],
                decision_rules=dict(alpha=c["alpha"], jobs=jobs, n_per_job=c["n_per_job"], named_phi=c["named_phi"],
                                    method="Z_i = P_km,i/Mbar_km - P_pen,i/Mbar_pen (raw hw P(opt)); Mbar = mean frozen M1 raw P(opt) of the arm over the instances of the model's complete jobs; "
                                           "primary: Zbar_T25 job-blocked (Zbar = mean_j Zbar_j, SE^2 = 1/J^2 sum_j s2_j/n_j), Welch-Satterthwaite df, two-sided t, alpha 5%; "
                                           "S1 Zbar_T44; S2 D = Zbar_T44 - Zbar_T25; S3 Q = Zbar_T25 - Zbar_T44/2 (SE^2 = SE^2_T25 + SE^2_T44/4); sensitivity: residual SE (13.4)",
                                    outcomes=["a KM M1-en felüli többletvesztesége 2 felhasználóval is kimutatható", "2 felhasználóval a KM a jóslatához képest kevesebbet veszít, mint a büntetőtagos",
                                              "2 felhasználóval nem mutatható ki"],
                                    reading="terv 10. (K/F/J), only if S1 is significantly < 0", no_data="nincs adat", one_job="egy job, nincs ítélet",
                                    completeness="a job counts only if every pub has exactly the manifest's shots, empty problems, correct tags; >= 2 complete jobs: verdict; exactly one: descriptive; none: nincs adat"),
                model=dict(name="M1 (fit_M1.json), central", calibration=f"{c['calibration']['name']}: {c['calibration']['fetch_dir']} calibration_at_job_time + SPAM"),
                summary=summ, per_circuit=raw, hashes={f: sha(os.path.join(PKG, f)) for f in files}, model_files=model_files(c))
    save_json(pj, pred)
    h = sha(pj)
    with open(os.path.join(PKG, PRED_SHA), "w", newline="\n") as f:
        f.write(f"{h}  {PRED_JSON}\n")
    write_hashes()
    print(PRED_JSON, h)
    print(json.dumps({k: summ[k] for k in ("arms", "Mbar_M1", "anchor")}, indent=1, default=float))


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--instances", action="store_true")
    ap.add_argument("--smoke", metavar="DIR")
    ap.add_argument("--regress", metavar="DIR")
    ap.add_argument("--arms-file", default=None)
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--only", choices=["T2_5", "T4_4"], default=None)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--predict", action="store_true")
    ap.add_argument("--part", type=int, default=None)
    ap.add_argument("--nparts", type=int, default=None)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--merge-pred", action="store_true")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--claude-usage-pct", type=float, default=None)
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--review-ok", action="store_true", help="the review condition of the gate is satisfied (decided outside this program)")
    ap.add_argument("--rehash", action="store_true")
    ap.add_argument("--dir", default=None, help="package directory of --gate/--freeze/--rehash (trial packages only; default: this folder)")
    a = ap.parse_args()
    global PKG
    if a.dir:
        PKG = os.path.abspath(a.dir)
    if a.workers is not None and not (1 <= a.workers <= 7):
        ap.error("--workers must be 1..7")
    if a.instances:
        run_instances()
    if a.regress:
        run_regress(a.regress)
    if a.smoke:
        run_smoke(a.smoke, a.arms_file)
    if a.build:
        run_build(a.workers or 7, a.only)
    if a.predict:
        run_predict(a.part, a.nparts, a.workers or 1, a.manifest, a.outdir)
    if a.merge_pred:
        run_merge_pred()
    if a.gate:
        run_gate(a.claude_usage_pct)
    if a.freeze:
        run_freeze(a.review_ok)
    if a.rehash:
        run_rehash()


if __name__ == "__main__":
    main()
