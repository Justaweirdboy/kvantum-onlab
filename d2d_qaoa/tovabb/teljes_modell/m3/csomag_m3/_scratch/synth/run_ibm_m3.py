"""run_ibm_m3.py: the m3 machine experiment (ONE candidate: one model, arms A / B, one depth r; jobs A-E; config m3gep_config.json) on ibm_kingston.
Ported from run_ibm_tm4.py; every safety guard of tm4 is kept (hash verification, lock files, fail-closed duplicate guard, cumulative QPU guard, --max-exec required).
  - per-job fail-closed duplicate guard: local runs/submit_{J}_*/submission.json AND the server-side tag d2d_m3_{J}
    (service.jobs(job_tags=...), fallback: unlimited scan); if the server-side check fails there is no submission;
  - --max-exec is REQUIRED for --submit and must be <= max_exec_s (config, 30); cumulative QPU guard: refuses if (the max_execution_time of all jobs that already have a
    local submission record) + this job's max-exec > qpu_total_cap_s (config, 150 s);
  - REQUIRES terv_m3_gep.md in the package (listed in the manifest and in the frozen predictions) next to the external terv_m3.md / terv_m3_kieg.md and the m3 code files;
  - a smoke/trial config (config key "smoke": true) can never be submitted;
  - submission.json is written BEFORE sampler.run, job_id is added afterwards;
  - tags: d2d_m3, d2d_m3_{J}, psha_a_<first 32 hex of predictions_m3.json sha256>, psha_b_<last 32 hex>;
  - twirling (gates and measure) and dynamical decoupling off (logged);
  - --fetch JOB_ID: the job letter comes from the job's own tags; checks pub count, per-pub shot sums, tags, backend; writes runs/fetch_{J}_{job}/counts_m3.json
    (input of eval_m3.py --counts J=PATH), raw_counts.json, job_meta.json (incl. calibration_at_job_time, usage).
QiskitRuntimeService is imported ONLY inside the submit / fetch / usage / --real-backend code paths. This file never reads credential files itself.

Usage:
    python run_ibm_m3.py --verify                      # check every hash; submits nothing
    python run_ibm_m3.py --dry-run J [--real-backend] [--account NAME]   # verify_all + FakeKingston target validation + estimated QPU time
    python run_ibm_m3.py --submit J --max-exec S [--yes] --account uj    # verify_all, guards, confirmation ('igen'), then 1 job
    python run_ibm_m3.py --fetch JOB_ID [--account NAME]
    python run_ibm_m3.py --usage --account uj          # read-only: account quota and the server-side d2d_m3 jobs
"""

import argparse, glob, hashlib, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
BILL_SLOPE, BILL_FIXED, BILL_PROP = 1.047, 3.95, 1.290
CONFIG = "m3gep_config.json"
PRED_JSON = "predictions_m3.json"; PRED_SHA = "predictions_m3.sha256"
TERV = "terv_m3.md"; KIEG = "terv_m3_kieg.md"; GEP = "terv_m3_gep.md"       # TERV / KIEG live in m3/ (found by walking up), GEP in the package
EXPERIMENT = "m3gep"
MANIFEST = "circuits_manifest_m3.json"
COUNTS = "counts_m3.json"
HASHES = "hashes_m3.sha256"
REQUIRED_ACCOUNT = "uj"          # the only saved-account name allowed for submit / fetch / usage / real-backend dry-run


def file_sha256(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load_config():
    with open(os.path.join(HERE, CONFIG), encoding="utf-8") as f:
        return json.load(f)


CFG = load_config()
if CFG.get("smoke"):
    SMOKE = True
else:
    SMOKE = False
BACKEND = CFG["backend"]; TAG = CFG["tag"]; JOBS = tuple(CFG["jobs"])
REP_DELAY_S = float(CFG["rep_delay_s"]); SPAM_DUR_S = float(CFG["spam_dur_s"])
MAX_EXEC_S = int(CFG["max_exec_s"]); BUDGET_JOB_S = float(CFG["budget_job_s"]); QPU_TOTAL_CAP_S = float(CFG["qpu_total_cap_s"]); MAX_PUBS = int(CFG["max_pubs"])


def billed_estimate(m):
    return max(BILL_SLOPE * m + BILL_FIXED, BILL_PROP * m)


def job_tags_for(h, j):
    return [TAG, f"{TAG}_{j}", "psha_a_" + h[:32], "psha_b_" + h[32:]]


def _service(account=None):
    """the ONLY place that imports/constructs QiskitRuntimeService (lazy). account = saved-account NAME only (never a credential)."""
    if account != REQUIRED_ACCOUNT:
        raise SystemExit(f"csak a --account {REQUIRED_ACCOUNT} fiók használható (kapott: {account!r}); nem csatlakozom.")
    from qiskit_ibm_runtime import QiskitRuntimeService
    return QiskitRuntimeService(name=account) if account else QiskitRuntimeService()


def load_manifest():
    return json.load(open(os.path.join(HERE, MANIFEST), encoding="utf-8"))


def find_m3dir():
    """the m3/ folder (holds terv_m3.md): the first ancestor of this file's folder that contains it"""
    d = HERE
    while True:
        if os.path.isfile(os.path.join(d, TERV)):
            return d
        nd = os.path.dirname(d)
        if nd == d:
            raise SystemExit(f"a {TERV} nem található a mappa egyik szülőjében sem; semmit nem küldtem be.")
        d = nd


def resolve_ext(key):
    """keys of the frozen 'external_hashes': 'M3/<rel to m3/>', 'TM/<rel to teljes_modell/>', 'K8/<rel to kodolas_8q/>', 'ROOT/<rel to d2d_qaoa/>'"""
    m3 = find_m3dir(); tm = os.path.dirname(m3)
    base = {"M3": m3, "TM": tm, "K8": os.path.join(os.path.dirname(tm), "kodolas_8q"), "ROOT": os.path.dirname(os.path.dirname(tm))}
    pre, _, rel = key.partition("/")
    if pre not in base:
        raise SystemExit(f"ismeretlen külső hash-kulcs: {key}; semmit nem küldtem be.")
    return os.path.join(base[pre], rel)


def terv_check(rec_ext):
    """terv_m3.md and terv_m3_kieg.md (external, in m3/) and terv_m3_gep.md (package) must exist and match the frozen hashes; every other external file too.
    Returns (terv sha, kieg sha, gep sha, config sha)."""
    for need in ("M3/" + TERV, "M3/" + KIEG):
        if need not in rec_ext:
            raise SystemExit(f"a {PRED_JSON} nem rögzíti a(z) {need} külső hash-ét; semmit nem küldtem be.")
    for k, w in rec_ext.items():
        q = resolve_ext(k)
        if not os.path.isfile(q) or file_sha256(q) != w:
            raise SystemExit(f"a külső fájl ({k}) SHA-256-ja nem egyezik a {PRED_JSON}-ban rögzítettel; semmit nem küldtem be.")
    gp = os.path.join(HERE, GEP)
    if not os.path.isfile(gp):
        raise SystemExit(f"a {GEP} hiányzik a csomagból (a gépi terv kötelező); semmit nem küldtem be.")
    return rec_ext["M3/" + TERV], rec_ext["M3/" + KIEG], file_sha256(gp), file_sha256(os.path.join(HERE, CONFIG))


def verify_all():
    """SystemExit if anything does not match. Returns the SHA-256 of predictions_m3.json."""
    man = load_manifest()
    for c in list(man["circuits"]) + list(man["spam"]):
        p = os.path.join(HERE, c["qpy_file"])
        if not os.path.isfile(p):
            raise SystemExit(f"hiányzó qpy: {p}; semmit nem küldtem be.")
        if file_sha256(p) != c["qpy_sha256"]:
            raise SystemExit(f"a(z) {c['qpy_file']} SHA-256-ja nem egyezik a manifestben rögzítettel; semmit nem küldtem be.")
    pj, ps = os.path.join(HERE, PRED_JSON), os.path.join(HERE, PRED_SHA)
    if not (os.path.isfile(pj) and os.path.isfile(ps)):
        raise SystemExit(f"nincs rögzített jóslat ({PRED_JSON}/.sha256); semmit nem küldtem be.")
    h = file_sha256(pj)
    want = open(ps).read().split()[0].lower()
    if h != want:
        raise SystemExit(f"a {PRED_JSON} SHA-256-ja ({h}) nem egyezik a rögzítettel ({want}); semmit nem küldtem be.")
    rec = json.load(open(pj, encoding="utf-8"))["hashes"]
    for need in (GEP, CONFIG, MANIFEST, "eval_m3.py", "run_ibm_m3.py", "pkg_m3.py"):
        if need not in rec:
            raise SystemExit(f"a {PRED_JSON} nem rögzíti a(z) {need} hash-ét; semmit nem küldtem be.")
    for name, sha in rec.items():
        p = os.path.join(HERE, name)
        if not os.path.isfile(p) or file_sha256(p) != sha:
            raise SystemExit(f"a(z) {name} SHA-256-ja nem egyezik a {PRED_JSON}-ban rögzítettel; semmit nem küldtem be.")
    pj_all = json.load(open(pj, encoding="utf-8"))
    terv_sha, kieg_sha, gep_sha, cfg_sha = terv_check(pj_all.get("external_hashes") or {})
    hp = os.path.join(HERE, HASHES)
    if not os.path.isfile(hp):
        raise SystemExit(f"hiányzik a {HASHES}; semmit nem küldtem be.")
    for line in open(hp, encoding="utf-8"):
        if line.strip():
            hh, name = line.split(None, 1); name = name.strip().lstrip("*")
            q = os.path.join(HERE, name)
            if not os.path.isfile(q) or file_sha256(q) != hh.lower():
                raise SystemExit(f"a(z) {name} nem egyezik a {HASHES}-sal; semmit nem küldtem be.")
    if man.get("terv_m3_sha256") != terv_sha or man.get("terv_m3_kieg_sha256") != kieg_sha:
        raise SystemExit("a manifestben rögzített terv-hash nem egyezik a terv_m3.md / terv_m3_kieg.md-vel; semmit nem küldtem be.")
    if man.get("terv_m3_gep_sha256") != gep_sha or rec.get(GEP) != gep_sha:
        raise SystemExit("a manifestben / jóslatban rögzített terv_m3_gep.md-hash nem egyezik a fájllal; semmit nem küldtem be.")
    if man.get("m3gep_config_sha256") != cfg_sha:
        raise SystemExit("a manifestben rögzített config-hash nem egyezik a m3gep_config.json-nal; semmit nem küldtem be.")
    if SMOKE or man.get("config", {}).get("smoke") or pj_all.get("trial_package"):
        print("FIGYELEM: smoke/próba csomag - beküldés nem engedélyezett (a --verify / --dry-run megengedett).")
    if list(man["jobs"]) != list(JOBS):
        raise SystemExit(f"a manifest jobjai ({list(man['jobs'])}) nem egyeznek a configéval ({list(JOBS)}); semmit nem küldtem be.")
    names = {c["name"] for c in man["circuits"]} | {c["name"] for c in man["spam"]}
    tot = 0.0
    for j in JOBS:
        pubs = man["jobs"][j]["pubs"]
        if len(pubs) > MAX_PUBS:
            raise SystemExit(f"a(z) {j} job több mint {MAX_PUBS} pubot tartalmaz; semmit nem küldtem be.")
        if len({p["circuit"] for p in pubs}) != len(pubs) or any(p["circuit"] not in names for p in pubs):
            raise SystemExit(f"a(z) {j} job pubjai nem egyediek / nincsenek a manifest áramkörei közt; semmit nem küldtem be.")
        if any(p["shots"] % 16 for p in pubs):
            raise SystemExit(f"a(z) {j} job valamelyik lövésszáma nem 16-tal osztható; semmit nem küldtem be.")
        b = plan_budget(man, j)[1]
        if b > BUDGET_JOB_S:
            raise SystemExit(f"a(z) {j} job becsült elszámolt ideje ({b:.1f} s) meghaladja a {BUDGET_JOB_S:.1f} s-os keretet; semmit nem küldtem be.")
        tot += b
    if tot > QPU_TOTAL_CAP_S:
        raise SystemExit(f"a jobok becsült elszámolt idejének összege ({tot:.1f} s) meghaladja a QPU-keretet ({QPU_TOTAL_CAP_S:.0f} s); semmit nem küldtem be.")
    if MAX_EXEC_S * len(JOBS) > QPU_TOTAL_CAP_S:
        raise SystemExit(f"a jobonkénti max-exec ({MAX_EXEC_S} s) összege ({MAX_EXEC_S * len(JOBS)} s) meghaladja a QPU-keretet ({QPU_TOTAL_CAP_S:.0f} s); semmit nem küldtem be.")
    for k, q in lock_files().items():
        print(f"megjegyzés: a(z) {k} jobhoz zárfájl van: {q}")
    return h


def load_circuits(man, j):
    from qiskit import qpy
    need = {p["circuit"] for p in man["jobs"][j]["pubs"]}
    out = {}
    for c in list(man["circuits"]) + list(man["spam"]):
        if c["name"] in need:
            with open(os.path.join(HERE, c["qpy_file"]), "rb") as f:
                out[c["name"]] = qpy.load(f)[0]
    assert need == set(out), "a job pubjai közt van, amelyik nincs a manifest áramkörei közt"
    return out


def plan_budget(man, j):
    dur = {c["name"]: c["duration_us"] * 1e-6 for c in man["circuits"]}
    model = sum(p["shots"] * (dur.get(p["circuit"], SPAM_DUR_S) + REP_DELAY_S) for p in man["jobs"][j]["pubs"])
    return model, billed_estimate(model)


def dry_run(j, real, account=None, max_exec=None):
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    h = verify_all()
    print("hash-ellenőrzés OK:", h)
    man = load_manifest(); circs = load_circuits(man, j); pubs = man["jobs"][j]["pubs"]
    if real:
        backend = _service(account).backend(BACKEND); label = backend.name + " (VALÓDI target)"
    else:
        from qiskit_ibm_runtime.fake_provider import FakeKingston
        backend = FakeKingston(); label = "FakeKingston (helyi modell)"
    tgt = backend.target; tc = tgt.timing_constraints(); bad = []
    print(f"job {j}; target: {label}; dt={tgt.dt}; granularity={tc.granularity}, min_length={tc.min_length}")
    if len(pubs) > MAX_PUBS:
        bad.append(f"{len(pubs)} pub > {MAX_PUBS}")
    try:
        mx = backend.configuration().max_experiments
        if len(pubs) > mx:
            bad.append(f"{len(pubs)} pub > a backend max_experiments ({mx})")
        print(f"pubok: {len(pubs)} (a backend korlátja {mx})")
    except Exception as e:
        print("max_experiments nem olvasható:", repr(e))
    pm = generate_preset_pass_manager(optimization_level=0, target=tgt)
    n_delay = n_not16 = 0
    for name, qc in circs.items():
        for ci in qc.data:
            nm = ci.operation.name; qs = tuple(qc.find_bit(q).index for q in ci.qubits)
            if nm == "barrier":
                continue
            if nm == "delay":
                d = ci.operation.duration
                n_delay += 1
                if d % 16:
                    n_not16 += 1
                    bad.append(f"{name}: delay {d} dt nem a 16 dt többszöröse")
                if d % tc.granularity: bad.append(f"{name}: delay {d} dt nem igazított")
                if d < tc.min_length: bad.append(f"{name}: delay {d} dt < min_length")
            elif not tgt.instruction_supported(nm, qs):
                bad.append(f"{name}: {nm}{qs} nem támogatott a targeten")
        t = pm.run(qc); a, b = dict(qc.count_ops()), dict(t.count_ops())
        a.pop("barrier", None); b.pop("barrier", None)
        if a != b: bad.append(f"{name}: az opt0 átfordítás megváltoztatta a műveleteket: {a} -> {b}")
    print(f"delay-ek: {n_delay}, ebből nem 16 dt többszöröse: {n_not16}")
    for c in man["circuits"]:
        if c["name"] in circs:
            est = circs[c["name"]].estimate_duration(tgt, unit="dt") * tgt.dt * 1e6
            if abs(est - c["duration_us"]) > 0.5:
                bad.append(f"{c['name']}: a target szerinti időtartam {est:.2f} µs, a manifest {c['duration_us']:.2f} µs")
    for p in pubs:
        if p["shots"] % 16:
            bad.append(f"{p['circuit']}: a lövésszám ({p['shots']}) nem 16-tal osztható")
    model, billed = plan_budget(man, j)
    if billed > BUDGET_JOB_S:
        bad.append(f"a becsült elszámolt idő ({billed:.1f} s) meghaladja a job keretét ({BUDGET_JOB_S:.1f} s)")
    print(f"pubok: {len(pubs)}, összes lövés: {man['jobs'][j]['total_shots']}; modellidő {model:.2f} s, becsült ELSZÁMOLT idő {billed:.2f} s "
          f"(keret {BUDGET_JOB_S:.1f} s) -> {'BELEFÉR' if billed <= BUDGET_JOB_S else 'NEM FÉR BELE'}")
    if max_exec is not None:
        cum, _ = cumulative_max_exec()
        ok_mx = 1 <= max_exec <= MAX_EXEC_S and max_exec >= int(math.ceil(billed)) + 2 and cum + max_exec <= QPU_TOTAL_CAP_S
        print(f"--max-exec {max_exec} s: {'rendben' if ok_mx else 'NEM rendben'} (<= {MAX_EXEC_S} s, >= ceil(becsült)+2 = {int(math.ceil(billed)) + 2} s, összesített {cum:.0f} + {max_exec} <= {QPU_TOTAL_CAP_S:.0f} s)")
        if not ok_mx:
            bad.append("a --max-exec nem megfelelő")
    print("problémák:" if bad else "nincs probléma.")
    for x in bad[:40]:
        print("  -", x)
    print("Semmit nem küldtem be.")
    return not bad


def local_submissions(j):
    return sorted(glob.glob(os.path.join(HERE, "runs", f"submit_{j}_*", "submission.json")))


def lock_files():
    return {k: os.path.join(HERE, "runs", f"submit_{k}.lock") for k in JOBS if os.path.exists(os.path.join(HERE, "runs", f"submit_{k}.lock"))}


def cumulative_max_exec():
    """sum of the max_execution_time_s of every job that already has a local submission record (the record's own value, else the config's max_exec_s)"""
    tot, which = 0.0, []
    for k in JOBS:
        recs = local_submissions(k)
        if recs:
            try:
                b = float(json.load(open(recs[0], encoding="utf-8")).get("max_execution_time_s"))
            except Exception:
                b = float(MAX_EXEC_S)
            tot += b; which.append(k)
    return tot, which


def guard_cumulative(j, mx):
    cum, which = cumulative_max_exec()
    if cum + mx > QPU_TOTAL_CAP_S:
        raise SystemExit(f"összesített QPU-védelem: a már beküldött jobok ({which or 'nincs'}) max-exec összege {cum:.0f} s + a(z) {j} job {mx} s "
                         f"meghaladja a {QPU_TOTAL_CAP_S:.0f} s-os keretet; nem küldök be.")
    return cum, mx


def take_lock(j):
    """exclusive lock runs/submit_{J}.lock created BEFORE the server-side duplicate check; never removed automatically (fail-closed)"""
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
    lp = os.path.join(HERE, "runs", f"submit_{j}.lock")
    try:
        f = open(lp, "x")
    except FileExistsError:
        raise SystemExit(f"zárolás: a {lp} már létezik (egy másik/korábbi beküldés a(z) {j} jobra); nem küldök be. "
                         f"A zár kézi törléséhez naplózott indok kell; automatikusan sosem törlöm.")
    with f:
        f.write(json.dumps(dict(job=j, pid=os.getpid(), time=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))))
    print(f"zár létrehozva: {lp} (automatikusan nem törlődik; kézi törléshez naplózott indok kell)")


def submission_records():
    """{job letter: [(path, record)]} of the local runs/submit_{J}_*/submission.json files"""
    out = {}
    for k in JOBS:
        out[k] = []
        for p in local_submissions(k):
            try:
                out[k].append((p, json.load(open(p, encoding="utf-8"))))
            except Exception:
                out[k].append((p, {}))
    return out


def guard_duplicates(service, j):
    """Stops if there is a local submission record for this job (with or without job_id) or a server-side job with the tag d2d_m3_{J}
    (job_tags filter; fallback: unlimited scan). If the server-side check fails there is no submission."""
    tag = f"{TAG}_{j}"
    loc = local_submissions(j)
    if loc:
        raise SystemExit(f"dupla beküldés elleni védelem: a(z) {j} jobhoz már van helyi beküldési jegyzőkönyv ({loc[0]}); nem küldök be.")
    found = None
    try:
        for jb in service.jobs(limit=50, job_tags=[tag]):
            found = jb.job_id(); break
    except Exception:
        try:
            for jb in service.jobs(limit=None):
                tg = jb.tags; tg = list(tg() if callable(tg) else (tg or []))
                if tag in tg:
                    found = jb.job_id(); break
        except Exception as e:
            raise SystemExit(f"a szerveroldali duplikáció-ellenőrzés nem sikerült ({e!r}); biztonsági okból nem küldök be.")
    if found:
        raise SystemExit(f"dupla beküldés elleni védelem: a szerveren már van {tag} tagű job ({found}); nem küldök be.")
    if not any(local_submissions(k) for k in JOBS):        # first submission of the experiment: no d2d_m3 job may exist on the server at all
        anyj = None
        try:
            for jb in service.jobs(limit=50, job_tags=[TAG]):
                anyj = jb.job_id(); break
        except Exception as e:
            raise SystemExit(f"a szerveroldali {TAG} tag-ellenőrzés nem sikerült ({e!r}); biztonsági okból nem küldök be.")
        if anyj:
            raise SystemExit(f"nincs helyi beküldési jegyzőkönyv, de a szerveren már van {TAG} tagű job ({anyj}); nem küldök be.")


def options_snapshot(s):
    o = s.options
    try:
        return json.loads(json.dumps(o.model_dump() if hasattr(o, "model_dump") else o.__dict__, default=str))
    except Exception:
        return dict(repr=repr(o))


def submit(j, yes=False, account=None, max_exec=None):
    if SMOKE:
        raise SystemExit("smoke/próba konfiguráció: beküldés nem engedélyezett.")
    if max_exec is None or not (1 <= max_exec <= MAX_EXEC_S):
        raise SystemExit(f"--max-exec kötelező és legfeljebb {MAX_EXEC_S} s (kapott: {max_exec}); nem küldök be.")
    h = verify_all()
    tags = job_tags_for(h, j); print(f"rögzített jóslat rendben: {PRED_JSON} SHA-256 {h}; job-tagek: {tags}")
    man = load_manifest(); circs = load_circuits(man, j); model, billed = plan_budget(man, j); pubs = man["jobs"][j]["pubs"]
    if billed > BUDGET_JOB_S:
        raise SystemExit(f"a becsült idő ({billed:.1f} s) meghaladja a job keretét ({BUDGET_JOB_S:.1f} s); nem küldök be.")
    min_mx = int(math.ceil(billed)) + 2
    if max_exec < min_mx:
        raise SystemExit(f"--max-exec {max_exec} s túl kicsi: legalább ceil(becsült elszámolt idő) + 2 = {min_mx} s kell; nem küldök be.")
    mx, mx_src = int(max_exec), "flag"
    cum, this = guard_cumulative(j, mx)
    print(f"összesített QPU-védelem rendben: a már beküldött jobok max-exec összege {cum:.0f} s + {this} s <= {QPU_TOTAL_CAP_S:.0f} s")
    if not yes:
        ans = input(f"A(z) {j} job beküldése QPU-időt fogyaszt (fiók: {account}). Ha biztosan be akarod küldeni, írd be: igen > ")
        if ans.strip().lower() != "igen":
            print("Megszakítva: semmit nem küldtem be."); return
    from qiskit_ibm_runtime import SamplerV2
    svc = _service(account)
    backend = svc.backend(BACKEND)
    print(f"job {j}; gép: {backend.name}; pubok: {len(pubs)}; lövés: {man['jobs'][j]['total_shots']}; becsült ELSZÁMOLT idő {billed:.1f} s (keret {BUDGET_JOB_S:.1f} s); max_execution_time {mx} s ({mx_src})")
    opts = dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False)
    sampler = SamplerV2(mode=backend)                      # all option settings BEFORE the lock: a configuration error must not leave a lock behind
    sampler.options.max_execution_time = mx
    sampler.options.dynamical_decoupling.enable = False
    sampler.options.twirling.enable_gates = False
    sampler.options.twirling.enable_measure = False
    sampler.options.environment.job_tags = tags
    snap = options_snapshot(sampler)
    print("a ténylegesen beállított options:", json.dumps(snap, default=str)[:800])
    take_lock(j)
    lock_path = os.path.join(HERE, "runs", f"submit_{j}.lock")
    try:                                                   # a zar csak a beküldés-elotti jegyzokonyv megirasaig torolheto (semmi nem ment be)
        guard_duplicates(svc, j)
    except BaseException:
        os.remove(lock_path)
        print(f"a(z) {j} job zárfájlját eltávolítottam: a hiba a beküldés-előtti jegyzőkönyv előtt történt, semmi nem ment be.")
        raise
    run_dir = os.path.join(HERE, "runs", f"submit_{j}_" + time.strftime("%Y%m%d_%H%M%S")); os.makedirs(run_dir, exist_ok=True)
    sub = os.path.join(run_dir, "submission.json")
    rec = dict(job=j, account_name=account or None, max_execution_time_s=mx, max_execution_time_source=mx_src, job_id=None, status="beküldés előtt írva", backend=backend.name, job_tags=tags, predictions_sha256=h, hashes_m3_sha256=file_sha256(os.path.join(HERE, HASHES)),
               manifest_sha256=file_sha256(os.path.join(HERE, MANIFEST)), terv_m3_gep_sha256=file_sha256(os.path.join(HERE, GEP)),
               m3gep_config_sha256=file_sha256(os.path.join(HERE, CONFIG)),
               runtime_options=opts, options_actual=snap, n_pubs=len(pubs), total_shots=man["jobs"][j]["total_shots"], billed_estimate_s=billed,
               cumulative_max_exec_before_s=cum)
    try:
        rec["calibration_at_submit"] = backend.properties().to_dict()
    except Exception as e:
        rec["calibration_error"] = repr(e)
    with open(sub, "w") as f_:
        json.dump(rec, f_, indent=1, default=str)           # BEFORE sampler.run
    job = sampler.run([(circs[p["circuit"]], None, int(p["shots"])) for p in pubs])
    rec.update(job_id=job.job_id(), status="beküldve", submitted_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    with open(sub, "w") as f_:
        json.dump(rec, f_, indent=1, default=str)
    print("JOB:", job.job_id(), "| beküldési jegyzőkönyv:", run_dir)


def fetch(job_id, account=None, partial_reason=None):
    recs = submission_records()
    missing = [k for k in JOBS if not any(r.get("job_id") for _, r in recs[k])]
    if missing and not (partial_reason and partial_reason.strip()):
        raise SystemExit(f"a lekérés előfeltétele, hogy MINDEN jobhoz legyen helyi beküldési jegyzőkönyv job_id-vel; hiányzik: {missing}. "
                         f"Kivétel csak --allow-partial-fetch INDOK (nem üres) megadásával.")
    svc = _service(account); man = load_manifest()
    h = file_sha256(os.path.join(HERE, PRED_JSON))
    job = svc.job(job_id)
    problems = []
    try:
        tg = job.tags; tg = list(tg() if callable(tg) else tg)
    except Exception as e:
        tg = repr(e)
    js = [x for x in JOBS if isinstance(tg, list) and f"{TAG}_{x}" in tg]
    j = js[0] if len(js) == 1 else None
    if j is None:
        problems.append(f"a job tagjeiből ({tg}) nem állapítható meg a job jele ({'/'.join(JOBS)})")
    if j is None:
        raise SystemExit(f"a job tagjeiből ({tg}) nem állapítható meg pontosan egy {TAG}_J jel; nem töltök le.")
    if not any(r.get("job_id") == job_id for _, r in recs[j]):
        raise SystemExit(f"a(z) {j} job helyi beküldési jegyzőkönyvében nincs ez a job_id ({job_id}); nem töltök le.")
    d = os.path.join(HERE, "runs", f"fetch_{j or 'X'}_{job_id}"); os.makedirs(d, exist_ok=True)
    if partial_reason and partial_reason.strip():          # azonnal naplozva, a lekeres elott
        with open(os.path.join(d, "partial_fetch_reason.json"), "w", encoding="utf-8") as f_:
            json.dump(dict(job_id=job_id, job=j, partial_fetch_reason=partial_reason.strip(), utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())), f_, ensure_ascii=False)
    try:
        res = job.result()
    except Exception as e:                                 # sikertelen/torolt job: nem teljes job, de a kiertekeles ne alljon le
        try:
            st = str(job.status())
        except Exception as e2:
            st = repr(e2)
        problems.append(f"job.result() failed: {e!r} (status {st})")
        with open(os.path.join(d, COUNTS), "w") as f_:
            json.dump(dict(job_id=job_id, job=j, job_tags=tg, backend=None, problems=problems, pubs=[], status=st), f_)
        meta = dict(job_id=job_id, job=j, status=st, result_error=repr(e))
        try:
            meta["metrics"] = job.metrics()
        except Exception as e3:
            meta["metrics_error"] = repr(e3)
        with open(os.path.join(d, "job_meta.json"), "w") as f_:
            json.dump(meta, f_, indent=1, default=str)
        print(f"A(z) {job_id} ({j}) job eredménye nem érhető el: {e!r}; a counts fájl üres pubokkal és a hibával készült (nem teljes job):", d)
        return
    raw = []
    for i, r in enumerate(res):
        data = r.data
        reg = getattr(data, "c", None)
        if reg is None:
            reg = getattr(data, "meas", None)
        if reg is None:
            reg = next(iter(data.values()))
        raw.append({k: int(v) for k, v in reg.get_counts().items()})
    with open(os.path.join(d, "raw_counts.json"), "w") as f_:
        json.dump(dict(job_id=job_id, raw_counts_by_index=raw), f_)     # immediately, before mapping
    pubs = []
    if j is not None:
        exp = man["jobs"][j]["pubs"]
        if len(raw) != len(exp):
            problems.append(f"{len(raw)} pub érkezett a manifest {len(exp)} pubja helyett")
        for i, p in enumerate(exp):
            if i >= len(raw):
                break
            n = sum(raw[i].values())
            if n != int(p["shots"]):
                problems.append(f"{i}. pub ({p['circuit']}): {n} lövés a {p['shots']} helyett")
            pubs.append(dict(circuit=p["circuit"], shots=p["shots"], role=p.get("role", "arm"), counts=raw[i]))
        if not isinstance(tg, list) or sorted(tg) != sorted(job_tags_for(h, j)):
            problems.append(f"a job tagjei ({tg}) nem egyeznek a mostani {PRED_JSON}-ból várttal ({job_tags_for(h, j)})")
    try:
        bn = job.backend().name
    except Exception as e:
        bn = repr(e)
    if bn != BACKEND:
        problems.append(f"a backend {bn}, nem {BACKEND}")
    with open(os.path.join(d, COUNTS), "w") as f_:
        json.dump(dict(job_id=job_id, job=j, job_tags=tg, backend=bn, problems=problems, pubs=pubs), f_)
    meta = dict(job_id=job_id, job=j, creation_date=str(getattr(job, "creation_date", None)))
    if partial_reason and partial_reason.strip():
        meta["partial_fetch_reason"] = partial_reason.strip()
    try:
        meta["metrics"] = job.metrics()
        meta["quantum_seconds"] = (meta["metrics"].get("usage") or {}).get("quantum_seconds")
    except Exception as e:
        meta["metrics_error"] = repr(e)
    try:
        u = job.usage
        meta["usage_s"] = u() if callable(u) else u
    except Exception as e:
        meta["usage_error"] = repr(e)
    try:
        meta["calibration_at_job_time"] = svc.backend(BACKEND).properties(datetime=job.creation_date).to_dict()
    except Exception as e:
        try:
            meta["calibration_at_job_time"] = dict(note="a job idejére nem sikerült, a jelenlegi kalibráció: " + repr(e),
                                                   properties=svc.backend(BACKEND).properties().to_dict())
        except Exception as e2:
            meta["calibration_error"] = repr(e2)
    with open(os.path.join(d, "job_meta.json"), "w") as f_:
        json.dump(meta, f_, indent=1, default=str)
    print("job:", j, "| problémák:", problems or "nincs")
    print("mentve:", os.path.join(d, COUNTS), f"\nkiértékelés: python eval_m3.py --counts {j or 'J'}=" + os.path.join(d, COUNTS))
    if problems:
        raise SystemExit("a lekérés problémát talált (lásd fent); az eval_m3.py az ilyen jobot nem tekinti teljesnek.")


def show_usage(account=None):
    """csak olvas: a fiok keretet (service.usage()) es a szerveren levo d2d_m3 tagu jobokat irja ki; semmit nem kuld be"""
    svc = _service(account)
    try:
        print("fiók-keret (service.usage()):", json.dumps(svc.usage(), default=str))
    except Exception as e:
        print("a keret nem olvasható:", repr(e))
    try:
        jobs = list(svc.jobs(limit=50, job_tags=[TAG]))
        print(f"{TAG} tagű jobok a szerveren: {len(jobs)}")
        for jb in jobs:
            tg = jb.tags; tg = list(tg() if callable(tg) else (tg or []))
            print("  ", jb.job_id(), [t for t in tg if t.startswith(TAG)], str(jb.status()))
    except Exception as e:
        print("a tagellenőrzés nem sikerült:", repr(e))


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--dry-run", choices=JOBS); g.add_argument("--submit", choices=JOBS)
    g.add_argument("--fetch", metavar="JOB_ID"); g.add_argument("--verify", action="store_true")
    g.add_argument("--usage", action="store_true", help="a fiok keretenek es a szerveren levo d2d_m3 tagu jobok kiirasa (csak olvas)")
    ap.add_argument("--real-backend", action="store_true"); ap.add_argument("--yes", action="store_true")
    ap.add_argument("--max-exec", type=int, default=None, metavar="SECONDS", help="sampler max_execution_time; REQUIRED for --submit; <= max_exec_s of the config (30) and >= ceil(billed)+2")
    ap.add_argument("--allow-partial-fetch", default=None, metavar="REASON", help="fetch although not every job has a submission record; REASON is recorded in job_meta.json")
    ap.add_argument("--account", default=None, metavar="NAME", help="saved-account name for QiskitRuntimeService(name=NAME); name only")
    a = ap.parse_args()
    if a.real_backend and not a.dry_run:
        ap.error("--real-backend csak a --dry-run mellett érvényes")
    if a.submit and a.max_exec is None:
        ap.error("--submit csak kötelező --max-exec megadásával (<= %d s)" % MAX_EXEC_S)
    if a.max_exec is not None and not (a.submit or a.dry_run):
        ap.error("--max-exec csak a --submit / --dry-run mellett érvényes")
    if a.yes and not a.submit:
        ap.error("--yes csak a --submit mellett érvényes")
    if a.account and not (a.submit or a.fetch or a.dry_run or a.usage):
        ap.error("--account csak a --submit / --fetch / --dry-run / --usage mellett érvényes")
    if a.allow_partial_fetch is not None and not a.fetch:
        ap.error("--allow-partial-fetch csak a --fetch mellett érvényes")
    if a.allow_partial_fetch is not None and not a.allow_partial_fetch.strip():
        ap.error("--allow-partial-fetch INDOK nem lehet üres")
    if (a.submit or a.fetch or a.usage or (a.dry_run and a.real_backend)) and a.account != REQUIRED_ACCOUNT:
        ap.error(f"--submit / --fetch / --usage / --dry-run --real-backend csak --account {REQUIRED_ACCOUNT} megadásával")
    if a.usage:
        show_usage(a.account); return
    if a.verify:
        print("hash-ellenőrzés OK:", verify_all()); return
    if a.submit:
        submit(a.submit, a.yes, a.account, a.max_exec); return
    if a.fetch:
        fetch(a.fetch, a.account, a.allow_partial_fetch); return
    ok = dry_run(a.dry_run, a.real_backend, a.account, a.max_exec); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
