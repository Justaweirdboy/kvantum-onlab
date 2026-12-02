"""run_ibm_tm3b.py: the tm3b experiment as J=3 separate jobs (config: tm3b_config.json) on ibm_kingston (L6, 12 binary qubits, km / pen / km_shallow arms).
Derived from csomag_tm2b/run_ibm_tm2b.py.
  - per-job fail-closed duplicate guard: local runs/submit_{J}_*/submission.json AND the server-side tag d2d_tm3b_{J}
    (service.jobs(job_tags=...), fallback: unlimited scan); if the server-side check fails there is no submission;
  - cumulative QPU guard: refuses if (tm3's actual charged seconds from its fetched job_meta.json files, else billed estimates of its submitted jobs) + (tm3b billed estimates of
    already submitted jobs) + this job's estimate > qpu_total_cap_s; the breakdown is printed; unreadable tm3 records -> refusal;
  - submission.json is written BEFORE sampler.run, job_id is added afterwards;
  - tags: d2d_tm3b, d2d_tm3b_{J}, psha_a_<first 32 hex of predictions_tm3b.json sha256>, psha_b_<last 32 hex>;
  - twirling (gates and measure) and dynamical decoupling off (logged);
  - --fetch JOB_ID: the job letter comes from the job's own tags; checks pub count, per-pub shot sums, tags, backend; writes runs/fetch_{J}_{job}/counts_tm3b.json
    (input of eval_tm3b.py --counts J=PATH), raw_counts.json, job_meta.json (incl. calibration_at_job_time, usage).
QiskitRuntimeService is imported ONLY inside the submit / fetch / --real-backend code paths. This file never reads credential files itself.

Usage:
    python run_ibm_tm3b.py --verify                      # check every hash; submits nothing
    python run_ibm_tm3b.py --dry-run J [--real-backend] [--account NAME]   # verify_all + FakeKingston target validation + estimated QPU time
    python run_ibm_tm3b.py --submit J [--yes] [--account NAME] [--max-exec S]    # verify_all, guards, confirmation ('igen'), then 1 job
    python run_ibm_tm3b.py --fetch JOB_ID [--account NAME]
"""

import argparse, glob, hashlib, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
BILL_SLOPE, BILL_FIXED, BILL_PROP = 1.047, 3.95, 1.290
CONFIG = "tm3b_config.json"
PRED_JSON = "predictions_tm3b.json"; PRED_SHA = "predictions_tm3b.sha256"
TERV = "terv_tm3b.md"; TERV_SHA = "terv_tm3b.sha256"
CFG_LINE_PREFIX = "tm3b_config.json SHA-256: "
MANIFEST = "circuits_manifest_tm3b.json"
COUNTS = "counts_tm3b.json"
HASHES = "hashes_tm3b.sha256"


def file_sha256(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load_config():
    with open(os.path.join(HERE, CONFIG), encoding="utf-8") as f:
        return json.load(f)


CFG = load_config()
REQUIRED_ACCOUNT = CFG["required_account"]      # the only saved-account name allowed for submit / fetch / usage / real-backend dry-run
BACKEND = CFG["backend"]; TAG = CFG["tag"]; JOBS = tuple(CFG["jobs"])
REP_DELAY_S = float(CFG["rep_delay_s"]); SPAM_DUR_S = float(CFG["spam_dur_s"])
BUDGET_JOB_S = float(CFG["budget_job_s"]); QPU_TOTAL_CAP_S = float(CFG["qpu_total_cap_s"]); MAX_PUBS = int(CFG["max_pubs"])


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


def terv_check():
    """terv_tm3b.md matches terv_tm3b.sha256 AND the config's SHA-256 equals the hex after 'tm3b_config.json SHA-256: ' in the terv. Returns (terv sha, config sha)."""
    want = open(os.path.join(HERE, TERV_SHA)).read().split()[0].lower()
    got = file_sha256(os.path.join(HERE, TERV))
    if got != want:
        raise SystemExit(f"a {TERV_SHA} nem egyezik a {TERV}-vel; semmit nem küldtem be.")
    cs = file_sha256(os.path.join(HERE, CONFIG))
    line = next((ln for ln in open(os.path.join(HERE, TERV), encoding="utf-8") if ln.startswith(CFG_LINE_PREFIX)), None)
    if line is None:
        raise SystemExit(f"a {TERV}-ben nincs '{CFG_LINE_PREFIX}' sor; semmit nem küldtem be.")
    rest = line[len(CFG_LINE_PREFIX):].strip().strip("`*").split()
    if not rest or rest[0].strip("`*").lower() != cs:
        raise SystemExit(f"a {CONFIG} SHA-256-ja ({cs}) nem egyezik a {TERV}-ben rögzítettel; semmit nem küldtem be.")
    return got, cs


def verify_all():
    """SystemExit if anything does not match. Returns the SHA-256 of predictions_tm3b.json."""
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
    for need in (TERV, CONFIG, MANIFEST, "eval_tm3b.py", "run_ibm_tm3b.py", "pkg_tm3b.py", "terv_tm3b_kieg.md", "terv_tm3b_kieg.sha256"):
        if need not in rec:
            raise SystemExit(f"a {PRED_JSON} nem rögzíti a(z) {need} hash-ét; semmit nem küldtem be.")
    for name, sha in rec.items():
        p = os.path.join(HERE, name)
        if not os.path.isfile(p) or file_sha256(p) != sha:
            raise SystemExit(f"a(z) {name} SHA-256-ja nem egyezik a {PRED_JSON}-ban rögzítettel; semmit nem küldtem be.")
    terv_sha, cfg_sha = terv_check()
    hp = os.path.join(HERE, HASHES)
    if not os.path.isfile(hp):
        raise SystemExit(f"hiányzik a {HASHES}; semmit nem küldtem be.")
    for line in open(hp, encoding="utf-8"):
        if line.strip():
            hh, name = line.split(None, 1); name = name.strip().lstrip("*")
            q = os.path.join(HERE, name)
            if not os.path.isfile(q) or file_sha256(q) != hh.lower():
                raise SystemExit(f"a(z) {name} nem egyezik a {HASHES}-sal; semmit nem küldtem be.")
    if man.get("terv_tm3b_sha256") != terv_sha:
        raise SystemExit("a manifestben rögzített terv-hash nem egyezik a terv_tm3b.md-vel; semmit nem küldtem be.")
    if man.get("tm3b_config_sha256") != cfg_sha:
        raise SystemExit("a manifestben rögzített config-hash nem egyezik a tm3b_config.json-nal; semmit nem küldtem be.")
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
            raise SystemExit(f"a(z) {j} job becsült elszámolt ideje ({b:.1f} s) meghaladja a {BUDGET_JOB_S:.0f} s-os keretet; semmit nem küldtem be.")
        tot += b
    if tot > QPU_TOTAL_CAP_S:
        raise SystemExit(f"a jobok becsült elszámolt idejének összege ({tot:.1f} s) meghaladja a QPU-keretet ({QPU_TOTAL_CAP_S:.0f} s); semmit nem küldtem be.")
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


def dry_run(j, real, account=None):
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
        bad.append(f"a becsült elszámolt idő ({billed:.1f} s) meghaladja a job keretét ({BUDGET_JOB_S:.0f} s)")
    print(f"pubok: {len(pubs)}, összes lövés: {man['jobs'][j]['total_shots']}; modellidő {model:.2f} s, becsült ELSZÁMOLT idő {billed:.2f} s "
          f"(keret {BUDGET_JOB_S:.0f} s) -> {'BELEFÉR' if billed <= BUDGET_JOB_S else 'NEM FÉR BELE'}")
    print("problémák:" if bad else "nincs probléma.")
    for x in bad[:40]:
        print("  -", x)
    print("Semmit nem küldtem be.")
    return not bad


def local_submissions(j):
    return sorted(glob.glob(os.path.join(HERE, "runs", f"submit_{j}_*", "submission.json")))


def _usage_seconds(meta):
    """charged QPU seconds of one fetched job_meta.json: metrics.usage.qpu_charge_time_seconds, else metrics.usage.quantum_seconds, else quantum_seconds, else usage_s"""
    u = ((meta.get("metrics") or {}).get("usage") or {}) if isinstance(meta.get("metrics"), dict) else {}
    for v in (u.get("qpu_charge_time_seconds"), u.get("quantum_seconds"), meta.get("quantum_seconds"), meta.get("usage_s")):
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            return float(v)
    return None


def tm3_used():
    """QPU seconds already used by tm3: actual charged seconds from the fetched job_meta.json files (qpu_already_used_glob); a tm3 job with a
    submission record but no fetched usage counts with its billed_estimate_s. Refuses if the tm3 submission records cannot be read."""
    runs = os.path.abspath(os.path.join(HERE, "..", "csomag_tm3", "runs"))
    if not os.path.isdir(runs):
        raise SystemExit(f"a tm3 beküldési jegyzőkönyvek nem olvashatók ({runs} hiányzik); nem küldök be.")
    recs = []
    for p in sorted(glob.glob(os.path.join(runs, "submit_*", "submission.json"))):
        try:
            recs.append((p, json.load(open(p, encoding="utf-8"))))
        except Exception as e:
            raise SystemExit(f"a tm3 beküldési jegyzőkönyv nem olvasható ({p}: {e!r}); nem küldök be.")
    if not recs:
        raise SystemExit("nincs egyetlen tm3 beküldési jegyzőkönyv sem (csomag_tm3/runs/submit_*/submission.json); a tm3 felhasznált ideje nem állapítható meg; nem küldök be.")
    metas = {}
    for p in sorted(glob.glob(os.path.abspath(os.path.join(HERE, CFG["qpu_already_used_glob"])))):
        try:
            m = json.load(open(p, encoding="utf-8"))
        except Exception as e:
            raise SystemExit(f"a tm3 job_meta nem olvasható ({p}: {e!r}); nem küldök be.")
        u = _usage_seconds(m)
        if u is not None and m.get("job_id"):
            metas[m["job_id"]] = (u, p)
    items, tot, used_ids = [], 0.0, set()
    for p, r in recs:
        jid = r.get("job_id")
        if jid and jid in metas:
            u = metas[jid][0]; used_ids.add(jid)
            items.append(dict(job=r.get("job"), job_id=jid, seconds=u, source="tényleges (job_meta)"))
        else:
            u = float(r.get("billed_estimate_s") or 0.0)
            items.append(dict(job=r.get("job"), job_id=jid, seconds=u, source="becsült (nincs lekért használat)"))
        tot += u
    for jid, (u, p) in metas.items():
        if jid not in used_ids:
            items.append(dict(job=None, job_id=jid, seconds=u, source=f"tényleges, jegyzőkönyv nélkül ({os.path.basename(os.path.dirname(p))})"))
            tot += u
    return tot, items


def cumulative_billed(man):
    """own tm3b jobs that already have a local submission record: the record's billed estimate (else the manifest's)"""
    tot, which = 0.0, []
    for k in JOBS:
        recs = local_submissions(k)
        if recs:
            try:
                b = float(json.load(open(recs[0], encoding="utf-8")).get("billed_estimate_s"))
            except Exception:
                b = plan_budget(man, k)[1]
            tot += b; which.append(k)
    return tot, which


def guard_cumulative(man, j):
    """tm3 actual/estimated QPU seconds + tm3b billed estimates of already submitted jobs + this job <= qpu_total_cap_s; prints the breakdown"""
    used3, items = tm3_used()
    own, which = cumulative_billed(man)
    this = plan_budget(man, j)[1]
    for it in items:
        print(f"  tm3 {it['job']} {it['job_id']}: {it['seconds']:.2f} s ({it['source']})")
    print(f"  tm3 összesen {used3:.2f} s; tm3b már beküldött ({which or 'nincs'}) {own:.2f} s; a(z) {j} job {this:.2f} s; keret {QPU_TOTAL_CAP_S:.0f} s")
    if used3 + own + this > QPU_TOTAL_CAP_S:
        raise SystemExit(f"összesített QPU-védelem: {used3 + own + this:.1f} s (tm3 {used3:.1f} + tm3b előző {own:.1f} + {j} {this:.1f}) meghaladja a {QPU_TOTAL_CAP_S:.0f} s-os keretet; nem küldök be.")
    return used3 + own, this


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
    """Stops if there is a local submission record for this job (with or without job_id) or a server-side job with the tag d2d_tm3b_{J}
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


def options_snapshot(s):
    o = s.options
    try:
        return json.loads(json.dumps(o.model_dump() if hasattr(o, "model_dump") else o.__dict__, default=str))
    except Exception:
        return dict(repr=repr(o))


def submit(j, yes=False, account=None, max_exec=None):
    h = verify_all()
    tags = job_tags_for(h, j); print(f"rögzített jóslat rendben: {PRED_JSON} SHA-256 {h}; job-tagek: {tags}")
    man = load_manifest(); circs = load_circuits(man, j); model, billed = plan_budget(man, j); pubs = man["jobs"][j]["pubs"]
    if billed > BUDGET_JOB_S:
        raise SystemExit(f"a becsült idő ({billed:.1f} s) meghaladja a job keretét ({BUDGET_JOB_S:.0f} s); nem küldök be.")
    cum, this = guard_cumulative(man, j)
    print(f"összesített QPU-védelem rendben: eddig beküldve {cum:.1f} s + {this:.1f} s <= {QPU_TOTAL_CAP_S:.0f} s")
    default_mx = int(math.ceil(2.0 * billed + 10))
    min_mx = int(math.ceil(billed)) + 2
    if max_exec is not None and max_exec < min_mx:
        raise SystemExit(f"--max-exec {max_exec} s túl kicsi: legalább ceil(becsült elszámolt idő) + 2 = {min_mx} s kell; nem küldök be.")
    mx = int(max_exec) if max_exec is not None else max(default_mx, min_mx)
    mx_src = "flag" if max_exec is not None else "default"
    room = QPU_TOTAL_CAP_S - cum                           # terv_tm3_kieg.md 8.: a max_execution_time a maradek kereten belul
    if mx > room:
        if max_exec is None and min_mx <= int(math.floor(room)):
            mx, mx_src = int(math.floor(room)), "default, a maradék kerethez vágva"
        else:
            raise SystemExit(f"max_execution_time {mx} s > a maradék keret {room:.1f} s (300 − tm3 tényleges − tm3b előző); nem küldök be.")
    if not yes:
        ans = input(f"A(z) {j} job beküldése QPU-időt fogyaszt (fiók: {account}). Ha biztosan be akarod küldeni, írd be: igen > ")
        if ans.strip().lower() != "igen":
            print("Megszakítva: semmit nem küldtem be."); return
    from qiskit_ibm_runtime import SamplerV2
    svc = _service(account)
    take_lock(j)
    lock_path = os.path.join(HERE, "runs", f"submit_{j}.lock")
    try:                                                   # a zar csak a beküldés-elotti jegyzokonyv megirasaig torolheto (semmi nem ment be)
        guard_duplicates(svc, j)
        backend = svc.backend(BACKEND)
    except BaseException:
        os.remove(lock_path)
        print(f"a(z) {j} job zárfájlját eltávolítottam: a hiba a beküldés-előtti jegyzőkönyv előtt történt, semmi nem ment be.")
        raise
    print(f"job {j}; gép: {backend.name}; pubok: {len(pubs)}; lövés: {man['jobs'][j]['total_shots']}; becsült ELSZÁMOLT idő {billed:.1f} s (keret {BUDGET_JOB_S:.0f} s); max_execution_time {mx} s ({mx_src})")
    opts = dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False)
    sampler = SamplerV2(mode=backend)
    sampler.options.max_execution_time = mx
    sampler.options.dynamical_decoupling.enable = False
    sampler.options.twirling.enable_gates = False
    sampler.options.twirling.enable_measure = False
    sampler.options.environment.job_tags = tags
    snap = options_snapshot(sampler)
    print("a ténylegesen beállított options:", json.dumps(snap, default=str)[:800])
    run_dir = os.path.join(HERE, "runs", f"submit_{j}_" + time.strftime("%Y%m%d_%H%M%S")); os.makedirs(run_dir, exist_ok=True)
    sub = os.path.join(run_dir, "submission.json")
    rec = dict(job=j, account_name=account or None, max_execution_time_s=mx, max_execution_time_source=mx_src, job_id=None, status="beküldés előtt írva", backend=backend.name, job_tags=tags, predictions_sha256=h,
               manifest_sha256=file_sha256(os.path.join(HERE, MANIFEST)), terv_tm3b_sha256=file_sha256(os.path.join(HERE, TERV)),
               tm3b_config_sha256=file_sha256(os.path.join(HERE, CONFIG)),
               runtime_options=opts, options_actual=snap, n_pubs=len(pubs), total_shots=man["jobs"][j]["total_shots"], billed_estimate_s=billed,
               cumulative_billed_before_s=cum)
    try:
        rec["calibration_at_submit"] = backend.properties().to_dict()
    except Exception as e:
        rec["calibration_error"] = repr(e)
    json.dump(rec, open(sub, "w"), indent=1, default=str)           # BEFORE sampler.run
    job = sampler.run([(circs[p["circuit"]], None, int(p["shots"])) for p in pubs])
    rec.update(job_id=job.job_id(), status="beküldve", submitted_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    json.dump(rec, open(sub, "w"), indent=1, default=str)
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
        json.dump(dict(job_id=job_id, job=j, partial_fetch_reason=partial_reason.strip(), utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
                  open(os.path.join(d, "partial_fetch_reason.json"), "w", encoding="utf-8"), ensure_ascii=False)
    try:
        res = job.result()
    except Exception as e:                                 # sikertelen/torolt job: nem teljes job, de a kiertekeles ne alljon le
        try:
            st = str(job.status())
        except Exception as e2:
            st = repr(e2)
        problems.append(f"job.result() failed: {e!r} (status {st})")
        json.dump(dict(job_id=job_id, job=j, job_tags=tg, backend=None, problems=problems, pubs=[], status=st),
                  open(os.path.join(d, COUNTS), "w"))
        meta = dict(job_id=job_id, job=j, status=st, result_error=repr(e))
        try:
            meta["metrics"] = job.metrics()
        except Exception as e3:
            meta["metrics_error"] = repr(e3)
        json.dump(meta, open(os.path.join(d, "job_meta.json"), "w"), indent=1, default=str)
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
    json.dump(dict(job_id=job_id, raw_counts_by_index=raw), open(os.path.join(d, "raw_counts.json"), "w"))     # immediately, before mapping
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
    json.dump(dict(job_id=job_id, job=j, job_tags=tg, backend=bn, problems=problems, pubs=pubs), open(os.path.join(d, COUNTS), "w"))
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
    json.dump(meta, open(os.path.join(d, "job_meta.json"), "w"), indent=1, default=str)
    print("job:", j, "| problémák:", problems or "nincs")
    print("mentve:", os.path.join(d, COUNTS), f"\nkiértékelés: python eval_tm3b.py --counts {j or 'J'}=" + os.path.join(d, COUNTS))
    if problems:
        raise SystemExit("a lekérés problémát talált (lásd fent); az eval_tm3b.py az ilyen jobot nem tekinti teljesnek.")


def show_usage(account=None):
    """csak olvas: a fiok keretet (service.usage()) es a szerveren levo d2d_tm3b tagu jobokat irja ki; semmit nem kuld be"""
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
    g.add_argument("--usage", action="store_true", help="a fiok keretenek es a szerveren levo d2d_tm3b tagu jobok kiirasa (csak olvas)")
    ap.add_argument("--real-backend", action="store_true"); ap.add_argument("--yes", action="store_true")
    ap.add_argument("--max-exec", type=int, default=None, metavar="SECONDS", help="sampler max_execution_time (default ceil(2*billed+10)); must be >= ceil(billed)+2")
    ap.add_argument("--allow-partial-fetch", default=None, metavar="REASON", help="fetch although not every job has a submission record; REASON is recorded in job_meta.json")
    ap.add_argument("--account", default=None, metavar="NAME", help="saved-account name for QiskitRuntimeService(name=NAME); name only")
    a = ap.parse_args()
    if a.real_backend and not a.dry_run:
        ap.error("--real-backend csak a --dry-run mellett érvényes")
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
    ok = dry_run(a.dry_run, a.real_backend, a.account); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
