"""run_ibm_tm2b.py: the tm2b experiment as TWO separate jobs (A, B) on ibm_kingston (8 binary qubits, T(2,3) vs L(4), KM vs penalty arms).
Derived from csomag_tm1/run_ibm_tm1.py.
  - per-job fail-closed duplicate guard: local runs/submit_{J}_*/submission.json AND the server-side tag d2d_tm2b_{J}
    (service.jobs(job_tags=...), fallback: unlimited scan); if the server-side check fails there is no submission;
  - submission.json is written BEFORE sampler.run, job_id is added afterwards;
  - tags: d2d_tm2b, d2d_tm2b_{J}, psha_a_<first 32 hex of predictions_tm2b.json sha256>, psha_b_<last 32 hex>;
  - twirling (gates and measure) and dynamical decoupling off;
  - --fetch JOB_ID: the job letter comes from the job's own tags; checks pub count, per-pub shot sums, tags, backend; writes runs/fetch_{J}_{job}/counts_tm2b.json
    (input of eval_tm2b.py --a/--b), raw_counts.json, job_meta.json.
QiskitRuntimeService is imported ONLY inside the submit / fetch / --real-backend code paths.

Usage:
    python run_ibm_tm2b.py --verify                 # check every hash; submits nothing
    python run_ibm_tm2b.py --dry-run A|B            # verify_all + FakeKingston target validation + estimated QPU time; no account needed
    python run_ibm_tm2b.py --submit A|B             # verify_all, duplicate guard, confirmation ('igen'), then 1 job
    python run_ibm_tm2b.py --fetch JOB_ID
"""

import argparse, glob, hashlib, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
BACKEND = "ibm_kingston"; REP_DELAY_S = 250e-6; SPAM_DUR_S = 3.0e-6
BILL_SLOPE, BILL_FIXED, BILL_PROP = 1.047, 3.95, 1.290
BUDGET_JOB_S = 22.0
MAX_PUBS = 300
PRED_JSON = "predictions_tm2b.json"; PRED_SHA = "predictions_tm2b.sha256"
TAG = "d2d_tm2b"
TERV = "terv_tm2b.md"
MANIFEST = "circuits_manifest_tm2b.json"
COUNTS = "counts_tm2b.json"
HASHES = "hashes_tm2b.sha256"
JOBS = ("A", "B")


def file_sha256(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def billed_estimate(m):
    return max(BILL_SLOPE * m + BILL_FIXED, BILL_PROP * m)


def job_tags_for(h, j):
    return [TAG, f"{TAG}_{j}", "psha_a_" + h[:32], "psha_b_" + h[32:]]


def _service(account=None):
    """the ONLY place that imports/constructs QiskitRuntimeService (lazy). account = saved-account NAME only (never a credential)."""
    from qiskit_ibm_runtime import QiskitRuntimeService
    return QiskitRuntimeService(name=account) if account else QiskitRuntimeService()


def load_manifest():
    return json.load(open(os.path.join(HERE, MANIFEST), encoding="utf-8"))


def verify_all():
    """SystemExit if anything does not match. Returns the SHA-256 of predictions_tm2b.json."""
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
    for need in (TERV, MANIFEST, "eval_tm2b.py", "run_ibm_tm2b.py", "pkg_tm2b.py"):
        if need not in rec:
            raise SystemExit(f"a {PRED_JSON} nem rögzíti a(z) {need} hash-ét; semmit nem küldtem be.")
    for name, sha in rec.items():
        p = os.path.join(HERE, name)
        if not os.path.isfile(p) or file_sha256(p) != sha:
            raise SystemExit(f"a(z) {name} SHA-256-ja nem egyezik a {PRED_JSON}-ban rögzítettel; semmit nem küldtem be.")
    if open(os.path.join(HERE, "terv_tm2b.sha256")).read().split()[0].lower() != file_sha256(os.path.join(HERE, TERV)):
        raise SystemExit("a terv_tm2b.sha256 nem egyezik a terv_tm2b.md-vel; semmit nem küldtem be.")
    hp = os.path.join(HERE, HASHES)
    if not os.path.isfile(hp):
        raise SystemExit(f"hiányzik a {HASHES}; semmit nem küldtem be.")
    for line in open(hp, encoding="utf-8"):
        if line.strip():
            hh, name = line.split(None, 1); name = name.strip().lstrip("*")
            q = os.path.join(HERE, name)
            if not os.path.isfile(q) or file_sha256(q) != hh.lower():
                raise SystemExit(f"a(z) {name} nem egyezik a {HASHES}-sal; semmit nem küldtem be.")
    for j in JOBS:
        if len(man["jobs"][j]["pubs"]) > MAX_PUBS:
            raise SystemExit(f"a(z) {j} job több mint {MAX_PUBS} pubot tartalmaz; semmit nem küldtem be.")
    if man.get("terv_tm2b_sha256") != file_sha256(os.path.join(HERE, TERV)):
        raise SystemExit("a manifestben rögzített terv-hash nem egyezik a terv_tm2b.md-vel; semmit nem küldtem be.")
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


def guard_duplicates(service, j):
    """Stops if there is a local submission record for this job (with or without job_id) or a server-side job with the tag d2d_tm2b_{J}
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
    default_mx = int(math.ceil(2.0 * billed + 20))
    if max_exec is not None and max_exec < int(math.ceil(billed)) + 2:
        raise SystemExit(f"--max-exec {max_exec} s túl kicsi: legalább ceil(becsült elszámolt idő) + 2 = {int(math.ceil(billed)) + 2} s kell; nem küldök be.")
    mx = int(max_exec) if max_exec is not None else default_mx
    mx_src = "flag" if max_exec is not None else "default"
    from qiskit_ibm_runtime import SamplerV2
    svc = _service(account)
    guard_duplicates(svc, j)
    backend = svc.backend(BACKEND)
    print(f"job {j}; gép: {backend.name}; pubok: {len(pubs)}; lövés: {man['jobs'][j]['total_shots']}; becsült ELSZÁMOLT idő {billed:.1f} s (keret {BUDGET_JOB_S:.0f} s); max_execution_time {mx} s ({mx_src})")
    opts = dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False)
    if not yes:
        ans = input(f"A(z) {j} job beküldése QPU-időt fogyaszt. Ha biztosan be akarod küldeni, írd be: igen > ")
        if ans.strip().lower() != "igen":
            print("Megszakítva: semmit nem küldtem be."); return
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
               manifest_sha256=file_sha256(os.path.join(HERE, MANIFEST)), terv_tm2b_sha256=file_sha256(os.path.join(HERE, TERV)),
               runtime_options=opts, options_actual=snap, n_pubs=len(pubs), total_shots=man["jobs"][j]["total_shots"], billed_estimate_s=billed)
    try:
        rec["calibration_at_submit"] = backend.properties().to_dict()
    except Exception as e:
        rec["calibration_error"] = repr(e)
    json.dump(rec, open(sub, "w"), indent=1, default=str)           # BEFORE sampler.run
    job = sampler.run([(circs[p["circuit"]], None, int(p["shots"])) for p in pubs])
    rec.update(job_id=job.job_id(), status="beküldve", submitted_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    json.dump(rec, open(sub, "w"), indent=1, default=str)
    print("JOB:", job.job_id(), "| beküldési jegyzőkönyv:", run_dir)


def fetch(job_id, account=None):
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
        problems.append(f"a job tagjeiből ({tg}) nem állapítható meg az A/B jel")
    d = os.path.join(HERE, "runs", f"fetch_{j or 'X'}_{job_id}"); os.makedirs(d, exist_ok=True)
    res = job.result()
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
    try:
        meta["metrics"] = job.metrics()
    except Exception as e:
        meta["metrics_error"] = repr(e)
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
    print("mentve:", os.path.join(d, COUNTS), f"\nkiértékelés: python eval_tm2b.py --{(j or 'a').lower()}", os.path.join(d, COUNTS))
    if problems:
        raise SystemExit("a lekérés problémát talált (lásd fent); az eval_tm2b.py az ilyen jobot nem tekinti teljesnek.")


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
    ap.add_argument("--real-backend", action="store_true"); ap.add_argument("--yes", action="store_true")
    ap.add_argument("--max-exec", type=int, default=None, metavar="SECONDS", help="sampler max_execution_time (default ceil(2*billed+20)); must be >= ceil(billed)+2")
    ap.add_argument("--account", default=None, metavar="NAME", help="saved-account name for QiskitRuntimeService(name=NAME); name only")
    a = ap.parse_args()
    if a.real_backend and not a.dry_run:
        ap.error("--real-backend csak a --dry-run mellett érvényes")
    if a.max_exec is not None and not (a.submit or a.dry_run):
        ap.error("--max-exec csak a --submit / --dry-run mellett érvényes")
    if a.yes and not a.submit:
        ap.error("--yes csak a --submit mellett érvényes")
    if a.verify:
        print("hash-ellenőrzés OK:", verify_all()); return
    if a.submit:
        submit(a.submit, a.yes, a.account, a.max_exec); return
    if a.fetch:
        fetch(a.fetch, a.account); return
    ok = dry_run(a.dry_run, a.real_backend, a.account); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
