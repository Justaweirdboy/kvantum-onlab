#!/usr/bin/env python
"""run_ibm_8q3.py: a 8q3 kísérlet (KM kontra büntetőtagos ugyanabban a 8 qubites bináris kódban) egyetlen jobja az ibm_kingston gépre.
A csomag2\\run_ibm_8q2.py származéka (az pedig a csomag\\run_ibm_8q.py v2-é), csak a nevek, a tag (d2d_8q3) és a keret (40 s) tér el;
a --dry-run a 16 dt-s delay-igazítást is ellenőrzi.
  - dupla beküldés elleni védelem: helyi runs/submit_*/submission.json ÉS szerveroldali d2d_8q3 tag (service.jobs(job_tags=...), tartalék:
    limit nélküli pásztázás); ha a szerveroldali lekérdezés nem sikerül, nincs beküldés. Ismétlő kapcsoló nincs;
  - a submission.json a sampler.run ELŐTT íródik, utána kerül bele a job_id; a kalibráció mentése hibát nem akaszt meg;
  - a ténylegesen beállított sampler.options a naplóba és a submission.json-ba kerül;
  - --fetch: pubszám, pubonkénti lövésösszeg, tagek (psha is) és backend ellenőrzése, azonnali mentés (raw_counts.json, counts_8q3.json,
    job_meta.json: metrics és kalibráció a job idejére); a 'c' regiszternevet keresi (a SPAM-áramköröké 'meas');
  - a módok kölcsönösen kizárók és kötelezők; a --real-backend csak a --dry-run mellett; a --dry-run is lefuttatja a verify_all-t.
EZT A FÁJLT NEM A SZIMULÁCIÓS SESSION FUTTATJA; az csak a helyi --dry-run és --verify ágat próbálta ki, a szolgáltatást nem hívta.

Használat:
    python run_ibm_8q3.py --verify                   # minden hash ellenőrzése; semmit nem küld
    python run_ibm_8q3.py --dry-run                  # verify_all + FakeKingston-target validálás + becsült QPU-idő; fiók nem kell
    python run_ibm_8q3.py --dry-run --real-backend   # ugyanez a VALÓDI backend targetjén (fiók kell)
    python run_ibm_8q3.py --submit                   # verify_all, duplikáció-védelem, megerősítés ('igen'), majd 1 job
    python run_ibm_8q3.py --fetch [JOB_ID]           # nyers counts: runs/fetch_<job>/counts_8q3.json (az eval8q3.py bemenete)
Runtime-opciók: twirling.enable_gates=False, twirling.enable_measure=False, dynamical_decoupling.enable=False.
"""
import argparse, glob, hashlib, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
BACKEND = "ibm_kingston"; REP_DELAY_S = 250e-6
BILL_SLOPE, BILL_FIXED, BILL_PROP = 1.047, 3.95, 1.290          # a hw6/Q2 elszámolási szabálya
BUDGET_S = 40.0
PRED_JSON = "predictions_8q3.json"; PRED_SHA = "predictions_8q3.sha256"
TAG = "d2d_8q3"
TERV = "terv_8q3.md"; KIEG = "terv_8q3_kieg.md"
MANIFEST = "circuits_manifest_8q3.json"
COUNTS = "counts_8q3.json"


def file_sha256(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def billed_estimate(m):
    return max(BILL_SLOPE * m + BILL_FIXED, BILL_PROP * m)


def job_tags_for(h):
    return [TAG, "psha_a_" + h[:32], "psha_b_" + h[32:]]


def load_manifest():
    return json.load(open(os.path.join(HERE, MANIFEST), encoding="utf-8"))


def verify_all():
    """SystemExit, ha bármi nem egyezik. Vissza: a predictions_8q3.json SHA-256-ja."""
    man = load_manifest()
    for c in list(man["circuits"]) + list(man["spam"]):
        p = os.path.join(HERE, c["qpy_file"])
        if not os.path.isfile(p):
            raise SystemExit(f"hiányzó qpy: {p}; semmit nem küldtem be.")
        if file_sha256(p) != c["qpy_sha256"]:
            raise SystemExit(f"a(z) {c['qpy_file']} SHA-256-ja nem egyezik a manifestben rögzítettel; semmit nem küldtem be.")
    pj, ps = os.path.join(HERE, PRED_JSON), os.path.join(HERE, PRED_SHA)
    if not (os.path.isfile(pj) and os.path.isfile(ps)):
        raise SystemExit("nincs rögzített jóslat (predictions_8q3.json/.sha256); semmit nem küldtem be.")
    h = file_sha256(pj)
    want = open(ps).read().split()[0].lower()
    if h != want:
        raise SystemExit(f"a predictions_8q3.json SHA-256-ja ({h}) nem egyezik a rögzítettel ({want}); semmit nem küldtem be.")
    rec = json.load(open(pj, encoding="utf-8"))["hashes"]
    for need in (TERV, KIEG, MANIFEST, "eval8q3.py", "run_ibm_8q3.py"):
        if need not in rec:
            raise SystemExit(f"a predictions_8q3.json nem rögzíti a(z) {need} hash-ét; semmit nem küldtem be.")
    for name, sha in rec.items():
        p = os.path.join(HERE, name)
        if not os.path.isfile(p) or file_sha256(p) != sha:
            raise SystemExit(f"a(z) {name} SHA-256-ja nem egyezik a predictions_8q3.json-ban rögzítettel; semmit nem küldtem be.")
    for md, shaf in ((TERV, "terv_8q3.sha256"), (KIEG, "terv_8q3_kieg.sha256")):
        if open(os.path.join(HERE, shaf)).read().split()[0].lower() != file_sha256(os.path.join(HERE, md)):
            raise SystemExit(f"a(z) {shaf} nem egyezik a(z) {md}-vel; semmit nem küldtem be.")
    if man.get("terv_8q3_sha256") != file_sha256(os.path.join(HERE, TERV)):
        raise SystemExit("a manifestben rögzített terv-hash nem egyezik a terv_8q3.md-vel; semmit nem küldtem be.")
    return h


def load_circuits(man):
    from qiskit import qpy
    out = {}
    for c in list(man["circuits"]) + list(man["spam"]):
        with open(os.path.join(HERE, c["qpy_file"]), "rb") as f:
            out[c["name"]] = qpy.load(f)[0]
    return out


def plan_budget(man):
    dur = {c["name"]: c["duration_us"] * 1e-6 for c in man["circuits"]}
    model = sum(p["shots"] * (dur.get(p["circuit"], 3.0e-6) + REP_DELAY_S) for p in man["pubs"])
    return model, billed_estimate(model)


def dry_run(real):
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    h = verify_all()
    print("hash-ellenőrzés OK:", h)
    man = load_manifest(); circs = load_circuits(man)
    if real:
        from qiskit_ibm_runtime import QiskitRuntimeService
        backend = QiskitRuntimeService().backend(BACKEND); label = backend.name + " (VALÓDI target)"
    else:
        from qiskit_ibm_runtime.fake_provider import FakeKingston
        backend = FakeKingston(); label = "FakeKingston (helyi modell)"
    tgt = backend.target; tc = tgt.timing_constraints(); bad = []
    print(f"target: {label}; dt={tgt.dt}; granularity={tc.granularity}, min_length={tc.min_length}")
    try:
        mx = backend.configuration().max_experiments
        if len(man["pubs"]) > mx:
            bad.append(f"{len(man['pubs'])} pub > a backend max_experiments ({mx})")
        print(f"pubok: {len(man['pubs'])} (a backend korlátja {mx})")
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
        est = circs[c["name"]].estimate_duration(tgt, unit="dt") * tgt.dt * 1e6
        if abs(est - c["duration_us"]) > 0.5:
            bad.append(f"{c['name']}: a target szerinti időtartam {est:.2f} µs, a manifest {c['duration_us']:.2f} µs")
    model, billed = plan_budget(man)
    if billed > BUDGET_S:
        bad.append(f"a becsült elszámolt idő ({billed:.1f} s) meghaladja a keretet ({BUDGET_S:.0f} s)")
    print(f"pubok: {len(man['pubs'])}, összes lövés: {man['total_shots']}; modellidő {model:.2f} s, becsült ELSZÁMOLT idő {billed:.2f} s "
          f"(keret {BUDGET_S:.0f} s) -> {'BELEFÉR' if billed <= BUDGET_S else 'NEM FÉR BELE'}")
    print("problémák:" if bad else "nincs probléma.")
    for x in bad[:40]:
        print("  -", x)
    print("Semmit nem küldtem be.")
    return not bad


def local_submissions():
    return sorted(glob.glob(os.path.join(HERE, "runs", "submit_*", "submission.json")))


def guard_duplicates(service):
    """Leáll, ha van helyi beküldési jegyzőkönyv (job_id-vel vagy anélkül), vagy a szerveren van d2d_8q3 tagű job
    (job_tags szűrő; tartalék: limit nélküli pásztázás). Ha a szerveroldali ellenőrzés nem sikerül, nincs beküldés."""
    loc = local_submissions()
    if loc:
        raise SystemExit(f"dupla beküldés elleni védelem: már van helyi beküldési jegyzőkönyv ({loc[0]}); nem küldök be.")
    found = None
    try:
        for jb in service.jobs(limit=50, job_tags=[TAG]):
            found = jb.job_id(); break
    except Exception:
        try:
            for jb in service.jobs(limit=None):
                tg = jb.tags; tg = list(tg() if callable(tg) else (tg or []))
                if TAG in tg:
                    found = jb.job_id(); break
        except Exception as e:
            raise SystemExit(f"a szerveroldali duplikáció-ellenőrzés nem sikerült ({e!r}); biztonsági okból nem küldök be.")
    if found:
        raise SystemExit(f"dupla beküldés elleni védelem: a szerveren már van {TAG} tagű job ({found}); nem küldök be.")


def options_snapshot(s):
    o = s.options
    try:
        return json.loads(json.dumps(o.model_dump() if hasattr(o, "model_dump") else o.__dict__, default=str))
    except Exception:
        return dict(repr=repr(o))


def submit(yes=False):
    h = verify_all()
    tags = job_tags_for(h); print(f"rögzített jóslat rendben: {PRED_JSON} SHA-256 {h}; job-tagek: {tags}")
    man = load_manifest(); circs = load_circuits(man); model, billed = plan_budget(man)
    if billed > BUDGET_S:
        raise SystemExit(f"a becsült idő ({billed:.1f} s) meghaladja a keretet ({BUDGET_S:.0f} s); nem küldök be.")
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    svc = QiskitRuntimeService()
    guard_duplicates(svc)
    backend = svc.backend(BACKEND)
    print(f"gép: {backend.name}; pubok: {len(man['pubs'])}; lövés: {man['total_shots']}; becsült ELSZÁMOLT idő {billed:.1f} s (keret {BUDGET_S:.0f} s)")
    opts = dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False)
    if not yes:
        ans = input("A beküldés QPU-időt fogyaszt. Ha biztosan be akarod küldeni, írd be: igen > ")
        if ans.strip().lower() != "igen":
            print("Megszakítva: semmit nem küldtem be."); return
    sampler = SamplerV2(mode=backend)
    sampler.options.max_execution_time = int(math.ceil(2.0 * billed + 20))
    sampler.options.dynamical_decoupling.enable = False
    sampler.options.twirling.enable_gates = False
    sampler.options.twirling.enable_measure = False
    sampler.options.environment.job_tags = tags
    snap = options_snapshot(sampler)
    print("a ténylegesen beállított options:", json.dumps(snap, default=str)[:800])
    run_dir = os.path.join(HERE, "runs", "submit_" + time.strftime("%Y%m%d_%H%M%S")); os.makedirs(run_dir, exist_ok=True)
    sub = os.path.join(run_dir, "submission.json")
    rec = dict(job_id=None, status="beküldés előtt írva", backend=backend.name, job_tags=tags, predictions_sha256=h,
               manifest_sha256=file_sha256(os.path.join(HERE, MANIFEST)), terv_8q3_sha256=file_sha256(os.path.join(HERE, TERV)),
               runtime_options=opts, options_actual=snap, n_pubs=len(man["pubs"]), total_shots=man["total_shots"], billed_estimate_s=billed)
    try:
        rec["calibration_at_submit"] = backend.properties().to_dict()
    except Exception as e:
        rec["calibration_error"] = repr(e)
    json.dump(rec, open(sub, "w"), indent=1, default=str)           # a sampler.run ELŐTT
    job = sampler.run([(circs[p["circuit"]], None, int(p["shots"])) for p in man["pubs"]])
    rec.update(job_id=job.job_id(), status="beküldve", submitted_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    json.dump(rec, open(sub, "w"), indent=1, default=str)
    print("JOB:", job.job_id(), "| beküldési jegyzőkönyv:", run_dir)


def fetch(job_id):
    from qiskit_ibm_runtime import QiskitRuntimeService
    svc = QiskitRuntimeService(); man = load_manifest()
    h = file_sha256(os.path.join(HERE, PRED_JSON))
    if not job_id:
        ids = set()
        for p in local_submissions():
            jid = json.load(open(p)).get("job_id")
            if jid:
                ids.add(jid)
        if len(ids) != 1:
            raise SystemExit(f"a helyi jegyzőkönyvek alapján nem egyértelmű a job ({sorted(ids)}); add meg: --fetch JOB_ID")
        job_id = ids.pop()
    job = svc.job(job_id)
    d = os.path.join(HERE, "runs", f"fetch_{job_id}"); os.makedirs(d, exist_ok=True)
    problems = []
    res = job.result()
    exp = man["pubs"]
    raw = []
    for i, r in enumerate(res):
        data = r.data
        reg = getattr(data, "c", None)
        if reg is None:
            reg = getattr(data, "meas", None)
        if reg is None:
            reg = next(iter(data.values()))
        raw.append({k: int(v) for k, v in reg.get_counts().items()})
    json.dump(dict(job_id=job_id, raw_counts_by_index=raw), open(os.path.join(d, "raw_counts.json"), "w"))     # azonnal, a leképezés előtt
    if len(raw) != len(exp):
        problems.append(f"{len(raw)} pub érkezett a manifest {len(exp)} pubja helyett")
    pubs = []
    for i, p in enumerate(exp):
        if i >= len(raw):
            break
        n = sum(raw[i].values())
        if n != int(p["shots"]):
            problems.append(f"{i}. pub ({p['circuit']}): {n} lövés a {p['shots']} helyett")
        pubs.append(dict(circuit=p["circuit"], shots=p["shots"], role=p.get("role", "arm"), counts=raw[i]))
    try:
        tg = job.tags; tg = list(tg() if callable(tg) else tg)
    except Exception as e:
        tg = repr(e)
    if not isinstance(tg, list) or sorted(tg) != sorted(job_tags_for(h)):
        problems.append(f"a job tagjei ({tg}) nem egyeznek a mostani predictions_8q3.json-ból várttal ({job_tags_for(h)})")
    try:
        bn = job.backend().name
    except Exception as e:
        bn = repr(e)
    if bn != BACKEND:
        problems.append(f"a backend {bn}, nem {BACKEND}")
    json.dump(dict(job_id=job_id, job_tags=tg, backend=bn, problems=problems, pubs=pubs), open(os.path.join(d, COUNTS), "w"))
    meta = dict(job_id=job_id, creation_date=str(getattr(job, "creation_date", None)))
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
    print("problémák:", problems or "nincs")
    print("mentve:", os.path.join(d, COUNTS), "\nkiértékelés: python eval8q3.py", os.path.join(d, COUNTS),
          "--out", os.path.join(d, "eredmeny_8q3.json"))
    if problems:
        raise SystemExit("a lekérés problémát talált (lásd fent); az eval8q3.py ilyenkor nem értékel ki.")


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--dry-run", action="store_true"); g.add_argument("--submit", action="store_true")
    g.add_argument("--fetch", nargs="?", const="", default=None, metavar="JOB_ID"); g.add_argument("--verify", action="store_true")
    ap.add_argument("--real-backend", action="store_true"); ap.add_argument("--yes", action="store_true")
    a = ap.parse_args()
    if a.real_backend and not a.dry_run:
        ap.error("--real-backend csak a --dry-run mellett érvényes")
    if a.yes and not a.submit:
        ap.error("--yes csak a --submit mellett érvényes")
    if a.verify:
        print("hash-ellenőrzés OK:", verify_all()); return
    if a.submit:
        submit(a.yes); return
    if a.fetch is not None:
        fetch(a.fetch); return
    ok = dry_run(a.real_backend); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
