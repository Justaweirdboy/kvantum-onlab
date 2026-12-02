#!/usr/bin/env python
"""run_ibm_v3.py: a d2d_v3.py által előkészített (v3, javított keverő-előjelű) áramkörök futtatása az IBM ibm_kingston
gépén, és az eredmények kiértékelése. EZT A FÁJLT TE FUTTATOD. A d2d_v3.py semmit nem küldött be, nem jelentkezett be
sehova, és ez a szkript is csak a --submit / --real-dryrun / --fetch kapcsolókkal nyúl az IBM-fiókhoz.

=== Az IBM-fiók egyszeri elmentése (a token NEM kerül sem ebbe a fájlba, sem más fájlba ebben a mappában) ===
1) Az IBM Quantum Platformon (https://quantum.cloud.ibm.com) másold ki az API-kulcsodat és a példányod (instance) CRN-jét.
2) Egyszer futtasd le egy Python-konzolban (a kulcs a saját gépeden a ~/.qiskit/qiskit-ibm.json fájlba kerül):
       from qiskit_ibm_runtime import QiskitRuntimeService
       QiskitRuntimeService.save_account(channel="ibm_quantum_platform", token="<API-KULCS>",
                                         instance="<CRN>", set_as_default=True, overwrite=True)
   Ezután a szkript a QiskitRuntimeService() hívással magától betölti. Alternatíva: a QISKIT_IBM_TOKEN és a
   QISKIT_IBM_INSTANCE környezeti változó.
3) A beküldés QPU-időt fogyaszt a példányod keretéből. Előbb nézd meg a keretet és a száraz futás becslését.

=== Használat ===
    python run_ibm_v3.py                      # SZÁRAZ FUTÁS, fiók NEM kell: FakeKingston-ra fordít, kiírja a CZ-számokat,
                                              #   a mintaszám-keretet és a QPU-idő BECSLÉSÉT. Nem küld be semmit.
    python run_ibm_v3.py --real-dryrun        # a VALÓDI gép aktuális kalibrációjára fordít (fiók kell), de NEM küld be semmit
    python run_ibm_v3.py --submit             # KÉT job-ot küld be (DD be, DD ki; twirling mindkettőben be). QPU-időt használ!
    python run_ibm_v3.py --fetch JOB [JOB]    # nyers counts + job-azonosítók + ISA-áramkörök + elrendezés + kalibrációs
                                              #   pillanatkép mentése (runs/), majd a mérőszámok
    python run_ibm_v3.py --local-sim          # fiók nélkül: ugyanez az út végig a helyi SamplerV2(FakeKingston) szimulátoron
    python run_ibm_v3.py --selftest           # a mérőszám-kód önellenőrzése szimulált counts-on

Mit küld be: a csomag áramkörei (package_meta.json) a RÖGZÍTETT 12 qubites gyűrűre és elrendezésre fordítva. Ha a valódi
kalibráció szerint ez a gyűrű rossz (hibás elem, vagy a gyűrűk rangsorának alsó felében van), a szkript FIGYELMEZTET, és
a legjobb gyűrűt választja (ugyanazzal a gyűrűn belüli elrendezéssel).
Job mód (SamplerV2(mode=backend)), nincs Batch és nincs Session.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BACKEND = "ibm_kingston"
SEEDS_TRANSPILER = list(range(10))
REP_DELAY_S = 250e-6            # feltevés a QPU-idő becsléséhez (az IBM alapértelmezett ismétlési késleltetése)
NOMINAL_CZ, NOMINAL_T = 300, 30e-6


# ----------------------------------------------------------------------------
# Csomag
# ----------------------------------------------------------------------------
def load_package():
    from qiskit import qpy
    with open(os.path.join(HERE, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    circuits = []
    for c in meta["circuits"]:
        with open(os.path.join(HERE, "qpy", c["logical_file"]), "rb") as fh:
            circuits.append(qpy.load(fh)[0])
    return meta, circuits


# ----------------------------------------------------------------------------
# Mérőszámok
# ----------------------------------------------------------------------------
def assignment_cost(inst, a):
    p, m = inst["p"], inst["m"]
    beta, gamma = np.array(inst["beta"]), np.array(inst["gamma"])
    c = 0.0
    for k in range(p):
        if a[k] == m:
            c += gamma[k]
            continue
        for l in range(p):
            if l != k and a[l] == a[k]:
                c += beta[k, l, a[k]]
    return c


def metrics_from_counts(inst, counts):
    """Bitsor (Qiskit little-endian: a jobb szélső karakter a 0. qubit); a k*(m+1)+j qubit jelentése: a k. pár a j. opciót
    használja (j = m: elutasítás). Érvényes = minden párnál pontosan egy 1-es."""
    p, m = inst["p"], inst["m"]
    opt = inst["opt"]
    S = nf = nopt = 0.0
    excess = 0.0
    for key, n in counts.items():
        bits = [int(ch) for ch in key.replace(" ", "")[::-1]]
        S += n
        regs = [bits[k * (m + 1):(k + 1) * (m + 1)] for k in range(p)]
        if all(sum(rg) == 1 for rg in regs):
            a = [rg.index(1) for rg in regs]
            c = assignment_cost(inst, a)
            nf += n
            nopt += n * (abs(c - opt) < 1e-9)
            excess += n * (c - opt) / opt
    return dict(shots=S, feasible_raw=nf / S, p_opt_raw=nopt / S, p_opt_post=(nopt / nf) if nf else None,
                rel_excess_post=(excess / nf) if nf else None, shots_per_feasible=(S / nf) if nf else None)


def pub_counts(pub_result):
    """Counts egy SamplerV2 pub-eredményből (a mérési regiszter neve 'meas'; ha más, az elsőt veszi)."""
    data = pub_result.data
    reg = getattr(data, "meas", None)
    if reg is None:
        reg = next(iter(data.values()))
    return {k: int(v) for k, v in reg.get_counts().items()}


def summarise(meta, per_circuit):
    """per_circuit: lista (áramkör-meta, mérőszámok). Átlag a példányokon konfigurációnként."""
    groups = {}
    for c, mt in per_circuit:
        groups.setdefault((c["config"], c["r"]), []).append((c, mt))
    rows = []
    for (config, r), lst in sorted(groups.items()):
        row = dict(config=config, r=r, n=len(lst))
        for k in ("feasible_raw", "p_opt_raw", "p_opt_post", "rel_excess_post"):
            v = [mt[k] for _, mt in lst if mt[k] is not None]
            row[k] = float(np.mean(v)) if v else None
        row["ideal_p_opt"] = float(np.mean([c["ideal"]["p_opt"] for c, _ in lst]))
        row["ideal_feasible"] = float(np.mean([c["ideal"]["feasible"] for c, _ in lst]))
        rows.append(row)
    return rows


def print_summary(rows, title):
    print(f"\n=== {title}: átlag a példányokon ===")
    print(f"{'konfiguráció':22s} {'r':>2s} {'n':>2s} {'érvényes':>9s} {'P(opt) nyers':>13s} {'P(opt|érv.)':>12s} {'rel. többlet':>13s} {'ideális P(opt)':>15s}")
    f = lambda v: "   n/a" if v is None else f"{v:.4f}"  # noqa: E731
    for r in rows:
        print(f"{r['config']:22s} {r['r']:2d} {r['n']:2d} {f(r['feasible_raw']):>9s} {f(r['p_opt_raw']):>13s} {f(r['p_opt_post']):>12s} "
              f"{f(r['rel_excess_post']):>13s} {f(r['ideal_p_opt']):>15s}")
    print("Kontrollok: w_only = csak W-állapot (egyenletes az érvényeseken); gamma0_* = költségréteg nélkül; wrong_* = a rámpa "
          "fordított keverő-előjellel (zajban azonos áramkör, ideálisan a LEGROSSZABB felé visz).")


# ----------------------------------------------------------------------------
# Gyűrű (12 qubites régió), kalibráció
# ----------------------------------------------------------------------------
def find_rings(edges, length=12):
    adj = {}
    for a, b in edges:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    rings = []

    def dfs(path, seen):
        if len(path) == length:
            if path[0] in adj[path[-1]] and path[1] < path[-1]:
                rings.append(list(path))
            return
        for nb in adj[path[-1]]:
            if nb > path[0] and nb not in seen:
                seen.add(nb)
                path.append(nb)
                dfs(path, seen)
                path.pop()
                seen.discard(nb)
    for s in sorted(adj):
        dfs([s], {s})
    return rings


def _cz_err(tgt, a, b):
    for q in ((a, b), (b, a)):
        pr = tgt["cz"].get(q) if q in tgt["cz"] else None
        if pr is not None and pr.error is not None:
            return float(pr.error)
    return None


def ring_score(tgt, ring):
    """Névleges áramkör (NOMINAL_CZ darab CZ egyenletesen a gyűrű élein, NOMINAL_T hosszú, qubitenként egy kiolvasás)
    becsült log-hűsége a kalibrációból; -inf, ha valamelyik elem hiányzik vagy hibás."""
    qp = tgt.qubit_properties
    lf, det = 0.0, dict(cz=[], ro=[], t1=[], t2=[])
    for i, q in enumerate(ring):
        e = _cz_err(tgt, q, ring[(i + 1) % len(ring)])
        ro = tgt["measure"][(q,)].error if (q,) in tgt["measure"] else None
        t1 = qp[q].t1 if qp and qp[q] is not None else None
        t2 = qp[q].t2 if qp and qp[q] is not None else None
        if e is None or e >= 0.5 or ro is None or ro >= 0.5 or not t1 or not t2:
            return -math.inf, None
        lf += NOMINAL_CZ / len(ring) * math.log(1 - e) + math.log(1 - ro) - NOMINAL_T * 0.5 * (1 / t1 + 1 / t2)
        det["cz"].append(e)
        det["ro"].append(float(ro))
        det["t1"].append(float(t1))
        det["t2"].append(float(t2))
    return lf, dict(max_cz_err=max(det["cz"]), mean_cz_err=float(np.mean(det["cz"])), max_readout_err=max(det["ro"]),
                    mean_readout_err=float(np.mean(det["ro"])), min_t1_us=min(det["t1"]) * 1e6, min_t2_us=min(det["t2"]) * 1e6)


def rank_rings(tgt):
    edges = {tuple(sorted(e)) for e in tgt.build_coupling_map().get_edges()}
    out = []
    for ring in find_rings(edges):
        s, det = ring_score(tgt, ring)
        out.append(dict(ring=ring, score=s, detail=det))
    out.sort(key=lambda x: -x["score"])
    return out


def pick_ring(tgt, pinned):
    """A rögzített gyűrű ellenőrzése a kapott kalibráción. Vissza: (használt gyűrű, info). Rossz a gyűrű, ha hibás/hiányzó
    eleme van, vagy a pontszáma a használható gyűrűk rangsorának alsó felébe esik."""
    ranked = rank_rings(tgt)
    good = [x for x in ranked if x["score"] > -math.inf]
    s, det = ring_score(tgt, pinned)
    same = [i for i, x in enumerate(good) if sorted(x["ring"]) == sorted(pinned)]
    rank = same[0] + 1 if same else None
    info = dict(pinned_ring=pinned, pinned_score=s, pinned_detail=det, pinned_rank=rank, n_usable_rings=len(good),
                best_ring=good[0]["ring"] if good else None, best_score=good[0]["score"] if good else None)
    bad = s == -math.inf or rank is None or rank > max(1, len(good) // 2)
    if bad and good:
        print("\n!!! FIGYELMEZTETÉS: a rögzített gyűrű az aktuális kalibráció szerint ROSSZ "
              f"(pontszám {s}, helyezés {rank} a {len(good)} használható gyűrűből). A legjobb gyűrűt használom helyette: "
              f"{good[0]['ring']} (pontszám {good[0]['score']:.3f}). A gyűrűn belüli elrendezés változatlan.\n")
        info.update(used_ring=good[0]["ring"], used_score=good[0]["score"], used_detail=good[0]["detail"], replaced=True)
        return good[0]["ring"], info
    if bad:
        raise RuntimeError("egyetlen használható 12 qubites gyűrű sincs a kalibráció szerint")
    info.update(used_ring=pinned, used_score=s, used_detail=det, replaced=False)
    return list(pinned), info


def ring_target(tgt, ring):
    """A gyűrű 12 qubites Target-je (i helyi index <-> ring[i] fizikai qubit), a kalibrációval együtt."""
    from qiskit.transpiler import Target
    idx = {q: i for i, q in enumerate(ring)}
    qp = [tgt.qubit_properties[q] for q in ring] if tgt.qubit_properties else None
    new = Target(num_qubits=len(ring), dt=tgt.dt, qubit_properties=qp)
    for name in ("cz", "rz", "sx", "x", "measure", "delay", "reset"):
        if name not in tgt.operation_names:
            continue
        props = {}
        for qargs, pr in tgt[name].items():
            if qargs is not None and all(q in idx for q in qargs):
                props[tuple(idx[q] for q in qargs)] = pr
        new.add_instruction(tgt.operation_from_name(name), props)
    return new


def transpile_pinned(qc, tgt12, layout, seed):
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    t = generate_preset_pass_manager(optimization_level=3, target=tgt12, initial_layout=list(layout), seed_transpiler=seed).run(qc)
    got = list(t.layout.initial_index_layout(filter_ancillas=True))
    if got != list(layout):
        raise RuntimeError(f"a fordító megváltoztatta a rögzített elrendezést: {got} != {layout}")
    return t


def embed(t12, ring, n_phys):
    from qiskit import QuantumCircuit
    full = QuantumCircuit(n_phys)
    for cr in t12.cregs:
        full.add_register(cr)
    full.compose(t12, qubits=[ring[i] for i in range(t12.num_qubits)], clbits=list(range(t12.num_clbits)), inplace=True)
    return full


def circuit_duration_s(isa, tgt):
    try:
        return float(isa.estimate_duration(tgt, unit="s"))
    except Exception:
        return None


def calibration_snapshot(backend, ring):
    """Kalibrációs pillanatkép: a gyűrű qubitjei és élei részletesen + (ha van) a teljes backend.properties()."""
    tgt = backend.target
    qp = tgt.qubit_properties
    snap = dict(backend=getattr(backend, "name", str(backend)), taken_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                ring=list(ring), qubits={}, cz={})
    for i, q in enumerate(ring):
        ro = tgt["measure"][(q,)] if (q,) in tgt["measure"] else None
        sx = tgt["sx"][(q,)] if (q,) in tgt["sx"] else None
        snap["qubits"][str(q)] = dict(t1=getattr(qp[q], "t1", None) if qp else None, t2=getattr(qp[q], "t2", None) if qp else None,
                                      readout_error=getattr(ro, "error", None), readout_duration=getattr(ro, "duration", None),
                                      sx_error=getattr(sx, "error", None))
        b = ring[(i + 1) % len(ring)]
        for qa in ((q, b), (b, q)):
            pr = tgt["cz"].get(qa) if qa in tgt["cz"] else None
            if pr is not None:
                snap["cz"][f"{qa[0]}-{qa[1]}"] = dict(error=pr.error, duration=pr.duration)
    try:
        props = backend.properties()
        snap["backend_properties"] = props.to_dict() if props is not None else None
    except Exception as e:
        snap["backend_properties"] = None
        snap["backend_properties_error"] = repr(e)
    return snap


def build_isa(backend, meta, circuits):
    """A csomag áramkörei a (rögzített vagy, ha az rossz, a legjobb) gyűrűre fordítva: 10 fordítómag, a legkevesebb CZ."""
    tgt = backend.target
    ring, info = pick_ring(tgt, meta["ring"])
    tgt12 = ring_target(tgt, ring)
    isa, stats = [], []
    for c, qc in zip(meta["circuits"], circuits):
        best, czs = None, []
        for s in SEEDS_TRANSPILER:
            t = transpile_pinned(qc, tgt12, meta["layout"], s)
            cz = int(t.count_ops().get("cz", 0))
            czs.append(cz)
            if best is None or (cz, t.depth()) < (best[1], best[2]):
                best = (t, cz, t.depth(), s)
        full = embed(best[0], ring, tgt.num_qubits)
        isa.append(full)
        stats.append(dict(name=c["name"], cz=best[1], cz_all_seeds=czs, depth=int(best[2]), best_seed=best[3],
                          duration_s=circuit_duration_s(full, tgt)))
    info["physical_layout"] = [ring[i] for i in meta["layout"]]
    return isa, stats, info


def print_budget(meta, stats, info, shots, backend_name):
    print(f"\nGép: {backend_name}; gyűrű: {info['used_ring']} (pontszám {info['used_score']:.3f}, helyezés "
          f"{info['pinned_rank']}/{info['n_usable_rings']}{', LECSERÉLVE' if info['replaced'] else ''})")
    print(f"Elrendezés (i. logikai qubit -> fizikai qubit): {info['physical_layout']}")
    print(f"{'áramkör':34s} {'CZ (min/med/max 10 magon)':>26s} {'mélység':>8s} {'hossz [us]':>11s} {'csomagbeli CZ':>14s}")
    for c, s in zip(meta["circuits"], stats):
        d = "n/a" if s["duration_s"] is None else f"{s['duration_s']*1e6:.1f}"
        print(f"{c['name']:34s} {s['cz']:>10d}/{int(np.median(s['cz_all_seeds'])):d}/{max(s['cz_all_seeds']):<8d} {s['depth']:>8d} {d:>11s} {c['fake']['cz']:>14d}")
    n = len(stats)
    durs = [s["duration_s"] if s["duration_s"] is not None else c["fake"]["duration_s"] for c, s in zip(meta["circuits"], stats)]
    per_job = sum((d + REP_DELAY_S) * shots for d in durs)
    print(f"\nMintaszám-keret: {n} áramkör x {shots} minta x 2 job (DD be / DD ki) = {2*n*shots} minta.")
    print(f"QPU-idő BECSLÉS (nem mért érték): jobonként kb. {per_job:.1f} s tiszta mintavételi idő "
          f"(minta x (áramkörhossz + {REP_DELAY_S*1e6:.0f} us ismétlési késleltetés)), a két jobra együtt kb. {2*per_job:.1f} s. "
          "Ebben nincs benne a twirling miatti újratöltés és az IBM saját többlete; a ténylegesen elszámolt idő ennél jellemzően "
          "nagyobb (ökölszabály: 1,5-3x).")
    return dict(n_circuits=n, shots=shots, total_shots=2 * n * shots, est_pure_shot_time_per_job_s=per_job, est_pure_shot_time_total_s=2 * per_job)


def set_options(sampler, dd, shots):
    """A két job beállításai: twirling MINDKETTŐBEN be; DD az egyikben be (XpXm), a másikban ki."""
    sampler.options.default_shots = shots
    sampler.options.dynamical_decoupling.enable = bool(dd)
    sampler.options.dynamical_decoupling.sequence_type = "XpXm"
    sampler.options.twirling.enable_gates = True
    sampler.options.twirling.num_randomizations = "auto"


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def save_json(path, data):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1, default=_json_default)
    os.replace(tmp, path)


def save_submission(run_dir, meta, isa, stats, info, backend, shots, jobs):
    """ISA-áramkörök (QPY), elrendezés, kalibrációs pillanatkép, job-azonosítók: MÉG a beküldéskor elmentve."""
    from qiskit import qpy
    os.makedirs(run_dir, exist_ok=True)
    with open(os.path.join(run_dir, "isa_circuits.qpy"), "wb") as fh:
        qpy.dump(isa, fh)
    rec = dict(backend=getattr(backend, "name", str(backend)), created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               shots=shots, jobs=jobs, circuit_names=[c["name"] for c in meta["circuits"]], transpile=stats, region=info,
               layout=meta["layout"], physical_layout=info["physical_layout"],
               options=dict(twirling_gates=True, num_randomizations="auto", dd_sequence="XpXm",
                            dd_by_job={j["job_id"]: j["dd"] for j in jobs}),
               calibration=calibration_snapshot(backend, info["used_ring"]), isa_file="isa_circuits.qpy")
    save_json(os.path.join(run_dir, "submission.json"), rec)
    return rec


def find_submission(job_id):
    import glob
    for f in sorted(glob.glob(os.path.join(HERE, "runs", "*", "submission.json"))):
        with open(f, encoding="utf-8") as fh:
            rec = json.load(fh)
        for j in rec.get("jobs", []):
            if j["job_id"] == job_id:
                return os.path.dirname(f), rec, j
    return None, None, None


def evaluate_job(meta, result, job_id, dd, run_dir, extra=None):
    """Nyers counts mentése + mérőszámok egy job eredményéből."""
    os.makedirs(run_dir, exist_ok=True)
    raw, per = [], []
    for c, pub in zip(meta["circuits"], result):
        counts = pub_counts(pub)
        mt = metrics_from_counts(meta["instances"][str(c["seed"])], counts)
        raw.append(dict(name=c["name"], config=c["config"], r=c["r"], seed=c["seed"], counts=counts, metrics=mt))
        per.append((c, mt))
    rows = summarise(meta, per)
    out = dict(job_id=job_id, dd=dd, fetched_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), circuits=raw, summary=rows)
    out.update(extra or {})
    save_json(os.path.join(run_dir, f"result_{job_id}.json"), out)
    print_summary(rows, f"job {job_id} (DD {'be' if dd else 'ki' if dd is not None else '?'})")
    print("nyers adatok:", os.path.join(run_dir, f"result_{job_id}.json"))
    return out


def fetch(job_ids, meta):
    from qiskit_ibm_runtime import QiskitRuntimeService
    service = QiskitRuntimeService()            # a mentett fiókból / környezeti változókból tölt; token nincs a fájlban
    for jid in job_ids:
        run_dir, rec, j = find_submission(jid)
        job = service.job(jid)
        dd = j["dd"] if j else None
        if run_dir is None:
            run_dir = os.path.join(HERE, "runs", "fetch_" + jid)
            print(f"figyelem: a {jid} jobhoz nincs mentett submission.json; az ISA-áramköröket és a kalibrációt a jobból próbálom menteni")
        os.makedirs(run_dir, exist_ok=True)
        extra = {}
        try:                                    # a job saját adatai: ISA-áramkörök, beállítások, kalibráció a futás idejéről
            inputs = job.inputs
            extra["job_options"] = inputs.get("options")
            if dd is None:
                dd = bool(((inputs.get("options") or {}).get("dynamical_decoupling") or {}).get("enable"))
            from qiskit import qpy
            pubs = inputs.get("pubs") or []
            circs = [p[0] if isinstance(p, (tuple, list)) else getattr(p, "circuit", p) for p in pubs]
            if circs:
                with open(os.path.join(run_dir, f"isa_from_job_{jid}.qpy"), "wb") as fh:
                    qpy.dump(circs, fh)
                extra["isa_from_job_file"] = f"isa_from_job_{jid}.qpy"
                extra["physical_qubits_used"] = [sorted({c.find_bit(q).index for ci in c.data for q in ci.qubits}) for c in circs][:1]
        except Exception as e:
            extra["job_inputs_error"] = repr(e)
        try:
            backend = job.backend()
            when = getattr(job, "creation_date", None)
            props = backend.properties(datetime=when) if when is not None else backend.properties()
            extra["calibration_at_job_time"] = props.to_dict() if props is not None else None
            extra["backend"] = backend.name
            extra["job_creation_date"] = str(when)
        except Exception as e:
            extra["calibration_error"] = repr(e)
        try:
            extra["job_metrics"] = job.metrics()
            extra["job_usage_s"] = job.usage()
        except Exception as e:
            extra["job_metrics_error"] = repr(e)
        evaluate_job(meta, job.result(), jid, dd, run_dir, extra)


def local_sim(meta, circuits, shots):
    """Fiók nélkül: a teljes út (fordítás -> két 'job' -> mentés -> mérőszámok) a helyi SamplerV2(FakeKingston) szimulátoron.
    A helyi mód a DD és a twirling beállítást figyelmen kívül hagyja (a két job itt csak a kódút próbája)."""
    import warnings
    from qiskit_ibm_runtime import SamplerV2
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    backend = FakeKingston()
    isa, stats, info = build_isa(backend, meta, circuits)
    print_budget(meta, stats, info, shots, "FakeKingston (helyi szimulátor)")
    run_dir = os.path.join(HERE, "runs", "local_" + time.strftime("%Y%m%d_%H%M%S"))
    jobs, results = [], []
    for dd in (True, False):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sampler = SamplerV2(mode=backend)
            set_options(sampler, dd, shots)
            job = sampler.run([(t,) for t in isa], shots=shots)
        jid = f"local-dd{int(dd)}"
        jobs.append(dict(job_id=jid, dd=dd))
        results.append((jid, dd, job.result()))
    save_submission(run_dir, meta, isa, stats, info, backend, shots, jobs)
    return [evaluate_job(meta, res, jid, dd, run_dir, dict(note="helyi szimuláció, nem valódi hardver")) for jid, dd, res in results], run_dir


def selftest():
    """A mérőszám-kód önellenőrzése: (1) kézzel összerakott counts, (2) zajmentes Aer-minták az ideális értékekhez képest,
    (3) helyi SamplerV2(FakeKingston) a teljes úton."""
    meta, circuits = load_package()
    c0 = meta["circuits"][0]
    inst = meta["instances"][str(c0["seed"])]
    p, m = inst["p"], inst["m"]
    def key(a):
        bits = ["0"] * (p * (m + 1))
        for k, j in enumerate(a):
            bits[k * (m + 1) + j] = "1"
        return "".join(bits)[::-1]
    opt_a = inst["opt_assignments"][0]
    other = [(j + 1) % (m + 1) for j in opt_a]
    counts = {key(opt_a): 30, key(other): 50, "1" * (p * (m + 1)): 20}
    mt = metrics_from_counts(inst, counts)
    assert abs(mt["feasible_raw"] - 0.8) < 1e-12 and abs(mt["p_opt_raw"] - 0.3) < 1e-12 and abs(mt["p_opt_post"] - 0.375) < 1e-12
    exp_exc = 50 * (assignment_cost(inst, other) - inst["opt"]) / inst["opt"] / 80
    assert abs(mt["rel_excess_post"] - exp_exc) < 1e-12
    print("selftest 1 OK: kézi counts -> érvényes 0.8, P(opt) 0.3, P(opt|érv.) 0.375")
    from qiskit import transpile
    from qiskit_aer import AerSimulator
    aer = AerSimulator(method="statevector", max_parallel_threads=8)
    n = 200000
    for c, qc in list(zip(meta["circuits"], circuits))[:6]:
        cnt = aer.run(transpile(qc, aer, optimization_level=1), shots=n, seed_simulator=7).result().get_counts()
        mt = metrics_from_counts(meta["instances"][str(c["seed"])], cnt)
        for k, ik in (("p_opt_raw", "p_opt"), ("feasible_raw", "feasible")):
            tol = 5 * math.sqrt(max(c["ideal"][ik] * (1 - c["ideal"][ik]), 1e-9) / n) + 1e-9
            assert abs(mt[k] - c["ideal"][ik]) < tol, (c["name"], k, mt[k], c["ideal"][ik])
    print("selftest 2 OK: zajmentes minták mérőszámai == a csomagban tárolt ideális (egzakt) értékek, 6 áramkör, 5 szigma")
    sub = dict(meta)
    sub["circuits"] = meta["circuits"][:3]
    outs, run_dir = local_sim(sub, circuits[:3], 512)
    assert all(abs(sum(r["counts"].values()) - 512) == 0 for o in outs for r in o["circuits"])
    assert os.path.exists(os.path.join(run_dir, "submission.json")) and os.path.exists(os.path.join(run_dir, "isa_circuits.qpy"))
    print("selftest 3 OK: helyi SamplerV2(FakeKingston) út: nyers counts, ISA QPY, elrendezés és kalibráció elmentve ->", run_dir)
    print("MINDEN ÖNELLENŐRZÉS RENDBEN")


def main():
    for _st in (sys.stdout, sys.stderr):        # Hungarian text on a cp1252 Windows console
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser(description="v3 csomag: száraz futás (alapértelmezés), --real-dryrun, --submit, --fetch")
    ap.add_argument("--submit", action="store_true", help="TÉNYLEGES beküldés (két job); enélkül semmi nem megy el")
    ap.add_argument("--real-dryrun", action="store_true", help="fordítás a valódi gépre, beküldés nélkül (fiók kell)")
    ap.add_argument("--fetch", nargs="+", metavar="JOB_ID")
    ap.add_argument("--local-sim", action="store_true", help="fiók nélkül: helyi szimuláció a teljes úton")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--shots", type=int, default=None)
    args = ap.parse_args()
    if args.selftest:
        selftest()
        return
    meta, circuits = load_package()
    shots = args.shots or meta["shots"]
    if args.fetch:
        fetch(args.fetch, meta)
        return
    if args.local_sim:
        local_sim(meta, circuits, shots)
        return
    if not (args.submit or args.real_dryrun):
        from qiskit_ibm_runtime.fake_provider import FakeKingston     # helyi modell, fiók nem kell
        backend = FakeKingston()
        isa, stats, info = build_isa(backend, meta, circuits)
        print_budget(meta, stats, info, shots, "FakeKingston (helyi modell, SZÁRAZ FUTÁS)")
        print("\nSemmit nem küldtem be. Valódi gépre fordítás beküldés nélkül: --real-dryrun; tényleges beküldés: --submit")
        return
    from qiskit_ibm_runtime import QiskitRuntimeService
    service = QiskitRuntimeService()            # a mentett fiókból / környezeti változókból tölt; token nincs a fájlban
    backend = service.backend(BACKEND)
    isa, stats, info = build_isa(backend, meta, circuits)
    print_budget(meta, stats, info, shots, backend.name + " (VALÓDI kalibráció)")
    if not args.submit:
        print("\n--real-dryrun: semmit nem küldtem be. Tényleges beküldés: python run_ibm_v3.py --submit")
        return
    from qiskit_ibm_runtime import SamplerV2
    jobs = []
    run_dir = os.path.join(HERE, "runs", "submit_" + time.strftime("%Y%m%d_%H%M%S"))
    for dd in (True, False):
        sampler = SamplerV2(mode=backend)       # job mód
        set_options(sampler, dd, shots)
        job = sampler.run([(t,) for t in isa], shots=shots)
        jobs.append(dict(job_id=job.job_id(), dd=dd))
        print(f"JOB (DD {'be' if dd else 'ki'}):", job.job_id())
        save_submission(run_dir, meta, isa, stats, info, backend, shots, jobs)   # minden job után mentünk
    print("beküldési jegyzőkönyv (ISA QPY, elrendezés, kalibráció, job-azonosítók):", run_dir)
    print("eredmények letöltése:  python run_ibm_v3.py --fetch " + " ".join(j["job_id"] for j in jobs))


if __name__ == "__main__":
    main()
