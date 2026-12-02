#!/usr/bin/env python
"""run_ibm_v3.py: a d2d_v3.py által előkészített (v3, javított keverő-előjelű) áramkörök futtatása az IBM ibm_kingston
gépén, és az eredmények kiértékelése. EZT A FÁJLT TE FUTTATOD. A d2d_v3.py semmit nem küldött be, nem jelentkezett be
sehova, és ez a szkript is csak a --submit / --real-dryrun / --fetch kapcsolókkal nyúl az IBM-fiókhoz.

=== Az IBM-fiók megadása (a token NEM kerül sem ebbe a fájlba, sem más fájlba ebben a mappában; ez a szkript soha nem
    olvas be, nem kér be és nem ír ki tokent, csak a QiskitRuntimeService() hívást használja) ===
1) Az IBM Quantum Platformon (https://quantum.cloud.ibm.com) másold ki az API-kulcsodat és a példányod (instance) CRN-jét.
2) Válassz a két lehetőség közül:
   a) TARTÓS mentés. Egyszer futtasd le egy Python-konzolban:
          from qiskit_ibm_runtime import QiskitRuntimeService
          QiskitRuntimeService.save_account(channel="ibm_quantum_platform", token="<API-KULCS>",
                                            instance="<CRN>", set_as_default=True, overwrite=True)
      FIGYELEM: a save_account az API-kulcsot TITKOSÍTATLANUL, sima szövegként írja a saját gépeden a
      ~/.qiskit/qiskit-ibm.json fájlba (Windowson: a felhasználói mappád .qiskit almappájába). Aki azt a fájlt olvasni
      tudja (biztonsági mentés, felhőszinkron, más program), az a kulcsot is megkapja. Törlés:
      QiskitRuntimeService.delete_account(), illetve a kulcs visszavonása az IBM felületén.
   b) CSAK ERRE A MUNKAMENETRE, lemezre írás nélkül: a tokent környezeti változóban add át abban a terminálban, ahonnan
      a szkriptet futtatod (a terminál bezárásával eltűnik). PowerShell:
          $env:QISKIT_IBM_TOKEN = Read-Host "API-kulcs"       # begépelve / beillesztve, nem kerül a parancselőzménybe
          $env:QISKIT_IBM_INSTANCE = "<CRN>"
          $env:QISKIT_IBM_CHANNEL = "ibm_quantum_platform"
      A QiskitRuntimeService() ezekből tölt; ha van mentett fiók is, a környezeti változók élveznek elsőbbséget.
3) A beküldés QPU-időt fogyaszt a példányod keretéből. Előbb nézd meg a keretet és a száraz futás becslését.

=== Használat ===
    python run_ibm_v3.py                      # SZÁRAZ FUTÁS, fiók NEM kell: FakeKingston-ra fordít, kiírja a CZ-számokat,
                                              #   a mintaszám-keretet és a QPU-idő BECSLÉSÉT. Nem küld be semmit.
    python run_ibm_v3.py --real-dryrun        # a VALÓDI gép aktuális kalibrációjára fordít (fiók kell), de NEM küld be semmit
    python run_ibm_v3.py --submit             # KÉT job-ot küld be (DD be, DD ki; twirling mindkettőben be). QPU-időt használ!
                                              #   Előbb kiírja: gép, gyűrű, áramkörök száma, minták, QPU-idő becslés, és
                                              #   csak akkor küld, ha begépeled: igen   (--yes: kérdés nélkül)
    python run_ibm_v3.py --fetch JOB [JOB]    # nyers counts + job-azonosítók + ISA-áramkörök + elrendezés + kalibrációs
                                              #   pillanatkép mentése (runs/), majd a mérőszámok
    python run_ibm_v3.py --local-sim          # fiók nélkül: ugyanez az út végig a helyi SamplerV2(FakeKingston) szimulátoron
    python run_ibm_v3.py --selftest           # a mérőszám-kód és a beküldési ellenőrzések önellenőrzése (fiók nélkül)
  További kapcsolók: --ring pinned|auto (alapértelmezés: pinned), --max-exec-s N (jobonkénti időkorlát, alapértelmezés
  120 s), --shots N.

Mit küld be: a csomag áramkörei (package_meta.json) a RÖGZÍTETT 12 qubites gyűrűre és elrendezésre fordítva. A gyűrű
választása determinisztikus, hogy a --real-dryrun és a --submit ugyanazt a gyűrűt használja: a rögzített gyűrű marad,
KIVÉVE ha az élő kalibráció szerint hibás/hiányzó qubitje vagy éle van; ekkor a szkript FIGYELMEZTET, és a legjobb
gyűrűt használja (ugyanazzal a gyűrűn belüli elrendezéssel). A gyűrű helyezését a rangsorban csak tájékoztatásul írja
ki. A legjobb helyezésű gyűrűt kérni: --ring auto (ez a kalibrációval együtt változhat, tehát a --real-dryrun és a
--submit között is). A ténylegesen használt gyűrű a runs/.../submission.json-ba kerül.
Jobonként végrehajtási időkorlát van beállítva (sampler.options.max_execution_time, másodperc, rendszeridő): ha a job
túllépi, az IBM megszakítja, így egy elszabadult job nem viheti el a keretet.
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
MAX_EXEC_S = 120                # jobonkénti végrehajtási időkorlát [s] (sampler.options.max_execution_time); --max-exec-s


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


def pick_ring(tgt, pinned, mode="pinned"):
    """A használt gyűrű kiválasztása a kapott kalibráción. Vissza: (használt gyűrű, info).
    mode="pinned" (alapértelmezés, determinisztikus): a rögzített gyűrű marad, kivéve ha HIBÁS (hiányzó vagy >= 50% hibájú
    CZ-él / kiolvasás, hiányzó T1/T2) - csak ekkor vált, figyelmeztetéssel, a legjobb használható gyűrűre. A helyezés a
    rangsorban csak tájékoztatás, a választást nem befolyásolja.
    mode="auto" (kérésre): a legjobb helyezésű használható gyűrű."""
    if mode not in ("pinned", "auto"):
        raise ValueError(f"ismeretlen gyűrű-mód: {mode}")
    ranked = rank_rings(tgt)
    good = [x for x in ranked if x["score"] > -math.inf]
    s, det = ring_score(tgt, pinned)
    same = [i for i, x in enumerate(good) if sorted(x["ring"]) == sorted(pinned)]
    rank = same[0] + 1 if same else None
    broken = s == -math.inf or rank is None
    info = dict(pinned_ring=list(pinned), pinned_score=s, pinned_detail=det, pinned_rank=rank, pinned_broken=broken, ring_mode=mode,
                n_usable_rings=len(good), best_ring=good[0]["ring"] if good else None, best_score=good[0]["score"] if good else None)
    if (broken or mode == "auto") and not good:
        raise RuntimeError("egyetlen használható 12 qubites gyűrű sincs a kalibráció szerint")
    if broken:
        print("\n!!! FIGYELMEZTETÉS: a rögzített gyűrűnek az aktuális kalibráció szerint HIBÁS qubitje vagy éle van. "
              f"A legjobb használható gyűrűt használom helyette: {good[0]['ring']} (pontszám {good[0]['score']:.3f}, "
              f"1/{len(good)}). A gyűrűn belüli elrendezés változatlan.\n")
    elif mode == "auto" and rank != 1:
        print(f"\n--ring auto: a rögzített gyűrű (helyezés {rank}/{len(good)}, pontszám {s:.3f}) helyett a legjobb helyezésűt "
              f"használom: {good[0]['ring']} (pontszám {good[0]['score']:.3f}). A gyűrűn belüli elrendezés változatlan.\n")
    if broken or (mode == "auto" and rank != 1):
        info.update(used_ring=list(good[0]["ring"]), used_score=good[0]["score"], used_detail=good[0]["detail"], used_rank=1, replaced=True)
        return list(good[0]["ring"]), info
    if rank > max(1, len(good) // 2):
        print(f"\nTájékoztatás: a rögzített gyűrű helyezése az aktuális kalibráción {rank}/{len(good)} (pontszám {s:.3f}; a legjobb: "
              f"{good[0]['ring']}, {good[0]['score']:.3f}). Nem hibás, ezért MEGTARTOM; a legjobb gyűrűhöz: --ring auto.\n")
    info.update(used_ring=list(pinned), used_score=s, used_detail=det, used_rank=rank, replaced=False)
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


def build_isa(backend, meta, circuits, ring_mode="pinned"):
    """A csomag áramkörei a (rögzített; ha az hibás, vagy --ring auto mellett: a legjobb) gyűrűre fordítva: 10 fordítómag,
    a legkevesebb CZ."""
    tgt = backend.target
    ring, info = pick_ring(tgt, meta["ring"], ring_mode)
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
          f"{info['used_rank']}/{info['n_usable_rings']} - csak tájékoztatás"
          f"{'; a RÖGZÍTETT GYŰRŰ LECSERÉLVE' if info['replaced'] else '; a rögzített gyűrű'})")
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


def confirm_submit(backend_name, info, budget, max_exec_s, assume_yes=False, ask=input):
    """Beküldés előtti összefoglaló és megerősítés. True: mehet. A felhasználónak az 'igen' szót kell begépelnie; minden
    más válasz (üres sor, EOF, nem interaktív futás) megszakítja a beküldést. assume_yes (--yes): kérdés nélkül."""
    print("\n=== BEKÜLDÉS ELŐTT ===")
    print(f"gép:                  {backend_name}")
    print(f"gyűrű:                {info['used_ring']}" + (" (NEM a rögzített gyűrű!)" if info["replaced"] else " (a rögzített gyűrű)")
          + f", helyezés {info['used_rank']}/{info['n_usable_rings']}, mód: {info['ring_mode']}")
    print(f"áramkörök:            {budget['n_circuits']} jobonként, 2 job (DD be / DD ki)")
    print(f"minták:               {budget['shots']} áramkörönként, összesen {budget['total_shots']}")
    print(f"QPU-idő BECSLÉS:      kb. {budget['est_pure_shot_time_per_job_s']:.1f} s jobonként, {budget['est_pure_shot_time_total_s']:.1f} s összesen "
          "(tiszta mintavételi idő; a ténylegesen elszámolt idő jellemzően 1,5-3x ennyi)")
    print(f"időkorlát jobonként:  {max_exec_s} s (max_execution_time; efölött az IBM megszakítja a jobot)")
    if budget["est_pure_shot_time_per_job_s"] > max_exec_s:
        print("\nNEM küldöm be: a becsült tiszta mintavételi idő önmagában meghaladja a jobonkénti időkorlátot, a jobot az IBM "
              "megszakítaná. Csökkentsd a mintaszámot (--shots) vagy emeld a korlátot (--max-exec-s).")
        return False
    if 3 * budget["est_pure_shot_time_per_job_s"] > max_exec_s:
        print("figyelem: a becslés háromszorosa meghaladja az időkorlátot; ha a job a korlát miatt megszakad, emeld: --max-exec-s")
    if assume_yes:
        print("--yes: megerősítés nélkül beküldöm.")
        return True
    try:
        ans = ask("A beküldés QPU-időt fogyaszt. Ha biztosan be akarod küldeni, írd be: igen > ")
    except EOFError:
        ans = ""
    if ans.strip().lower() != "igen":
        print("Megszakítva: semmit nem küldtem be.")
        return False
    return True


def set_options(sampler, dd, shots, max_exec_s=None):
    """A két job beállításai: twirling MINDKETTŐBEN be; DD az egyikben be (XpXm), a másikban ki; max_exec_s: jobonkénti
    végrehajtási időkorlát másodpercben (OptionsV2.max_execution_time, rendszeridő; None: nincs beállítva)."""
    if max_exec_s is not None:
        sampler.options.max_execution_time = int(max_exec_s)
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


def save_submission(run_dir, meta, isa, stats, info, backend, shots, jobs, max_exec_s=None):
    """ISA-áramkörök (QPY), elrendezés, kalibrációs pillanatkép, job-azonosítók: MÉG a beküldéskor elmentve."""
    from qiskit import qpy
    os.makedirs(run_dir, exist_ok=True)
    with open(os.path.join(run_dir, "isa_circuits.qpy"), "wb") as fh:
        qpy.dump(isa, fh)
    rec = dict(backend=getattr(backend, "name", str(backend)), created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               shots=shots, jobs=jobs, circuit_names=[c["name"] for c in meta["circuits"]], transpile=stats, region=info,
               layout=meta["layout"], physical_layout=info["physical_layout"],
               options=dict(twirling_gates=True, num_randomizations="auto", dd_sequence="XpXm", max_execution_time_s=max_exec_s,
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


def check_result_against_submission(meta, rec, job_entry, job_id, pub_shots, dd_from_job=None):
    """Az eredmény <-> áramkör párosítás a BEKÜLDÉSKOR mentett sorrend szerint történik (az i. pub az i. áramkör); itt
    ellenőrizzük, hogy ez a párosítás érvényes. RuntimeError, ha nem:
      - a mentett áramkörnév-sorrend megegyezik-e a csomag (package_meta.json) mostani sorrendjével,
      - az eredményben ugyanannyi pub van-e, mint ahány áramkört beküldtünk,
      - minden pub mintaszáma megegyezik-e a beküldött mintaszámmal,
      - a job a mentés szerint várt DD-beállítású-e (a job saját beállításaihoz képest, ha azok elérhetők).
    rec / job_entry: a submission.json és benne a job bejegyzése (None, ha nincs mentett beküldés: akkor csak a darabszám
    ellenőrizhető a csomaghoz képest). Vissza: a job DD-beállítása."""
    names = [c["name"] for c in meta["circuits"]]
    if rec is not None:
        if list(rec.get("circuit_names", [])) != names:
            raise RuntimeError(f"a {job_id} job beküldésekor mentett áramkörsorrend nem egyezik a csomag mostani sorrendjével "
                               "(a csomag a beküldés óta megváltozott?) - az eredmények nem párosíthatók biztonsággal")
        if job_entry is None or job_entry.get("job_id") != job_id:
            raise RuntimeError(f"a {job_id} job nem szerepel a beküldési jegyzőkönyvben")
    if len(pub_shots) != len(names):
        raise RuntimeError(f"a {job_id} job eredményében {len(pub_shots)} áramkör van, a beküldött {len(names)} helyett")
    if rec is not None and rec.get("shots") is not None:
        bad = [(n_, s_) for n_, s_ in zip(names, pub_shots) if int(s_) != int(rec["shots"])]
        if bad:
            raise RuntimeError(f"a {job_id} job mintaszáma eltér a beküldöttől ({rec['shots']}): {bad[:3]}")
    dd = job_entry.get("dd") if job_entry else None
    if dd is not None and dd_from_job is not None and bool(dd_from_job) != bool(dd):
        raise RuntimeError(f"a {job_id} job DD-beállítása a job szerint {'be' if dd_from_job else 'ki'}, a beküldési jegyzőkönyv "
                           f"szerint {'be' if dd else 'ki'} - a job-azonosító nem a várt DD-változathoz tartozik")
    return dd if dd is not None else dd_from_job


def evaluate_job(meta, result, job_id, dd, run_dir, extra=None, rec=None, job_entry=None, dd_from_job=None):
    """Nyers counts mentése + mérőszámok egy job eredményéből (a párosítás ellenőrzése után)."""
    os.makedirs(run_dir, exist_ok=True)
    all_counts = [pub_counts(pub) for pub in result]
    dd_chk = check_result_against_submission(meta, rec, job_entry, job_id, [sum(c.values()) for c in all_counts], dd_from_job)
    dd = dd if dd is not None else dd_chk
    raw, per = [], []
    for c, counts in zip(meta["circuits"], all_counts):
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
        dd_from_job = None
        if run_dir is None:
            run_dir = os.path.join(HERE, "runs", "fetch_" + jid)
            print(f"figyelem: a {jid} jobhoz nincs mentett submission.json; az ISA-áramköröket és a kalibrációt a jobból próbálom menteni. "
                  "Az eredmény <-> áramkör párosítás ekkor a csomag mostani sorrendjét FELTÉTELEZI (csak a darabszám ellenőrizhető).")
        os.makedirs(run_dir, exist_ok=True)
        extra = {}
        try:                                    # a job saját adatai: ISA-áramkörök, beállítások, kalibráció a futás idejéről
            inputs = job.inputs
            extra["job_options"] = inputs.get("options")
            dde = ((inputs.get("options") or {}).get("dynamical_decoupling") or {}).get("enable")
            dd_from_job = None if dde is None else bool(dde)
            extra["dd_from_job_options"] = dd_from_job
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
        evaluate_job(meta, job.result(), jid, dd, run_dir, extra, rec=rec, job_entry=j, dd_from_job=dd_from_job)


def local_sim(meta, circuits, shots, ring_mode="pinned", max_exec_s=MAX_EXEC_S):
    """Fiók nélkül: a teljes út (fordítás -> két 'job' -> mentés -> ellenőrzés -> mérőszámok) a helyi SamplerV2(FakeKingston)
    szimulátoron. A helyi mód a DD, a twirling és az időkorlát beállítását figyelmen kívül hagyja (a két job itt csak a
    kódút próbája)."""
    import warnings
    from qiskit_ibm_runtime import SamplerV2
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    backend = FakeKingston()
    isa, stats, info = build_isa(backend, meta, circuits, ring_mode)
    print_budget(meta, stats, info, shots, "FakeKingston (helyi szimulátor)")
    run_dir = os.path.join(HERE, "runs", "local_" + time.strftime("%Y%m%d_%H%M%S"))
    jobs, results = [], []
    for dd in (True, False):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sampler = SamplerV2(mode=backend)
            set_options(sampler, dd, shots, max_exec_s)
            assert sampler.options.max_execution_time == int(max_exec_s) and bool(sampler.options.dynamical_decoupling.enable) == dd
            job = sampler.run([(t,) for t in isa], shots=shots)
        jid = f"local-dd{int(dd)}"
        jobs.append(dict(job_id=jid, dd=dd))
        results.append((jid, dd, job.result()))
    rec = save_submission(run_dir, meta, isa, stats, info, backend, shots, jobs, max_exec_s)
    return [evaluate_job(meta, res, jid, None, run_dir, dict(note="helyi szimuláció, nem valódi hardver"), rec=rec,
                         job_entry=next(j for j in rec["jobs"] if j["job_id"] == jid), dd_from_job=dd)
            for jid, dd, res in results], run_dir


def selftest():
    """Önellenőrzés fiók nélkül: (1) kézzel összerakott counts, (2) zajmentes Aer-minták az ideális értékekhez képest,
    (3) helyi SamplerV2(FakeKingston) a teljes úton, (4) gyűrűválasztás, (5) a beküldés megerősítése, (6) a --fetch ellenőrzései."""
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

    # 4. gyűrűválasztás: determinisztikus (a rögzített marad), hibás elemnél vált, --ring auto a legjobbat adja
    import contextlib
    import copy
    import io
    from qiskit.transpiler import InstructionProperties
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    tgt = FakeKingston().target

    def silent(f, *a):
        with contextlib.redirect_stdout(io.StringIO()):
            return f(*a)
    ranked = [x for x in rank_rings(tgt) if x["score"] > -math.inf]
    worst = ranked[-1]["ring"]
    r1, i1 = silent(pick_ring, tgt, meta["ring"])
    r2, i2 = silent(pick_ring, tgt, worst)                      # a legrosszabb, de nem hibás gyűrű: MARAD
    r3, i3 = silent(pick_ring, tgt, worst, "auto")              # kérésre: a legjobb
    assert r1 == list(meta["ring"]) and not i1["replaced"]
    assert r2 == list(worst) and not i2["replaced"] and i2["used_rank"] == len(ranked)
    assert r3 == ranked[0]["ring"] and i3["replaced"] and i3["used_rank"] == 1
    tb = copy.deepcopy(tgt)
    a_, b_ = meta["ring"][0], meta["ring"][1]
    n_upd = 0
    for qa in ((a_, b_), (b_, a_)):
        if qa in tb["cz"]:
            tb.update_instruction_properties("cz", qa, InstructionProperties(duration=tb["cz"][qa].duration, error=1.0))
            n_upd += 1
    assert n_upd >= 1
    r4, i4 = silent(pick_ring, tb, meta["ring"])                # hibás él a rögzített gyűrűn: vált
    assert i4["replaced"] and i4["pinned_broken"] and sorted(r4) != sorted(meta["ring"])
    assert silent(pick_ring, tgt, meta["ring"])[0] == r1        # kétszer ugyanaz (dry run == submit)
    print(f"selftest 4 OK: gyűrűválasztás: a rögzített marad (a legrosszabb helyezésű, {len(ranked)}/{len(ranked)}, is), "
          "hibás élnél a legjobbra vált, --ring auto a legjobbat adja")

    # 5. beküldés előtti megerősítés: csak az 'igen' enged tovább; --yes kihagyja; időkorlát fölötti becslésnél megáll
    budget = dict(n_circuits=30, shots=2048, total_shots=122880, est_pure_shot_time_per_job_s=16.3, est_pure_shot_time_total_s=32.6)

    def eof(_):
        raise EOFError
    assert silent(confirm_submit, "teszt", i1, budget, MAX_EXEC_S, False, lambda _: "igen") is True
    assert silent(confirm_submit, "teszt", i1, budget, MAX_EXEC_S, False, lambda _: " IGEN ") is True
    for ans in ("", "i", "yes", "nem", "y"):
        assert silent(confirm_submit, "teszt", i1, budget, MAX_EXEC_S, False, lambda _, a=ans: a) is False
    assert silent(confirm_submit, "teszt", i1, budget, MAX_EXEC_S, False, eof) is False
    assert silent(confirm_submit, "teszt", i1, budget, MAX_EXEC_S, True, eof) is True
    assert silent(confirm_submit, "teszt", i1, dict(budget, est_pure_shot_time_per_job_s=500.0), MAX_EXEC_S, True, eof) is False
    print("selftest 5 OK: a --submit megerősítése: csak az 'igen' válasz küld; üres / EOF / más válasz megszakít; --yes kihagyja; "
          "az időkorlátnál hosszabb becslésnél nem küld")

    # 6. --fetch ellenőrzései: darabszám, mintaszám, áramkörsorrend, DD-címke
    names = [c["name"] for c in sub["circuits"]]
    rec = dict(circuit_names=names, shots=512, jobs=[dict(job_id="A", dd=True), dict(job_id="B", dd=False)])
    ok = [512] * len(names)
    assert check_result_against_submission(sub, rec, rec["jobs"][0], "A", ok, True) is True
    assert check_result_against_submission(sub, rec, rec["jobs"][1], "B", ok, None) is False
    assert check_result_against_submission(sub, None, None, "X", ok, False) is False

    def fails(*a):
        try:
            check_result_against_submission(*a)
        except RuntimeError:
            return True
        return False
    assert fails(sub, rec, rec["jobs"][0], "A", ok[:-1], True)                                # kevesebb pub
    assert fails(sub, rec, rec["jobs"][0], "A", [512] * (len(names) - 1) + [511], True)       # eltérő mintaszám
    assert fails(sub, rec, rec["jobs"][0], "A", ok, False)                                    # a job DD-je nem a várt
    assert fails(sub, rec, rec["jobs"][1], "A", ok, True)                                     # másik job bejegyzése
    assert fails(sub, dict(rec, circuit_names=names[::-1]), rec["jobs"][0], "A", ok, True)    # megváltozott sorrend
    assert fails(sub, None, None, "X", ok[:-1], None)
    print("selftest 6 OK: --fetch ellenőrzések: áramkör- és mintaszám, mentett sorrend, DD-címke (hibás esetben megáll)")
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
    ap.add_argument("--yes", action="store_true", help="--submit: ne kérjen megerősítést (alapértelmezés: be kell gépelni, hogy 'igen')")
    ap.add_argument("--ring", choices=("pinned", "auto"), default="pinned",
                    help="pinned (alapértelmezés): a rögzített gyűrű, csak hibás elem esetén vált; auto: a legjobb helyezésű gyűrű az aktuális kalibráción")
    ap.add_argument("--max-exec-s", type=int, default=MAX_EXEC_S, help=f"jobonkénti végrehajtási időkorlát másodpercben (alapértelmezés {MAX_EXEC_S})")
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
        local_sim(meta, circuits, shots, args.ring, args.max_exec_s)
        return
    if not (args.submit or args.real_dryrun):
        from qiskit_ibm_runtime.fake_provider import FakeKingston     # helyi modell, fiók nem kell
        backend = FakeKingston()
        isa, stats, info = build_isa(backend, meta, circuits, args.ring)
        print_budget(meta, stats, info, shots, "FakeKingston (helyi modell, SZÁRAZ FUTÁS)")
        print(f"Jobonkénti végrehajtási időkorlát beküldéskor: {args.max_exec_s} s (max_execution_time).")
        print("\nSemmit nem küldtem be. Valódi gépre fordítás beküldés nélkül: --real-dryrun; tényleges beküldés: --submit "
              "(megerősítést kér: 'igen')")
        return
    from qiskit_ibm_runtime import QiskitRuntimeService
    service = QiskitRuntimeService()            # a mentett fiókból / környezeti változókból tölt; token nincs a fájlban
    backend = service.backend(BACKEND)
    isa, stats, info = build_isa(backend, meta, circuits, args.ring)
    budget = print_budget(meta, stats, info, shots, backend.name + " (VALÓDI kalibráció)")
    if not args.submit:
        print("\n--real-dryrun: semmit nem küldtem be. Tényleges beküldés: python run_ibm_v3.py --submit"
              + (" --ring auto" if args.ring == "auto" else ""))
        return
    if not confirm_submit(backend.name, info, budget, args.max_exec_s, assume_yes=args.yes):
        return
    from qiskit_ibm_runtime import SamplerV2
    jobs = []
    run_dir = os.path.join(HERE, "runs", "submit_" + time.strftime("%Y%m%d_%H%M%S"))
    for dd in (True, False):
        sampler = SamplerV2(mode=backend)       # job mód
        set_options(sampler, dd, shots, args.max_exec_s)
        job = sampler.run([(t,) for t in isa], shots=shots)
        jobs.append(dict(job_id=job.job_id(), dd=dd))
        print(f"JOB (DD {'be' if dd else 'ki'}):", job.job_id())
        save_submission(run_dir, meta, isa, stats, info, backend, shots, jobs, args.max_exec_s)   # minden job után mentünk
    print("beküldési jegyzőkönyv (ISA QPY, elrendezés, kalibráció, job-azonosítók):", run_dir)
    print("eredmények letöltése:  python run_ibm_v3.py --fetch " + " ".join(j["job_id"] for j in jobs))


if __name__ == "__main__":
    main()
