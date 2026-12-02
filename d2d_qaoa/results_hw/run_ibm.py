#!/usr/bin/env python
"""run_ibm.py: a d2d_hw.py által előkészített áramkörök beküldése az IBM valódi ibm_kingston gépére, majd az
eredmények kiértékelése. EZT A FÁJLT TE FUTTATOD; a d2d_hw.py semmit nem küldött be és nem is jelentkezett be sehova.

=== Az IBM-fiók egyszeri elmentése (a token NEM kerül ebbe a fájlba) ===
1) Az IBM Quantum Platformon (https://quantum.cloud.ibm.com) másold ki az API-kulcsodat és a példányod (instance)
   CRN-jét.
2) Egyszer futtasd le egy Python-konzolban (a kulcs a ~/.qiskit/qiskit-ibm.json fájlba kerül):
       from qiskit_ibm_runtime import QiskitRuntimeService
       QiskitRuntimeService.save_account(channel="ibm_quantum_platform", token="<API-KULCS>",
                                         instance="<CRN>", set_as_default=True, overwrite=True)
   Ezután ez a szkript a QiskitRuntimeService() hívással automatikusan betölti. Alternatíva: az
   QISKIT_IBM_TOKEN és QISKIT_IBM_INSTANCE környezeti változók beállítása.
3) A hívások költségeket / QPU-időt használnak a példányod keretéből; előbb nézd meg a keretedet.

=== Használat ===
    python run_ibm.py                 # csak az átfordítás és a statisztika, NEM küld be semmit (alapértelmezés)
    python run_ibm.py --submit        # átfordítás a valódi ibm_kingston-ra és EGY SamplerV2 job beküldése (QPU-időt használ!)
    python run_ibm.py --fetch JOB_ID  # a counts letöltése és a mérőszámok (mint a d2d_hw.py H3 részében)

Beállítások a küldéskor: dinamikus szétcsatolás (DD, XpXm) és kapu-twirling bekapcsolva, 4096 minta áramköronként.
"""
import argparse
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BACKEND = "ibm_kingston"
SHOTS = 4096
SEED_TRANSPILER = 42


def load_package():
    from qiskit import qpy
    with open(os.path.join(HERE, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    circuits = []
    for c in meta["circuits"]:
        with open(os.path.join(HERE, "qpy", c["logical_file"]), "rb") as fh:
            circuits.append(qpy.load(fh)[0])
    return meta, circuits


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
    """Bitstring (Qiskit little-endian: rightmost char = qubit 0); qubit k*(m+1)+j is 'pair k uses option j'."""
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
    return dict(feasible_raw=nf / S, p_opt_raw=nopt / S, p_opt_post=(nopt / nf) if nf else None,
                rel_excess_post=(excess / nf) if nf else None, shots_per_feasible=(S / nf) if nf else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", metavar="JOB_ID")
    ap.add_argument("--submit", action="store_true", help="tényleges beküldés; enélkül csak átfordít")
    args = ap.parse_args()
    from qiskit_ibm_runtime import QiskitRuntimeService
    meta, circuits = load_package()
    service = QiskitRuntimeService()          # a mentett fiókból / környezeti változókból tölt, token nincs a fájlban
    if args.fetch:
        result = service.job(args.fetch).result()
        by_key = {}
        for c, pub in zip(meta["circuits"], result):
            counts = pub.data.meas.get_counts()
            mt = metrics_from_counts(meta["instances"][str(c["seed"])], counts)
            by_key.setdefault((c["variant"], c["r"]), []).append(mt)
            print(c["name"], {k: (round(v, 4) if v is not None else None) for k, v in mt.items()})
        print("\n=== átlag a példányokon (változat, r) ===")
        for (variant, r), lst in sorted(by_key.items()):
            avg = {k: np.mean([x[k] for x in lst if x[k] is not None]) for k in lst[0]}
            print(variant, "r =", r, {k: round(float(v), 4) for k, v in avg.items()})
        return
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    backend = service.backend(BACKEND)
    pm = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=SEED_TRANSPILER)
    isa = pm.run(circuits)        # újrafordítás a VALÓDI ibm_kingston aktuális kalibrációjára
    for c, t in zip(meta["circuits"], isa):
        print(c["name"], "CZ:", t.count_ops().get("cz", 0), "mélység:", t.depth())
    if not args.submit:
        print("\nNem küldtem be semmit. A tényleges beküldéshez: python run_ibm.py --submit")
        return
    from qiskit_ibm_runtime import SamplerV2
    # Job mód: egyetlen job mind a 15 áramkörrel; minden csomagban (az ingyenes Open Planben is) elérhető.
    sampler = SamplerV2(mode=backend)
    sampler.options.default_shots = SHOTS
    sampler.options.dynamical_decoupling.enable = True
    sampler.options.dynamical_decoupling.sequence_type = "XpXm"
    sampler.options.twirling.enable_gates = True
    sampler.options.twirling.num_randomizations = "auto"
    job = sampler.run([(t,) for t in isa], shots=SHOTS)
    print("JOB ID:", job.job_id())
    print("A counts letöltése később:  python run_ibm.py --fetch", job.job_id())


if __name__ == "__main__":
    main()
