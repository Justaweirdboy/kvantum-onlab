"""Scheduled noisy simulation of the SUBMITTED ISA circuits with the noise model rebuilt from the calibration that was
stored with the job (CZ / sx / x errors, T1, T2, asymmetric readout on the 12 ring qubits), to see how much of the
hardware-vs-simulation gap is only 'FakeKingston snapshot != calibration of the day'. Local only; <= 4 threads.
Usage: python sim_realcal.py [fake|real] ; writes sim_realcal_<mode>.json
"""
import json, os, sys, time, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "4"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "results_v3", "hw"))
import numpy as np
import d2d_v3 as V3
import d2d_hw as H
import run_ibm_v3 as R
V3.set_low_priority()
from qiskit import qpy
from qiskit.transpiler import InstructionProperties
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, ReadoutError

mode = sys.argv[1] if len(sys.argv) > 1 else "real"
RUN = os.path.join(ROOT, "results_v3", "hw", "runs", "submit_20261118_162738")
sub = json.load(open(os.path.join(RUN, "submission.json"), encoding="utf-8"))
res = json.load(open(os.path.join(RUN, "result_dbus7qlarooc73fki3fg.json"), encoding="utf-8"))
meta = json.load(open(os.path.join(ROOT, "results_v3", "hw", "package_meta.json"), encoding="utf-8"))
isa = qpy.load(open(os.path.join(RUN, "isa_circuits.qpy"), "rb"))
names = sub["circuit_names"]; ring = sub["region"]["used_ring"]
fake = H.get_fake(); tgt = fake.target
cal = res["calibration_at_job_time"]
ro = {}
if mode == "real":
    for q in ring:
        P = {p["name"]: p["value"] for p in cal["qubits"][q]}
        qp = tgt.qubit_properties[q]; qp.t1 = P["T1"] * 1e-6; qp.t2 = min(P["T2"] * 1e-6, 2 * P["T1"] * 1e-6)
        tgt.update_instruction_properties("measure", (q,), InstructionProperties(duration=tgt["measure"][(q,)].duration, error=P["readout_error"]))
        ro[q] = (P["prob_meas1_prep0"], P["prob_meas0_prep1"])
    n_upd = 0
    for g in cal["gates"]:
        qs = tuple(g["qubits"])
        if not all(q in ring for q in qs) or g["gate"] not in ("cz", "sx", "x"):
            continue
        e = next(p["value"] for p in g["parameters"] if p["name"] == "gate_error")
        if qs in tgt[g["gate"]]:
            tgt.update_instruction_properties(g["gate"], qs, InstructionProperties(duration=tgt[g["gate"]][qs].duration, error=e)); n_upd += 1
    print("updated gate entries:", n_upd, flush=True)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    nm = NoiseModel.from_backend(fake)
    for q, (p01, p10) in ro.items():
        nm.add_readout_error(ReadoutError([[1 - p01, p01], [p10, 1 - p10]]), [q], warnings=False)
sim = AerSimulator(method="density_matrix", noise_model=nm, max_parallel_threads=4)
todo = [("cp_seq_r3_seed1013", False), ("cp_seq_r3_seed1016", False), ("w_only_r0_seed1013", False), ("gamma0_cp_seq_r1_seed1013", False),
        ("cp_seq_r4_seed1013", False), ("cp_seq_r3_seed1013", True), ("gamma0_cp_seq_r1_seed1013", True)]
if mode == "fake":
    todo = todo[:1]
rows = []
for nme, dd in todo:
    k = names.index(nme); c = meta["circuits"][k]
    circ = H.schedule(isa[k], dd=dd)
    nx = sum(1 for ci in circ.data if ci.operation.name == "x") - sum(1 for ci in isa[k].data if ci.operation.name == "x")
    t0 = time.time()
    counts = sim.run(circ, shots=20000, seed_simulator=11).result().get_counts()
    mt = R.metrics_from_counts(meta["instances"][str(c["seed"])], counts)
    hw = next(x["metrics"] for x in json.load(open(os.path.join(RUN, "result_%s.json" % ("dbus7qff8rhs73bmt1rg" if dd else "dbus7qlarooc73fki3fg")), encoding="utf-8"))["circuits"] if x["name"] == nme)
    row = dict(name=nme, dd=dd, mode=mode, dd_x_pulses=nx, sim_feasible=mt["feasible_raw"], sim_p_opt_raw=mt["p_opt_raw"], sim_p_opt_post=mt["p_opt_post"],
               hw_feasible=hw["feasible_raw"], hw_p_opt_raw=hw["p_opt_raw"], hw_p_opt_post=hw["p_opt_post"], sim_time=time.time() - t0)
    rows.append(row)
    print(json.dumps(row), flush=True)
    json.dump(rows, open(os.path.join(HERE, f"sim_realcal_{mode}.json"), "w"), indent=1)
