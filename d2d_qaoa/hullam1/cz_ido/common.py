"""Kozos segedek a CZ/ido koltsegvetes szkriptekhez. Csak helyi fordites; semmit nem kuld be."""
import os, sys, json, math
import numpy as np
PROJ = r"C:\Users\Laszlo\kvantum-onlab\d2d_qaoa"
sys.path.insert(0, PROJ)
os.chdir(PROJ)
import d2d_qaoa as D, d2d_v2 as V, d2d_v3 as W3, d2d_hw as H
OUT = os.path.join(PROJ, "results_v3")
META = json.load(open(os.path.join(PROJ, "results_hw6", "hw", "package_meta.json")))
RING = META["regions"]["ring12"]["qubits"]
LAYOUT = META["regions"]["ring12"]["layout"]
SEEDS = W3.HW_SEEDS
FAKE = H.get_fake()
TGT = FAKE.target
TGT12 = W3.ring_target(TGT, RING)
DT = TGT.dt
IDATA = W3.load_instances(OUT)
TESTS = W3.insts_of(IDATA, (4, 2), "test")
FR = W3.ramp_entry(OUT, "cp_seq", 3)

def inst_by_seed(seed):
    for d in TESTS:
        if d["seed"] == seed: return d
    raise KeyError(seed)

def model_of(seed):
    return D.build_model(V.inst_from_json(inst_by_seed(seed)), "cp")

def xr(r=3):
    e = W3.ramp_entry(OUT, "cp_seq", r)
    return W3.ramp(e["dg"], e["db"], r)

def sched_duration_s(t12):
    full = W3.embed(t12, RING, TGT.num_qubits)
    return H.circuit_duration_s(full)

def schedule12(t12):
    """ALAP, dd=False; returns scheduled 12q-local circuit via full device embedding (padded delays)."""
    full = W3.embed(t12, RING, TGT.num_qubits)
    return H.schedule(full, dd=False)

def idle_per_qubit(t12):
    """Idle time (us) per ring position: total scheduled duration minus busy time (gates), for each of the 12 qubits.
    Measurement excluded (circuit without measurement)."""
    s = schedule12(t12)
    dur = s.duration
    busy = {}
    delay = {}
    for ci in s.data:
        q = s.find_bit(ci.qubits[0]).index
        d = TGT.operation_names and 0
    tot = {}
    for ci in s.data:
        nm = ci.operation.name
        for qb in ci.qubits:
            q = s.find_bit(qb).index
            dd_ = ci.operation.duration if ci.operation.duration is not None else 0
            if nm == "delay": delay[q] = delay.get(q, 0) + dd_
            else: busy[q] = busy.get(q, 0) + dd_
    return s.duration, busy, delay
