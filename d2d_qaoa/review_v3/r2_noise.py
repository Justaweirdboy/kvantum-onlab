"""Does the H3' noisy simulation really contain idle (delay) T1/T2 noise, DD pulses and readout error?"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "8"
import ctypes, json, math, sys, time, warnings
warnings.simplefilter("ignore")
import numpy as np
if os.name == "nt":
    k = ctypes.windll.kernel32; k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000)
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
from qiskit import QuantumCircuit, qpy
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime.fake_provider import FakeKingston
import d2d_hw as H      # only H.schedule (the function under test)

fb = FakeKingston(); tgt = fb.target
sim = AerSimulator.from_backend(fb, method="density_matrix", max_parallel_threads=8)
nm = sim.options.noise_model
print("noise model:", type(nm).__name__, "| noise instructions:", nm.noise_instructions)
print("  custom noise passes:", [type(p).__name__ for p in getattr(nm, "_custom_noise_passes", [])])
print("  readout errors on", len(nm._local_readout_errors), "qubits; qubit 51 readout matrix:", np.round(nm._local_readout_errors[(51,)].probabilities, 4).tolist())
q = 51
t1, t2 = tgt.qubit_properties[q].t1, tgt.qubit_properties[q].t2
print(f"qubit {q}: T1={t1*1e6:.1f} us T2={t2*1e6:.1f} us dt={tgt.dt*1e9:.3f} ns")
for T in (0.0, 50e-6, 200e-6):
    ndt = int(round(T / tgt.dt / 16) * 16)
    a = QuantumCircuit(156, 1); a.x(q)
    if ndt: a.delay(ndt, q, unit="dt")
    a.measure(q, 0)
    b = QuantumCircuit(156, 1); b.sx(q)
    if ndt: b.delay(ndt, q, unit="dt")
    b.sx(q); b.measure(q, 0)      # sx . sx = X: without dephasing P(1) ~ 1
    ra = sim.run(a, shots=200000, seed_simulator=1).result().get_counts()
    rb = sim.run(b, shots=200000, seed_simulator=1).result().get_counts()
    print(f"  delay {T*1e6:5.0f} us: X-delay-measure P(1)={ra.get('1',0)/200000:.4f} (exp(-T/T1)={math.exp(-T/t1):.4f}) | "
          f"sx-delay-sx P(1)={rb.get('1',0)/200000:.4f} (0.5(1+exp(-T/T2))={0.5*(1+math.exp(-T/t2)):.4f})")
sys.stdout.flush()

# --- the real thing: one packaged ISA circuit
meta = json.load(open(os.path.join(ROOT, "results_v3", "hw", "package_meta.json"), encoding="utf-8"))
rows = json.load(open(os.path.join(ROOT, "results_v3", "hw_noisy_part0.json"), encoding="utf-8"))["rows"]
name = "cp_seq_r3_seed1013"
with open(os.path.join(ROOT, "results_v3", "hw", "qpy", f"isa_fake_kingston_{name}.qpy"), "rb") as fh:
    isa = qpy.load(fh)[0]
inst = meta["instances"]["1013"]
p, m = inst["p"], inst["m"]; s = m + 1
b_, g_ = np.array(inst["beta"]), np.array(inst["gamma"])
def metr(counts):
    S = nf = no = 0
    for key, n in counts.items():
        bits = [int(c) for c in key[::-1]]
        regs = [bits[k*s:(k+1)*s] for k in range(p)]
        S += n
        if all(sum(r) == 1 for r in regs):
            a = [r.index(1) for r in regs]; nf += n
            c = sum(g_[k] if a[k] == m else sum(b_[k, l, a[k]] for l in range(p) if l != k and a[l] == a[k]) for k in range(p))
            no += n * (abs(c - inst["opt"]) < 1e-9)
    return nf / S, no / S
def ops(c):
    o = c.count_ops(); d = [ci.operation.duration for ci in c.data if ci.operation.name == "delay"]
    return dict(cz=o.get("cz", 0), x=o.get("x", 0), sx=o.get("sx", 0), delays=len(d), total_delay_us=round(sum(d) * tgt.dt * 1e6, 1),
                units={ci.operation.unit for ci in c.data if ci.operation.name == "delay"})
print("ISA (unscheduled):", ops(isa))
for label, circ, key in (("ALAP + DD", H.schedule(isa, dd=True), True), ("ALAP, no DD", H.schedule(isa, dd=False), False), ("NO scheduling (no delays)", isa, None)):
    row = next((x for x in rows if x["seed"] == 1013 and x["config"] == "cp_seq" and x["r"] == 3 and x["dd"] == key and x["ring_tag"] == "pinned"), None) if key is not None else None
    sd = row["seed_simulator"] if row else 4242
    t0 = time.time()
    cnt = sim.run(circ, shots=4096, seed_simulator=sd).result().get_counts()
    f, po = metr(cnt)
    print(f"{label:28s} {ops(circ)}\n    -> feasible {f:.4f} P(opt) {po:.4f}" + (f" | v3 JSON: feasible {row['feasible_raw']:.4f} P(opt) {row['p_opt_raw']:.4f}" if row else "") + f" [{time.time()-t0:.0f}s]")
    sys.stdout.flush()
# same, without readout error, to see how much of the feasibility loss is readout
from qiskit_aer.noise import NoiseModel
nm2 = NoiseModel.from_backend(fb, readout_error=False)
sim2 = AerSimulator(method="density_matrix", noise_model=nm2, max_parallel_threads=8, basis_gates=nm2.basis_gates)
cnt = sim2.run(H.schedule(isa, dd=False), shots=4096, seed_simulator=7).result().get_counts()
print("ALAP, no DD, readout error OFF -> feasible %.4f P(opt) %.4f" % metr(cnt))
