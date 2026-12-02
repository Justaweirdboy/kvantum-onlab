"""Transpile-only cost counts for the proposed experiments (no simulation, no network):
 (a) fractional RZZ on the pinned Kingston ring, (b) 15 qubits on Kingston, (c) IQM Garnet square lattice (edge list typed
 from memory of the published 20-qubit layout - verify against the vendor's coupling map before relying on it).
"""
import json, os, sys, time, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "4"
os.environ.setdefault("RAYON_NUM_THREADS", "4")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); OUT = os.path.join(ROOT, "results_v3")
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(OUT, "hw"))
import numpy as np
import d2d_v3 as V3, d2d_hw as H, d2d_v2 as V, d2d_qaoa as D
import run_ibm_v3 as R
V3.set_low_priority()
from qiskit.circuit import Parameter
from qiskit.circuit.library import RZZGate
from qiskit.transpiler import CouplingMap, InstructionProperties
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
warnings.simplefilter("ignore")
res = {}
def say(*a):
    print(*a, flush=True)
def n2q(t):
    ops = t.count_ops(); return {k: int(ops.get(k, 0)) for k in ("cz", "rzz") if ops.get(k, 0)}
def circ(inst, method, r, lam=None, m2ramp=True):
    e = V3.ramp_entry(OUT, method, r)
    mdl = D.build_model(inst, "penalty", lam=V3.lam_value(inst, e["lam_name"])) if method == "pen" else D.build_model(inst, "cp")
    return V3.with_measure(V3.v3_circuit(mdl, V3.ramp(e["dg"], e["db"], r), method))

idata = V3.load_instances(OUT)
inst12 = V.inst_from_json(next(i for i in V3.insts_of(idata, (4, 2), "test") if i["seed"] == 1013))
lay = V3.hw_setup(OUT); fake = H.get_fake(); tgt = fake.target
tgt12 = R.ring_target(tgt, lay["ring"])

# (a) fractional gates: same ring target + rzz(theta) on every ring edge
t0 = time.time()
tgt12f = R.ring_target(tgt, lay["ring"])
tgt12f.add_instruction(RZZGate(Parameter("t")), {q: InstructionProperties(duration=p.duration, error=p.error) for q, p in tgt12["cz"].items()})
for method, r in (("cp_seq", 3), ("cp_seq", 4), ("pen", 6)):
    qc = circ(inst12, method, r)
    row = {}
    for tag, T in (("cz_only", tgt12), ("cz+rzz", tgt12f)):
        best = None
        for s in range(5):
            t = generate_preset_pass_manager(optimization_level=3, target=T, initial_layout=list(lay["layout"]), seed_transpiler=s).run(qc)
            c = n2q(t); tot = sum(c.values())
            if best is None or tot < best[0]:
                best = (tot, c, int(t.depth(lambda x: x.operation.num_qubits == 2)), sum(v for k, v in t.count_ops().items() if k in ("sx", "x")))
        row[tag] = dict(total_2q=best[0], by_gate=best[1], depth_2q=best[2], n_sx_x=best[3])
    res[f"a|{method}|{r}"] = row; say("(a)", method, r, row)
say(f"(a) done {time.time()-t0:.0f}s")

# (b) 15 and 18 qubits on Kingston, free layout (no 15-ring exists on heavy-hex; line / region chosen by the transpiler)
t0 = time.time()
for size in ((4, 2), (5, 2), (6, 2)):
    inst = V.inst_from_json(V3.insts_of(idata, size, "test", 1)[0])
    for method, r in (("cp_seq", 2), ("cp_seq", 3), ("pen", 6)):
        if size == (6, 2) and method == "pen": continue
        qc = circ(inst, method, r)
        czs, durs = [], []
        for s in range(4):
            t = generate_preset_pass_manager(optimization_level=3, backend=fake, seed_transpiler=s).run(qc)
            czs.append(int(t.count_ops().get("cz", 0))); durs.append(float(t.estimate_duration(tgt, unit="s")))
        k = int(np.argmin(czs)); res[f"b|{size}|{method}|{r}"] = dict(cz_min=czs[k], cz_all=czs, duration_us=durs[k] * 1e6)
        say("(b)", size, method, r, res[f"b|{size}|{method}|{r}"])
say(f"(b) done {time.time()-t0:.0f}s")

# (c) IQM Garnet (20 qubits, square lattice). Edges 1-based QB indices.
G = [(1,2),(1,4),(2,5),(3,4),(3,8),(4,5),(4,9),(5,6),(5,10),(6,7),(6,11),(7,12),(8,9),(8,13),(9,10),(9,14),(10,11),(10,15),
     (11,12),(11,16),(12,17),(13,14),(14,15),(14,18),(15,16),(15,19),(16,17),(16,20),(18,19),(19,20)]
cm = CouplingMap([(a - 1, b - 1) for a, b in G] + [(b - 1, a - 1) for a, b in G])
t0 = time.time()
def count(qc, backend=None, seeds=4):
    out = []
    for s in range(seeds):
        pm = (generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=s) if backend is not None else
              generate_preset_pass_manager(optimization_level=3, coupling_map=cm, basis_gates=["cz", "rz", "sx", "x"], seed_transpiler=s))
        out.append(int(pm.run(qc).count_ops().get("cz", 0)))
    return min(out), out
for (p, m), seed in (((4, 2), 1013), ((3, 3), 1), ((4, 3), 1), ((5, 3), 1)):
    inst = inst12 if (p, m) == (4, 2) else V.make_instance_v2(p, m, seed)
    for method in (("cp_seq", "cp_exact") if m == 2 else ("cp_seq",)):
        qc = circ(inst, method, 3)
        g = count(qc); k = count(qc, fake)
        res[f"c|{(p,m)}|{method}|3"] = dict(n_qubits=p * (m + 1), garnet_cz=g[0], garnet_all=g[1], kingston_free_cz=k[0], kingston_all=k[1],
                                            logical_2q=int(sum(v for kk, v in qc.count_ops().items() if kk in ("rzz", "rxx", "ryy", "cx", "cry"))))
        say("(c)", (p, m), method, res[f"c|{(p,m)}|{method}|3"])
say(f"(c) done {time.time()-t0:.0f}s")
json.dump(res, open(os.path.join(HERE, "cost_counts.json"), "w"), indent=1)
