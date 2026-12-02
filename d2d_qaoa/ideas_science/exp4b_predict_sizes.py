"""Feasibility check 4b: use the noise model fitted in exp4 (A per qubit, e_leak, e_in per CZ) to PREDICT what a
15- and 18-qubit run would give, before running it. CZ counts from a level-3 transpile to FakeKingston (free layout)."""
from lib import *
from qiskit import transpile
from qiskit_ibm_runtime.fake_provider import FakeKingston
be = FakeKingston()
A12, e_leak, e_in = 0.801, 0.00295, 0.00113
a_q = A12 ** (1 / 12)
ideal = {(4, 1): 8.0, (4, 2): 10.6, (4, 3): 14.5, (4, 4): 17.4, (5, 1): 3.6, (5, 2): 4.9, (5, 3): 7.3, (5, 4): 9.6, (6, 1): 1.4, (6, 2): 2.1, (6, 3): 3.7, (6, 4): 5.6}   # eredmenyek_v3.md, test means, %
unif = {4: 1.23, 5: 0.52, 6: 0.22}; triv = {4: 6.25, 5: 1.67, 6: 0.16}
print("p qubits r | CZ (best of 4 seeds) | predicted valid % | predicted post-selected P(opt) % | predicted raw % | uniform-valid % | no-refusal random %")
for p in (4, 5, 6):
    inst = V.make_instance_v2(p, 2, {4: 1013, 5: 1010, 6: 1005}[p])
    model = D.build_model(inst, "cp")
    cz = {}
    for r in (1, 3):
        x = np.concatenate(ramp(*RAMP_SEQ[r], r))
        qc = V3.v3_circuit(model, x, "cp_seq")
        cz[r] = min(transpile(qc, backend=be, optimization_level=3, seed_transpiler=s).count_ops().get("cz", 0) for s in range(4))
    per = (cz[3] - cz[1]) / 2; base = cz[1] - per
    for r in (1, 2, 3, 4):
        N = base + r * per
        v = a_q ** (3 * p) * math.exp(-e_leak * N); f = math.exp(-e_in * N)
        post = f * ideal[(p, r)] + (1 - f) * unif[p]
        print(f"{p} {3*p:2d} {r} | {N:5.0f} | {100*v:5.1f} | {post:5.2f} | {v*post:5.2f} | {unif[p]} | {triv[p]}")
