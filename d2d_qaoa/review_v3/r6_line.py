"""Is the 'exact line mixer' circuit of d2d_v3 the exact ring-XY exponential? In which sectors?"""
import os, sys, math, json, warnings
warnings.simplefilter("ignore")
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np
from scipy.linalg import expm
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
import d2d_v3 as V3
from qiskit.quantum_info import Operator
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); I2 = np.eye(2)
def op(P, q):
    m = np.array([[1.0]])
    for i in reversed(range(3)):
        m = np.kron(m, P if i == q else I2)
    return m
HXY = sum(op(X, a) @ op(X, b) + op(Y, a) @ op(Y, b) for a, b in [(0, 1), (1, 2), (2, 0)])
sect = {0: [0], 1: [1, 2, 4], 2: [3, 5, 6], 3: [7]}
for beta in (0.05, 0.19, 0.3, -0.215):
    U = Operator(V3._line_circuit(V3.exact_line_params(beta))).data
    T = expm(1j * beta * HXY)
    def dist(ix):
        A, B = U[np.ix_(ix, ix)], T[np.ix_(ix, ix)]
        ph = np.vdot(A.ravel(), B.ravel()); ph = ph / abs(ph)
        return np.abs(A * ph - B).max()
    leak = np.abs(U[np.ix_([i for i in range(8) if i not in sect[1]], sect[1])]).max()
    ph = np.vdot(U.ravel(), T.ravel()); ph /= abs(ph)
    ph1 = np.vdot(U[np.ix_(sect[1], sect[1])].ravel(), T[np.ix_(sect[1], sect[1])].ravel()); ph1 /= abs(ph1)
    print(f"beta={beta:+.3f}: one-hot block error {dist(sect[1]):.1e}, leakage out of one-hot {leak:.1e} | two-excitation block error {dist(sect[2]):.2f} | "
          f"full 8x8 error (best global phase) {np.abs(U*ph-T).max():.2f} | full 8x8 error with the one-hot phase {np.abs(U*ph1-T).max():.2f}")
# the v3 circuit itself (line mixer) on Aer vs the stored JSON value
R = os.path.join(HERE, "..", "results_v3")
idata = json.load(open(os.path.join(R, "instances.json"), encoding="utf-8")); fr = json.load(open(os.path.join(R, "fixed_ramp.json"), encoding="utf-8"))["rows"]
sel = json.load(open(os.path.join(R, "ramp_selection.json"), encoding="utf-8"))
from qiskit import transpile
from qiskit_aer import AerSimulator
import d2d_qaoa as D, d2d_v2 as V
aer = AerSimulator(method="statevector", max_parallel_threads=4)
for size in ((4, 2), (5, 2)):
    i = [q for q in idata["instances"] if (q["p"], q["m"]) == size and q["role"] == "test"][3]
    inst = V.inst_from_json(i); mdl = D.build_model(inst, "cp")
    for r in (4, 8):
        e = sel["entries"][f"cp_exact|4,2|{r}"]
        qc = V3.v3_circuit(mdl, V3.ramp(e["dg"], e["db"], r), "cp_exact"); qc.save_probabilities()
        pr = aer.run(transpile(qc, aer, optimization_level=0)).result().data(0)["probabilities"]
        po = pr[mdl["feas"] & np.isclose(mdl["truecost"], i["exact"]["opt"])].sum()
        row = next(x for x in fr if (x["p"], x["m"]) == size and x["seed"] == i["seed"] and x["method"] == "cp_exact" and x["select"] == "sel12" and x["r"] == r)
        print(f"{size} seed {i['seed']} r={r}: v3 line-mixer CIRCUIT on Aer P(opt)={po:.8f} feasible mass={pr[mdl['feas']].sum():.10f} | stored (CP3 block exponential) {row['p_opt']:.8f}")
