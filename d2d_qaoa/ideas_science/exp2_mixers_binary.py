"""Feasibility check 2: m = 3 and m = 4 channels (registers of 4 / 5 options).
(a) ring vs complete-graph XY mixer (exact register mixers), each with its own (dg, db) chosen by energy on separate
    selection instances (p = 4, seeds 2000..2005); evaluated on seeds 1000..1011 for several p.
(b) m = 3: binary (2 qubits / pair, Gray-labelled) encoding with a plain X mixer is the SAME ideal algorithm as the
    one-hot ring-XY mixer (exact identity), with half the qubits and no invalid states.
(c) CZ counts of one layer after transpilation: one-hot ring-XY (16 qubits) vs binary (8 qubits), p = 4, m = 3."""
from lib import *
t0 = time.time()

def select(m, kind, r):
    sims = []
    for seed in range(2000, 2006):
        inst = V.make_instance_v2(4, m, seed); C = cost_tensor(inst); sims.append((C, scale_of(inst)))
    best = None
    for dg in np.arange(0.6, 4.01, 0.2):
        for db in np.arange(0.04, 0.60, 0.02):
            g, b = ramp(dg, db, r)
            e = np.mean([qaoa_probs(C, sc, g, b, kind) @ C.ravel() / C.mean() for C, sc in sims])
            if best is None or e < best[0]:
                best = (e, float(dg), float(db))
    return best

print("(a) ring vs complete XY mixer, P(opt) %, mean over 12 unfiltered instances")
rows = []
for m, ps in ((3, (4, 5, 6, 7)), (4, (4, 5, 6))):
    for r in (4, 8):
        par = {k: select(m, k, r) for k in ("ring", "complete")}
        print(f"  m={m} r={r} selected (E/E_W, dg, db): ring {tuple(round(x,3) for x in par['ring'])}  complete {tuple(round(x,3) for x in par['complete'])}", flush=True)
        for p in ps:
            res = {"ring": [], "complete": []}
            for seed in range(1000, 1012):
                inst = V.make_instance_v2(p, m, seed); C = cost_tensor(inst); c = C.ravel(); is_opt = c == c.min(); sc = scale_of(inst)
                for k in res:
                    g, b = ramp(par[k][1], par[k][2], r)
                    res[k].append(float(qaoa_probs(C, sc, g, b, k)[is_opt].sum()))
            a, b_ = np.array(res["ring"]), np.array(res["complete"])
            from scipy.stats import wilcoxon
            pv = wilcoxon(a, b_).pvalue
            print(f"    p={p}: ring {100*a.mean():5.2f}  complete {100*b_.mean():5.2f}  complete>ring on {int((b_>a).sum())}/12  Wilcoxon p={pv:.3f}")
            rows.append(dict(m=m, r=r, p=p, ring=a.tolist(), complete=b_.tolist(), par=par))
json.dump(rows, open(os.path.join(HERE, "exp2_mixers.json"), "w"))

print("\n(b) binary (Gray) + X mixer == one-hot ring-XY for 4 options")
beta = 0.37
rx = np.array([[math.cos(beta), 1j * math.sin(beta)], [1j * math.sin(beta), math.cos(beta)]])    # exp(+i beta X)
U2 = np.kron(rx, rx)                                   # basis 00,01,10,11
gray = [0, 1, 3, 2]                                    # ring position -> 2-bit code
Ur = mixer_matrix(4, beta / 2, "ring")                 # exp(+i (beta/2) * 2 A_C4)
print("   max |U_binary[gray,gray] - U_ring(beta/2)| =", abs(U2[np.ix_(gray, gray)] - Ur).max())

print("\n(c) CZ counts, p = 4, m = 3, ONE QAOA layer + state preparation")
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import SparsePauliOp
from qiskit.circuit.library import PauliEvolutionGate
from qiskit_ibm_runtime.fake_provider import FakeKingston
inst = V.make_instance_v2(4, 3, 1000)
model = D.build_model(inst, "cp") if False else None
p, m = 4, 3
# one-hot circuit
n1 = p * (m + 1)
const, h, Q = D.build_qubo(inst, False); _, hz, J = D.to_ising(const, h, Q); sc = scale_of(inst)
qc1 = QuantumCircuit(n1)
for k in range(p):
    D.w_state(qc1, [D.qidx(m, k, j) for j in range(m + 1)])
for i, c in enumerate(hz):
    if abs(c) > 1e-12: qc1.rz(2 * 0.7 * c / sc, i)
for (a, b), c in J.items():
    qc1.rzz(2 * 0.7 * c / sc, a, b)
for k in range(p):
    for (a, c) in D.ring_edges(m + 1):
        qc1.rxx(-0.4, D.qidx(m, k, a), D.qidx(m, k, c)); qc1.ryy(-0.4, D.qidx(m, k, a), D.qidx(m, k, c))
# binary circuit: Walsh-Hadamard coefficients of the cost table in the Gray-labelled binary basis
C = cost_tensor(inst)                                  # axes: pair 0..3, option index 0..3 (3 = refuse)
code = np.array(gray)                                  # option j -> 2-bit code
n2 = 2 * p
vals = np.zeros(2 ** n2)
for a in itertools.product(range(4), repeat=p) if (itertools := __import__("itertools")) else []:
    idx = 0
    for k in range(p):
        idx |= int(code[a[k]]) << (2 * k)
    vals[idx] = C[a]
w = vals.copy(); hstep = 1
while hstep < len(w):
    for i in range(0, len(w), 2 * hstep):
        x = w[i:i + hstep].copy(); y = w[i + hstep:i + 2 * hstep].copy()
        w[i:i + hstep] = x + y; w[i + hstep:i + 2 * hstep] = x - y
    hstep *= 2
w /= len(w)
terms = [(format(i, f"0{n2}b").replace("0", "I").replace("1", "Z"), float(w[i])) for i in range(1, len(w)) if abs(w[i]) > 1e-9]
by_w = {}
for s_, _ in terms: by_w[s_.count("Z")] = by_w.get(s_.count("Z"), 0) + 1
print("   binary cost Hamiltonian: Z-terms by weight", dict(sorted(by_w.items())))
qc2 = QuantumCircuit(n2); qc2.h(range(n2))
qc2.append(PauliEvolutionGate(SparsePauliOp.from_list(terms), time=0.7 / sc), range(n2))
for i in range(n2): qc2.rx(-0.8, i)
be = FakeKingston()
for name, qc in (("one-hot ring-XY, 16 qubits", qc1), ("binary + X mixer, 8 qubits", qc2)):
    a2a = [transpile(qc, basis_gates=["cz", "rz", "sx", "x"], optimization_level=3, seed_transpiler=s).count_ops().get("cz", 0) for s in range(3)]
    hh = [transpile(qc, backend=be, optimization_level=3, seed_transpiler=s).count_ops().get("cz", 0) for s in range(6)]
    print(f"   {name}: CZ all-to-all {min(a2a)}, heavy-hex (FakeKingston, best / median of 6 seeds) {min(hh)} / {int(np.median(hh))}")
print(f"time {time.time()-t0:.0f}s")
