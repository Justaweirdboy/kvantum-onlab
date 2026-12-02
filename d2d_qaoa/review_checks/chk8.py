import sys, os, json, math, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
ROOT = sys.argv[1]
sys.path.insert(0, ROOT); sys.dont_write_bytecode = True
import d2d_qaoa as D, d2d_v2 as V, d2d_train as T, d2d_hw as H
from qiskit import QuantumCircuit
from qiskit.circuit.library import XXPlusYYGate
from qiskit.quantum_info import Operator
# exact ring mixer restricted to the one-hot subspace = 3x3 unitary; realise it with 3 number-conserving
# two-qubit gates on a LINE (0-1, 1-2, 0-1) + RZ phases (Reck/Givens decomposition), fitted numerically.
def givens_circ(par):
    qc=QuantumCircuit(3)
    th,ph,rz=par[:3],par[3:6],par[6:9]
    for k,(a,b) in enumerate([(0,1),(1,2),(0,1)]):
        qc.append(XXPlusYYGate(th[k],ph[k]),[a,b])
    for q in range(3): qc.rz(rz[q],q)
    return qc
onehot=[1,2,4]
def block(par): return Operator(givens_circ(par)).data[np.ix_(onehot,onehot)]
def fit(beta):
    H1=np.array([[0,2,2],[2,0,2],[2,2,0]],float); U=expm(-1j*beta*H1)
    best=None
    for s in range(20):
        x0=np.random.default_rng(s).uniform(-math.pi,math.pi,9)
        def res(p):
            B=block(p); ph=np.vdot(B.ravel(),U.ravel()); ph/=abs(ph)   # global phase free
            d=(B*ph-U).ravel(); return np.concatenate([d.real,d.imag])
        r=least_squares(res,x0)
        if best is None or r.cost<best.cost: best=r
        if best.cost<1e-20: break
    return best
for beta in (0.3,0.9,1.7):
    r=fit(beta); print('beta',beta,'residual of 3-Givens line circuit vs exact ring mixer on one-hot subspace: %.1e'%math.sqrt(2*r.cost))
# CZ cost of a full 12-qubit r=3 circuit with this mixer vs the sequential ring, FakeKingston, best of 5 seeds
idata,_,_=T.load_v2(); idict=T.instances_of(idata,(4,2))[0]; inst=V.inst_from_json(idict); mdl=D.build_model(inst,'cp'); sim=T.CPSim(inst,idict['exact'])
OUT=os.path.join(ROOT,'results_hw')
for r_ in (1,3):
    x=H.h1_params(OUT,0,'exact',r_)
    qc=QuantumCircuit(12)
    for k in range(4): D.w_state(qc,[D.qidx(2,k,j) for j in range(3)])
    for l in range(r_):
        D.cost_layer(qc,mdl,float(x[l]))
        par=fit(float(x[r_+l])).x
        g=givens_circ(par)
        for k in range(4): qc.compose(g,[D.qidx(2,k,j) for j in range(3)],inplace=True)
    # correctness on the full circuit vs CPSim(exact)
    from qiskit.quantum_info import Statevector
    pr=np.abs(Statevector(qc).data)**2
    print(f' r={r_}: max |P_circuit - P_CPSim(exact)| = %.1e'%np.abs(pr[sim.bit_index]-sim.probs(x,True)).max(), ' infeasible mass %.1e'%(1-pr[sim.bit_index].sum()))
    t,cz,depth,bs,czs=H.transpile_best(H.with_measure(qc))
    ts,czs_,ds,_,czs_seq=H.transpile_best(H.with_measure(H.cp_circuit(mdl,H.h1_params(OUT,0,'seq',r_),'seq')))
    print(f' r={r_}: FakeKingston CZ, exact mixer via 3 line-Givens: {cz} (seeds {czs}) | sequential ring: {czs_} (seeds {czs_seq}) | exact via UnitaryGate (stored): {[q["cz"] for q in H.rows_of(os.path.join(OUT,"h2.json")) if q["seed"]==0 and q["strategy"]=="cp_exact" and q["r"]==r_][0]}')
