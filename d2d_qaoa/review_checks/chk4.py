import sys, os, json, math, time
import numpy as np
ROOT = sys.argv[1]
sys.path.insert(0, ROOT); sys.dont_write_bytecode = True
import d2d_qaoa as D, d2d_v2 as V, d2d_train as T
idata,_,_ = T.load_v2()
sims = {s:[T.CPSim(V.inst_from_json(i), i['exact']) for i in T.instances_of(idata,s)] for s in T.SIZES}
DG = np.linspace(0.1,3.0,30); DB = -np.linspace(0.05,0.8,16)
print("Fixed linear ramp (dg>0, db<0), ONE (dg,db) per r chosen on the five 12-qubit instances, applied unchanged to 15/18 qubits")
print("selection rule: (E) lowest mean normalised energy (no knowledge of optimum), (P) highest mean P(opt) [oracle]")
for r in (1,2,3,4,6,8):
    grid={}
    for dg in DG:
        for db in DB:
            x=T.lr_params(dg,db,r); e=[];po=[]
            for s in sims[(4,2)]:
                pr=s.probs(x); e.append((pr@s.c - s.st['opt'])/(s.st['worst']-s.st['opt'])); po.append(pr[s.is_opt].sum())
            grid[(dg,db)]=(np.mean(e),np.mean(po))
    kE=min(grid,key=lambda k:grid[k][0]); kP=max(grid,key=lambda k:grid[k][1])
    line=f"r={r}: "
    for tag,k in (('E',kE),('P',kP)):
        line+=f"[{tag}] dg={k[0]:.2f} db={k[1]:.2f} -> "
        for size in T.SIZES:
            po=[s.probs(T.lr_params(k[0],k[1],r))[s.is_opt].sum() for s in sims[size]]
            line+=f"{size[0]*3}q {np.mean(po)*100:.1f}% (min {np.min(po)*100:.1f}) "
        line+=" | "
    print(line)
print("for reference, project's best: INTERP+CVaR0.1 trained per instance: 12q 11.6% (r=3), 15q 10.2% (r=6), 18q 4.8% (r=5); random feasible 1.2/0.41/0.19%")
