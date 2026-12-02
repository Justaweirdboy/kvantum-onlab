import sys, os, json, math, time
import numpy as np
ROOT = sys.argv[1]
sys.path.insert(0, ROOT); sys.dont_write_bytecode = True
import d2d_qaoa as D, d2d_v2 as V, d2d_train as T
idata,_,_ = T.load_v2()
t0=time.time()
print("==== A. CVaR ceiling demo: same INTERP protocol as run_e2_interp, only alpha changed ====")
def interp_run(sim, alpha, rmax, seed, p, m, exact=False):
    f = (lambda pr: float(pr@sim.c)) if alpha is None else (lambda pr: T.cvar_sorted(pr[sim.order], sim.cs, alpha))
    prev=None; out=[]
    for r in range(1, rmax+1):
        rng = np.random.default_rng([seed,p,m,r,404])
        x0s = [rng.uniform(0,math.pi,2*r) for _ in range(2)] if prev is None else [T.interp_params(prev,r-1), rng.uniform(0,math.pi,2*r)]
        x,fv,nfev,hit = T.cobyla_multi(lambda z: f(sim.probs(z,exact)), x0s, 100*2*r)
        prev=x; out.append(float(sim.probs(x,exact)[sim.is_opt].sum()))
    return out
for size, rmax in (((4,2),4),((5,2),4)):
    res={}
    for idict in T.instances_of(idata,size):
        inst=V.inst_from_json(idict); sim=T.CPSim(inst, idict['exact'])
        for a in (0.1,0.25,0.5,None):
            res.setdefault(a,[]).append(interp_run(sim,a,rmax,inst['seed'],inst['p'],inst['m']))
    for a,v in res.items():
        v=np.array(v)
        print(size,'alpha',a,'mean P(opt) by r=1..%d:'%rmax,np.round(v.mean(0),3),' per-instance at r=%d:'%rmax,np.round(v[:,-1],3))
    print('  elapsed %.0fs'%(time.time()-t0))

print("\n==== B. LR-QAOA sign test: grid over (dg, db), no optimizer ====")
for size in ((4,2),(5,2)):
    for r in (4,8,16):
        for exact in (False,True):
            quad={}
            for idict in T.instances_of(idata,size):
                inst=V.inst_from_json(idict); sim=T.CPSim(inst, idict['exact'])
                for sg,sb,name in ((1,1,'dg>0,db>0'),(1,-1,'dg>0,db<0')):
                    best=0
                    for dg in np.linspace(0.1,3.0,30):
                        for db in np.linspace(0.05,0.8,16):
                            po=sim.probs(T.lr_params(sg*dg,sb*db,r),exact)[sim.is_opt].sum()
                            best=max(best,po)
                    quad.setdefault(name,[]).append(best)
            print(size,'r',r,'exact' if exact else 'seq  ',{k:(round(float(np.mean(v)),3), np.round(v,2).tolist()) for k,v in quad.items()})
    print('  elapsed %.0fs'%(time.time()-t0))
lr = json.load(open(os.path.join(ROOT,'results_train','e2_lr.json'),encoding='utf-8'))['rows']
th=np.array([x['theta'] for x in lr])
print('stored LR thetas: fraction with dg*db<0:', float((th[:,0]*th[:,1]<0).mean()), ' dg range',th[:,0].min().round(2),th[:,0].max().round(2),' db range',th[:,1].min().round(2),th[:,1].max().round(2))
print("\n==== C. cost scale per instance (gamma units used for 'transfer') ====")
for i in idata['instances']:
    inst=V.inst_from_json(i); sim=T.CPSim(inst,i['exact']); print((inst['p'],inst['m'],inst['seed']),'scale=%.2f'%sim.scale, 'cost range', sim.c.min(), sim.c.max())
