import sys, os, json, math, itertools
import numpy as np
ROOT = sys.argv[1]
sys.path.insert(0, ROOT)
sys.dont_write_bytecode = True
import d2d_qaoa as D, d2d_v2 as V, d2d_train as T
def L(p): return json.load(open(os.path.join(ROOT,p),encoding='utf-8'))

print("==== 1. v1: no-refuse random baseline, mixer-only ablation ====")
res = L('results/results.json')
for (p,m) in D.SIZES:
    pn, qn, po_ab, q_ab, pr1, q1, g1 = [],[],[],[],[],[],[]
    for seed in range(5):
        inst = D.make_instance(p,m,seed)
        A = np.array(list(itertools.product(range(m+1), repeat=p)))
        c = np.array([D.assign_cost(inst,a) for a in A])
        opt, worst = c.min(), c.max()
        nr = (A<m).all(1)
        pn.append(((c==opt)&nr).sum()/nr.sum()); qn.append(((worst-c[nr])/(worst-opt)).mean())
        i3 = dict(inst); i3['beta']=np.repeat(inst['beta'][:,:,None],m,axis=2); i3['gamma']=np.full(p,inst['gamma'])
        sim = T.CPSim(i3)
        best=None
        for b in np.linspace(0,math.pi,400,endpoint=False):
            pr = sim.probs(np.array([0.0,b])); e = pr@sim.c
            if best is None or e<best[0]: best=(e,pr)
        pr=best[1]; po_ab.append(pr[sim.is_opt].sum()); q_ab.append((pr*(worst-sim.c)/(worst-opt)).sum())
        run = next(x for x in res['runs'] if (x['p'],x['m'],x['seed'],x['r'],x['variant'])==(p,m,seed,1,'cp'))
        pr1.append(run['optimal_ratio']); q1.append(run['quality']); g1.append(run['params'][0])
    print(f"({p},{m}) norefuse P(opt)={np.mean(pn):.3f} qual={np.mean(qn):.3f} | gamma=0 ablation P(opt)={np.mean(po_ab):.3f} qual={np.mean(q_ab):.3f} | CP r=1 P(opt)={np.mean(pr1):.3f} qual={np.mean(q1):.3f} | trained gamma r=1: {np.round(g1,3)}")

print("\n==== 2. paired CVaR0.1 vs energy (cp_full, same inits) ====")
e1 = L('results_train/e1_cp.json')['rows']
for size in T.SIZES:
    for r in (1,2,3):
        d=[]
        for row in e1:
            if (row['p'],row['m'])==size and row['r']==r and row['strategy']=='cp_full' and row['objective']=='cvar0.1':
                en = next(x for x in e1 if (x['p'],x['m'],x['seed'],x['r'],x['strategy'],x['objective'])==(row['p'],row['m'],row['seed'],r,'cp_full','energy'))
                d.append(row['p_opt_exact']-en['p_opt_exact'])
        d=np.array(d); t = d.mean()/(d.std(ddof=1)/math.sqrt(len(d)))
        print(size, 'r',r,'diffs',np.round(d,4),'mean',round(d.mean(),4),'paired t',round(t,2),'wins',int((d>0).sum()),'/5')
# energy retrain vs v2 energy (same objective, different inits): optimizer noise
print(" optimizer noise: cp_full energy vs cp_energy_v2 (same objective, different random starts)")
for size in T.SIZES:
    for r in (1,2,3):
        a=[x['p_opt_exact'] for x in e1 if (x['p'],x['m'])==size and x['r']==r and x['strategy']=='cp_full' and x['objective']=='energy']
        b=[x['p_opt_exact'] for x in e1 if (x['p'],x['m'])==size and x['r']==r and x['strategy']=='cp_energy_v2']
        print(size,'r',r,'|diff| per instance',np.round(np.abs(np.array(a)-np.array(b)),4), 'ratio max/min', np.round(np.maximum(a,b)/np.minimum(a,b),1))

print("\n==== 3. CVaR ceiling: share of rows with train_obj==opt and P(opt) in [0.1,0.13] ====")
idata = L('results_v2/instances.json'); ex = {(i['p'],i['m'],i['seed']): i['exact'] for i in idata['instances']}
for name,rows in (('e2_interp',L('results_train/e2_interp.json')['rows']),('h1',L('results_hw/h1.json')['rows']),('e1 cp_full cvar0.1',[x for x in e1 if x['strategy']=='cp_full' and x['objective']=='cvar0.1'])):
    for size in T.SIZES:
        rr=[x for x in rows if (x['p'],x['m'])==size]
        if not rr: continue
        sat=[x for x in rr if abs(x['train_obj']-ex[(x['p'],x['m'],x['seed'])]['opt'])<1e-6]
        ps=[x['p_opt_exact'] for x in sat]
        print(name,size,'rows',len(rr),'saturated (CVaR == opt cost)',len(sat), 'P(opt) of saturated: min %.3f median %.3f max %.3f'%(min(ps),np.median(ps),max(ps)) if ps else '')
h1=L('results_hw/h1.json')['rows']
for mixer in ('cp_seq','cp_exact'):
    for r in (1,2,3,4):
        g=[x for x in h1 if x['strategy']==mixer and x['r']==r]
        print(' h1',mixer,'r',r,'P(opt) per instance',np.round([x['p_opt_exact'] for x in g],3),'saturated',[abs(x['train_obj']-ex[(x['p'],x['m'],x['seed'])]['opt'])<1e-6 for x in g])

print("\n==== 5. symmetric product baseline (oracle best shared marginal) ====")
for i in idata['instances']:
    inst=V.inst_from_json(i); p,m=inst['p'],inst['m']; e=i['exact']
    best=0
    for q0 in np.linspace(0,1,101):
        for q1 in np.linspace(0,1-q0,int(round((1-q0)*100))+1):
            q=[q0,q1,max(0,1-q0-q1)]
            v=sum(np.prod([q[a] for a in oa]) for oa in e['opt_assignments'])
            best=max(best,v)
    print((p,m,inst['seed']),'rand feas %.4f norefuse %.4f best symmetric product %.4f'%(e['p_rand_feasible'],e['p_rand_norefuse'],best))
