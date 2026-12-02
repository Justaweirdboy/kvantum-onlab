import json, os, sys
import numpy as np
R=sys.argv[1]
d=json.load(open(os.path.join(R,'results/results.json'),encoding='utf-8'))
for (p,m) in [(3,2),(4,2),(5,2),(4,3)]:
    I=[i for i in d['instances'] if i['p']==p and i['m']==m]
    u=np.array([i['n_opt']/2**(p*(m+1)) for i in I])
    for r in (1,2,3):
        pen=np.array([x['optimal_ratio'] for x in d['runs'] if (x['p'],x['m'],x['r'],x['variant'])==(p,m,r,'penalty')])
        print((p,m),'r',r,'pen P(opt) mean %.4f'%pen.mean(),'uniform-2^n mean %.5f'%u.mean(),'ratio of means %.0f'%(pen.mean()/u.mean()),'mean of ratios %.0f'%np.mean(pen/u))
s=json.load(open(os.path.join(R,'results_train/side.json'),encoding='utf-8'))['rows']
for r in (1,2,3):
    a={x['seed']:x['p_opt_exact'] for x in s if x['strategy']=='side_seq' and x['r']==r}; b={x['seed']:x['p_opt_exact'] for x in s if x['strategy']=='side_exact' and x['r']==r}
    dlt=np.array([b[k]-a[k] for k in a]); print('exact-seq r',r,np.round(dlt,3),'wins',(dlt>0).sum(),'t=%.2f'%(dlt.mean()/(dlt.std(ddof=1)/5**.5)))
e3=json.load(open(os.path.join(R,'results_train/e3.json'),encoding='utf-8'))['rows']
rows=[]
for f in ('e1_cp.json','e2_lr.json','e2_interp.json'):
    rows+=json.load(open(os.path.join(R,'results_train',f),encoding='utf-8'))['rows']
import collections
g=collections.defaultdict(list)
for x in e3: g[(x['p'],x['strategy'],x['objective'],x['r'])].append(x['p_opt_exact'])
ratios=[]
for (p,st,ob,r),v in g.items():
    tr=[y['p_opt_exact'] for y in rows if y['p']==p and y['strategy']==st[3:] and y['objective']==ob and y['r']==r]
    ratios.append(np.mean(v)/np.mean(tr))
ratios=np.array(ratios); print('transfer ratios n=%d: <=0.40: %d, 0.40-0.9: %d, >=0.9: %d'%(len(ratios),(ratios<=0.4).sum(),((ratios>0.4)&(ratios<0.9)).sum(),(ratios>=0.9).sum()), 'min %.2f max %.2f'%(ratios.min(),ratios.max()))
