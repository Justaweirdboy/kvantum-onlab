import json, numpy as np, nz_common as Z
d=json.load(open('sweep_main.json'))['rows']
import collections
g=collections.defaultdict(list)
for r in d: g[(r['p'],r['lam'],r['x'])].append(r)
keys=['ref_mean','n_opt','n_locmin','basin_opt','sa','q4','q8','q12','h8','b_max','b_br','b_inf_oracle','b_inf_rule']
for p in (4,6,8):
  print('p',p,'lam=1')
  print('x   ',' '.join(f'{k[:8]:>8}' for k in keys), 'optref')
  for x in (0.08,0.13,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.3):
    rs=g[(p,1.0,x)]
    print(f'{x:4}',' '.join(f"{np.mean([r[k] for r in rs]):8.3f}" for k in keys), np.mean([r['opt_refuses'] for r in rs]))
