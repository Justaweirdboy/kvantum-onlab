import json, os, sys
import numpy as np
R=sys.argv[1]
def L(p): return json.load(open(os.path.join(R,p),encoding='utf-8'))
for f in ('results_hw/h3_exact.json','results_hw/h3_seq.json','results_hw/h3_pen.json'):
    d=L(f); print(f, d['meta'])
    for x in d['rows']:
        if f.endswith('seq.json') and x['objective']!='alap_dd': continue
        print('  seed',x['seed'],x['strategy'],x['objective'],'r',x['r'],'cz',x['cz'],'depth',x['depth'],'tseed',x['best_seed'],'dur_us %.1f'%(x['duration_s']*1e6),'feas %.3f'%x['feasible_raw'],'popt_raw %.4f'%x['p_opt_raw'],'post',None if x['p_opt_post'] is None else round(x['p_opt_post'],4),'ideal %.4f'%x.get('ideal_p_opt_exact',float('nan')),'sim_t %.0fs'%x['sim_time'])
h1=L('results_hw/h1.json')['rows']
print('h1 params (exact mixer):')
for x in h1:
    if x['strategy']=='cp_exact': print('  seed',x['seed'],'r',x['r'],'params',np.round(x['params'],3).tolist())
h2=L('results_hw/h2.json')
for x in h2['rows']:
    if x['strategy']=='cp_exact': print(' h2 seed',x['seed'],'r',x['r'],'cz',x['cz'],'all',x['cz_all_seeds'],'proxy %.3f'%x['success_proxy'],'tt %.0fs'%x['transpile_time'])
