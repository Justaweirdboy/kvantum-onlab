import json,sys,os
log=[json.loads(l) for l in open('fit_A_log.jsonl')]
b=min(log,key=lambda r:r['chi2'])
p=b['P']
P=dict(k_cz=p['k_cz'],k_1q=p['k_1q'],phi_scale=p['phi'],t1_scale=p['t1s'],zz_khz=p['zz'],sx_over=p['sx'])
json.dump(dict(x=b['x'],chi2=b['chi2'],n_eval_total=len(log),best_eval=b['n'],P=P,note='Nelder-Mead a log legjobb pontja (maxfev szerint megszakítva)'),open('fit_A_best.json','w'),indent=1)
print(b['n'],b['chi2'],P)
