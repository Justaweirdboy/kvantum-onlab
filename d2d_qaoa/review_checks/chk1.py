import json, sys, os
R = sys.argv[1]
def L(p): return json.load(open(os.path.join(R,p),encoding='utf-8'))
inst = L('results_v2/instances.json')
opt = {(i['p'],i['m'],i['seed']): i['exact'] for i in inst['instances']}
print("instances: p,m,seed,opt,n_opt,refuses,p_rand_feas,p_rand_norefuse, opt_assignments, gamma")
for i in inst['instances']:
    e=i['exact']; print(i['p'],i['m'],i['seed'],e['opt'],e['n_opt'],e['opt_refuses'],round(e['p_rand_feasible'],4),round(e['p_rand_norefuse'],4),e['opt_assignments'], i['gamma'])
print(inst['config'])
ip = L('results_train/e2_interp.json')
print(ip['meta'])
print("\nINTERP rows: p,seed,r, p_opt, train_obj, opt, nfev,hit")
for r in ip['rows']:
    o = opt[(r['p'],r['m'],r['seed'])]['opt']
    print(r['p'],r['seed'],r['r'], round(r['p_opt_exact'],4), round(r['train_obj'],4), o, r['nfev'], r['hit_maxiter'])
