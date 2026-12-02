"""Terv előtti statisztikák (kontrasztot NEM számol): (1) a regiszter-súlyok/érvényes arány lövészaja lövésszámra skálázva, mért counts bootstrapjából;
(2) a twirl-keretek közti szórás a már meglévő (hash-elt jóslat előtti) szimulációs cache-ből."""
import sys; sys.dont_write_bytecode=True
sys.path.insert(0,'..')
import json, numpy as np, os
import os; os.environ['MODEL']='M1'
import core as C, harness as H, ablib as A
rng=np.random.default_rng(1)
run=C.load_run(5); meta=run['meta']
out={}
# 1) bootstrap: R3 mért counts (5. futás, 3 példány), N=2048 -> sd(metrika)
for nm in ['cp_seq_r3_seed1013','cp_seq_r3_seed1016','cp_seq_r3_seed1019']:
    m=C.measured(run,'J5_m3test',nm); pv=C.counts_to_pv(m['counts']); N=2048
    res=[]
    for _ in range(400):
        c=rng.multinomial(N,pv/pv.sum())/N
        mm=C.metrics(c); res.append([mm['valid'],mm['w0'],mm['w2']])
    out[nm]=dict(zip(['valid','w0','w2'],np.std(res,0).tolist()))
sd=lambda k:float(np.mean([out[n][k] for n in out]))*np.sqrt(2048)   # sd*sqrt(N): sd = c/sqrt(N)
shot_c={k:sd(k) for k in ('valid','w0','w2')}
# 2) keretszórás a cache-ből (M1, 7. futás kalibrációja: ctx=Ctx(5,cal_run=7))
import os; os.environ['MODEL']='M1'
ctx=H.Ctx(5,cal_run=7); P=A.base_params()
fr={}
for mode in ('pauli','pauli_x','pauli_mix50'):
    vals=[]
    for sd_ in (1013,1016,1019):
        nm=f'cp_seq_r3_seed{sd_}'; row=[]
        for f in range(2):
            pv,perm,info=H.sim(ctx,nm,P,tw=(mode,7000+100*f+sd_%100)); row.append(H.final(ctx,pv,perm,P,ctx.inst(nm)))
        vals.append([[r['valid'],r['w2'],r['w0']] for r in row])
    v=np.array(vals)   # inst,frame,metric
    d=(v[:,0]-v[:,1])/np.sqrt(2)  # per-frame sd estimate
    fr[mode]=dict(valid=float(np.sqrt(np.mean(d[:,0]**2))),w2=float(np.sqrt(np.mean(d[:,1]**2))),w0=float(np.sqrt(np.mean(d[:,2]**2))))
json.dump(dict(shot_sd_times_sqrtN=shot_c,per_circuit_boot=out,frame_sd_per_frame=fr),open('pre_stats.json','w'),indent=1)
print(json.dumps(dict(shot=shot_c,frame=fr),indent=1))
