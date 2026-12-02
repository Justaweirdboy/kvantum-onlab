"""D. fázis: mintán kívüli ellenőrzés. A modellt (fit_A: a 3-4. futás twirl nélküli adatai) NEM hangoljuk tovább; az 5-7. futás kalibrációjával
és SPAM-jával újraszimuláljuk a mért áramköröket, és összevetjük a mérttel (azonos példányok, nyers counts)."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
OUT=os.path.join(C.HERE,f'oos_results{A.SUF}.json')
def groups(ctx5,ctx6,ctx7,n6=4,n7=4):
    g=[]
    def names(ctx,arm,pref,k):
        return [c['name'] for c in ctx.run['results'][arm]['circuits'] if c['name'].startswith(pref)][:k]
    s5=lambda f,seeds: [f.format(s=s) for s in seeds]
    g+= [('run5','J5_m3test','W',ctx5,['w_only_r0_seed1013']),
         ('run5','J5_m3test','R3',ctx5,s5('cp_seq_r3_seed{s}',(1013,1016,1019))),
         ('run5','J5_m3test','R6',ctx5,s5('cp_seq_r6_seed{s}',(1013,))),
         ('run5','J5_m3test','R8',ctx5,s5('cp_seq_r8_seed{s}',(1013,))),
         ('run5','J5_m3test','S2',ctx5,s5('cp_seq_stretch2_r3_seed{s}',(1013,1016))),
         ('run5','J5_m3test','S3',ctx5,s5('cp_seq_stretch3_r3_seed{s}',(1013,1016)))]
    for us in (8,16,32,48): g.append(('run5','J5_m3test',f'WD{us}',ctx5,[f'widle12_{us}us_rep1']))
    g.append(('run6','J6_newinst12','R3',ctx6,names(ctx6,'J6_newinst12','cp_seq_r3',n6)))
    g.append(('run6','J6_newinst12','W',ctx6,names(ctx6,'J6_newinst12','w_only',1)))
    g.append(('run7','J7_pen_lam12','R3',ctx7,names(ctx7,'J7_pen_lam12','cp_seq_r3',n7)))
    return g
def main(P=None):
    P=P or A.base_params()
    ctxs={n:H.Ctx(n) for n in (5,6,7)}
    res=json.load(open(OUT)) if os.path.exists(OUT) else {}
    t00=time.time()
    for run,arm,fam,ctx,nms in groups(ctxs[5],ctxs[6],ctxs[7]):
        key=f'{run}|{fam}'
        if A.MODEL!='M0' and key not in ('run5|R3','run5|S2','run5|S3','run5|W','run6|R3','run7|R3','run5|WD16'): continue
        if key in res: continue
        sims,meas=[],[]
        for nm in nms:
            pv,perm,info=H.sim(ctx,nm,P)
            sims.append(H.final(ctx,pv,perm,P,ctx.inst(nm)))
            meas.append(H.measured_metrics(ctx.run,arm,nm,ctx.inst(nm))[0])
        res[key]=dict(names=nms,sim=H.avg_metrics(sims),meas=H.avg_metrics(meas),per=[dict(sim=s,meas=m) for s,m in zip(sims,meas)])
        json.dump(res,open(OUT,'w'),indent=1)
        H.log(f'oos {key}: valid sim {res[key]["sim"]["valid"]:.3f} meas {res[key]["meas"]["valid"]:.3f}; w0 {res[key]["sim"]["w0"]:.3f}/{res[key]["meas"]["w0"]:.3f}; w2 {res[key]["sim"]["w2"]:.3f}/{res[key]["meas"]["w2"]:.3f} [{time.time()-t00:.0f}s]')
if __name__=='__main__': main()
