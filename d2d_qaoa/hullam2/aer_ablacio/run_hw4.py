"""C2. fázis: a mért 5. futás (results_hw4; a futásszámozás szerint J5_m3test) `stretch` és `widle` áramköreinek újraszimulálása csatornakészletenként.
Kalibráció/SPAM: a futás saját job-idejű adata. A modell a 3-4. futásra illesztett (nem hangolva ezen)."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
import core as C, harness as H, ablib as A
C.set_low_priority()
ALL=('T1','T2','ZZ','CZ','G1','SX','RO')
def drop(c): return tuple(x for x in ALL if x!=c)
COMBOS=[('all',ALL),('all-T1',drop('T1')),('all-T2',drop('T2')),('all-ZZ',drop('ZZ')),('T1',('T1','RO')),('T2',('T2','RO')),('ZZ',('ZZ','RO')),('T1+T2',('T1','T2','RO'))]
OUT=os.path.join(C.HERE,f'hw4_results{A.SUF}.json')
if A.MODEL!='M0': COMBOS=[c for c in COMBOS if c[0] in ('all','all-T1','all-T2','all-ZZ','T1+T2')]
ITEMS=[('W',['w_only_r0_seed1013']),('WD8',['widle12_8us_rep1']),('WD16',['widle12_16us_rep1']),('WD32',['widle12_32us_rep1']),('WD48',['widle12_48us_rep1']),
       ('R3',['cp_seq_r3_seed1013','cp_seq_r3_seed1016']),('S2',['cp_seq_stretch2_r3_seed1013','cp_seq_stretch2_r3_seed1016']),
       ('S3',['cp_seq_stretch3_r3_seed1013','cp_seq_stretch3_r3_seed1016'])]
def main(extra_p=None):
    ctx=H.Ctx(5); P0=extra_p or A.base_params()
    res=json.load(open(OUT)) if os.path.exists(OUT) else {}
    t00=time.time()
    for nm,ch in COMBOS:
        if nm in res: continue
        P=A.with_chan(P0,ch); r={}
        for fam,names in ITEMS:
            ms=[]
            for n in names:
                pv,perm,info=H.sim(ctx,n,P); ms.append(H.final(ctx,pv,perm,P,ctx.inst(n)))
            r[fam]=H.avg_metrics(ms)
        res[nm]=r; json.dump(res,open(OUT,'w'),indent=1)
        H.log(f'hw4 {nm}: '+' '.join(f'{k}={v["valid"]:.3f}' for k,v in r.items())+f' [{time.time()-t00:.0f}s]')
if __name__=='__main__': main()
