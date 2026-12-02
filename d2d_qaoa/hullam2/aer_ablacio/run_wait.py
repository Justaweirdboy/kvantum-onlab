"""C. fázis: a várakozás helye (KM r=3, azonos kapuk). Jelölt ISA-áramkör (isa12/km3_marked_seed*.qpy): a jelölők (placeholder delay-ek)
minden változatban ugyanott vannak; a változatok csak a delay hosszában térnek el. Összes extra idő = a stretch2 (3x1136 dt = 13,632 us).
Változatok: ref (nincs várakozás), end (a végén), layer (rétegek között: W|C1, M1|C2, M2|C3; számítási bázis),
rot (a keverők közepén H-szendvics: forgatott bázis, 3 x 1136 dt)."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
from qiskit import qpy
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
MARK={101:'W',102:'M1',103:'M2',104:'END',105:'R1',106:'R2',107:'R3'}
GAP=1136*C.DT
PLANS={'ref':{},'end':{'END':3*GAP},'layer':{'W':GAP,'M1':GAP,'M2':GAP},'rot':{'R1':GAP,'R2':GAP,'R3':GAP}}
def load_marked(seed):
    isa=qpy.load(open(os.path.join(C.HERE,'isa12',f'km3_marked_seed{seed}.qpy'),'rb'))[0]
    return C.extract(isa,list(range(12)))
def apply_plan(ops,plan):
    out=[]
    for o in ops:
        if o[0]=='delay':
            k=MARK.get(int(round(o[2]/C.DT)))
            if k is None: out.append(o); continue
            sec=plan.get(k,0.0)
            if k=='END': sec=plan.get('END',0.0)/1.0   # az END-et minden qubitre egyformán (a plan már az összes)
            if sec>0: out.append(('delay',o[1],sec))
        else: out.append(o)
    return out
ALL=('T1','T2','ZZ','CZ','G1','SX','RO')
def drop(c): return tuple(x for x in ALL if x!=c)
WCOMBOS=[('all',ALL),('T1',('T1','RO')),('T2',('T2','RO')),('ZZ',('ZZ','RO')),('all-T1',drop('T1')),('all-T2',drop('T2')),('all-ZZ',drop('ZZ')),('all-SX',drop('SX'))]
if A.MODEL!='M0': WCOMBOS=[c for c in WCOMBOS if c[0] in ('all','T1','T2','ZZ','all-ZZ')]
OUT=os.path.join(C.HERE,f'wait_results{A.SUF}.json')
def run(ctx,P,seeds,variants,tws,tag0=''):
    res={}
    for sd in seeds:
        ops0,perm=load_marked(sd)
        for pl in variants:
            ops=apply_plan(ops0,PLANS[pl])
            for tw in tws:
                for fr in range(2 if tw else 1):
                    twt=(tw,7000+100*fr+sd%100) if tw else None
                    pv,pm,info=H.sim(ctx,f'km3m{sd}',P,tw=twt,ops_perm=(ops,perm),tag=f'wait_{pl}_{sd}')
                    res.setdefault((pl,tw or 'none'),[]).append(H.final(ctx,pv,pm,P,ctx.inst(f'cp_seq_r3_seed{sd}')))
    return {k:H.avg_metrics(v)|{'_n':len(v)} for k,v in res.items()}
def main(n_inst=1):
    ctx=H.Ctx(5)
    P0=A.base_params(); out=json.load(open(OUT)) if os.path.exists(OUT) else {}
    t00=time.time()
    for nm,ch in WCOMBOS:
        if nm in out: continue
        P=A.with_chan(P0,ch)
        r=run(ctx,P,(1013,1016)[:n_inst],['ref','end','layer','rot'],[None,'pauli'])
        out[nm]={f'{a}|{b}':v for (a,b),v in r.items()}
        json.dump(out,open(OUT,'w'),indent=1)
        H.log(f'wait {nm} done [{time.time()-t00:.0f}s] '+' '.join(f'{k}:v={v["valid"]:.3f}' for k,v in out[nm].items() if k.endswith('|none')))
if __name__=='__main__': main(int(sys.argv[1]) if len(sys.argv)>1 else 1)
