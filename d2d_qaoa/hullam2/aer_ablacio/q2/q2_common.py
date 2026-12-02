"""Q2 közös definíciók (terv_q2.md). A Q1 közös függvényeit a ../q1 mappából importálja (a Q1 fájljait nem módosítja)."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); AER=os.path.dirname(HERE); Q1=os.path.join(AER,'q1'); sys.path.insert(0,AER); sys.path.insert(0,Q1)
import json, math
import numpy as np
import q1_common as Q1C          # metrics_from_pv, opt_inst
import eval_q1 as E1             # p1_per_clbit
INST=(1013,1016,1019); METRICS=('valid','w0','w2','p_opt_post','p_opt_raw')
FRAME_ARMS={'merged','explicit','explicit_delay','leak_nomask','leak_mask'}
ARMS=['none','none_aa','merged','explicit','explicit_delay','leak_nomask','leak_mask','runtime_twirl','none_C']
SHOTS_ARM_INST={'none':1536,'none_aa':1536,'merged':1024,'explicit':1536,'explicit_delay':1536,'leak_nomask':2048,'leak_mask':2048,'runtime_twirl':1536,'none_C':1536}
CONTRASTS=[('explicit','explicit_delay'),('merged','none'),('explicit','none'),('explicit_delay','none'),('explicit_delay','merged'),('leak_nomask','merged'),('leak_mask','leak_nomask'),
           ('none_aa','none'),('none_C','none'),('runtime_twirl','none'),('runtime_twirl','none_C')]
def cname(a,b): return f"{a} - {b}"
def circ_for(arm,sd,frame=None):
    base={'none':'none','none_aa':'none','none_C':'none','runtime_twirl':'none'}
    if arm in base: return f'none__i{sd}'
    return f'{arm}__i{sd}__f{frame}'
def arm_circuits(man,arm,sd):
    if arm in ('none','none_aa','none_C','runtime_twirl'): return [f'none__i{sd}']
    return [c['name'] for c in man['circuits'] if c['arm']==arm and c['instance']==sd]
def accumulate(jobs):
    """jobs: {"A":[pub],...}; pub: {circuit, arm, shots, counts, round?}. Vissza: kör szerinti és összevont (arm, circuit) eloszlások + lövésszámok."""
    rnd={}; pool={}
    for j,pubs in jobs.items():
        for p in pubs:
            for key,d in (((p['arm'],p['circuit'],p.get('round')),rnd),((p['arm'],p['circuit']),pool)):
                a=d.setdefault(key,np.zeros(4096))
                for k,n in p['counts'].items(): a[int(k.replace(' ',''),2)]+=n
    f=lambda d:({k:v/v.sum() for k,v in d.items()},{k:float(v.sum()) for k,v in d.items()})
    (pr,sr),(pp,sp)=f(rnd),f(pool); return pr,sr,pp,sp
def load_counts(path):
    d=json.load(open(path)); return accumulate(d['jobs'])
def unit_metrics(pr,pp,man):
    """Egységek (példány i, kör/keret k): {arm: {metrika: (3,4) tömb}}. Keretes karok: a k. keret áramköre; nem keretes: a k. kör pubja."""
    byn={c['name']:c for c in man['circuits']}; U={a:{m:np.zeros((3,4)) for m in METRICS} for a in ARMS}
    for a in ARMS:
        for ii,sd in enumerate(INST):
            for k in range(4):
                if a in ('none','none_aa','none_C','runtime_twirl'): pv=pr[(a,f'none__i{sd}',k)]; mask=0
                else: cn=f'{a}__i{sd}__f{k}'; pv=pp[(a,cn)]; mask=byn[cn]['meas_flip_clbit_mask']
                m=Q1C.metrics_from_pv(pv,sd,mask)
                for mm in METRICS: U[a][mm][ii,k]=m[mm]
    return U
def arm_inst_metrics(pv,man):
    byn={c['name']:c for c in man['circuits']}; ai={}; fr={}
    for arm in ARMS:
        for sd in INST:
            lst=[]
            for cn in arm_circuits(man,arm,sd):
                m=Q1C.metrics_from_pv(pv[(arm,cn)],sd,byn[cn]['meas_flip_clbit_mask'] if cn in byn else 0); lst.append(m)
            fr[(arm,sd)]=lst; ai[(arm,sd)]={mm:float(np.mean([x[mm] for x in lst])) for mm in METRICS}
    return ai,fr
def contrast_values(ai): return {cname(a,b):{m:float(np.mean([ai[(a,i)][m]-ai[(b,i)][m] for i in INST])) for m in METRICS} for a,b in CONTRASTS}
