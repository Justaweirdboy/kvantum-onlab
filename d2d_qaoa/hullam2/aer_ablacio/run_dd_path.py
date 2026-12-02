"""E-F. fázis: DD-változatok és út-keverő. 
DD: KM r=3 (és W, γ=0 r=1) XpXm / XY4 / eltolt XY4 (XY4s) a csatornakészletekkel és a ZZ-erősség söprésével (ZZ nélkül / 10 / 25 / 50 / 100 kHz).
Út: a 349 CZ-s út-keverő (isa12/path_seed*.qpy: út 01-12, keresett elrendezés, újrahangolt rámpa) a 393 CZ-s alappal szemben."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
from qiskit import qpy
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
ALL=('T1','T2','ZZ','CZ','G1','SX','RO')
def drop(c): return tuple(x for x in ALL if x!=c)
OUT_DD=os.path.join(C.HERE,f'dd_results{A.SUF}.json'); OUT_PATH=os.path.join(C.HERE,f'path_results{A.SUF}.json')
def run_dd(n_inst=2):
    ctx=H.Ctx(3,arm='J1_main12'); P0=A.base_params()
    res=json.load(open(OUT_DD)) if os.path.exists(OUT_DD) else {}
    t00=time.time()
    sets=[('all',ALL,None)]
    sets+=[(f'all@zz{z}',ALL,z) for z in (25,50)]
    for tw in ('none','pauli'):
        for dd in (None,'XpXm','XY4','XY4s'):
            for lab,ch,z in (sets if tw=='none' else sets[:1]):
                key=f'{lab}|{tw}|{dd or "noDD"}'
                if key in res: continue
                P=A.with_chan(P0,ch)
                if z is not None: P=Params(**{**P.__dict__,'zz_khz':float(z)})
                rows=[]
                for circ,ni in (('W',1),('G0',1),('R3',n_inst)):
                    insts=A.SEEDS_INST[:ni]
                    for sd in insts:
                        nm=A.CIRC[circ].format(s=sd)
                        frames=[None] if tw=='none' else [('pauli',7000+100*f+sd%100) for f in range(1)]
                        mm=[]
                        for twt in frames:
                            pv,perm,info=H.sim(ctx,nm,P,tw=twt,dd=dd)
                            mm.append(H.final(ctx,pv,perm,P,ctx.inst(nm)))
                        rows.append((circ,H.avg_metrics(mm)|{'n_dd':info.get('n_dd',0)}))
                out={}
                for circ in ('W','G0','R3'):
                    rr=[r for c,r in rows if c==circ]; out[circ]=H.avg_metrics(rr)
                res[key]=out
                json.dump(res,open(OUT_DD,'w'),indent=1)
                H.log(f'dd {key} R3 valid={out["R3"]["valid"]:.4f} w0={out["R3"]["w0"]:.4f} w2={out["R3"]["w2"]:.4f} ndd={out["R3"]["n_dd"]:.0f} [{time.time()-t00:.0f}s]')
    return res
def run_path(n_inst=2,cal_run=7):
    ctx=H.Ctx(5,cal_run=cal_run); P0=A.base_params()   # ISA/példányok: 5. futás csomagja; kalibráció+SPAM: 7. futás
    res=json.load(open(OUT_PATH)) if os.path.exists(OUT_PATH) else {}
    for sd in (1013,1016,1019)[:n_inst]:
        isa=qpy.load(open(os.path.join(C.HERE,'isa12',f'path_seed{sd}.qpy'),'rb'))[0]
        ops_p,perm_p=C.extract(isa,list(range(12)))
        # ellenőrzés: zajmentes eloszlás P(opt) az újrahangolt rámpával
        ip=C.to_clbit(C.ideal_probs(ops_p),perm_p)
        inst=ctx.inst(f'cp_seq_r3_seed{sd}')
        ideal_path=C.metrics(ip,inst)
        base_name=f'cp_seq_r3_seed{sd}'
        for lab,ch in (('all',ALL),('all-ZZ',drop('ZZ')),('all-T1',drop('T1')),('all-T2',drop('T2'))):
            P=A.with_chan(P0,ch)
            for kind in ('base393','path349'):
                key=f'{lab}|{kind}|{sd}'
                if key in res: continue
                if kind=='base393':
                    pv,perm,info=H.sim(ctx,base_name,P)
                else:
                    pv,perm,info=H.sim(ctx,f'path{sd}',P,ops_perm=(ops_p,perm_p),tag='path')
                m=H.final(ctx,pv,perm,P,inst)
                res[key]=dict(m,n_cz=info['n_cz'],dur_us=info['dur_us'],ideal_p_opt=(ideal_path['p_opt_raw'] if kind=='path349' else ctx.meta['circuits'][base_name]['ideal']['p_opt']))
                json.dump(res,open(OUT_PATH,'w'),indent=1)
                H.log(f'path {key} valid={m["valid"]:.4f} raw={m["p_opt_raw"]:.4f} post={m["p_opt_post"]:.4f} cz={info["n_cz"]} dur={info["dur_us"]:.2f}')
    return res
if __name__=='__main__':
    which=sys.argv[1] if len(sys.argv)>1 else 'both'
    if which in ('dd','both'): run_dd()
    if which in ('path','both'): run_path()
