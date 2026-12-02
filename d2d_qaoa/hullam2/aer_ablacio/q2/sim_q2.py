"""A Q2 áramkörök szimulációja (M1; leíró M1b; paraméterváltozatok). SZŰKÍTÉS (a gép terheltsége miatt): csak az 1013-as példány 0. keretén, karonként 1 áramkör:
none, merged, explicit, explicit_delay, leak_nomask, leak_mask. A többi példány/keret jóslata ezekből származik (a q2_model.py a mért-bit eloszlást az áramkör saját mérési
permutációjával és maszkjával állítja elő a kiolvasás előtti eloszlásból; a leak_mask mintaáramkör szimulációja az analitikus X-alkalmazás ellenőrzése). Kimenet: sim/central_pre.npz
(kiolvasás előtti, helyi qubitsorrend), central_metrics.json, variants_1013.json, m1b_metrics.json."""
import sys, os; sys.dont_write_bytecode=True
os.environ['MODEL']='M1'
HERE=os.path.dirname(os.path.abspath(__file__)); AER=os.path.dirname(HERE); sys.path.insert(0,AER)
import json, time, numpy as np
from qiskit import qpy
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
ctx=H.Ctx(5,cal_run=7); P0=A.base_params(); RING=list(ctx.cal.phys)
man=json.load(open(os.path.join(HERE,'circuits_manifest.json')))
VARS={'zz6':dict(zz_khz=6.0),'zz12':dict(zz_khz=12.0),'t1_x0.75':dict(t1_scale=P0.t1_scale*0.75),'t1_x1.25':dict(t1_scale=P0.t1_scale*1.25),'sx_0x':dict(sx_over=0.0),'sx_2x':dict(sx_over=2*P0.sx_over)}
M1B=dict(t1_scale=P0.t1_scale*1.67)
SIMARMS=['none','merged','explicit','explicit_delay','leak_nomask','leak_mask']
def run(c,P,tag):
    qc=qpy.load(open(os.path.join(HERE,c['qpy_file']),'rb'))[0]; ops,perm=C.extract(qc,RING)
    pv,perm,info=H.sim(ctx,c['name'],P,ops_perm=(ops,perm),tag=tag); return pv,perm
def post(pre,perm,P): return C.to_clbit(C.apply_readout(pre,ctx.cal.ro,P.ro_scale),perm)
def metr(pvm,c):
    m=c['meas_flip_clbit_mask']
    if m: pvm=pvm[np.arange(4096)^m]
    return C.metrics(pvm,ctx.inst(f"cp_seq_r3_seed{c['instance']}"))
def main():
    t0=time.time(); pre={}; cmet={}; var={}; mb={}
    first={c['arm']:c for c in man['circuits'] if c['instance']==1013 and c['frame']==0}
    for a in SIMARMS:
        c=first[a]; p,perm=run(c,P0,'q2c'); pre[a]=p.astype(np.float32); cmet[a]=metr(post(p,perm,P0),c); print('central',a,f'{time.time()-t0:.0f}s',flush=True)
        np.savez_compressed(os.path.join(HERE,'sim','central_pre.npz'),**pre); json.dump(cmet,open(os.path.join(HERE,'sim','central_metrics.json'),'w'),indent=1)
    for a in ('explicit','explicit_delay','none','merged'):
        c=first[a]; var[a]={}
        for vn,ov in VARS.items():
            P=Params(**{**P0.__dict__,**ov}); p,perm=run(c,P,'q2v_'+vn); var[a][vn]=metr(post(p,perm,P),c)
        print('var',a,f'{time.time()-t0:.0f}s',flush=True); json.dump(var,open(os.path.join(HERE,'sim','variants_1013.json'),'w'),indent=1)
    for a in ('none','merged','explicit','explicit_delay'):
        P=Params(**{**P0.__dict__,**M1B}); c=first[a]; p,perm=run(c,P,'q2m1b'); mb[a]=metr(post(p,perm,P),c)
        json.dump(mb,open(os.path.join(HERE,'sim','m1b_metrics.json'),'w'),indent=1)
    print('done',f'{time.time()-t0:.0f}s')
main()
