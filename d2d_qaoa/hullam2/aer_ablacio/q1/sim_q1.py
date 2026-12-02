"""A manifest áramköreinek szimulációja (M1, 7. futás kalibrációja): központi eloszlás minden áramkörre + paraméterváltozatok (burkoló) az 1013-as példány 0. keretén.
A visszafordítás előtti (mért bitek) eloszlást menti; a metrikákat a kiértékelő a maszk visszafordítása után számolja."""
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
VARS={'zz6':dict(zz_khz=6.0),'zz12':dict(zz_khz=12.0),'t1_x0.75':dict(t1_scale=P0.t1_scale*0.75),'t1_x1.25':dict(t1_scale=P0.t1_scale*1.25),
      'sx_0x':dict(sx_over=0.0),'sx_2x':dict(sx_over=2*P0.sx_over)}
def load(c): 
    qc=qpy.load(open(os.path.join(HERE,c['qpy_file']),'rb'))[0]; return C.extract(qc,RING)
def run(c,P,tag):
    ops,perm=load(c); pv,perm,info=H.sim(ctx,c['name'],P,ops_perm=(ops,perm),tag=tag)
    q=C.apply_readout(pv,ctx.cal.ro,P.ro_scale); return C.to_clbit(q,perm)
def metr(pvm,c):
    mask=c['meas_flip_clbit_mask']; 
    if mask: pvm=pvm[np.arange(4096)^mask]
    return C.metrics(pvm,ctx.inst(f"cp_seq_r3_seed{c['instance']}"))
def main():
    t0=time.time(); cen={}; mets={}
    for k,c in enumerate(man['circuits']):
        cen[c['name']]=run(c,P0,'q1c').astype(np.float32); mets[c['name']]=metr(cen[c['name']].astype(np.float64),c)
        print(k,c['name'],f'{time.time()-t0:.0f}s',flush=True)
    np.savez_compressed(os.path.join(HERE,'sim','central_pv.npz'),**cen)
    json.dump(mets,open(os.path.join(HERE,'sim','central_metrics.json'),'w'),indent=1)
    var={}
    for c in man['circuits']:
        if c['instance']!=1013 or c['frame']!=0: continue
        var[c['arm']]={}
        for vn,ov in VARS.items():
            P=Params(**{**P0.__dict__,**ov}); var[c['arm']][vn]=metr(run(c,P,'q1v_'+vn).astype(np.float32).astype(np.float64),c)
        print('var',c['arm'],f'{time.time()-t0:.0f}s',flush=True)
        json.dump(var,open(os.path.join(HERE,'sim','variants_1013.json'),'w'),indent=1)
main()
