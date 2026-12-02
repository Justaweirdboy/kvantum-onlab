"""G. fázis: a Q1-típusú (3. hullám) QPU-job karonkénti szimulációja a végső modellel és a 7. futás kalibrációjával/SPAM-jával.
Példányok: 1013, 1016, 1019 (a P(opt) ezek átlaga). A karok: twirl-karok, várakozási karok, DD-karok, út-keverő. Kimenet: pred_arms.json (nyers modellkimenet, sáv nélkül)."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
from qiskit import qpy
import core as C, harness as H, ablib as A, variants as VR
import run_wait as RW
C.set_low_priority()
OUT=os.path.join(C.HERE,f'pred_arms{A.SUF}.json')
INST=(1013,1016,1019)
def sym_ro(cal):
    """Mérés-twirl: a kiolvasási aszimmetria szimmetrizálása (véletlen X a mérés előtt, utólag bitfordítás): p01=p10=(p01+p10)/2 (+ az X impulzus hibáját elhanyagoljuk)."""
    ro=cal.ro.copy(); m=ro.mean(1,keepdims=True); return np.repeat(m,2,axis=1)
def arm_run(ctx,P,names_ops,tw=None,dd=None,frames=2,ro=None,tag=''):
    """names_ops: [(név, (ops,perm) vagy None, inst)] -> átlagolt metrikák a példányokon és randomizációkon."""
    rows=[]
    for nm,opsperm,inst in names_ops:
        for f in range(frames if tw else 1):
            twt=(tw,7000+100*f+int(nm[-4:])%100) if tw else None
            pv,perm,info=H.sim(ctx,nm,P,tw=twt,dd=dd,ops_perm=opsperm,tag=tag)
            if ro is not None:
                q=C.apply_readout(pv,ro,P.ro_scale); m=C.metrics(C.to_clbit(q,perm),inst)
            else:
                m=H.final(ctx,pv,perm,P,inst)
            rows.append(m)
    out=H.avg_metrics(rows); out['_n']=len(rows)
    out['_sd_frames']={k:float(np.std([r[k] for r in rows],ddof=1)) if len(rows)>1 else 0.0 for k in ('valid','w0','w2','p_opt_post')}
    out.update(n_cz=info['n_cz'],dur_us=info['dur_us'],n_dd=info.get('n_dd',0))
    return out
def main():
    ctx=H.Ctx(5,cal_run=7); P=A.base_params()   # ISA/példányok az 5. futás csomagjából (1013/1016/1019), kalibráció+SPAM a 7. futásból
    cal=ctx.cal
    # alap R3 áramkörök: a 7. futás ISA-ja (anchor), a példányok sorrendjében
    base=[(f'cp_seq_r3_seed{sd}',None,ctx.inst(f'cp_seq_r3_seed{sd}')) for sd in INST]
    res=json.load(open(OUT)) if os.path.exists(OUT) else {}
    def do(key,fn):
        if key in res: return
        t0=time.time(); res[key]=fn(); json.dump(res,open(OUT,'w'),indent=1)
        r=res[key]; H.log(f'pred {key}: valid {r["valid"]:.3f} w0 {r["w0"]:.3f} w2 {r["w2"]:.3f} post {r["p_opt_post"]:.3f} [{time.time()-t0:.0f}s]')
    # twirl-karok
    do('twirl|none',lambda:arm_run(ctx,P,base))
    do('twirl|pauli_merged',lambda:arm_run(ctx,P,base,tw='pauli'))
    do('twirl|pauli_explicit',lambda:arm_run(ctx,P,base,tw='pauli_x'))
    do('twirl|pauli_runtimelike50',lambda:arm_run(ctx,P,base,tw='pauli_mix50'))
    do('twirl|pauli_merged+meas',lambda:arm_run(ctx,P,base,tw='pauli',ro=sym_ro(cal)))
    do('twirl|z_only',lambda:arm_run(ctx,P,base,tw='z'))
    # várakozási karok (jelölt áramkör, 432 CZ)
    for pl in ('ref','end','layer','rot'):
        def f(pl=pl):
            nops=[]
            for sd in (1013,1016):
                ops0,perm=RW.load_marked(sd); ops=RW.apply_plan(ops0,RW.PLANS[pl])
                nops.append((f'km3m{sd}',(ops,perm),ctx.inst(f'cp_seq_r3_seed{sd}')))
            return arm_run(ctx,P,nops,tag=f'wait_{pl}')
        do(f'wait|{pl}',f)
    # DD-karok (twirl nélkül; alap 393 CZ)
    for dd in ('XpXm','XY4','XY4s'):
        do(f'dd|{dd}',lambda dd=dd:arm_run(ctx,P,base,dd=dd))
    # ZZ-burkoló (a ZZ-skála bizonytalansága: M1 rács 6 és 12 kHz, a 9 kHz mellett) a ZZ-érzékeny karokra: várakozás és DD
    from core import Params
    for z in (6.0,12.0):
        Pz=Params(**{**P.__dict__,'zz_khz':z})
        for pl in ('end','layer','rot'):
            def f(pl=pl,Pz=Pz,z=z):
                nops=[]
                for sd in (1013,1016):
                    ops0,perm=RW.load_marked(sd); ops=RW.apply_plan(ops0,RW.PLANS[pl])
                    nops.append((f'km3m{sd}',(ops,perm),ctx.inst(f'cp_seq_r3_seed{sd}')))
                return arm_run(ctx,Pz,nops,tag=f'wait_{pl}')
            do(f'wait|{pl}|zz{int(z)}',f)
        for dd in ('XpXm','XY4','XY4s'):
            do(f'dd|{dd}|zz{int(z)}',lambda dd=dd,Pz=Pz:arm_run(ctx,Pz,base,dd=dd))
    # út-keverő
    def path():
        nops=[]
        for sd in INST:
            isa=qpy.load(open(os.path.join(C.HERE,'isa12',f'path_seed{sd}.qpy'),'rb'))[0]
            ops,perm=C.extract(isa,list(range(12)))
            nops.append((f'path{sd}',(ops,perm),ctx.inst(f'cp_seq_r3_seed{sd}')))
        return arm_run(ctx,P,nops,tag='path')
    do('path|path349',path)
    return res
if __name__=='__main__': main()
