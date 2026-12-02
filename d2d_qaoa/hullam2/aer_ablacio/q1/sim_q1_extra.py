"""Kiegészítő szimulációk (terv_q1_v3.md): (1) H3b tábla: wait|end és wait|rot, 3 példány, egységes ZZ {0,4,6,9,12} kHz; (2) élenkénti kalibrált ZZ (7. futás) a wait és twirl|none karokon;
(3) az 5. futás stretch2/3 áramkörei egységes 9 kHz-cel és az 5. futás élenkénti kalibrált ZZ-jével (összevetés a mérttel)."""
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
def zz_edges(run_n):
    r=C.load_run(run_n); cal=C.make_cal(r); g=r['results'][next(iter(r['results']))]['calibration_at_job_time']['general']
    zz={x['name']:x['value'] for x in g if x['name'].startswith('zz_')}; out=[]
    for (a,b) in cal.edges:
        pa,pb=cal.phys[a],cal.phys[b]; out.append(1e6*zz.get(f'zz_{pa}{pb}',zz.get(f'zz_{pb}{pa}')))   # GHz -> kHz
    return tuple(out)
def metr(pvm,c):
    mask=c['meas_flip_clbit_mask']
    if mask: pvm=pvm[np.arange(4096)^mask]
    return C.metrics(pvm,ctx.inst(f"cp_seq_r3_seed{c['instance']}"))
def run(c,P,tag,cx=ctx):
    qc=qpy.load(open(os.path.join(HERE,c['qpy_file']),'rb'))[0]; ops,perm=C.extract(qc,RING)
    pv,perm,info=H.sim(cx,c['name'],P,ops_perm=(ops,perm),tag=tag); return C.to_clbit(C.apply_readout(pv,cx.cal.ro,P.ro_scale),perm)
def main():
    t0=time.time(); out=dict(h3b={},calibrated={},stretch={}); z7=zz_edges(7); z5=zz_edges(5)
    out['zz_edges_run7_khz']=z7; out['zz_edges_run5_khz']=z5
    for z in (0,4,6,9,12):
        out['h3b'][str(z)]={}
        for c in man['circuits']:
            if c['arm'] in ('wait|end','wait|rot'):
                P=Params(**{**P0.__dict__,'zz_khz':float(z)}); out['h3b'][str(z)][c['name']]=metr(run(c,P,'q1c' if z==9 else f'q1h3b{z}'),c)
        print('h3b',z,f'{time.time()-t0:.0f}s',flush=True)
        json.dump(out,open(os.path.join(HERE,'sim','extra.json'),'w'),indent=1)
    Pc=Params(**{**P0.__dict__,'zz_edge':z7})
    for c in man['circuits']:
        if c['arm'].startswith('wait|') or c['arm']=='twirl|none': out['calibrated'][c['name']]=metr(run(c,Pc,'q1calzz'),c)
    print('cal',f'{time.time()-t0:.0f}s',flush=True)
    # stretch (5. futás): egységes 9 vs kalibrált (5. futás) ZZ, 1013/1016
    c5=H.Ctx(5); Pc5=Params(**{**P0.__dict__,'zz_edge':z5})
    for nm in ('cp_seq_stretch2_r3_seed1013','cp_seq_stretch3_r3_seed1013','cp_seq_stretch2_r3_seed1016','cp_seq_stretch3_r3_seed1016'):
        for lab,P in (('uniform9',P0),('calibrated',Pc5)):
            pv,perm,info=H.sim(c5,nm,P); out['stretch'].setdefault(nm,{})[lab]=H.final(c5,pv,perm,P,c5.inst(nm))
        out['stretch'][nm]['measured']={k:v for k,v in H.measured_metrics(c5.run,'J5_m3test',nm,c5.inst(nm))[0].items()}
    json.dump(out,open(os.path.join(HERE,'sim','extra.json'),'w'),indent=1); print('done',f'{time.time()-t0:.0f}s')
main()
