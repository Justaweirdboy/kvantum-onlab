"""M1: az M0 (3-4. futás) modell ZZ- és Tφ-skálájának újrabecslése az 5. futás stretch-adatán (KM r=3 + stretch2/3, 1013-as példány).
FIGYELEM: ez már NEM mintán kívüli az 5. futás stretch-pontjaira; az M0 mintán kívüli eredménye külön, változatlanul szerepel (oos_results.json).
A 6-7. futás (sima KM r=3) az M1-re is mintán kívüli. Rács: zz in {0,6,12,18,24} kHz (phi=M0), majd phi_scale {0.8,1.3} zz in {0,12}."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
ref=json.load(open('measured_ref.json'))
ctx=H.Ctx(5)
M0=A.base_params()
def chi(P):
    tot=0; det={}
    for fam,nm,key in [('R3','cp_seq_r3_seed1013','J5_m3test|R3'),('S2','cp_seq_stretch2_r3_seed1013','J5_m3test|S2'),('S3','cp_seq_stretch3_r3_seed1013','J5_m3test|S3')]:
        pv,perm,info=H.sim(ctx,nm,P); m=H.final(ctx,pv,perm,P,ctx.inst(nm)); det[fam]={k:round(m[k],4) for k in ('valid','w0','w2')}
        for o in ('valid','w0','w2'):
            p=ref[key][o]; s=np.hypot(np.sqrt(max(p*(1-p),1e-3)/(2048*5)),0.01)
            tot+=((m[o]-p)/s)**2
    return tot,det
def main():
    pts=[(z,M0.phi_scale) for z in (0,6,12,18,24)]+[(0,0.8),(0,1.3),(12,0.8),(12,1.3)]
    out=[]
    for z,ph in pts:
        P=Params(**{**M0.__dict__,'zz_khz':float(z),'phi_scale':float(ph)})
        c,d=chi(P); out.append(dict(zz=z,phi=ph,chi2=c,det=d)); H.log(f'fitM1 zz={z} phi={ph:.2f} chi2={c:.1f} {d}')
        json.dump(out,open('fit_M1_scan.json','w'),indent=1)
    b=min(out,key=lambda r:r['chi2'])
    P=dict(json.load(open('fit_A_best.json'))['P']); P['zz_khz']=b['zz']; P['phi_scale']=b['phi']
    json.dump(dict(P=P,chi2=b['chi2'],note='M1 = M0 + (zz_khz, phi_scale) a rács legjobb pontja az 5. futás R3/stretch2/stretch3 adatán (nem mintán kívüli ezekre)',grid=out),open('fit_M1.json','w'),indent=1)
    print('M1',P)
if __name__=='__main__': main()
