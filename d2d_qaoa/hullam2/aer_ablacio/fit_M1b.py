"""M1 finomítás: zz=9 kHz pont a rácshoz (a 6 és 12 kHz közötti minimum), majd a végső M1 kiválasztása."""
import sys; sys.dont_write_bytecode=True
import json
import numpy as np
import fit_M1 as F
from core import Params
import harness as H
out=json.load(open('fit_M1_scan.json'))
for z in (9,):
    P=Params(**{**F.M0.__dict__,'zz_khz':float(z)})
    c,d=F.chi(P); out.append(dict(zz=z,phi=F.M0.phi_scale,chi2=c,det=d)); H.log(f'fitM1 zz={z} phi={F.M0.phi_scale:.2f} chi2={c:.1f} {d}')
json.dump(out,open('fit_M1_scan.json','w'),indent=1)
b=min(out,key=lambda r:r['chi2'])
P=dict(json.load(open('fit_A_best.json'))['P']); P['zz_khz']=b['zz']; P['phi_scale']=b['phi']
json.dump(dict(P=P,chi2=b['chi2'],note='M1 = M0 + (zz_khz, phi_scale) a rács legjobb pontja az 5. futás R3/stretch2/stretch3 adatán (ezekre már nem mintán kívüli)',grid=out),open('fit_M1.json','w'),indent=1)
print('M1',P,b['chi2'])
