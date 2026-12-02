"""B0. fázis: az EXTRA (a hét csatornán kívüli, külön jelölt) X11 csatorna erősségének (q11 = a fizikai |11> -> egyszeres gerjesztés valószínűsége CZ-nként)
illesztése KIZÁRÓLAG a 3. futás twirl-eltolódásaira (J2_A1 - J2_notwirl: KM r=3, γ=0 r=1, csak W; J1-J4: KM r=1). A 4-7. futás érintetlen."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
ALLX=('T1','T2','ZZ','CZ','G1','SX','RO','X11')
ref=json.load(open('measured_ref.json'))
MEASD={'W':('J2_A1','J2_notwirl'),'G0':('J2_A1','J2_notwirl'),'R3':('J2_A1','J2_notwirl'),'R1':('J1_main12','J4_notwirl12')}
def mdelta(c):
    a,b=ref[f'{MEASD[c][0]}|{c}'],ref[f'{MEASD[c][1]}|{c}']
    return {k:a[k]-b[k] for k in ('w0','w2','valid')}
def main(qs=(0.0,0.004,0.008,0.012,0.016)):
    ctx=H.Ctx(3,arm='J1_main12'); P0=A.base_params(); out={}
    for q in qs:
        P=A.with_chan(Params(**{**P0.__dict__,'q11':q}),ALLX)
        row={}
        for c in ('W','G0','R1','R3'):
            n=A.cell(ctx,c,P,'none',1,1); t=A.cell(ctx,c,P,'pauli',1,3)
            row[c]=dict(none=n,tw=t,d={k:t[k]-n[k] for k in ('w0','w2','valid')})
        out[str(q)]=row
        H.log(f'fitB q11={q}: '+' '.join(f'{c}: dP0 {100*row[c]["d"]["w0"]:.2f} dP2 {100*row[c]["d"]["w2"]:.2f} dV {100*row[c]["d"]["valid"]:.2f}' for c in row))
        json.dump(dict(scan=out,meas={c:mdelta(c) for c in MEASD}),open('fit_B_scan.json','w'),indent=1)
main()
