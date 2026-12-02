"""B1. fázis: a twirl-fordítás ismeretlen részlete: a Pauli-beszúrások f hányada külön fizikai impulzus (a többi összevonódik). Csak a 3. futás twirl-eltolódásaira
illesztve (1 szabad paraméter, külön jelölt interpretációs paraméter), a modell többi paramétere a fit_A-é."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
ref=json.load(open('measured_ref.json'))
MEASD={'W':('J2_A1','J2_notwirl'),'G0':('J2_A1','J2_notwirl'),'R3':('J2_A1','J2_notwirl'),'R1':('J1_main12','J4_notwirl12')}
def main(fs=(25,50,75,100)):
    ctx=H.Ctx(3,arm='J1_main12'); P=A.base_params(); out={}
    for f in fs:
        row={}
        for c in ('W','G0','R1','R3'):
            n=A.cell(ctx,c,P,'none',1,1); t=A.cell(ctx,c,P,f'pauli_mix{f}',1,3)
            row[c]=dict(none=n,tw=t,d={k:t[k]-n[k] for k in ('w0','w2','w3','valid')})
        out[str(f)]=row
        H.log(f'fitC f={f}%: '+' '.join(f'{c}: dP0 {100*row[c]["d"]["w0"]:.2f} dP2 {100*row[c]["d"]["w2"]:.2f} dV {100*row[c]["d"]["valid"]:.2f}' for c in row))
        json.dump(out,open(f'fit_C_scan{A.SUF or "_M0"}.json','w'),indent=1)
main()
