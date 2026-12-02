"""ZZ-erősség söprés (ellenőrzés: a ZZ növelésével a twirl-ΔP2 illeszthető-e anélkül, hogy a twirl nélküli adat romlana?). KM r=3, 1013, 3. futás kalibrációja."""
import sys; sys.dont_write_bytecode=True
import json, os
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
def main():
    ctx=H.Ctx(3,arm='J1_main12'); base=A.base_params(); res={}
    ref=json.load(open('measured_ref.json'))
    for z in (0,33,66,100,150):
        P=Params(**{**base.__dict__,'zz_khz':float(z)})
        n=A.cell(ctx,'R3',P,'none',1,1); t=A.cell(ctx,'R3',P,'pauli',1,2)
        res[str(z)]=dict(none=n,pauli=t)
        H.log(f'zzsweep {z} kHz: none valid {n["valid"]:.3f} w2 {n["w2"]:.3f} | pauli dP0 {100*(t["w0"]-n["w0"]):.2f} dP2 {100*(t["w2"]-n["w2"]):.2f} dV {100*(t["valid"]-n["valid"]):.2f}')
        json.dump(res,open('zzsweep_results.json','w'),indent=1)
main()
