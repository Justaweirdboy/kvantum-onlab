"""B. fázis: twirl-abláció csatornánként. Futtatás: python run_abl.py [N_INST] ; gyorsítótárazott (újraindítható).
Csatornakészlet x twirl-változat (none / pauli / pauli_x / z) x áramkör (W, γ=0 r=1, KM r=1, KM r=3).
Kimenet: abl_results.json (cellánként metrikák)."""
import sys; sys.dont_write_bytecode=True
import json, os, time
import numpy as np
import core as C, harness as H, ablib as A
from core import Params
C.set_low_priority()
RUN_CAL=int(os.environ.get('ABL_RUN','3'))     # melyik futás kalibrációja (3: J1/J2 twirl-adatok napja)
ALL=('T1','T2','ZZ','CZ','G1','SX','RO')
def drop(c): return tuple(x for x in ALL if x!=c)
COMBOS=[('all',ALL),('T1',('T1','RO')),('all-T1',drop('T1')),('G1',('G1','RO')),('SX',('SX','RO')),('ZZ',('ZZ','RO')),('T2',('T2','RO')),
        ('CZ',('CZ','RO')),('all-ZZ',drop('ZZ')),('all-SX',drop('SX')),('all-G1',drop('G1')),('all-CZ',drop('CZ')),('all-T2',drop('T2')),
        ('T1+T2',('T1','T2','RO'))]
# twirl-változatok és randomizációk száma
VARIANTS={'none':1,'pauli':2,'z':1,'pauli_x':2,'pauli_mix50':2}
VAR_COMBOS={'pauli':{'all','T1','G1','SX','ZZ','T2','CZ','all-T1','all-ZZ','all-SX','all-G1'},
            'pauli_x':{'all','T1','G1','SX','ZZ','all-T1','all-G1','all-SX'},
            'z':{'all','SX','ZZ'},
            'pauli_mix50':{'all','T1','G1','SX','all-T1'}}
OUT=os.path.join(C.HERE,f'abl_results{A.SUF}.json')
if A.MODEL!='M0':
    _keep={'all','T1','G1','SX','ZZ','all-T1','all-ZZ','all-SX'}
    COMBOS=[c for c in COMBOS if c[0] in _keep]
    VAR_COMBOS={k:(v&_keep) for k,v in VAR_COMBOS.items()}
    VAR_COMBOS['z']={'all'}
def main(n_inst=2,only_combos=None,extra=None):
    ctx=H.Ctx(RUN_CAL,arm='J1_main12' if RUN_CAL==3 else None)
    P0=A.base_params()
    res=json.load(open(OUT)) if os.path.exists(OUT) else {}
    t00=time.time()
    todo=[(nm,ch) for nm,ch in COMBOS if (not only_combos or nm in only_combos)]
    for vname in ['none','pauli','pauli_x','pauli_mix50','z']:
        for nm,ch in todo:
            if vname in VAR_COMBOS and nm not in VAR_COMBOS[vname]: continue
            P=A.with_chan(P0,ch)
            for circ in ['W','G0','R1','R3']:
                key=f'{nm}|{vname}|{circ}'
                if key in res: continue
                t0=time.time()
                res[key]=A.cell(ctx,circ,P,vname,n_inst,VARIANTS[vname])
                H.log(f'abl {key} valid={res[key]["valid"]:.4f} w0={res[key]["w0"]:.4f} w2={res[key]["w2"]:.4f} [{time.time()-t0:.0f}s, total {time.time()-t00:.0f}s]')
            json.dump(res,open(OUT,'w'),indent=1)
    return res
if __name__=='__main__':
    main(int(sys.argv[1]) if len(sys.argv)>1 else 2)
