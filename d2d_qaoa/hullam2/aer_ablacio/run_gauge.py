"""Opcionális mértéktrükk: regiszterenként, rétegenként közös véletlen Rz(phi) mind a 3 qubitre (a rétegek határán; az egy-gerjesztéses szektoron globális fázis).
A jelölt KM r=3 áramkör (432 CZ, várakozás nélkül) 3 randomizációja a referencia ellen; a modell ZZ/SX-erősségével és megnövelt koherens hibákkal (ZZ 100 kHz, SX 3%)."""
import sys; sys.dont_write_bytecode=True
import json, os
import numpy as np
from qiskit import qpy
import core as C, harness as H, ablib as A, run_wait as RW
from core import Params
C.set_low_priority()
def main():
    ctx=H.Ctx(5); res={}
    ops_ref,perm_ref=RW.load_marked(1013)
    ops_ref=RW.apply_plan(ops_ref,RW.PLANS['ref'])
    base=A.base_params()
    for lab,over,ch in [('fitted',{},C.ALL_CHANS),('ZZ100+SX3%',dict(zz_khz=100.0,sx_over=0.03),C.ALL_CHANS),('ZZ100 only',dict(zz_khz=100.0),('ZZ','RO'))]:
        P=A.with_chan(Params(**{**base.__dict__,**over}),ch)
        pv,perm,info=H.sim(ctx,'km3m1013',P,ops_perm=(ops_ref,perm_ref),tag='gauge_ref')
        r0=H.final(ctx,pv,perm,P,ctx.inst('cp_seq_r3_seed1013')); rows=[]
        for f in range(3):
            isa=qpy.load(open(os.path.join(C.HERE,'isa12',f'km3_gauge_seed1013_f{f}.qpy'),'rb'))[0]
            ops,pm=C.extract(isa,list(range(12))); ops=RW.apply_plan(ops,RW.PLANS['ref'])
            ip=C.to_clbit(C.ideal_probs(ops),pm); assert abs(C.metrics(ip,ctx.inst('cp_seq_r3_seed1013'))['p_opt_raw']-ctx.meta['circuits']['cp_seq_r3_seed1013']['ideal']['p_opt'])<1e-6
            pv,perm,info=H.sim(ctx,f'km3g{f}',P,ops_perm=(ops,pm),tag=f'gauge_f{f}')
            rows.append(H.final(ctx,pv,perm,P,ctx.inst('cp_seq_r3_seed1013')))
        res[lab]=dict(ref=r0,gauge=H.avg_metrics(rows),frames=rows)
        H.log(f'gauge {lab}: ref valid {r0["valid"]:.4f} w2 {r0["w2"]:.4f} | gauge valid {res[lab]["gauge"]["valid"]:.4f} w2 {res[lab]["gauge"]["w2"]:.4f}')
        json.dump(res,open(os.path.join(C.HERE,'gauge_results.json'),'w'),indent=1)
main()
