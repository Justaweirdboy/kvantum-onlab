"""Horgony: a kész modell (fit_A) a 4. futás twirl nélküli mélységsorán + W+várakozás (illesztett adatok) és a 3. futás J2_notwirl-jén, mért értékek mellett.
(R6 nem volt az illesztésben: kis, mintán belüli ellenőrzés.)"""
import sys; sys.dont_write_bytecode=True
import json, os, time
import core as C, harness as H, ablib as A
C.set_low_priority()
def main():
    P=A.base_params(); out={}
    c4=H.Ctx(4)
    for fam,fmt,fitted in [('W','w_only_r0_seed{s}',True),('G0','gamma0_cp_seq_r1_seed{s}',True),('R1','cp_seq_r1_seed{s}',True),('R2','cp_seq_r2_seed{s}',False),('R3','cp_seq_r3_seed{s}',True),('R4','cp_seq_r4_seed{s}',False),('R6','cp_seq_r6_seed{s}',False)]:
        seeds=(1013,) if fam in ('R6','R4','W') else (1013,1016)
        sims=[];ms=[]
        for sd in seeds:
            nm=fmt.format(s=sd); pv,perm,info=H.sim(c4,nm,P); sims.append(H.final(c4,pv,perm,P,c4.inst(nm)))
        meas=json.load(open('measured_ref.json'))[f'J4_notwirl12|{fam}']
        out[f'J4_notwirl12|{fam}']=dict(sim=H.avg_metrics(sims),meas={k:v for k,v in meas.items() if not k.startswith('_')},fitted=fitted)
        H.log(f'anchor {fam}: valid sim {out[f"J4_notwirl12|{fam}"]["sim"]["valid"]:.3f} meas {meas["valid"]:.3f}')
    for nm,key in [('wdelay12_match_r3','WD16'),('wdelay12_match_r4','WD21')]:
        pv,perm,info=H.sim(c4,nm,P); m=H.final(c4,pv,perm,P,None)
        out[f'J4_notwirl12|{key}']=dict(sim=m,meas=json.load(open('measured_ref.json'))[f'J4_notwirl12|{key}'],fitted=True)
    json.dump(out,open(f'anchor_results{A.SUF or "_M0"}.json','w'),indent=1)
main()
