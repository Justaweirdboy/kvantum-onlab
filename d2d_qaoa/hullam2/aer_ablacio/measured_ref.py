"""Mért referenciaértékek (nyers counts, readout-korrekció nélkül) a 3-7. futásból: regiszterenkénti súlyok, érvényes arány, utószűrt P(opt),
twirl-/DD-eltolódások. Csak olvas."""
import sys; sys.dont_write_bytecode=True
import json, os
import numpy as np
import core as C, harness as H
SEEDS=[1013,1016,1019,1020,1021]
def grp(ctx,arm,fmt,seeds=SEEDS):
    rows=[];ns=[]
    for sd in seeds:
        nm=fmt.format(s=sd)
        if nm not in ctx.meta['circuits']: continue
        try: m,n=H.measured_metrics(ctx.run,arm,nm,ctx.inst(nm))
        except KeyError: continue
        rows.append(m); ns.append(n)
    if not rows: return None
    out=H.avg_metrics(rows); out['_n']=len(rows); out['_shots']=int(sum(ns)); return out
def main():
    ref={}
    c3=H.Ctx(3,arm='J1_main12'); c4=H.Ctx(4)
    for fam,fmt in [('W','w_only_r0_seed{s}'),('G0','gamma0_cp_seq_r1_seed{s}'),('R1','cp_seq_r1_seed{s}'),('R2','cp_seq_r2_seed{s}'),('R3','cp_seq_r3_seed{s}'),('R4','cp_seq_r4_seed{s}'),('R6','cp_seq_r6_seed{s}')]:
        for arm,c in [('J2_A1',c3),('J2_A2',c3),('J2_notwirl',c3),('J2_xpxm',c3),('J2_xy4',c3),('J1_main12',c3),('J4_notwirl12',c4),('J4_ref12',c4)]:
            g=grp(c,arm,fmt)
            if g: ref[f'{arm}|{fam}']=g
    c5=H.Ctx(5)
    for fam,fmt in [('W','w_only_r0_seed{s}'),('R3','cp_seq_r3_seed{s}'),('R6','cp_seq_r6_seed{s}'),('R8','cp_seq_r8_seed{s}'),('S2','cp_seq_stretch2_r3_seed{s}'),('S3','cp_seq_stretch3_r3_seed{s}')]:
        g=grp(c5,'J5_m3test',fmt)
        if g: ref[f'J5_m3test|{fam}']=g
    for us in (8,16,32,48):
        rows=[H.measured_metrics(c5.run,'J5_m3test',f'widle12_{us}us_rep{k}',None)[0] for k in (1,2,3)]
        ref[f'J5_m3test|WD{us}']=H.avg_metrics(rows)
    for arm,fmts in [('J4_notwirl12',{'WD16':'wdelay12_match_r3','WD21':'wdelay12_match_r4'})]:
        for fam,nm in fmts.items(): ref[f'{arm}|{fam}']=H.measured_metrics(c4.run,arm,nm,None)[0]
    for fam,nm in {'WD16':'w_delay_r3_r0','WD21':'w_delay_r4_r0'}.items():
        pass
    json.dump(ref,open(os.path.join(C.HERE,'measured_ref.json'),'w'),indent=1)
    for k,v in ref.items(): print(k,{a:round(b,4) for a,b in v.items() if a in ('valid','w0','w2','w3','p_opt_post')})
main()
