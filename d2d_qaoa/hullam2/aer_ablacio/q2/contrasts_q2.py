"""contrasts_q2.json/.md: a Q2 kontrasztjóslatok (M1; leíró: M1b), küszöbök, erők, hash-ek."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import json, hashlib, math
import numpy as np
import q2_common as Q
AER=Q.AER; Q1=Q.Q1
man=json.load(open(os.path.join(HERE,'circuits_manifest.json')))
sha=lambda p:hashlib.sha256(open(p,'rb').read()).hexdigest()
ps=json.load(open(os.path.join(Q1,'pre_stats.json')))
import q2_model as QM
import core as Cc, harness as Hh
ctx=Hh.Ctx(5,cal_run=7); ro=ctx.cal.ro; RING=list(ctx.cal.phys)
pre=dict(np.load(os.path.join(HERE,'sim','central_pre.npz')))
def pvmap(rt='merged'):
    pv=QM.model_pv(man,ro,pre)
    for sd in Q.INST:
        n=f'none__i{sd}'; pv[('runtime_twirl',n)]=np.mean([pv[(rt,f'{rt}__i{sd}__f{f}')] for f in range(4)],0)
    return pv
def contrasts_for(pv):
    ai,fr=Q.arm_inst_metrics(pv,man); return Q.contrast_values(ai),ai,fr
pv=pvmap('merged'); cv,ai,fr=contrasts_for(pv)
cv_e,ai_e,_=contrasts_for(pvmap('explicit'))
mb=json.load(open(os.path.join(HERE,'sim','m1b_metrics.json'))) if os.path.exists(os.path.join(HERE,'sim','m1b_metrics.json')) else {}
def b1(a): return mb[a]
cvb={}
for a_,b_ in Q.CONTRASTS:
    nm=Q.cname(a_,b_); A2={'none_aa':'none','none_C':'none'}.get(a_,a_); B2={'none_aa':'none','none_C':'none'}.get(b_,b_)
    cvb[nm]={m:(b1(A2)[m]-b1(B2)[m] if (A2 in mb and B2 in mb) else float('nan')) for m in Q.METRICS}
aib=None
cmet=json.load(open(os.path.join(HERE,'sim','central_metrics.json'))); var=json.load(open(os.path.join(HERE,'sim','variants_1013.json'))) if os.path.exists(os.path.join(HERE,'sim','variants_1013.json')) else {}
q1c=json.load(open(os.path.join(Q1,'contrasts_q1.json'),encoding='utf-8'))['frame_sd']      # a keretszórás a Q1 szimulációiból (a Q2-ben nincs keretenkénti szimuláció)
fsd={'merged':q1c['twirl|pauli_merged'],'explicit':q1c['twirl|pauli_explicit'],'explicit_delay':q1c['twirl|pauli_explicit'],'leak_nomask':q1c['twirl|pauli_merged'],'leak_mask':q1c['twirl|pauli_merged']}
SIMARM={'none':'none','none_aa':'none','none_C':'none'}
first={x:x for x in ('none','merged','explicit','explicit_delay')}
q1ct=json.load(open(os.path.join(Q1,'contrasts_q1.json'),encoding='utf-8'))['contrasts']
Q1MAP={('merged','none'):'twirl|pauli_merged - twirl|none',('explicit','none'):'twirl|pauli_explicit - twirl|none',('explicit','merged'):'twirl|pauli_explicit - twirl|pauli_merged'}
def env_of(a,b,m):
    a2,b2=SIMARM.get(a,a),SIMARM.get(b,b)
    if 'runtime_twirl' in (a,b):
        e=abs(cv_e[Q.cname(a,b)][m]-cv[Q.cname(a,b)][m]); return e,'runtime_impl(merged vs explicit)'
    if a2==b2: return 0.0,None
    if a2 in var and b2 in var:
        base=cmet[a2][m]-cmet[b2][m]; e=0.0; w=None; used=sorted(set(var[a2])&set(var[b2]))
        for vn in used:
            d=abs((var[a2][vn][m]-var[b2][vn][m])-base)
            if d>e: e,w=d,vn
        return e,f'{w} (változatok: {",".join(used)})'
    if (a2,b2) in Q1MAP: return q1ct[Q1MAP[(a2,b2)]][m]['envelope'],'Q1 burkoló (azonos megvalósítás-pár)'
    return 0.0,'nincs változat-szimuláció'
out={}
for a,b in Q.CONTRASTS:
    nm=Q.cname(a,b); out[nm]={}
    for m in Q.METRICS:
        e,w=env_of(a,b,m); out[nm][m]=dict(pred=cv[nm][m],envelope=e,envelope_source=w,pred_M1b=cvb[nm][m])
        if 'runtime_twirl' in (a,b): out[nm][m]['pred_explicit_like']=cv_e[nm][m]; out[nm][m]['pred_merged_like']=cv[nm][m]
h1=100*cv[Q.cname('explicit','explicit_delay')]['valid']      # M1-jóslat (LEÍRÓ; a v2 szabályai szerint nem döntési küszöb)
c=ps['shot_sd_times_sqrtN']
m1_desc=dict(explicit_minus_explicit_delay_pt=h1,explicit_delay_minus_merged_pt=100*cv[Q.cname('explicit_delay','merged')]['valid'],note='csak leíró; a döntések modellfüggetlenek (terv_q2_v2.md)')
q1ref=dict(note='Q1 hardveres referencia (Q1_EREDMENY.md): összevont −2,9, explicit −10,1 pont érvényes arány (twirl nélkülihez képest, jobon belül); a 3. futás Runtime-twirl: −11,25',merged_pt=-2.9,explicit_pt=-10.1,run3_runtime_pt=-11.25)
arm_means={a:{m:float(np.mean([ai[(a,i)][m] for i in Q.INST])) for m in Q.METRICS} for a in ('none','merged','explicit','explicit_delay','leak_nomask','leak_mask')}
arm_means_M1b={a:{m:float(mb[a][m]) for m in Q.METRICS} for a in mb}
import eval_q2 as E
shots={}
for p in man['jobs']['A']['pubs']: shots[(p['arm'],p['circuit'])]=shots.get((p['arm'],p['circuit']),0)+p['shots']
def spam_pv(name,ones):
    mp=E.spam_map(man,name); p=np.array([1.0])
    for j in range(12):
        loc=RING.index(mp[j]); p1=(1-ro[loc][1]) if ones else ro[loc][0]; p=np.kron(np.array([1-p1,p1]),p)
    return p
pvl={k:v for k,v in pv.items() if k[0] in ('leak_nomask','leak_mask')}
pvl[('spam','spam12_zeros')]=spam_pv('spam12_zeros',False); pvl[('spam','spam12_ones')]=spam_pv('spam12_ones',True)
leak_null=E.leakage(pvl,{k:float(v) for k,v in shots.items()},man)
# a leak_mask minta-áramkör szimulációja vs az analitikus X-alkalmazás a leak_nomask eloszláson (1013, 0. keret)
cm=[x for x in man['circuits'] if x['arm']=='leak_mask' and x['instance']==1013 and x['frame']==0][0]
an=QM.local_xor(pre['leak_nomask'].astype(np.float64),cm['mask_local_qubits']); sm=pre['leak_mask'].astype(np.float64)
leak_pair_check=dict(tv_distance_analytic_vs_simulated=float(0.5*np.abs(an-sm).sum()),note='kiolvasás előtti eloszlások, 1013, 0. keret; a különbség a záró x impulzus hibája/ideje')
scripts=['build_q2.py','reshot_q2.py','sim_q2.py','q2_model.py','q2_common.py','eval_q2.py','contrasts_q2.py','run_ibm_q2.py','validate_schedule_q2.py','selftest_q2.py','make_plan_q2.py','make_plan_q2_v2.py']
hashes=dict(terv_q2_md=sha(os.path.join(HERE,'terv_q2.md')),terv_q2_v2_md=sha(os.path.join(HERE,'terv_q2_v2.md')),manifest=sha(os.path.join(HERE,'circuits_manifest.json')),timing_check_json=sha(os.path.join(HERE,'timing_check.json')),
            schedule_validation_json=sha(os.path.join(HERE,'schedule_validation_q2.json')),predictions_q1_json=sha(os.path.join(AER,'predictions_q1.json')),
            hashes_q1_sha256=sha(os.path.join(Q1,'hashes_q1.sha256')),q1_scripts={s:sha(os.path.join(Q1,s)) for s in ('eval_q1.py','q1_common.py','pre_stats.json')},
            scripts={s:sha(os.path.join(HERE,s)) for s in scripts},model_scripts={s:sha(os.path.join(AER,s)) for s in ('core.py','variants.py','harness.py','ablib.py')},fit_M1_json=sha(os.path.join(AER,'fit_M1.json')))
doc=dict(title='Q2: kontrasztjóslatok (M1; leíró: M1b), előre rögzítve',status='Beküldés nem történt. Ha a terv változik, új fájlnév és új hash kell. SZŰKÍTÉS: a jóslat az 1013-as példány 0. keretének szimulációjából származik (karonként 1 áramkör), a többi példány/keret a kiolvasás előtti eloszlásból, a saját permutációval és maszkkal; a keretszórás a Q1-ből; a gépterhelés miatt nincs keretenkénti szimuláció.',metrics=list(Q.METRICS),instances=list(Q.INST),m1_descriptive_H1=m1_desc,instance_prediction_labels={'1013':'szimulált (0. keret)','1016':'1013-másolat (valid/w0/w2); p_opt nincs értékelve','1019':'1013-másolat (valid/w0/w2); p_opt nincs értékelve'},
         shot_c=c,frame_sd=fsd,contrasts=out,arm_means_M1=arm_means,arm_means_M1b=arm_means_M1b,q1_hardware_reference=q1ref,leak_pair_check=leak_pair_check,leakage_null_pred=dict(E_mean=leak_null['E_mean'],E_se=leak_null['E_se'],detection_2se_pt=leak_null['detection_2se_pt']),
         hashes=hashes,band_definitions=dict(a='1,96·SD (lövészaj + keretszórás a tervezett lövésszámmal, példányonként párosítva)',b='sqrt((a)^2+envelope^2); envelope = legnagyobb abszolút eltérés {ZZ 6/12 kHz, T1 ±25%, SX 0×/2×} (1013, 0. keret); a runtime_twirl kontrasztoknál az összevont- és explicit-szerű jóslat eltérése'))
p=os.path.join(HERE,'contrasts_q2.json'); open(p,'w',encoding='utf-8',newline='\n').write(json.dumps(doc,sort_keys=True,indent=1,ensure_ascii=False)+'\n')
f=lambda x,d=2:f"{100*x:+.{d}f}"
md=["# Q2 kontrasztjóslatok","","Pont (százalékpont). M1; M1b = a T1-költség a Q1 várakozásához skálázva (leíró). A döntések a terv_q2_v2.md modellfüggetlen szabályai szerint születnek (H1a/b/c, H2: M-statisztika); az M1-jóslat csak leíró. Az 1016-os és 1019-es példány jóslata az 1013-as állapot átcímkézve; a p_opt jóslat nincs értékelve.","",
    f"* **Q2-H1 (leíró M1):** explicit − explicit_delay {h1:+.2f}, explicit_delay − merged {m1_desc['explicit_delay_minus_merged_pt']:+.2f} pont (döntés: CI-alapú, lásd a tervet)",
    f"* M1 érvényes arány: none {100*arm_means['none']['valid']:.1f}, merged {100*arm_means['merged']['valid']:.1f}, explicit {100*arm_means['explicit']['valid']:.1f}, explicit_delay {100*arm_means['explicit_delay']['valid']:.1f}; M1b: explicit − explicit_delay {f(cvb[Q.cname('explicit','explicit_delay')]['valid'])}",
    f"* Q2-H2: Runtime-twirl − none: összevont-szerű M1 {f(cv[Q.cname('runtime_twirl','none')]['valid'])}, explicit-szerű M1 {f(cv_e[Q.cname('runtime_twirl','none')]['valid'])} (Q1 hardver: −2,9 / −10,1; 3. futás Runtime-twirl: −11,25)",
    f"* Q2-H3 szivárgás nélküli modell-E: {f(leak_null['E_mean'],3)} pont; 2 SE = {leak_null['detection_2se_pt']:.2f} pont",
    "* Q2-H4: |C − A none| < 2 pont és |none_aa − none| < 2 pont (jóslat: 0)","","## Összes kontraszt","","| kontraszt | metrika | M1 jóslat | M1b | (b) burkoló |","|---|---|---|---|---|"]
for nm,mm in out.items():
    for m in Q.METRICS: md.append(f"| {nm} | {m} | {f(mm[m]['pred'])} | {f(mm[m]['pred_M1b'])} | {100*mm[m]['envelope']:.2f} |")
open(os.path.join(HERE,'contrasts_q2.md'),'w',encoding='utf-8',newline='\n').write("\n".join(md)+"\n"); print('ok',h1,leak_null['E_mean'])
