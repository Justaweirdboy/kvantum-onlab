"""contrasts_q1.json + contrasts_q1.md (+ .sha256): a Q1 karkülönbség-jóslatok (a terv_q1_v2.md szabályai szerint) a manifest áramköreinek szimulációjából."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import json, hashlib, math
import numpy as np
import q1_common as Q
AER=Q.AER
man=json.load(open(os.path.join(HERE,'circuits_manifest.json')))
cen=np.load(os.path.join(HERE,'sim','central_pv.npz')); pv={k:cen[k].astype(np.float64) for k in cen.files}
var=json.load(open(os.path.join(HERE,'sim','variants_1013.json'))); cmet=json.load(open(os.path.join(HERE,'sim','central_metrics.json')))
pq=json.load(open(os.path.join(AER,'predictions_q1.json'),encoding='utf-8')); arm={a['id']:a['predicted'] for a in pq['arms']}
ps=json.load(open(os.path.join(HERE,'pre_stats.json')))
sha=lambda p:hashlib.sha256(open(p,'rb').read()).hexdigest()
ai,frames=Q.arm_inst_metrics(pv,man); cv=Q.contrast_values(ai)
# keretszórás: egy keret szórása a példányon belül, összevonva (szimulált, lövészaj nélkül)
fsd={}
for a in Q.FRAME_ARMS:
    fsd[a]={m:float(np.sqrt(np.mean([np.var([f[m] for f in frames[(a,i)]],ddof=1) for i in Q.INST]))) for m in Q.METRICS}
# burkoló
first={}  # (arm) -> 1013 frame0 circuit név
for c in man['circuits']:
    if c['instance']==1013 and c['frame']==0: first[c['arm']]=c['name']
def env_of(a,b,m):
    base=cmet[first[a]][m]-cmet[first[b]][m]; e=0.0; which=None
    for vn in var[a]:
        d=abs((var[a][vn][m]-var[b][vn][m])-base)
        if d>e: e,which=d,vn
    return e,which
out={}
RT='twirl|pauli_runtimelike50'
for a,b in Q.contrasts():
    nm=Q.cname(a,b); out[nm]={}
    for m in Q.METRICS:
        e,w=env_of(a,b,m)
        if RT in (a,b):   # a twirl-megvalósítás bizonytalansága: az összevont és az explicit kontraszt eltérése a 50%-os keveréktől
            ref=b if a==RT else a; other=b if a==RT else a
            for impl in ('twirl|pauli_merged','twirl|pauli_explicit'):
                a2,b2=(impl,b) if a==RT else (a,impl)
                alt=cv.get(Q.cname(a2,b2))
                if alt is None:
                    # a kontraszt nem kötelező listán: számoljuk közvetlenül
                    alt={mm:float(np.mean([ai[(a2,i)][mm]-ai[(b2,i)][mm] for i in Q.INST])) for mm in Q.METRICS}
                d=abs(alt[m]-cv[nm][m])
                if d>e: e,w=d,'twirl_impl_'+impl.split('|')[1]
        out[nm][m]=dict(pred=cv[nm][m],envelope=e,envelope_source=w)
# küszöbök a rögzített predictions_q1.json-ból (terv 6. pont)
mp=lambda k,m:100*arm[k][m]['pred']
d2=mp('twirl|pauli_merged','w2')-mp('twirl|none','w2'); d3=mp('wait|rot','w2')-mp('wait|end','w2'); d4=mp('dd|XpXm','valid')-mp('dd|XY4','valid')
thr=dict(H2=(d2+6.1)/2,H3=(d3+0.0)/2,H4=(d4-4.0)/2)
# mintán kívüli mért kontraszt: tiszta várakozás (W+delay − W), 5. futás: M1 szim vs mért
h4=json.load(open(os.path.join(AER,'hw4_results_M1.json')))['all']; ref=json.load(open(os.path.join(AER,'measured_ref.json')))
oos={}
for k in ('WD8','WD16','WD32','WD48'):
    me=ref[f'J5_m3test|{k}']['valid']-ref['J5_m3test|W']['valid']; si=h4[k]['valid']-h4['W']['valid']
    oos[f'{k} - W (érvényes)']=dict(measured=me,model_M1=si,error=si-me,status='mintán kívüli (M1: a ZZ nem hat tiszta várakozásra)')
oos['stretch2 - R3 (érvényes)']=dict(measured=ref['J5_m3test|S2']['valid']-ref['J5_m3test|R3']['valid'],model_M1=h4['S2']['valid']-h4['R3']['valid'],status='mintán belüli (a ZZ erre illesztett)')
oos['DD: XpXm - XY4, 3. futás Runtime-DD (érvényes)']=dict(measured=ref['J2_xpxm|R3']['valid']-ref['J2_xy4|R3']['valid'],model_M1=arm['dd|XpXm']['valid']['pred']-arm['dd|XY4']['valid']['pred'],status='nincs mintán kívüli kliensoldali DD adat; a Runtime-DD más megvalósítás')
# --- kiegészítések (terv_q1_v3.md) ---
ex=json.load(open(os.path.join(HERE,'sim','extra.json')))
h3b={}
for z,d in ex['h3b'].items():
    dv=[];dw=[]
    for sd in Q.INST:
        e=d[f'wait_end__i{sd}__f0']; r=d[f'wait_rot__i{sd}__f0']; dv.append(r['valid']-e['valid']); dw.append(r['w2']-e['w2'])
    h3b[z]=dict(dvalid=float(np.mean(dv)),dw2=float(np.mean(dw)))
cal_m={}
for k,v in ex['calibrated'].items(): cal_m[k]=v
def cal_arm(a,i): return cal_m[f"{a.replace('|','_').replace('+','p')}__i{i}__f0"]
supc={}
for a in ('wait|end','wait|layer','wait|rot'):
    supc[Q.cname(a,'wait|ref')]={m:float(np.mean([cal_arm(a,i)[m]-cal_arm('wait|ref',i)[m] for i in Q.INST])) for m in Q.METRICS}
supc[Q.cname('wait|rot','wait|end')]={m:float(np.mean([cal_arm('wait|rot',i)[m]-cal_arm('wait|end',i)[m] for i in Q.INST])) for m in Q.METRICS}
supp=dict(zz_edges_run7_khz=ex['zz_edges_run7_khz'],zz_edge_mean_khz=float(np.mean(ex['zz_edges_run7_khz'])),contrasts=supc,
          arm_means={a:{m:float(np.mean([cal_arm(a,i)[m] for i in Q.INST])) for m in Q.METRICS} for a in ('twirl|none','wait|ref','wait|end','wait|layer','wait|rot')},
          stretch_check_run5=ex['stretch'])
# szivárgás: a szivárgás nélküli modell E-értéke (a szimulált mért-bit eloszlásokból, null = 1 + p01 - p10 a 7. futás SPAM-jából)
import core as Cc, harness as Hh
ctx=Hh.Ctx(5,cal_run=7); ro=ctx.cal.ro; RING=list(ctx.cal.phys); null_q={RING[l]:1+ro[l][0]-ro[l][1] for l in range(12)}
def p1c(pvv): 
    idx=np.arange(4096); return np.array([pvv[((idx>>j)&1)==1].sum() for j in range(12)])
acc={'merged':{},'m1':{}}
for c in man['circuits']:
    if c['arm'] not in ('twirl|pauli_merged','twirl|pauli_merged+meas'): continue
    p=p1c(pv[c['name']])
    for j,q in enumerate(c['measured_physical_qubits']):
        k='merged' if c['arm']=='twirl|pauli_merged' else ('m1' if (c['meas_flip_clbit_mask']>>j)&1 else None)
        if k: acc[k].setdefault(q,[]).append(p[j])
E=[np.mean(acc['merged'][q])+np.mean(acc['m1'][q])-null_q[q] for q in null_q if q in acc['m1']]
leak=dict(E_cross_mean=float(np.mean(E)),n_qubits=len(E),note='szivárgás nélküli modell; E = P1(merged)+P1(+meas, maszkbit=1)-(1+p01-p10); a szimulált (keretek közti) átlagokból')
scripts=['build_q1.py','sim_q1.py','sim_q1_extra.py','q1_common.py','eval_q1.py','contrasts_q1.py','run_ibm_q1.py','validate_schedule.py','selftest_q1.py','make_plan.py','make_plan_v2.py','make_plan_v3.py','pre_stats.py']
model=['core.py','variants.py','harness.py','ablib.py','run_wait.py','build_circuits.py']
hashes=dict(terv_q1_v2_md=sha(os.path.join(HERE,'terv_q1_v2.md')),terv_q1_md_superseded=sha(os.path.join(HERE,'terv_q1.md')),terv_q1_v3_md=sha(os.path.join(HERE,'terv_q1_v3.md')),manifest=sha(os.path.join(HERE,'circuits_manifest.json')),
            predictions_q1_json=sha(os.path.join(AER,'predictions_q1.json')),
            scripts={s:sha(os.path.join(HERE,s)) for s in scripts},model_scripts={s:sha(os.path.join(AER,s)) for s in model},pre_stats_json=sha(os.path.join(HERE,'pre_stats.json')),
            schedule_validation_json=sha(os.path.join(HERE,'schedule_validation.json')),fit_M1_json=sha(os.path.join(AER,'fit_M1.json')))
doc=dict(title='Q1: kontrasztjóslatok (karkülönbségek), előre rögzítve',status='A jóslat a 7. futás kalibrációjával készült (M1 modell); a terv a QPU-futás előtt módosulhat, ekkor új fájlnév és új hash kell. Beküldés nem történt.',
         metrics=list(Q.METRICS),instances=list(Q.INST),thresholds=thr,hypotheses=Q.HYP,shot_c=ps['shot_sd_times_sqrtN'],frame_sd=fsd,contrasts=out,
         arm_means={f"{a}|{i}":v for (a,i),v in ai.items()},h3b_table=h3b,supplementary_calibrated_zz=supp,leakage_null_pred=leak,oos_contrast_checks=oos,hashes=hashes,
         band_definitions=dict(a='1,96·SD, SD = lövészaj mindkét karra a tervezett lövésszámmal (c/√N; P(opt)-ra binomiális) + keretszórás (frame_sd/√keretszám), példányonként párosítva, 3 példányra átlagolva',
                               b='sqrt((a)^2 + envelope^2); envelope = a kontraszt legnagyobb abszolút eltérése az alaptól a {ZZ 6/12 kHz, T1 ×0,75/×1,25, SX 0×/2×} változatok között (1013-as példány, 0. keret), pauli_runtimelike50-es kontrasztoknál még az összevont/explicit megvalósítás kontrasztjának eltérése'))
p=os.path.join(HERE,'contrasts_q1.json')
open(p,'w',encoding='utf-8',newline='\n').write(json.dumps(doc,sort_keys=True,indent=1,ensure_ascii=False)+'\n')
# md
f=lambda x,d=1:f"{100*x:+.{d}f}"
rows=["| kontraszt | metrika | jóslat (pont) | (a) stat. sáv ± | (b) modell sáv ± |","|---|---|---|---|---|"]
sdc={}
# lövésszám arm-példányonként a tervből
SHARM=lambda a:3072 if a in ('twirl|none','twirl|z_only') else 2048
def sd_of(a,b,m):
    def v(x,i):
        n=SHARM(x); mm=ai[(x,i)]
        if m in ('valid','w0','w2'): s=doc['shot_c'][m]**2/n
        elif m=='p_opt_post': s=mm['p_opt_post']*(1-mm['p_opt_post'])/(n*mm['valid'])
        else: s=mm['p_opt_raw']*(1-mm['p_opt_raw'])/n
        if x in Q.FRAME_ARMS: s+=fsd[x][m]**2/4
        return s
    return math.sqrt(sum(v(a,i)+v(b,i) for i in Q.INST))/3
for nm,mm in out.items():
    a,b=nm.split(' - ')
    for m in Q.METRICS:
        ha=1.96*sd_of(a,b,m); hb=math.sqrt(ha**2+mm[m]['envelope']**2)
        rows.append(f"| {nm} | {m} | {f(mm[m]['pred'],2)} | {100*ha:.2f} | {100*hb:.2f} |")
md=["# Q1 kontrasztjóslatok","","Kontraszt = A − B példányonként párosítva, a 3 példányra átlagolva; az értékek százalékpontban (P(opt) is). Jóslat: M1, 7. futás kalibrációja, a manifest áramköreinek szimulációja. (a) = lövészaj + keretszórás a tervezett lövésszámmal; (b) = (a) + paraméterburkoló (ZZ 6/12 kHz, T1 ±25%, SX 0×/2×, ill. twirl-megvalósítás).","",
    "## Elsődleges hipotézisek (a terv szerint)",
    f"* H1 zajpadló-kontroll: |Δw2| < 0,5 és |Δérv.| < 2,0 pont (jóslat: {f(out['twirl|z_only - twirl|none']['w2']['pred'],2)} / {f(out['twirl|z_only - twirl|none']['valid']['pred'],2)})",
    f"* H2 Δw2(merged − none): jóslat {f(out['twirl|pauli_merged - twirl|none']['w2']['pred'],2)}, küszöb {thr['H2']:+.2f}",
    f"* H3 Δw2(rot − end): jóslat {f(out['wait|rot - wait|end']['w2']['pred'],2)}, küszöb {thr['H3']:+.2f}",
    f"* H4 Δérv.(XpXm − XY4): jóslat {f(out['dd|XpXm - dd|XY4']['valid']['pred'],2)}, küszöb {thr['H4']:+.2f} (ismert modellhiba újramérése)","",
    "## Mintán kívüli / belüli kontrasztellenőrzések","","| kontraszt | mért | M1 | státusz |","|---|---|---|---|"]
for k,v in oos.items(): md.append(f"| {k} | {100*v['measured']:+.1f} | {100*v['model_M1']:+.1f} | {v['status']} |")
md+=["","## H3b leolvasási tábla (leíró; egységes ZZ, wait|rot − wait|end, 3 példány átlaga, pont)","","| ZZ (kHz) | Δérvényes | Δw2 |","|---|---|---|"]
for z,v in sorted(h3b.items(),key=lambda kv:float(kv[0])): md.append(f"| {z} | {100*v['dvalid']:+.1f} | {100*v['dw2']:+.1f} |")
md+=["","Leolvasás: a mért kontraszt lineáris interpolációja a táblán (`eval_q1.py`, descriptive.H3b).","",
     f"## Kiegészítő jóslatsor: élenkénti kalibrált ZZ (7. futás, átlag {supp['zz_edge_mean_khz']:.2f} kHz, 4,0–7,25 kHz), M1 többi paramétere","","| kontraszt | érvényes (pont): egységes 9 kHz / kalibrált ZZ | w2 (pont): egységes 9 kHz / kalibrált ZZ |","|---|---|---|"]
for nm_,v in supp['contrasts'].items():
    md.append(f"| {nm_} | {100*out[nm_]['valid']['pred']:+.1f} / {100*v['valid']:+.1f} | {100*out[nm_]['w2']['pred']:+.1f} / {100*v['w2']:+.1f} |")
md+=["","Az 5. futás stretch-ellenőrzése (egységes 9 kHz vs az 5. futás kalibrált élenkénti ZZ-je vs mért; 1013-as példány; érvényes / w0 / w2, %):",""]
for nm_,v in supp['stretch_check_run5'].items():
    if '1013' in nm_: md.append(f"* {nm_}: 9 kHz {100*v['uniform9']['valid']:.1f}/{100*v['uniform9']['w0']:.1f}/{100*v['uniform9']['w2']:.1f}; kalibrált {100*v['calibrated']['valid']:.1f}/{100*v['calibrated']['w0']:.1f}/{100*v['calibrated']['w2']:.1f}; mért {100*v['measured']['valid']:.1f}/{100*v['measured']['w0']:.1f}/{100*v['measured']['w2']:.1f}")
md+=["",f"## Szivárgás-próba (B) szivárgás nélküli modell-E: {100*leak['E_cross_mean']:+.2f} pont (12 qubit átlaga); a jel az E_mért − E_modell ≈ L·(2r2−1); r2≈1/2 esetén vak."]
md+=["","## Összes kontraszt","",*rows,"","## Hash-ek","","Lásd `contrasts_q1.json` `hashes` mezőjét és `hashes_q1.sha256`-ot."]
open(os.path.join(HERE,'contrasts_q1.md'),'w',encoding='utf-8',newline='\n').write("\n".join(md)+"\n")
print('ok',os.path.getsize(p))
