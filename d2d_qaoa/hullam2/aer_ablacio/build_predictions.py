"""predictions_q1.json + predictions_q1.sha256. A sávok az M0 modell 5-7. futásra vonatkozó mintán kívüli maradékaiból (oos_results.json),
a ZZ-skála bizonytalanságából (6/12 kHz burkoló), a twirl-megvalósítás bizonytalanságából, a randomizációs szórásból és a lövészajból jönnek."""
import sys; sys.dont_write_bytecode=True
import json, os, hashlib, math, time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
J=lambda n: json.load(open(os.path.join(HERE,n)))
oos0=J('oos_results.json'); oos1=J('oos_results_M1.json'); arms=J('pred_arms_M1.json'); fit=J('fit_M1.json'); fit0=J('fit_A_best.json')
METRICS=('valid','w0','w2','p_opt_post')
SHOTS=3*2048          # a jóslat 3 példányra szól (1013,1016,1019), példányonként 2048 lövés
def resid(o,keys):
    out={m:[] for m in METRICS}
    for k in keys:
        if k not in o: continue
        for m in METRICS:
            s,t=o[k]['sim'].get(m),o[k]['meas'].get(m)
            if s is None or t is None or (isinstance(t,float) and math.isnan(t)): continue
            out[m].append(s-t)
    return out
def stats(r): return {m:dict(n=len(v),bias=float(np.mean(v)) if v else 0.0,rms=float(np.sqrt(np.mean(np.square(v)))) if v else 0.0,max_abs=float(np.max(np.abs(v))) if v else 0.0) for m,v in r.items()}
G_R3=['run5|R3','run6|R3','run7|R3']
G_ALL0=['run5|R3','run6|R3','run7|R3','run5|W','run6|W','run5|R6','run5|R8']
G_WAIT1=['run5|S2','run5|S3','run5|WD16']
S_R3=stats(resid(oos0,G_R3)); S_ALL0=stats(resid(oos0,G_ALL0)); S_WAIT1=stats(resid(oos1,G_WAIT1))
S_WAIT0=stats(resid(oos0,['run5|S2','run5|S3','run5|WD8','run5|WD16','run5|WD32','run5|WD48']))
def shot_sd(m,x,N=SHOTS,v=None):
    if m=='valid': return math.sqrt(max(x*(1-x),1e-9)/N)
    if m in ('w0','w2'): return math.sqrt(2*max(x*(1-x),1e-9)/(4*N))
    return math.sqrt(max(x*(1-x),1e-9)/(N*(v or 0.3)))
DESC={'twirl|none':'KM r=3, 393 CZ, twirl nélkül (referencia)',
 'twirl|pauli_merged':'kliensoldali Pauli-twirl a CZ-k körül, a Paulik az 1q-kapukba összevonva (fizikai sx-szám változatlan), randomizációnként külön áramkör',
 'twirl|pauli_explicit':'kliensoldali Pauli-twirl, a Paulik külön x/rz kapukként (kb. +800 x impulzus)',
 'twirl|pauli_runtimelike50':'Runtime-szerű twirl: a beszúrások 50%-a külön impulzus (a 3. futás eltolódására illesztett interpretáció)',
 'twirl|pauli_merged+meas':'összevont Pauli-twirl + mérés-twirl (a kiolvasási aszimmetria szimmetrizálva: p01=p10=átlag)',
 'twirl|z_only':'csak-Z twirl (véletlen rz(pi) a CZ-k körül, virtuális)',
 'wait|ref':'jelölt KM r=3 (432 CZ), várakozás nélkül (a várakozási karok kontrollja)',
 'wait|end':'jelölt KM r=3, 13,63 us várakozás a végén',
 'wait|layer':'jelölt KM r=3, 3 x 4,54 us várakozás a rétegek között (számítási bázis)',
 'wait|rot':'jelölt KM r=3, 3 x 4,54 us várakozás a keverők közepén H-szendvicsben (forgatott bázis)',
 'dd|XpXm':'KM r=3 (393 CZ), XpXm DD a résekben (twirl nélkül)','dd|XY4':'KM r=3, szinkron XY4','dd|XY4s':'KM r=3, a gyűrűn eltolt (staggered) XY4',
 'path|path349':'út-keverő (út 01-12, keresett elrendezés, újrahangolt rámpa), 349 CZ, twirl nélkül'}
def sdv(a): return a['sd_frames']
def build():
    out_arms=[]
    base=arms
    for key,r in base.items():
        if key.count('|')>1: continue   # burkoló-bejegyzések
        g=key.split('|')[0]
        pred={}
        for m in METRICS:
            val=r[m]
            # modell-SD
            if g=='wait' and key!='wait|ref': msd=S_WAIT1[m]['rms']*(1.5 if key=='wait|rot' else 1.0)
            else: msd=S_R3[m]['rms']
            if g in ('twirl','dd','path') and key!='twirl|none' and key!='twirl|z_only': msd*=1.5
            # ZZ-burkoló
            zsd=0.0
            for z in ('zz6','zz12'):
                e=base.get(f'{key}|{z}')
                if e: zsd=max(zsd,abs(e[m]-val)/1.96)
            # twirl-megvalósítás bizonytalansága a Runtime-szerű karra: a két szélső megvalósítás különbségének fele
            tsd=0.0
            if key=='twirl|pauli_runtimelike50':
                tsd=abs(base['twirl|pauli_explicit'][m]-base['twirl|pauli_merged'][m])/2/1.96*1.96/2
            fsd=r.get('_sd_frames',{}).get(m,0.0)/math.sqrt(max(r.get('_n',1),1))
            ssd=shot_sd(m,val,v=r.get('valid'))
            tot=math.sqrt(msd**2+zsd**2+tsd**2+fsd**2+ssd**2)
            pred[m]=dict(pred=float(val),lo=float(max(val-1.96*tot,0.0)),hi=float(min(val+1.96*tot,1.0)),sd_model_oos=float(msd),sd_zz_envelope=float(zsd),sd_twirl_impl=float(tsd),sd_frames=float(fsd),sd_shot=float(ssd))
        v,p=pred['valid'],pred['p_opt_post']
        raw=v['pred']*p['pred']; rsd=raw*math.sqrt(((v['hi']-v['lo'])/3.92/max(v['pred'],1e-9))**2+((p['hi']-p['lo'])/3.92/max(p['pred'],1e-9))**2)
        pred['p_opt_raw']=dict(pred=float(raw),lo=float(max(raw-1.96*rsd,0)),hi=float(raw+1.96*rsd),note='érvényes x utószűrt P(opt); a sáv a két sáv relatív szórásainak négyzetes összegéből (függetlenség feltevésével)')
        out_arms.append(dict(id=key,group=g,description=DESC[key],n_cz=int(r['n_cz']),duration_us=float(r['dur_us']),n_dd_pulses=int(r.get('n_dd',0)),predicted=pred,
                             weights={'w0':r['w0'],'w1':r['w1'],'w2':r['w2'],'w3':r['w3']}))
    doc=dict(
     title='Q1-típusú 3. hullámú QPU-job: Aer-modell jóslatai (rögzített modellkimenet)',
     status_hu='Ez még NEM a beküldendő végleges csomag jóslata, csak a modell rögzített kimenete. A terv a QPU-futás előtt még módosulhat; ha módosul, új jóslat és új hash kell. Beküldés nem történt, Runtime-t/hitelesítő adatot nem használtam.',
     run_numbering=dict(note='A hullam1/twirl_streif/common.py számozása: 3 = results_hw2, 4 = results_hw3, 5 = results_hw4 (stretch, widle), 6 = results_hw5, 7 = results_hw6. A feladat "4. futás (results_hw4)" kifejezése a mappa számát jelenti, a futásszám szerint ez az 5. futás.',
                        m0_fit_on=[3,4],m0_out_of_sample=[5,6,7],m1='M0 + a ZZ-erősség újrabecslése az 5. futás stretch-adatán (az 5. futás stretch-pontjaira már nem mintán kívüli; a 6-7. futás R3-ra igen)'),
     model=dict(version='M1',calibration='7. futás (results_hw6) calibration_at_job_time + a futás mért spam_rates-e; ISA/példányok az 5. futás csomagjából (1013,1016,1019) és az isa12/ helyi fordításokból',
                params_M1=fit['P'],params_M0=fit0['P'],channels=['T1','T2','ZZ','CZ','G1','SX','RO'],instances=[1013,1016,1019],assumed_shots_per_arm=SHOTS,
                note_wait_arms='a várakozási karok a jelölt (432 CZ, H-szendvicses) áramkörön futnak, 1013/1016 példányon; a P(opt) ezek átlaga'),
     band_method=dict(text_hu='sáv = jóslat ± 1,96 * sqrt(modell^2 + ZZ-burkoló^2 + twirl-megvalósítás^2 + randomizáció^2 + lövészaj^2). modell = az M0 modell 5-7. futásra vonatkozó mintán kívüli RMS-maradéka a KM r=3 csoportokon (5., 6., 7. futás), a twirl/DD/út karokra 1,5-szörösen (nincs rájuk mintán kívüli adat); a várakozási karokra az M1 maradéka a stretch/W+várakozás pontokon (ez már mintán belüli!), a "rot" karra 1,5-szörösen. ZZ-burkoló: a ZZ-érzékeny karok (várakozás végén/rétegek között/forgatott bázisban, és a DD-karok; a ref, twirl és út karokra nincs) újraszimulálva 6 és 12 kHz-en (az M1 rács szomszédos pontjai), a legnagyobb eltérés / 1,96. twirl-megvalósítás: a Runtime-szerű karra az összevont és az explicit változat különbségének negyede. A lövészaj 3 x 2048 lövésre számolt.',
                      oos_residual_stats_M0_R3_groups=S_R3,oos_residual_stats_M0_all_groups=S_ALL0,residual_stats_M1_wait_groups_in_sample=S_WAIT1,residual_stats_M0_wait_groups=S_WAIT0,
                      groups=dict(R3=G_R3,all=G_ALL0,wait=G_WAIT1)),
     arms=out_arms)
    p=os.path.join(HERE,'predictions_q1.json')
    data=json.dumps(doc,sort_keys=True,indent=1,ensure_ascii=False)+'\n'
    with open(p,'w',encoding='utf-8',newline='\n') as f: f.write(data)
    h=hashlib.sha256(open(p,'rb').read()).hexdigest()
    with open(os.path.join(HERE,'predictions_q1.sha256'),'w',encoding='utf-8',newline='\n') as f: f.write(f'{h}  predictions_q1.json\n')
    return h
if __name__=='__main__': print(build())
