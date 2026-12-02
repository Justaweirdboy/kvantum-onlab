"""terv_q2_v2.md: a terv_q2.md (v1) javítása (modellfüggetlen döntési szabályok, egy SD-forrás, erőtábla, lövésszám-döntés). Minden Q2-hardveradat ELŐTT. Determinisztikus."""
import sys, os, json, math; sys.dont_write_bytecode=True
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); Q1=os.path.join(os.path.dirname(HERE),'q1')
v1=open(os.path.join(HERE,'terv_q2.sha256')).read().split()[0]
c=json.load(open(os.path.join(Q1,'pre_stats.json')))['shot_sd_times_sqrtN']['valid']
fs=json.load(open(os.path.join(Q1,'contrasts_q1.json'),encoding='utf-8'))['frame_sd']; fm=fs['twirl|pauli_merged']['valid']; fe=fs['twirl|pauli_explicit']['valid']
RHO=0.8; INSTSD=0.010; DRIFT=0.005; T11=2.2010
OLD=dict(none=1536,merged=1024,explicit=1536,delay=1536,B=1536,C=1536); NEW=dict(none=1536,merged=3072,explicit=3072,delay=4096,B=1536,C=1536)
def units(S): return {k:v/4 for k,v in S.items()}      # lövés / (példány, kör|keret) egység
def sd_D(S):
    n=units(S); shot=c**2*(1/n['explicit']+1/n['merged']+4/n['delay']); fr=fe**2+fm**2+4*fe**2-4*RHO*fe*fe
    return math.sqrt(shot+fr)/math.sqrt(12),math.sqrt(shot)/math.sqrt(12),math.sqrt(fr)/math.sqrt(12)
sdo,so,fo=sd_D(OLD); sdn,sn,fn=sd_D(NEW)
def mc(S,scen,N=20000,seed=7):
    rng=np.random.default_rng(seed); n=units(S); out={}
    dm,de=-0.029,-0.101
    for name,(x,lam) in scen.items():
        res=dict(h1a=0,h1b=0,h1c_idő=0,h1c_imp=0,h1c_mix=0,h2_m=0,h2_e=0,h2_mid=0)
        r=np.empty((N,4))
        for t in range(N):
            ie=rng.normal(0,INSTSD,3)[:,None]*np.ones((1,4)); jd=rng.normal(0,DRIFT,2)         # példány-hatás (Δ-kra), job-sodródás (B, C)
            sh=lambda m_,nn:rng.normal(m_,c/np.sqrt(nn),(3,4))
            fe_=rng.normal(0,fe,(3,4)); fe2=RHO*fe_+math.sqrt(1-RHO**2)*rng.normal(0,fe,(3,4)); fm_=rng.normal(0,fm,(3,4))
            nA=sh(0.0,n['none']); nC=sh(0.0,n['C'])+jd[1]; mer=sh(dm,n['merged'])+fm_+ie
            exp=sh(dm+(-0.072 if False else de-dm),n['explicit'])+fe_+ie                    # explicit: Δ_e
            dl=sh(de+x/100.0,n['delay'])+fe2+ie                                             # explicit_delay = explicit + impulzusrész (x pont)
            rt=sh(dm+lam*(de-dm),n['B'])+jd[0]
            e=exp-nA*0; # a kimenetek a none-hoz viszonyítottak: nA zajként
            Dimp=(exp-dl); Didö=(dl-mer); D=Dimp-Didö
            ci=lambda u:(u.mean(),u.std(ddof=1)/math.sqrt(u.size))
            a=ci(Dimp); b=ci(Didö); d=ci(D)
            res['h1a']+= (a[0]+T11*a[1]<0); res['h1b']+= (b[0]+T11*b[1]<0)
            if d[0]+T11*d[1]<0: res['h1c_imp']+=1
            elif d[0]-T11*d[1]>0: res['h1c_idő']+=1
            else: res['h1c_mix']+=1
            ref=(nA+nC)/2; Mu=(rt-ref)-((mer-nA)+(exp-nA))/2; M=ci(Mu); sdd=max(0.005,abs((nC-nA).mean())/2)
            se=math.sqrt(M[1]**2+sdd**2)
            if M[0]-T11*se>0: res['h2_m']+=1
            elif M[0]+T11*se<0: res['h2_e']+=1
            else: res['h2_mid']+=1
        out[name]={k:v/N for k,v in res.items()}
    return out
scen_h1={f'impulzusrész {x} / 7,2':(x,0.0) for x in (2.4,3.6,5.4,7.2)}
scen_h2={f'λ = {l}':(7.2,l) for l in (0.0,0.5,0.72,1.0)}
h1o=mc(OLD,scen_h1,6000); h1n=mc(NEW,scen_h1,6000); h2o=mc(OLD,scen_h2,6000); h2n=mc(NEW,scen_h2,6000)
# QPU-idő: a runner elszámolási szabálya, a manifest áramköridőtartamaival
man=json.load(open(os.path.join(HERE,'circuits_manifest.json')))
dur={}
for x in man['circuits']: dur[(x['arm'],x['instance'])]=x['duration_us']*1e-6
def A_model(S):
    t=0.0
    for sd in (1013,1016,1019):
        dn=dur[('none',sd)]; dmg=dur[('merged',sd)]; de_=dur[('explicit',sd)]; ddl=dur[('explicit_delay',sd)]; dl=dur[('leak_nomask',sd)]
        t+=(S['none']*2)*(dn+250e-6)+S['merged']*(dmg+250e-6)+S['explicit']*(de_+250e-6)+S['delay']*(ddl+250e-6)+2*2048*(dl+250e-6)
    return t+4096*(3e-6+250e-6)
bill=lambda m:max(1.047*m+3.95,1.290*m)
def tot(S):
    a=A_model(S); b=3*S['B']*(dur[('none',1013)]+250e-6); cc=3*S['C']*(dur[('none',1013)]+250e-6); return bill(a)+bill(b)+bill(cc),bill(a),bill(b),bill(cc)
bo=tot(OLD); bn=tot(NEW)
shots_A=lambda S:3*(S['none']*2+S['merged']+S['explicit']+S['delay']+4096)+4096
fp=lambda x:f"{100*x:.0f}%"
def tab(o,n,keys):
    rows=["| forgatókönyv | "+" | ".join(keys)+" |","|---|"+"---|"*len(keys)]
    for s in o: rows.append(f"| {s} | "+" | ".join(f"{fp(o[s][k])} → **{fp(n[s][k])}**" for k in keys)+" |")
    return "\n".join(rows)
T=f"""# Q2 QPU-csomag: előregisztrált terv, 2. változat (a döntési szabályok javítása)

**Ez a fájl felváltja a `terv_q2.md` (v1) döntési szabályait.** A v1 SHA-256-ja `{v1}`; a v1 változatlan marad. A szabályokat az M1-jóslat és a Q1 hardveres adatai után, de **minden Q2-hardveradat előtt** írtuk át (egy független review két blokkoló hibája miatt a v1 döntési szabályaiban: a küszöb az M1-jóslat felezőpontja volt, ami modellfüggő és SX-érzékeny; a H2 szabály kar-különbségeket hasonlított, SD-forrásuk nem volt egységes). Az áramkörök (63 qpy) változatlanok; a manifestben csak az A job pubjainak lövésszáma változik (5. pont). A Q1 fájljai változatlanok.

## 1. Egyetlen, megnevezett SD-forrás
**Empirikus, egységszintű SE, t-eloszlással.** Egység = (példány i, kör/keret k), i ∈ {{1013,1016,1019}}, k ∈ {{0,1,2,3}} → **12 egység**. Egy kar egység-értéke az adott (i, k) pub/áramkör érvényes aránya: a keretes karokon (merged, explicit, explicit_delay, leak) a k. keret áramköre, a nem keretes karokon (none, none_aa, runtime_twirl, none_C) a k. kör pubja. Egy kontraszt egység-értéke az arm-értékek lineáris kombinációja ugyanazon (i, k) egységben; a becslés az egységek átlaga, SE = s/√12 (s: az egységértékek tapasztalati szórása), a 95%-os CI: átlag ± t₀,₉₇₅(df = 11)·SE, **t₀,₉₇₅(11) = 2,201**. Ez magában foglalja a lövészajt, a keretszórást és a példányok közti szórást; **a kiértékelő mást nem használ** (a Q1-ben a keret-SD forrása eltért a tervtől). Az explicit és az explicit_delay közös Pauli-húzáson osztozik, ezért a különbségük párosított; a merged és a többi kar független keretekből jön (a k index csak az egység-címke).

## 2. Q2-H1: impulzus vagy időtartam, modellfüggetlenül (érvényes arány, 3 példány)
* Δ_imp = explicit − explicit_delay; Δ_idő = explicit_delay − merged; mindkettő 95%-os CI-vel.
* **H1a:** a Δ_imp CI-je 0 alatt → „impulzushatás kimutatva”; 0 fölött → „ellentétes”; különben „nem kimutatható”.
* **H1b:** ugyanígy a Δ_idő-re.
* **H1c:** D = explicit + merged − 2·explicit_delay (= Δ_imp − Δ_idő). Ha a CI(D) kizárja a 0-t: D < 0 → „főleg impulzus”, D > 0 → „főleg idő”; különben „vegyes / nem eldönthető”.
* Leíró: s = Δ_imp/(Δ_imp + Δ_idő); ha az összbüntetés (explicit − merged) CI-je tartalmazza a 0-t, s „nem értelmezett”. Az M1-alapú −5,52-es küszöb **kikerül a döntésből**; az M1-jóslat csak leíró.

## 3. Q2-H2: Runtime-twirl besorolás
* ref = [érv.(A none) + érv.(C none)]/2 (a B a kettő között fut); Δ_rt = érv.(B runtime_twirl) − ref; Δ_m = érv.(A merged) − érv.(A none); Δ_e = érv.(A explicit) − érv.(A none); **M = Δ_rt − (Δ_m + Δ_e)/2**.
* Sodródás-tag: SD_d = max(0,5 pont, |C none − A none|/2); CI(M) = M ± t·√(SE(M)² + SD_d²).
* Döntés: CI(M) 0 fölött → „összevont-szerű”; 0 alatt → „explicit-szerű”; különben „köztes / eldöntetlen”; **ha a Q2-H4 elbukik → „eldöntetlen”**.
* Leíró: λ = (Δ_rt − Δ_m)/(Δ_e − Δ_m) CI-vel. **A Q1 „Runtime-szerű 50%” kar λ ≈ 0,72-nél volt, ezért a 0,5-ös vágás az „egészen explicit” és a „félig” esetet nem választja szét.**
* Korlát: a B jobban a Runtime a pubonkénti lövésszámhoz auto randomizációszámot választ; az A jobbeli kliensoldali twirl 4 rögzített keret/példány. A 3. futás (`d2d_hw2_template.py:733-736`) is így futott: `enable_gates=True`, `enable_measure=False`, `num_randomizations="auto"`, shots_per_randomization alapértelmezés. A randomizációk száma pubonként eltér, ez a B-job twirl-szórását az A-jobétól eltérővé teszi.

## 4. Q2-H3 és Q2-H4
* **H3:** a Q2 v1 becslője változatlan (kiegyensúlyozott, azonos áramkörön, 2 SE). **Új:** ha a maszk nélküli konzisztencia-ellenőrzés |értéke| > 2 SE, a H3 **„nem értelmezhető”**. Az önteszt D része a modellben tautológia (a szimuláció azonos kiolvasású párt ad, így a torzítatlanság konstrukció szerint adott); a valódi gépen a záró x hibája a becslőt elronthatja.
* **H4:** változatlan: |C none − A none| < 2 pont és |none_aa − none| < 2 pont (átlagokon).

## 5. Erőtábla (Q1-hez horgonyzott forgatókönyvek) és a lövésszám-döntés
Anchor: Q1 hardver: összbüntetés explicit − merged = −7,2 pont (Δ_m = −2,9, Δ_e = −10,1). H1-forgatókönyvek: impulzusrész −2,4 / −3,6 / −5,4 / −7,2, a többi időtartam. H2: λ = 0 / 0,5 / 0,72 / 1. A szórásban benne van a keretszórás (Q1: merged {100*fm:.2f}, explicit {100*fe:.2f} pont/keret; explicit–explicit_delay korreláció {RHO}), a lövészaj (c = {c:.3f}/√n) és egy {100*INSTSD:.1f} pontos példányhatás; job-sodródás SD {100*DRIFT:.1f} pont. Monte Carlo (6000 kísérlet/forgatókönyv), a jelzett szabályokkal. **Régi lövésszám → új lövésszám.**

**H1a (Δ_imp kimutatva) és H1b (Δ_idő kimutatva), P(kimutatva):**

{tab(h1o,h1n,['h1a','h1b'])}

**H1c (D előjele), P(helyes besorolás); a 3,6/7,2-es forgatókönyv D = 0, ott a „vegyes” a helyes:**

{tab(h1o,h1n,['h1c_idő','h1c_mix','h1c_imp'])}

**H2, P(összevont-szerű / köztes / explicit-szerű):**

{tab(h2o,h2n,['h2_m','h2_mid','h2_e'])}

**Lövésszám-döntés.** A D SD-je (12 egység): régi {100*sdo:.2f} pont (lövészaj {100*so:.2f}, keret {100*fo:.2f}), új {100*sdn:.2f} pont (lövészaj {100*sn:.2f}, keret {100*fn:.2f}): **{100*(1-sdn/sdo):.0f}% javulás** (≥ 20% a feltétel). A lövészaj dominál (a keretszórás a Q1-ből fix, a keretek száma most nem növelhető), ezért az A job lövésszáma nő a meglévő qpy-ken: merged 1024 → **3072**, explicit 1536 → **3072**, explicit_delay 1536 → **4096** lövés/példány (a többi változatlan). Az A job lövésszáma {shots_A(OLD)} → **{shots_A(NEW)}**, a B és C 4608-4608, összesen {shots_A(OLD)+9216} → **{shots_A(NEW)+9216}**. A runner-szabály szerinti becsült elszámolt idő (A+B+C): {bo[0]:.1f} s → **{bn[0]:.1f} s** (A {bn[1]:.1f}, B {bn[2]:.1f}, C {bn[3]:.1f}); feltétel ≤ 35 s: {'TELJESÜL' if bn[0]<=35 else 'NEM TELJESÜL'}. A QPU-idő 0,27–0,32 ms/lövéssel és 2 s/jobbal ≈ {(shots_A(NEW)+9216)*0.27e-3+6:.0f}–{(shots_A(NEW)+9216)*0.32e-3+6:.0f} s; a v1-ben szereplő 19–21 s helyett a **25 s-os (runner-szabály) becslés a mérvadó keret**, és az új lövésszámmal {bn[0]:.0f} s. A keretek száma (4/példány) korlát: a termék a **CI-s becslés**, a „vegyes / köztes” kimenet valószínű, ha a valódi hatás közel van a döntési határhoz.

## 6. Kiegészítések a v1-hez
* **Időzítés:** az explicit_delay és az explicit renderelt áramkörei CZ-kezdési ideje legfeljebb **17 dt = 68 ns**-mal tér el (a v1 ≤ 16 dt célját 1 dt-vel nem teljesítettem); a teljes időtartam eltérése ≤ 4 dt (16 ns). Műveletlista-szinten az egyezés pontos.
* **Példányok jóslata:** az 1016-os és 1019-es példány M1-jóslata az **1013-as állapot átcímkézve** („1013-másolat”): a valid/w0/w2 jóslatuk ezt a címkét kapja, a p_opt jóslatuk **kimarad a sávlefedésből**.
* **Futtató:** a `--dry-run` hívja a `verify_all`-t; a B job twirl-opciói explicit módon beállítva (`enable_gates=True`, `enable_measure=False`, `num_randomizations="auto"`, `shots_per_randomization="auto"`), a ténylegesen beállított `options` naplózva és a `submission.json`-ban; részleges beküldés utáni folytatás `--submit --jobs B,C`, betűnkénti duplikáció-védelemmel (helyi `submission.json` + szerveroldali `d2d_q2<betű>` tag, `service.jobs(job_tags=…)`); a `--fetch` jobonként azonnal ír, ellenőrzi a tageket és a backend nevét, a kalibrációt a job idejére menti, és kezeli a többszörös beküldési jegyzőkönyvet.

## 7. Szabályok
A v1 fennmaradó pontjai (karok, seedek, kockázatok) érvényesek. A hash rögzítése után a szkriptek nem módosulnak; változtatás új fájlnévvel és új hash-sel.
"""
open(os.path.join(HERE,'terv_q2_v2.md'),'w',encoding='utf-8',newline='\n').write(T)
print(T[T.index('**H1a'):T.index('## 6.')])
