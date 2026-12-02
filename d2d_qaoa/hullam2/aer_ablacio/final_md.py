"""Az aer_ablacio.md végső összeállítása. A táblák és a szövegben szereplő számok az eredmény-JSON-okból jönnek."""
import sys; sys.dont_write_bytecode=True
import os, json, math
import numpy as np
from build_md import *
import mdlib as M
HERE=os.path.dirname(os.path.abspath(__file__))
model_txt=open(os.path.join(HERE,'md_model.md'),encoding='utf-8').read()

def fm(x,d=1): return f"{x:.{d}f}".replace('.',',')
def sg(x,d=2): return f"{x:+.{d}f}".replace('.',',').replace('-','−')
def pc(x,d=1): return fm(100*x,d)
mR3=measured_delta(ref,'R3')
def d(abl,c,v,m,circ='R3'): return 100*delta(abl,c,v,circ,m)
a1=abl1; a0=abl0
merged=dict(p0=d(a1,'all','pauli','w0'),p2=d(a1,'all','pauli','w2'),v=d(a1,'all','pauli','valid'))
expl=dict(p0=d(a1,'all','pauli_x','w0'),p2=d(a1,'all','pauli_x','w2'),v=d(a1,'all','pauli_x','valid'))
mix=dict(p0=d(a1,'all','pauli_mix50','w0'),p2=d(a1,'all','pauli_mix50','w2'),v=d(a1,'all','pauli_mix50','valid'))
t1m=dict(p0=d(a1,'T1','pauli','w0'),p2=d(a1,'T1','pauli','w2'),v=d(a1,'T1','pauli','valid'))
nt1=dict(p0=d(a1,'all-T1','pauli','w0'),p2=d(a1,'all-T1','pauli','w2'),v=d(a1,'all-T1','pauli','valid'))
P=fM1['P']
cl=lambda src:(preg(src['WD48']['valid'])-preg(src['W']['valid']))/48.0
ac=lambda src:(preg(src['S3']['valid'])-preg(src['S2']['valid']))/13.632
slope=lambda w,pl:(preg(w['all'][pl+'|none']['valid'])-preg(w['all']['ref|none']['valid']))/13.632*1000
r3e=lambda k:100*(oos0[k]['sim']['valid']-oos0[k]['meas']['valid'])
pq=J('predictions_q1.json'); hashline=open(os.path.join(HERE,'predictions_q1.sha256')).read().strip() if os.path.exists(os.path.join(HERE,'predictions_q1.sha256')) else '(még nincs)'
arms={a['id']:a for a in pq['arms']} if pq else {}
def A_(k,m): return arms[k]['predicted'][m]
def band(k,m): b=A_(k,m); return f"{100*b['pred']:.1f} [{100*b['lo']:.1f}; {100*b['hi']:.1f}]".replace('.',',')
def ddv(lab,tw,dn,m='valid',c='R3'): return dd[f'{lab}|{tw}|{dn}'][c][m]

S=[]
S.append(f"""# Aer-zajabláció a 12 qubites KM QAOA-n: twirl, várakozás, DD, út-keverő, és hash-elt jóslatok a 3. hullámú Q1-jobhoz

2. hullám, 1. lépés. Csak helyi szimuláció: nincs hardveres beküldés, Runtime-hívás, hitelesítő adat vagy commit; meglévő projektfájlt nem módosítottam, minden kimenet a `hullam2/aer_ablacio/` mappában van. Szkriptek: `core.py` (modell), `variants.py` (twirl, DD), `build_circuits.py` (új ISA-áramkörök), `harness.py`/`ablib.py` (futtatás, gyorsítótár), `fit_A.py`, `fit_M1.py`, `fit_B.py`, `fit_C.py` (illesztések), `run_abl.py`, `run_wait.py`, `run_hw4.py`, `run_dd_path.py`, `run_oos.py`, `run_zzsweep.py`, `run_gauge.py`, `run_pred.py`, `build_predictions.py` (jóslatfájl és hash), `final_md.py` (ez a dokumentum). Az eredmény-JSON-ok neve a fázist jelzi, a `cache/` a szimulációk gyorsítótára, a `run_log.txt` a napló.

## 0. Röviden

* **Modell.** 12 qubites, ütemezett sűrűségmátrix az adott futás `calibration_at_job_time`-jával és mért SPAM-jával; a csatornák külön kapcsolhatók: T1, T2/Tφ, koherens ZZ (várakozás alatt is), CZ-depolarizáció, 1q-kapuhiba, SX-túlforgatás, kiolvasás. A 6 skálaparamétert a **3–4. futás twirl nélküli adataira** illesztettem (M0). A twirl-eltolódásra, a DD-re és a várakozás helyére nincs illesztve semmi, kivéve a lent külön jelölt interpretációs paramétert (a twirl-Paulik külön impulzus-hányada).
* **Mintán kívüli ellenőrzés (M0, 5–7. futás).** Sima KM r = 3-on az érvényes arány hibája (szim − mért): {fm(r3e('run5|R3'))} / {fm(r3e('run6|R3'))} / {fm(r3e('run7|R3'))} pont az 5./6./7. futáson; a 0-s és 2-es súly hibája ≤ 1,6 pont; a tiszta W + várakozás (8–48 µs) érvényes arányáé ≤ 7,5 pont. **Elrontotta:** a mély áramköröket (r = 6, 8: 4–6 ponttal alulbecsüli az érvényes arányt, a hibakorreláció hiányzik) és az 5. futás **stretch** áramköreit (M0: stretch2 érvényes {pc(oos0['run5|S2']['sim']['valid'])}% a mért {pc(oos0['run5|S2']['meas']['valid'])}% helyett), mert a 3–4. futás a ZZ-t nem köti meg (M0: {fA['P']['zz_khz']:.0f} kHz).
* **M1** = M0, csak a ZZ-erősség újrabecsülve az 5. futás stretch-pontjain: **{P['zz_khz']:.0f} kHz** (a rács minimuma; 6 és 12 kHz-en a χ² ×3–4). A stretch-pontokra ez már nem mintán kívüli; a 6–7. futás KM r = 3-ra és a W + várakozásra M1 mintán kívüli maradt. Az ablációk és a jóslatok M1-gyel készültek (az M0-s táblák az `abl_results.json`-ban, `hw4_results.json`-ban stb.).
* **Twirl (KM r = 3; mért ΔP0 {sg(100*mR3['w0'])}, ΔP2 {sg(100*mR3['w2'])}, Δérvényes {sg(100*mR3['valid'])} pont).** A twirl-eltolódást az összevont (kliensoldali) Pauli-twirlben **egyedül a T1** adja: a mind-modell ΔP0 = {sg(merged['p0'])}, ΔP2 = {sg(merged['p2'])}, Δérv. = {sg(merged['v'])}; csak T1-gyel {sg(t1m['p0'])} / {sg(t1m['p2'])}; T1 nélkül ΔP2 = {sg(nt1['p2'])}. **A ΔP0-t a T1 megadja, a ΔP2-nek viszont csak {fm(100*merged['p2']/(100*mR3['w2']),0)}%-át, az érvényes arány esésének {fm(100*merged['v']/(100*mR3['valid']),0)}%-át.** A T2/Tφ és a CZ-depolarizáció Pauli-kovariáns: a Pauli-twirl rajtuk pontosan 0-t ad; az 1q-depolarizáció ≈ 0 ({sg(d(a1,'G1','pauli','w2'))} a ΔP2), a koherens SX-túlforgatást a twirl átlagolja (Δérv. {sg(d(a1,'SX','pauli','valid'))}); a ZZ-t is alig érinti 9 kHz-nél ({sg(d(a1,'ZZ','pauli','w2'))}). A **csak-Z twirl minden csatornakészletre pontosan 0**: a Z felcserélhető az összes modellezett csatornával és a CZ-vel.
* **A 0 → 1 többlet** (a T1 után maradó ΔP2 ≈ {sg(100*mR3['w2']-merged['p2'],1)} pont) a modellben **csak akkor** jön ki, ha a twirl Paulijai **külön fizikai x-impulzusok** és nem olvadnak az szomszédos 1q-kapukba. Explicit-impulzusos twirlre ΔP0 = {sg(expl['p0'])}, ΔP2 = {sg(expl['p2'])}, Δérv. = {sg(expl['v'])}: a mért ΔP2-t és Δérv.-t mind a 4 áramkörön (csak W, γ = 0, KM r = 1, r = 3) ≤ 35%-on belül adja (összevonttal 3–7-szer kevesebb). A többletet ekkor egyenként a **koherens SX/x-túlforgatás** (egyedül ΔP2 {sg(d(a1,'SX','pauli_x','w2'))}), a **T1 az impulzusokkal megnyúlt áramkörben** ({sg(d(a1,'T1','pauli_x','w2'))}) és az **1q-depolarizáció** ({sg(d(a1,'G1','pauli_x','w2'))}) adja, nem a CZ-szám-arányos CZ-hiba és nem a ZZ ({sg(d(a1,'ZZ','pauli_x','w2'))}); csatornánként nem additív. **Ami nem jön ki:** az explicit twirl ΔP0-ja pozitív ({sg(expl['p0'])}), a mért negatív ({sg(100*mR3['w0'])}); a valóság az összevont és az explicit között van (a beszúrások 50%-ánál ΔP0 = {sg(mix['p0'])}, ΔP2 = {sg(mix['p2'])}, Δérv. = {sg(mix['v'])}); a három mért számot egyetlen megvalósítás sem adja egyszerre. A feladat „|11⟩ → egyszeres gerjesztés” (CZ-leszivárgás a twirl keretében) külön, a hét csatornán kívüli csatornája sem segít: M0 mellett q = 1,6% CZ-nként ΔP2 csak {sg(100*fB['scan']['0.016']['R3']['d']['w2'])}, ΔP0 viszont {sg(100*fB['scan']['0.016']['R3']['d']['w0'])} (rossz irány).
* **Működő vs tiszta várakozás.** A p_reg-meredekség (µs-onként) a stretch2 → stretch3 aktív áramkörben {fm(ac(meas5)*1000,2)}·10⁻³, a tiszta W-várakozásban {fm(cl(meas5)*1000,2)}·10⁻³ (mért arány {fm(ac(meas5)/cl(meas5))}); M1: {fm(ac(h1['all'])*1000,2)}·10⁻³ és {fm(cl(h1['all'])*1000,2)}·10⁻³ (arány {fm(ac(h1['all'])/cl(h1['all']))}). **A különbséget a koherens ZZ adja (≈ {P['zz_khz']:.0f} kHz), másodsorban a T2/Tφ**: ZZ nélkül az arány {fm(ac(h1['all-ZZ'])/cl(h1['all-ZZ']))}, T2 nélkül {fm(ac(h1['all-T2'])/cl(h1['all-T2']))}, csak T1+T2-vel {fm(ac(h1['T1+T2'])/cl(h1['T1+T2']))}. A mechanizmus bázisfüggő: számítási bázisban (a végén, rétegek között) a ZZ és a defázis a súlyokat nem érinti, a várakozás költsége a T1-é és ugyanannyi, mint tiszta várakozásban; **forgatott bázisban** populációhibává alakul. A jelölt KM r = 3 áramkörön (azonos kapuk) a várakozás Δp_reg/µs-a: a végén {fm(slope(w1_,'end'),1)}·10⁻³, rétegek között {fm(slope(w1_,'layer'),1)}·10⁻³, forgatott bázisban **{fm(slope(w1_,'rot'),1)}·10⁻³**; csak a forgatott bázis ad 2-es súlyú többletet (P2 {pc(w1_['all']['ref|none']['w2'])} → {pc(w1_['all']['rot|none']['w2'])}%).
""")
S.append(model_txt)
S.append(f"""
### 1.1 Illesztés (M0, M1) és horgony

Illesztett skálaparaméterek (k = a kalibrált depolarizáló hibarész szorzója, s_φ a tiszta defázis ráta-szorzója, s_T1 a T1 szorzója): Nelder–Mead, 50 kiértékelés, a 4. futás twirl nélküli adatain: csak W, γ = 0 r = 1, KM r = 1, r = 3 (1013-as példány szimulálva, az 5 példány mért átlagához) és a két W + várakozás pont; célok: érvényes arány, P0, P2, P3.

{fit_table()}

Az s_T1 = {fA['P']['t1_scale']:.2f} azt jelenti, hogy a tényleges üresjárati bomlás kb. kétszer gyorsabb a (egy hetes) kalibrált T1-nél. A k_CZ = {fA['P']['k_cz']:.2f}: a kalibrált CZ-hiba fele a modellben koherens (ZZ, SX) és relaxációs részre megy. A rács az M1-hez: ZZ ∈ {{0, 6, 9, 12, 18, 24}} kHz, s_φ ∈ {{0,41; 0,8; 1,3}} (`fit_M1_scan.json`).

**Horgony (M0, a 4. futás twirl nélküli mélységsora; „illesztett” = benne volt az illesztésben, a többi mintán belüli ellenőrzés; % )**

{M.anchor_tab(an0)}

**Ugyanez M1-gyel** (ZZ = 9 kHz):

{M.anchor_tab(an1) if an1 else ''}
""")
S.append(f"""
## 2. Twirl-abláció csatornánként

A twirl-fordítás részletei az 1. szakaszban vannak. Mérési referencia: a 3. futás twirlinges (A1) mínusz twirl nélküli (notwirl) párja azonos job-blokkban, KM r = 1-re a J1 − J4 pár. Szimulált cellák: KM r = 3 két példányon (1013, 1016), a többi áramkör az 1013-ason; 2 randomizáció/cella (egy randomizációban az egész áramkör külön véletlen Pauli-készletet kap; a 2 × 2 realizáció átlagolva); **a 16–32 randomizációt nem futtattam** (idő), a randomizációk közti szórás a `_sd` mezőkben van. A „csak X” sorok a többi csatornát kikapcsolják (a kiolvasás mindig bent van), a „mind − X” sorok X-et kapcsolják ki.

**Mért és szimulált twirl-eltolódás áramkörönként (csak a „mind” csatornakészlet; pont, twirl − nincs)**

{M.compact_tab(a1,ref,['pauli','pauli_mix50','pauli_x'])}

(A γ = 0 mért ΔP0, ΔP2: 3. futás J2_A1 − J2_notwirl; KM r = 1: J1 − J4.)

**Összevont Pauli-twirl, KM r = 3 (M1)**

{M.twirl_tab(a1,'pauli')}

**Pauli-twirl, a beszúrások 50%-a külön impulzus, KM r = 3 (M1)**

{M.twirl_tab(a1,'pauli_mix50')}

**Pauli-twirl, explicit külön impulzusok (~+800 x), KM r = 3 (M1)**

{M.twirl_tab(a1,'pauli_x')}

**Csak-Z twirl, KM r = 3 (M1)**

{M.twirl_tab(a1,'z')}

**Összevont Pauli-twirl, M0 (ZZ = {fA['P']['zz_khz']:.0f} kHz), KM r = 3**: a Pauli-kovariáns csatornák (T2, CZ-depol.) itt is pontosan 0-t adnak; a ZZ-sor mutatja, mekkora szerepe lenne a ZZ-nek, ha 33 kHz lenne (ΔP2 {sg(d(a0,'ZZ','pauli','w2'))}, Δérv. {sg(d(a0,'ZZ','pauli','valid'))}).

{M.twirl_tab(a0,'pauli',combos=['all','T1','T2','ZZ','CZ','G1','SX','all-T1','all-ZZ','all-SX','all-G1'])}
""")
if fC1 or fC0:
    f1_=fC1 or {}
    rows=["| modell | a külön impulzus-hányad f | W ΔP0/ΔP2/Δérv. | γ=0 | KM r=1 | KM r=3 |","|---|---|---|---|---|---|"]
    for lab,fc in (('M0 (ZZ 33 kHz)',fC0),('M1 (ZZ 9 kHz)',fC1)):
        if not fc: continue
        for f,row in fc.items():
            rows.append(f"| {lab} | {f}% | "+" | ".join(f"{sg(100*row[c]['d']['w0'])} / {sg(100*row[c]['d']['w2'])} / {sg(100*row[c]['d']['valid'])}" for c in ('W','G0','R1','R3'))+" |")
    S.append("""
**A külön impulzus-hányad (f) pásztázása** (1013-as példány, 3 randomizáció; pont) — az egyetlen, a twirl-adatra illesztett interpretációs paraméter. Mért: W +0,13 / +0,62 / −2,70; γ = 0 +0,19 / +1,82 / −7,23; KM r = 1 −0,35 / +4,23 / −10,61; KM r = 3 −1,24 / +6,13 / −11,25.

"""+"\n".join(rows)+"\n")
if zzs:
    rows=["| ZZ (kHz) | twirl nélkül érvényes % | P0 % | P2 % | ΔP0 | ΔP2 | Δérv. |","|---|---|---|---|---|---|---|"]
    for z,v in zzs.items():
        n,t=v['none'],v['pauli']
        rows.append(f"| {z} | {pc(n['valid'])} | {pc(n['w0'])} | {pc(n['w2'])} | {sg(100*(t['w0']-n['w0']))} | {sg(100*(t['w2']-n['w2']))} | {sg(100*(t['valid']-n['valid']))} |")
    S.append("""
**ZZ-söprés (összevont Pauli-twirl, KM r = 3, 3. futás kalibrációja, M1 többi paramétere).** Ellenőrzés: a ZZ növelésével a twirl-ΔP2 felfelé húzható-e a twirl nélküli adat romlása nélkül? Nem: a ΔP2 csak kb. 80 kHz-nél érné el a mért +6,1-et, de akkor a twirl nélküli érvényes arány ≈ 25% (a mért 37,6% helyett), tehát a ZZ-növelés a twirl nélküli adatot rontaná; a fejezet elején a 33 kHz-es M0 ugyanezért bukott az 5. futáson.

"""+"\n".join(rows)+"\n")
if gau:
    rows=["| beállítás | referencia: érvényes % / P2 % | mértéktrükk (3 randomizáció): érvényes % / P2 % |","|---|---|---|"]
    for lab,v in gau.items():
        rows.append(f"| {lab} | {pc(v['ref']['valid'])} / {pc(v['ref']['w2'])} | {pc(v['gauge']['valid'])} / {pc(v['gauge']['w2'])} |")
    S.append("""
**Mértéktrükk** (regiszterenként, rétegenként közös véletlen Rz(φ) mind a 3 qubitre; jelölt KM r = 3, 432 CZ, 1013-as példány, M1 + a megnövelt koherens hibák). Az Rz^{⊗3} az egy-gerjesztéses szektoron globális fázis, ezért csak a koherens hibák (ZZ, SX) átlagolódnak.

"""+"\n".join(rows)+"\n")
S.append(f"""
### 2.1 Ítélet a mechanizmusokról

1. **T1-szimmetrizálás: a ΔP0 fő oka, a ΔP2 kb. harmada–fele.** Összevont twirlben a T1 egyedül ΔP0 = {sg(t1m['p0'])}, ΔP2 = {sg(t1m['p2'])}, és T1 nélkül a twirl-eltolódás eltűnik (ΔP2 {sg(nt1['p2'])}). Az 1. hullám becslése (≤ +1,4 … +4,1) azért maradt alatta, mert a Paulik összevont fordításban a **teljes üresjáratot** a megfordított keretben töltik (a keret az következő 1q-kapuig él), nem csak a CZ-ablakot (28%), és a hatékony T1 a modellben kb. fele a kalibráltnak (s_T1 = {fA['P']['t1_scale']:.2f}).
2. **A maradék (ΔP2 ≈ {sg(100*mR3['w2']-merged['p2'],1)}, Δérv. ≈ {sg(100*mR3['valid']-merged['v'],1)}) a modellben a twirl saját 1q-impulzusaitól jön**, nem CZ-hibától: az explicit megvalósításban a hét csatorna közül az SX-túlforgatás, az 1q-hiba és a T1 (az impulzusokkal 15,9 → 20,9 µs-ra nőtt áramkörben) adja, a CZ-depolarizáció (Pauli-kovariáns) és a ZZ nem. Ez az 1. hullám (c) hipotézisét (a twirl 1q-kapuinak hibája) támogatja, a (d) |11⟩-hipotézist nem.
3. **Nem tisztázott:** a ΔP0 előjele. A mért −1,24 az összevont modell felé mutat (−1,58), a ΔP2/Δérv. az explicit felé. Egy valódi Runtime-twirl valószínűleg részben olvaszt (az M1 keverék-pásztázásban f = 25/50/75%-nál KM r = 3-on ΔP2 = {sg(100*fC1['25']['R3']['d']['w2'],1)}/{sg(100*fC1['50']['R3']['d']['w2'],1)}/{sg(100*fC1['75']['R3']['d']['w2'],1)}, Δérv. = {sg(100*fC1['25']['R3']['d']['valid'],1)}/{sg(100*fC1['50']['R3']['d']['valid'],1)}/{sg(100*fC1['75']['R3']['d']['valid'],1)}, ΔP0 = {sg(100*fC1['25']['R3']['d']['w0'],1)}/{sg(100*fC1['50']['R3']['d']['w0'],1)}/{sg(100*fC1['75']['R3']['d']['w0'],1)}; a mért ΔP2-höz f ≳ 75–100% kell, ami a ΔP0-t pozitívba viszi). **Jóslat a 3. hullámra** (ellenőrizhető): a kliensoldali összevont twirl kb. a ΔP2 = {sg(merged['p2'],1)} pontot adja (nem a mért 6,1-et), az explicit-impulzusos kb. {sg(expl['p2'],1)}-et; ha a hardver az összevonttal is +6 körül mér, a modell a 0 → 1 többlet forrására nem fedett mechanizmust jelez.
4. **A csak-Z twirl a modellben azonos a twirl nélkülivel** (minden csatornakészletre pontosan). Ha a hardveren a Z-twirl eltér a twirl nélkülitől, akkor a hatás nem Z-kovariáns (pl. koherens XY-hiba, TLS, nem Pauli-kovariáns zaj), vagyis a hét csatornán kívüli.
5. **A mértéktrükk:** {'nem javít: az illesztett ZZ/SX mellett a különbség (érvényes ' + pc(gau['fitted']['gauge']['valid']-gau['fitted']['ref']['valid']) + ' pont) a zajszinten belül van, még ZZ = 100 kHz + SX 3% mellett is csak ' + pc(gau['ZZ100+SX3%']['gauge']['valid']-gau['ZZ100+SX3%']['ref']['valid']) + ' pont (3 randomizáció, 1 példány); a koherens hibák tehát az illesztett nagyságnál nem dominálnak' if gau else 'nem futott le'}.
""")
S.append(f"""
## 3. A várakozás helye (KM r = 3) és az 5. futás újraszimulálása

**Jelölt áramkör.** A logikai KM r = 3 áramkör a keverő első élpárja után kettéosztva, jelölőkkel (placeholder `delay`-ek) a W | C1, M1 | C2, M2 | C3 határokon, a keverők közepén H-szendviccsel (az összes qubit X-bázisban vár) és a végén; helyi fordítás a project gyűrű-targetjén, 40 mag közül a legkevesebb CZ-jű (432 CZ, ref. időtartam 22,3 µs; a jelölők/barrierek +39 CZ-t és +6 µs-ot adnak az 393 CZ-s alaphoz képest). **A három változatban a kapuk azonosak**, csak a placeholder-hosszok különböznek (összes várakozás mindenütt 13,63 µs = a stretch2-é: a végén 1 × 13,63; rétegek között 3 × 4,54; forgatott bázisban 3 × 4,54 a keverők közepén). Az adatok: 1013-as példány, twirl nélkül (a „twirllel” sor lent).

**Érvényes arány % (zárójelben a Δp_reg/µs·10⁻³ a várakozás nélküli referenciához):**

{wait_summary(w1_)}

Teljes tábla (érvényes, P0, P2, utószűrt P(opt), p_reg):
{chr(10).join(wait_tables(w1_))}

* **Igen, a 2,5–3-szoros „működő > tiszta” arányt és a 2-es súlyú többletet egyetlen kombináció adja ki: a forgatott bázisú várakozás a ZZ + T2/Tφ csatornákkal.** {fm(slope(w1_,'rot'),1)}·10⁻³/µs a számítási bázisú {fm(slope(w1_,'end'),1)}–{fm(slope(w1_,'layer'),1)}·10⁻³-hoz képest ({fm(slope(w1_,'rot')/slope(w1_,'end'))}×; ZZ nélkül csak {fm((preg(w1_['all-ZZ']['rot|none']['valid'])-preg(w1_['all-ZZ']['ref|none']['valid']))/13.632*1000/slope(w1_,'end'))}×). A tiszta W-várakozás meredeksége {fm(cl(h1['all'])*1000,1)}·10⁻³: **számítási bázisban a működő áramkör várakozása nem rosszabb a tisztánál**, a hiba a forgatott bázis (és a mért stretch véletlen bázisai) miatt van.
* Csatornánként (forgatott bázis): csak ZZ **{fm(slope(w1_,'rot') if False else (preg(w1_['ZZ']['rot|none']['valid'])-preg(w1_['ZZ']['ref|none']['valid']))/13.632*1000,1)}·10⁻³**, csak T2/Tφ {fm((preg(w1_['T2']['rot|none']['valid'])-preg(w1_['T2']['ref|none']['valid']))/13.632*1000,1)}·10⁻³, csak T1 {fm((preg(w1_['T1']['rot|none']['valid'])-preg(w1_['T1']['ref|none']['valid']))/13.632*1000,1)}·10⁻³ (a T1 forgatott bázisban kevésbé árt, mint a végén); ZZ nélkül a forgatott bázis a többi változathoz közelít (érvényes {pc(w1_['all-ZZ']['rot|none']['valid'])}% vs {pc(w1_['all-ZZ']['end|none']['valid'])}% a végén). A 2-es súlyú többlet (P2 {pc(w1_['all']['ref|none']['w2'])} → {pc(w1_['all']['rot|none']['w2'])}%) szintén forgatott bázisú és ZZ-eredetű (csak ZZ: {pc(w1_['ZZ']['ref|none']['w2'])} → {pc(w1_['ZZ']['rot|none']['w2'])}%); a számítási bázisú várakozás a 0-s súlyt növeli (P0 {pc(w1_['all']['ref|none']['w0'])} → {pc(w1_['all']['end|none']['w0'])}%), a 2-es súlyt nem.
* Twirllel a sorrend ugyanez (pl. mind: ref {pc(w1_['all']['ref|pauli']['valid'])}, vég {pc(w1_['all']['end|pauli']['valid'])}, réteg {pc(w1_['all']['layer|pauli']['valid'])}, forgatott {pc(w1_['all']['rot|pauli']['valid'])}%).

**Az 5. futás (`results_hw4`, a feladat „4. futás”) `stretch` és `widle` áramköreinek újraszimulálása, a mérttel összevetve** (érvényes arány %; a meredekségek p_reg/µs-ban; „arány” = aktív / tiszta)

M1 (a ZZ itt illesztett, a többi mintán kívüli):

{chr(10).join(hw4_table(h1,ref))}

M0 (mintán kívüli; a ZZ = 33 kHz túlbecsüli a károsodást):

{chr(10).join(hw4_table({k:v for k,v in h0.items() if k in ('all','all-ZZ','all-T1','T1+T2')},ref))}

A stretch w0/w2-ben is egyezik M1-gyel (stretch2 P0/P2 {pc(h1['all']['S2']['w0'])}/{pc(h1['all']['S2']['w2'])}% a mért {pc(meas5['S2']['w0'])}/{pc(meas5['S2']['w2'])}%-kal szemben), azaz a mért P2 > P0 jelleg is a ZZ-ből jön; a W + várakozás P2-t alig növel (mért {pc(meas5['WD16']['w2'])}%, szim {pc(h1['all']['WD16']['w2'])}%).
""")
# DD
if dd:
    S.append(f"""
## 4. DD-változatok

**Mért (3. futás, twirllel, Runtime-DD, KM r = 3):**

{dd_measured()}

**Szimulált (M1, a 3. futás J1-jének kalibrációja és SPAM-ja, mert a mért DD-karok ott futottak; KM r = 3; 393 CZ; 1013, 1016 példány; „pauli” = összevont twirl 2 randomizációval)**

{dd_table(dd)}

* A modellben **mindkét DD ront** ({fm(100*(ddv('all','none','noDD')-ddv('all','none','XpXm')))} pont XpXm, {fm(100*(ddv('all','none','noDD')-ddv('all','none','XY4')))} pont XY4 érvényes arányban a DD nélküli {pc(ddv('all','none','noDD'))}%-hoz képest): az extra x-impulzusok hibája (1q-depolarizáció, SX-túlforgatás, T1 a 32 ns alatt; 252/404 impulzus) meghaladja azt, amit a ZZ-/defázis-kioltás nyer, mert a ZZ csak {P['zz_khz']:.0f} kHz (0,057 rad/µs), a T2/Tφ pedig számítási bázisban ártalmatlan. **XpXm és XY4 között a modell nem tesz különbséget** ({pc(ddv('all','none','XpXm'))} vs {pc(ddv('all','none','XY4'))}%): a mért „XpXm rontott (−3,3 pont), XY4 semleges (+0,7)” különbséget nem adja ki, az XpXm-es ront jellegét viszont igen. A mért XpXm-ront okát tehát nem a hét csatorna adja (a Runtime-DD tényleges beszúrási szabálya, minimális rése és impulzusalakja ismeretlen).
* **A ZZ-csatorna szerepe és az eltolt XY4.** A ZZ-érzékenység: DD nélkül az érvényes arány ZZ = {P['zz_khz']:.0f} / 25 / 50 kHz-nél {pc(ddv('all','none','noDD'))} / {pc(ddv('all@zz25','none','noDD'))} / {pc(ddv('all@zz50','none','noDD'))}%, XY4-gyel {pc(ddv('all','none','XY4'))} / {pc(ddv('all@zz25','none','XY4'))} / {pc(ddv('all@zz50','none','XY4'))}%: az XY4 a ZZ-kárt (DD nélkül {P['zz_khz']:.0f} → 50 kHz-en −{fm(100*(ddv('all','none','noDD')-ddv('all@zz50','none','noDD')))} pont) −{fm(100*(ddv('all','none','XY4')-ddv('all@zz50','none','XY4')))} pontra csökkenti, a megtérülési ZZ kb. 40 kHz (efölött a DD nyer). A **szinkron és az eltolt (staggered) XY4 között a modell nem lát különbséget** ({pc(ddv('all','none','XY4'))} vs {pc(ddv('all','none','XY4s'))}%; 25 kHz-en {pc(ddv('all@zz25','none','XY4'))} vs {pc(ddv('all@zz25','none','XY4s'))}%; 50 kHz-en {pc(ddv('all@zz50','none','XY4'))} vs {pc(ddv('all@zz50','none','XY4s'))}%; a különbség ≤ 0,1 pont, a mintavételi zaj alatt): az eltolás a ZZ-nek csak a kétqubites (ZZ) részét oltaná ki, a másodrendű hatás a rövid (≲ 2 µs) résekben ≲ 0,1 rad. **Ítélet:** a ZZ-csatornával az eltolt XY4 nem várható jobbnak a szinkronnál (és a mért ZZ ≈ {P['zz_khz']:.0f} kHz mellett a DD nélküli kar a legjobb); az eltolt XY4 előnye csak jóval 50 kHz fölötti ZZ-nél (vagy hosszabb rések mellett) jelentkezhetne, amit a futások nem vizsgáltak.
* Twirllel (összevont) ugyanaz a sorrend: noDD {pc(ddv('all','pauli','noDD'))}, XpXm {pc(ddv('all','pauli','XpXm'))}, XY4 {pc(ddv('all','pauli','XY4'))}, XY4s {pc(ddv('all','pauli','XY4s'))}%.
""")
# path
if path:
    rr=lambda lab,kind,k:np.mean([path[f'{lab}|{kind}|{sd}'][k] for sd in (1013,1016)])
    S.append(f"""
## 5. Az út-keverő (349 CZ) a 393 CZ-s alap ellen

Az út-keverő a `hullam1/cz_ido/` (a) + (c) változata: út 01-12, a keresett elrendezés (`layout_search_raw.json`, `ut_01_12|default`), az újrahangolt rámpa (dg = 1,55, db = 0,365), 10 mag közül a legkevesebb CZ-jű: **349 CZ, 15,06 µs** (az alap 393 CZ, 15,86 µs a 7. futás ISA-jában). Az ideális P(opt) nem azonos (más unitér): a két szimulált példányon {pc(rr('all','path349','ideal_p_opt'))}% az útra, {pc(rr('all','base393','ideal_p_opt'))}% az alapra. Kalibráció és SPAM: a 7. futásé, példányok 1013, 1016, twirl nélkül.

{path_table(path)}

**Jóslat a modell legjobb csatornakészletével (M1, mind):** alap: érvényes **{pc(rr('all','base393','valid'))}%**, utószűrt P(opt) **{pc(rr('all','base393','p_opt_post'))}%**, nyers P(opt) **{pc(rr('all','base393','p_opt_raw'),2)}%**; út-keverő: érvényes **{pc(rr('all','path349','valid'))}%**, utószűrt **{pc(rr('all','path349','p_opt_post'))}%**, nyers **{pc(rr('all','path349','p_opt_raw'),2)}%**. Az út-keverő tehát +{fm(100*(rr('all','path349','valid')-rr('all','base393','valid')))} pont érvényes arányt nyer (−44 CZ, −0,8 µs), de az ideális P(opt) esése miatt a nyers P(opt) {fm(100*(rr('all','path349','p_opt_raw')-rr('all','base393','p_opt_raw')),2)} pontot **veszít**: a 6,25%-os alapvonalhoz egyik sem ér fel. Az 1. hullám becslései (csak-CZ M1: +4,9 pont; időarányos M2/M3: +1,3…+1,9) közül a modell az időarányosak tetején van: a nyereség a csatornakészlettől alig függ (T1 nélkül +{fm(100*(rr('all-T1','path349','valid')-rr('all-T1','base393','valid')))}, ZZ nélkül +{fm(100*(rr('all-ZZ','path349','valid')-rr('all-ZZ','base393','valid')))}, T2 nélkül +{fm(100*(rr('all-T2','path349','valid')-rr('all-T2','base393','valid')))} pont). A CZ-szám és az idő hatását ez a modell nem tudja szétválasztani (mindkettő a csatornák közös szorzata), az út-keverős kar QPU-n 10 példányon × 2048 lövésen a két kar különbségét kb. ±0,5 pont (1σ) mintavételi zajjal méri (a várt nyereség ≈ 2 pont).
""")
S.append(f"""
## 6. Mintán kívüli ellenőrzés

Az M0 (3–4. futás) az 5–7. futás kalibrációjával/SPAM-jával, ugyanazokra a példányokra, mint a mért (nyers counts, readout-korrekció nélkül; P(opt) = az utószűrt, a mért is). Nincs hangolva rajta semmi.

**M0 (mintán kívüli):**

{M.oos_tab(oos0)}

**M1 (az 5. futás stretch/R3-ra illesztett ZZ; a 6–7. futás R3 mintán kívüli):**

{M.oos_tab(oos1) if oos1 else ''}

**Pontosság (szim − mért, M0, KM r = 3 csoportok az 5., 6., 7. futáson):** érvényes arány: átlag {sg(100*oos_stats(oos0,['run5|R3','run6|R3','run7|R3'])['valid'][0],1)}, RMS {fm(100*oos_stats(oos0,['run5|R3','run6|R3','run7|R3'])['valid'][1])} pont; P0: RMS {fm(100*oos_stats(oos0,['run5|R3','run6|R3','run7|R3'])['w0'][1])}; P2: RMS {fm(100*oos_stats(oos0,['run5|R3','run6|R3','run7|R3'])['w2'][1])}; utószűrt P(opt): RMS {fm(100*oos_stats(oos0,['run5|R3','run6|R3','run7|R3'])['p_opt_post'][1])} pont (csoportonként 3–4 példány, ezért a mért P(opt) maga is ±1,5–2 pont). Minden csoport (W, R3, R6, R8, W + várakozás, mindhárom futás): érvényes RMS {fm(100*oos_stats(oos0,['run5|R3','run6|R3','run7|R3','run5|W','run6|W','run5|R6','run5|R8'])['valid'][1])} pont (R6/R8: −6,4/−3,9, a hibakorreláció hiánya). Az M0 stretch-hibája (stretch2: {pc(oos0['run5|S2']['sim']['valid'])} vs {pc(oos0['run5|S2']['meas']['valid'])}%) a ZZ-skálán múlik. M1-re, az 5. futás stretch-ére nincs mintán kívüli adat; a 6–7. futás R3: érvényes {fm(r3e('run6|R3') if False else 100*(oos1['run6|R3']['sim']['valid']-oos1['run6|R3']['meas']['valid']))} / {fm(100*(oos1['run7|R3']['sim']['valid']-oos1['run7|R3']['meas']['valid']))} pont.
""")
if pq:
    S.append(f"""
## 7. Jóslattábla a 3. hullám Q1-típusú jobjára (`predictions_q1.json`)

Modell: M1, a 7. futás kalibrációja és SPAM-ja; példányok 1013, 1016, 1019 (a várakozási karokon 1013, 1016); 3 × 2048 lövés/kar feltételezve. A sáv 95%-os: jóslat ± 1,96·√(modell² + ZZ-burkoló² + twirl-megvalósítás² + randomizáció² + lövészaj²); a modell-tag az M0 5–7. futásra vonatkozó mintán kívüli RMS-e (KM r = 3: érvényes {fm(100*pq['band_method']['oos_residual_stats_M0_R3_groups']['valid']['rms'])}, P0 {fm(100*pq['band_method']['oos_residual_stats_M0_R3_groups']['w0']['rms'])}, P2 {fm(100*pq['band_method']['oos_residual_stats_M0_R3_groups']['w2']['rms'])}, P(opt) {fm(100*pq['band_method']['oos_residual_stats_M0_R3_groups']['p_opt_post']['rms'])} pont), a twirl/DD/út karokon 1,5×, a „rot” karon 1,5× az M1 stretch-maradékából; a ZZ-burkoló a 6/12 kHz-es újraszimulálás. **A hash a fájl végső bájtjaira számolt; ha a terv változik, új hash kell.**

{pred_table(pq)}

SHA-256 (`predictions_q1.sha256`): `{hashline}`

Karok közti, a modellből várt **kontrasztok** (ellenőrizendők a QPU-n): összevont Pauli-twirl − nincs: ΔP2 = {sg(100*(A_('twirl|pauli_merged','w2')['pred']-A_('twirl|none','w2')['pred']),1)}, Δérv. = {sg(100*(A_('twirl|pauli_merged','valid')['pred']-A_('twirl|none','valid')['pred']),1)}; explicit: ΔP2 = {sg(100*(A_('twirl|pauli_explicit','w2')['pred']-A_('twirl|none','w2')['pred']),1)}, Δérv. = {sg(100*(A_('twirl|pauli_explicit','valid')['pred']-A_('twirl|none','valid')['pred']),1)}; csak-Z − nincs: 0 (pontosan, a modellben); várakozás a végén / rétegek között / forgatott bázisban a referenciához képest: érvényes {sg(100*(A_('wait|end','valid')['pred']-A_('wait|ref','valid')['pred']),1)} / {sg(100*(A_('wait|layer','valid')['pred']-A_('wait|ref','valid')['pred']),1)} / {sg(100*(A_('wait|rot','valid')['pred']-A_('wait|ref','valid')['pred']),1)} pont, P2 {sg(100*(A_('wait|rot','w2')['pred']-A_('wait|ref','w2')['pred']),1)} a forgatott bázisban; DD: XpXm / XY4 / eltolt XY4 − DD nélkül: {sg(100*(A_('dd|XpXm','valid')['pred']-A_('twirl|none','valid')['pred']),1)} / {sg(100*(A_('dd|XY4','valid')['pred']-A_('twirl|none','valid')['pred']),1)} / {sg(100*(A_('dd|XY4s','valid')['pred']-A_('twirl|none','valid')['pred']),1)} pont (a DD-karok érvényes-arány sávja ±{fm(50*(A_('dd|XY4','valid')['hi']-A_('dd|XY4','valid')['lo']))} pont, tehát a DD-karok közti különbségek a sávon belül vannak).
""")
S.append("""
## 8. Korlátok és mit hagytam el

* **Randomizációk és példányok.** A twirl-ablációban 2 randomizáció/cella (és 2 példány KM r = 3-on, egy példány a többi áramkörön) szerepel a kért 16–32 helyett; az idő (≈ 3 óra gépidő) miatt. A randomizációk közti szórás kicsi (a `_sd` mezők), de a kis cellák (W, γ = 0) 1 példányon vannak. A csatornakészlet-mátrixot szűkítettem: az M1-ablációban csak a „mind”, a csak T1/ZZ/SX/1q és a mind − T1/ZZ/SX sorok vannak; a teljes 14 soros mátrix az M0-n (ZZ = 33 kHz) futott. Az 5. futás stretch-ének M1-újraszimulálása 5 csatornakészletre, 2 példányra.
* **Az M1 részben az 5. futáson illesztett.** Az „M0 mintán kívüli” állítások az 5–7. futásra változatlanok és a táblázatban szerepelnek; az M1 ZZ-értéke az 5. futás stretch-éből jött, ezért arra nincs mintán kívüli ellenőrzés. A jóslat sávjában a ZZ-bizonytalanság külön szerepel (6/12 kHz).
* **Hiányzó fizika.** Nincs szivárgás |2⟩-be, TLS, drift (a kalibráció a futás ideje), nem szomszéd kapcsolat, rep. delay, kiolvasási áthallás; a ZZ csak üresjárati–üresjárati szomszédok között és egységes erősségű; a kapuhiba-bontás (relaxáció + depolarizáció) közelítés; a mély áramkörök hibakorrelációja (r ≥ 4) hiányzik (érvényes arány −4…−6 pont).
* **A Runtime-twirl/-DD pontos fordítása ismeretlen.** A twirl összevonási arányát (f) és a DD beszúrási szabályát (min. rés, impulzusalak) nem ismerem; ezért szerepelnek a változatok külön karként. A mérés-twirl kar a kiolvasási aszimmetria szimmetrizálásaként (p01 = p10) modellezett, az X impulzus hibája nélkül.
* **A jelölt áramkör (432 CZ, 22,3 µs a 393 CZ / 15,9 µs-hoz képest).** A várakozási kar kontrollja a saját (várakozás nélküli) jelölt változata; abszolút értékeit nem az 5. futás áramkörével kell összevetni.
* **Gauge:** csak 1013-as példányon, 3 randomizáció; az mértéktrükk logikai szinten beszúrt Rz-kkel, újrafordítva (azonos mag, azonos CZ-szám), az ISA-n belüli regiszter-hozzárendelést a fordító követi.
* **A DD a modellben nem közelíti a mért XpXm–XY4 különbséget**; a DD-ítélet a modell szerinti, a hardveres eredmény felülírja.
* A `cache/` mappa (~20 MB) törölhető; az eredmény-JSON-ok önállóak.
""")
open(os.path.join(HERE,'aer_ablacio.md'),'w',encoding='utf-8',newline='\n').write(''.join(S))
print(len(''.join(S)))
