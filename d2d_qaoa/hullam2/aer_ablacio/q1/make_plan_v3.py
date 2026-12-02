"""terv_q1_v3.md: a terv_q1_v2.md kiegészítése (két leíró elemzés), a kontrasztok kiszámítása előtt. Determinisztikus."""
import sys, os, json, math; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__))
man=json.load(open(os.path.join(HERE,'circuits_manifest.json')))
v2=open(os.path.join(HERE,'terv_q1_v2.sha256')).read().split()[0]
# leolvasási pontosság a B) elemzéshez (a manifest maszkjaiból, tervezett lövésszámmal)
n_m1={}
for c in man['circuits']:
    if c['arm']!='twirl|pauli_merged+meas': continue
    for j,q in enumerate(c['measured_physical_qubits']):
        if (c['meas_flip_clbit_mask']>>j)&1: n_m1[q]=n_m1.get(q,0)+512
qs=sorted({q for c in man['circuits'] for q in c['measured_physical_qubits']})
ses=[]
for q in qs:
    nm=max(n_m1.get(q,0),1); var=0.25/6144+0.25/nm+2*0.25/2048; ses.append(math.sqrt(var))
se_mean=math.sqrt(sum(s*s for s in ses))/len(ses)
cnt=sorted(n_m1.get(q,0)//512 for q in qs)
T=f"""# Q1 QPU-job: előregisztrált terv, 3. változat (kiegészítés; a kontrasztok kiszámítása előtt rögzítve)

Ez a fájl a `terv_q1_v2.md` (SHA-256 `{v2}`) **kiegészítése**: két leíró (nem döntési) elemzést ad hozzá egy független hardveres bírálat nyomán. A karok, a példányok, a lövésszámok, a 4 elsődleges hipotézis és küszöbeik változatlanok.
**Mikor került be:** a manifest-áramkörök központi szimulációja (`sim_q1.py`) a v3 előtt lefutott, de egyetlen kontrasztot sem számoltam ki és nem néztem meg; a `contrasts_q1.py` és a kiegészítő szimulációk a v3 hash-elése után futnak. A v3-mal egyidejűleg bővült az `eval_q1.py` (szivárgás-elemzés, H3b-leolvasás, ZZ-modell-összevetés) és a `core.py` (opcionális élenkénti ZZ); mindkettő hash-e a `contrasts_q1.json`-ba kerül. A hardveres adat nincs meg.

## A) H3 a bázisfüggést teszteli, nem a ZZ-t; H3b leolvasási tábla
* A H3 (Δw2(rot − end), küszöb a v2 szerint) **a bázisfüggést** teszteli. Előzetes (már meglévő) adat: a `wait_results_M1.json` „mind − ZZ” sorában (1013-as példány, ZZ = 0) Δw2(rot − end) = 17,0 − 11,1 = **+5,9 pont**, azaz ZZ nélkül is a +4,4-es küszöb fölött van (a forgatott bázisban a T2/Tφ is w2-t termel). Egy H3-igen eredmény tehát nem bizonyítja, hogy a ZZ okozza; a ZZ-t a Δérvényes(rot − end) és a lenti H3b különíti el.
* **A kalibrált ZZ kisebb az illesztettnél.** A 7. futás `calibration_at_job_time.general` `zz_<a><b>` értékei a gyűrű 12 élén 4,0–7,25 kHz (átlag 5,82 kHz; az 5. futásé 5,79 kHz), az M1 egységes illesztett értéke 9 kHz. Konvenció: az értékek GHz-ben vannak megadva (pl. `zz_7273` = 7,23·10⁻⁶ GHz = 7,23 kHz); a modell a |11⟩ feltételes fázisát 2π·ν·t-nek veszi, ν = a kalibrációs érték mint frekvencia. **Az IBM `zz_` definíciója (frekvencia vagy körfrekvencia, a fázis normálása) ellenőrizetlen**; ha körfrekvencia lenne, a modellértékek 2π-vel kisebbek lennének.
* **H3b (leíró): előre rögzített leolvasási tábla.** A `wait|end` és `wait|rot` kar szimulációja a manifest áramköreivel, mind a 3 példányon, M1 többi paraméterével, egységes ZZ ∈ {{0, 4, 6, 9, 12}} kHz mellett; a tábla Δérvényes(rot − end) és Δw2(rot − end) (3 példány átlaga) ZZ szerint (`contrasts_q1.json` `h3b_table`). **Leolvasás:** a mért kontrasztot metrikánként lineárisan interpoláljuk a táblán (effektív ZZ), SD = a statisztikai SD / a tábla meredeksége; jelöljük, ha a mért érték a táblán kívül esik vagy a tábla nem monoton. A két metrika effektív ZZ-je közti eltérés a modell bázisfüggés-leírásának ellenőrzése. Csak leíró.
* **Kiegészítő jóslatsor (kalibrált ZZ).** M1, de **élenkénti kalibrált ZZ-vel** (7. futás, újraillesztés nélkül; a többi paraméter változatlan), a Q1 `wait|ref`, `wait|end`, `wait|layer`, `wait|rot` és `twirl|none` karján, 3 példányon (`contrasts_q1.json` `supplementary_calibrated_zz`). **„Melyik illik jobban”:** (i) előzetesen: az 5. futás stretch2/3 áramkörein az egységes 9 kHz és az 5. futás élenkénti kalibrált ZZ-je összevetve a mérttel (érvényes, w0, w2; a 9 kHz erre illesztett volt, a kalibrált nem); (ii) a hardveres adat után: a `wait|end/layer/rot − wait|ref` kontrasztok (érvényes és w2) mért értékének a két jóslattól való négyzetes eltérésösszege; a kisebb összegű illik jobban (az `eval_q1.py` számolja, leíró).

## B) |2⟩-szivárgás leolvasása a `pauli_merged+meas` karból (leíró, 0 s QPU)
* **Becslő.** Qubitenként E = P1(maszk nélküli `pauli_merged` kar) + P1(`pauli_merged+meas` kar azon keretei, ahol az adott qubit maszkbitje 1, a fizikai kimeneten, visszafordítás előtt) − [P1(`spam12_zeros`) + P1(`spam12_ones`)]. A tag a jobon belüli SPAM-áramkörökből: 1 + p01 − p10. Ha a |2⟩ szivárgás valószínűsége L, és r₂ a |2⟩ „1”-nek olvasásának aránya, akkor E ≈ L·(2r₂ − 1) (a |2⟩ nem követi az X-et). Kiegészítő, kar-belüli becslés: a `+meas` kar maszkbit = 0 és = 1 kereteinek P1-összege.
* **Vakság.** Ha r₂ ≈ ½, a próba **vak** (E ≈ 0 szivárgás mellett is). A próba csak az L·(2r₂ − 1) szorzatot adja, L-et és r₂-t külön nem.
* **A modell nulla-szintje.** A jóslat (szivárgás nélküli modell) E-értéke a szimulált áramkörökből számolt (`contrasts_q1.json` `leakage_null_pred`); a szivárgási jel az E − E_modell.
* **Kivitelezhetőség a mostani karokkal: korlátozottan.** Ugyanazon az áramkörön maszkos és maszk nélküli mérés **nincs** a jobban (minden `+meas` keret mindig maszkkal fut, és a `pauli_merged` kar keretei más seedekből jönnek). A kar-közti becslő feltevése, hogy a két kar logikailag azonos állapotot készít (a twirl logikailag identitás), és a végső x impulzus hibája elhanyagolható. A maszkbitek keretenként véletlenek, qubitenként a 12 `+meas` keretből {cnt[0]}–{cnt[-1]} keretben 1 (nem kiegyensúlyozott). A tervezett lövésszámmal a kar-közti becslő SE-je (12 qubit átlaga, binomiális, qubitek függetlenek): **≈ {100*se_mean:.2f} pont**, tehát csak L·|2r₂ − 1| ≳ {100*2*se_mean:.1f} pont (2 SE) volna kimutatható. **Ami kellene** (karokat nem adok hozzá, amíg nem szólsz): minden `+meas` keret két pubban, maszkkal és maszk nélkül (azonos áramkör, csak a záró x-ek hiányoznak), qubitenként kiegyensúlyozva, és nagyobb lövésszám a keretenként.

## Szabályok
Az előregisztrációs szabályok a v2 szerint; a hash rögzítése után a szkriptek nem módosulnak. Ha változtatni kell: új fájlnév, új hash.
"""
open(os.path.join(HERE,'terv_q1_v3.md'),'w',encoding='utf-8',newline='\n').write(T)
print(T[-2200:])
