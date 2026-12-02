"""terv_q2.md generálása (a kontrasztjóslatok és az áramkörök előtt). Determinisztikus; hash: terv_q2.sha256."""
import sys, os, json, math; sys.dont_write_bytecode=True
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); Q1=os.path.join(os.path.dirname(HERE),'q1')
ps=json.load(open(os.path.join(Q1,'pre_stats.json'))); c=ps['shot_sd_times_sqrtN']; fr=ps['frame_sd_per_frame']
q1sha=open(os.path.join(Q1,'hashes_q1.sha256')).read()
q1h=lambda n:[l.split()[0] for l in q1sha.splitlines() if l.split()[1]==n][0]
INST=3
S=dict(none=1536,none_aa=1536,merged=1024,explicit=1536,explicit_delay=1536,leak=2048,B=1536,C=1536)
tot_A=3*(S['none']+S['none_aa']+S['merged']+S['explicit']+S['explicit_delay']+2*S['leak'])+4*1024
tot_B=3*S['B']; tot_C=3*S['C']; tot=tot_A+tot_B+tot_C
se_arm=lambda s:c['valid']/math.sqrt(INST*s)
# H1 hatás: Q1 hardveres explicit - merged = -7,2 pont (impulzus+idő); idő-hatás becslés 0,36-1,0 pont/µs * 5 µs = 1,8-5; "impulzus" forgatókönyv: -4, "idő" forgatókönyv: 0
se_h1=100*math.sqrt(se_arm(S['explicit'])**2*2+2*(fr['pauli_x']['valid']/math.sqrt(4*INST))**2)
thr_h1=-2.0
Phi=lambda x:0.5*(1+math.erf(x/math.sqrt(2)))
p_h1_imp=Phi((thr_h1-(-4.0))/se_h1*-1) if False else Phi(abs(-4.0-thr_h1)/se_h1)
p_h1_time=Phi(abs(thr_h1-0.0)/se_h1)
# H2 MC: Q1 hardveres Δ értékek (merged -2,9; explicit -10,1), kar-SD-k a tervezett lövésszámmal, job-sodródás SD 0,5 pont
rng=np.random.default_rng(20261203); N=200000
def mc(truth,drift=0.5):
    sd=lambda s:100*se_arm(s)
    none=rng.normal(0,sd(S['none']),N); mer=rng.normal(-2.9,sd(S['merged']),N); exp=rng.normal(-10.1,sd(S['explicit']),N)
    rt=rng.normal(truth,sd(S['B']),N)+rng.normal(0,drift,N)
    cc=rng.normal(0,sd(S['C']),N)+rng.normal(0,drift,N)
    dm=mer-none; de=exp-none; dr=rt-none
    tie=np.abs(cc-none)>np.abs(dm-de)/2
    ok=(np.abs(dr-dm)<np.abs(dr-de)) if truth==-2.9 else (np.abs(dr-de)<np.abs(dr-dm))
    return float(np.mean(ok&~tie)),float(np.mean(tie))
pm,tm=mc(-2.9); pe,te=mc(-10.1)
# H3 szivárgás: becslő SE
n_pq=2*512   # qubitenként 2 (az X-szel mért) keret x 512 lövés
var=2*0.22/n_pq+(0.0099+0.0177)/2048
se_leak=math.sqrt(var)/math.sqrt(3*12)
det=1.96*se_leak; det90=(1.96+1.2816)*se_leak
# H4
se_d=100*math.sqrt(2)*se_arm(S['none']); p_h4=(2*Phi(2.0/se_d)-1)
T=f"""# Q2 QPU-csomag: előregisztrált terv (a kontrasztjóslatok és az áramkörök előtt rögzítve)

Státusz: terv. A Q1 (job dc64r82nj2vs73dma05g) eredménye után két nyitott kérdés lezárására: (1) a twirl-büntetés **impulzus vagy időtartam** okozza-e; (2) a korábbi Runtime-twirl **az explicit vagy az összevont** kliensoldali twirlre hasonlít-e. Mellé egy kiegyensúlyozott, ugyanazon az áramkörön mért szivárgáspróba. A modell változatlanul az M1 (`fit_M1.json`); az M1b csak leíró. A Q1 fájljait nem módosítom; a Q1 `hashes_q1.sha256` SHA-256-ja a Q2-kontrasztfájlba kerül. Hiba-helyesbítés a Q1-hez: a Q1 H4 versengő jóslata (XpXm −3,3 / XY4 +0,8) a **3. kingstoni futás** Runtime-DD-tesztjéből jön (twirllel együtt), nem az 5. futás stretch-adatából; a Q2 egyik hipotézise sem erre épül.

## 1. Eszköz, elrendezés, példányok
ibm_kingston, fix ring12 `[51,52,53,54,55,59,75,74,73,72,71,58]`, logikai → fizikai elrendezés `[52,53,55,71,72,74,58,73,75,51,54,59]`, mindenhol az 5. futás csomagjának 393 CZ-s KM r=3 ISA-áramköre (az alap), példányok **1013, 1016, 1019**. Új delay-t csak az explicit_delay és a leak-kar (lent) tartalmaz.

## 2. Három job, A → B → C, közvetlenül egymás után
Minden job egy SamplerV2 job (`mode=backend`), a pubok a manifest sorrendjében. Tagek: `d2d_q2a`, `d2d_q2b`, `d2d_q2c` + `psha_a_`/`psha_b_` (a kontrasztjóslat hash-e).

**A job (Runtime-twirl KI, DD KI):** `none`, `none_aa`, `merged`, `explicit`, `explicit_delay`, `leak`.
| kar | leírás | lövés/példány | pubok |
|---|---|---|---|
| none | KM r=3, twirl nélkül (referencia) | {S['none']} | 4 kör × {S['none']//4} |
| none_aa | ugyanaz az áramkör (azonos qpy), második, összefésült másolat: A/A-kontroll | {S['none_aa']} | 4 × {S['none_aa']//4} |
| merged | kliensoldali Pauli-twirl, a Paulik az 1q-kapukba összevonva (mint Q1-ben) | {S['merged']} | 4 keret × {S['merged']//4} |
| explicit | a Paulik külön x/rz kapuk (mint Q1-ben) | {S['explicit']} | 4 keret × {S['explicit']//4} |
| **explicit_delay** | **ugyanazok a Pauli-keretek, mint az explicit karban**; ahol az explicit külön x impulzust tesz, ott a szegmens ugyanolyan hosszú delay-jel pótolódik, a logikai Pauli összevonva (1q-szegmensbe szintetizálva) valósul meg, így logikailag identitás; az ütemezés/időtartam az explicit karéval egyezik (lásd 5. pont) | {S['explicit_delay']} | 4 keret × {S['explicit_delay']//4} |
| leak | összevont twirl-keret, minden keret **két** pubban: maszkkal (záró x a maszkolt qubiteken) és maszk nélkül (a maszkolt qubiteken az x helyén ugyanolyan hosszú delay); a maszk qubitenként kiegyensúlyozott (a 4 keretből pontosan 2-ben 1) | {S['leak']} maszkkal + {S['leak']} maszk nélkül | 4 keret × 2 × {S['leak']//4} |
SPAM: `spam12_zeros`, `spam12_ones`, 1024 lövés, a job elején és végén (összesen 4096 lövés).

**B job:** Runtime-twirl **BE** (`twirling.enable_gates=True`, `twirling.enable_measure=False`, `num_randomizations`/`shots_per_randomization` alapértelmezés = auto, DD KI), csak a `none` áramkör (az A job `none` áramkörével azonos qpy), 3 példány × {S['B']} lövés (`runtime_twirl` kar), 4 kör.
**C job:** csak `none`, Runtime-opciók mind KI, 3 példány × {S['C']} lövés, a sodródás kontrollja.

Seedek (rögzítve, `numpy.random.default_rng`): merged keret f: `920000 + 100·i + f`; explicit és explicit_delay (közös keretek): `930000 + 100·i + f`; leak twirl-keret: `940000 + 100·i + f`; leak-maszk: `950000 + i` (i = példány sorszáma 0..2). A pubok sorrendje: SPAM; 4 kör, egy körön belül minden (kar, példány) egyszer, a sorrend `default_rng(20261202 + r).permutation`; végül SPAM.

## 3. Lövésszám és QPU-idő
A job {tot_A} lövés, B {tot_B}, C {tot_C}; összesen **{tot}**. Időbecslés a korábbi elszámolásból (0,27–0,32 ms/lövés + ≈ 2 s/job): A ≈ {tot_A*0.27e-3+2:.1f}–{tot_A*0.32e-3+2:.1f} s, B ≈ {tot_B*0.27e-3+2:.1f}–{tot_B*0.32e-3+2:.1f} s, C ≈ {tot_C*0.27e-3+2:.1f}–{tot_C*0.32e-3+2:.1f} s; **összesen ≈ {tot*0.27e-3+6:.0f}–{tot*0.32e-3+6:.0f} s** (cél: legfeljebb kb. 20 s). A B jobban a Runtime-twirl kiterjesztheti a pub-számot és az áramkörök számát, ez a becslést felfelé viheti.

## 4. Elsődleges hipotézisek (4 döntés; minden más leíró)
A modell az M1, változatlanul. A küszöbök a két versengő jóslat felezőpontjai. Az **M1 jóslata az explicit_delay karra a tervhash után készül** (`contrasts_q2.json`); a küszöbszabály előre rögzített, a számérték a hardveres adat előtt rögzül.

**Q2-H1, impulzus vagy idő.** Δérvényes(explicit − explicit_delay), 3 példány átlaga. Ha az idő okozza a büntetést, ≈ 0; ha az impulzusok, a modell impulzushatásához közeli (negatív). Küszöb = (M1-jóslat + 0)/2. Az M1 mindkét karra adott jóslata és a küszöb a `contrasts_q2.json`-ban lesz. Erő (a Q1-ből sejthető −4,0-s impulzushatással vs 0-val, küszöb −2,0): SD = {se_h1:.2f} pont → P(helyes | impulzus) = {100*p_h1_imp:.1f}%, P(helyes | idő) = {100*p_h1_time:.1f}%. Következmény: ≈ 0 → a Q1 explicit-büntetése időtartam; negatív → az impulzusok (a pontos ráta M1-gyel összevethető).
**Q2-H2, Runtime-twirl.** Δérvényes(B `runtime_twirl` − A `none`). Szabály: a mért Δ-t az A job mért Δ(merged − none) és Δ(explicit − none) értékéhez hasonlítjuk; amelyikhez közelebb esik, az a besorolás. Ha |érv.(C) − érv.(A none)| > |Δ(merged) − Δ(explicit)|/2, az eredmény **döntetlen**. Erő (Monte Carlo, Q1-hardveres Δ_merged = −2,9, Δ_explicit = −10,1, a tervezett lövésszámmal, 0,5 pont job-sodródás-SD): ha a Runtime-twirl az összevonthoz hasonló: P(helyes besorolás) = {100*pm:.1f}% (döntetlen {100*tm:.1f}%); ha az explicithez: {100*pe:.1f}% (döntetlen {100*te:.1f}%).
**Q2-H3, szivárgás.** A kiegyensúlyozott, ugyanazon az áramkörön mért becslő: qubitenként és példányonként azokban a keretekben, ahol az adott qubiten maszk van, E = P1(maszk nélkül) + P1(maszkkal, a fizikai kimeneten) − [P1(spam12_zeros) + P1(spam12_ones)], átlag a keretekre, qubitekre és példányokra. Szignifikáns, ha E > 2 SE (SE binomiális, qubitek és példányok függetlenek). **Kimutatási küszöb a tervezett lövésszámmal:** SE ≈ {100*se_leak:.2f} pont → 2 SE = {100*det:.2f} pont; 90% erő az E-re {100*det90:.2f} pontnál. E ≈ L·(2r₂ − 1) (L: a |2⟩ szivárgás, r₂: a |2⟩ „1”-nek olvasásának aránya); **ha r₂ ≈ ½, a próba vak**. A becslőnek ideális (szivárgás nélküli, szimulált) countson torzítatlannak kell lennie (öntesztben mutatjuk). Kiegészítő ellenőrzés: azokban a keretekben, ahol a qubiten nincs maszk, a két pub azonos eloszlású (különbség ≈ 0).
**Q2-H4, sodródás.** |érv.(C `none`) − érv.(A `none`)| < 2 pont **és** |érv.(`none_aa`) − érv.(`none`)| < 2 pont az A jobon belül. SD (két kar különbsége) = {se_d:.2f} pont → P(a két feltétel egyike teljesül | nincs sodródás) = {100*p_h4:.1f}%, mindkettő ≈ {100*p_h4**2:.1f}%. Következmény: ha a H4 elbukik, a H1–H2 értelmezése a sodródás miatt óvatos.

**Leíró:** minden más kontraszt (merged/explicit/explicit_delay − none, explicit_delay − merged, leak_nomask − merged, maszk-visszafordítás hatása, runtime_twirl − none(C), none(C) − none(A), P(opt) metrikák), valamint az **M1b** jóslat. Az M1b az M1 azzal a változtatással, hogy a T1-költség a Q1 számítási bázisú várakozásához van skálázva (Q1: −4,9 mért vs −8,2 modell → a T1-időállandó ×1,67); csak leíró, a döntések az M1-gyel mennek.

## 5. Az explicit_delay időzítésének igazolása (a build után, `timing_check.json`)
Ugyanazokra a Pauli-keretekből (azonos seed) készül az explicit és az explicit_delay áramkör. Szegmensenként (két CZ között, qubitenként) az explicit szegmens hossza = az eredeti 1q-impulzusok + a beszúrt x impulzusok; az explicit_delay szegmensében az összevont (szintetizált) impulzusok + a hiányzó idő delay-ként. Igazolás: (a) a műveletlista szintjén, másodpercben, pontosan: azonos CZ-kezdési idők és azonos teljes időtartam (ALAP); (b) a renderelt (16 dt-re kerekített delay-ekkel kinyert) áramköröknél: a CZ-kezdési idők legnagyobb és a teljes időtartam eltérése dt-ben; (c) az esetek száma, ahol az összevont szegmens hosszabb, mint az explicit (ott delay nem pótolhat). A cél: (a) pontos egyezés, (b) ≤ 16 dt, (c) = 0.

## 6. Kiértékelő, önteszt, futtató
* `q2/eval_q2.py`: a Q1 kiértékelőjének közös függvényeit használja (importálja), saját hash-sel; kiszámolja az összes kontrasztot, a 4 döntést, (a)/(b) sávokat (statisztikai; modell: ZZ 6/12 kHz, T1 ±25%, SX 0×/2×) és a szivárgásbecslőt. Önteszt `eval_selftest.md`: a jóslatot adó countsok, a mindent megbuktató countsok, a maszk-visszafordítás, és a szivárgásbecslő torzítása ideális counton és beültetett 2%-os szivárgással.
* `q2/run_ibm_q2.py`: a `run_ibm_q1.py`-ból; javítások: `--dry-run` és `--submit` kölcsönösen kizáróak; dupla beküldés elleni védelem (helyi `runs/submit_*` vagy szerveroldali `d2d_q2*` tagű job esetén leáll); a `--fetch` ellenőrzi a pubok számát és lövésszámait és menti a `job.metrics()`-et és a kalibrációt; `verify_all` minden hash-elt fájlt (a tervet is) ellenőriz; három job.

## 7. Kockázatok
* **Runtime-twirl a B jobban:** a Runtime a ring-áramkörökbe Pauli-kapukat szúr; az áramköreink **explicit delay-eket** tartalmaznak (kitöltött ütemezés), ezért a Runtime-twirl a delay-ek mellett megnyújthatja az időt (a beszúrt kapuk nem rövidítik a delay-eket). A B-job `none`-ja ezért **időben nem azonos** az A job `none`-jával; a Δ(B − A) az impulzus- és időhatást együtt méri, ugyanúgy, ahogy a kliensoldali karok.
* **A `none_aa` azonos qpy-ból fut**, ezért az A/A csak a hardver/sodródás zaját méri, nem fordítási eltérést.
* **A leak-kar maszk nélküli pubja** a maszkolt qubiteken x helyett delay-t kap (azonos hossz); a renderelés 16 dt-re kerekít, így az időzítés ≤ 8 dt-vel eltérhet.
* A közös modellhiba (explicit twirl, számítási bázisú várakozás) a jóslatot torzíthatja; a döntések a kar-közti kontrasztokra épülnek, nem az abszolút jóslatra.
* A valódi dt/igazítás és a hardveres ütemezés kockázata a Q1 tervéből (v2 8. pont) változatlanul él.

## 8. Szabályok
A tervet, a szkripteket és a manifestet a hash-ek rögzítik; a hash rögzítése után a szkripteket nem módosítjuk (ha mégis, új fájlnévvel és új hash-sel). Q1 hash-ek hivatkozása: `hashes_q1.sha256` SHA-256 `{__import__('hashlib').sha256(open(os.path.join(Q1,'hashes_q1.sha256'),'rb').read()).hexdigest()}`.
"""
open(os.path.join(HERE,'terv_q2.md'),'w',encoding='utf-8',newline='\n').write(T)
print(T[T.index('## 3.'):T.index('## 5.')])
