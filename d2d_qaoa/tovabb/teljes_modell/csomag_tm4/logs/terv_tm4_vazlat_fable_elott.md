# tm4: a KM M1-en felüli gépi többletvesztesége a felhasználó/pár-összetétel függvényében; T(2,5) és azonos napi T(4,4), 12 qubit, hat job (előre rögzített terv)

**Mikor készült:** 2026-12-01 kb. 18:10. A T(2,5) zajos (M1) hangolása, a friss példányok, minden csomagáramkör és minden friss jóslat előtt készült. A T(2,5) ideális rámpaválasztása (`hangolas\sel_*.json`) ekkor már futott; ezek ideális szimulációs eredmények, gépi vagy M1-adat nincs bennük. Hash: `terv_tm4.sha256`. A végrehajtás paraméterei a `tm4_config.json`-ban vannak (SHA-256 alább); a csomag minden lépése ellenőrzi.

tm4_config.json SHA-256: (befagyasztáskor kitöltve, lásd 12. pont)

## 0. Amit e terv előtt láttam

- **14. futás** (tm1, T(4,4), azonos költségű karok): Z̄ = −0,25 (R_KM 0,68, R_pen 0,93).
- **16. futás** (tm3): Z_T = −0,197 [−0,341; −0,053], Z_L = +0,066 [−0,036; +0,168], Z_L − Z_T = +0,26 (p = 0,003). T(4,4) karok c r4 (840 CZ) és d 0,25γmax r4 (854 CZ); L(6) c r5 (824 CZ) és d 0,75γmax r6 (612 CZ).
- **17. futás** (tm3b, L(6), CZ-ben illesztett karok c r5 / d r8, 824 / 816 CZ): Z_b = −0,062 [−0,142; +0,017], nem kimutatható.
- **Példányszintű szórás** (`scratchpad` számítás a tm3/tm3b `eredmeny_*.json` és `predictions_*.json` alapján, jobon belül): SD(Z_i) T(4,4) 0,847 (ebből M1-szórás 0,549, lövészaj 0,549, gépi többlet **σ_extra,Z = 0,339**); L(6) d6 0,601 (σ_extra,Z = 0,229); L(6) d8 0,526 (σ_extra,Z ≈ 0).
- **Tervezési erőtábla** (SD(Z) = 0,85, egyoldalú hipotézisek, kétoldali α = 5%, J = 6; a ténylegesen futó példányokon a kapu újraszámol):

  | kiosztás jobonként | SE(Z_T25) | Z_T25 erő −0,20 / −0,10 | Z_T44 − Z_T25 erő 0,20 / 0,10 | Z_T44 erő −0,20 |
  |---|---|---|---|---|
  | egyenlő L/T25/T44 (29/29/28) | 0,064 | 0,87 / 0,34 | 0,58 / 0,19 | 0,86 |
  | T25-nehéz hármas (44/21/21) | 0,052 | 0,97 / 0,48 | 0,58 / 0,19 | 0,75 |
  | **T25 + T44 (56/30)** | **0,046** | **0,99 / 0,57** | 0,72 / 0,24 | **0,88** |
  | csak T25 (86) | 0,037 | 1,00 / 0,76 | – | – |

- A T(2,5) zajos hangolásának egyetlen sorát, friss példányt, áramkört vagy jóslatot sem láttam.

## 1. Kérdés és korlát

**Kérdés.** A tm3-ban a KM a teljes T(4,4) modellen az M1-jóslatához képest többet veszített a gépen, mint a büntetőtagos (Z_T = −0,20), a csak párokból álló L(6)-on nem. Megjelenik-e ez a többletveszteség 2 felhasználóval (T(2,5): 2 felhasználó + 5 pár), és ha igen, a 4 felhasználós T(4,4)-éhez mérhető-e (jelenlét), vagy annak kb. fele (fokozatos), vagy nem mutatható ki (a T(4,4)-hez kötött)?

**Korlát, előre.** 12 qubiten a felhasználók és a párok száma együtt változik (n + 2p = 12: 0/6, 2/5, 4/4). A kísérlet ezért az „összetétel” (felhasználó/pár) mentén mér, a felhasználók hatását nem választja el a párok számától. Modellenként más az elrendezés és a hangolt mélység is. Az olvasatok ennek megfelelően fogalmaznak.

## 2. Pontok és a napi kontroll döntése

- **T(2,5)** (új): a KM- és a büntetőtagos kar a 5. pont szerint.
- **T(4,4), azonos napi kontroll: igen.** Indok: (1) a T(4,4)-hatás napról napra változott (R_KM 0,68 → 0,90; Z −0,25 → −0,20); (2) ha a hatás ma nem jelenik meg, egy nem kimutatható Z_T25 önmagában értelmezhetetlen lenne. A karok a tm3-éi (c r4, d 0,25γmax r4), változatlan elrendezéssel.
- **L(6): ma nem fut.** Két független mérés van rá (tm3 Z_L = +0,07; tm3b, CZ-ben illesztve Z_b = −0,06), mindkettő nem kimutatható. A 0 felhasználós végpontot ezek adják, futáson kívüli összevetésként (összevonás nélkül). Egy harmadik csoport a tervezési táblában a T(2,5) erejét a kapu alá vinné (0,48 a −0,10-nél).

## 3. Elsődleges mennyiség és döntési szabály

- **Z_i = P_km,i / M̄_km − P_pen,i / M̄_pen** (mért nyers P(opt), példányonként), ahol M̄ a kar befagyasztott M1 nyers P(opt)-jának átlaga a modell teljes jobjainak példányain. Az M1 szerint Z̄ = 0; egy közös napi gépi tényező kiesik.
- **Elsődleges: Z̄_T25**, a T(2,5)-példányokon, job-blokkolva: Z̄ = (1/J)·Σ_j Z̄_j, SE² = (1/J²)·Σ_j s²_j / n_j, Welch–Satterthwaite-szabadságfok, kétoldali t-próba, α = 5%.
- **Kimenetek:**
  - Z̄_T25 < 0, elutasítva: „a KM M1-en felüli többletvesztesége 2 felhasználóval is kimutatható”;
  - Z̄_T25 > 0, elutasítva: „2 felhasználóval a KM a jóslatához képest kevesebbet veszít, mint a büntetőtagos”;
  - különben: „2 felhasználóval nem mutatható ki” (nem ekvivalencia).
- **Teljesség** (a tm3 szabálya): egy job teljes, ha a `problems` lista üres, a tagek és a backend helyesek, és pontosan a manifest pubjai jöttek vissza a manifest lövésszámával. Legalább 2 teljes job: ítélet a teljes jobokon; pontosan 1: leíró, „egy job, nincs ítélet”; 0: „nincs adat”. Mind a hat jobot egymás után küldöm be, mielőtt bármelyik eredményét megnézném; az elmaradt job hiányzó job. Ismétlés, pótlás és összevonás nincs.

## 4. Másodlagos próbák (előre rögzítve, α = 5%, többszörös korrekció nélkül, „másodlagos” címkével)

- **S1: Z̄_T44** (egymintás): a tm3-hatás azonos napi ismétlése.
- **S2: D = Z̄_T44 − Z̄_T25** (kétmintás, job-blokkolt, mint a tm3 Z_L − Z_T-je): eltér-e a 2 és a 4 felhasználós többletveszteség.
- **S3: Q = Z̄_T25 − Z̄_T44 / 2** (SE² = SE²_T25 + SE²_T44 / 4): a „fokozatos, 0 felhasználónál 0” olvasat próbája. Q = 0 a lineáris adaggal fér össze.
- **Nevesített jóslatok Z_T25-re** (leíró): „T(4,4)-hez kötött” 0; „fokozatos” −0,10; „jelenlét” −0,20. Melyik esik a 95% CI-be.
- **Leíró:** karonként R = gépi/M1 (job-rétegzett bootstrap 95%), ρ = R_km / R_pen, nyers P(opt), érvényes arány, utószűrt P(opt), korreláció a jóslattal, nyers Δ = P_km − P_pen; φ = Z̄_T25 / Z̄_T44 bootstrap CI-vel, csak ha S1 szignifikánsan < 0; jobonkénti Z̄_j, Cochran-Q; horgony, SPAM; összevetés a tm3/tm3b számaival (összevonás nélkül).

## 5. Karok

| modell | szerep | kar | elrendezés |
|---|---|---|---|
| T(4,4) | km | c r4 (rámpa: `sel_km.json`) | `noisy2\layouts.json` T4_4\|c |
| T(4,4) | pen | d 0,25γmax r4 (`sel_penbin.json` per_lambda) | T4_4\|d |
| T(2,5) | km | c, r a terv2 2. szabálya szerint (M1, 10 kiválasztó példány, kiterjesztési szabállyal) | `hangolas\noisy2\layouts.json` T2_5\|c (a `tm_noisy2.get_layout` szabályával) |
| T(2,5) | pen | d, λ a terv2 2. szabálya szerint; **r CZ-ben illesztve a km-karhoz** (lent) | T2_5\|d |

- **A T(2,5) büntetőtagos karjának mélysége** (előre rögzítve, a zajos hangolás eredményei előtt): ha a terv2 szerint hangolt (λ, r) kar CZ-száma a km-kar CZ-számának ±10%-án belül van, az marad; különben a hangolt λ mellett az az r ∈ {1, …, 10}, amelynek CZ-száma a km-karéhoz a legközelebb van (egyenlőségnél a nagyobb kiválasztó M1-átlag). A CZ-számot a hangolási ISA-n mérem (első kiválasztó példány, 1000-es seed), a `tm_noisy2.get_isa` útján. A rámpa r ≤ 6-ra a `hangolas\sel_penbin.json` per_lambda bejegyzése, különben a `tm_noisy2.ramp_d` szabálya (`hangolas\noisy2\ramps_extra.json`).
- **Miért illesztés:** a T(4,4) hangolt karjai kb. azonos CZ-sek (840 / 854), és a 0 felhasználós végpont legtisztább mérése is CZ-ben illesztett (tm3b). Így mindhárom pont azonos CZ-nél hasonlítja a két családot. Az időtartam eltérhet (a tm3b-ben 31 / 20 µs); ezt közlöm.
- **A T(2,5) hangolása** a terv2 protokollját változatlanul követi: `hangolas\tm4_t25.py --noisy` (a `tm_noisy2` függvényei, monkeypatch-csel átirányított kimenettel), 10 kiválasztó és 30 tesztpéldány (seed 1000-től, `hangolas\instances.json`). A tesztsorok és a terv2-sáv leírók.
- Közös: 12 qubites gyűrű (51–52–53–54–55–59–75–74–73–72–71–58), `V3.transpile_pinned_all` (10 mag, a legkevesebb CZ), ALAP-ütemezés 16 dt-s várakozásokkal, twirl, mérés-twirl és DD ki (mint a tm3). Dekóder: T(n,p) felhasználók clbit 0…n−1, k. pár (n+2k, n+2k+1); „11” tiltott.

## 6. Példányok és jobkiosztás

- **Generátor és szűrő:** a projekté (`tm_core.select_instances_full`, m = 2, mohó nem optimális és p_rand ≤ 0,02).
- **Seedek:** mindkét modellre **9000-től**; az első 6·56 = 336 megtartott T(2,5)- és 6·30 = 180 megtartott T(4,4)-példány.
- **Átfedés:** a csomag minden korábbi gépi és csomagolt példánylistát (`csomag_tm1`, `tm2`, `tm2b`, `tm3`, `tm3b`, a `kodolas_8q` összes manifestje és példánylistája), a közös `instances.json`-t és a `hangolas\instances.json`-t átnézi; azonos (méret, seed) esetén leáll.
- **Kiosztás:** modellenként seed szerint növekvő sorrend, a k. példány a `jobs[k mod 6]` jobba.

## 7. Job-felépítés, lövésszám, gépidő

- **Pubok jobonként:** SPAM csupa 0 és csupa 1 (2 × 512 lövés), horgony (`kodolas_8q\csomag\qpy\c8_r3__i1013.qpy`, bájtazonosan, 512 lövés), majd 86 példánypár: a T(4,4)-példányok egyenletesen elszórva (a pozíció i = 0…85 T(4,4), ha ⌊(i+1)·30/86⌋ > ⌊i·30/86⌋), a többi T(2,5). Karsorrend modellenként: páros sorszámú példánynál (km, pen), páratlannál (pen, km). Összesen 3 + 172 = **175 pub**.
- **Lövésszám** (példány-karonként azonos): a legnagyobb 16-tal osztható érték (≤ 8192), amellyel minden job becsült elszámolt ideje **≤ 27,5 s**. Képlet (tm3): max(1,047·m + 3,95; 1,29·m), m = Σ lövés·(időtartam + 250 µs), a megépített ISA-k időtartamaival.
- **`--max-exec` jobonként 33 s; Σ = 198 s ≤ 200 s,** így a QPU-felhasználás akkor sem lépi át a 200 s-ot, ha minden job a határig fut. (A tm3-ban a tényleges/becsült arány 26 / 29,5 = 0,88 volt.)
- Az `uj` fiókon a tm4 előtt kb. 378 s maradt; az első job előtt keretlekérdezés.

## 8. Jóslat

- M1 a 15. futás kalibrációjával (mint a tm3, a Z összevethetősége miatt): `csomag_tm2b\runs\fetch_A_dc71k5anj2vs73dnkd00\job_meta.json` `calibration_at_job_time`, SPAM a `counts_tm2b.json`-ból; a megépített ISA-kon, a ténylegesen futó példányokon.

## 9. Kapu (a ténylegesen futó példányokon, befagyasztás előtt)

- **Szórásmodell** modellenként és jobonként: Var(Z_i) = Var_i(Z_i^M1) + átlagos lövésvariancia (binomiális, az M1-jóslat P-ivel és a csomag lövésszámával, mindkét karra, M̄²-tel osztva) + σ²_extra,Z.
- **σ_extra,Z = 0,34** (tm3 T(4,4), a három kalibráció legnagyobbja; érzékenység: 0 és 0,45).
- **Erő** a job-blokkolt SE-vel, nemcentrális t-vel, kétoldali α = 5%.
- **GO, ha mind teljesül:**
  1. a Z_T25 próbájának ereje **≥ 80% Z = −0,20-nál** (a tm3-hatás) **és ≥ 50% Z = −0,10-nél** (a hatás fele, a „fokozatos” olvasat);
  2. a heti Claude-használat a kapunál < 37% (a 38%-os megállás előtt a beküldésre, lekérésre és kiértékelésre is maradjon);
  3. a review blokkoló hibái egy javítási körben megszűnnek.
- Leíró: S1 ereje −0,20-nál, S2 ereje 0,10 és 0,20 eltérésnél.
- NO-GO esetén nincs befagyasztás és nincs beküldés; a csomag áramkörei és jóslata leíróként maradnak.

## 10. Együttes olvasat (előre rögzítve; ítélet csak a 3. pontra)

| Z_T25 | S2: Z_T44 − Z_T25 | S1: Z_T44 | olvasat |
|---|---|---|---|
| < 0 szign. | nem kimutatható | < 0 szign. | a többletveszteség 2 felhasználóval is megjelenik, és a 4 felhasználósétól nem különböztethető meg: **jelenlét-jellegű** az összetétel mentén (a fokozatos nincs kizárva, ha S3 sem szignifikáns) |
| < 0 szign. | < 0 szign. | < 0 szign. | megjelenik, de 4 felhasználóval nagyobb: **fokozatos** az összetétel mentén |
| nem kimutatható | < 0 szign. | < 0 szign. | 2 felhasználóval nem mutatható ki, 4-gyel nagyobb: **a T(4,4)-hez (vagy a több felhasználóhoz) kötött** |
| nem kimutatható | nem kimutatható | < 0 szign. | a T(2,5) helye eldöntetlen |
| bármi | bármi | nem kimutatható | a T(4,4)-többletveszteség ma nem ismétlődött; a T(2,5)-olvasat ehhez képest korlátozott |
| más | | | leírva, ítélet csak Z_T25-re |

- Mindegyik olvasat „az összetétel mentén” értendő (1. pont); a 0 felhasználós végpont a tm3/tm3b-ből jön, más napról.

## 11. Csomag, ellenőrzések, beküldés

- **Kód** (`pkg_tm4.py`, `eval_tm4.py`, `run_ibm_tm4.py`) a tm3/tm3b mintájára. A T(2,5) bejegyzései (példányok, rámpák, elrendezés) a `hangolas\` fájljaiból, a T(4,4)-éi a közös fájlokból jönnek (unió, a közös fájlok írása nélkül). **Regressziós ellenőrzés:** a tm3 7000-es T(4,4)-példánya a tm4 útján ugyanazt a CZ-számot (840, 854) és ideális P(opt)-ot adja, mint a tm3 csomagban.
- **Befagyasztás:** `predictions_tm4.json` (+ `.sha256`), benne a kapu, a nevesített jóslatok, minden csomagfájl és a `model_files` hashe (a közös fájlok és a `hangolas\` fájljai, az `ellenoriz_model_files.py` által feloldható úttal); `hashes_tm4.sha256`. Tagek: `d2d_tm4`, `d2d_tm4_{J}`, a jóslat hashe két tagban.
- **Ellenőrzések:** `--verify`; FakeKingston `--dry-run` minden jobra; `eval_tm4.py --selftest` (a 0/1/5/6 teljes job ágain); `sha256sum -c`; valódi `--dry-run --real-backend --account uj`; `python ellenoriz_model_files.py` → rendben.
- **Független review** (más modell, a terv és a csomag alapján); javítás és újrafagyasztás gépi adat előtt.
- **Beküldés:** keretlekérdezés `--usage --account uj`; tag-ellenőrzés (0 korábbi `d2d_tm4` job); jobonként pontosan egy beküldés `--account uj --max-exec 33`; a futtató helyi zárfájlja és szerveroldali duplikációvédelme; összesített QPU-őr (beküldött jobok `max-exec`-je + az új ≤ 200 s).
- **Kiértékelés** a befagyasztott `eval_tm4.py`-jal, változtatás nélkül.

## 12. Keretek és közös fájlok

- A hash-ben rögzített közös fájlok (`tm_core.py`, `tm_noisy*.py`, `noisy2\layouts.json`, `sel_*.json`, `instances.json`, `kodolas_8q\*`) nem módosulnak; a T(2,5) minden fájlja a `csomag_tm4\hangolas\` mappában van. Hashük a terv előtt: `csomag_tm4\logs\kozos_fajlok_elotte.sha256`.
- CPU: legfeljebb 7 egyszálas folyamat (BLAS = 1), legalább 3 GB szabad RAM.
- Hitelesítő adatot a session nem olvas és nem ír; a `QiskitRuntimeService` csak `name='uj'`-vel, csak keretlekérdezéshez, beküldéshez és lekéréshez.
