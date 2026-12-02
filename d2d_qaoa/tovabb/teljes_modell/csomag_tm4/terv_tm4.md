# tm4: a KM M1-en felüli gépi többletvesztesége a felhasználó/pár-összetétel függvényében; T(2,5) és azonos napi T(4,4), 12 qubit, hat job (előre rögzített terv)

**Mikor készült:** 2026-12-01, a vázlat 17:42-kor, a végleges szöveg a Fable-tervkritika után, kb. 18:00-kor. Hash: `terv_tm4.sha256`. A végrehajtás paraméterei a `tm4_config.json`-ban vannak (SHA-256 alább); a csomag minden lépése ellenőrzi.

tm4_config.json SHA-256: lásd `terv_tm4.sha256` második sora (a két fájl együtt hash-elve, a friss példányok előtt).

**Időrend, pontosan:**
- 17:37–17:45: a T(2,5) kiválasztó/tesztpéldányai (seed 1000–1039) és ideális rámpái (`hangolas\sel_km.json`, `sel_penbin.json`; ideális szimuláció, gépi vagy M1-adat nélkül).
- 17:42:47: a tervvázlat, benne a T(2,5) büntetőtagos karjának CZ-illesztési szabálya (5. pont). Változatlan másolata: `logs\terv_tm4_vazlat_fable_elott.md` (`647dad97…`).
- 17:45–17:46: a T(2,5) elrendezései és d r8 rámpái; 17:46:10-től a T(2,5) zajos (M1) hangolása (`hangolas\part_T2_5_P*.json`).
- **Amit a zajos hangolásból e terv előtt láttam:** négy rész első sorát (17:47; i1001, r = 1: c 210 CZ, nyers P(opt) 0,85%; d 173 CZ, 0,57–0,62% három λ-val), az elrendezéseket és a négy r8-rámpát. Mást nem; kiválasztó átlagot, választott kart vagy tesztsort nem.
- A Fable-tervkritika a vázlatot látta (a hangolás kimeneteit szándékosan nem nyitotta meg); a javaslatait a 13. pont sorolja fel.

## 0. Amit e terv előtt láttam

- **14. futás** (tm1, T(4,4), azonos költségű karok): Z̄ = −0,25 (R_KM 0,68, R_pen 0,93).
- **16. futás** (tm3): Z_T = −0,197 [−0,341; −0,053], Z_L = +0,066 [−0,036; +0,168], Z_L − Z_T = +0,26 (p = 0,003). T(4,4) karok c r4 (840 CZ, 34,2 µs) és d 0,25γmax r4 (854 CZ, 31,9 µs).
- **17. futás** (tm3b, L(6), CZ-ben illesztett karok c r5 / d r8, 824 / 816 CZ): Z_b = −0,062 [−0,142; +0,017], nem kimutatható.
- **Z-szórás a tm3/tm3b adatain** (`logs\z_szoras_kalibracio.py` → `.out`; utólagos, ismert adatokon, a tervezéshez), jobon belül:

  | adat | SD(Z_i) nyers | SD(e_i) reziduális (13.4) | lövészaj | σ_extra,Z (a 9. pont modelljében) |
  |---|---|---|---|---|
  | tm3 T(4,4) | 0,847 | 0,782 | 0,549 | **0,339** |
  | tm3 L(6) d6 | 0,601 | 0,660 | 0,481 | 0,229 |
  | tm3b L(6) d8 | 0,526 | 0,554 | 0,471 | ≈ 0 |

  M1-szerinti nullszimulációban (2000 menet) a nyers SE-jű próba I. fajú hibája 0,4–4,5% (konzervatív), a reziduálisé 4,8–6,7%.
- **Tervezési erőtábla** (`logs\tervezesi_ero.py`; SD(Z) = 0,85, J = 6, kétoldali α = 5%; a ténylegesen futó példányokon a kapu újraszámol):

  | kiosztás jobonként | SE(Z_T25) | Z_T25 erő −0,20 / −0,10 | Z_T44 − Z_T25 erő 0,20 / 0,10 | Z_T44 erő −0,20 |
  |---|---|---|---|---|
  | egyenlő L/T25/T44 (29/29/28) | 0,064 | 0,87 / 0,34 | 0,58 / 0,19 | 0,86 |
  | T25-nehéz hármas (44/21/21) | 0,052 | 0,97 / 0,48 | 0,58 / 0,19 | 0,75 |
  | **T25 + T44 (56/30)** | **0,046** | **0,99 / 0,57** | 0,72 / 0,24 | **0,88** |
  | csak T25 (86) | 0,037 | 1,00 / 0,76 | – | – |

## 1. Kérdés és korlát

**Kérdés.** A tm3-ban a KM a teljes T(4,4) modellen az M1-jóslatához képest többet veszített a gépen, mint a büntetőtagos (Z_T = −0,20), a csak párokból álló L(6)-on nem. Megjelenik-e ez 2 felhasználóval (T(2,5): 2 felhasználó + 5 pár), és ha igen, a 4 felhasználósához mérhető (jelenlét), kisebb (közbülső), vagy nem mutatható ki (a T(4,4)-hez kötött)?

**Korlát, előre.**
- 12 qubiten a felhasználók és a párok száma együtt változik (n + 2p = 12: 0/6, 2/5, 4/4). A kísérlet az összetétel mentén mér, a felhasználókat a párok számától nem választja el. Modellenként más az elrendezés és a hangolt mélység is.
- **Felbontás:** a futás a két végletet (T(4,4)-hez kötött kontra jelenlét) tudja szétválasztani; a közbülsőt egyiktől sem megbízhatóan (0,10-es eltérésnél az S2 ereje kb. 0,24, az S3-é kb. 0,4).
- A 0 felhasználós végpont más napról jön (tm3, tm3b); a Z_b CI-je −0,14-ig ér.

## 2. Pontok és a napi kontroll döntése

- **T(2,5)** (új), karok az 5. pont szerint.
- **T(4,4), azonos napi kontroll: igen.** (1) A T(4,4)-hatás napról napra változott (R_KM 0,68 → 0,90; Z −0,25 → −0,20). (2) Ha a hatás ma nem jelenik meg, egy nem kimutatható Z_T25 önmagában értelmezhetetlen. (3) A 10. pont nevesített hipotézisei a mai Z_T44-höz mérnek. A karok a tm3-éi (c r4, d 0,25γmax r4), változatlan elrendezéssel.
- **L(6): ma nem fut.** Két mérés van rá (Z_L = +0,07; Z_b = −0,06), mindkettő nem kimutatható; egy harmadik csoport a T(2,5) erejét a kapu alá vinné (0,48 a −0,10-nél).

## 3. Elsődleges mennyiség és döntési szabály

- **Z_i = P_km,i / M̄_km − P_pen,i / M̄_pen** (mért nyers P(opt)), ahol M̄ a kar befagyasztott M1 nyers P(opt)-jának átlaga a modell teljes jobjainak példányain. Az M1 szerint Z̄ = 0; egy közös napi gépi tényező kiesik.
- **Elsődleges: Z̄_T25**, job-blokkolva, **a tm3 gépezetével**: Z̄ = (1/J)·Σ_j Z̄_j, SE² = (1/J²)·Σ_j s²_j / n_j (s_j a nyers Z_i jobon belüli szórása), Welch–Satterthwaite-szabadságfok, kétoldali t-próba, α = 5%. (A reziduális SE előre rögzített érzékenységi számítás, 13.4.)
- **Kimenetek:**
  - Z̄_T25 < 0, elutasítva: „a KM M1-en felüli többletvesztesége 2 felhasználóval is kimutatható”;
  - Z̄_T25 > 0, elutasítva: „2 felhasználóval a KM a jóslatához képest kevesebbet veszít, mint a büntetőtagos”;
  - különben: „2 felhasználóval nem mutatható ki” (nem ekvivalencia).
- **Teljesség** (a tm3 szabálya): egy job teljes, ha a `problems` lista üres, a tagek és a backend helyesek, és pontosan a manifest pubjai jöttek vissza a manifest lövésszámával. Legalább 2 teljes job: ítélet a teljes jobokon; pontosan 1: leíró, „egy job, nincs ítélet”; 0: „nincs adat”. Mind a hat jobot egymás után küldöm be, mielőtt bármelyik eredményét megnézném; az elmaradt job hiányzó job. Ismétlés, pótlás és összevonás nincs.

## 4. Másodlagos próbák (előre rögzítve, α = 5%, „másodlagos” címkével)

- **S1: Z̄_T44** (egymintás): a tm3-hatás azonos napi ismétlése.
- **S2: D = Z̄_T44 − Z̄_T25** (kétmintás, job-blokkolt, mint a tm3 Z_L − Z_T-je). D = 0: „jelenlét” (J).
- **S3: Q = Z̄_T25 − Z̄_T44 / 2**, SE² = SE²_T25 + SE²_T44 / 4, a szabadságfok Welch–Satterthwaite a komponensekre. Q = 0: „a felhasználószámban lineáris, 0 felhasználónál 0” (F).
- **Többszörös próbák:** korrekció nincs. Ha S1 szignifikáns, a K (Z_T25 = 0), F (Q = 0) és J (D = 0) hipotézis három különböző Z_T25-értéket állít, legfeljebb egy lehet igaz, így az egyenként 5%-os próbák családszintű hibája ≤ 5%.
- **Leíró:**
  - S2′ = ln ρ_T44 − ln ρ_T25 (ρ = R_km / R_pen), job-rétegzett bootstrap 95% CI; ha S2-től előjelben vagy szignifikanciában eltér, az olvasat „skálaérzékeny” címkét kap (Z = R_pen·(ρ − 1), a modellfüggő R_pen átskálázza a nagyságokat);
  - φ = Z̄_T25 / Z̄_T44 bootstrap CI-vel, csak ha S1 szignifikánsan < 0; a nevesített értékek φ = 0 (K), ½ (F), 1 (J), mellé leíróként φ = 10/16 ≈ 0,63 (a felhasználó–pár kölcsönhatások n·p száma szerinti adag);
  - karonként R = gépi/M1 (job-rétegzett bootstrap 95%), ρ, nyers P(opt), érvényes arány, utószűrt P(opt), korreláció a jóslattal, nyers Δ = P_km − P_pen;
  - jobonkénti Z̄_j, Cochran-Q; horgony, SPAM; összevetés a tm3/tm3b számaival (összevonás nélkül).

## 5. Karok

| modell | szerep | kar | elrendezés |
|---|---|---|---|
| T(4,4) | km | c r4 (rámpa: `sel_km.json`) | `noisy2\layouts.json` T4_4\|c |
| T(4,4) | pen | d 0,25γmax r4 (`sel_penbin.json` per_lambda) | T4_4\|d |
| T(2,5) | km | c, r a terv2 2. szabálya szerint (M1, 10 kiválasztó példány, kiterjesztési szabállyal) | `hangolas\noisy2\layouts.json` T2_5\|c |
| T(2,5) | pen | d, λ a terv2 2. szabálya szerint; **r CZ-ben illesztve a km-karhoz** | T2_5\|d |

- **A T(2,5) büntetőtagos karjának mélysége** (a vázlatban 17:42-kor rögzítve): ha a terv2 szerint hangolt (λ, r) kar CZ-száma a km-karénak ±10%-án belül van, az marad. Különben a hangolt λ mellett az az r ∈ {1, …, 10}, amelynek CZ-száma a km-karéhoz a legközelebb van; egyenlőségnél a nagyobb kiválasztó M1-átlagú, és ha valamelyikre nincs kiválasztó M1-átlag, a kisebb r. A CZ-számot a hangolási ISA-n mérem (első kiválasztó példány, seed 1000; `tm_noisy2.get_isa`). A rámpa r ≤ 6-ra a `hangolas\sel_penbin.json` per_lambda bejegyzése, különben a `tm_noisy2.ramp_d` szabálya (`hangolas\noisy2\ramps_extra.json`).
- **Címkék:**
  - ha a legközelebbi r CZ-száma is 10%-on kívül esik, az fut, de az S2, S3 és a 10. pont olvasata „CZ-ben nem illesztett” címkét kap, leíróként;
  - ha a km/pen időtartam-arány (hangolási ISA) a [0,8; 1,25] sávon kívül esik, az S2, S3 és a 10. pont „időben nem illesztett” címkét kap (a T(4,4) 34,2 / 31,9 µs = 1,07);
  - a T(2,5) km-karjának CZ-száma eltérhet a T(4,4) 840-étől; közlöm.
- **Miért illesztés:** a T(4,4) hangolt karjai kb. azonos CZ-sek, és a 0 felhasználós végpont legtisztább mérése is CZ-ben illesztett (tm3b). Az illesztés kizárja azt az M1-ben nem szereplő, hosszfüggő veszteséget, amely egy rövidebb büntetőtagos kar mellett hamis negatív Z-t adna.
- **A T(2,5) hangolása** a terv2 protokollját változatlanul követi (`hangolas\tm4_t25.py --noisy`: a `tm_noisy2` függvényei, monkeypatch-csel átirányított kimenettel), 10 kiválasztó és 30 tesztpéldánnyal (seed 1000–1039, `hangolas\instances.json`). A tesztsorok és a terv2-sáv leírók.
- **Közös:** 12 qubites gyűrű (51–52–53–54–55–59–75–74–73–72–71–58), `V3.transpile_pinned_all` (10 mag, a legkevesebb CZ), ALAP-ütemezés 16 dt-s várakozásokkal, twirl, mérés-twirl és DD ki (mint a tm3). Dekóder: T(n,p) felhasználók clbit 0…n−1, k. pár (n+2k, n+2k+1), „11” tiltott.

## 6. Példányok és jobkiosztás

- **Generátor és szűrő:** a projekté (`tm_core.select_instances_full`, m = 2, mohó nem optimális és p_rand ≤ 0,02).
- **Seedek:** T(2,5) **9000-től**, T(4,4) **10000-től** (az S2 a két minta függetlenségét feltételezi); az első 6·56 = 336, illetve 6·30 = 180 megtartott példány.
- **Átfedés:** a csomag minden korábbi gépi és csomagolt példánylistát (`csomag_tm1`, `tm2`, `tm2b`, `tm3`, `tm3b`, a `kodolas_8q` összes manifestje és példánylistája), a közös `instances.json`-t és a `hangolas\instances.json`-t átnézi; azonos **(modell, seed)** esetén leáll.
- **Kiosztás:** modellenként seed szerint növekvő sorrend, a k. példány (0-tól) a `jobs[k mod 6]` jobba.

## 7. Job-felépítés, lövésszám, gépidő

- **Pubok jobonként:** SPAM csupa 0 és csupa 1 (2 × 512 lövés), horgony (`kodolas_8q\csomag\qpy\c8_r3__i1013.qpy`, bájtazonosan, 512 lövés), majd 86 példány: az i = 0…85 pozíción T(4,4), ha ⌊(i+1)·30/86⌋ > ⌊i·30/86⌋, különben T(2,5). **Karsorrend:** a jobon belüli, modellenkénti sorszám paritása szerint váltakozik (páros: km, pen; páratlan: pen, km). Összesen 3 + 172 = **175 pub**.
- **Lövésszám** (példány-karonként azonos): a legnagyobb 16-tal osztható érték (≤ 8192), amellyel minden job becsült elszámolt ideje **≤ 28,5 s**. Képlet (tm3): max(1,047·m + 3,95; 1,29·m), m = Σ lövés·(időtartam + 250 µs), a megépített ISA-k időtartamaival.
- **`--max-exec` jobonként 33 s; Σ = 198 s ≤ 200 s,** így a QPU-felhasználás akkor sem lépi át a 200 s-ot, ha minden job a határig fut (a tm3-ban a tényleges/becsült arány 26 / 29,5 = 0,88 volt). Egy, a határ miatt megszakadt job hiányzó job.
- Az `uj` fiókon a tm4 előtt kb. 378 s maradt; az első job előtt keretlekérdezés.

## 8. Jóslat

- M1 a 15. futás kalibrációjával (mint a tm3, a Z összevethetősége miatt): `csomag_tm2b\runs\fetch_A_dc71k5anj2vs73dnkd00\job_meta.json` `calibration_at_job_time`, SPAM a `counts_tm2b.json`-ból; a megépített ISA-kon, a ténylegesen futó példányokon. A job-idei kalibrációval újraszámolt M1-es Z nem készül.

## 9. Kapu (a ténylegesen futó példányokon, befagyasztás előtt)

- **Szórásmodell** modellenként és jobonként (a 3. pont nyers SE-jéhez illesztve): Var(Z_i) = Var_i(Z_i^M1) + átlagos lövésvariancia (binomiális, az M1-jóslat P-ivel és a csomag lövésszámával, mindkét karra, M̄²-tel osztva) + σ²_extra,Z.
- **σ_extra,Z = 0,34** (tm3 T(4,4), a három kalibráció legnagyobbja; érzékenység: 0 és 0,45, leíró).
- **Erő** a job-blokkolt SE-vel, nemcentrális t-vel, kétoldali α = 5%.
- **GO, ha mind teljesül:**
  1. a Z_T25 próbájának ereje **≥ 80% Z = −0,20-nál** (a tm3-hatás) **és ≥ 50% Z = −0,10-nél** (a hatás fele);
  2. a heti Claude-használat a kapunál < 37% (a 38%-os megállás előtt a beküldésre, lekérésre és kiértékelésre is maradjon);
  3. a review blokkoló hibái egy javítási körben megszűnnek.
- Leíró: S1 ereje −0,20-nál; S2 ereje 0,10 és 0,20 eltérésnél; S3 ereje 0,10-nél.
- NO-GO esetén nincs befagyasztás és nincs beküldés; a csomag áramkörei és jóslata leíróként maradnak.

## 10. Olvasat (előre rögzítve; ítélet csak a 3. pontra)

**Ha S1 szignifikánsan < 0** (a T(4,4)-hatás ma ismétlődött), három nevesített hipotézis a mai Z_T44-höz kötve: **K** (T(4,4)-hez kötött): Z_T25 = 0, az elsődleges próba; **F** (fokozatos, a felhasználószámban lineáris): Q = 0, S3; **J** (jelenlét): D = 0, S2. **A címke az el nem utasított hipotézisek halmaza:**

| elutasítva | címke |
|---|---|
| K (Z_T25 < 0) és F (Q < 0), J nem | **jelenlét-jellegű**: 2 felhasználóval a 4 felhasználóséhoz mérhető |
| J (D < 0) és F (Q > 0), K nem | **a T(4,4)-hez (több felhasználóhoz) kötött** |
| K (Z_T25 < 0) és J (D < 0), F nem | **közbülső (fokozatos)** |
| mindhárom | egyik nevesített hipotézis sem illik |
| más | **eldöntetlen**, a fennmaradó hipotézisek felsorolásával |

- Ha D szignifikánsan > 0 (2 felhasználóval nagyobb a többletveszteség, mint 4-gyel): „a felhasználószám-magyarázat ellen szól”.
- **Ha S1 nem szignifikáns:** „a T(4,4)-többletveszteség ma nem ismétlődött”; a nevesített olvasat nem alkalmazható, csak a 3. pont ítélete és a leíró számok.
- Mindegyik olvasat „az összetétel mentén” értendő (1. pont), és a 5. pont címkéit („CZ-ben / időben nem illesztett”, „skálaérzékeny”) viszi.

## 11. Csomag, ellenőrzések, beküldés

- **Kód** (`pkg_tm4.py`, `eval_tm4.py`, `run_ibm_tm4.py`) a tm3 mintájára. A T(2,5) bejegyzései (példányok, rámpák, elrendezés) a `hangolas\` fájljaiból, a T(4,4)-éi a közös fájlokból jönnek (unió, a közös fájlok írása nélkül). **Regressziós ellenőrzés:** a tm3 7000-es T(4,4)-példánya a tm4 útján ugyanazt a CZ-számot (840, 854) és ideális P(opt)-ot adja, mint a tm3 csomagban.
- **Befagyasztás:** `predictions_tm4.json` (+ `.sha256`), benne a kapu, minden csomagfájl és a `model_files` hashe (a közös fájlok és a `hangolas\` fájljai, az `ellenoriz_model_files.py` által feloldható úttal); `hashes_tm4.sha256` (benne a `logs\z_szoras_kalibracio.*` és a `logs\tervezesi_ero.py`). Tagek: `d2d_tm4`, `d2d_tm4_{J}`, a jóslat hashe két tagban.
- **Ellenőrzések:** `--verify`; FakeKingston `--dry-run` minden jobra; `eval_tm4.py --selftest` (a 0/1/5/6 teljes job ágain, szintetikus adattal); `sha256sum -c`; valódi `--dry-run --real-backend --account uj`; `python ellenoriz_model_files.py` → rendben (befagyasztás előtt és a végén).
- **Független review** (más modell, a terv és a csomag alapján); javítás és újrafagyasztás gépi adat előtt.
- **Beküldés:** keretlekérdezés `--usage --account uj`; tag-ellenőrzés (0 korábbi `d2d_tm4` job); jobonként pontosan egy beküldés `--account uj --max-exec 33`; a futtató helyi zárfájlja és szerveroldali duplikációvédelme; összesített QPU-őr (a beküldött jobok `max-exec`-je + az új ≤ 200 s).
- **Kiértékelés** a befagyasztott `eval_tm4.py`-jal, változtatás nélkül.

## 12. Keretek és közös fájlok

- A hash-ben rögzített közös fájlok (`tm_core.py`, `tm_noisy*.py`, `noisy2\layouts.json`, `sel_*.json`, `instances.json`, `kodolas_8q\*`) nem módosulnak; a T(2,5) minden fájlja a `csomag_tm4\hangolas\` mappában van. Hashük a munka előtt: `logs\kozos_fajlok_elotte.sha256`.
- CPU: legfeljebb 7 egyszálas folyamat (BLAS = 1), legalább 3 GB szabad RAM.
- Hitelesítő adatot a session nem olvas és nem ír; a `QiskitRuntimeService` csak `name='uj'`-vel, csak keretlekérdezéshez, beküldéshez és lekéréshez.

## 13. A Fable-tervkritika és a döntéseim

1. **Olvasati tábla** (blokkoló): a vázlat táblája erő nélkül fogadott volna el nullhipotézist. Átvéve a K/F/J szabály (10. pont) és a felbontási korlát (1. pont).
2. **Karsorrend** (blokkoló): a k-paritás a k mod 6 kiosztás mellett jobon belül állandó lett volna. Javítva: jobon belüli, modellenkénti sorszám (7. pont).
3. **Időrend** (blokkoló): a hangolás a vázlat után, de a hash előtt indult. A pontos időrend és amit láttam: a fejlécben; a vázlat másolata hash-elve.
4. **Reziduális SE** (erős javaslat): e_i = (P_km,i − R̂_km·M_km,i)/M̄_km − (P_pen,i − R̂_pen·M_pen,i)/M̄_pen. **Nem lett elsődleges.** A tm3/tm3b adatain nem ad következetes nyereséget (SD 0,847 → 0,782, de 0,601 → 0,660 és 0,526 → 0,554), és a nullszimuláció egyik beállításában enyhén liberális (6,7%, 2000 menet). Az elsődleges a tm3 nyers SE-je marad (konzervatív, összevethető); a reziduális SE-vel számolt Z_T25-, S1-, S2- és S3-próba előre rögzített érzékenységi számítás, „érzékenység” címkével.
5. **Skálafüggetlen kísérő** (S2′): átvéve, leíróként (4. pont).
6. **CZ-illesztés réseinek lezárása:** átvéve (5. pont).
7. **Többszörös próbák indoklása:** átvéve (4. pont).
8. **Kisebbek:** a nevesített értékek a mai Z_T44 arányában (φ = 0, ½, 1, leíróként 0,63); a „D > 0” sor; seedek 9000 / 10000 és (modell, seed) kulcs; a kalibrációs szkript a `logs\`-ba és a hashlistába; a job-idei kalibrációs Z nem készül. Mind átvéve.
