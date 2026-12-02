# A teljes modell és a csak párokból álló modell 12 qubiten (tm3): 16. kingstoni futás, 4 job (2026-12-01 05:13)

A „teljes modell” itt a cikk célfüggvénye és kényszerei, a projekt saját példánygenerátorával (az eltérések: `teljes_modell.md` 8. rész). Terv: `csomag_tm3\terv_tm3.md` és `terv_tm3_kieg.md`; csomag: `csomag_tm3\`.

## A futás

- **Jobok** (ibm_kingston, `uj` fiók, egymás után, 05:12:43–05:13:23 között beküldve, sorban állás nélkül):

  | job | azonosító | pub | lövés | elszámolt idő |
  |---|---|---|---|---|
  | A | `dc74igeq4uuc73acifg0` | 173 | 83 136 | 26 s |
  | B | `dc74ijqnj2vs73dnpd0g` | 173 | 83 136 | 26 s |
  | C | `dc74imuq4uuc73acift0` | 173 | 83 136 | 26 s |
  | D | `dc74iqdhdvas73bte0k0` | 173 | 83 136 | 26 s |

  - Runtime-twirl, mérés-twirl és DD kikapcsolva; a ténylegesen beállított opciók naplózva (`csomag_tm3\runs\submit_*`). `max_execution_time` 60 s jobonként.
  - Mind a négy job teljes: hiánytalan pubok és lövésszámok, helyes tagek és backend.
- **Kérdés:** 12 qubiten a 14. futás fordulata (a teljes modellen a hangolt büntetőtagos QAOA megverte a KM-et, Δ = −0,43 pont) a modell miatt van, vagy a méret és a mélység miatt? Kontraszt ugyanazon a napon, ugyanazon a 12 qubites gyűrűn (51–52–53–54–55–59–75–74–73–72–71–58): teljes T(4,4) (4 felhasználó + 4 pár) kontra csak párokból álló L(6) (6 pár).
- **Karok** (példányonként váltakozó sorrend, karonként 480 lövés):

  | csoport | kar | CZ | időtartam |
  |---|---|---|---|
  | teljes, T(4,4) | KM, c r4 | 840 | 34,2 µs |
  | | büntetőtagos, d 0,25γmax r4 | 854 | 31,9 µs |
  | | sekély KM, c r2 (másodlagos) | 393 | 16,2 µs |
  | csak párok, L(6) | KM, c r5 | 824 | 31,1 µs |
  | | büntetőtagos, d 0,75γmax r6 | 612 | 16,0 µs |

  - A karokat a zajos (M1) hangolás választotta (terv2 protokoll; L(6)-ra ma éjjel futott, `noisy2_L6.json`). A KM-kar az L(6)-on drágább (824 vs 612 CZ), a T(4,4)-en kb. azonos költségű.
  - Horgony (1013 c8, 282 CZ) jobonként 512 lövéssel, SPAM 2 × 512.
- **Példányok:** csoportonként 136 (34 jobonként), friss seedek 7000-től, egyik sem futott korábban gépen; T és L között átfedés nincs.
- **QPU-idő:** 4 × 26 = 104 s (a becslés 4 × 29,5 = 118 s). A tm3 előtt az `uj` fiókon 560 s volt.
- **Előregisztráció:**
  - terv `3df0a8b3…` (03:31; a friss példányok, minden friss jóslat és minden áramkör előtt); kiegészítés `6954d9f9…` (03:48; a felhasználó késői kérése nyomán: Fable-kritika, arány-kontrasztok mint másodlagos próbák, m = 3 elvetése ma éjjelre, tm3b);
  - jóslat `predictions_tm3.json`, `c949f2dd…`; hashlista `hashes_tm3.sha256` (1382 fájl), `1c67aa6a…`;
  - tagek: `d2d_tm3`, `d2d_tm3_A`…`_D`, `psha_a_c949f2dde36585ac13f5cd1138fe2fbf`, `psha_b_1b00694eaeb14b2f3d5e8d96a1505a08`;
  - a hash-elt fájlok a beküldés előtt és a kiértékelés előtt is egyeztek.
- **Kapu** (a ténylegesen futó példányokon, a gépi többletszórással kalibrált modellel): GO, erő ≈ 100% (M1) és ≈ 100% (mindkét alacsony forgatókönyv). Az M1 I ≈ −0,90 pontot jósolt, ezért az elsődleges próba szinte biztosan negatív lett; a kiegészítés szerint ezért az arány-kontrasztok állnak elöl.

## Arány-kontrasztok (előre rögzített másodlagos próbák, job-blokkolt, kétoldali, α = 5%)

Példányonként Z_i = P_KM,i / M̄_KM − P_pen,i / M̄_pen, ahol M̄ a kar befagyasztott M1-jóslatának átlaga. A napi gépi tényezőt kiejti; az M1 Z = 0-t jósol.

| próba | becslés | 95% CI | p | címke |
|---|---|---|---|---|
| **Z_T** (teljes modell) | **−0,197** | [−0,341; −0,053] | 0,0076 | szignifikánsan < 0 |
| **Z_L** (csak párok) | +0,066 | [−0,036; +0,168] | 0,20 | nem kimutatható |
| **Z_L − Z_T** | **+0,264** | [+0,088; +0,439] | 0,0034 | szignifikánsan > 0 |
| W_T (sekély c2 kontra mély c4 KM, T) | +0,038 | [−0,071; +0,146] | 0,50 | nem kimutatható |

**Előre rögzített olvasat** (`terv_tm3_kieg.md` 3. pont):
- „Z_T < 0 szignifikáns, Z_L nem kimutatható: a többletveszteség a teljes modell áramköréhez kötött (felhasználók vagy szerkezet).”
- Z_L − Z_T szignifikáns: a KM többletvesztesége a két modellen eltér.
- W_T nem kimutatható: a KM többletveszteségének hosszfüggése nem mutatható ki.

**Gépi/M1 arányok karonként** (R = gépi átlag / M1-átlag, job-rétegzett bootstrap 95%):

| | KM | büntetőtagos | ρ = R_KM / R_pen |
|---|---|---|---|
| T(4,4) | 0,897 [0,773; 1,021] | 1,094 [0,942; 1,255] | 0,820 [0,715; 0,948] |
| L(6) | 1,009 [0,896; 1,126] | 0,942 [0,854; 1,029] | 1,070 [0,972; 1,184] |

- ρ_L / ρ_T = 1,31 [1,09; 1,55].
- T(4,4) sekély KM: R = 0,935 [0,826; 1,049]; R_sekély / R_KM = 1,04 [0,93; 1,17].

**M1-relatív eltérés** (E_m = mért Δ_m − jósolt Δ_m, leíró; a kiegészítés szerint egy közös gépi tényező szennyezheti):
- E_T = −0,27 pont [−0,47; −0,07], p = 0,009;
- E_L = +0,15 pont [−0,04; +0,34], p = 0,12;
- E_L − E_T = +0,42 pont [+0,14; +0,69], p = 0,003.

## Döntés (elsődleges; job-blokkolt Welch-próba, kétoldali, α = 5%)

- Δ_i = P_KM,i − P_pen,i (nyers P(opt)); I = Δ̄_L − Δ̄_T, a 4 teljes job átlagaként.
- **I = −0,48 pont, SE 0,14, 95% CI [−0,76; −0,20], t = −3,42, df = 256, p = 0,0007.**
- **Ítélet: „a KM–büntetőtagos különbség a teljes modellen kedvezőbb a KM-nek, mint a csak párokból álló modellen”.**
- Az M1 ugyanezekre a jobokra I = −0,90 pontot jósolt (SE 0,15); a mért I ennél 0,42 ponttal kevésbé negatív (z = +3,0).
- Jobonként: A −0,19, B −0,93, C −0,66, D −0,15 pont; heterogenitás Cochran Q = 5,3, df = 3, p = 0,15.

**Másodlagos (előre rögzített):**
- Δ_T = −0,40 pont [−0,60; −0,20], p = 0,0001 (az M1 jóslata −0,13);
- Δ_L = −0,88 pont [−1,07; −0,69], p < 10⁻¹⁴ (az M1 jóslata −1,03).

## Leíró eredmények (a döntésen kívül)

- **Nyers P(opt), gép / M1:**

  | kar | gép | M1 | érvényes arány | korreláció a jóslattal |
  |---|---|---|---|---|
  | T KM c r4 | 1,161% | 1,294% | 61,5% | 0,74 |
  | T büntetőtagos | 1,561% | 1,427% | 59,1% | 0,74 |
  | T sekély KM c r2 | 0,964% | 1,031% | 76,4% | 0,71 |
  | L KM c r5 | 1,396% | 1,383% | 53,9% | 0,56 |
  | L büntetőtagos | 2,275% | 2,414% | 55,0% | 0,76 |

- **Sekély KM, T(4,4):**
  - Δ_T2 (sekély KM − büntetőtagos) = −0,60 pont [−0,81; −0,39];
  - Δ_len (sekély − mély KM) = −0,20 pont [−0,33; −0,07].
  - A befagyasztott nevesített jóslatok: „hossz” −0,02 (a CI-n kívül), „család” −0,18 (a CI-n belül). Az előre rögzített címke: „csak a(z) csalad jóslat illeszkedik”.
  - De az M1 saját jóslata (−0,26) is a CI-n belül van; egy szintetikus próba (M1-szerinti adat, a beküldés előtt) is ugyanezt a címkét adta. Ez a címke tehát csak a „hossz” forgatókönyvet zárja ki, a „pontos M1”-et nem; ezt a W_T (nincs hosszfüggés) erősíti.
- **Horgony** (c8, 282 CZ): gépi P(opt) 10,7 / 10,4 / 13,7 / 12,3% (A–D), M1 9,98%.
- **SPAM:** átlagos bitflip 0,9–1,2% (|0…0⟩), 1,6–1,9% (|1…1⟩); a legrosszabb a 72-es qubit (3–4%).
- **A 14. futással** (leíró, összevonás nélkül; más nap, más példányok): ott T(4,4)-en Δ = −0,43 pont, R_KM 0,68, R_pen 0,93, Z̄ = −0,25. Ma Δ_T = −0,40, R_KM 0,90, R_pen 1,09, Z_T = −0,20. Az irány és a nagyságrend ismétlődött; a gép ma mindkét karon közelebb volt az M1-hez.

## Mit jelent

- **12 qubiten, azonos napon a büntetőtagos mindkét modellen jobb a nyers P(opt)-ban:** T(4,4)-en 0,40, L(6)-on 0,88 ponttal. A 14. futás T(4,4)-fordulata ismétlődött.
- **A nyers különbség nagyobbik része az áramkörök költségéből jön,** és ezt az M1 jósolja. L(6)-on a büntetőtagos kar sokkal rövidebb (612 vs 824 CZ). Az elsődleges I < 0 ítélet ezért önmagában keveset mond a modellről.
- **A napi tényezőt kiejtő arány-kontraszt a lényeg.** A KM a teljes modellen az M1-jóslatának kb. 18%-kal kisebb hányadát tartja meg a gépen, mint a büntetőtagos (ρ_T = 0,82). A csak párokból álló modellen ez nem látszik (ρ_L = 1,07), és a kettő különbsége szignifikáns.
  - Az előre rögzített olvasat: a KM M1-en felüli gépi többletvesztesége **a teljes modell áramköréhez kötött** (a felhasználókhoz vagy a teljes modell szerkezetéhez), és nem pusztán a mérethez (mindkettő 12 qubit) vagy a CZ-számhoz (a T-karok és az L KM-karja 824–854 CZ).
- **Hosszfüggés nem mutatható ki:** a T(4,4)-en a 393 CZ-s sekély KM ugyanakkora hányadát tartja meg az M1-jóslatnak, mint a 840 CZ-s (1,04 [0,93; 1,17]). A többletveszteség tehát inkább a teljes modell KM-áramkörének egészéhez tartozik, mint a hosszához; ezt a felbontás csak korlátozottan dönti el.
- Nincs kimutatható különbség a KM és a büntetőtagos M1-relatív vesztesége között L(6)-on (Z_L); ez nem ekvivalencia.

## tm3b (feltételes, költségben illesztett L(6)-kontroll; 17. kingstoni futás, 3 job, 06:18)

**Miért.** A Fable-kritika fő kifogása: a Z_L-ben a KM-kar drágább (824 vs 612 CZ), így egy, az M1-ben nem szereplő, hosszal növő hiba a KM-et sújtaná. A tm3b ezért L(6)-on CZ-ben illesztett karokat vet össze. Terv: `csomag_tm3b\terv_tm3b.md` (`08fb1d74…`, 03:50, minden tm3-gépi adat előtt) és `terv_tm3b_kieg.md` (`1fcee961…`). A tm3b a tm3 eredményétől függetlenül, a tervben rögzített feltételekkel futott: kapu GO, Claude-használat a kapunál 31% (< 36%), a review blokkoló hibái javítva.

- **Jobok** (ibm_kingston, `uj`, 06:18:12–06:18:38 között beküldve): A `dc75h6ls2omc738j12s0`, B `dc75h9uq4uuc73ack5hg`, C `dc75hd2nj2vs73dnr4og`. Jobonként 174 pub, 83 616 lövés, 26 s elszámolt idő; mind a három teljes.
- **Karok** (L(6), karonként 480 lövés, jobonként 57 friss példány, seed 8000-től, a tm3-mal átfedés nélkül):
  - KM c r5: 824 CZ, 31,1 µs;
  - büntetőtagos d 0,75γmax r8: 816 CZ, 20,1 µs (CZ-ben illesztve);
  - sekély KM c r3: 500 CZ, 19,7 µs (időben illesztve a d r8-hoz).
- **Kapu:** GO, erő 100% Z = −0,25-nél, 75% Z = −0,125-nél.

**Elsődleges (Z_b = P_c5/M̄ − P_d8/M̄, job-blokkolt, kétoldali):**
- **Z̄_b = −0,062, SE 0,040, 95% CI [−0,142; +0,017], t = −1,55, df = 160, p = 0,12.**
- **Ítélet: „nincs kimutatható különbség”** (nem ekvivalencia).
- Jobonként: A −0,105, B −0,015, C −0,067; Cochran Q = 0,97, p = 0,62.

**Másodlagos:**
- V_b (sekély c3 kontra d8, időben illesztett) = −0,093 [−0,184; −0,002], p = 0,045 (szignifikánsan < 0);
- W_b (c3 kontra c5) = −0,031 [−0,114; +0,053], p = 0,47 (nem kimutatható).

**Előre rögzített együttes olvasat** (`terv_tm3b_kieg.md` 3. pont): Z_b nem kimutatható, ezért „azonos CZ-nél nem mutatható ki KM-többletveszteség”. A „családhatás” olvasat csak akkor lenne használható, ha a Z_b és a V_b is szignifikánsan negatív; ez nem teljesült. A V_b határeseti (p = 0,045), két másodlagos próba egyike, többszörös-összehasonlítási korrekció nélkül.

**Leíró:**
- **Gépi/M1 arány** (job-rétegzett bootstrap 95%): KM c5 0,912 [0,817; 1,008]; büntetőtagos d8 0,974 [0,889; 1,057]; sekély KM c3 0,881 [0,787; 0,980]; ρ = R_KM/R_pen = 0,936 [0,860; 1,021].
- **Nyers P(opt):** c5 1,288% (M1 1,412%), d8 2,560% (M1 2,628%), c3 1,231% (M1 1,396%).
  - Δ (c5 − d8) = −1,27 pont [−1,45; −1,10];
  - Δ (c3 − d8) = −1,33 pont [−1,52; −1,14];
  - Δ (c3 − c5) = −0,06 pont [−0,17; +0,06].
- **Horgony:** 8,6 / 13,1 / 11,5% (M1 9,98%). **SPAM:** bitflip 0,9–1,4% (|0…0⟩), 1,6–1,8% (|1…1⟩).

**Mit tesz hozzá a tm3-hoz:**
- L(6)-on két független mintán, két különböző büntetőtagos karral sem mutatható ki a KM M1-en felüli többletvesztesége: tm3 Z_L = +0,07 (c5 vs d6), tm3b Z_b = −0,06 (c5 vs d8, CZ-ben illesztve).
- **Utólagos (nem előre rögzített) összevetés:** Z_b − Z_T ≈ +0,135, SE ≈ 0,083, p ≈ 0,10, tehát nem kimutatható. A tm3b önmagában nem mutatja, hogy az L(6)-többletveszteség kisebb, mint a T(4,4)-é; ezt csak a tm3 futáson belüli Z_L − Z_T próbája hordozza (p = 0,003).
- Egy kisebb L(6)-többletveszteség nincs kizárva: a Z_b CI-a −0,14-ig ér, és a V_b határesetileg negatív.

## Eltérések a tervtől

1. **Újrabefagyasztás a beküldés előtt.** Az első befagyasztás (`187cb532…`, 05:06) után egy szintetikus próba (3 teljes job + 1, a lekérés hibaágának pontos formátumában) megmutatta: a kiértékelő az ítéletet helyesen kiszámolta, de a kiíró egy szöveges mezőn (`Delta_len_olvasat`) elhasalt, mielőtt az `--out` fájlt mentette volna.
   - Javítás: a kiíró a szöveges mezőt kiírja, és az eredményt a kiírás előtt menti. A döntési szabály és a számítás nem változott.
   - Ez a módosítás a független kódellenőrzés után történt, és újabb review nem nézte; a szintetikus próba (0, 1, 3 és 4 teljes job) mind a négy ágon lefutott és mentett.
   - Az `eval_tm3.py` hash-e a jóslatban rögzített, ezért újra befagyasztottam (`c949f2dd…`, 05:10 körül); a jóslatok számértékei azonosak. A régi fájlok: `csomag_tm3\logs\predictions_tm3_SUPERSEDED_187cb532.*`. Gépi adat ekkor nem létezett; a jobok tagjei az új hash-t viszik.
2. **A felhasználó késői kérése** (Fable-kritika, m növelése) a terv hash-e után érkezett; a kiegészítés (`6954d9f9…`) rögzíti, minden gépi adat előtt. **m = 3 ma éjjelre elvetve:** a kód m = 2-re kötött; T(4,4) m = 3-mal 16 qubit lenne; a pároknak nem maradna érvénytelen kódszava, így a KM és a büntetőtagos L-en egybeesne; a költségfüggvény magasabb fokú lenne.
3. **A terv egy pontatlansága:** a `terv3_B86.json` 03:12:30-tól létezett, a terv szerint még nem; nem olvastam és nem használtam (kiegészítés 6. pont).
4. **A tm3b kódja** a tm3 befagyasztása előtt készült, a kiegészítés 8. pontjával ellentétben; a tm3b jóslata csak a tm3 befagyasztása után indult (`csomag_tm3b\terv_tm3b_kieg.md` 1. pont).
5. **A tm3b kiértékelője** (`eval_tm3b.py`) a tm3-hiba nyomán, a tm3b befagyasztása előtt ugyanazt a javítást kapta (mentés a kiírás előtt). A tm3b befagyasztása után ugyanaz a szintetikus teljesség-próba (3 / 2 + 1 hibás / 1 / 0 teljes job) hibátlanul futott.
6. **A tm3b futtatása** a tm3 eredményeinek ismeretében történt, de a döntés a `terv_tm3b.md` 7. pontjának mechanikus feltételein állt (kapu, használat < 36%, review), nem a tm3 eredményén.

## Korlátok

- **T → L nem tiszta tényező:** a felhasználók hiánya mellett a párok száma (4 vs 6), az elrendezés (családonként külön hangolt) és a karok mélysége is eltér. A „teljes modell áramköréhez kötött” olvasat ezért nem választja szét a felhasználókat a szerkezettől.
- **Z_L kart és időt nem illeszt:** c5 (824 CZ, 31 µs) kontra d6 (612 CZ, 16 µs). Egy, az M1-ben nem szereplő, hosszal növő veszteség a Z_L-t negatívba vinné; a mért Z_L nem negatív, így erre nincs jel. Ezt a tm3b CZ-ben illesztett karokkal közvetlenül méri.
- **A σ_extra,L** (a kapu szórásmodelljében) feltevés volt; a próbák a mért szórást használják, erre nem érzékenyek.
- Egy gép, egy nap, egy qubitgyűrű; a jobok közti heterogenitás nem szignifikáns, de az I_j 0,15 és 0,93 pont között szór.
- A nyers P(opt) kicsi (1–2,3%); a próbák példányonkénti és lövészajra épülnek, a 4 job blokkként.

## Hash-ek és erőforrás

- `terv_tm3.md` `3df0a8b3343a2f25488fdf24ee1470910fe2a3c75d663ae8b93e9da7fcb0fa27`; `tm3_config.json` `f0897865814741950f2fd9c39d755c7d889d80b0291e482f259457e91310882d`; `terv_tm3_kieg.md` `6954d9f937c60ba04d0acb2f1a84e7f02f86e46948070c2b6923efc1bfff0e29`.
- `predictions_tm3.json` `c949f2dde36585ac13f5cd1138fe2fbf1b00694eaeb14b2f3d5e8d96a1505a08`; `hashes_tm3.sha256` `1c67aa6a7e4c615815b25c1b029f5d4e86d583e599016c847ca350374371cb91`; `eval_tm3.py` `9ea3971e…`; `gate_tm3.json` `b6cfe6b4…`; `circuits_manifest_tm3.json` `5e1bec91…`; `instances.json` `57443c1f…`.
- `eredmeny_tm3.json` `88593f433457e8a7dad2d483a905425152474ce7d5b8145a60e917f1ef9bc530`.
- **Közös fájlok bővítése** (csak hozzáadás):
  - `tm_noisy2.py`: MODELS += L6, `70b16a71…` → `eb61f1db…`;
  - `noisy2\layouts.json`: += L6|c, L6|d, `8aa75dbb…` → `c0ade9dd…`; eredeti mentve: `csomag_tm3\logs\noisy2_layouts_pre_tm3.json`;
  - új: `noisy2\ramps_extra.json`, `noisy2_L6.json`.
  - **Következmény:** a `csomag_tm1\predictions_tm1.json` mindkét fájl régi hash-ét rögzíti, ezért a tm1 csomag hash-ellenőrzése most eltérést jelezne. A tm1 adatai és eredménye ettől nem változnak; a csomaghoz nem nyúltam. A visszaállítás egyszerű: az L6 kivétele a MODELS listából, és a mentett layouts.json visszamásolása. A tm2b más fájlt (`noisy\layouts.json`) rögzít, azt nem érinti. [Rendezve 2026-12-01, a futás után: a tm1-kori változatok bájtra azonosan a `tm1_modellfajlok_pillanatkep\` mappában vannak, az élő fájlok maradtak; ellenőrzés: `python ellenoriz_model_files.py`.]
- **tm3b:** `terv_tm3b.md` `08fb1d74836d3389f8b4d6aa0da36a3a2fc70beda5147d9f3d2c77cda4c2ffef`; `tm3b_config.json` `dc69a8ba50f1732d994d9820c158fc45e544f7110d84fbb4a8feac97e14a7e51`; `terv_tm3b_kieg.md` `1fcee96148f79ede13bd0c3bf051c5b004e1233387338d5dc8176f902f324527`; `predictions_tm3b.json` `58d735655d58ac58ef3159d377ab58315f4800ecca7a823bdded57ebedfd8e2a`; `hashes_tm3b.sha256` (1045 fájl) `5caa8780…`; `eval_tm3b.py` `75690256…`; `gate_tm3b.json` `7f464fae…`; `eredmeny_tm3b.json` `11cd7de871e29e0e1dadabf80032785e121c288b39b19de8a7b66194535dfd50`. Tagek: `d2d_tm3b`, `d2d_tm3b_A`…`_C`, `psha_a_58d735655d58ac58ef3159d377ab5831`, `psha_b_5f4800ecca7a823bdded57ebedfd8e2a`.
- **QPU:**
  - tm3 4 × 26 = 104 s; tm3b 3 × 26 = 78 s; **összesen 182 s** (a keret 300 s volt, jobonként ≤ 30 s becsült).
  - Az `uj` fiókon a ciklus elején 560 s maradt, most kb. 378 s.
- **Claude-használat** (heti, minden modell): 29% az indulásnál, **31%** a végén (keret 39%).
- **CPU:** legfeljebb 7 egyszálas folyamat (BLAS-szálak = 1); a szabad RAM 05:06-kor, a tm3-jóslat után 16 GB volt.

## A beszámolóba

**Ítélet (tm3, elsődleges):** „a KM–büntetőtagos különbség a teljes modellen kedvezőbb a KM-nek, mint a csak párokból álló modellen”. I = −0,48 pont, 95% CI [−0,76; −0,20], p = 0,0007, 4 teljes job. **QPU: 182 s** (tm3 104 s + tm3b 78 s).

A 14. futás fordulatát 12 qubiten, egy napon belül vizsgáltuk: a teljes T(4,4) modellt (4 felhasználó + 4 pár) vetettük össze a csak párokból álló L(6)-tal. Mindkét modellen a zajos szimuláció (M1) szerint hangolt karokat futtattuk, modellenként 136 friss példányon. A büntetőtagos QAOA a nyers P(opt)-ban mindkét modellen jobb volt: T(4,4)-en 0,40, L(6)-on 0,88 ponttal. A T(4,4)-eredmény a 14. futást ismétli (−0,43). A különbség nagyobbik részét az M1 előre jelezte (az L(6) büntetőtagos karja rövidebb), ezért az elsődleges ítélet önmagában keveset mond.

A napi gépi tényezőt kiejtő arány-kontraszt (gépi P(opt) a saját M1-jóslatához mérve) a lényeg. A teljes modellen a KM az M1-jóslatának kb. 18%-kal kisebb hányadát tartja meg, mint a büntetőtagos (ρ_T = 0,82; Z_T = −0,20, p = 0,008). A csak párokból állón ez nem mutatható ki (Z_L = +0,07, p = 0,20), és a kettő különbsége szignifikáns (p = 0,003). Hosszfüggés a T(4,4)-en nem mutatható ki (393 vs 840 CZ).

Egy CZ-ben illesztett L(6)-kontroll (tm3b, 3 job, 171 példány) szintén nem mutatott ki KM-többletveszteséget: Z_b = −0,06 [−0,14; +0,02], p = 0,12. Az időben illesztett másodlagos próba határeseti volt (p = 0,045).

Előre rögzített olvasat: a KM M1-en felüli gépi többletvesztesége a teljes modell áramköréhez kötött (felhasználók vagy szerkezet), nem pusztán a mérethez vagy a CZ-számhoz. Kisebb L(6)-többletveszteség nincs kizárva. A felhasználók és a szerkezet szétválasztása további futást igényel. Kvantumelőnyről nincs szó.
