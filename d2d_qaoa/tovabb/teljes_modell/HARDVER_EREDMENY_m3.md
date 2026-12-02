# m = 3: KM kontra büntetőtagos a teljes modellen, 10 qubiten (19. kingstoni futás, 5 job, 2026-12-02 03:56)

A „teljes modell” itt a cikk célfüggvénye és kényszerei, m = 3 csatornával, a projekt saját példánygenerátorával. A szimulációs előzmény: `m3\m3_eredmeny.md`.
- **Terv:** `m3\terv_m3.md` és `terv_m3_kieg.md`, a gépi rész `m3\csomag_m3\terv_m3_gep.md` és `terv_m3_gep_kieg.md`.
- **Csomag:** `m3\csomag_m3\`.

## A futás

**Jobok** (ibm_kingston, `uj` fiók, 03:56:20 és 03:57:14 között egymás után beküldve, jobonként pontosan egyszer, `--max-exec 30`):

| job | azonosító | pub | lövés | elszámolt idő |
|---|---|---|---|---|
| A | `dc7ohmnm9nnc73d7nqeg` | 159 | 76 416 | 24 s |
| B | `dc7ohrlpv6mc73bsr450` | 159 | 76 416 | 24 s |
| C | `dc7ohudpv6mc73bsr48g` | 159 | 76 416 | 24 s |
| D | `dc7oi15pv6mc73bsr4b0` | 159 | 76 416 | 24 s |
| E | `dc7oi3ph8vic73c7s9cg` | 159 | 76 416 | 24 s |

- Runtime-twirl, mérés-twirl és DD kikapcsolva.
- Mind az öt job teljes: hiánytalan pubok és lövésszámok, helyes tagek és backend; a lekérések problémalistája üres. A szerveren pontosan 5 `d2d_m3` job van.

**Kérdés:** m = 3-on a tiltott kódszó a felhasználókon ül (2 bit, a 11 tiltott), a párok 4 állapota tiltott kódszó nélkül fér 2 bitbe, és a költségréteg harmad- és negyedfokú. Megjelenik-e itt is a KM M1-en felüli gépi többletvesztesége, amelyet a tm3 m = 2-n, a T(4,4)-en mért (Z_T = −0,20)?

**Modell:** m3 T(2,3), 2 felhasználó + 3 pár, 10 bináris qubit a 12 qubites gyűrűn. A két kar közös elrendezést kap (`T2_3|c3+d3`).

| kar | r | CZ (átlag, min–max) | időtartam |
|---|---|---|---|
| KM (c3): felhasználónként `init_uniform3` + 3 szintű keverő, párokon rx(−4β) | 1 | kb. 449 (417–485) | 22,4–28,6 µs |
| büntetőtagos (d3): λ = 0,75 · γmax | 1 | kb. 454 (422–482) | 23,2–28,5 µs |

- A rámpák és a λ az ideális m = 3-as hangolásból jönnek (`m3\sel_*_T2_3.json`), változatlanul.
- Karonként 480 lövés, a sorrend példányonként váltakozik; horgony (`c8_r3__i1013`) és SPAM jobonként 512 lövéssel.

**Példányok:** 390 friss T(2,3) példány (78 jobonként), seed 20000–20482, a projekt szűrőjével. Egyik sem futott korábban, és egyik korábbi listával sincs átfedés.

**QPU-idő:** 5 × 24 s = **120 s** (a becslés 5 × 27,1 s volt). Az `uj` fiókon előtte 192 s, utána **72 s** maradt.

**Előregisztráció:**
- `terv_m3.md` `7a60124b…` (2026-12-01 21:53, minden m = 3-as P(opt) előtt);
- `terv_m3_kieg.md` `8f809fce…` (21:55; a Fable-kritika második jelentése nyomán);
- `terv_m3_gep.md` `b9f4ed35…` (02:11, a futó példányok és jóslataik előtt);
- `terv_m3_gep_kieg.md` `aefd3979…` (kb. 02:40, a review nyomán, a befagyasztás előtt);
- `predictions_m3.json` `abf38a57626c2f21fb59a9c4fadaa822de6ea8797d4bb66843dc15fd42fbb320`;
- `hashes_m3.sha256` `007703c2…` (2359 fájl; a beküldés előtt és a kiértékelés előtt is egyezett);
- tagek: `d2d_m3`, `d2d_m3_A`…`_E`, `psha_a_abf38a57626c2f21fb59a9c4fadaa822`, `psha_b_de6ea8797d4bb66843dc15fd42fbb320`.

**A jelölt kiválasztása** (`terv_m3.md` 7. pont, mechanikus; `m3\gate_m3.json`):
- **K1** (m3 T(2,3), r = 1): GO.
- **K2** (T(3,3)): NO-GO; a büntetőtagos kar M1-átlaga 0,28% < 0,5%.
- **K3/K4** (L(4)-kódolás): a prioritási szabály szerint nem értékelve.

**Kapu a 390 futó példányon** (`csomag_m3\gate_m3.json`): GO.
- M1 nyers P(opt): 1,41% / 0,96% (padló 0,87%).
- Erő: 99,3% Z = −0,20-nál és 59,8% Z = −0,10-nél (σ_extra 0,645).
- QPU: 135,5 s becsült ≤ 150 s; Claude 39%; a tm4 lezárva.
- Független review (Opus): egy blokkoló hibát talált (hiányzó „> 0” olvasati ág), a befagyasztás előtt javítva. A javítás után: „kód: beküldhető (a fagyasztás után a hash-lánc ellenőrzendő)”. Ez a kódra vonatkozott, a jóslat, a kapu és a fagyasztás előtt; a fagyasztás utáni hash-láncot én ellenőriztem (`sha256sum -c` 2359/2359, `--verify`).

**Ellenőrzések a beküldés előtt:**
- selftest OK, `sha256sum -c` 2359/2359;
- valódi targetes dry-run mind az öt jobra (159 pub, 0 nem 16 dt-s késleltetés);
- `--usage`: 192 s, 0 `d2d_m3` job.

**Kiértékelés:** a befagyasztott `eval_m3.py`, változtatás nélkül. Kimenet: `csomag_m3\runs\eval_ABCDE\eredmeny_m3gep.json`.

## Döntés (elsődleges; job-blokkolt Welch-próba, kétoldali, α = 5%)

Z_i = P_KM,i / M̄_KM − P_pen,i / M̄_pen (mért nyers P(opt); M̄ a kar befagyasztott M1-jóslatának átlaga a 390 példányon). Az M1 Z = 0-t jósol.

- **Z̄ = −0,111, SE 0,033, 95% CI [−0,176; −0,045], df = 376, p = 0,0010: szignifikánsan < 0.**
- **Előre rögzített olvasat: „van M1-en felüli KM-többletveszteség az m = 3-as áramkörön”.**
- Jobonként: A −0,060, B −0,107, C −0,140, D −0,076, E −0,170; Cochran Q = 1,53, df = 4, p = 0,82 (homogén).
- **Független újraszámolás** (saját szkript a nyers counts-ból, saját optimum-halmazzal a `m3_core.bin3_index`-szel, a csomag kódja nélkül): Z̄ = −0,1107, SE 0,0334, ugyanezek a jobonkénti értékek. **Karhozzárendelés:** a 390 példányból 388-on a KM-kar érvényes aránya nagyobb, ahogy a KM-nél kell; felcserélt karoknál ez fordítva lenne.

## Másodlagos és leíró eredmények

**Nyers P(opt), gép (M1):**
- KM: **1,14%** (M1 1,41%); érvényes arány 0,870 (M1 0,879), utószűrt 1,31%;
- büntetőtagos: **0,88%** (M1 0,96%); érvényes arány 0,786 (M1 0,754), utószűrt 1,12%;
- a jóslattal való korreláció 0,73 / 0,72.

**Nyers Δ = P_KM − P_pen = +0,26 pont;** az M1 +0,45 pontot jósolt (eltérés −0,19 pont, z = −5,0).
- **A KM a gépen is jobb a nyers P(opt)-ban, de kisebb előnnyel, mint amit a zajmodell jósolt.**

**Gép/M1 arány** (job-rétegzett bootstrap 95%):

| | KM | büntetőtagos | ρ = R_KM / R_pen |
|---|---|---|---|
| m3 T(2,3) | 0,808 [0,753; 0,865] | 0,919 [0,843; 0,997] | 0,880 [0,817; 0,947] |

**A tiltott felhasználói 11 kód aránya a KM-karon:** gép 13,0%, M1 12,1% (gép/M1 = 1,075).
- A KM-áramkör ideálisan sosem hagyja el az érvényes alteret; a szivárgást a zaj okozza, és ezt az M1 nagyjából jól adja.
- A KM gépi többletvesztesége tehát nem a tiltott kódba szivárgásból jön.
- **Utólagos, leíró bontás** (R = érvényes-arány-hányados × utószűrt-hányados, mindkettő gép/M1):
  - KM: R = 0,808 = 0,990 × 0,817; büntetőtagos: R = 0,919 = 1,043 × 0,882.
  - ln ρ = −0,128, ebből −0,052 (kb. 41%) az érvényes arányok különbségéből jön, főleg mert a büntetőtagos kar érvényes aránya a gépen az M1 fölött volt (0,786 vs 0,754). Ennek a résznek a KM-tényezője −0,010, a büntetőtagosé +0,042.
  - −0,076 (kb. 59%) az érvényes altéren belüli P(opt)-ból jön.

**Horgony és SPAM:**
- horgony (c8, 8q): gépi P(opt) jobonként 11,7 / 12,3 / 15,2 / 11,9 / 13,3%, M1 9,4%; a gép ma a rövid referencián az M1 fölött volt;
- SPAM: átlagos bitflip 0,6–1,0% (|0…0⟩), 1,6–2,1% (|1…1⟩).

**Összevetés a korábbi futásokkal** (leíró; más nap, más modell, más áramkör, összevonás nincs):

| futás | modell | Z | ρ = R_KM/R_pen | KM-keverők és költségréteg |
|---|---|---|---|---|
| tm3 (m = 2, 2026-12-01) | T(4,4) | −0,20 | 0,82 | 4 pár-regiszter × 4 réteg = 16 `mix3`, kvadratikus |
| tm4 (m = 2, ma 02:30) | T(4,4) | −0,19 | | mint fent |
| tm4 (m = 2, ma 02:30) | T(2,5): 2 felhasználó + 5 pár | **+0,10** | | 5 pár-regiszter × 3 réteg |
| **m3 (ma)** | **T(2,3), m = 3** | **−0,11** | **0,88** | 2 felhasználói regiszter × 1 réteg = 2 `mix3` + 2 `init_uniform3`, harmad- és negyedfokú |
| tm3 / tm3b (m = 2, csak párok) | L(6) | +0,07 / −0,06 | n.s. | |

## Mit jelent

- **Az M1-en felüli KM-többletveszteség m = 3-on is megjelent:** a KM a zajmodell jóslatának kb. 12%-kal kisebb hányadát tartja meg, mint a büntetőtagos (ρ = 0,88). Az irány ugyanaz, mint a tm3 teljes modelljén (ρ_T = 0,82), a nagyság kisebb.
- **Itt a két kar CZ-ben gyakorlatilag azonos** (kb. 449 vs 454). A KM-specifikus kapuk (2 `init_uniform3` és 2 `mix3`, kb. 8 CZ) elenyészők a negyedfokú költségréteghez képest. A többletveszteség tehát nem a KM-kar nagyobb CZ-számából jön. Ezt az M1 egyébként is modellezi.
- **A mechanizmust ez a futás nem azonosítja.**
  - A két kar nemcsak a KM-blokkokban különbözik, hanem a szögekben, a normálásban és a λ-tagokban is; az áramkörök szerkezete azonos, de a forgatásaik eltérnek.
  - A tiltott kódba szivárgás nem magyarázza: az aránya az M1-hez közeli.
  - **Utólagos, leíró bontás:** az utószűrt P(opt | érvényes) gép/M1 aránya KM-en 0,82, büntetőtagoson 0,88. Az ln ρ = −0,128 kb. 41%-a (−0,052) az érvényes arányokból jön, főleg mert a büntetőtagos kar érvényes aránya a gépen az M1 fölött volt (0,786 vs 0,754). Kb. 59%-a (−0,076) az érvényes altéren belüli P(opt)-ból.
  - **A korábbi futásokkal együtt** (leíró, előre nem rögzített összevetés) a kép vegyes, nem egyszerűen „a teljes modell”:
    - L(6)-on (csak párok, m = 2) nem volt kimutatható többletveszteség;
    - T(4,4)-en (m = 2) kétszer is volt (tm3, tm4);
    - a tm4 ugyanezen az éjjelen a T(2,5)-ön (2 felhasználó, m = 2) ellentétes előjelet mért (+0,10);
    - itt, m3 T(2,3)-on (szintén 2 felhasználó, m = 3) −0,11-et.
  - Az, hogy mitől függ a hatás előjele (a felhasználók és a párok aránya, a keverő helye, a mélység vagy a költségréteg rendje), ezekből a futásokból nem dönthető el.
- **A nyers P(opt)-ban a KM a gépen is nyert** (+0,26 pont, 1,14% vs 0,88%). m = 3-on, ezen az egyetlen mélységen (r = 1) az ideális KM-előny egy része (ideálisan 3,50% vs 2,07% ugyanezen a 390 példányon) a gépen is megmarad, kisebb mértékben, mint az M1 jósolta.
- **Kvantumelőnyről nincs szó;** ezen a méreten a kimerítő keresés minden példányt megold.

## Eltérések a tervtől

1. **A Fable-tervkritika második jelentése** a `terv_m3.md` hash-e után érkezett. Pontjai a `terv_m3_kieg.md`-be kerültek (E3, λ-érzékenység, közös elrendezés, a null-olvasat szűkítése, a szivárgás mint másodlagos). Ekkor csak a KM-kar néhány kiválasztó P(opt)-ját láttam, arányt vagy büntetőtagos értéket nem.
2. **A `m3_analyze.py`-ba** 22:29-kor, az első ideális eredmények kiírása után bekerült az elsődleges, kombinatorikusan normált E1 együttes ítéletének sora. Ez a terv 5. pontjának szabálya, mechanikusan alkalmazva; a hash a `m3\logs\m3_analyze_modositas.sha256`-ban van.
3. **A `gate_m3.json`** a K3/K4-re „nincs 900 CZ alatti mélység” szöveget ír. A valódi ok: a prioritási szabály miatt nem futott hozzájuk M1-sor.
4. **A terv számai** (CZ, időtartam, becsült számlázás) elavultak; a valós értékeket a `terv_m3_gep_kieg.md` rögzíti. A `--max-exec` 30 s; a tényleges számlázás 24 s volt jobonként.
5. **Az „1 teljes job” szabály:** a kód szigorúbb szabálya érvényes (≥ 2 teljes job: ítélet; 1: leíró). Nem került elő, mert mind az öt job teljes.
6. **A gép 23:07 és 00:53 között elaludt** (Kernel-Power 42). Az M1 kiválasztó sorai emiatt késtek; az adatokat ez nem érinti.
7. **Időrend:** a gépi csomag kódja a kapu előtt készült (01:35-től). A friss futó példányok, a fordítás és a jóslat 02:11 és 02:22 között indult, a formális jelöltválasztás (02:32) előtt, a hash-elt gépi terv feltételével („csak ha pick = K1”). A választás K1 lett; ha nem az lett volna, a csomag kárba megy, beküldés nélkül.

## Korlátok

- **Egy jelölt, egy mélység (r = 1), egy gép, egy nap, egy qubitgyűrű.** A jobok közti heterogenitás nem szignifikáns.
- **A „KM-többletveszteség” a KM-kar egészére vonatkozik** az M1-hez mérve; a karok a KM-blokkokon kívül a szögekben, a normálásban és a λ-tagokban is különböznek.
- **A tm3/tm4-gyel való összevetés leíró:** más modell (m = 2), más mélység és KM-terhelés.
  - **Más M1-kalibráció:** a tm3/tm4 a 15. futás kalibrációjával jósolt, ez a futás a q1-gyel (a 8. futásé; ugyanaz, amellyel az m = 2-es zajos hangolás is készült).
  - A Z egy modellen belül a két kart veti össze, így a kalibráció csak a karok közti jósolt különbségen keresztül hat. A Z-nagyságok futások közti összevetése így kevésbé tiszta.
- **Az M1 egy központi zajmodell** (fit_M1, q1); a Z-próba a napi közös tényezőt kiejti, a karfüggő modellhibát viszont épp ez méri.
- **A nyers P(opt) kicsi** (kb. 1%), a próbák a példány- és lövészajra épülnek; az 5 job blokkként szerepel.

## A beszámolóba

**Ítélet (m3, elsődleges):** „van M1-en felüli KM-többletveszteség az m = 3-as áramkörön”. Z̄ = −0,11 [−0,18; −0,05], p = 0,001, 5 teljes job, 390 példány. **QPU: 120 s.**

Három csatornával (m = 3) a tiltott kódszó a párokról a felhasználókra kerül, és a költségréteg harmad- és negyedfokú lesz.
- A 10 qubites teljes modellen (2 felhasználó, 3 pár, r = 1) a KM és a büntetőtagos kar CZ-ben gyakorlatilag azonos (kb. 450).
- A gépen a KM a nyers P(opt)-ban így is jobb volt (1,14% vs 0,88%), de kisebb előnnyel, mint amit a zajmodell (M1) jósolt.
- A napi tényezőt kiejtő arány-kontraszt szerint a KM az M1-jóslatának kb. 12%-kal kisebb hányadát tartja meg, mint a büntetőtagos (ρ = 0,88 [0,82; 0,95]), azonos CZ-számú karokkal.
- Ez az irány egyezik az m = 2-es T(4,4)-ével (tm3, tm4: Z ≈ −0,2), de nem általános: a tm4 ugyanazon az éjjelen a 2 felhasználós m = 2-es T(2,5)-ön ellentétes előjelet mért (+0,10).
- A többletveszteség nem a tiltott kódba szivárgásból jön: ez az M1-jóslat közelében maradt (gép/M1 = 1,08).
- Utólagos, leíró bontás: kb. fele-fele.
  - Az ln ρ = −0,128-ból −0,052 (41%) az érvényes arányokból jön, főleg mert a büntetőtagos kar érvényes aránya az M1 fölött volt.
  - −0,076 (59%) az érvényes altéren belüli P(opt)-ból.
- A mechanizmust ez a futás nem azonosítja. Kvantumelőnyről nincs szó.
