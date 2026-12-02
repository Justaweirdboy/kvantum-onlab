# Q2 eredménye: 9. kingstoni futás (2026-11-29 19:51)

## A futás

- **Jobok:** ibm_kingston, 3 job egymás után, egyetlen `--submit` hívással.

  | job | azonosító | tartalom | Runtime-opciók | QPU-idő |
  |---|---|---|---|---|
  | A | `dc678i2nj2vs73dmd070` | 88 pub, 56 320 lövés | twirl ki, DD ki | 18 s |
  | B | `dc678ieq4uuc73ab62ig` | 12 pub, 4608 lövés | kapu-twirl be (num_randomizations és shots_per_randomization „auto”), mérés-twirl ki, DD ki | 4 s |
  | C | `dc678iqnj2vs73dmd08g` | 12 pub, 4608 lövés | twirl ki, DD ki | 3 s |

  - Mindhárom job ugyanazon a gyűrűn és layouton futott, mint a Q1, a 1013/1016/1019 példányokon.
  - A ténylegesen beállított opciók a `runs/submit_20261129_195146/submission.json`-ban vannak.
- **QPU-idő:** 25 s (a becslés 30,2 s volt). A keret 380 → 405 s, a 28 napos gördülő ablakból **195 s maradt**.
- **Előregisztráció:**
  - terv v1 `1493bf99…`, v2 `02559b6a…`; kontrasztjóslat: `contrasts_q2.json`, `8defd799…`;
  - a job-tagek (`d2d_q2a/b/c`, `psha_a_8defd799…`, `psha_b_…969c`) a lekéréskor ellenőrizve;
  - a 93 hash-elt fájl a beküldés előtt és a kiértékelés előtt is egyezett, a 65 qpy bájtra azonos a v1-gyel.
- **Ellenőrzések a beküldés előtt:**
  - **két független review:** a v1 ítélete „javítandó” volt, két blokkoló hibával a H1 és a H2 döntési szabályában. A v2-é „beküldhető”;
  - **valódi dry-run** a target ellen, hibátlan;
  - **keretlekérdezés** és **szerveroldali tag-ellenőrzés:** nem volt `d2d_q2*` job.
- **Kiértékelés:** az előre rögzített `eval_q2.py`, változtatás nélkül. Kimenet: `runs/fetch_dc678i2nj2vs73dmd070/eredmeny.json`, mellette az `eval_stdout.txt`, a jobonkénti countsok és a meta.

## Elsődleges döntések (terv v2, modellfüggetlen szabályok)

- **SD:** 12 egység (példány × keret) empirikus SE-je, t(df = 11) = 2,201.
- **Metrika:** érvényes arány, százalékpontban.

| Hipotézis | Mért [95% CI] | Ítélet |
|---|---|---|
| H1a Δ_imp = explicit − explicit_delay | **−2,0 [−3,6; −0,4]** | **impulzushatás kimutatva** |
| H1b Δ_idő = explicit_delay − merged | **−5,5 [−6,7; −4,3]** | **időhatás kimutatva** |
| H1c D = explicit + merged − 2·explicit_delay | **+3,5 [+2,2; +4,8]** | **főleg idő** |
| H1, leíró: explicit − merged | −7,5 [−10,0; −5,0] | az impulzusrész aránya s = 0,27 |
| H2 M = Δ_rt − (Δ_m + Δ_e)/2 | **−7,9 [−10,2; −5,6]** | **explicit-szerű**: Δ_rt = −16,1, Δ_m = −4,4, Δ_e = −11,9; λ = 1,55 [1,22; 2,11] |
| H3 szivárgás, E ≈ L·(2r₂−1) | +0,28 ± 0,36 (2 SE = 0,72) | **nincs kimutatható szivárgás**; a konzisztencia-ellenőrzés rendben (+0,16 ± 0,34), értelmezhető |
| H4 sodródás | C − A: −0,3; A/A: −0,7 | **teljesül** (< 2 pont) |

## Karonkénti értékek

3 példány × 4 keret átlaga.

| kar | érvényes | w0 | w2 | nyers P(opt) | utószűrt P(opt) |
|---|---|---|---|---|---|
| none (A) | 36,9% | 10,8% | 12,9% | **4,99%** | 13,5% |
| none_aa (A, ugyanaz a qpy) | 36,1% | 10,7% | 13,5% | 4,36% | 12,0% |
| none (C) | 36,5% | 10,6% | 13,1% | 4,99% | 13,6% |
| merged (kliensoldali, összevont twirl) | 32,4% | 9,1% | 16,7% | 3,83% | 11,8% |
| explicit_delay (merged impulzusai + kiegyenlítő várakozás) | 26,9% | 10,1% | 18,7% | 3,26% | 12,1% |
| explicit (minden Pauli külön impulzus) | 24,9% | 10,9% | 18,9% | 2,64% | 10,7% |
| leak_nomask / leak_mask | 32,6% / 32,4% | 9,3% / 8,8% | 16,2% / 17,0% | 3,91% / 4,02% | 12,0% / 12,5% |
| **runtime_twirl (B)** | **20,6%** | 12,5% | 19,8% | **1,97%** | 9,6% |

- Egyik kar sem éri el a 6,25%-os triviális alapvonalat. A legjobb a twirl nélküli kar, 4,99% (a Q1-ben 4,54%).
- Az A/A-kar (`none_aa`) 0,6 ponttal kisebb nyers P(opt)-ot ad, mint a `none`, ugyanazon a qpy-n. Ennyi a jobon belüli zaj a nyers P(opt)-ban.

## Modell (M1) és hardver

Az M1-oszlop az 1013-as példány 0. keretére készült jóslat (a CPU-terhelés miatti szűkítés). A mért érték 3 példány × 4 keret átlaga.

| kontraszt (érvényes arány) | mért [CI] | M1 (1013, 0. keret) |
|---|---|---|
| explicit − explicit_delay (impulzusok) | −2,0 [−3,6; −0,4] | −11,0 |
| explicit_delay − merged (várakozás) | −5,5 [−6,7; −4,3] | −5,8 |
| merged − none | −4,4 [−6,2; −2,6] | −1,4 |
| explicit − none | −11,9 [−14,0; −9,9] | −18,2 |
| runtime_twirl − none | −16,3 [−17,8; −14,8] | nincs modellezve (a tervbeli referencia −1,4 összevont-szerű, −18,2 explicit-szerű) |
| none, abszolút | 36,9% | 37,7% |

- **Az M1 a twirl nélküli kart és az áramkör közepére tett várakozás költségét jól adja.** Ez utóbbi egyetlen kontraszt. A Q1-ben a számítási bázisú várakozás költségét kb. 40%-kal túlbecsülte.
- **A külön impulzusok kárát kb. ötszörösen túlbecsüli:** −11,0 jósolt, −2,0 mért. A Q1-ben ugyanez −16,8 vs −10,1 volt az explicit − none-ra. Ez arra utal, hogy a Q1-es eltérés nagy része az impulzusrészből jöhet; a jóslat azonban egy példány egyetlen keretére készült (±8,75 pontos burkolóval), ezért ez irány, nem mérés. [javítva 2026-11-30, a független átnézés után]
- **Az összevont twirl kárát alulbecsüli:** −1,4 jósolt, −4,4 mért (Q1: −2,2 vs −2,9).

## Mit jelent

1. **A kliensoldali explicit twirl többletbüntetése főleg időtartam.**
   - Az explicit twirl az összevonthoz képest −7,5 pontot veszít. Ennek kb. háromnegyede a hosszabb áramkör (−5,5), kb. negyede az átlagosan kb. 750 külön impulzus (a manifest szerint 747; −2,0, nagyjából 0,27 pont / 100 impulzus).
   - Az áramkör közepére tett kb. 5 µs várakozás kb. 1,1 pont/µs-ot veszít. Ez a Q1 forgatott bázisú várakozási rátájához (1,0 pont/µs) illik, nem a számítási bázisúhoz (0,36 pont/µs).
   - A Q1-ben nyitva maradt szétválasztást ez ezen a három példányon, ezen a napon dönti el.
2. **Az IBM Runtime-twirl ezen az előre ütemezett, kliensoldali várakozásokat tartalmazó áramkörön többet árt, mint bármelyik kliensoldali változat.**
   - Az érvényes arányból −16 pontot veszít (az explicit −12-t, az összevont −4-et). A nyers P(opt) 4,99%-ról 1,97%-ra esik.
   - A λ = 1,55 [1,22; 2,11] azt jelenti, hogy az explicit kliensoldali twirlnél is rosszabb. Az „explicit-szerű” besorolás tehát alsó becslés.
   - **Hogy miért, ez a job nem dönti el.** Két lehetséges ok, egyik sincs tesztelve:
     - (a) a Runtime alapértelmezett stratégiája a tétlen qubiteket is twirlelheti, így több impulzust tesz be;
     - (b) az áramkör explicit várakozásait a beszúrt kapuk nem rövidítik, ezért az áramkör hosszabb lesz.
   - A 3. futás Runtime-twirles büntetése (−11,25; más nap, más példányok) ugyanebbe az irányba mutat.
3. **Következmény a korábbi futásokra** (a futtatók és a beküldési jegyzőkönyvek beállításai szerint):
   - **Runtime-twirllel futott:** az 1–2. futás (`results_v3`), a 3. futás fő karjai (`results_hw2`) és a 4. futás twirlinges referenciája (`results_hw3`).
   - **Runtime-twirl nélkül futott:** az 5–7. futás (`results_hw4`–`hw6`; a 15/15-ös fő eredmény a 7. futásé), a Q1 és a Q2.
   - **A korábbi futások twirl-büntetésére a saját mérésük a forrás, nem a Q2.** A 3. futás be/ki párja szerint (`ALLAPOT.md`, Röviden) twirl nélkül a KM r = 3 érvényes aránya 26%-ról 38%-ra, nyers P(opt)-ja 3,2%-ról 5,2%-ra nőtt.
   - Hogy azok az áramkörök tartalmaztak-e explicit várakozást, nem ellenőriztem. Ezért a Q2-ben mért λ > 1 nem vihető át rájuk.
   - A KM és a büntetőtagos összevetése minden futásban azonos beállítással ment, így az arányokat ez nem érvényteleníti közvetlenül. Hogy a twirl a két módszert egyformán sújtja-e, nem mértük.
4. **Szivárgás:** a kiegyensúlyozott, ugyanazon az áramkörön mért próba sem mutat jelet.
   - Felső korlát: L·(2r₂−1) ≲ 1 pont.
   - A próba vak, ha a |2⟩ állapotot a kiolvasás kb. fele-fele arányban olvassa 0-nak és 1-nek (r₂ ≈ ½).
5. **Sodródás:** sem jobon belül, sem a jobok között nincs érdemi, mindkettő < 1 pont. A három job várakozás nélkül, két másodpercen belül ment be, és a gépen részben egyszerre, ismeretlen sorrendben futott (a `finished` időbélyegek: C 18:52:05, A 18:52:54, B 18:52:56 UTC). Hogy a B a két `none` referencia közé esett, ezért nem igazolható; a jobok közti sodródásra csak a C − A különbség marad. [javítva 2026-11-30, a független átnézés után]

## Eltérések és a reviewer megjegyzései

- **A v1 → v2 átírás.** A H1 eredeti küszöbe az M1 jóslatából jött (−5,52), a H2-nek nem volt köztes kimenete. A v2 modellfüggetlen, lineáris kontrasztokat és CI-ket használ.
  - Az átírás az M1-jóslat és a Q1 hardveradatai után, de minden Q2-hardveradat előtt történt. A v1 a hash-ével megmaradt.
  - Az A job lövésszámát az erőtábla alapján emeltük, a qpy-k változatlanok.
- **A delta-review nem blokkoló megjegyzései** (közlés):
  1. A H2-erő Monte Carlója nem alkalmazta a „H4 elbukik → eldöntetlen” szabályt. Az erők kb. egytizeddel túlbecsültek. A H4 most teljesült, így a döntést ez nem érinti.
  2. A terv keretszórás-értéke (merged 0,48, explicit 1,47) a Q1 szimulációjából való, nem a hardverből. A hardveres értékkel az SE(D) kb. 1,30–1,43 pont lett volna a tervezett 1,27 helyett. A mért D CI-je így is messze van a 0-tól.
  3. A 12 egység valójában 3 példány × 4 keret. A példányhatás a H1-kontrasztokban kiesik. **A CI erre a három példányra érvényes, nem a példányok sokaságára.**
  4. A `--jobs` kapcsoló nem szűr duplikátumot és nem kényszerít sorrendet. Nem használtuk, az alapértelmezett A, B, C ment.
  5. A `--fetch` nem hívja a `verify_all`-t. A lekérés előtt külön lefutott a `--verify`, és a `problems` lista üres volt.
  6. Az önteszt a H1b „nem kimutatható” ágát és a H4 `none_aa`-ágú bukását nem próbálja ki. Egyik ág sem állt elő.
  7. A leíró sávok (`band_definitions.a`) a tervezett SD-vel, a kiértékelő a t·empirikus SE-vel számol. Csak a leíró sávokat érinti.
- **A jóslat szűkítése.** A CPU-terhelés miatt az M1-jóslat csak az 1013-as példány 0. keretén készült. Az 1016/1019 valid/w0/w2 jóslata „1013-másolat”, a p_opt kimaradt a sávlefedésből. A döntések nem a modellre épülnek.
- **A B job:** 384 lövés/pub, `num_randomizations` és `shots_per_randomization` „auto”. A ténylegesen használt randomizációk száma a mentett fájlokból nem igazolható. [javítva 2026-11-30, a független átnézés után] A 3. futás pubonként más lövésszámmal futott, így a randomizációk száma is más volt.

## Korlátok

- Egy nap, egy gyűrű, 3 példány.
- A Runtime-twirl többletének oka nincs szétválasztva: stratégia vagy időtartam.
- Hogy a twirl a büntetőtagos és a KM áramkört egyformán sújtja-e, nem mértük.
- A szivárgáspróba r₂ ≈ ½ esetén vak.
