# Q1 eredménye: 8. kingstoni futás (2026-11-29 17:06)

## A futás

- **Job:** `dc64r82nj2vs73dma05g`, ibm_kingston, egyetlen job.
  - 175 pub, 99 328 lövés.
  - A Runtime-twirl és a DD kikapcsolva; minden twirl és DD kliensoldali.
- **QPU-idő:** 30 s (a becslés 35 s volt). A keret 350 → 380 s, a 28 napos gördülő ablakból **220 s maradt**.
- **Előregisztráció:**
  - terv v1 → v2 → v3 (v3: `47e2356b…`);
  - kontrasztjóslat: `contrasts_q1.json`, `9c884e72…`.
  - A szerveren visszaolvasott job-tagek egyeznek: `d2d_q1`, `psha_a_9c884e72…`, `psha_b_…3fc4`.
  - A 124 hash-elt fájl beküldés előtt és a kiértékelés előtt is egyezett.
  - A valódi target dry-runja hibátlan volt.
  - Egy független reviewer „beküldhető” ítéletet adott, blokkoló hiba nélkül.
- **Kiértékelés:** az előre rögzített `eval_q1.py`, változtatás nélkül.
  - Kimenet: `runs/fetch_dc64r82nj2vs73dma05g/eredmeny.json`, és ugyanott `eval_stdout.txt`.
  - Job-metrika és kalibráció: `runs/fetch_…/job_meta.json`.

## Elsődleges döntések (előre rögzített küszöbökkel)

| Hipotézis | Mért ± SD (pont) | Modell / versengő | Küszöb | Ítélet |
|---|---|---|---|---|
| H1 zajpadló (csak-Z − twirl nélkül) | Δw2 +0,49 ± 0,26; Δérv. −0,56 ± 0,71 | 0 / ≥ 1 ill. ≥ 4 | \|Δw2\| < 0,5 és \|Δérv.\| < 2 | **teljesül**; a Δw2 a küszöb közelében van |
| H2 twirl-mechanizmus, Δw2(összevont − nélkül) | **+3,51 ± 0,31** | +2,68 / +6,1 | +4,31 | **a modell oldala**; a mért 0,8 ponttal a modell fölött |
| H3 forgatott bázisú várakozás, Δw2(rot − végén) | **+8,15 ± 0,32** | +8,81 / 0 | +4,44 | **bázisfüggés áll** |
| H4 DD, Δérv.(XpXm − XY4) | **+0,20 ± 0,88** | +0,35 / −4,0 | −1,81 | **nincs különbség**; a 3. futás Runtime-DD-s eltérése (XpXm −3,3, XY4 +0,8) nem ismétlődik |

**SD és példányszám.** Az SD-k a lövészaj és a keret-randomizáció szórásából jönnek, 3 párosított példányon. Példányonként:
- **H2:** 4,19 / 2,54 / 3,81, mindhárom a 4,31-es küszöb alatt. Az 1013-as a küszöb közelében van.
- **H3:** 8,45 / 8,40 / 7,62, mindhárom a küszöb fölött.
- **H4:** +0,15 / −1,03 / +1,46, mindhárom a −1,81 fölött.
- **H1 Δw2:** +0,73 / +0,08 / +0,64. Összevontan éppen a küszöb alatt, két példányon fölötte.
- **A H2 tartaléka 0,8 pont a küszöbig.** Maga az A/A-kontroll is 0,49 pontot mozdult.

## Leíró eredmények

Mért kontraszt / modelljóslat, százalékpontban; az ítéletek a `eredmeny.json` szerint.

- **Twirl-megvalósítás.** A Δw0 a jobon belüli kontrasztból jön, ± a statisztikai SD.

  | twirl − twirl nélkül | áramkör | Δérvényes | Δw0 | Δw2 |
  |---|---|---|---|---|
  | összevont (kliensoldali) | 15,9 µs | −2,9 / −2,2 | −2,10 ± 0,26 / −1,76 | +3,5 / +2,7 |
  | Runtime-szerű, 50% külön impulzus | 18,6 µs | −8,1 / −9,5 | −0,94 ± 0,28 / −0,07 | +5,0 / +5,0 |
  | explicit (minden Pauli külön impulzus) | 20,9 µs | −10,1 / −16,8 | −0,48 ± 0,27 / +2,22 | +5,5 / +7,5 |
  | *3. futás, Runtime-twirl (más nap, más példányok, nem ebben a jobban)* | – | *−11,25* | *−1,24* | *+6,13* |

  - **Jobon belül:** az összevont twirl az érvényes arányból kb. harmadannyit veszít, mint az explicit (−2,9 vs −10,1).
  - **A különbség oka:** a külön impulzusok és/vagy a hosszabb áramkör. Az explicit kar kb. 800 impulzussal és kb. 5 µs-mal hosszabb. A várakozási karok szerint az idő önmagában is kb. 0,36 pont/µs-ot (számítási bázis) vagy 1,0 pont/µs-ot (forgatott bázis) veszít. A 7,2 pontos különbségből így 2–5 pont lehet pusztán időtartam. A kettőt ez a job nem választja szét.
  - **Hipotézis, nem ebben a jobban mért:** a 3. futás Runtime-twirljének büntetése az explicit és a Runtime-szerű karéhoz hasonlít. Lehet, hogy a Runtime-twirl Paulijai is részben külön impulzusok. Ezt csak egy azonos napi Runtime-twirl be/ki pár döntené el.
  - **A modell ΔP0-ja itt tévedett.** Az explicit kar ΔP0-ja a hardveren −0,48 ± 0,27, a modell +2,2-t jósolt. A modell az explicit impulzusok kárát általában is túlbecsüli.
- **Várakozás:**
  - Számítási bázisban 13,6 µs várakozás az érvényes arányt −4,9 ponttal rontja, a modell −8,2-t jósolt. **A modell T1-várakozási költsége kb. 40%-kal túl nagy.**
  - Forgatott bázisban a végén várakozáshoz képest −8,8 pont (modell −8,2), a Δw2 +8,2 (modell +8,8).
  - **Effektív ZZ (H3b-tábla, modellfüggő):** 9,5 ± 1,0 kHz az érvényes arányból, 7,9 ± 0,8 kHz a w2-ből. A tábla feltételezi, hogy a modell többi része helyes. Ez a job viszont azt mutatja, hogy a modell várakozási költsége kb. 40%-kal eltér. A modell ZZ = 0-nál is +6,2-es Δw2-t ad.
  - **A forgatott bázisú sorok (mért / egységes 9 kHz / élenkénti kalibrált ZZ):**
    - rot − végén, érvényes: −8,8 / −8,2 / −3,8;
    - rot − ref, érvényes: −13,7 / −16,4 / −12,0;
    - rot − ref, w2: +7,1 / +7,0 / +5,2.
  - **Az összesített SSE félrevezető.** Gyakorlatilag azonos (0,00303 vs 0,00311), mert mindkét modellben ugyanaz a ZZ-független eltérés dominál: a számítási bázisú várakozás.
  - **Ítélet:** a bázisfüggés megerősítve. A kalibrált ZZ (átlag 5,8 kHz) egyedül nem adja ki a forgatott bázisú többletet. Hogy ezt egy kb. 8–9,5 kHz-es ZZ-szerű tag okozza vagy más, forgatott bázisban ható defázis, ebből a jobból nem választható szét.
- **DD:** XpXm −3,0, XY4 −3,2, eltolt XY4 −4,1 pont érvényes arány (modell −2,9 / −3,2 / −3,2). **Ezen az áramkörön a DD ront, ahogy a modell jósolta.**
- **Út-keverő (349 CZ):** −2,8 pont érvényes arány (modell +2,2), nyersen −0,79 pont. Mindkét sávon kívül esik, itt a modell téved.
- **Mérés-twirl:** a mérés-twirles kar az összevont twirles karhoz képest −2,3 pont érvényes arány, +1,0 pont w2.
- **Szivárgás:** a karok közti becslő −0,12 ± 0,31 pont, kimutatható jel nincs.
  - A próba vak, ha r₂ ≈ ½.
  - Ugyanazon az áramkörön nem volt maszkos és maszk nélküli mérés, ezért csak gyenge, karok közti becslés.
- **Nyers P(opt):** twirl nélkül 4,54%. Egyik kar sem éri el a 6,25%-os triviális alapvonalat.
- **Sávlefedés:** a 18 kontraszt érvényes arányára és w2-jére (36 érték) a statisztikai sáv 21-et, a modellsáv 31-et fed le. Kívül esik:
  - az út-keverő (mindkét metrika);
  - a két számítási bázisú várakozás érvényes aránya;
  - a mérés-twirles kar w2-je.

## Mit jelent

1. **A twirl büntetése megvalósításfüggő.** Kliensoldali, a kapukba összevont twirl ugyanazon a jobon belül kb. 3 pontot veszít, az explicit impulzusos kb. 10-et. Hogy ebből mennyi az impulzusok és mennyi a hosszabb áramkör hatása, nem dőlt el. Hogy a korábbi Runtime-twirl ugyanígy viselkedik, hipotézis.
2. **A működő áramkörben a várakozási többlet bázisfüggő.** Forgatott bázisban populációhibává alakul. A kalibrált ZZ egyedül ezt nem adja ki.
3. **A DD ezen az áramkörön nem segít, hanem ront.**
4. **A modell gyenge pontjai:**
   - a számítási bázisú várakozás költsége (kb. 40%-kal túlbecsülve);
   - az explicit twirl;
   - az út-keverő.

   A kiválasztott út-keverőt a hardver nem igazolja: −2,8 pont a jósolt +2,2 helyett.

## Eltérések a tervtől és a reviewer megjegyzései

- **Futásszám-tévesztés a tervben és az ablációban.** A H4 versengő jóslatának forrása, az XpXm −3,3 és az XY4 +0,8 pont, a **3. kingstoni futás** DD-tesztjéből származik. Ott a Runtime-DD twirlinggel együtt futott (`ALLAPOT.md`, „Második hardveres futás”). A terv és az ablációs jelentés tévesen az 5. futás stretch-adatának írja. A hash-elt tervet nem módosítottam. A H4 küszöbét ez nem érinti.

- **A keret-SD forrása eltér a terv szövegétől.** A kiértékelő a `contrasts_q1.json` `frame_sd`-jét használja (w2-re 0,40 / 0,80 / 0,61), a terv v2 a `pre_stats.json` értékeit írja (0,32 / 0,57 / 0,30). Csak a sávokat és a kiírt SD-t érinti, a küszöbdöntéseket nem.
- **A futtató `verify_all` függvénye a `terv_q1_v3.md`-t nem ellenőrizte.** A `sha256sum -c hashes_q1.sha256` viszont lefedi, és beküldés előtt is, a kiértékelés előtt is egyezett.
- **A szivárgásbecslő torzított.**
  - A terv SE-je 0,55 pont, az érzékenység kb. 1,1 pont.
  - Ideális countson a kar-belüli becslő −1,30 ± 0,33 pontot ad.
  - A mért −0,12 ± 0,31 pont tehát csak annyit mond, hogy nagy szivárgás nincs.
- **A futtató kisebb hiányai:**
  - a `--dry-run --submit` kombináció beküldene;
  - nincs védelem a második beküldés ellen;
  - a `--fetch` gyengébb a hw6-osnál.

  Ezek nem érintették a futást: egyetlen `--submit` hívás volt, előtte tag-ellenőrzéssel, és a metrikát és a kalibrációt külön mentettem.

## Korlátok

- Egy nap, egy gyűrű, 3 példány.
- A H1 Δw2-je a küszöb közelében van, két példányon fölötte.
- A ZZ-konvenció (az IBM `zz_` értékének jelentése) nincs ellenőrizve.
- A 3. futással való összevetés más napra és más példányokra vonatkozik.
- A modell (M1) korábbi futásokra van illesztve.
- **Ami a twirl-kérdést lezárná:** egy azonos napi Runtime-twirl be/ki pár, és egy explicit kar, amelynek az időtartamát egy kiegyenlítő várakozással illesztjük.

## Utólag (2026-11-29): a Q2 eredménye

- A Q2 (9. kingstoni futás) szétválasztotta az explicit twirl többletét: a külön impulzusok −2,0 [−3,6; −0,4], a hosszabb időtartam −5,5 [−6,7; −4,3] pont érvényes arányt visznek el, vagyis a többlet főleg időtartam (ezen a három példányon, ezen a napon).
- A Runtime-twirl hipotézisét (hogy ugyanúgy viselkedik) a Q2 tesztelte: ezen az előre ütemezett, kliensoldali várakozásokat tartalmazó áramkörön a twirl nélkülihez képest −16,3 pont, λ = 1,55, tehát az explicit kliensoldali twirlnél is rosszabb. Hogy miért, nem dőlt el.
- Részletek: `../q2/Q2_EREDMENY.md`. A fenti szöveg változatlan.
