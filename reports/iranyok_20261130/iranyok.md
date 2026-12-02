# Önlab: következő lépések a 10–13. futás után (2026-11-30)

- **Hogyan készült:** csak olvasás. Szimuláció nem futott, mert egyik javaslat megítéléséhez sem kellett; közben két testvérsession fut. Az egyetlen saját számolás a meglévő JSON-okon és táblákon végzett aritmetika, ezt **[saját számolás]**, a becslést **[becslés]** jelöli. Egyik sincs független kóddal ellenőrizve.
- **Útvonalak:** ha nincs más megadva, a `d2d_qaoa/`-hoz képest értendők.
- **Folyamatban, nem duplikálom:**
  - `tovabb/zajmodell_8q/`: zajmodell-diagnózis;
  - `tovabb/teljes_modell/`: a cikk teljes, cellás modellje.

  Ahol egy javaslat ezekre épül, feltételesen fogalmaztam, és csak a futó munka saját fájljaiból idézek.

## 1. Hol tart a projekt

1. **A legerősebb védhető állítás.** A KM QAOA az ibm_kingstonon, előre rögzített próbákkal, nyersen jobb a büntetőtagosnál, mindkét kódban.
   - **12 qubites one-hot kód:** 3,98% a 0,68–1,26% ellen, 15/15 példányon, 3,2–5,9× (`ALLAPOT.md` 58. sor, 7. futás).
   - **8 logikai qubites bináris kód** (`tovabb/kodolas_8q/HARDVER_EREDMENY_8q3.md`, `_8q4.md`):
     - +1,72 pont [1,02; 2,42], 86 példányon;
     - r = 6/8/10 ellen +1,66 / +1,50 / +1,80 pont (Holm), 43 példányon;
     - ez kb. 1,3×, 282 CZ a 444–764 ellen.

   Ez a QAOA-n belüli felírási és erőforrás-különbség, nem kvantumelőny.
2. **A bináris rés nem az érvényes arányból jön, és a mérete a one-hot utószűrt maradékéhoz illik.**
   - Az érvényes arány gyakorlatilag azonos: 69,5% vs 70,0% (8q3).
   - Utószűrve is a KM a jobb: 10,0% vs 7,5% (8q3), illetve 9,5% vs 7,6–8,2% (8q4). Ez leíró, nem előre rögzített döntés.
   - [saját számolás] Ez 1,33×, illetve 1,16–1,25×. Ugyanebbe a sávba esik a one-hot kód közös hangolású, utószűrt ideális hányadosa (0,9–1,4×, ideális szimuláció, `ALLAPOT.md` 84. sor).
   - A gépen a one-hot utószűrt különbség +3,0 pont [0,8; 5,2] (`ALLAPOT.md` 56. sor); a 8q3-ban kb. +2,5 pont.
   - [saját olvasat] A one-hot kód nagy nyers aránya tehát főleg érvényes arány. A kódtól független, utószűrve is megmaradó rész kb. 1,2–1,3×.
3. **[saját számolás, utólagos olvasat; nem fő állítás] A bináris előny mélységgazdaságosságnak látszik.**
   - Ideálisan a büntetőtagos r = 6 kevéssel a KM r = 3 alatt van:
     - a 8q3 86 példányán 13,6% vs 14,6% (`HARDVER_EREDMENY_8q3.md`);
     - a 8q4 43 példányán 13,3% vs 14,7% (`csomag4/predictions_8q4.json`, `summary.mean_ideal`).
   - r = 8 és r = 10 rétegen ideálisan meg is előzi (17,6 / 20,9%), a gépen viszont kevesebb (5,43 / 5,13% a 6,93% ellen).
   - A hardveres és az ideális P(opt) átlagainak aránya a CZ-számmal csökken: 282 CZ-nél 0,47, 444-nél 0,40, 604-nél 0,31, 764-nél 0,25.
   - **Fenntartások:** ez átlagokon végzett aritmetika, a sorban a c8 és a b8 keveredik, és példányonkénti, párosított CI nincs. Ezt a 2. javaslat pótolja.
4. **A triviális alapvonalnál vagyunk, nem fölötte.**
   - A 8 qubites KM példányátlaga 6,06% [5,75; 6,37], NEM DÖNTHETŐ; a 10. futás 7,25%-a nem általánosít (`HARDVER_EREDMENY_8q2.md`).
   - Robusztus viszont a 8 qubites előnye a 12 qubiteshez képest: +1,99 pont [1,73; 2,26], 79/86 példányon. Utószűrve a 12 qubites a jobb: 12,6% vs 9,0%.
5. **A klasszikus keret lezárt** (`tovabb/nehezseg_koltseg/nehezseg_koltseg.md`).
   - **Optimum:** a tabukeresés mind a 264 egzaktul igazolt példány optimumát megtalálja; a v2 családon ez 120 qubitig igazolt.
   - **Költség:** a QAOA lövésára ideálisan legfeljebb kb. 35 kiértékelés lehetne (hibrid utófeldolgozással kb. 100), a valódi kb. 4 600–6 800. A rés tehát legalább két nagyságrend.
   - **Átlagtér:** átlagban ugyanannyi réteggel visszaadja az ideális KM-et, k* = 0,7–1,7; a mérettrend eldöntetlen (`tovabb/atlagter_korrelacio/atlagter_korrelacio.md`).
   - **A 8 qubites futások példányai:** mindegyiket megoldja a kimerítő keresés, az 1-opt és az SA.
6. **Híd a cikkhez kész** (`hid_cikk/hid_cikk.md`).
   - **Tűrés:** a csak-költség felírás a cikk és a projekt családjain 2,0–3,6-szor, a nehéz családon 1,2–1,6-szor több együtthatóhibát bír ki, mint a one-hot büntetőtagos. A cikk λ = 16-ja a kvantált példányokon kb. felezi a tűrést.
   - **A cikk tünetei:** az m = 19-es kényszersértés σ ≈ 0,015–0,02-nél összeegyeztethető a modellel, az m = 10-es nem jön ki.
   - **Korlát:** a csak-költség felírás feltételezi, hogy a keverő tartja a kényszert, a gépen viszont az érvényes arány 26–38%.
7. **Nyitott kérdések és a leadandók állapota.**
   - **(a) Egy este, egy elrendezés.** A bináris eredmény (10–13. futás) egy estén, ugyanazon a 12 fizikai qubiten készült.
   - **(b) A két kódolás aránya nincs szétválasztva.** A 3,2–5,9× és az 1,3× más napon, más példányokon született, így a különbség értelmezés, nem mérés.
   - **(c) A c8-rés.** A c8 értéke 6,06% (8q2), illetve 6,96 / 6,93% (8q3 / 8q4).
     - Az M1-jóslat csak 7,41 → 7,64 (+0,2 pont), a hardver/M1 arány viszont 0,82 → 0,91, és a horgony aznap este 10,12 → 11,91%-ra mászott.
     - [saját olvasat] Inkább gépállapot, mint példány, de eldöntetlen. Nem vonható össze.
   - **(d) A teljes modell (folyamatban)** első D1-sora KISEBB: ρ = 0,66 [0,58; 0,76] (T(2,3) ↔ L(4)); a többi sor még „nincs adat” (`tovabb/teljes_modell/tablak.md`).
   - **(e) A zajmodell vak holdoutja (folyamatban):** az M1+ karonként jobb (nyers MAE 0,50 vs 0,84 pont), de a mélységprofil maximumát elvéti (r = 6 a mért 8 helyett) (`tovabb/zajmodell_8q/holdout_ertekeles.json`).
   - **(f) Leadandók:**
     - a `beszamolo/beszamolo.tex` kb. 22 oldalas, sosem volt lefordítva, és a 9–13. futás nincs benne;
     - a `prezentacio_vazlat.md` 131. sora és a `vedes_kerdesek.md` 54. sora a 8 qubitre még „nincs mérés”-t ír;
     - poszter nincs;
     - a kötelező nyilvános kódtár sincs meg (`beszamolo.tex` 702. sor). A leltár és a kiszűrendő privát adatok listája: `reports/iranyok_20261129/20261129_repo_leltar.md`. A közzététel László döntése, fél–egy nap;
     - QPU-ból 80 s maradt.

## 2. Rangsorolt javaslatok

| # | Javaslat | Mikorra | QPU | CPU | Ember |
|---|---|---|---|---|---|
| 1 | Beszámoló: a 9–13. futás beemelése, vágás 10 oldalra | **heti beszámoló előtt** | 0 s | 0 óra | 2–3 nap [becslés] |
| 2 | Mélységgazdaságosság példányonként, párosítva (utólagos elemzés a meglévő adaton) | **heti beszámoló és poszter előtt** | 0 s | < 1 óra | 0,5 nap [becslés] |
| 3 | Poszter egy központi ábrával (P(opt) a CZ-szám függvényében) | **dec. 2. előtt** | 0 s | < 0,5 óra | 1–1,5 nap [becslés] |
| 4 | Szóbeli: diák és védési válaszok a 8 qubites mérésekkel | szóbeli előtt (14. hét) | 0 s | 0 óra | 1 nap [becslés] |
| 5 | Ismétlés másik napon, másik gyűrűn (bináris KM vs büntetőtagos; opcionálisan 2×2) | dec. 2. után, szóbeli előtt; opcionális | kb. 26 s [becslés] | 1–2 óra | 0,5 nap |
| 6 | Méretátvitel: nehéz család, p = 6, bináris kód | szakdolgozat | 20–30 s [becslés], 12-16 után | 1–2 nap | 3–5 nap |
| 7 | Az átlagtér k*-trendjének eldöntése több példányon | szakdolgozat | 0 s | 1–3 nap [becslés] | 2–3 nap |

### 1. Beszámoló: a 9–13. futás beemelése, vágás 10 oldalra [heti beszámoló előtt]

- **Mit változtat:**
  - **Az új fő állítás** az 1. rész 1–2. pontja: a KM mindkét kódban nyersen jobb, a bináris kódban azonos érvényes arány mellett is (leíró). Az erőforrás-olvasat (1. rész 3. pont) csak akkor kerülhet be, ha a 2. javaslat megerősíti.
  - **Helyőrzők kitöltése** a kész 5 soros blokkokkal:
    - a híd (`beszamolo.tex` 572. sor, a `hid_cikk.md` „A beszámolóba” részéből);
    - az ILP (168. sor, a `nehezseg_koltseg.md` „Keretmondat” részéből);
    - a DSatur, amely már megvan (T2b; a 157. sor szerint „nincs”).
  - **Elavult mondatok javítása:**
    - 157. és 601. sor: „még nincs összevetés a cikk D-Wave-eredményeivel”;
    - 238. és 605. sor: „kb. 220 s maradt”, a 605. sorban ráadásul a twirl-kérdés is továbblépésként áll, pedig a Q2 eldöntötte;
    - 608. sor: a tömörebb kódolás még továbblépésként szerepel.
- **Hely a 8 qubites szakasznak** (kb. 0,4 oldal) [becslés], a `beszamolo/TODO.md` keretéből:
  - a 3.3 zajos szimuláció egy mondat lesz a 3.4-ben (−0,15);
  - a Q1 és a Q2 összevonva 0,25 oldalra kerül: „a twirl többlete főleg időtartam” (−0,15);
  - a 3.2 skálázás 0,45 oldalra rövidül (−0,15);
  - a 6. ábra (7. futás) helyére a 3. javaslat ábrája kerül, amely a 7., a 12. és a 13. futást együtt mutatja.
- **Költség:** 0 s QPU, 0 CPU-óra, 2–3 emberi nap [becslés]. Ebből fél nap a fordítás és a hibák javítása.
- **Kockázat:**
  - a lefordítatlan `.tex` fordítási hibái;
  - a 9,8 oldalas terv ±1 oldalas becslés;
  - túl sok szám egy oldalon;
  - a konzulens más hangsúlyt kérhet.
  - Nyitott, hogy beleszámít-e az irodalom, és lehet-e melléklet (`TODO.md`).
- **Első lépés:** a mostani `beszamolo.tex` lefordítása Overleafen (`onlabmacros.tex` + TMIT-sablon). Így megvan a valódi oldalszám, és csak utána érdemes vágni.
- **Döntő kimenet:**
  - Ha a 8 qubites szakasszal együtt ≤ 10 oldal, akkor elküldhető a konzulensnek.
  - Ha nem fér bele, akkor az egyik út a melléklet, ha a konzulens engedi: a hosszú változat PDF-je a 4.2-ben. A másik a 3.5–3.7 további vágása; ez a hullámok kontrolljait 2–3 mondatra szűkíti.

### 2. Mélységgazdaságosság példányonként, párosítva [heti beszámoló és poszter előtt]

- **Mit változtat:** eldönti, hogy az 1. rész 3. pontja („a bináris előny CZ-gazdaságosság”) a beszámolóba kerülhet-e, vagy csak szóbeli olvasat marad. A poszter ábrája is erre épül.
- **Mit számol:** utólagos, előre nem rögzített elemzés, így is kell címkézni. Gépidő és zajmodell nélkül, csak ideális kontra mért.
  - **Adatok:**
    - a példányonkénti mért értékek: `tovabb/kodolas_8q/csomag3/runs/fetch_dc69eklhdvas73bs4npg/eredmeny_8q3.json` és `csomag4/runs/fetch_dc6aj6mq4uuc73abamk0/eredmeny_8q4.json`;
    - az ideális értékek: a `predictions_8q3.json` és a `predictions_8q4.json` `per_circuit` mezőjének `ideal` része.
  - **(a)** Példányonként ln(hardver/ideális) karonként. Ennek párosított különbségei a c8_r3 és a b8_r6/8/10 között, 95%-os CI-vel.
  - **(b)** Párosítva: az ideális Δ(b8_r8 − c8_r3) és Δ(b8_r10 − c8_r3) előjele és CI-je, a mért Δ mellett.
  - A c8 és a b8 külön kezelendő, nem egy közös bomlási sorként.
- **Költség:** 0 s QPU, < 1 CPU-óra, 0,5 emberi nap [becslés].
- **Kockázat:**
  - Utólagos elemzés, ezért csak leíró mondat lehet belőle.
  - 480 lövésnél a példányonkénti mért érték zajos, kb. ±1 pont [becslés a 8q2 720 lövéses 0,9 pontjából].
  - Átfedés a `zajmodell_8q`-val nincs, ha modellt nem illeszt: az a modellt diagnosztizálja, ez csak az ideálist veti össze a mérttel.
- **Első lépés:** a két `eredmeny_*.json` és a `per_circuit` példánykulcsainak egyeztetése, majd egy önteszt: visszajön-e a közölt 6,93 / 5,28 / 5,43 / 5,13% és a 14,69 / 13,34 / 17,55 / 20,88%.
- **Döntő kimenet:**
  - Ha az ideális Δ(b8_r8/r10 − c8) CI-je 0 fölött, a mért Δ-é 0 alatt van, ez a mondat kerül a beszámolóba, „utólagos” címkével: „ideálisan a mélyebb büntetőtagos jobb, a gépen a rövidebb KM nyer”.
  - Ha valamelyik CI a 0-t tartalmazza, az 1. rész 3. pontja csak a szóbelin, olvasatként hangzik el.

### 3. Poszter egy központi ábrával [dec. 2. előtt]

- **Mit változtat:** egy ábra hordozza a fő állítást, és ugyanez lesz a beszámoló 3.4-es ábrája és a szóbeli kulcsdiája.
  - **Tengelyek:** x a CZ-szám, y a nyers P(opt).
  - **Jelölők:** üres az ideális, teli az ibm_kingston; a KM és a büntetőtagos külön, a one-hot és a bináris kód külön.
  - **Vízszintes vonalak:** a 6,25%, és felirat: „1-opt 35,8%/újraindítás, SA gyakorlatilag minden újraindításból”. Ezek a 12 qubites v3 tesztkészlet értékei (`ALLAPOT.md` 21. sor); a 8 qubites futások példányain a kimerítő keresés, az 1-opt és az SA mindet megoldja.
  - Az ábra a 2. javaslat eredményétől függően kap „utólagos” címkét a mélységgazdaságossági felirathoz, vagy felirat nélkül marad.
- **Tartalom telekomos közönségnek:**
  - **Bal oldalon a D2D-kérdés és a híd:** miért bukik a cikk D-Wave-felírása, mit bír a csak-költség felírás (2,0–3,6×).
  - **Középen az ábra.**
  - **Jobb oldalon a klasszikus keret:**
    - 264 igazolt példány, 120 qubitig;
    - egy 1 ms-os ablakba a vektoros 1-opt 16–256 indítása fér, QPU-ból legfeljebb kb. 3 lövés (`nehezseg_koltseg.md`, T5);
    - az „1 ms-os ablak” [nem ellenőrzött], a forrás szerinti T_proc,1 kb. 2–3 ms.
- **Költség:** 0 s QPU, < 0,5 CPU-óra (rajzolás a meglévő JSON-okból), 1–1,5 emberi nap [becslés].
- **Az ábra forrásai:**
  - `tovabb/kodolas_8q/tables8.md`: ideális P(opt) és CZ-szám r szerint;
  - `csomag4/predictions_8q4.json`;
  - `HARDVER_EREDMENY_8q2–8q4.md`;
  - a 7. futás (`results_hw6/`).
- **Kockázat:**
  - Az ideális pontok két példányhalmazból jönnek (30 teszt, illetve 43 új), ezt címkézni kell.
  - A formátum ismeretlen (méret, sablon).
  - A túlzsúfolás miatt az egy ábra elveszhet.
- **Első lépés:** a formátum megkérdezése a szervezőktől vagy a konzulenstől. Közben az ábra megrajzolása a fenti fájlokból.
- **Döntő kimenet:**
  - Ha egy olvasó 30 másodperc alatt kiolvassa belőle a fő mondatokat, az ábra megy a beszámolóba és a diákra is. A mondatok: a KM mindkét kódban jobb, és klasszikusan minden megoldva. Ha a 2. javaslat megerősíti, harmadikként az is, hogy ez CZ-gazdaságosság.
  - Ha nem, két panel kell: ideális és hardveres külön.

### 4. Szóbeli: diák és védési válaszok [szóbeli előtt, 14. hét]

- **Mit változtat:** a „Miért one-hot 12 qubittel?” kérdésre (`vedes_kerdesek.md` 54. sor, `prezentacio_vazlat.md` 131. sor) most mért válasz adható:
  - a 8 qubites bináris KM nyersen +1,99 ponttal jobb a 12 qubites one-hot KM-nél, utószűrve viszont rosszabb (9,0% vs 12,6%);
  - a büntetőtagossal szembeni KM-előny a bináris kódban is megvan, kisebb aránnyal.
- **Állításnapló egy tartalék dián:** minden állítás mellé a bizonyíték szintje: előre rögzített hardver, szimuláció, utólagos vagy saját számolás.
- **Költség:** 0 s QPU, 0 CPU-óra, 1 emberi nap [becslés]. A poszter ábrája újrahasznosítható.
- **Kockázat:** alacsony. A „ki mit csinált” dia és a saját munka leírása (`beszamolo.tex` 265. sor) csak László lehet.
- **Első lépés:** a `vedes_kerdesek.md` 6. kérdésének átírása a 8q2–8q4 számaival.
- **Döntő kimenet:**
  - Ha a gyakorló előadáson a konzulens nem talál nyitott, „nincs mérés” típusú választ, a diák készek.
  - Ha talál, az a beszámoló végleges változatába is visszakerül.

### 5. Ismétlés másik napon, másik gyűrűn [dec. 2. után, szóbeli előtt; opcionális]

- **Mit változtat:**
  - **Kötelező rész:** a bináris fő állítás korlátjai közül kiveszi az „egy este, ugyanazon a 12 fizikai qubiten” sort.
  - **Opcionális 2×2 bővítés** (one-hot és bináris × KM és büntetőtagos, ugyanazokon a példányokon, ugyanazon a napon): az 1. rész 7(b) pontját értelmezésből méréssé teszi.
- **Költség:** kb. 26 s QPU [becslés], 1–2 CPU-óra (fordítás, M1-jóslat), 0,5 emberi nap (terv, review, jóváhagyás).
  - A becslés alapja a 8q4: 4 kar × 43 példány × 480 lövés = 84 096 lövés, 26 s.
  - **Kétkaros változat:** c8_r3 vs b8_r8, 86 új példány × 480 lövés.
  - **2×2 változat:** 4 kar × 43 példány.
- **Kockázat:**
  - **Kevés új információ:** az M1 +1,4–2,0 pontot jósolt, a mért +1,5–1,8 volt.
  - **Az új gyűrű** más elrendezést és CZ-számot ad; a párosítás ezt kiejti, az abszolút számokat nem.
  - **A one-hot büntetőtagos kar** kb. 1%-on áll: 480 lövésnél példányonként kb. 5 találat, ezért az arányt csak átlagokból, bootstrap-pel lehet becsülni.
  - **Napon belüli sodródás:** a horgony 10,12 → 11,91%.
  - **A keret:** 80 s-ból 54 s marad.
- **Első lépés:** új, előre rögzített terv (`terv_8q5.md`) hash-sel, review-val, még a beküldés előtt. Tartalma:
  - a gyűrűválasztás előre rögzített szabálya (a 16 gyűrűből középső rangú, mint a 2026-11-29-i hardveres irányjelentésben);
  - a döntési szabály (párosított t, Holm, ha több mélység).
- **Döntő kimenet:**
  - Ha a KM − büntetőtagos > 0 másik napon és gyűrűn is, a beszámolóba ez kerül: „két napon, két elrendezésen”.
  - Ha nem, a bináris állítás „egy este, egy elrendezés” korláttal marad, és a Korlátokba erősebb kitétel kerül.
  - A 2×2-nél: ha a kódolás és a keverő kölcsönhatásának CI-je az 1-et kizárja, mérve állítható, hogy a one-hot nagy aránya részben a kódolás és a büntetőtag költsége. Ha nem zárja ki, értelmezés marad.

### 6. Méretátvitel: nehéz család, p = 6, bináris kód [szakdolgozat]

- **Mit változtat:** ez lenne az első hardveres pont a kalibrált nehéz családon. Kvantumelőnyt ez sem jelentene, mert a tabu ott is mindent megold. Két haszna van:
  - a 18 qubites one-hot helyett 12 logikai qubit;
  - a `zajmodell_8q` modelljének előre rögzített méretátviteli próbája.
- **Költség:** 20–30 s QPU [becslés], 12-16 után. 1–2 CPU-nap (új elrendezés, fordítás, M1). 3–5 emberi nap.
- **Kockázat:**
  - **Nem fér a 12 qubites gyűrűre**, mert a c8 már 8 adat- és 4 útválasztó qubitet használ (a `teljes_modell/terv.md` 8. pontja szerint a 13 qubit sem fér). Új, legalább 16–20 qubites régió kell, így a párosított, azonos qubites tervezés és az összevethetőség a 8q-futásokkal elvész.
  - **Az alapvonal** az egyenletes érvényes tipp (0,27% = 2/729, n_opt = 2 esetén). [saját számolás] Ha az elutasítások T(6) = 2 száma ismert, a 6,25%-os alapvonal megfelelője 2/240 ≈ 0,83%; n_opt = 1-nél mindkettő a fele.
  - **A várható nyers P(opt)** [becslés]: kb. 0,2–0,5%, az alapvonal körül. Az ideális KM r = 3 értéke 1,55% (`nehezseg_koltseg.md`, T4), a CZ-szám kb. 700–900, a túlélés az 1. rész 3. pontjának mélységsorából.
  - **A zajmodell** a mélységprofilt a vak holdoutban elvétette.
- **Első lépés:** CZ-szám és M1-jóslat a `zajmodell_8q` lezárt modelljével, gépidő nélkül. Csak akkor érdemes, ha a zajmodell-munka lezárult.
- **Döntő kimenet:**
  - Ha az előre rögzített átviteli jóslat a sávban van, a zajmodell méretre is átvihető, és ez szakdolgozati eredmény.
  - Ha kívül esik, a modell csak a 12 fizikai qubites régióra érvényes. Ezt is közölni kell.

### 7. Az átlagtér k*-trendjének eldöntése [szakdolgozat]

- **Mit változtat:** a „miért nincs előny” fejezet döntő kérdése (`atlagter_korrelacio.md`, 1. rész) most „eldöntetlen”, mert 20 tesztpéldánnyal a CI felső határa p = 12-n 2–4.
  - Ha a k* nem nő, ez a legerősebb negatív mondat: ezen a családon a kvantumrétegek átlagban klasszikusan kiválthatók.
- **Költség:** 0 s QPU, 1–3 CPU-nap [becslés], 2–3 emberi nap. A becslés: 60–100 tesztpéldány, p = 6–14; a pontos p = 14 állapotvektora 3^14 ≈ 4,8 millió amplitúdó.
- **Kockázat:**
  - a gép terhelése (testvérsessionök);
  - a rámpaválasztás zaja (a bootstrap nem húzza újra);
  - a tabuval szemben ez sem mond semmit.
- **Első lépés:** a meglévő `terv.md` döntési szabályának átvétele új, előre rögzített tervbe, a minta méretével és az erőszámítással.
- **Döntő kimenet:**
  - A döntő mennyiség a 6b, vagyis a log₂ k* növekménye p = 6 → 12 között (OLS), a meglévő terv szabályával.
  - Ha a 6b CI-jének felső határa ≤ 1, akkor „nem nő”, és a fenti negatív mondat beírható.
  - Ha a 6b CI-jének alsó határa > 0 és a 6b ≥ 2, ez az első mérettel növekvő jel a pontos QAOA javára, az 1-opt ellen továbbra sem.

### QPU-keret: 80 s 12-16-ig

| Jelölt | Kié | QPU | Melyik korlátot veszi ki | Mikor |
|---|---|---|---|---|
| 5. javaslat (ismétlés másik napon és gyűrűn) | ez a lista | kb. 26 s [becslés] | „egy este, egy elrendezés” a bináris fő állításból | dec. 2. után, szóbeli előtt |
| A `teljes_modell` 8. pontjának hardverpróba-vázlata (T(2,3), 8 logikai qubit) | a `teljes_modell` session | legfeljebb kb. 20 s (a terv szerint) | „a cikk teljes modellje nincs a gépen” (híd) | csak ha a 8. pont küszöbe teljesül; inkább 12-16 után |
| 6. javaslat | szakdolgozat | 20–30 s [becslés] | méretátvitel | 12-16 után |
| Tartalék | – | legalább 30 s | konzulensi kérés a szóbeli előtt | – |

- **A poszter előtt ne menjen QPU-job.** Nincs idő előregisztrációra és review-ra, és a poszternek nincs rá szüksége.
- **A szóbeli előtt legfeljebb egy job.** A választás szabálya: melyik veszi ki a fő állítás egy Korlátok-sorát. Ez az 5. javaslat. Minden job új, előre rögzített terv.
- **[saját számolás] A visszatérő keret.**
  - **Feltevések:**
    - a keret 600 s / 28 nap: a 7. futás előtt 310 s fogyott, és 290 s maradt (`ALLAPOT.md` 295. sor);
    - a másodpercek pontosan 28 nappal a futás után térnek vissza;
    - addig nem fogy több.
  - **Ütemezés:**

    | Időpont | Visszatér | Összesen elérhető |
    |---|---|---|
    | 12-16 16:27 | +42 s | 122 s |
    | 12-17 00:45 | +42 s | 164 s |
    | 12-17 16:18–16:30 | +173 s | 337 s |
    | 12-18 | +30 s | 367 s |
    | 12-22 | +23 s | 390 s |
    | 12-23 | +40 s | 430 s |
    | 12-27 | +170 s | 600 s |

  - A szóbeli (a 2026-11-29-i becslés szerint 12-07–12-11) a visszatérés előtt van.
- **EuroHPC Quantum Access Pilot: a határidő 2026-12-01, 10:00 CET (holnap), utána havonta.**
  - Csak a konzulenssel mint pályázóval adható be.
  - Csak akkor kell, ha a szakdolgozati terv a 28 naponkénti 600 s-nál többet kíván.

## 3. Amit nem érdemes csinálni

- **A 8q2, 8q3 és 8q4 c8-értékeinek utólagos összevonása, hogy „6,25% fölött” legyen.**
  - A 8q2 előre rögzített szövege tiltja.
  - A 0,9 pontos rés példány- vagy gépállapot-hatás, és nincs szétválasztva.
  - Ha át is lépné, az 1-opt és az SA ugyanott minden példányt megold.
- **Újabb kísérlet a 6,25% átlépésére**, bármelyik karral vagy kódolással: ugyanezért nem mond semmit a klasszikus módszerekről.
- **Mélyebb büntetőtagos a gépen (r > 10).**
  - A profil lapos: 5,28 / 5,43 / 5,13%.
  - [saját számolás] A b8 sorában a hardver/ideális arány 444 → 764 CZ között 0,40-ről 0,25-re esik. Ezt r = 12-ig vetítve a büntetőtagosnak durván 35% fölötti ideális P(opt) kellene a KM utolérésére, ez az r = 10 20,9%-ánál messze több [becslés, extrapoláció].
- **A Runtime-twirl okának szétválasztása** (stratégia vagy időtartam, kb. 12 s).
  - Az 5–13. futás, köztük minden fő eredmény, Runtime-twirl nélkül ment: az 5–9. futásra a `Q2_EREDMENY.md`, a 10–13.-ra a `tovabb/kodolas_8q/HARDVER_EREDMENY*.md` „A futás” része a forrás.
  - A válasz egyetlen állítást sem változtat meg.
- **18 qubites one-hot p = 6 a gépen.** A várható 0,03–0,15% a 0,27%-os alapvonal alatt van (`reports/iranyok_20261129/20261129_iranyok_hardver.md`). Ha valami, akkor a 6. javaslat bináris változata.
- **Új zajmodell-ág a `zajmodell_8q` mellett.**
  - Az M3 mintán kívül többször megbukott (`ALLAPOT.md` 42. és 47. sor).
  - A diagnózis már fut; egy második párhuzamos illesztés csak a gépet terheli.
- **Mentési és keverőkísérletek folytatása:** IWS, MCMC-javaslat, R2-javítás, út-keverő (Q3).
  - Az első három nyeresége klasszikusan is elérhető.
  - Az út-keverőt a hardver nem igazolta: −2,8 pont a jósolt +2,2 helyett (`Q1_EREDMENY.md`).
- **A cikk ábráiból leolvasott számértékek összevetése.**
  - A szövegkivonatból nem olvashatók ki (`hid_cikk.md`, 9. rész, 13. sor), így becslés lenne, nem összevetés.
  - Ha kell, a cikk példányfájljait a szerzőktől kell elkérni.
