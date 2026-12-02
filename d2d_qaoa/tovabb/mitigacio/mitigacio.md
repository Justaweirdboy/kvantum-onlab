# Kiolvasási korrekció a meglévő hardveres eredményeken (0 s QPU)

A módszert a `terv.md` rögzíti, minden korrigált szám kiszámolása előtt (SHA-256 a `terv.sha256`-ban és a táblák fejlécében). A szkript a `mitigacio.py`, futtatva `python -B mitigacio.py`; minden szám a `mitigacio.json`-ban, a futás naplója a `mitigacio.log`-ban. Bemenet a négy job: a 10. futás, a 11. (8q2), a 12. (8q3) és a 13. (8q4), csak olvasva; a csomagmappákba nem került fájl, `__pycache__` sem.

## Összefoglaló a beszámolóhoz (3 sor)

1. A jobon belüli SPAM-ból becsült tenzorált kiolvasási korrekció a 8 qubites c8/b8 karok nyers P(opt)-ját ×1,08–1,09-szel (a 10. futásban ×1,14), a 12 qubites a12-ét ×1,16-tal (×1,22) emeli, így a 8q2 c8 példányátlaga 6,06%-ról 6,61%-ra [6,26; 6,96] nő.
2. A különbség-ítéletek korrigálva is ugyanazok: D2 c8 − a12 1,99 → 1,87 pont, 8q3 c8 − b8 1,72 → 1,83, 8q4 1,66 / 1,50 / 1,80 → 1,77 / 1,60 / 1,93 pont („a KM jobb” mindhárom mélységen), a 10. futás D1/D2-je is, mindegyik a SPAM-replikációk 100%-ában és mindhárom érzékenységi változattal.
3. Egy előre rögzített címke fordulna át: a 8q2 D1 korrigálva pengeélen „TELJESÜL” lenne (alsó határ 6,26%; a SPAM-replikációk 58%-ában, a három másik becslő egyikével sem), de ez leíró, a rögzített D1 NEM DÖNTHETŐ marad, és a korrigált érték a kapuhibák becsült hatása kiolvasás nélkül, nem a gép teljesítménye. A 8q4 c8 leíró alsó határa is átlép (6,23% → 6,77%, T5), de ott alapvonal-döntés nem volt. [javítva 2026-11-30, a független átnézés után]

## Mit jelent, és mit nem

- **A korrigált érték nem „a gép teljesítménye”.** A gép a nyers eloszlást adja, kiolvasási hibával együtt; a felhasználó ezt kapja mintaként.
  - A korrigált P(opt) becslés arra, mennyi maradna a kapu- és előkészítési hibák hatásából, ha a kiolvasás tökéletes lenne, a qubitenként független (tenzorált) kiolvasási modell mellett.
- **Az alapvonal-összevetés korrigált számmal csak leíró** (T5).
  - A triviális alapvonal (6,25% = 1/16) kiolvasási hibát nem tartalmaz; a korrigált c8 vele „kiolvasás nélküli” skálán vethető össze.
  - Ez nem ugyanaz a kérdés, mint a D1-é: a D1 a nyers mintavevőről szólt.
- **Az előregisztrált döntéseket ez nem írja felül.** A D1, a D2, a D1a/D1b és a Holm-ítéletek a nyers adaton rögzítettek és azok maradnak.
  - A 8q2 D1 „TELJESÜL” korrigált címkéje pengeélen áll: a korrigált egyoldali alsó határ 6,264%, a SPAM-bizonytalanság miatt [6,16; 6,37]%. A V1/V2/V3 változattal 6,248 / 6,244 / 6,240%, azaz NEM DÖNTHETŐ.
  - Ezért ebből a futásból korrigálva sem állítható, hogy a c8 populációs átlaga az alapvonal fölött van.
- **A 8q4 c8 nyers egyoldali alsó határa 6,23%, korrigálva 6,77%.** A 8q4-ben alapvonal-döntés nem volt; ez is csak leíró.

## A 8 és a 12 qubites kar eltérő érintettsége (a D2-szerű összevetések torzítása)

- **Az irány.** A kiolvasási veszteség a mért bitek számával nő, ezért a nyers P(opt) a 12 qubites a12-t jobban lenyomja, mint a 8 qubites c8-at.
  - A P(opt) szorzója: a12 ×1,16 (×1,22), c8 ×1,09 (×1,14).
  - Az érvényes arány szorzója: a12 ×1,14 (×1,19), c8 ×1,03 (×1,05). A one-hot kódot egyetlen bitbillenés is érvénytelenné teszi, a bin8-at csak a 11-es regiszter.
  - **A nyers D2-szerű összevetés tehát a kevesebb qubiten mérő kar (c8) javára torzít.**
- **A méret.**
  - A c8/a12 arány 1,49-ről 1,40-re esik (a 10. futásban 1,48-ról 1,38-ra).
  - A pontkülönbség csak 0,12 (0,09) ponttal csökken, mert a c8 nagyobb alapértéke a kisebb szorzót részben kiegyenlíti.
  - Az érvényes arányban a nyers különbség (67,2 vs 32,3%) korrigálva 69,2 vs 36,8%.
- **A D2-ítélet ettől nem függ.** A korrigált c8 − a12 1,87 pont, egyoldali alsó határa 1,58, minden SPAM-replikációban és változatban „TELJESÜL”.
  - A c8 a12-vel szembeni előnye tehát a kapuszinten is megvan; a nyers különbség kb. 6%-a (0,12 / 1,99) a kiolvasásnak tudható be.
  - A SPAM-pubok előkészítési és X-kapu-hibája okozta túlkorrigálás is a bitszámmal nő, ezért a korrigált c8 − a12 inkább kissé alá-, mint túlbecsült.
- **c8 kontra b8.** Mindkettő 8 bites bin8, az opt kulcsban 4–4 darab 1-es van, és a mért qubitek közül 6 közös. A b8-ban az 51 és az 52, a c8-ban az 58 és a 71 a sajátja.
  - A szorzók szinte azonosak: 1,084 vs 1,091 (8q3), 1,087 vs 1,092–1,093 (8q4).
  - A különbség ezért nagyjából arányosan nő (+0,10–0,13 pont), az arány nem változik (1,33 → 1,32; 1,28–1,35 → 1,27–1,34).
  - Itt a kiolvasás egyik kart sem részesíti előnyben.
- **d8 (10. futás).** A szorzója ×1,07; a dw8 opt kulcsában 2 darab 1-es van a bin8 4-e helyett, ezért kisebb a veszteség a lecsengő 1 → 0 hibán.

## Korlátok és érzékenység

- **A mátrix bizonytalansága** (512–512 SPAM-lövés): a szorzó SPAM-bootstrap 95%-os tartománya a 8 qubites karokon kb. ±1,7%, a 12 qubites a12-n ±3–3,5% (T3).
  - Ez minden példányra közös, N-nel nem csökken, és a t-intervallumokban nincs benne. Külön oszlopok mutatják (T3, T5, T6).
- **A zeros/ones pubok az előkészítés és az X-kapu hibáját is tartalmazzák,** ezért a korrekció a tiszta kiolvasást kissé túlkorrigálja.
  - A kalibrációs `readout_error` (V2) és `prob_meas*` (V3) a 11–13. futáson ugyanezt adja, legfeljebb 0,11 ponttal kisebb P(opt)-ot.
  - A 10. futáson kisebb korrekciót ad (c8: 7,82 / 7,79% a 8,24% helyett), mert ott a jobon belüli SPAM nagyobb hibát mért, mint a kalibráció.
- **A tenzorált modell** a SPAM-on a mért és a qubitenként független jóslat szerinti P(csupa 0) és P(csupa 1) között 1,2 ponton belül egyezik (T2; a lövészaj nagyságrendje 1,7 pont); korrelált kiolvasási hibára nincs jel.
- **Negatív kvázi-valószínűségek.**
  - A lineáris becslő egyetlen példányon sem adott negatív P(opt)-t.
  - A kvázi-eloszlás negatív tömege a 12 qubites a12-n kb. 10%, a 8 qubites karokon 0–2,6%, áramkörönként 720 / 656 / 480 lövés mellett.
  - A szimplexre vetítés (V1) ezt eltünteti, de a P(opt)-on legfeljebb 0,02 pontot, az a12 érvényes arányán 0,6–0,8 pontot változtat.
- **A V1 a 10. futás z-próbáiban** a lineáris becslő lövészaj-varianciáját használja (közelítés).
- **A SPAM csak a job elején fut** (sodródás), és egyszerre 12 qubitet olvas; a szivárgást a modell nem kezeli külön.

A hash után hozott, a tervben nem rögzített döntések a `terv_kieg.md`-ben vannak.

## Ellenőrzések (mind teljesült, a szkript eltérésnél leáll)

- A `terv.md` hash-e, és mind a négy kiértékelő modul saját hash-ellenőrzése.
- A nyers értékek a modulok `evaluate()`-jéből bitre pontosan visszajönnek (eltérés 0, illetve 2·10⁻¹⁷); a döntési számok és a címkék is: 6,06 [5,75; 6,37], +1,99, +1,72, 1,66 / 1,50 / 1,80, 7,25 és +2,34.
- Egységmátrixszal a korrigált érték azonos a nyerssel.
- Szintetikus oda-vissza próba 8 és 12 biten, független előre-iránnyal és erősen aszimmetrikus qubitekkel:
  - hiba ≤ 1·10⁻¹⁶;
  - fordított bitsorrenddel 0,03–0,06, tehát a próba érzékeny a sorrendre;
  - a lineáris opt- és érvényes-súly egyezik a teljes kvázi-vektor komponensével.
- A 8 SPAM-pub és mind az 528 áramkör clbit → fizikai qubit térképe a qpy-ból ellenőrizve.
- A regiszter-faktorizált érvényességi feltétel minden kulcsra egyezik a modulok `valid_of`-jával.
- A futás végén nincs újabb fájl a `kodolas_8q` alatt, és nincs `__pycache__`.

## Táblák

<!-- TABLAK-START (a mitigacio.py generálja) -->

A `terv.md` SHA-256-ja: `73b36de3303523080d75ec13def4f4f021af3b68d99e77caf51b54d484120958`. Bootstrap: B = 2000, mag 20261130. Minden szám százalék, illetve százalékpont; tizedesvessző.

### T1. Kiolvasási hibák qubitenként (SPAM-pubokból, 2 × 512 lövés), p01 / p10, %

| qubit | c8 | b8 | a12 | 10. futás | 11. futás (8q2) | 12. futás (8q3) | 13. futás (8q4) | kal. `readout_error` (11. futás) |
|---|---|---|---|---|---|---|---|---|
| 51 |  | × | × | 1,0 / 1,6 | 1,2 / 1,4 | 0,8 / 1,8 | 0,6 / 0,6 | 1,09 |
| 52 |  | × | × | 0,6 / 2,5 | 0,2 / 1,8 | 0,8 / 1,8 | 1,2 / 2,5 | 1,10 |
| 53 | × | × | × | 1,0 / 1,6 | 1,8 / 2,1 | 1,4 / 1,2 | 2,0 / 1,4 | 0,87 |
| 54 | × | × | × | 2,0 / 5,1 | 1,2 / 2,9 | 0,6 / 3,3 | 1,8 / 2,9 | 2,54 |
| 55 | × | × | × | 3,5 / 2,0 | 2,7 / 1,8 | 0,6 / 2,0 | 0,6 / 1,2 | 1,40 |
| 58 | × |  | × | 2,0 / 1,0 | 1,8 / 0,2 | 2,7 / 0,8 | 0,8 / 1,6 | 1,78 |
| 59 | × | × | × | 0,0 / 1,0 | 0,0 / 1,2 | 0,0 / 0,4 | 0,4 / 0,6 | 0,39 |
| 71 | × |  | × | 0,4 / 0,6 | 0,8 / 0,2 | 0,8 / 0,6 | 0,0 / 0,2 | 0,44 |
| 72 |  |  | × | 4,3 / 4,7 | 3,5 / 3,5 | 2,1 / 4,7 | 4,1 / 4,1 | 3,63 |
| 73 |  |  | × | 0,4 / 2,5 | 0,0 / 3,7 | 1,0 / 2,3 | 1,6 / 1,8 | 1,21 |
| 74 | × | × | × | 0,6 / 0,6 | 0,2 / 1,2 | 0,2 / 1,0 | 0,6 / 0,8 | 0,67 |
| 75 | × | × | × | 2,0 / 2,0 | 0,4 / 1,6 | 2,0 / 1,6 | 1,6 / 2,0 | 1,54 |

Átlagos (p01 + p10)/2 a kar mért qubitjein, %:

| futás | c8 | b8 | a12 / d8 |
|---|---|---|---|
| 10. futás | 1,56 | – | a12_r3: 1,77, d8_r4: 1,70 |
| 11. futás (8q2) | 1,25 | – | a12_r3: 1,46 |
| 12. futás (8q3) | 1,18 | 1,20 |  |
| 13. futás (8q4) | 1,14 | 1,28 |  |

### T2. A tenzorált modell ellenőrzése a SPAM-on (mért és qubitenként független jóslat), %

| futás | csupa 0, 12 qubit: mért / jósolt | csupa 1, 12 qubit: mért / jósolt | csupa 0, c8 qubitjei | csupa 1, c8 qubitjei |
|---|---|---|---|---|
| 10. futás | 83,59 / 83,69 | 77,93 / 77,58 | 89,06 / 89,18 | 87,11 / 87,05 |
| 11. futás (8q2) | 87,11 / 87,09 | 79,30 / 80,45 | 91,41 / 91,51 | 89,06 / 89,37 |
| 12. futás (8q3) | 87,89 / 87,81 | 80,08 / 80,60 | 91,99 / 92,06 | 89,84 / 89,72 |
| 13. futás (8q4) | 86,13 / 85,90 | 81,84 / 82,07 | 92,38 / 92,62 | 89,84 / 89,90 |

### T3. Karonként: nyers és korrigált P(opt), érvényes arány

CI: kétoldali 95%-os t a példányokon (a 10. futáson és a horgonyon z, lövészajjal), a mátrix pontbecslésére feltételesen. Szorzó: korrigált karátlag / nyers karátlag; zárójelben a SPAM-bootstrap 95%-os tartománya.

| futás | kar | N | mért q. | nyers P(opt) [95% CI] | korr. P(opt) [95% CI] | szorzó [SPAM 95%] | nyers érv. | korr. érv. | érv.-szorzó | korr. utószűrt | > 6,25%: nyers → korr. |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 10. futás | `c8_r3` | 3 | 8 | 7,25 [7,01; 7,48] | 8,24 [7,97; 8,52] | 1,138 [1,109; 1,168] | 69,3 | 72,5 | 1,045 | 11,33 | 2 → 2 / 3 |
| 10. futás | `a12_r3` | 3 | 12 | 4,90 [4,28; 5,53] | 5,99 [5,22; 6,77] | 1,222 [1,184; 1,263] | 35,7 | 42,4 | 1,190 | 14,03 | 0 → 1 / 3 |
| 10. futás | `d8_r4` | 3 | 8 | 3,93 [3,37; 4,49] | 4,19 [3,55; 4,84] | 1,067 [1,048; 1,088] | 69,5 | 70,6 | 1,016 | 5,92 | 0 → 0 / 3 |
| 11. futás (8q2) | `anchor_c8_1013` | 1 | 8 | 10,25 [8,94; 11,57] | 11,39 [9,90; 12,87] | 1,110 [1,079; 1,147] | 71,5 | 73,9 | 1,034 | 15,41 | 1 → 1 / 1 |
| 11. futás (8q2) | `c8_r3` | 86 | 8 | 6,06 [5,68; 6,44] | 6,61 [6,19; 7,02] | 1,091 [1,073; 1,110] | 67,2 | 69,2 | 1,031 | 9,55 | 40 → 50 / 86 |
| 11. futás (8q2) | `a12_r3` | 86 | 12 | 4,07 [3,77; 4,36] | 4,73 [4,38; 5,08] | 1,164 [1,130; 1,200] | 32,3 | 36,8 | 1,141 | 12,84 | 4 → 14 / 86 |
| 12. futás (8q3) | `anchor_c8_1013` | 1 | 8 | 11,33 [9,39; 13,27] | 12,52 [10,35; 14,70] | 1,105 [1,076; 1,140] | 74,6 | 77,0 | 1,032 | 16,26 | 1 → 1 / 1 |
| 12. futás (8q3) | `c8_r3` | 86 | 8 | 6,96 [6,48; 7,43] | 7,54 [7,04; 8,04] | 1,084 [1,068; 1,104] | 69,5 | 71,5 | 1,029 | 10,56 | 49 → 56 / 86 |
| 12. futás (8q3) | `b8_r6_gmaxp1` | 86 | 8 | 5,24 [4,76; 5,72] | 5,71 [5,17; 6,25] | 1,091 [1,073; 1,110] | 70,0 | 71,1 | 1,016 | 8,04 | 28 → 30 / 86 |
| 13. futás (8q4) | `anchor_c8_1013` | 1 | 8 | 11,91 [9,11; 14,72] | 12,89 [9,83; 15,96] | 1,082 [1,057; 1,112] | 74,2 | 76,3 | 1,028 | 16,91 | 1 → 1 / 1 |
| 13. futás (8q4) | `c8_r3` | 43 | 8 | 6,93 [6,09; 7,77] | 7,53 [6,62; 8,45] | 1,087 [1,069; 1,107] | 72,5 | 74,4 | 1,027 | 10,11 | 23 → 26 / 43 |
| 13. futás (8q4) | `b8_r6` | 43 | 8 | 5,28 [4,62; 5,93] | 5,77 [5,04; 6,49] | 1,093 [1,075; 1,113] | 69,5 | 71,3 | 1,026 | 8,07 | 13 → 19 / 43 |
| 13. futás (8q4) | `b8_r8` | 43 | 8 | 5,43 [4,80; 6,06] | 5,93 [5,24; 6,63] | 1,092 [1,075; 1,113] | 66,4 | 68,0 | 1,025 | 8,75 | 14 → 19 / 43 |
| 13. futás (8q4) | `b8_r10` | 43 | 8 | 5,13 [4,48; 5,78] | 5,60 [4,88; 6,33] | 1,092 [1,075; 1,112] | 62,1 | 63,5 | 1,022 | 8,78 | 14 → 17 / 43 |

### T4. Az előre rögzített szabályok a nyers és a korrigált példányértékeken

Határok: a terv saját szabálya (10. futás és 8q2: egyoldali 95%; 8q3 D1a és 8q4: kétoldali 95%; 8q3 D1b: 90%). A rögzített döntés a nyers oszlop; a korrigált oszlop leíró. Bootstrap: a SPAM-replikációk hány százalékában adja a szabály a korrigált pontbecslés címkéjét, illetve a nyers címkét.

| futás | szabály | nyers: érték [határok] → címke | korrigált: érték [határok] → címke | bootstrap: = korr. / = nyers | V1 / V2 / V3 címke |
|---|---|---|---|---|---|
| 10. futás | D1 | 7,25 [7,05; 7,44] → TELJESÜL | 8,24 [8,01; 8,47] → **TELJESÜL** | 100,0% / 100,0% | mind a korrigálttal azonos |
| 10. futás | D2 | 2,34 [1,78; 2,90] → TELJESÜL | 2,25 [1,56; 2,94] → **TELJESÜL** | 100,0% / 100,0% | mind a korrigálttal azonos |
| 11. futás (8q2) | D1 | 6,06 [5,75; 6,37] → NEM DÖNTHETŐ | 6,61 [6,26; 6,96] → **TELJESÜL** ⚠ változik | 57,8% / 42,2% | NEM DÖNTHETŐ / NEM DÖNTHETŐ / NEM DÖNTHETŐ |
| 11. futás (8q2) | D2 | 1,99 [1,73; 2,26] → TELJESÜL | 1,87 [1,58; 2,17] → **TELJESÜL** | 100,0% / 100,0% | mind a korrigálttal azonos |
| 12. futás (8q3) | D1a | 1,72 [1,02; 2,42] → a KM jobb | 1,83 [1,08; 2,58] → **a KM jobb** | 100,0% / 100,0% | mind a korrigálttal azonos |
| 12. futás (8q3) | D1b | 1,72 [1,13; 2,30] → az ekvivalencia nem mutatható ki | 1,83 [1,20; 2,46] → **az ekvivalencia nem mutatható ki** | 100,0% / 100,0% | mind a korrigálttal azonos |
| 13. futás (8q4) | b8_r6 | 1,66 [0,53; 2,78] → a KM jobb r = 6-on (Holm-p 0,0098) | 1,77 [0,54; 3,00] → **a KM jobb r = 6-on** (Holm-p 0,0115) | 100,0% / 100,0% | mind a korrigálttal azonos |
| 13. futás (8q4) | b8_r8 | 1,50 [0,35; 2,65] → a KM jobb r = 8-on (Holm-p 0,0117) | 1,60 [0,34; 2,86] → **a KM jobb r = 8-on** (Holm-p 0,0138) | 100,0% / 100,0% | mind a korrigálttal azonos |
| 13. futás (8q4) | b8_r10 | 1,80 [0,73; 2,88] → a KM jobb r = 10-en (Holm-p 0,0046) | 1,93 [0,75; 3,11] → **a KM jobb r = 10-en** (Holm-p 0,0058) | 100,0% / 100,0% | mind a korrigálttal azonos |
| 13. futás (8q4) | összesen | a KM minden vizsgált b8-mélységnél jobb | **a KM minden vizsgált b8-mélységnél jobb** | 100,0% / 100,0% | mind a korrigálttal azonos |

### T5. A c8_r3 a 6,25%-hoz (korrigált összevetés csak leíró)

Egyoldali 95%-os határok (8q2: a D1 szabálya; 8q3, 8q4: ugyanez a szabály, alapvonal-döntés ott nem volt; 10. futás: a D1 z-szabálya). SPAM-bootstrap: a replikációk hány százalékában van a korrigált alsó határ 6,25% fölött.

| futás | nyers [határok] → címke | korrigált [határok] → címke | SPAM 95% a korr. átlagra | alsó határ > 6,25% (bootstrap) |
|---|---|---|---|---|
| 10. futás | 7,25 [7,05; 7,44] → TELJESÜL | 8,24 [8,01; 8,47] → TELJESÜL | [8,04; 8,47] | 100,0% (alsó határ SPAM 95%: [7,81; 8,23]) |
| 11. futás (8q2) | 6,06 [5,75; 6,37] → NEM DÖNTHETŐ | 6,61 [6,26; 6,96] → TELJESÜL | [6,50; 6,73] | 57,8% (alsó határ SPAM 95%: [6,16; 6,37]) |
| 12. futás (8q3) | 6,96 [6,56; 7,35] → TELJESÜL | 7,54 [7,12; 7,96] → TELJESÜL | [7,43; 7,68] | 100,0% (alsó határ SPAM 95%: [7,01; 7,25]) |
| 13. futás (8q4) | 6,93 [6,23; 7,63] → NEM DÖNTHETŐ | 7,53 [6,77; 8,29] → TELJESÜL | [7,41; 7,68] | 100,0% (alsó határ SPAM 95%: [6,66; 6,90]) |

### T6. Különbségek korrigálva (pont, kétoldali 95%)

Növekmény: korrigált − nyers karátlag. Arány: c8 / másik kar karátlaga.

| futás | különbség | nyers [95%] | korrigált [95%] | változás | c8 növekménye | másik kar növekménye | arány nyers → korr. | SPAM 95% a korr. különbségre |
|---|---|---|---|---|---|---|---|---|
| 10. futás | c8_r3 − a12_r3 | 2,34 [1,68; 3,01] | 2,25 [1,43; 3,07] | −0,09 | +1,00 | +1,09 | 1,48 → 1,38 | [2,05; 2,45] |
| 11. futás (8q2) | c8_r3 − a12_r3 | 1,99 [1,68; 2,31] | 1,87 [1,52; 2,23] | −0,12 | +0,55 | +0,67 | 1,49 → 1,40 | [1,74; 2,00] |
| 12. futás (8q3) | c8_r3 − b8_r6_gmaxp1 | 1,72 [1,02; 2,42] | 1,83 [1,08; 2,58] | +0,11 | +0,59 | +0,47 | 1,33 → 1,32 | [1,74; 1,92] |
| 13. futás (8q4) | c8_r3 − b8_r6 | 1,66 [0,53; 2,78] | 1,77 [0,54; 3,00] | +0,11 | +0,60 | +0,49 | 1,31 → 1,31 | [1,69; 1,86] |
| 13. futás (8q4) | c8_r3 − b8_r8 | 1,50 [0,35; 2,65] | 1,60 [0,34; 2,86] | +0,10 | +0,60 | +0,50 | 1,28 → 1,27 | [1,52; 1,69] |
| 13. futás (8q4) | c8_r3 − b8_r10 | 1,80 [0,73; 2,88] | 1,93 [0,75; 3,11] | +0,13 | +0,60 | +0,47 | 1,35 → 1,34 | [1,85; 2,01] |

### T7. Érzékenység: a fő számok a négy becslővel

Elsődleges: SPAM-mátrix, lineáris opt-komponens. V1: ugyanaz a mátrix, vetítés a szimplexre. V2: `readout_error` (szimmetrikus). V3: `prob_meas1_prep0` / `prob_meas0_prep1`.

| futás | mennyiség | nyers | elsődleges | V1 vetítés | V2 readout_error | V3 prob_meas |
|---|---|---|---|---|---|---|
| 10. futás | P(opt) c8_r3 | 7,25 | 8,24 | 8,24 | 7,82 | 7,79 |
| 10. futás | P(opt) a12_r3 | 4,90 | 5,99 | 5,98 | 5,84 | 5,77 |
| 10. futás | P(opt) d8_r4 | 3,93 | 4,19 | 4,19 | 4,17 | 4,07 |
| 10. futás | Δ c8_r3 − a12_r3 | 2,34 | 2,25 | 2,27 | 1,99 | 2,03 |
| 10. futás | érvényes c8_r3 | 69,35 | 72,48 | 72,48 | 71,62 | 71,21 |
| 10. futás | érvényes a12_r3 | 35,66 | 42,42 | 41,77 | 41,53 | 40,97 |
| 10. futás | érvényes d8_r4 | 69,51 | 70,60 | 70,42 | 70,60 | 70,43 |
| 11. futás (8q2) | P(opt) c8_r3 | 6,06 | 6,61 | 6,60 | 6,59 | 6,59 |
| 11. futás (8q2) | P(opt) a12_r3 | 4,07 | 4,73 | 4,71 | 4,76 | 4,72 |
| 11. futás (8q2) | Δ c8_r3 − a12_r3 | 1,99 | 1,87 | 1,89 | 1,83 | 1,87 |
| 11. futás (8q2) | érvényes c8_r3 | 67,19 | 69,25 | 68,93 | 69,59 | 69,40 |
| 11. futás (8q2) | érvényes a12_r3 | 32,27 | 36,82 | 35,99 | 37,01 | 36,72 |
| 12. futás (8q3) | P(opt) c8_r3 | 6,96 | 7,54 | 7,53 | 7,51 | 7,51 |
| 12. futás (8q3) | P(opt) b8_r6_gmaxp1 | 5,24 | 5,71 | 5,70 | 5,66 | 5,67 |
| 12. futás (8q3) | Δ c8_r3 − b8_r6_gmaxp1 | 1,72 | 1,83 | 1,83 | 1,85 | 1,85 |
| 12. futás (8q3) | érvényes c8_r3 | 69,49 | 71,49 | 71,13 | 71,73 | 71,27 |
| 12. futás (8q3) | érvényes b8_r6_gmaxp1 | 69,97 | 71,12 | 70,89 | 72,04 | 71,02 |
| 13. futás (8q4) | P(opt) c8_r3 | 6,93 | 7,53 | 7,51 | 7,43 | 7,42 |
| 13. futás (8q4) | P(opt) b8_r6 | 5,28 | 5,77 | 5,75 | 5,68 | 5,70 |
| 13. futás (8q4) | P(opt) b8_r8 | 5,43 | 5,93 | 5,92 | 5,85 | 5,86 |
| 13. futás (8q4) | P(opt) b8_r10 | 5,13 | 5,60 | 5,59 | 5,52 | 5,53 |
| 13. futás (8q4) | Δ c8_r3 − b8_r6 | 1,66 | 1,77 | 1,77 | 1,75 | 1,72 |
| 13. futás (8q4) | Δ c8_r3 − b8_r8 | 1,50 | 1,60 | 1,60 | 1,58 | 1,56 |
| 13. futás (8q4) | Δ c8_r3 − b8_r10 | 1,80 | 1,93 | 1,92 | 1,91 | 1,89 |
| 13. futás (8q4) | érvényes c8_r3 | 72,49 | 74,42 | 73,91 | 74,63 | 74,14 |
| 13. futás (8q4) | érvényes b8_r6 | 69,53 | 71,34 | 70,95 | 71,52 | 70,32 |
| 13. futás (8q4) | érvényes b8_r8 | 66,42 | 68,05 | 67,64 | 68,25 | 67,07 |
| 13. futás (8q4) | érvényes b8_r10 | 62,12 | 63,47 | 63,11 | 63,68 | 62,56 |

Negatív korrigált P(opt) példányérték (elsődleges becslő, levágás nélkül): 10. futás: 0, 11. futás (8q2): 0, 12. futás (8q3): 0, 13. futás (8q4): 0.

A kvázi-eloszlás negatív tömegének átlaga áramkörönként (ezt a V1 vetítés tünteti el): 10. futás `c8_r3`: 0,0%; 10. futás `a12_r3`: 10,1%; 10. futás `d8_r4`: 0,6%; 11. futás (8q2) `c8_r3`: 1,8%; 11. futás (8q2) `a12_r3`: 10,6%; 12. futás (8q3) `c8_r3`: 2,0%; 12. futás (8q3) `b8_r6_gmaxp1`: 1,7%; 13. futás (8q4) `c8_r3`: 2,6%; 13. futás (8q4) `b8_r6`: 2,6%; 13. futás (8q4) `b8_r8`: 2,5%; 13. futás (8q4) `b8_r10`: 2,4%.

<!-- TABLAK-END -->
