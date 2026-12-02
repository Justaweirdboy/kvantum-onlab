# Zajmodell-diagnózis a 8 qubites futásokon és vak holdout-próba a 8q4-re

2026-11-30 · gépidő nélkül · kód: `zm8.py` · a csomagokhoz nem nyúltam

> **[javítva 2026-11-30, a független átnézés után]** A „vak” itt eljárási: a `zm8.py` holdout-ága nem olvasta a 13. futás mért adatait. Időben azonban a holdout-jóslat (11-30 01:36) a 13. futás adatai (11-29 23:40) és eredményleírása után rögzült, amikor a mért Δ-k már több projektfájlban szerepeltek. Az M1-jóslat maga a futás előtt rögzült (`predictions_8q4.json`, 23:26); az M1+ és a lapos szorzó vaksága nem igazolt.

## Röviden

- **Mi hiányzik az M1-ből?** Egy olcsó, két paraméteres javítás (M1+: kalibrált T1, erősebb szimmetrikus CZ-hiba) a 8q2/8q3-on jól illeszkedik. A vak 8q4-en a szintet és az érvényes arányt jobban adja, mint az M1, a mélységfüggést viszont rosszabbul.
- **A hiányzó hiba nem a CZ-számmal nő.** A 8q4-en a hardver/M1 arány a c8_r3-on és a b8 r = 6/8/10-en is 0,85–0,89 (282–764 CZ). Az M1 alakja jó, a szintje ~14%-kal magas.
- **Holdout** (`holdout_jóslat.json`, SHA-256 `2ccf9d4a…`, a mért adatok megnyitása előtt rögzítve és visszaigazolva):
  - **Elsődleges mérték:** az M1+ jobb, mint az M1. A 4 kar nyers P(opt)-ján az átlagos abszolút hiba (MAE) 0,50 a 0,84 helyett. Ez épp a 0,3 pontos küszöb fölött van.
  - **Tájékoztató összevetés:** a fizika nélküli „lapos” skálázás (M1 × kódonkénti hardver/M1 arány) jobb az M1+-nál. A b8_r8 és b8_r10 karokon az átlagos abszolút hibája 0,23 pont, az M1+-é 0,77.
  - **A mélységprofil:** a mért b8-profil lapos (5,28 / 5,43 / 5,13%, maximum r = 8-on). Az M1 és a lapos skálázás ezt adja; az M1+ túl meredek (−0,23 pont/réteg a mért −0,04 helyett), és r = 6-ra teszi a maximumot.
- **Attribúció:** az a12 minden zajcsatornában többet veszít, mint a c8; ez modellfüggetlen. Hogy melyik csatorna dominál, az viszont modellfüggő: M1-ben a T1/T2, M1+-ban a CZ-hiba.

## 1. Hiba-attribúció (leíró)

**Módszer:** a teljes modellből egyszerre egy csatornát **kikapcsoltam** (leave-one-out). A hozzájárulás = P(opt) a csatorna nélkül ÷ P(opt) a teljes modellben, a szorzótényező ×-szel jelölve. A tényezők nem adódnak össze pontosan, mert a csatornák kölcsönhatnak.
- **Példányok:** karonként az első 10.
- **Áramkörök és kalibráció:** a csomagok pontos áramkörei, a saját futás kalibrációjával (8q2: 11. futás, 8q3: 12. futás).

| kar (futás) | CZ | µs | mért bit | ideális | M1 | M1+ | hardver | kiolvasás | CZ-hiba | 1q-hiba | T1/T2 | ZZ | SX |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c8_r3 (8q2) | 282 | 13,4 | 8 | 14,0 | 7,20 | 6,18 | 5,72 | ×1,09 / ×1,09 | ×1,19 / ×1,50 | ×1,07 / ×1,07 | ×1,26 / ×1,16 | ×1,02 / ×1,02 | ×1,06 / ×1,05 |
| a12_r3 (8q2) | 393 | 16,0 | 12 | 14,0 | 4,47 | 3,74 | 3,47 | ×1,17 / ×1,17 | ×1,31 / ×1,87 | ×1,13 / ×1,13 | ×1,69 / ×1,41 | ×0,97 / ×0,97 | ×1,06 / ×1,06 |
| c8_r3 (8q3) | 282 | 13,4 | 8 | 14,8 | 8,00 | 6,85 | 6,69 | ×1,08 / ×1,08 | ×1,20 / ×1,51 | ×1,07 / ×1,07 | ×1,27 / ×1,17 | ×1,00 / ×1,00 | ×1,03 / ×1,03 |
| b8_r6 (8q3) | 444 | 18,7 | 8 | 14,0 | 6,63 | 5,45 | 5,23 | ×1,09 / ×1,08 | ×1,27 / ×1,72 | ×1,08 / ×1,08 | ×1,38 / ×1,23 | ×0,99 / ×0,99 | ×1,00 / ×1,00 |

- **Jelölés:** a P(opt) értékek %-ban, nyersen, a 10 példány átlaga. A csatornaoszlopokban az első szám az M1-ben, a második az M1+-ban mért tényező.
- **Érvényes arány** (M1 / M1+ / hardver): c8 77,4 / 71,9 / 66,2% (8q2) és 77,6 / 72,1 / 67,8% (8q3); a12 37,6 / 32,7 / 31,8%; b8 75,3 / 69,7 / 69,1%.

**Miért jobb a c8 a gépen, mint az a12?** Ideálisan a két áramkör azonos; a különbség tehát a zajból jön.
- **Modellfüggetlenül:** mindkét modellben minden csatorna többet visz el az a12-ből. Ennek oka a több CZ (393 vs 282), a hosszabb áramkör (16,0 vs 13,4 µs) és a több mért bit (12 vs 8).
- **Az M1-ben** a relaxáció dominál: a T1/T2-tényező aránya 1,69 / 1,26 = 1,34. A CZ-é 1,10, a kiolvasásé 1,07. Az M1 viszont a 8q4-en túlbecsült T1-gyel dolgozik.
- **Az M1+-ban** a CZ és a relaxáció kb. fele-fele arányban adja a különbséget (1,87 / 1,50 = 1,25, illetve 1,41 / 1,16 = 1,22), a kiolvasás és az 1q-hiba együtt kb. 13%-ot.
- **A mért bitek száma** egyik modellben sem fő ok (×1,17 vs ×1,09).
- A holdout szerint az M1+ CZ-súlya túl nagy (lásd 3.), ezért a CZ és a T1 közti valódi megosztás a két modell között lehet.

## 2. Az M1+ (illesztés csak a 8q2 és a 8q3 hardveradataira)

- **Paraméterek:** a t1_scale 0,53-ról 1,0-ra (a kalibrált T1), a k_cz 0,54-ről **1,25-re**. Az M1 többi paramétere (k_1q, φ, ZZ 9 kHz, SX) változatlan.
- **Fizikai olvasat:** az M1 a többlethibát amplitúdócsillapításként írta le (kétszer gyorsabb T1). Ez a bináris kódban érvényes állapotot ad (10 → 00), ezért az M1 túlbecsülte az érvényes arányt. Az M1+ ugyanannyi hibát szimmetrikus, depolarizáló CZ-hibaként ír le, ami tiltott (11) állapotot is ad. Ez egybevág az 5. futás megfigyelésével: a többlethiba szimmetrikus bitfordítás, nem T1-lecsengés.

**Az illesztés két lépésben:**
1. Rács: k_cz ∈ {0,54; 0,8; 1,1; 1,25; 1,4; 1,55; 1,7; 2,0} × t1_scale ∈ {0,53; 0,75; 1,0}.
   - Karonként 10 példány, a saját futás kalibrációjával.
   - Cél: a példányátlagos nyers P(opt) és érvényes arány, párosítva a hardverrel.
   - Eredmény: legjobb (1,40; 1,0), χ² = 24 (az M1-é 424).
2. Átvitel, ahogy a holdout használja: a rácspont relatív korrekciója a 86 példányos, előző futás kalibrációjával készült M1-jóslatokra alkalmazva.
   - Eredmény: legjobb **(1,25; 1,0)**, χ² = 157 (az M1-é 1655). Ez lett az M1+.
   - Maradék (M1+ − hardver), nyers / érvényes, pontban: 8q2 c8 +0,30 / +3,8; a12 −0,40 / −0,7; 8q3 c8 −0,41 / +2,2; b8 −0,06 / −1,1.

## 3. Vak holdout a 8q4-re (43 példány, 13. futás)

**Rögzítés:** a jóslat a 8q4 mért adatainak megnyitása előtt készült; a hash-t a review visszaigazolta.
- **Kalibráció:** a 12. futásé. A 13. futásé a vak mappában volt.
- **Előre rögzített mérték:**
  - elsődleges: MAE a 4 kar nyers P(opt)-ján, 0,3 pontos küszöbbel;
  - tájékoztató: M1+ a lapos skálázással szemben a b8_r8 és b8_r10 karon, és a meredekség.

**Nyers P(opt) és érvényes arány, a 43 példány átlaga, %:**

| kar | mért | M1 | M1+ | lapos |
|---|---|---|---|---|
| c8_r3 | **6,93** / 72,5 | 7,78 / 77,6 | 6,67 / 72,0 | 6,73 / 69,1 |
| b8_r6 | **5,28** / 69,5 | 6,20 / 74,6 | 5,09 / 69,0 | 5,15 / 70,1 |
| b8_r8 | **5,43** / 66,4 | 6,35 / 71,6 | 4,86 / 64,7 | 5,28 / 67,2 |
| b8_r10 | **5,13** / 62,1 | 5,80 / 67,6 | 4,16 / 59,8 | 4,83 / 63,1 |

A mért átlagok SE-je 0,31–0,42 pont.

**A mértékek:**

| mérték | M1 | M1+ | lapos |
|---|---|---|---|
| MAE, nyers P(opt), 4 kar (elsődleges) | 0,84 | **0,50** | 0,19 |
| MAE, érvényes arány | 5,2 | **1,26** | 1,47 |
| átlagos abszolút hiba a b8_r8 és b8_r10 karon | 0,79 | 0,77 | **0,23** |
| Δ_r = c8 − b8_r (r = 6 / 8 / 10; mért: 1,66 / 1,50 / 1,80) | 1,59 / 1,44 / 1,98 | 1,58 / 1,82 / 2,51 | 1,58 / 1,45 / 1,90 |
| MAE a Δ_r-en | 0,10 | 0,37 | 0,08 |
| a profil maximuma (mért: r = 8) | 8 | 6 | 8 |
| meredekség, pont/réteg (mért: −0,04) | −0,10 | −0,23 | −0,08 |

**Ítéletek:**
- **Elsődleges:** „az M1+ jobb” (−0,34 pont, a küszöb −0,3).
- **Tájékoztató:** „a lapos jobb” (+0,55 pont).
- A Δ_r előjelét mindhárom modell eltalálja, mindhárom mélységen.

## 4. Mit jelent a beszámolóra

- **Az M1 relatív állításai megbízhatók, az abszolút szintje nem.**
  - A KM–büntetőtagos különbséget (Δ_r) az M1 a futás előtt rögzített jóslatával átlagosan 0,1 ponton belül adta (legnagyobb eltérés 0,18 pont; a mért Δ-k SE-je kb. 0,5 pont), és a b8 mélységprofiljának alakját is eltalálta.
  - A nyers szintet a sűrű kódokon kb. 14%-kal felülbecsüli (hardver/M1 ≈ 0,86 a 8 qubites karokon, 0,93 az a12-n).
- **Javasolt használat:** az M1 a beszámolóban relatív összevetésre és mélységtrendre használható, kódonkénti, a 8q2/8q3-ból vett empirikus szintszorzóval. Ez a lapos skálázás, és vakon ez működött a legjobban. [2026-11-30, utólag: a 14. futáson (kb. 850 CZ, 12 bináris qubit, a cikk teljes modellje) az M1 relatív jóslata is tévedett: −0,17 pontot jósolt, −0,43 pontot mértünk (z = −2,9). A relatív használat ≤ ~760 CZ-ig, a 8 qubites karokon igazolt; lásd `tovabb/teljes_modell/HARDVER_EREDMENY_tm1.md`.] [15. futás, 2026-12-01: a teljes modell 8 qubites karjain (T(2,3), 336–408 CZ) az M1 a KM–büntetőtagos Δ előjelét sem adta vissza (−0,45 jósolt, +0,39 mért, z = 2,3); a relatív használat tehát csak a csak párokból álló családon igazolt.]
- **Az M1+ fizikai javításként nem igazolt.** A szintet és az érvényes arányt javítja, de a hibát CZ-arányosnak teszi. A gép ennél laposabb mélységfüggést mutat.
- **Mi lehet a hiányzó hiba?** Értelmezés, nem mérés:
  - egy körönkénti vagy kódonkénti, a mélységtől közel független tag (pl. kezdőállapot-, kiolvasás- vagy kalibráció-jellegű eltérés);
  - vagy a CZ-hiba és a relaxáció olyan keveréke, amely 282 és 764 CZ között közel állandó arányt ad.
- **Egy mondatban:** a zajmodell rangsorolni és trendet mondani tud, abszolút számot csak empirikus korrekcióval.

## 5. Korlátok

- **Az illesztés szűk:** karonként csak 10 példány szimulált.
  - A 86 példányos átvitel feltevés: a relatív korrekció kalibrációtól és példánytól független.
  - A kalibráció egy futással késik.
- **A t1_scale a rács szélén van** (1,0, a kalibrált T1), afölé nem terjesztettem ki. Két paraméter; a ZZ-t, a φ-t és az SX-et nem illesztettem újra.
- **A lapos skálázás sem független a 8q2/8q3 adataitól.** A b8-szorzója csak r = 6-ról jön; az r = 8/10-re való érvényessége a holdout eredménye, nem feltevés.
- **Az elsődleges ítélet határeset:** −0,34 pont a −0,3-as küszöbhöz, a mért átlagok SE-je ~0,3–0,4 pont. Egyetlen futás (13.) és egyetlen gyűrű.
- **Az attribúció modellfüggő:** a leave-one-out tényezők az M1 és az M1+ között jelentősen eltérnek. Csak a c8–a12 irány szilárd.
- **A 8q4 saját döntéseit nem ez a dokumentum rögzíti** (azok a `csomag4` előre rögzített kiértékelőjével készültek). Itt csak a modellszintű összevetés szerepel.

## Fájlok

- `zm8.py`: a teljes munkafolyamat, lépésenként (abláció, illesztés, átviteli újraválasztás, holdout, értékelés).
- **Attribúció:** `attrib.json` (M1) és `attrib_plus.json` (M1+).
- **Illesztés:** `fit.json` (rács, saját kalibráció, 10 példány) és `transfer_fit.json` (86 példányos átvitel, lapos szorzók).
- **Holdout:** `holdout_jóslat.json` és `holdout_jóslat.sha256` (a vak jóslat és a rögzített mérték); `holdout_ertekeles.json` (az értékelés).
