# Távoli kapcsolatok: irányok (Fable-ügynök, 2026-11-29)

Ez egy ügynök jelentése, a szülő session menti ide.

- Négy próbát helyben, kis mintán futtatott le, ideális szimulációval.
- Minden hivatkozás [nem ellenőrzött], mert a web nem működött.
- A szkriptek a session scratchpadjában vannak: `mf_test.py`, `mf2.py`, `cl.py`, `mps_test.py`, `ilp_test.py`.

**Fő eredmény:** a QAOA kimenete erősen korrelált, de a rétegei klasszikus átlagtér-dinamikával olcsón pótolhatók.

## 1. Átlagtér-QAOA (szorzatállapotú QAOA, rétegenként O(p²))

- **Azonos rámpával gyengébb:** p = 8, r = 12, 20 példány: pontos 3,46%, átlagtér 0,88%.
- **Újrahangolt, mélyebb átlagtérrel megfordul** (a rámpát a kiválasztó példányokon választotta, a teszten mérte):

  | | pontos r = 12 (projektrámpa) | átlagtér r = 12 | r = 32 | r = 64 | r = 128 |
  |---|---|---|---|---|---|
  | p = 8 | 3,3% | 2,7% | 19% | 30% | 36% |
  | p = 10 | 0,8% | 3,3% | 23% | 37% | 60% |

- **„Mindent vagy semmit” ad:** a táblázat lényegében a megoldott példányok aránya.
- **Ellenőrzés:** csatolás nélkül 1e-16 pontossággal egyezik a pontos eredménnyel.
- **Fenntartások:**
  - a pontos QAOA rámpája nincs újrahangolva;
  - r = 12-n a rács szélén optimalizált;
  - az 1-optot nem veri.
- **Első lépés:** pontos QAOA újrahangolt rámpával r = 12, 32, 64-en, p = 6–12-n; mellette az átlagtér r-en és k·r-en; kontrollnak a Potts átlagtér-hőkezelés. 2–3 nap.
- **Döntő:** a k szorzó. Ha a p-vel nem nő, a kvantumrétegek klasszikusan kiválthatók.
- **Irodalom:** Misra-Spudat és mtsai, arXiv:2303.00329 [nem ellenőrzött].

## 2. A QAOA-kimenet korrelációs rendje

| P(opt) | pontos | a marginálisok szorzata | Chow–Liu-fa |
|---|---|---|---|
| p = 8, r = 12 | 3,34% | 0,24% | 1,18% |
| p = 10, r = 12 | 0,82% | 0,06% | 0,26% |

- A haszon nagy része páronkénti fánál magasabb rendű.
- Összeköti az r = 0 EDA bukását, a Π(1−ε) alulbecslését és az R2-javíthatóságot.
- **Első lépés:**
  - fa-EDA (MIMIC vagy Chow–Liu) mint az IWS hiányzó klasszikus kontrollja;
  - ugyanez a bontás a 6–7. futás hardveres countsain.
  - 3–4 nap.
- **Döntő:**
  - ha a fa-EDA eléri az IWS r = 12-t, akkor ez modellrend kérdése;
  - ha a hardveren a pontos/szorzat hányados ≈ 1, a zaj a hasznos korrelációt törli.

## 3. Az ILP mint a valódi nehézség mércéje (scipy.milp/HiGHS, v2, 6 példány méretenként)

| p (qubit) | csomópont-medián (alap / skálázott γ) | 1-opt siker indításonként |
|---|---|---|
| 6 (18) | 2 / 3 | 38% / 31% |
| 12 (36) | 106 / 142 | 13% / 4,5% |
| 18 (54) | 1 722 / 1 891 | 14% / 3,1% |
| 24 (72) | 10 504 / 15 312 | 2,6% / 1,5% |

- A naiv LP-relaxáció korlátja 0; vágás vagy SDP kell.
- Skálázott γ-nál, p = 24-en a hatból három futás elérte a 120 s-os korlátot, ezek optimuma nincs igazolva.
- **Első lépés:**
  - a 150 példányos készletre csomópontszám és SDP-korlát;
  - p = 30–40-ig tabu és SA az igazolt optimumhoz.
  - 3–5 nap.
- **Döntő:** az a p, ahol az egzakt megoldó elfogy, de a heurisztika még optimális. Ha ez 100 qubit fölött van, a feladat a belátható gépméretekig klasszikusan könnyű.

## 4. Tenzorhálók (MPS, χ). Szakdolgozat-léptékű.

- r = 3-on a félbevágási entrópia 1,7–1,8 bit, és p = 6–10-ig nem nő.
- p = 10-en χ = 16 0,98 (r = 3), illetve 0,95 (r = 12) hűséget ad. Ez utólagos csonkítás, nem MPS-szimuláció.
- **Első lépés:** valódi MPS p = 12–20-ra. 2–3 hét.

## 5. [Spekuláció] Ütemezési időkeret (NR sidelink, ms-ablak)

- Mi fér egy 1 ms-os döntési ablakba: 1-opt-indítások vagy QPU-lövések?
- A szabványos időzítéseket forrásból ellenőrizni kell. 1–2 nap.

**Javasolt sorrend:** az 1. és 2. pont együtt (kb. egy hét) → 3. pont → 5. pont → 4. pont a szakdolgozatra.
