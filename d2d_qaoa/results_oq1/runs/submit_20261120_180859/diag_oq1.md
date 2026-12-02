# OQ1, 1. lépés: diagnosztika (KM r = 3, IonQ Forte-1, 2026-11-20)

> **Javítva 2026-11-24:** a lenti „tényleges ~1%-os 2q-hiba” értelmezést a közös utólagos elemzés nem igazolta. Az adatokhoz egy kb. 3%-os előkészítés/kiolvasás jellegű hiba, CX-enként 0,4–0,85% szivárgás és egy hibás pozíció illik. Az 1–3. regiszteren a KM r = 3 egyezik a kingstonnal. Lásd `../eval_20261124_134525/diag_oq1.md`.

A job utólagos elemzése. Az előre rögzített P1/P2 kiértékelés az `eval_oq1.md`-ben van; ez a fájl nem változtat rajta.

## A futás

- **Job:** `f78d84b9-a882-458a-921d-d4b09cf8428c`, Public + Standard, 15 kredit.
- **Áramkör:** KM r = 3, 1013-as példány, CX-út, 160 kétqubites és 385 egyqubites kapu, 300 minta.
- **Hogyan futott:** a job kalibrációs fájlja szerint az Amazon Braketen át (`aws:ionq:qpu:forte-1`, `source: aws-braket`).
- **Feldolgozás:**
  - A feltöltött bájtok azonosak a `preflight_20261120_180316` futáséval, amely a szimulátoron PASS volt.
  - A szerver csak a `cx` → `cnot` átnevezést végezte.
  - A bitsorrend helyes: fordított sorrenddel a P(opt) 0%.

## Eredmény (300 minta)

| | IonQ Forte-1 | ibm_kingston (ugyanaz a példány, twirling nélkül) | ideális |
|---|---|---|---|
| érvényes | 24,7% ± 2,5 | 38,7% ± 1,1 | 100% |
| nyers P(opt) | 2,33% ± 0,87 | 6,15% | 18,4% |
| utószűrt P(opt) | 9,5% | 15,9% | 18,4% |

## Miért tévedett a jóslat

**A job saját kalibrációja (2026-11-19, Braket):**
- 2q-hűség 98,99% (RB); az IonQ termékoldalán 99,6% szerepel;
- kiolvasási hűség 99,6%;
- 1q-hűség 99,99%;
- T1 100 s, T2 1 s;
- kapuidő: 2q 0,97 ms, 1q 0,13 ms.

| N (2q) | modell a termékoldal számaival (0,4% / 0,5%) | modell a job kalibrációjával (1,01% / 0,4%) |
|---|---|---|
| 160 (beküldött CX-út) | 49,6% | **18,8%** |
| 124 (natív ZZ-út) | 57,3% | 27,1% |
| 16 (csak W) | 88,3% | 81,0% |

- **A mért 24,7% a kalibrációs modell (18,8%) és a termékoldalas modell (49,6%) között van, a kalibrációshoz jóval közelebb.** A mért érvényes arányból visszaszámolt hatékony 2q-hiba 0,84%.
- **Kalibrációs számokkal már a beküldés előtt sem lett volna jobb.** A `hw_alternativak.md` szerinti break-even 0,73% (natív ZZ) és 0,60% (CX), a kalibráció 1,01%-a mindkettő fölött van.

## Qubitenkénti kép

A P(1) mért és ideális értéke:

| qubit | 0 | 1 | **2** | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| IonQ | 0,397 | 0,467 | **0,527** | 0,503 | 0,417 | 0,277 | 0,380 | 0,457 | 0,267 | 0,357 | 0,550 | 0,123 |
| ideális | 0,482 | 0,509 | **0,009** | 0,463 | 0,404 | 0,133 | 0,357 | 0,458 | 0,185 | 0,446 | 0,544 | 0,010 |

Regiszterenként annak aránya, hogy pontosan egy 1-es van benne:

| | 0. | 1. | 2. | 3. |
|---|---|---|---|---|
| IonQ | 0,573 | 0,773 | 0,750 | 0,780 |
| kingston | 0,768 | 0,752 | 0,771 | 0,719 |

- **A 2. qubit gyakorlatilag véletlen:** ideálisan 0,9%-ban 1-es, itt 52,7%-ban. Ez egymagában lehúzza a 0. regisztert, a két egyessel mért minták aránya ott 31%.
- **Valószínű ok:** egy rossz ion vagy erős áthallás azon a fizikai qubiten. A `disable_qubit_rewiring` hamis volt, tehát az IonQ maga választotta a fizikai ionokat; hogy melyiket, a kimenet nem mutatja.
- **A többi regiszter harmadik qubitje is túl gyakran 1-es** (5., 8., 11. qubit: +14, +8, +11 pont).
- **Az 1–3. regiszter kb. a kingstoni szinten van.** Ha a 0. regiszter is ilyen lenne, az érvényes arány kb. 35% lenne, ami még mindig a kingstoni 38,7% alatt van.

## Következtetés

- **Ezen a futáson az IonQ Forte-1 (Braketen át, Public) rosszabb volt a kingstonnál.** A pre-regisztrált P1 eredménye: rosszabb.
- **A SWAP-ok hiánya nem ellensúlyozta a ~1%-os tényleges 2q-hibát és egy hibás qubitet.**
- **A termékoldal 99,6%-a erre az útra nem érvényes.** A beküldés előtt a gép kalibrációját kellett volna használni a jósláshoz.
- **Egyetlen, 300 mintás futás.** A 2. qubit hibája lehet aznapi ion-kiosztás eredménye.
