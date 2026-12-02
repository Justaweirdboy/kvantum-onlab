# OQ1: előre rögzített jóslat az IonQ Forte-1 próbához (2026-11-20, beküldés előtt)

Ezt a fájlt a beküldés előtt írtam. A `run_openquantum_ionq.py --submit` kiírja és a `submission.json`-ba menti az SHA-256 hash-ét, a `--fetch` pedig ellenőrzi, hogy azóta nem változott.

## Mi fut

- **Gép:** IonQ Forte-1 (Open Quantum, Public Compute, Standard sor).
- **Áramkörök:** a 3. kingstoni futás (`results_hw3`, `J4_notwirl12`) két áramköre változatlan szögekkel, az 1013-as példányon:
  - `w_only_r0_seed1013`: csak W-előkészítés;
  - `cp_seq_r3_seed1013`: KM r = 3.
- **Beküldés:** a két áramkör két külön lépésben megy (előbb a KM r = 3, aztán a csak W), a kiértékelés közös: `--fetch <dir1> <dir2>`.
- **Mintaszám:** áramkörönként 500 alatt, mert a Forte-1 job-sémájában nincs debiasing-kapcsoló, és az IonQ 500 mintától alapból bekapcsolja.
  - A keret 25 Spark-kredit (az `--inspect` szerint), egy 499 mintás job ára 25 kredit (az árajánlat szerint).
  - Ezért vagy csak a KM r = 3 megy 499 mintával, vagy a KM r = 3 300 és a csak W 200 mintával.
  - A ténylegesen használt mintaszám a `submission.json`-ba kerül; a P1 és P2 a mért mintaszám binomiális hibájával számol.
- **Hibacsökkentés:** nincs.
- **Fordítás:** `optimization_level=3`, rögzített elrendezéssel: a 0–11. logikai qubit a 0–11. fizikai qubitre kerül, és oda is mérünk. A szkript két utat próbál (teljes célgép / natív ZZ-kapuk) × 6 fordítómagot, és a legkevesebb kétqubites kapuval járót küldi be; vagy kényszerített úton fut (`--route cx`: N = 160 -> 49,6%, `--route zz`: N = 124 -> 57,3%). A ténylegesen használt út a `submission.json`-ba kerül.
  - A beküldött kétqubites kapuszám (N) a `submission.json`-ba kerül.
  - Ez a kliensoldali szám; az IonQ fordítója újrafordíthatja.

## A modell (ugyanaz, mint a `hw_alternativak.md` 2. részében)

**Érvényes arány ≈ (1 − ε_ki)^12 · (1 − ε_2q)^N**, ahol ε_2q = 0,4% és ε_ki = 0,5%. Mindkettő az IonQ saját Forte-oldaláról való (ionq.com/quantum-systems/forte, megnézve 2026-11-20).

| Áramkör | N natív ZZ-vel | jóslat | N CX-bázisban | jóslat |
|---|---|---|---|---|
| csak W | 16 | 88,3% | 16 | 88,3% |
| KM r = 3 | 124 | 57,3% | 160 | 49,6% |

**A jóslat a ténylegesen beküldött N-nel számolt érték.**

## Kingstoni viszonyítás (ugyanaz az áramkör és példány)

ibm_kingston, 2026-11-19 16:30, twirling és DD nélkül, 2048 minta:

| Áramkör | érvényes | nyers P(opt) | utószűrt P(opt) |
|---|---|---|---|
| csak W | 78,2% (± 0,9) | – | – |
| KM r = 3 | 38,7% (± 1,1) | 6,15% (± 0,53) | 15,9% (± 1,3) |

A KM r = 3 ideális P(opt)-ja 18,35%.

## Döntési szabályok

- **P1, jobb-e a kingstonnál:** a KM r = 3 érvényes arányának különbsége d = v_ion − v_kingston, a hibája s = √(se_ion² + se_kingston²).
  - Ha d > 2s, akkor **jobb**.
  - Ha d < −2s, akkor **rosszabb**.
  - Egyébként **nem dönthető el**.
- **P2, a modell:** mindkét áramkörre |v_ion − jóslat| ≤ 2·se_ion + 5 pont.
  - Az 5 pont a modell saját bizonytalansága; az IBM-en 4 ponton belül volt.
  - Ha bármelyik áramkör kívül esik, a modell erre a gépre **elbukik**.
- **A nyers P(opt)-ra nincs döntés.** 500 mintánál a hibája kb. 1,3 pont, ebből a 6,25%-os alapvonal átlépése nem dönthető el. Csak kiírom.
