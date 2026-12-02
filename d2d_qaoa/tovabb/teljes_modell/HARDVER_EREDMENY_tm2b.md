# A felhasználók hatása a KM gépi előnyére, 8 qubiten (tm2b): 15. kingstoni futás, 2 job (2026-12-01 01:51)

A „teljes modell” itt a cikk célfüggvénye és kényszerei, a projekt saját példánygenerátorával (az eltérések: `teljes_modell.md` 8. rész).

## A futás

- **Jobok:** `dc71k5anj2vs73dnkd00` (A) és `dc71k86q4uuc73acdhp0` (B), ibm_kingston, egymás után, 12 s különbséggel beküldve.
  - Jobonként 175 pub, 62 080 lövés.
  - Runtime-twirl, mérés-twirl és DD kikapcsolva; a ténylegesen beállított opciók naplózva (`csomag_tm2b\runs\submit_*`).
- **Fiók:** a felhasználó új IBM-fiókja (`uj` néven mentve; a kulcsot a session nem látta). A régi fiók 46 s-a érintetlen.
- **Kérdés:** azonos méreten (8 bináris qubit), ugyanazon a napon csökkenti-e a gépen a hagyományos felhasználók hozzáadása a KM előnyét a büntetőtagossal szemben? A 14. futás (12 qubit, kb. 850 CZ) ezt nem tudta szétválasztani a mérettől és a mélységtől.
- **Karok,** ugyanazon a 12 fizikai qubiten, példányonként váltakozó (Williams-) sorrendben, karonként 352 lövéssel:

  | csoport | kar | r | CZ | időtartam |
  |---|---|---|---|---|
  | teljes, T(2,3): 2 felhasználó + 3 pár | KM | 4 | 408 | 24,4 µs |
  | | büntetőtagos | 4 | 336 | 19,6 µs |
  | csak párok, L(4): 4 pár | KM | 3 | 282 | 13,4 µs |
  | | büntetőtagos | 6 | 444 | 18,6 µs |

  - A karokat a §8-as zajos (M1) hangolás választotta. A KM-kar a teljes modellen itt is drágább (408 vs 336 CZ), a csak párokból állón olcsóbb (282 vs 444).
  - Horgony (1013 c8) jobonként 512 lövéssel, SPAM 2 × 512.
- **Példányok:** csoportonként 86 (43 + 43 jobonként), a tm2 86 példánya és 86 friss; egyik sem futott korábban gépen.
- **QPU-idő:** 20 + 20 = 40 s (a becslés 2 × 21,5 s volt). Az új fiókon 560 s maradt; a régi fiók 46 s-a változatlan.
- **Előregisztráció:**
  - terv `9845764b…` (a friss példányok, minden friss jóslat és minden áramkör előtt);
  - jóslat `predictions_tm2b.json`, `b77c26c3…`; hashlista `902fa264…`;
  - tagek: `d2d_tm2b`, `d2d_tm2b_A` / `_B`, `psha_a_b77c26c3…`, `psha_b_…be63`;
  - a 705 hash-elt fájl a beküldés és a lekérés előtt is egyezett.
- **Kapu** (a ténylegesen futó példányokon, a gépi szórással kalibrált modellel): GO, erő 91% (M1) és 92% (alacsony forgatókönyv).
- **Ellenőrzések a beküldés előtt:** független review („beküldhető”), valódi targetes dry-run mindkét jobra (175 pub, 0 várakozás a 16 dt-s rácson kívül, 21,52 s), keretlekérdezés (600 s), tag-ellenőrzés (0 korábbi job). A beküldés után a szerveren pontosan két `d2d_tm2b` job volt.
- **Kiértékelés:** az előre rögzített `eval_tm2b.py`, változtatás nélkül. Kimenet: `csomag_tm2b\runs\eval_AB\eredmeny_tm2b.json`. A lekérések `problems` listája üres.

## Döntés (job-blokkolt Welch-próba, kétoldali, α = 5%)

| | becslés | 95% | ítélet |
|---|---|---|---|
| **I = Δ̄_L − Δ̄_T** (a KM-előny csökkenése a felhasználók hozzáadásával) | **+0,89 pont** (SE 0,53; t = 1,68; df = 166; p = 0,096) | [−0,16; +1,94] | **nincs kimutatható különbség** |

- Δ = P_KM − P_büntetőtagos, nyers P(opt), példányonként.
- „Nincs kimutatható különbség” nem jelenti, hogy nincs hatás; ekvivalenciát a próba nem vizsgál.
- Az I-t a példányonkénti értékekből függetlenül újraszámoltam (I_A = +1,32, I_B = +0,47, I = +0,89, SE = 0,53), egyezik.
- A karhozzárendelés ellenőrizve: mind a 172 párosban a mért eloszlások a helyes karhoz rendelve valószínűbbek a jóslat alatt, mint felcserélve.

## Leíró eredmények (a döntésen kívül)

| | Δ (KM − büntetőtagos) | 95% | Δ, M1-jóslat (`predictions_tm2b.json`, a 14. futás kalibrációjával) |
|---|---|---|---|
| teljes, T(2,3) | **+0,39 pont** | [−0,34; +1,12] | −0,45 pont |
| csak párok, L(4) | **+1,29 pont** | [+0,52; +2,05] | +1,53 pont |
| I = Δ_L − Δ_T | +0,89 pont | [−0,16; +1,94] | +1,98 pont (a kapu §8-as M1-e: +2,13) |

| kar | nyers P(opt) | érvényes arány | utószűrt | hardver / M1 |
|---|---|---|---|---|
| T(2,3) KM | 6,27% | 76,6% | 8,17% | 0,95 |
| T(2,3) büntetőtagos | 5,88% | 72,3% | 8,12% | 0,84 |
| L(4) KM | 7,38% | 76,3% | 9,69% | 0,91 |
| L(4) büntetőtagos | 6,09% | 71,0% | 8,58% | 0,93 |

- **A csak párokból álló modellen a KM-előny megismétlődött:** +1,29 pont, a 12–13. futás +1,50…+1,80 pontjával összefér (más példányok, más nap; összevonás nincs).
- **A teljes modellen 8 qubiten a KM nem rosszabb:** +0,39 pont, a CI a 0-t tartalmazza. Az M1 itt a büntetőtagost tette előre (−0,45 pont); a mért Δ_T ettől kb. 0,8 ponttal pozitívabb.
- **A hardver/M1 arány** (bootstrap 95% a példányokon): teljes KM 0,95 [0,90; 1,02], teljes büntetőtagos 0,84 [0,77; 0,91], csak párok KM 0,91 [0,86; 0,97], csak párok büntetőtagos 0,93 [0,86; 1,00]. Mind a korábbi 0,82–0,93-as sáv körül van; a 14. futás 0,68-as KM-értékéhez hasonló kilógás nincs.
- **Ideális P(opt) és hardver/ideális:** teljes KM 16,0% / 0,39, teljes büntetőtagos 12,6% / 0,47, csak párok KM 14,4% / 0,51, csak párok büntetőtagos 13,6% / 0,45.
  - A teljes modellen a KM-kar a drágább (408 vs 336 CZ), és a gépen arányosan többet is veszít; nem rosszabb, mert az ideális P(opt)-ja jóval magasabb (16,0% vs 12,6%). Itt tehát nem a CZ-gazdaságosság, hanem az ideális minőség tartja a KM-et.
  - A CZ-túlélési görbe (ideális × 0,64·0,9989^CZ) a négy kar szintjét kb. ±0,8 ponton belül adja (jósolt 6,54 / 5,55 / 6,73 / 5,33%, mért 6,27 / 5,88 / 7,38 / 6,09%); a görbe szerinti Δ_T +0,99, Δ_L +1,40 pont.
- **Horgony:** 9,77% (A) és 8,98% (B). A korábbi mért értékek 10,1–14,3% voltak (a 14. futásban 14,26%); a mai a legalacsonyabb eddig. A 14. és a 15. futás tehát a rövid referencia-áramkörön is eltérő gépállapotot mutat.
- **A megvalósult SE (0,53 pont) kisebb a tervezettnél (0,64);** a null eredmény tehát nem a zaj miatt jött, hanem mert a hatás kisebb, mint amit az M1 jósolt.
- **A két job közötti eltérés** (I_A − I_B = +0,85 pont [−1,26; +2,95]) nem kimutatható.

## Mit jelent

1. **8 qubiten a felhasználók hozzáadásának hatása a KM-előnyre nem mutatható ki.** A pontbecslés (+0,89 pont) a csökkenés irányába mutat, de a CI a 0-t is tartalmazza. A zajmodell kb. +2,0 pontos hatást várt (a csomag jóslata +1,98, a kapué +2,13); a mért hatás ennél kisebb, a CI felső határa (+1,94) éppen alatta van.
2. **A 14. futás fordulása 8 qubiten, kb. 340–410 CZ-n nem ismétlődik meg a teljes modellen.** A KM/büntetőtagos arány itt 1,07 (6,27% / 5,88%), a 14. futásban (12 qubit, kb. 850 CZ) 0,63 volt. Ez összefér azzal, hogy a 14. futásban a méret, illetve az áramkör hossza játszott fő szerepet, nem maga a modell. Ezt a két futás nem bizonyítja: más méret, más nap (a horgony is eltér), és a 15. futás saját kontrasztja nem szignifikáns; a CI felső határa éppen csak zárja ki a jósolt kb. +2 pontot.
3. **Az M1 Δ_T-jóslata a teljes modellen itt sem jött be, de nem úgy, mint a 14. futásban.** Jósolt −0,45 pont, mért +0,39 pont (z = 2,3 a jóslathoz képest; utólagos összevetés); a jósolt előjel nem ismétlődött meg. A terv2-féle sáv Δ_T-re [−1,14; +0,35] lenne, a mért érték a szélén van. A karok hardver/M1 aránya viszont a szokásos sávban van (0,95 és 0,84), tehát ez kb. 0,8 pontos tévedés a két kar között, nem a 14. futás 0,68-as KM-kilógásához hasonló hiba. A csak párokból álló modellen az M1 jól adta (+1,53 jósolt, +1,29 mért).
4. **Kvantumelőnyt ez nem jelent.** Ezen a méreten a klasszikus módszerek minden példányt megoldanak.

## Korlátok

- Egy nap, egy gép, két job; egy-egy méret és mélység karonként; a karokat az M1 választotta, amely a teljes modellen mindkét futásban tévedett.
- A teljes és a csak párokból álló modell karjai különböző CZ-számúak és elrendezésűek; a kölcsönhatás ezeket is tartalmazza.
- A KM-kar a teljes modellen drágább (408 vs 336 CZ); a Δ_T tehát nem azonos költségű karokat hasonlít össze.
- A példány-populáció egy generátor egy családja (a cikkétől eltérő generátor).
- A sorrend helyi fájlidőkön és hasheken alapul, külső időbélyeg nincs.
- A review nem blokkoló megjegyzései: a `max_execution_time` 64 s volt (a tényleges 20 s); a szerveroldali tagellenőrzés csak az adott fiók jobjait látja; az „ugyanazon a napon” feltételt a kód nem kényszeríti ki (itt 12 s különbséggel mentek be).

## A beszámolóba

Azonos méreten (8 bináris qubit) egy előregisztrált, két jobos gépi kísérletben (15. kingstoni futás, 4 × 86 példány) a hagyományos felhasználók hozzáadásának hatása a KM-előnyre nem volt kimutatható: I = +0,89 pont [−0,16; +1,94]. A csak párokból álló modellen a KM-előny megismétlődött (+1,29 pont [+0,52; +2,05]), a teljes modellen a KM nem volt rosszabb (+0,39 pont [−0,34; +1,12]). A 14. futás 12 qubites, kb. 850 CZ-s fordulása tehát 8 qubiten nem ismétlődött meg; ez összefér azzal, hogy ott a méret vagy az áramkör hossza dominált, de ezt két futás nem bizonyítja.
