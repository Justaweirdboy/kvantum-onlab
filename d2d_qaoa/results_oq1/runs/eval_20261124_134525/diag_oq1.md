# OQ1 közös eredmény: IonQ Forte-1 vs ibm_kingston (1013-as példány)

**Jobok:** mindkettő IonQ Forte-1, Open Quantum Public, Standard sor, a kalibrációs fájl szerint az Amazon Braketen át (2026-11-20).

| Job | Áramkör | Minta | Kétqubites kapu | Ár |
|---|---|---|---|---|
| `f78d84b9-a882-458a-921d-d4b09cf8428c` | KM r = 3 | 300 | 160 CX | 15 kredit |
| `f8c0f532-6f4a-49d2-97e5-9963c337ec51` | csak W | 200 | 16 CX | 10 kredit |

**A kiértékelés:** az előre rögzített P1/P2 az `eval_oq1.md`-ben van (a jóslatfájl hash-e egyezik). Ez a fájl diagnosztika, nem változtat rajta.

## Eredmény

| Áramkör | IonQ érvényes | jóslat (termékoldal: 2q 0,4%, SPAM 0,5%) | modell a job kalibrációjával (2q 1,01%, kiolvasás 0,4%) | kingston (twirling nélkül) |
|---|---|---|---|---|
| csak W (16 CX) | **54,5% ± 3,5** | 88,3% | 81,0% | 78,2% ± 0,9 |
| KM r = 3 (160 CX) | **24,7% ± 2,5** | 49,6% | 18,8% | 38,7% ± 1,1 |

| KM r = 3 | IonQ | kingston | ideális |
|---|---|---|---|
| nyers P(opt) | 2,33% ± 0,87 | 6,15% | 18,4% |
| utószűrt P(opt) | 9,5% | 15,9% | 18,4% |

- **P1:** rosszabb. d = −14,0 pont, 2s = 5,4 pont.
- **P2:** a modell mindkét áramkörön elbukik.

## Regiszterenkénti kép

Annak aránya, hogy pontosan egy 1-es van a regiszterben:

| | 0. | 1. | 2. | 3. |
|---|---|---|---|---|
| csak W, IonQ | 0,79 | 0,88 | 0,89 | 0,94 |
| csak W, kingston | 0,94 | 0,93 | 0,94 | 0,93 |
| KM r = 3, IonQ | 0,57 | 0,77 | 0,75 | 0,78 |
| KM r = 3, kingston | 0,77 | 0,75 | 0,77 | 0,72 |

**A 2. programqubit mindkét jobban hibás**, más-más időpontban:

| | mért P(1) | ideális P(1) |
|---|---|---|
| csak W | 0,54 | 0,33 |
| KM r = 3 | 0,53 | 0,009 |

- A többi regiszter megfelelő qubitje (5., 8., 11.) a csak W-ben rendben van (0,36 / 0,37 / 0,34).
- **Ez tehát nem az áramkör hibája.** Valószínűleg egy rossz ion vagy erős áthallás azon a helyen, ahová az IonQ a 2. programqubitet képezi (`disable_qubit_rewiring` = hamis).

**Az 1–3. regiszter a csak W-ben is gyengébb a kingstonnál** (0,88–0,94 a 0,93–0,94 helyett). A 4 CX-es regiszterenkénti előkészítés hibája tehát nagyobb, mint amit a kalibráció (2q 98,99%, kiolvasás 99,6%) indokol.

## Utólagos elemzés (2026-11-24, két független Fable-ügynök)

Minden alábbi szám utólagos, nem előre rögzített szelekció. A pre-regisztrált ítéletet (P1: rosszabb) nem változtatja meg.

**Az 1–3. regiszter együtt** (mindhárom egy-forró):

| | IonQ | kingston | különbség, 95% (bootstrap) | Fisher p |
|---|---|---|---|---|
| KM r = 3 | 139/300 = 46,3% | 46,6% | −0,3 pont [−6,2; +6,0] | 0,95 |
| csak W | 146/200 = 73,0% | 82,0% | −9,0 pont [−15,6; −2,7] | 0,003 |

- **A KM r = 3 14 pontos lemaradása teljes egészében a 0. regiszterben van.** A másik három regiszteren a két gép ±6 ponton belül megkülönböztethetetlen.
- **Az érvényes mintákon belül is ez a helyzet.** Az 1–3. regiszter optimumtalálata az érvényesek között 18,0% (IonQ) és 19,0% (kingston), ideálisan 21,8%.
- **A sekély csak W áramkör az 1–3. regiszteren is rosszabb.**
- **A szigorú utószűrt P(opt) (9,5%) torzított:** a 74 érvényes mintából 23-ban a 2. qubit 1-es, ideálisan ez 0,9%.

**A hibamodell:**
- A csak W-re illesztett, egyszerű modell a 98,99%-os kalibrációs 2q-hűséggel **mindkét áramkörön elbukik**: a csak W-t túl-, a KM-et alábecsli.
- Az adatokhoz jobban illik egy **kb. 3%-os, regiszterenként egyenetlen, előkészítés/kiolvasás jellegű hiba**, mellette **CX-enként 0,4–0,85% szivárgás**. Ez a kalibráció 1,01%-ánál kevesebb.
- Két áramkör két paraméterre ez inkább kalibráció, mint próba, és SPAM-áramkör nélkül az előkészítés és a kiolvasás nem választható szét.

**A 2. qubit:**
- Nem csak a kiolvasása rossz: a kiolvasási hibát egyedüli okként mindkét elemzés kizárta.
- A hiba a mélységgel nő (W: 20%, KM: 41% egy feltételes arányban), vagy közben elsodródott.
- A mechanizmus (ion, áthallás, útválasztás) nem azonosítható.
- Hogy rögzített rossz ion-e, nem eldönthető. A két job ugyanazt a kalibrációs pillanatképet kapta, és csak a beküldési idők ismertek.

## Következtetés

- **A pre-regisztrált ítélet marad: ezen a napon és ezen az elérési úton az IonQ rosszabb volt a kingstonnál** (KM r = 3: 24,7% vs 38,7%; csak W: 54,5% vs 78,2%).
- **A „nem jobb” szilárd, a „rosszabb r = 3-on” viszont nem.** Az utóbbi nagyrészt egyetlen hibás regiszter hatása; a másik háromban a KM r = 3 egyezik a kingstonnal.
- **Ebben a futásban a SWAP-ok hiánya nem hozott mérhető nettó előnyt.**
- **Sem a termékoldal számai (2q 0,4%, SPAM 0,5%), sem a job kalibrációja (2q 98,99%, kiolvasás 99,6%) nem írja le jól ezt az utat.**
- **Nem állítható:**
  - hogy az IonQ hibás ion nélkül hozta vagy verte volna a kingstont;
  - hogy a tényleges 2q-hiba kb. 1%;
  - hogy a 2. qubitnek csak a kiolvasása rossz;
  - bármi a Forte-1-ről általában, más mélységről vagy a skálázásról.
- **Korlátok:** egy példány, egy nap, 300 + 200 minta, ismeretlen ion-kiosztás, nincs SPAM-áramkör.
- **Az elkülönítő ismétlés:**
  - Javasolt: csak W bájtra azonos ismétlése 100 mintával (5 kredit), utána KM r = 3 204 mintával (10 kredit).
  - Várható érvényes arány: 33–39%. Ez a P1 szerint „nem dönthető el” lenne a 38,7%-kal szemben; egy 3 pontos különbség feloldásához kb. 2 200 minta kellene.
  - A `disable_qubit_rewiring` IonQ-n nem dokumentált (a Braket csak Rigettire írja), erre nem érdemes építeni.
