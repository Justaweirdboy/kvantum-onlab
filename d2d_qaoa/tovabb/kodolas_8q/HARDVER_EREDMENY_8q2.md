# 8 qubites kódolás új példányokon (8q2): 11. kingstoni futás (2026-11-29 21:10)

## A futás

- **Job:** `dc68dbqnj2vs73dmemlg`, ibm_kingston, egyetlen job.
  - 175 pub, 126 912 lövés.
  - Runtime-twirl, mérés-twirl és DD kikapcsolva; a ténylegesen beállított opciók naplózva.
- **Példányok:** 86 új, egyik sem futott korábban hardveren.
  - Ugyanaz a generátor és szűrő, mint az 1013/1016/1019-nél, 1065-től ID-sorrendben.
  - Feltétel: az optimum egyedi és nem utasít el, így a triviális alapvonal minden példányon pontosan 6,25%.
  - A kiválasztás nem használta a jóslatot. A reviewer saját kereséssel reprodukálta.
- **Karok:**
  - `c8_r3` (8 logikai qubit, bináris kód, KM r = 3) és `a12_r3` (12 qubites one-hot KM, r = 3), példányonként 720-720 lövés, váltakozó pubokban, ugyanazon a 12 fizikai qubiten, mint a 10. futás;
  - horgony: 1013 c8, 2048 lövés;
  - SPAM.
- **QPU-idő:** 37 s (a becslés 43,3 s volt). A keret 423 → 460 s, a 28 napos gördülő ablakból **140 s maradt**.
- **Előregisztráció:**
  - terv `566b5723…`, a kiegészítés `4b5f98c6…`;
  - jóslat: `predictions_8q2.json`, `4c14c19f…`;
  - job-tagek: `d2d_8q2`, `psha_a_4c14c19f…`, `psha_b_…7014`;
  - a 184 hash-elt fájl a beküldés és a kiértékelés előtt is egyezett.
- **Ellenőrzések a beküldés előtt:** független review („beküldhető”), valódi targetes dry-run (16 dt-s igazítás rendben), keretlekérdezés, szerveroldali tag-ellenőrzés.
- **Kiértékelés:** az előre rögzített `eval8q2.py`, változtatás nélkül.
  - Kimenet: `csomag2/runs/fetch_dc68dbqnj2vs73dmemlg/eredmeny_8q2.json`, mellette az `eval_stdout.txt`.
  - A lekérés `problems` listája üres.

## Döntések (példányszintű t-próba, df = 85, egyoldali 95%)

| Döntés | Példányátlag | Szórás | Egyoldali 95%-os határok | Ítélet |
|---|---|---|---|---|
| **D1:** a c8 nyers P(opt)-ja > 6,25% | **6,06%** | 1,75 pont | [5,75%; 6,37%] | **NEM DÖNTHETŐ** |
| **D2:** c8 − a12, párosítva, > 0 | **+1,99 pont** | 1,48 pont | [+1,73; +2,26] | **TELJESÜL**, 79/86 példányon pozitív |

**A NEM DÖNTHETŐ előre rögzített értelmezése, szó szerint:**

> „A c8 nyers P(opt)-jának példányátlaga 6,06%, az egyoldali 95%-os t-határok [5,75%; 6,37%] tartalmazzák a 6,25%-ot. Az eredmény sem azt nem igazolja, hogy a példány-populáció átlaga az alapvonal fölött van, sem azt, hogy alatta. Ugyanezen D1 alatt nincs ismétlés és nincs összevonás más futásokkal. Egy esetleges új mérés új, előre rögzített terv.”

## Leíró eredmények

| | c8_r3 (8 qubit) | a12_r3 (12 qubit) |
|---|---|---|
| nyers P(opt), példányátlag | **6,06%** (min. 2,4, medián 6,1, max. 9,7%) | 4,07% |
| az alapvonal fölötti példányok | **40/86** | 4/86 |
| érvényes arány | 67,2% | 32,3% |
| utószűrt P(opt) | 9,0% | **12,6%** |
| M1-jóslat, nyers P(opt) | 7,41% (72/86 a 6,25% fölött) | 4,37% |
| M1-jóslat, érvényes arány | 76,5% | 36,4% |
| ideális P(opt) (azonos a két karon) | 14,4% | 14,4% |

- **A horgony:** az 1013 c8 most 10,25%, a 10. futásban 10,12% volt. A különbség +0,14 ± 0,71 pont; ez a két horgonypont között nem mutat sodródást (a későbbi horgonyok, 11,33% és 11,91%, enyhe napon belüli javulással is összeférnek). [javítva 2026-11-30, a független átnézés után]
- **Modellsávok** (D3-szerűen, példányonként):
  - c8: a nyers P(opt) 55/86, az érvényes arány 46/86 példányon sávban;
  - a12: 74/86, illetve 85/86.
- **A modell a c8-at túlbecsüli:** a hardver/M1 arány 0,82 a c8-ra és 0,93 az a12-re.
- **Példányszinten a hardver és a jóslat gyengén korrelál** (r = 0,18 mindkét karon). Ennek egy része a 720 lövés zaja: kb. 0,9 pont példányonként, a példányok szórása 1,75 pont.

## Mit jelent

1. **A 10. futás 7,25%-a nem általánosít.**
   - Az új példány-populáción a 8 qubites KM átlaga 6,06%, az alapvonaltól statisztikailag nem különböztethető meg.
   - A felső határ 6,37%. Ha a populáció átlaga az alapvonal fölött van is, legfeljebb kb. 0,1 ponttal (egyoldali 95%).
   - A 10. futás átlagát az 1013-as példány vitte: most is 10,25%, a 86 új példány közül egyik sem ennyi (max. 9,7%). A kis, rögzített mintán mért eredmény tehát példányfüggő volt. A 10. futás saját korlátai ezt előre jelezték.
2. **A 8 qubites kódolás előnye a 12 qubiteshez képest robusztus:**
   - +2,0 pont nyers P(opt), kb. 1,5×;
   - 79/86 példányon pozitív;
   - az alapvonal fölötti példányok 40/86 vs 4/86.
   - Ideálisan a két áramkör azonos, így ez a kevesebb CZ és a rövidebb áramkör hardveres haszna, a választott elrendezéssel együtt.
3. **Utószűrve megfordul:** a 12 qubites 12,6% vs a 8 qubites 9,0%. Ez a 10. futás leíró megfigyelését 86 példányon megismétli. Értelmezés, nem mért mechanizmus: a one-hot kód több hibát szűr ki.
4. **A modell (M1) a sűrűbb kódot túlbecsüli**, nyersen 7,41 vs 6,06%, érvényes arányban 76,5 vs 67,2%. A 12 qubitest közel jól adja. A 30 példányos szimulációs extrapoláció (26/30 az alapvonal fölött) ezért túl optimista volt, ezt a 10. futás eredményfájlja is jelezte.
5. **Kvantumelőnyt ez nem jelent.** Ezen a méreten a kimerítő keresés, az 1-opt és az SA minden példányon megtalálja az optimumot.

## Korlátok

- Egy nap, egy gép, egy elrendezés.
- A példány-populáció egy generátor egy családja, a nem elutasító, egyedi optimumú példányokra szűkítve (109-ből 9 esett ki).
- A 720 lövés/példány kicsi. A példányonkénti értékek zajosak, az átlag és a párosított különbség viszont nem.
- A D1-et nem az erő hiánya hagyta eldöntetlenül. A határok szűkek (kb. ±0,3 pont), az átlag viszont az alapvonal közelébe esik.
- A reviewer nem blokkoló megjegyzései:
  - az eval hiányzó `problems` kulcsnál nem áll le, de itt megvolt és üres volt;
  - ismeretlen extra pubra nem áll le;
  - a t-kritikus érték scipy mellett 1,662978, a terv 1,663-at írt.
