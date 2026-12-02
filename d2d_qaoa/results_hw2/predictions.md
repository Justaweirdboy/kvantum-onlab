# Jóslatok a második hardveres futásra (ibm_kingston)

- **Készült:** 2026-11-18 18:22:54 +0100 (UTC: 2026-11-18T17:22:54Z), a második futás **előtt**. Semmi nem lett beküldve.
- **`predictions.json` SHA-256:** `d2ef109b7d22914a1f6e784eb5444e7029f2c89dfde1fc766729ec94e9283a33`
- **`d2d_noise_model.py` SHA-256:** `d5d4402cb1cfb07a4da55d5a8b36b40bd83fa749f0994bb0536de3fe21902ffd` (az illesztési protokoll kódja; a futás után ugyanez fut le újra)
- **`hw/package_meta.json` SHA-256:** `9756b97616f9872c0e107686d1024bcecfb7e8fa8b69253bdb951f7f6bf3eb8f`
- A fájl időbélyege önmagában nem bizonyíték. Ha számít, hogy a jóslat tényleg a futás előtt készült, a fenti hash-t a beküldés előtt érdemes elküldeni valakinek vagy commitolni.
- Ellenőrzés a futás után: `python results_hw2/compare_hw2.py` (a hash-t is ellenőrzi).

## A modellek

N az áramkör CZ-kapuinak száma, „érvényes” az a minta, amelyben minden regiszter egy-forró.

- **M1, kétrátás modell** (az `exp4_leak_model.py` modellje, változatlanul): érvényes = A·exp(−e_szivárgás·N); P(opt | érvényes) = f·P_ideális + (1−f)·P_egyenletes, f = exp(−e_belső·N). Három szám.
- **M2, változat** (itt került be, mert az M1 az első futás két kihagyott adatán elbukik, lásd lent): a szivárgás két rátára bontva (e_nc: a W-előkészítés és a keverő CZ-kapui, e_c: a költségréteg és az útválasztás CZ-kapui), és a „belső” hiba nem egyenletes szétkenés, hanem regiszterenként független újrasorsolás q = 1 − exp(−e_lok·N/p) valószínűséggel. Négy szám.
- **Büntetőtagos QAOA:** nincs egy-forró védelem, a szivárgási kép nem érvényes rá. Két empirikus ráta egyetlen pontra (r = 6) illesztve; **minden büntetőtagos jóslat modellen kívüli**.
- **Aer:** zajszimuláció az első futás jobjához mentett kalibrációból (a bejegyzések nagy része 2026-11-12-i). Az első futáson a rés felét zárta, és **felülbecsülte** az érvényes arányt; DD-re és twirlingre nincs érdemi jóslata.

**Illesztési protokoll** (DD nélkül és DD-vel külön, mindkettő az első futás saját jobjából):

| Modell | Amire illesztve | Kihagyva (ellenőrzésre) |
|---|---|---|
| M1 | csak W, KM r = 3 érvényes aránya → A, e_szivárgás; KM r = 3 utószűrt P(opt) → e_belső | KM r = 4, γ = 0, fordított előjel |
| M2 | csak W, γ = 0, KM r = 3 érvényes aránya → A, e_nc, e_c; KM r = 3 utószűrt P(opt) → e_lok | KM r = 4, fordított előjel; γ = 0 utószűrt |
| Büntetőtagos | büntetőtagos r = 6 (érvényes és nyers P(opt)) | nincs mit kihagyni |

Illesztett paraméterek (95%-os bootstrap intervallum: 5 példány visszatevéses újramintázása + mintavételi zaj):

| Paraméter | DD nélkül | DD-vel (XpXm) |
|---|---|---|
| M1: A | 0,804 [0,790; 0,818] | 0,798 [0,781; 0,815] |
| M1: e_szivárgás, %/CZ | 0,283 [0,271; 0,297] | 0,308 [0,293; 0,323] |
| M1: e_belső, %/CZ | 0,102 [0,070; 0,138] | 0,124 [0,083; 0,179] |
| M2: A | 0,852 [0,809; 0,895] | 0,899 [0,865; 0,941] |
| M2: e_nc, %/CZ | 0,428 [0,332; 0,540] | 0,605 [0,538; 0,692] |
| M2: e_c, %/CZ | 0,220 [0,176; 0,253] | 0,176 [0,141; 0,211] |
| M2: e_lok, %/CZ | 0,163 [0,106; 0,223] | 0,190 [0,132; 0,263] |
| büntetőtagos: e_érvényes, %/CZ | 0,236 [0,221; 0,251] | 0,262 [0,250; 0,271] |
| büntetőtagos: e_opt, %/CZ | 0,326 [0,268; 0,385] | 0,372 [0,318; 0,421] |

## Hogyan teljesítettek a modellek az első futás kihagyott adatain

Mért érték / jóslat [95%-os intervallum], %-ban; **KINT** = a mért érték az intervallumon kívül van.

**DD nélkül:**

| Modell | Konfiguráció | Szerep | Érvényes | P(opt) utószűrve |
|---|---|---|---|---|
| M1 | KM r = 4 | kihagyott | 19,3 / 18,3 [17,0; 19,5] | 11,72 / 11,95 [9,75; 14,52] |
| M1 | γ = 0 r = 1 | kihagyott | 61,5 / 64,8 [63,5; 66,1] **KINT** | 2,04 / 1,66 [1,38; 1,96] **KINT** |
| M1 | fordított előjel r = 3 | kihagyott | 26,7 / 26,4 [24,9; 27,8] | 0,00 / 0,45 [0,22; 0,73] **KINT** |
| M2 | KM r = 4 | kihagyott | 19,3 / 18,5 [17,3; 19,5] | 11,72 / 11,72 [9,44; 14,41] |
| M2 | γ = 0 r = 1 | érvényes: illesztett, utószűrt: kihagyott | 61,5 / 61,5 [59,2; 63,5] (illesztett) | 2,04 / 1,69 [1,37; 2,03] **KINT** |
| M2 | fordított előjel r = 3 | kihagyott | 26,7 / 26,4 [25,0; 27,7] | 0,00 / 0,11 [0,00; 0,25] |

- M1: a kihagyott (konfiguráció, mennyiség) párokból 3 van kint a 6-ból/-ből.
- M2: a kihagyott (konfiguráció, mennyiség) párokból 1 van kint a 5-ból/-ből.

**DD-vel:**

| Modell | Konfiguráció | Szerep | Érvényes | P(opt) utószűrve |
|---|---|---|---|---|
| M1 | KM r = 4 | kihagyott | 15,9 / 16,0 [14,8; 17,3] | 10,87 / 10,77 [8,00; 13,81] |
| M1 | γ = 0 r = 1 | kihagyott | 56,8 / 63,2 [61,9; 64,6] **KINT** | 1,99 / 1,66 [1,33; 1,98] **KINT** |
| M1 | fordított előjel r = 3 | kihagyott | 25,3 / 23,8 [22,5; 25,2] **KINT** | 0,12 / 0,52 [0,25; 0,88] **KINT** |
| M2 | KM r = 4 | kihagyott | 15,9 / 16,3 [15,0; 17,5] | 10,87 / 10,85 [8,55; 13,86] |
| M2 | γ = 0 r = 1 | érvényes: illesztett, utószűrt: kihagyott | 56,8 / 56,8 [55,2; 58,4] (illesztett) | 1,99 / 1,69 [1,37; 2,02] |
| M2 | fordított előjel r = 3 | kihagyott | 25,3 / 23,8 [22,5; 25,2] **KINT** | 0,12 / 0,12 [0,00; 0,29] |

- M1: a kihagyott (konfiguráció, mennyiség) párokból 4 van kint a 6-ból/-ből.
- M2: a kihagyott (konfiguráció, mennyiség) párokból 1 van kint a 5-ból/-ből.

**Amit ez mutat:**
- **A KM r = 4-et mindkét modell eltalálja,** érvényes arányban és utószűrt P(opt)-ban is, mindkét jobban.
- **Az M1 a lent rögzített szabály szerint már az első futáson megbukik** (2-nél több kihagyott pár van kint). DD nélkül: 3 / 6 (γ = 0 r = 1 (érvényes), γ = 0 r = 1 (utószűrt), fordított előjel r = 3 (utószűrt)); DD-vel: 4 / 6 (γ = 0 r = 1 (érvényes), γ = 0 r = 1 (utószűrt), fordított előjel r = 3 (érvényes), fordított előjel r = 3 (utószűrt)). A γ = 0 kontroll érvényes arányát felülbecsüli, a fordított előjelű áramkör utószűrt P(opt)-jára pedig túl nagy értéket ad: az érvényes altéren belüli hiba nem egyenletes szétkenés. A KM-rámpa áramköreire (r = 3, 4) viszont jól működik.
- **Az M2-nél egy-egy pár van kint.** DD nélkül: 1 / 5 (γ = 0 r = 1 (utószűrt)); DD-vel: 1 / 5 (fordított előjel r = 3 (érvényes)). A γ = 0 érvényes arányát az M2 illesztésre használja, így ott nincs próbája.
- **Az M2-t az első futás adatainak ismeretében írtam fel,** ezért az első futáson mért egyezése nem független megerősítés. Az igazi próbája a második futás.
- **A γ = 0 utószűrt P(opt)-ja mindkét modellnél a jóslat fölött van** (kb. 2,0% a jósolt 1,7% helyett); ezt egyik modell sem magyarázza.

## Jóslatok a csomag áramköreire

Minden cella: jóslat [95%-os intervallum], %-ban, a konfiguráció példányaira átlagolva. Az intervallum a paraméterek bizonytalanságát és az új mérés mintavételi zaját tartalmazza, a napok közti kalibrációs driftet **nem**. Az Aer-oszlop intervalluma csak mintavételi zaj. Az áramkörönkénti jóslatok a `predictions.json` `circuit_level` listájában vannak.

### J1_main12 (12 qubit, DD nélkül, twirling be, 2048 minta)

| Konfiguráció | CZ | Modell | Érvényes | P(opt) nyers | P(opt) utószűrve | Státusz |
|---|---|---|---|---|---|---|
| KM r = 1 | 147 | M1 | 53,0 [51,8; 54,2] | 3,98 [3,57; 4,37] | 7,50 [6,75; 8,28] | kihagyott |
|  |  | M2 | 52,7 [51,3; 54,0] | 3,98 [3,56; 4,45] | 7,56 [6,81; 8,43] | kihagyott |
| KM r = 2 | 269 | M1 | 37,5 [36,2; 38,8] | 3,43 [2,96; 3,83] | 9,14 [7,93; 10,25] | kihagyott |
|  |  | M2 | 37,4 [36,0; 38,6] | 3,43 [3,01; 3,92] | 9,17 [8,13; 10,43] | kihagyott |
| KM r = 3 | 393 | M1 | 26,4 [24,9; 27,8] | 2,96 [2,47; 3,46] | 11,20 [9,38; 13,26] | illesztett konfiguráció ismétlése |
|  |  | M2 | 26,4 [25,0; 27,7] | 2,92 [2,44; 3,39] | 11,07 [9,32; 12,89] | illesztett konfiguráció ismétlése |
| KM r = 4 | 522 | M1 | 18,3 [17,0; 19,5] | 2,19 [1,73; 2,71] | 11,95 [9,75; 14,52] | kihagyott |
|  |  | M2 | 18,5 [17,3; 19,5] | 2,16 [1,72; 2,68] | 11,72 [9,44; 14,41] | kihagyott |
| KM r = 6 | 807 | M1 | 8,2 [7,2; 9,2] | 0,95 [0,64; 1,28] | 11,62 [8,24; 15,50] | kihagyott |
|  |  | M2 | 8,5 [7,6; 9,4] | 0,97 [0,64; 1,33] | 11,37 [8,03; 15,22] | kihagyott |
| büntetőtagos r = 3 | 338 | bünt. | 24,1 [22,8; 25,4] | 0,39 [0,26; 0,57] | 1,63 [1,07; 2,36] | modellen kívül |
| büntetőtagos r = 6 | 682 | bünt. | 15,7 [14,1; 17,1] | 0,54 [0,30; 0,82] | 3,40 [1,86; 5,49] | modellen kívül |
| csak W | 40 | M1 | 71,8 [70,2; 73,0] | 0,89 [0,69; 1,08] | 1,23 [0,97; 1,50] | illesztett konfiguráció ismétlése |
|  |  | M2 | 71,8 [70,4; 73,1] | 0,89 [0,71; 1,08] | 1,23 [0,98; 1,50] | illesztett konfiguráció ismétlése |
| γ = 0 r = 1 | 76 | M1 | 64,8 [63,5; 66,1] | 1,08 [0,89; 1,27] | 1,66 [1,38; 1,96] | kihagyott |
|  |  | M2 | 61,5 [59,2; 63,5] | 1,04 [0,85; 1,24] | 1,69 [1,37; 2,03] | illesztett konfiguráció ismétlése |
| fordított előjel r = 3 | 393 | M1 | 26,4 [24,9; 27,8] | 0,12 [0,06; 0,20] | 0,45 [0,22; 0,73] | kihagyott |
|  |  | M2 | 26,4 [25,0; 27,7] | 0,03 [0,00; 0,07] | 0,11 [0,00; 0,25] | kihagyott |
| SPAM egy-forró (0) | 0 | M1 | 80,4 [78,4; 82,6] | – | – | kihagyott |
|  |  | M2 | 85,2 [81,0; 90,1] | – | – | kihagyott |
| SPAM egy-forró (1) | 0 | M1 | 80,4 [78,4; 82,6] | – | – | kihagyott |
|  |  | M2 | 85,2 [81,0; 90,1] | – | – | kihagyott |
| SPAM egy-forró (2) | 0 | M1 | 80,4 [78,4; 82,6] | – | – | kihagyott |
|  |  | M2 | 85,2 [81,0; 90,1] | – | – | kihagyott |
| W + várakozás (r = 3 hossz) | 40 | csak T1 | 60,0 [57,8; 62,1] | – | – | modellen kívül |
|  |  | M1 = M2 | 71,8 [69,8; 73,8] | – | – | CZ-szám alapú modell: nincs változás |
| W + várakozás (r = 4 hossz) | 40 | csak T1 | 55,7 [53,5; 57,9] | – | – | modellen kívül |
|  |  | M1 = M2 | 71,8 [69,8; 73,8] | – | – | CZ-szám alapú modell: nincs változás |

### J2_A1 (12 qubit, DD nélkül, twirling be, 2048 minta)

| Konfiguráció | CZ | Modell | Érvényes | P(opt) nyers | P(opt) utószűrve | Státusz |
|---|---|---|---|---|---|---|
| KM r = 3 | 393 | M1 | 26,4 [24,9; 27,8] | 2,96 [2,47; 3,46] | 11,20 [9,38; 13,26] | illesztett konfiguráció ismétlése |
|  |  | M2 | 26,4 [25,0; 27,7] | 2,92 [2,44; 3,39] | 11,07 [9,32; 12,89] | illesztett konfiguráció ismétlése |
| csak W | 40 | M1 | 71,8 [70,2; 73,0] | 0,89 [0,69; 1,08] | 1,23 [0,97; 1,50] | illesztett konfiguráció ismétlése |
|  |  | M2 | 71,8 [70,4; 73,1] | 0,89 [0,71; 1,08] | 1,23 [0,98; 1,50] | illesztett konfiguráció ismétlése |
| γ = 0 r = 1 | 76 | M1 | 64,8 [63,5; 66,1] | 1,08 [0,89; 1,27] | 1,66 [1,38; 1,96] | kihagyott |
|  |  | M2 | 61,5 [59,2; 63,5] | 1,04 [0,85; 1,24] | 1,69 [1,37; 2,03] | illesztett konfiguráció ismétlése |

### J2_xpxm (12 qubit, DD XpXm, twirling be, 2048 minta)

Az első futás DD-s (XpXm) jobjára illesztett paraméterekkel.

| Konfiguráció | CZ | Modell | Érvényes | P(opt) nyers | P(opt) utószűrve | Státusz |
|---|---|---|---|---|---|---|
| KM r = 3 | 393 | M1 | 23,8 [22,5; 25,2] | 2,47 [2,03; 3,00] | 10,36 [8,41; 12,41] | illesztett konfiguráció ismétlése |
|  |  | M2 | 23,8 [22,5; 25,2] | 2,49 [2,01; 3,03] | 10,45 [8,45; 12,59] | illesztett konfiguráció ismétlése |
| csak W | 40 | M1 | 70,6 [69,1; 72,4] | 0,87 [0,70; 1,05] | 1,23 [1,00; 1,49] | illesztett konfiguráció ismétlése |
|  |  | M2 | 70,6 [69,1; 72,1] | 0,87 [0,69; 1,06] | 1,23 [0,98; 1,50] | illesztett konfiguráció ismétlése |
| γ = 0 r = 1 | 76 | M1 | 63,2 [61,9; 64,6] | 1,05 [0,84; 1,26] | 1,66 [1,33; 1,98] | kihagyott |
|  |  | M2 | 56,8 [55,2; 58,4] | 0,96 [0,78; 1,15] | 1,69 [1,37; 2,02] | illesztett konfiguráció ismétlése |

### J2_xy4 (12 qubit, DD XY4, twirling be, 2048 minta)

XY4-gyel nincs első futásbeli adat és Aer-megfelelő sem: **nincs jóslat**.

### J2_notwirl (12 qubit, DD nélkül, twirling ki, 2048 minta)

A modellekben nincs twirling-tag: a számok megegyeznek a twirlinges karéval. Az eltérés itt nem a modell hibája.

| Konfiguráció | CZ | Modell | Érvényes | P(opt) nyers | P(opt) utószűrve | Státusz |
|---|---|---|---|---|---|---|
| KM r = 3 | 393 | M1 | 26,4 [24,9; 27,8] | 2,96 [2,47; 3,46] | 11,20 [9,38; 13,26] | illesztett konfiguráció ismétlése |
|  |  | M2 | 26,4 [25,0; 27,7] | 2,92 [2,44; 3,39] | 11,07 [9,32; 12,89] | illesztett konfiguráció ismétlése |
| csak W | 40 | M1 | 71,8 [70,2; 73,0] | 0,89 [0,69; 1,08] | 1,23 [0,97; 1,50] | illesztett konfiguráció ismétlése |
|  |  | M2 | 71,8 [70,4; 73,1] | 0,89 [0,71; 1,08] | 1,23 [0,98; 1,50] | illesztett konfiguráció ismétlése |
| γ = 0 r = 1 | 76 | M1 | 64,8 [63,5; 66,1] | 1,08 [0,89; 1,27] | 1,66 [1,38; 1,96] | kihagyott |
|  |  | M2 | 61,5 [59,2; 63,5] | 1,04 [0,85; 1,24] | 1,69 [1,37; 2,03] | illesztett konfiguráció ismétlése |

### J2_A2 (12 qubit, DD nélkül, twirling be, 2048 minta)

| Konfiguráció | CZ | Modell | Érvényes | P(opt) nyers | P(opt) utószűrve | Státusz |
|---|---|---|---|---|---|---|
| KM r = 3 | 393 | M1 | 26,4 [24,9; 27,8] | 2,96 [2,47; 3,46] | 11,20 [9,38; 13,26] | illesztett konfiguráció ismétlése |
|  |  | M2 | 26,4 [25,0; 27,7] | 2,92 [2,44; 3,39] | 11,07 [9,32; 12,89] | illesztett konfiguráció ismétlése |
| csak W | 40 | M1 | 71,8 [70,2; 73,0] | 0,89 [0,69; 1,08] | 1,23 [0,97; 1,50] | illesztett konfiguráció ismétlése |
|  |  | M2 | 71,8 [70,4; 73,1] | 0,89 [0,71; 1,08] | 1,23 [0,98; 1,50] | illesztett konfiguráció ismétlése |
| γ = 0 r = 1 | 76 | M1 | 64,8 [63,5; 66,1] | 1,08 [0,89; 1,27] | 1,66 [1,38; 1,96] | kihagyott |
|  |  | M2 | 61,5 [59,2; 63,5] | 1,04 [0,85; 1,24] | 1,69 [1,37; 2,03] | illesztett konfiguráció ismétlése |

### J3_q15 (15 qubit, DD nélkül, twirling be, 4096 minta)

**Extrapoláció** méretben és másik régióra: A → A^(15/12), a CZ-nkénti ráták az első futás gyűrűjéé. A „kal.” sorok a rátákat a két régió kalibrációs hányadosával skálázzák.

| Konfiguráció | CZ | Modell | Érvényes | P(opt) nyers | P(opt) utószűrve | Státusz |
|---|---|---|---|---|---|---|
| KM r = 2 | 384 | M1 | 25,6 [24,4; 26,7] | 1,34 [1,14; 1,58] | 5,24 [4,47; 6,14] | extrapoláció |
|  |  | M2 | 27,1 [25,8; 28,6] | 1,52 [1,28; 1,73] | 5,59 [4,85; 6,32] | extrapoláció |
|  |  | M1 kal. | 34,2 [32,9; 35,4] | 1,93 [1,67; 2,21] | 5,63 [4,85; 6,41] | extrapoláció |
|  |  | M2 kal. | 35,8 [34,4; 37,4] | 2,12 [1,86; 2,38] | 5,91 [5,22; 6,59] | extrapoláció |
| KM r = 3 | 582 | M1 | 14,6 [13,5; 15,6] | 0,92 [0,72; 1,14] | 6,31 [5,05; 7,59] | extrapoláció |
|  |  | M2 | 16,0 [14,9; 17,4] | 1,09 [0,87; 1,33] | 6,82 [5,54; 8,23] | extrapoláció |
|  |  | M1 kal. | 22,0 [20,7; 23,2] | 1,55 [1,27; 1,84] | 7,06 [5,90; 8,37] | extrapoláció |
|  |  | M2 kal. | 23,6 [22,3; 25,2] | 1,77 [1,47; 2,09] | 7,48 [6,32; 8,76] | extrapoláció |
| fordított előjel r = 3 | 582 | M1 | 14,6 [13,5; 15,6] | 0,05 [0,02; 0,09] | 0,37 [0,13; 0,63] | extrapoláció |
|  |  | M2 | 16,0 [14,9; 17,4] | 0,01 [0,00; 0,02] | 0,06 [0,00; 0,16] | extrapoláció |
|  |  | M1 kal. | 22,0 [20,7; 23,2] | 0,07 [0,03; 0,11] | 0,31 [0,15; 0,51] | extrapoláció |
|  |  | M2 kal. | 23,6 [22,3; 25,2] | 0,01 [0,00; 0,02] | 0,04 [0,00; 0,11] | extrapoláció |
| csak W | 35 | M1 | 68,9 [67,5; 70,4] | 0,57 [0,48; 0,67] | 0,82 [0,69; 0,98] | extrapoláció |
|  |  | M2 | 70,4 [68,3; 72,3] | 0,58 [0,49; 0,70] | 0,82 [0,70; 0,98] | extrapoláció |
|  |  | M1 kal. | 74,4 [73,3; 75,6] | 0,61 [0,52; 0,73] | 0,82 [0,71; 0,97] | extrapoláció |
|  |  | M2 kal. | 75,8 [73,9; 77,5] | 0,62 [0,52; 0,74] | 0,82 [0,69; 0,98] | extrapoláció |

## Mi cáfolná a modellt

Két, előre rögzített próba. Mindkettő a **J1** (12 qubit, DD nélkül) kihagyott konfigurációit nézi: KM r = 1, 2, 4, 6, fordított előjel r = 3, γ = 0; mennyiségek: érvényes arány és utószűrt P(opt). Ez M1-nél 12 pár, M2-nél 11 (ott a γ = 0 érvényes aránya illesztett).

1. **S, szerkezeti próba (ez a fő).** A fenti protokoll változatlanul lefut a második futás saját J1 adatain (illesztés: csak W, KM r = 3, M2-nél γ = 0 is), és ebből jósol a kihagyott konfigurációkra. **A modell megbukott, ha 2-nél több pár esik a 95%-os intervallumán kívülre.** (12 független 95%-os intervallumnál 3 vagy több véletlen tévedés esélye kb. 2%.)
2. **D, napok közti próba.** Ugyanezek a párok az ebben a fájlban leírt, első futásból származó számokkal. Ha itt 2-nél több pár van kint, de az S próba átmegy, akkor a **paraméterek** változtak a két kalibrációs nap között, a modell alakja megmaradt. Ha mindkettő elbukik, a modell megbukott.

**Várakozás:** az M1 ezt a szabályt már az első futás kihagyott adatain sem teljesíti (lásd fent), ezért a második futáson is bukás várható tőle, a γ = 0 és a fordított előjelű áramkör miatt. Az érdemi kérdés az, hogy az M2 átmegy-e, és hogy a KM-rámpa új mélységein (r = 1, 2, 6) a két modell közös jóslata tartja-e magát.

**Ahol M1 és M2 mást jósol** (ezek döntenek a kettő között):
- **SPAM egy-forró szorzatállapotok** (N = 0), érvényes arány: M1 80,4 [78,4; 82,6]%, M2 85,2 [81,0; 90,1]%.
- **γ = 0**, érvényes arány: M1 64,8 [63,5; 66,1]%, M2 61,5 [59,2; 63,5]%.
- **Fordított előjel r = 3**, utószűrt P(opt): M1 0,45 [0,22; 0,73]%, M2 0,11 [0,00; 0,25]%.
- **W + várakozás** (r = 3 hosszúságig): M1 és M2 szerint nincs változás a „csak W”-hez képest (71,8 [69,8; 73,8]%); a kalibráció T1-értékeiből számolva 60,0 [57,8; 62,1]%. Ha a mért érték a T1-es becslés közelében van, a szivárgás egy részét az idő hajtja, nem a CZ-szám, és mindkét modell hiányos.

**Ami nem számít bele a próbába:** a büntetőtagos QAOA (modellen kívüli), a 15 qubites kar (extrapoláció méretben és másik régióra), a J2 karok (a DD és a twirling nincs a modellben), a SPAM- és a W + várakozás áramkörök.

## Korlátok

- **Egyetlen futásra illesztve, 5 példányon.** A bootstrap 5 példányból durva.
- **A drift nincs az intervallumokban.** Ezért van külön S és D próba.
- **A CZ-számok a FakeKingston-fordításból jönnek.** A rögzített gyűrűn az első futásban a valódi gépen ugyanezek adódtak (393 / 522 / 682); a 15 qubites régióban a valódi fordítás eltérhet.
- **A 15 qubites kar másik régión fut,** mint amire a rátákat illesztettem.
- **Az M2-t az első futás adatainak ismeretében választottam.**
