# Jóslat és mérés összevetése – második hardveres futás

- **Futás:** `selftest_20261118_181747`, gép: fake_kingston, karok: J1_main12, J2_A1, J2_A2, J2_notwirl, J2_xpxm, J2_xy4, J3_q15.
- **Ez HELYI SZIMULÁCIÓ (FakeKingston zajmodell), nem a valódi gép.** A DD és a twirling nincs szimulálva. A jóslatok a valódi gép első futására illesztett számok, ezért az alábbi eltérések itt csak a szkript működését mutatják, a modellről semmit nem mondanak.
- **`predictions.json` SHA-256:** `d2ef109b7d22914a1f6e784eb5444e7029f2c89dfde1fc766729ec94e9283a33` – a `predictions.md`-ben rögzített hash-sel **egyezik**.
- A jóslat időbélyege (UTC): 2026-11-18T17:22:54Z; a beküldésé: 2026-11-18T17:19:55Z – **a jóslat NEM korábbi a futásnál!**
- **Figyelem:** a `d2d_noise_model.py` megváltozott a jóslatok készítése óta; az S próba így nem a rögzített protokollal fut.

- **A beküldött áramkörök CZ-száma 8 esetben eltér a csomagbelitől** (amivel a jóslat számolt), pl. cp_seq_r3_seed1013: 393 → 396; cp_seq_r4_seed1013: 522 → 533; cp_seq_r3_seed1013: 393 → 396; cp_seq_r3_seed1013: 393 → 396. Az S próba a beküldött CZ-számokkal számol, a D próba nem.

## D próba: a futás előtt leírt jóslatok

Mért érték (zárójelben a binomiális SE) és jóslat [95%-os intervallum], %-ban. **KINT** = a mért érték az intervallumon kívül.

### J1_main12

| Konfiguráció | Mennyiség | Mért | M1 | M2 | bünt. | M1 kal. | M2 kal. | csak T1 | M1 = M2 | Aer |
|---|---|---|---|---|---|---|---|---|---|---|
| KM r = 1 | érvényes | 52,34 (3,12) | 53,01 [51,82; 54,18] | 52,65 [51,25; 53,98] |  |  |  |  |  |  |
|  | P(opt) nyers | 6,64 (1,56) | 3,98 [3,57; 4,37] **KINT** | 3,98 [3,56; 4,45] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 12,69 (2,88) | 7,50 [6,75; 8,28] **KINT** | 7,56 [6,81; 8,43] **KINT** |  |  |  |  |  |  |
| KM r = 3 | érvényes | 33,98 (2,96) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 3,91 (1,21) | 2,96 [2,47; 3,46] **KINT** | 2,92 [2,44; 3,39] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 11,49 (3,42) | 11,20 [9,38; 13,26] | 11,07 [9,32; 12,89] |  |  |  |  |  |  |
| KM r = 4 | érvényes | 28,12 (2,81) | 18,32 [16,95; 19,53] **KINT** | 18,46 [17,29; 19,51] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 5,86 (1,47) | 2,19 [1,73; 2,71] **KINT** | 2,16 [1,72; 2,68] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 20,83 (4,79) | 11,95 [9,75; 14,52] **KINT** | 11,72 [9,44; 14,41] **KINT** |  |  |  |  |  |  |
| csak W | érvényes | 63,28 (3,01) | 71,78 [70,22; 72,98] **KINT** | 71,78 [70,44; 73,10] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 0,78 (0,55) | 0,89 [0,69; 1,08] | 0,89 [0,71; 1,08] |  |  |  |  |  |  |
|  | P(opt) utószűrve | 1,23 (0,87) | 1,23 [0,97; 1,50] | 1,23 [0,98; 1,50] |  |  |  |  |  |  |
| γ = 0 r = 1 | érvényes | 57,03 (3,09) | 64,82 [63,48; 66,06] **KINT** | 61,53 [59,17; 63,51] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 0,78 (0,55) | 1,08 [0,89; 1,27] **KINT** | 1,04 [0,85; 1,24] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 1,37 (0,96) | 1,66 [1,38; 1,96] **KINT** | 1,69 [1,37; 2,03] **KINT** |  |  |  |  |  |  |
| SPAM egy-forró (0) | érvényes | 68,36 (2,91) | 80,39 [78,42; 82,62] **KINT** | 85,17 [80,98; 90,07] **KINT** |  |  |  |  |  |  |
| SPAM egy-forró (1) | érvényes | 62,89 (3,02) | 80,39 [78,42; 82,62] **KINT** | 85,17 [80,98; 90,07] **KINT** |  |  |  |  |  |  |
| SPAM egy-forró (2) | érvényes | 68,75 (2,90) | 80,39 [78,42; 82,62] **KINT** | 85,17 [80,98; 90,07] **KINT** |  |  |  |  |  |  |
| W + várakozás (r = 3 hossz) | érvényes | 62,89 (3,02) |  |  |  |  |  | 59,96 [57,79; 62,13] **KINT** | 71,78 [69,79; 73,77] **KINT** |  |
| W + várakozás (r = 4 hossz) | érvényes | 60,94 (3,05) |  |  |  |  |  | 55,70 [53,51; 57,90] **KINT** | 71,78 [69,79; 73,77] **KINT** |  |

### J2_A1

| Konfiguráció | Mennyiség | Mért | M1 | M2 | bünt. | M1 kal. | M2 kal. | csak T1 | M1 = M2 | Aer |
|---|---|---|---|---|---|---|---|---|---|---|
| KM r = 3 | érvényes | 32,81 (2,93) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 5,08 (1,37) | 2,96 [2,47; 3,46] **KINT** | 2,92 [2,44; 3,39] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 15,48 (3,95) | 11,20 [9,38; 13,26] **KINT** | 11,07 [9,32; 12,89] **KINT** |  |  |  |  |  |  |
| csak W | érvényes | 63,28 (3,01) | 71,78 [70,22; 72,98] **KINT** | 71,78 [70,44; 73,10] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 0,39 (0,39) | 0,89 [0,69; 1,08] **KINT** | 0,89 [0,71; 1,08] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 0,62 (0,62) | 1,23 [0,97; 1,50] **KINT** | 1,23 [0,98; 1,50] **KINT** |  |  |  |  |  |  |
| γ = 0 r = 1 | érvényes | 54,69 (3,11) | 64,82 [63,48; 66,06] **KINT** | 61,53 [59,17; 63,51] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 2,34 (0,95) | 1,08 [0,89; 1,27] **KINT** | 1,04 [0,85; 1,24] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 4,29 (1,71) | 1,66 [1,38; 1,96] **KINT** | 1,69 [1,37; 2,03] **KINT** |  |  |  |  |  |  |

### J2_A2

| Konfiguráció | Mennyiség | Mért | M1 | M2 | bünt. | M1 kal. | M2 kal. | csak T1 | M1 = M2 | Aer |
|---|---|---|---|---|---|---|---|---|---|---|
| KM r = 3 | érvényes | 35,55 (2,99) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 6,25 (1,51) | 2,96 [2,47; 3,46] **KINT** | 2,92 [2,44; 3,39] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 17,58 (3,99) | 11,20 [9,38; 13,26] **KINT** | 11,07 [9,32; 12,89] **KINT** |  |  |  |  |  |  |
| csak W | érvényes | 58,98 (3,07) | 71,78 [70,22; 72,98] **KINT** | 71,78 [70,44; 73,10] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 0,39 (0,39) | 0,89 [0,69; 1,08] **KINT** | 0,89 [0,71; 1,08] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 0,66 (0,66) | 1,23 [0,97; 1,50] **KINT** | 1,23 [0,98; 1,50] **KINT** |  |  |  |  |  |  |
| γ = 0 r = 1 | érvényes | 57,03 (3,09) | 64,82 [63,48; 66,06] **KINT** | 61,53 [59,17; 63,51] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 2,73 (1,02) | 1,08 [0,89; 1,27] **KINT** | 1,04 [0,85; 1,24] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 4,79 (1,77) | 1,66 [1,38; 1,96] **KINT** | 1,69 [1,37; 2,03] **KINT** |  |  |  |  |  |  |

### J2_notwirl

| Konfiguráció | Mennyiség | Mért | M1 | M2 | bünt. | M1 kal. | M2 kal. | csak T1 | M1 = M2 | Aer |
|---|---|---|---|---|---|---|---|---|---|---|
| KM r = 3 | érvényes | 41,02 (3,07) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 5,47 (1,42) | 2,96 [2,47; 3,46] **KINT** | 2,92 [2,44; 3,39] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 13,33 (3,32) | 11,20 [9,38; 13,26] **KINT** | 11,07 [9,32; 12,89] **KINT** |  |  |  |  |  |  |
| csak W | érvényes | 61,72 (3,04) | 71,78 [70,22; 72,98] **KINT** | 71,78 [70,44; 73,10] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 0,78 (0,55) | 0,89 [0,69; 1,08] | 0,89 [0,71; 1,08] |  |  |  |  |  |  |
|  | P(opt) utószűrve | 1,27 (0,89) | 1,23 [0,97; 1,50] | 1,23 [0,98; 1,50] |  |  |  |  |  |  |
| γ = 0 r = 1 | érvényes | 57,42 (3,09) | 64,82 [63,48; 66,06] **KINT** | 61,53 [59,17; 63,51] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 1,17 (0,67) | 1,08 [0,89; 1,27] | 1,04 [0,85; 1,24] |  |  |  |  |  |  |
|  | P(opt) utószűrve | 2,04 (1,17) | 1,66 [1,38; 1,96] **KINT** | 1,69 [1,37; 2,03] **KINT** |  |  |  |  |  |  |

### J2_xpxm

| Konfiguráció | Mennyiség | Mért | M1 | M2 | bünt. | M1 kal. | M2 kal. | csak T1 | M1 = M2 | Aer |
|---|---|---|---|---|---|---|---|---|---|---|
| KM r = 3 | érvényes | 34,38 (2,97) | 23,84 [22,53; 25,22] **KINT** | 23,84 [22,46; 25,17] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 4,30 (1,27) | 2,47 [2,03; 3,00] **KINT** | 2,49 [2,01; 3,03] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 12,50 (3,53) | 10,36 [8,41; 12,41] **KINT** | 10,45 [8,45; 12,59] |  |  |  |  |  |  |
| csak W | érvényes | 63,67 (3,01) | 70,60 [69,07; 72,35] **KINT** | 70,60 [69,09; 72,12] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 0,78 (0,55) | 0,87 [0,70; 1,05] | 0,87 [0,69; 1,06] |  |  |  |  |  |  |
|  | P(opt) utószűrve | 1,23 (0,86) | 1,23 [1,00; 1,49] | 1,23 [0,98; 1,50] |  |  |  |  |  |  |
| γ = 0 r = 1 | érvényes | 64,06 (3,00) | 63,20 [61,94; 64,56] | 56,78 [55,20; 58,39] **KINT** |  |  |  |  |  |  |
|  | P(opt) nyers | 1,17 (0,67) | 1,05 [0,84; 1,26] | 0,96 [0,78; 1,15] **KINT** |  |  |  |  |  |  |
|  | P(opt) utószűrve | 1,83 (1,05) | 1,66 [1,33; 1,98] | 1,69 [1,37; 2,02] |  |  |  |  |  |  |

### J2_xy4

Erre a karra nincs jóslat.

| Konfiguráció | Mennyiség | Mért | M1 | M2 | bünt. | M1 kal. | M2 kal. | csak T1 | M1 = M2 | Aer |
|---|---|---|---|---|---|---|---|---|---|---|
| KM r = 3 | érvényes | 39,06 (3,05) |  |  |  |  |  |  |  |  |
|  | P(opt) nyers | 8,59 (1,75) |  |  |  |  |  |  |  |  |
|  | P(opt) utószűrve | 22,00 (4,14) |  |  |  |  |  |  |  |  |
| csak W | érvényes | 59,77 (3,06) |  |  |  |  |  |  |  |  |
|  | P(opt) nyers | 1,95 (0,86) |  |  |  |  |  |  |  |  |
|  | P(opt) utószűrve | 3,27 (1,44) |  |  |  |  |  |  |  |  |
| γ = 0 r = 1 | érvényes | 58,59 (3,08) |  |  |  |  |  |  |  |  |
|  | P(opt) nyers | 1,17 (0,67) |  |  |  |  |  |  |  |  |
|  | P(opt) utószűrve | 2,00 (1,14) |  |  |  |  |  |  |  |  |

### J3_q15

| Konfiguráció | Mennyiség | Mért | M1 | M2 | bünt. | M1 kal. | M2 kal. | csak T1 | M1 = M2 | Aer |
|---|---|---|---|---|---|---|---|---|---|---|
| KM r = 2 | érvényes | 24,61 (2,69) | 25,65 [24,36; 26,67] | 27,14 [25,78; 28,63] **KINT** |  | 34,22 [32,89; 35,36] **KINT** | 35,80 [34,43; 37,35] **KINT** |  |  |  |
|  | P(opt) nyers | 2,34 (0,95) | 1,34 [1,14; 1,58] **KINT** | 1,52 [1,28; 1,73] **KINT** |  | 1,93 [1,67; 2,21] **KINT** | 2,12 [1,86; 2,38] |  |  |  |
|  | P(opt) utószűrve | 9,52 (3,70) | 5,24 [4,47; 6,14] **KINT** | 5,59 [4,85; 6,32] **KINT** |  | 5,63 [4,85; 6,41] **KINT** | 5,91 [5,22; 6,59] **KINT** |  |  |  |
| csak W | érvényes | 40,62 (3,07) | 68,93 [67,54; 70,37] **KINT** | 70,44 [68,31; 72,34] **KINT** |  | 74,41 [73,34; 75,56] **KINT** | 75,76 [73,89; 77,53] **KINT** |  |  |  |
|  | P(opt) nyers | 0,39 (0,39) | 0,57 [0,48; 0,67] **KINT** | 0,58 [0,49; 0,70] **KINT** |  | 0,61 [0,52; 0,73] **KINT** | 0,62 [0,52; 0,74] **KINT** |  |  |  |
|  | P(opt) utószűrve | 0,96 (0,96) | 0,82 [0,69; 0,98] | 0,82 [0,70; 0,98] |  | 0,82 [0,71; 0,97] | 0,82 [0,69; 0,98] |  |  |  |

**Áramkörönként** (az intervallumon belül / összes; 95%-os intervallumnál kb. 95% a várt):

| Modell | érvényes | P(opt) nyers | P(opt) utószűrve |
|---|---|---|---|
| M1 | 3 / 22 | 9 / 19 | 12 / 19 |
| M2 | 1 / 22 | 9 / 19 | 12 / 19 |

## A cáfolási szabály kiértékelése

Kihagyott konfigurációk (J1_main12): KM r = 1, KM r = 2, KM r = 4, KM r = 6, fordított előjel r = 3, γ = 0 r = 1; mennyiségek: érvényes arány, utószűrt P(opt). Szabály: a modell megbukott, ha 2-nél több pár van kint.

| Modell | S próba (újraillesztve ezen a futáson): kint / összes | D próba (az első futás számaival): kint / összes | Ítélet |
|---|---|---|---|
| M1 | 0 / 6 | 5 / 6 | a modell alakja megmaradt, de a PARAMÉTEREK megváltoztak a két nap között |
| M2 | 0 / 5 | 4 / 5 | a modell alakja megmaradt, de a PARAMÉTEREK megváltoztak a két nap között |

- M1: S próbán kint: –; D próbán kint: KM r = 1 (P(opt) utószűrve), KM r = 4 (érvényes), KM r = 4 (P(opt) utószűrve), γ = 0 r = 1 (érvényes), γ = 0 r = 1 (P(opt) utószűrve).
- M2: S próbán kint: –; D próbán kint: KM r = 1 (P(opt) utószűrve), KM r = 4 (érvényes), KM r = 4 (P(opt) utószűrve), γ = 0 r = 1 (P(opt) utószűrve).

**S próba részletei** (mért / újraillesztett jóslat [95%-os intervallum], %):

| Modell | Konfiguráció | Szerep | Érvényes | P(opt) utószűrve |
|---|---|---|---|---|
| M1 | KM r = 1 | kihagyott | 52,34 / 52,50 [44,92; 59,77] | 12,69 / 8,40 [3,79; 13,57] |
| M1 | KM r = 3 | illesztett | 33,98 / 33,98 [26,17; 42,58] | 11,49 / 11,49 [3,16; 21,18] |
| M1 | KM r = 4 | kihagyott | 28,12 / 26,75 [18,75; 35,94] | 20,83 / 12,03 [1,79; 25,61] |
| M1 | γ = 0 r = 1 | kihagyott | 57,03 / 59,43 [51,56; 66,80] | 1,37 / 1,75 [0,00; 4,17] |
| M1 | csak W r = 0 | illesztett | 63,28 / 63,28 [55,08; 71,48] | 1,23 / 1,23 [0,00; 3,23] |
| M2 | KM r = 1 | kihagyott | 52,34 / 52,19 [44,92; 59,38] | 12,69 / 8,48 [3,73; 13,77] |
| M2 | KM r = 3 | illesztett | 33,98 / 33,98 [26,17; 42,19] | 11,49 / 11,49 [3,30; 21,69] |
| M2 | KM r = 4 | kihagyott | 28,12 / 27,00 [18,75; 35,94] | 20,83 / 11,99 [2,00; 25,76] |
| M2 | γ = 0 r = 1 | érvényes: illesztett, utószűrt: kihagyott | 57,03 / 57,03 [48,44; 65,62] | 1,37 / 1,79 [0,00; 4,29] |
| M2 | csak W r = 0 | illesztett | 63,28 / 63,28 [54,69; 71,09] | 1,23 / 1,23 [0,00; 3,25] |

**Paraméterek: első futás (jóslat alapja) és ez a futás (újraillesztve)**, 95%-os bootstrap intervallummal:

| Paraméter | Első futás (DD nélkül) | Ez a futás |
|---|---|---|
| M1: A | 0,804 [0,790; 0,818] | 0,679 [0,608; 0,752] |
| M1: e_leak (%/CZ) | 0,283 [0,271; 0,297] | 0,175 [0,121; 0,233] |
| M1: e_in (%/CZ) | 0,102 [0,070; 0,138] | 0,129 [-0,000; 0,374] |
| M2: A | 0,852 [0,809; 0,895] | 0,710 [0,561; 0,887] |
| M2: e_nc (%/CZ) | 0,428 [0,332; 0,540] | 0,289 [-0,093; 0,688] |
| M2: e_c (%/CZ) | 0,220 [0,176; 0,253] | 0,125 [-0,042; 0,293] |
| M2: e_loc (%/CZ) | 0,163 [0,106; 0,223] | 0,204 [0,000; 0,638] |

## Ahol M1 és M2 mást jósolt

| Mennyiség | Mért | M1 | M2 | Melyikkel fér össze |
|---|---|---|---|---|
| SPAM egy-forró (0), érvényes | 68,36 (2,91) | 80,39 [78,42; 82,62] | 85,17 [80,98; 90,07] | egyik sem |
| SPAM egy-forró (1), érvényes | 62,89 (3,02) | 80,39 [78,42; 82,62] | 85,17 [80,98; 90,07] | egyik sem |
| SPAM egy-forró (2), érvényes | 68,75 (2,90) | 80,39 [78,42; 82,62] | 85,17 [80,98; 90,07] | egyik sem |
| γ = 0 r = 1, érvényes | 57,03 (3,09) | 64,82 [63,48; 66,06] | 61,53 [59,17; 63,51] | egyik sem |
| W + várakozás (r = 3 hossz), érvényes | 62,89 (3,02) | M1 = M2 (nincs változás): 71,78 [69,79; 73,77] | csak T1: 59,96 [57,79; 62,13] | egyik sem |
| W + várakozás (r = 4 hossz), érvényes | 60,94 (3,05) | M1 = M2 (nincs változás): 71,78 [69,79; 73,77] | csak T1: 55,70 [53,51; 57,90] | egyik sem |

Nem számít bele az ítéletbe: büntetőtagos QAOA (modellen kívüli), 15 qubit (extrapoláció), J2 karok (a DD és a twirling nincs a modellben), SPAM, W + várakozás. A karok egymáshoz mérése (A/A különbséggel) a futás `analysis.json` fájljában van.
