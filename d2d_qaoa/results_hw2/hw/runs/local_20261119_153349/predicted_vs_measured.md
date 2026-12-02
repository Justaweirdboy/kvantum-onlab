# Jóslat és mérés összevetése – második hardveres futás

- **Futás:** `local_20261119_153349`, gép: fake_kingston, karok: J1_main12, J2_A1, J2_A2, J2_notwirl, J2_xpxm, J2_xy4, J3_q15.
- **Ez HELYI SZIMULÁCIÓ (FakeKingston zajmodell), nem a valódi gép.** A DD és a twirling nincs szimulálva. A jóslatok a valódi gép első futására illesztett számok, ezért az alábbi eltérések itt csak a szkript működését mutatják, a modellről semmit nem mondanak.
- **`predictions.json` SHA-256:** `d2ef109b7d22914a1f6e784eb5444e7029f2c89dfde1fc766729ec94e9283a33` – a `predictions.md`-ben rögzített hash-sel **egyezik**.
- A jóslat időbélyege (UTC): 2026-11-18T17:22:54Z; a beküldésé: 2026-11-19T15:16:55Z – a jóslat a korábbi.
- **Figyelem:** a `d2d_noise_model.py` megváltozott a jóslatok készítése óta; az S próba így nem a rögzített protokollal fut.

## D próba: a futás előtt leírt jóslatok

Mért érték (zárójelben a binomiális SE) és jóslat [95%-os intervallum], %-ban. **KINT** = a mért érték az intervallumon kívül.

### J1_main12

| Konfiguráció | Mennyiség | Mért | M1 | M2 | bünt. | csak T1 | M1 = M2 |
|---|---|---|---|---|---|---|---|
| KM r = 1 | érvényes | 50,56 (0,49) | 53,01 [51,82; 54,18] **KINT** | 52,65 [51,25; 53,98] **KINT** |  |  |  |
|  | P(opt) nyers | 4,04 (0,19) | 3,98 [3,57; 4,37] | 3,98 [3,56; 4,45] |  |  |  |
|  | P(opt) utószűrve | 7,99 (0,38) | 7,50 [6,75; 8,28] | 7,56 [6,81; 8,43] |  |  |  |
| KM r = 2 | érvényes | 44,30 (0,49) | 37,52 [36,20; 38,80] **KINT** | 37,37 [36,00; 38,64] **KINT** |  |  |  |
|  | P(opt) nyers | 4,83 (0,21) | 3,43 [2,96; 3,83] **KINT** | 3,43 [3,01; 3,92] **KINT** |  |  |  |
|  | P(opt) utószűrve | 10,90 (0,46) | 9,14 [7,93; 10,25] **KINT** | 9,17 [8,13; 10,43] **KINT** |  |  |  |
| KM r = 3 | érvényes | 36,47 (0,48) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |  |  |  |
|  | P(opt) nyers | 5,24 (0,22) | 2,96 [2,47; 3,46] **KINT** | 2,92 [2,44; 3,39] **KINT** |  |  |  |
|  | P(opt) utószűrve | 14,33 (0,57) | 11,20 [9,38; 13,26] **KINT** | 11,07 [9,32; 12,89] **KINT** |  |  |  |
| KM r = 4 | érvényes | 30,40 (0,45) | 18,32 [16,95; 19,53] **KINT** | 18,46 [17,29; 19,51] **KINT** |  |  |  |
|  | P(opt) nyers | 4,62 (0,21) | 2,19 [1,73; 2,71] **KINT** | 2,16 [1,72; 2,68] **KINT** |  |  |  |
|  | P(opt) utószűrve | 15,20 (0,64) | 11,95 [9,75; 14,52] **KINT** | 11,72 [9,44; 14,41] **KINT** |  |  |  |
| KM r = 6 | érvényes | 19,71 (0,39) | 8,17 [7,23; 9,19] **KINT** | 8,50 [7,63; 9,45] **KINT** |  |  |  |
|  | P(opt) nyers | 3,16 (0,17) | 0,95 [0,64; 1,28] **KINT** | 0,97 [0,64; 1,33] **KINT** |  |  |  |
|  | P(opt) utószűrve | 16,10 (0,82) | 11,62 [8,24; 15,50] **KINT** | 11,37 [8,03; 15,22] **KINT** |  |  |  |
| büntetőtagos r = 3 | érvényes | 24,14 (0,42) |  |  | 24,08 [22,75; 25,43] |  |  |
|  | P(opt) nyers | 0,52 (0,07) |  |  | 0,39 [0,26; 0,57] |  |  |
|  | P(opt) utószűrve | 2,12 (0,29) |  |  | 1,63 [1,07; 2,36] |  |  |
| büntetőtagos r = 6 | érvényes | 25,54 (0,43) |  |  | 15,69 [14,15; 17,13] **KINT** |  |  |
|  | P(opt) nyers | 1,19 (0,11) |  |  | 0,54 [0,30; 0,82] **KINT** |  |  |
|  | P(opt) utószűrve | 4,64 (0,41) |  |  | 3,40 [1,86; 5,49] |  |  |
| csak W | érvényes | 61,83 (0,48) | 71,78 [70,22; 72,98] **KINT** | 71,78 [70,44; 73,10] **KINT** |  |  |  |
|  | P(opt) nyers | 0,76 (0,09) | 0,89 [0,69; 1,08] | 0,89 [0,71; 1,08] |  |  |  |
|  | P(opt) utószűrve | 1,23 (0,14) | 1,23 [0,97; 1,50] | 1,23 [0,98; 1,50] |  |  |  |
| γ = 0 r = 1 | érvényes | 58,52 (0,49) | 64,82 [63,48; 66,06] **KINT** | 61,53 [59,17; 63,51] **KINT** |  |  |  |
|  | P(opt) nyers | 0,96 (0,10) | 1,08 [0,89; 1,27] | 1,04 [0,85; 1,24] |  |  |  |
|  | P(opt) utószűrve | 1,64 (0,16) | 1,66 [1,38; 1,96] | 1,69 [1,37; 2,03] |  |  |  |
| fordított előjel r = 3 | érvényes | 35,23 (0,47) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |  |  |  |
|  | P(opt) nyers | 0,02 (0,01) | 0,12 [0,06; 0,20] **KINT** | 0,03 [0,00; 0,07] |  |  |  |
|  | P(opt) utószűrve | 0,06 (0,04) | 0,45 [0,22; 0,73] **KINT** | 0,11 [0,00; 0,25] |  |  |  |
| SPAM egy-forró (0) | érvényes | 68,60 (1,03) | 80,39 [78,42; 82,62] **KINT** | 85,17 [80,98; 90,07] **KINT** |  |  |  |
| SPAM egy-forró (1) | érvényes | 60,60 (1,08) | 80,39 [78,42; 82,62] **KINT** | 85,17 [80,98; 90,07] **KINT** |  |  |  |
| SPAM egy-forró (2) | érvényes | 67,92 (1,03) | 80,39 [78,42; 82,62] **KINT** | 85,17 [80,98; 90,07] **KINT** |  |  |  |
| W + várakozás (r = 3 hossz) | érvényes | 61,91 (1,07) |  |  |  | 59,96 [57,79; 62,13] | 71,78 [69,79; 73,77] **KINT** |
| W + várakozás (r = 4 hossz) | érvényes | 62,84 (1,07) |  |  |  | 55,70 [53,51; 57,90] **KINT** | 71,78 [69,79; 73,77] **KINT** |

### J2_A1

| Konfiguráció | Mennyiség | Mért | M1 | M2 |
|---|---|---|---|---|
| KM r = 3 | érvényes | 36,95 (0,48) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |
|  | P(opt) nyers | 5,21 (0,22) | 2,96 [2,47; 3,46] **KINT** | 2,92 [2,44; 3,39] **KINT** |
|  | P(opt) utószűrve | 14,10 (0,56) | 11,20 [9,38; 13,26] **KINT** | 11,07 [9,32; 12,89] **KINT** |
| csak W | érvényes | 62,24 (0,48) | 71,78 [70,22; 72,98] **KINT** | 71,78 [70,44; 73,10] **KINT** |
|  | P(opt) nyers | 0,77 (0,09) | 0,89 [0,69; 1,08] | 0,89 [0,71; 1,08] |
|  | P(opt) utószűrve | 1,24 (0,14) | 1,23 [0,97; 1,50] | 1,23 [0,98; 1,50] |
| γ = 0 r = 1 | érvényes | 59,27 (0,49) | 64,82 [63,48; 66,06] **KINT** | 61,53 [59,17; 63,51] |
|  | P(opt) nyers | 1,07 (0,10) | 1,08 [0,89; 1,27] | 1,04 [0,85; 1,24] |
|  | P(opt) utószűrve | 1,81 (0,17) | 1,66 [1,38; 1,96] | 1,69 [1,37; 2,03] |

### J2_A2

| Konfiguráció | Mennyiség | Mért | M1 | M2 |
|---|---|---|---|---|
| KM r = 3 | érvényes | 36,54 (0,48) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |
|  | P(opt) nyers | 5,13 (0,22) | 2,96 [2,47; 3,46] **KINT** | 2,92 [2,44; 3,39] **KINT** |
|  | P(opt) utószűrve | 14,02 (0,57) | 11,20 [9,38; 13,26] **KINT** | 11,07 [9,32; 12,89] **KINT** |
| csak W | érvényes | 62,53 (0,48) | 71,78 [70,22; 72,98] **KINT** | 71,78 [70,44; 73,10] **KINT** |
|  | P(opt) nyers | 0,65 (0,08) | 0,89 [0,69; 1,08] **KINT** | 0,89 [0,71; 1,08] **KINT** |
|  | P(opt) utószűrve | 1,05 (0,13) | 1,23 [0,97; 1,50] | 1,23 [0,98; 1,50] |
| γ = 0 r = 1 | érvényes | 59,54 (0,48) | 64,82 [63,48; 66,06] **KINT** | 61,53 [59,17; 63,51] |
|  | P(opt) nyers | 1,12 (0,10) | 1,08 [0,89; 1,27] | 1,04 [0,85; 1,24] |
|  | P(opt) utószűrve | 1,89 (0,17) | 1,66 [1,38; 1,96] | 1,69 [1,37; 2,03] |

### J2_notwirl

| Konfiguráció | Mennyiség | Mért | M1 | M2 |
|---|---|---|---|---|
| KM r = 3 | érvényes | 35,45 (0,47) | 26,41 [24,95; 27,77] **KINT** | 26,41 [25,01; 27,69] **KINT** |
|  | P(opt) nyers | 5,15 (0,22) | 2,96 [2,47; 3,46] **KINT** | 2,92 [2,44; 3,39] **KINT** |
|  | P(opt) utószűrve | 14,51 (0,58) | 11,20 [9,38; 13,26] **KINT** | 11,07 [9,32; 12,89] **KINT** |
| csak W | érvényes | 61,46 (0,48) | 71,78 [70,22; 72,98] **KINT** | 71,78 [70,44; 73,10] **KINT** |
|  | P(opt) nyers | 0,82 (0,09) | 0,89 [0,69; 1,08] | 0,89 [0,71; 1,08] |
|  | P(opt) utószűrve | 1,33 (0,14) | 1,23 [0,97; 1,50] | 1,23 [0,98; 1,50] |
| γ = 0 r = 1 | érvényes | 59,17 (0,49) | 64,82 [63,48; 66,06] **KINT** | 61,53 [59,17; 63,51] |
|  | P(opt) nyers | 1,07 (0,10) | 1,08 [0,89; 1,27] | 1,04 [0,85; 1,24] |
|  | P(opt) utószűrve | 1,82 (0,17) | 1,66 [1,38; 1,96] | 1,69 [1,37; 2,03] |

### J2_xpxm

| Konfiguráció | Mennyiség | Mért | M1 | M2 |
|---|---|---|---|---|
| KM r = 3 | érvényes | 36,08 (0,47) | 23,84 [22,53; 25,22] **KINT** | 23,84 [22,46; 25,17] **KINT** |
|  | P(opt) nyers | 4,74 (0,21) | 2,47 [2,03; 3,00] **KINT** | 2,49 [2,01; 3,03] **KINT** |
|  | P(opt) utószűrve | 13,15 (0,56) | 10,36 [8,41; 12,41] **KINT** | 10,45 [8,45; 12,59] **KINT** |
| csak W | érvényes | 62,63 (0,48) | 70,60 [69,07; 72,35] **KINT** | 70,60 [69,09; 72,12] **KINT** |
|  | P(opt) nyers | 0,83 (0,09) | 0,87 [0,70; 1,05] | 0,87 [0,69; 1,06] |
|  | P(opt) utószűrve | 1,33 (0,14) | 1,23 [1,00; 1,49] | 1,23 [0,98; 1,50] |
| γ = 0 r = 1 | érvényes | 59,13 (0,49) | 63,20 [61,94; 64,56] **KINT** | 56,78 [55,20; 58,39] **KINT** |
|  | P(opt) nyers | 0,98 (0,10) | 1,05 [0,84; 1,26] | 0,96 [0,78; 1,15] |
|  | P(opt) utószűrve | 1,65 (0,16) | 1,66 [1,33; 1,98] | 1,69 [1,37; 2,02] |

### J2_xy4

Erre a karra nincs jóslat (a mért értékek a futás `analysis.json` fájljában vannak).

### J3_q15

| Konfiguráció | Mennyiség | Mért | M1 | M2 | M1 kal. | M2 kal. |
|---|---|---|---|---|---|---|
| KM r = 2 | érvényes | 23,31 (0,30) | 25,65 [24,36; 26,67] **KINT** | 27,14 [25,78; 28,63] **KINT** | 34,22 [32,89; 35,36] **KINT** | 35,80 [34,43; 37,35] **KINT** |
|  | P(opt) nyers | 1,32 (0,08) | 1,34 [1,14; 1,58] | 1,52 [1,28; 1,73] | 1,93 [1,67; 2,21] **KINT** | 2,12 [1,86; 2,38] **KINT** |
|  | P(opt) utószűrve | 5,69 (0,33) | 5,24 [4,47; 6,14] | 5,59 [4,85; 6,32] | 5,63 [4,85; 6,41] | 5,91 [5,22; 6,59] |
| KM r = 3 | érvényes | 16,04 (0,26) | 14,64 [13,47; 15,62] **KINT** | 16,00 [14,88; 17,35] | 22,02 [20,70; 23,18] **KINT** | 23,63 [22,28; 25,17] **KINT** |
|  | P(opt) nyers | 1,17 (0,07) | 0,92 [0,72; 1,14] **KINT** | 1,09 [0,87; 1,33] | 1,55 [1,27; 1,84] **KINT** | 1,77 [1,47; 2,09] **KINT** |
|  | P(opt) utószűrve | 7,25 (0,45) | 6,31 [5,05; 7,59] | 6,82 [5,54; 8,23] | 7,06 [5,90; 8,37] | 7,48 [6,32; 8,76] |
| fordított előjel r = 3 | érvényes | 15,20 (0,25) | 14,64 [13,47; 15,62] | 16,00 [14,88; 17,35] | 22,02 [20,70; 23,18] **KINT** | 23,63 [22,28; 25,17] **KINT** |
|  | P(opt) nyers | 0,00 (0,00) | 0,05 [0,02; 0,09] **KINT** | 0,01 [0,00; 0,02] | 0,07 [0,03; 0,11] **KINT** | 0,01 [0,00; 0,02] |
|  | P(opt) utószűrve | 0,03 (0,03) | 0,37 [0,13; 0,63] **KINT** | 0,06 [0,00; 0,16] | 0,31 [0,15; 0,51] **KINT** | 0,04 [0,00; 0,11] |
| csak W | érvényes | 42,74 (0,35) | 68,93 [67,54; 70,37] **KINT** | 70,44 [68,31; 72,34] **KINT** | 74,41 [73,34; 75,56] **KINT** | 75,76 [73,89; 77,53] **KINT** |
|  | P(opt) nyers | 0,28 (0,04) | 0,57 [0,48; 0,67] **KINT** | 0,58 [0,49; 0,70] **KINT** | 0,61 [0,52; 0,73] **KINT** | 0,62 [0,52; 0,74] **KINT** |
|  | P(opt) utószűrve | 0,65 (0,09) | 0,82 [0,69; 0,98] **KINT** | 0,82 [0,70; 0,98] **KINT** | 0,82 [0,71; 0,97] **KINT** | 0,82 [0,69; 0,98] **KINT** |

**Áramkörönként** (az intervallumon belül / összes; 95%-os intervallumnál kb. 95% a várt):

| Modell | érvényes | P(opt) nyers | P(opt) utószűrve |
|---|---|---|---|
| M1 | 11 / 123 | 69 / 120 | 97 / 120 |
| M2 | 29 / 123 | 70 / 120 | 97 / 120 |
| bünt. | 4 / 10 | 4 / 10 | 9 / 10 |

## A cáfolási szabály kiértékelése

Kihagyott konfigurációk (J1_main12): KM r = 1, KM r = 2, KM r = 4, KM r = 6, fordított előjel r = 3, γ = 0 r = 1; mennyiségek: érvényes arány, utószűrt P(opt). Szabály: a modell megbukott, ha 2-nél több pár van kint.

| Modell | S próba (újraillesztve ezen a futáson): kint / összes | D próba (az első futás számaival): kint / összes | Ítélet |
|---|---|---|---|
| M1 | 1 / 12 | 10 / 12 | a modell alakja megmaradt, de a PARAMÉTEREK megváltoztak a két nap között |
| M2 | 1 / 11 | 8 / 11 | a modell alakja megmaradt, de a PARAMÉTEREK megváltoztak a két nap között |

- M1: S próbán kint: KM r = 1 (érvényes); D próbán kint: KM r = 1 (érvényes), KM r = 2 (érvényes), KM r = 2 (P(opt) utószűrve), KM r = 4 (érvényes), KM r = 4 (P(opt) utószűrve), KM r = 6 (érvényes), KM r = 6 (P(opt) utószűrve), γ = 0 r = 1 (érvényes), fordított előjel r = 3 (érvényes), fordított előjel r = 3 (P(opt) utószűrve).
- M2: S próbán kint: KM r = 1 (érvényes); D próbán kint: KM r = 1 (érvényes), KM r = 2 (érvényes), KM r = 2 (P(opt) utószűrve), KM r = 4 (érvényes), KM r = 4 (P(opt) utószűrve), KM r = 6 (érvényes), KM r = 6 (P(opt) utószűrve), fordított előjel r = 3 (érvényes).

**S próba részletei** (mért / újraillesztett jóslat [95%-os intervallum], %):

| Modell | Konfiguráció | Szerep | Érvényes | P(opt) utószűrve |
|---|---|---|---|---|
| M1 | KM r = 1 | kihagyott | 50,56 / 52,69 [51,23; 54,22] **KINT** | 7,99 / 8,19 [7,39; 8,97] |
| M1 | KM r = 2 | kihagyott | 44,30 / 43,90 [42,48; 45,36] | 10,90 / 10,80 [9,62; 11,93] |
| M1 | KM r = 3 | illesztett | 36,47 / 36,47 [34,98; 38,07] | 14,33 / 14,40 [12,47; 16,29] |
| M1 | KM r = 4 | kihagyott | 30,40 / 30,08 [28,49; 31,67] | 15,20 / 16,75 [13,98; 19,53] |
| M1 | KM r = 6 | kihagyott | 19,71 / 19,64 [18,11; 21,29] | 16,10 / 19,63 [14,91; 24,62] |
| M1 | γ = 0 r = 1 | kihagyott | 58,52 / 58,59 [56,92; 60,32] | 1,64 / 1,69 [1,36; 2,02] |
| M1 | csak W r = 0 | illesztett | 61,83 / 61,83 [59,97; 63,61] | 1,23 / 1,23 [0,97; 1,52] |
| M1 | fordított előjel r = 3 | kihagyott | 35,23 / 36,47 [34,98; 38,07] | 0,06 / 0,20 [0,05; 0,41] |
| M2 | KM r = 1 | kihagyott | 50,56 / 52,68 [51,29; 54,08] **KINT** | 7,99 / 8,21 [7,44; 9,02] |
| M2 | KM r = 2 | kihagyott | 44,30 / 43,90 [42,49; 45,32] | 10,90 / 10,81 [9,59; 11,99] |
| M2 | KM r = 3 | illesztett | 36,47 / 36,47 [34,97; 37,97] | 14,33 / 14,33 [12,38; 16,31] |
| M2 | KM r = 4 | kihagyott | 30,40 / 30,08 [28,52; 31,72] | 15,20 / 16,61 [13,72; 19,53] |
| M2 | KM r = 6 | kihagyott | 19,71 / 19,66 [18,05; 21,34] | 16,10 / 19,35 [14,64; 24,55] |
| M2 | γ = 0 r = 1 | érvényes: illesztett, utószűrt: kihagyott | 58,52 / 58,52 [57,01; 59,99] | 1,64 / 1,70 [1,37; 2,04] |
| M2 | csak W r = 0 | illesztett | 61,83 / 61,83 [60,03; 63,61] | 1,23 / 1,23 [0,97; 1,52] |
| M2 | fordított előjel r = 3 | kihagyott | 35,23 / 36,47 [34,97; 37,97] | 0,06 / 0,07 [0,00; 0,17] |

**Paraméterek: első futás (jóslat alapja) és ez a futás (újraillesztve)**, 95%-os bootstrap intervallummal:

| Paraméter | Első futás (DD nélkül) | Ez a futás |
|---|---|---|
| M1: A | 0,804 [0,790; 0,818] | 0,656 [0,637; 0,674] |
| M1: e_leak (%/CZ) | 0,283 [0,271; 0,297] | 0,149 [0,139; 0,160] |
| M1: e_in (%/CZ) | 0,102 [0,070; 0,138] | 0,031 [0,002; 0,065] |
| M2: A | 0,852 [0,809; 0,895] | 0,657 [0,624; 0,692] |
| M2: e_nc (%/CZ) | 0,428 [0,332; 0,540] | 0,153 [0,078; 0,226] |
| M2: e_c (%/CZ) | 0,220 [0,176; 0,253] | 0,148 [0,118; 0,177] |
| M2: e_loc (%/CZ) | 0,163 [0,106; 0,223] | 0,049 [0,004; 0,103] |
| PEN: e_v (%/CZ) | 0,236 [0,221; 0,251] | 0,156 [0,148; 0,166] |
| PEN: e_o (%/CZ) | 0,326 [0,268; 0,385] | 0,206 [0,177; 0,239] |

## Ahol M1 és M2 mást jósolt

| Mennyiség | Mért | M1 | M2 | Melyikkel fér össze |
|---|---|---|---|---|
| SPAM egy-forró (0), érvényes | 68,60 (1,03) | 80,39 [78,42; 82,62] | 85,17 [80,98; 90,07] | egyik sem |
| SPAM egy-forró (1), érvényes | 60,60 (1,08) | 80,39 [78,42; 82,62] | 85,17 [80,98; 90,07] | egyik sem |
| SPAM egy-forró (2), érvényes | 67,92 (1,03) | 80,39 [78,42; 82,62] | 85,17 [80,98; 90,07] | egyik sem |
| γ = 0 r = 1, érvényes | 58,52 (0,49) | 64,82 [63,48; 66,06] | 61,53 [59,17; 63,51] | egyik sem |
| fordított előjel r = 3, P(opt) utószűrve | 0,06 (0,04) | 0,45 [0,22; 0,73] | 0,11 [0,00; 0,25] | M2 |
| W + várakozás (r = 3 hossz), érvényes | 61,91 (1,07) | M1 = M2 (nincs változás): 71,78 [69,79; 73,77] | csak T1: 59,96 [57,79; 62,13] | idő (T1) |
| W + várakozás (r = 4 hossz), érvényes | 62,84 (1,07) | M1 = M2 (nincs változás): 71,78 [69,79; 73,77] | csak T1: 55,70 [53,51; 57,90] | egyik sem |

Nem számít bele az ítéletbe: büntetőtagos QAOA (modellen kívüli), 15 qubit (extrapoláció), J2 karok (a DD és a twirling nincs a modellben), SPAM, W + várakozás. A karok egymáshoz mérése (A/A különbséggel) a futás `analysis.json` fájljában van.
