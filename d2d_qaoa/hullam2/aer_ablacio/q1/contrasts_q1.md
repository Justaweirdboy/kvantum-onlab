# Q1 kontrasztjóslatok

Kontraszt = A − B példányonként párosítva, a 3 példányra átlagolva; az értékek százalékpontban (P(opt) is). Jóslat: M1, 7. futás kalibrációja, a manifest áramköreinek szimulációja. (a) = lövészaj + keretszórás a tervezett lövésszámmal; (b) = (a) + paraméterburkoló (ZZ 6/12 kHz, T1 ±25%, SX 0×/2×, ill. twirl-megvalósítás).

## Elsődleges hipotézisek (a terv szerint)
* H1 zajpadló-kontroll: |Δw2| < 0,5 és |Δérv.| < 2,0 pont (jóslat: +0.00 / +0.00)
* H2 Δw2(merged − none): jóslat +2.68, küszöb +4.31
* H3 Δw2(rot − end): jóslat +8.81, küszöb +4.44
* H4 Δérv.(XpXm − XY4): jóslat +0.35, küszöb -1.81 (ismert modellhiba újramérése)

## Mintán kívüli / belüli kontrasztellenőrzések

| kontraszt | mért | M1 | státusz |
|---|---|---|---|
| WD8 - W (érvényes) | -21.5 | -14.8 | mintán kívüli (M1: a ZZ nem hat tiszta várakozásra) |
| WD16 - W (érvényes) | -30.9 | -26.7 | mintán kívüli (M1: a ZZ nem hat tiszta várakozásra) |
| WD32 - W (érvényes) | -43.8 | -44.2 | mintán kívüli (M1: a ZZ nem hat tiszta várakozásra) |
| WD48 - W (érvényes) | -52.5 | -55.7 | mintán kívüli (M1: a ZZ nem hat tiszta várakozásra) |
| stretch2 - R3 (érvényes) | -21.2 | -18.2 | mintán belüli (a ZZ erre illesztett) |
| DD: XpXm - XY4, 3. futás Runtime-DD (érvényes) | -4.0 | +0.4 | nincs mintán kívüli kliensoldali DD adat; a Runtime-DD más megvalósítás |

## H3b leolvasási tábla (leíró; egységes ZZ, wait|rot − wait|end, 3 példány átlaga, pont)

| ZZ (kHz) | Δérvényes | Δw2 |
|---|---|---|
| 0 | -1.3 | +6.2 |
| 4 | -1.7 | +6.3 |
| 6 | -3.9 | +7.1 |
| 9 | -8.2 | +8.8 |
| 12 | -12.1 | +10.9 |

Leolvasás: a mért kontraszt lineáris interpolációja a táblán (`eval_q1.py`, descriptive.H3b).

## Kiegészítő jóslatsor: élenkénti kalibrált ZZ (7. futás, átlag 5.82 kHz, 4,0–7,25 kHz), M1 többi paramétere

| kontraszt | érvényes (pont): egységes 9 kHz / kalibrált ZZ | w2 (pont): egységes 9 kHz / kalibrált ZZ |
|---|---|---|
| wait|end - wait|ref | -8.2 / -8.2 | -1.9 / -1.9 |
| wait|layer - wait|ref | -8.1 / -8.1 | -1.2 / -1.2 |
| wait|rot - wait|ref | -16.4 / -12.0 | +7.0 / +5.2 |
| wait|rot - wait|end | -8.2 / -3.8 | +8.8 / +7.1 |

Az 5. futás stretch-ellenőrzése (egységes 9 kHz vs az 5. futás kalibrált élenkénti ZZ-je vs mért; 1013-as példány; érvényes / w0 / w2, %):

* cp_seq_stretch2_r3_seed1013: 9 kHz 17.6/15.6/18.6; kalibrált 20.6/14.9/17.2; mért 18.8/15.4/18.5
* cp_seq_stretch3_r3_seed1013: 9 kHz 7.1/19.1/25.8; kalibrált 10.8/18.0/22.4; mért 9.6/17.7/23.8

## Szivárgás-próba (B) szivárgás nélküli modell-E: -0.07 pont (12 qubit átlaga); a jel az E_mért − E_modell ≈ L·(2r2−1); r2≈1/2 esetén vak.

## Összes kontraszt

| kontraszt | metrika | jóslat (pont) | (a) stat. sáv ± | (b) modell sáv ± |
|---|---|---|---|---|
| twirl|z_only - twirl|none | valid | +0.00 | 1.40 | 1.40 |
| twirl|z_only - twirl|none | w0 | +0.00 | 0.45 | 0.45 |
| twirl|z_only - twirl|none | w2 | +0.00 | 0.51 | 0.51 |
| twirl|z_only - twirl|none | p_opt_post | -0.00 | 1.55 | 1.55 |
| twirl|z_only - twirl|none | p_opt_raw | +0.00 | 0.61 | 0.61 |
| twirl|pauli_merged - twirl|none | valid | -2.20 | 1.59 | 2.84 |
| twirl|pauli_merged - twirl|none | w0 | -1.76 | 0.52 | 0.75 |
| twirl|pauli_merged - twirl|none | w2 | +2.68 | 0.61 | 1.01 |
| twirl|pauli_merged - twirl|none | p_opt_post | -0.31 | 1.80 | 1.84 |
| twirl|pauli_merged - twirl|none | p_opt_raw | -0.39 | 0.69 | 0.72 |
| twirl|pauli_explicit - twirl|none | valid | -16.85 | 1.77 | 7.51 |
| twirl|pauli_explicit - twirl|none | w0 | +2.22 | 0.54 | 4.45 |
| twirl|pauli_explicit - twirl|none | w2 | +7.54 | 0.72 | 4.20 |
| twirl|pauli_explicit - twirl|none | p_opt_post | -2.67 | 2.09 | 2.49 |
| twirl|pauli_explicit - twirl|none | p_opt_raw | -2.68 | 0.60 | 0.88 |
| twirl|pauli_runtimelike50 - twirl|none | valid | -9.47 | 1.61 | 7.55 |
| twirl|pauli_runtimelike50 - twirl|none | w0 | -0.07 | 0.55 | 2.36 |
| twirl|pauli_runtimelike50 - twirl|none | w2 | +4.99 | 0.67 | 2.63 |
| twirl|pauli_runtimelike50 - twirl|none | p_opt_post | -1.10 | 1.94 | 2.50 |
| twirl|pauli_runtimelike50 - twirl|none | p_opt_raw | -1.50 | 0.65 | 1.35 |
| twirl|pauli_merged+meas - twirl|none | valid | -2.79 | 1.62 | 2.80 |
| twirl|pauli_merged+meas - twirl|none | w0 | -2.34 | 0.52 | 0.94 |
| twirl|pauli_merged+meas - twirl|none | w2 | +3.50 | 0.63 | 0.91 |
| twirl|pauli_merged+meas - twirl|none | p_opt_post | -0.19 | 1.80 | 1.94 |
| twirl|pauli_merged+meas - twirl|none | p_opt_raw | -0.41 | 0.68 | 0.85 |
| wait|end - wait|ref | valid | -8.22 | 1.72 | 2.80 |
| wait|end - wait|ref | w0 | +7.11 | 0.55 | 2.00 |
| wait|end - wait|ref | w2 | -1.86 | 0.62 | 0.89 |
| wait|end - wait|ref | p_opt_post | -0.60 | 2.15 | 2.17 |
| wait|end - wait|ref | p_opt_raw | -1.08 | 0.61 | 0.67 |
| wait|layer - wait|ref | valid | -8.13 | 1.72 | 2.69 |
| wait|layer - wait|ref | w0 | +6.35 | 0.55 | 1.72 |
| wait|layer - wait|ref | w2 | -1.20 | 0.62 | 0.76 |
| wait|layer - wait|ref | p_opt_post | -2.31 | 2.07 | 2.12 |
| wait|layer - wait|ref | p_opt_raw | -1.47 | 0.59 | 0.71 |
| wait|rot - wait|ref | valid | -16.39 | 1.72 | 7.19 |
| wait|rot - wait|ref | w0 | +4.67 | 0.55 | 3.61 |
| wait|rot - wait|ref | w2 | +6.96 | 0.62 | 2.14 |
| wait|rot - wait|ref | p_opt_post | -3.36 | 2.27 | 2.50 |
| wait|rot - wait|ref | p_opt_raw | -2.39 | 0.54 | 1.19 |
| dd|XpXm - twirl|none | valid | -2.87 | 1.57 | 1.64 |
| dd|XpXm - twirl|none | w0 | -1.01 | 0.50 | 0.64 |
| dd|XpXm - twirl|none | w2 | +2.26 | 0.57 | 0.77 |
| dd|XpXm - twirl|none | p_opt_post | -0.67 | 1.75 | 1.77 |
| dd|XpXm - twirl|none | p_opt_raw | -0.60 | 0.66 | 0.67 |
| dd|XY4 - twirl|none | valid | -3.22 | 1.57 | 1.64 |
| dd|XY4 - twirl|none | w0 | -0.82 | 0.50 | 0.61 |
| dd|XY4 - twirl|none | w2 | +2.25 | 0.57 | 0.72 |
| dd|XY4 - twirl|none | p_opt_post | -0.63 | 1.75 | 1.77 |
| dd|XY4 - twirl|none | p_opt_raw | -0.62 | 0.66 | 0.67 |
| dd|XY4s - twirl|none | valid | -3.18 | 1.57 | 1.63 |
| dd|XY4s - twirl|none | w0 | -0.80 | 0.50 | 0.61 |
| dd|XY4s - twirl|none | w2 | +2.21 | 0.57 | 0.71 |
| dd|XY4s - twirl|none | p_opt_post | -0.53 | 1.76 | 1.77 |
| dd|XY4s - twirl|none | p_opt_raw | -0.58 | 0.66 | 0.67 |
| path|path349 - twirl|none | valid | +2.17 | 1.57 | 1.82 |
| path|path349 - twirl|none | w0 | -1.10 | 0.50 | 0.79 |
| path|path349 - twirl|none | w2 | +0.11 | 0.57 | 0.60 |
| path|path349 - twirl|none | p_opt_post | -1.45 | 1.65 | 1.76 |
| path|path349 - twirl|none | p_opt_raw | -0.31 | 0.67 | 0.69 |
| wait|rot - wait|end | valid | -8.17 | 1.72 | 5.07 |
| wait|rot - wait|end | w0 | -2.43 | 0.55 | 3.18 |
| wait|rot - wait|end | w2 | +8.81 | 0.62 | 2.16 |
| wait|rot - wait|end | p_opt_post | -2.76 | 2.40 | 2.63 |
| wait|rot - wait|end | p_opt_raw | -1.31 | 0.48 | 0.92 |
| wait|layer - wait|end | valid | +0.08 | 1.72 | 1.72 |
| wait|layer - wait|end | w0 | -0.75 | 0.55 | 0.62 |
| wait|layer - wait|end | w2 | +0.66 | 0.62 | 0.65 |
| wait|layer - wait|end | p_opt_post | -1.70 | 2.20 | 2.26 |
| wait|layer - wait|end | p_opt_raw | -0.39 | 0.53 | 0.55 |
| twirl|pauli_explicit - twirl|pauli_merged | valid | -14.65 | 1.93 | 8.40 |
| twirl|pauli_explicit - twirl|pauli_merged | w0 | +3.98 | 0.60 | 5.00 |
| twirl|pauli_explicit - twirl|pauli_merged | w2 | +4.86 | 0.80 | 5.01 |
| twirl|pauli_explicit - twirl|pauli_merged | p_opt_post | -2.36 | 2.28 | 2.79 |
| twirl|pauli_explicit - twirl|pauli_merged | p_opt_raw | -2.29 | 0.68 | 1.08 |
| twirl|pauli_merged+meas - twirl|pauli_merged | valid | -0.59 | 1.78 | 1.78 |
| twirl|pauli_merged+meas - twirl|pauli_merged | w0 | -0.58 | 0.59 | 0.63 |
| twirl|pauli_merged+meas - twirl|pauli_merged | w2 | +0.82 | 0.71 | 0.76 |
| twirl|pauli_merged+meas - twirl|pauli_merged | p_opt_post | +0.12 | 2.02 | 2.29 |
| twirl|pauli_merged+meas - twirl|pauli_merged | p_opt_raw | -0.03 | 0.75 | 0.82 |
| dd|XpXm - dd|XY4 | valid | +0.35 | 1.72 | 1.72 |
| dd|XpXm - dd|XY4 | w0 | -0.19 | 0.55 | 0.55 |
| dd|XpXm - dd|XY4 | w2 | +0.01 | 0.62 | 0.63 |
| dd|XpXm - dd|XY4 | p_opt_post | -0.04 | 1.93 | 1.93 |
| dd|XpXm - dd|XY4 | p_opt_raw | +0.03 | 0.70 | 0.70 |
| dd|XY4s - dd|XY4 | valid | +0.04 | 1.72 | 1.72 |
| dd|XY4s - dd|XY4 | w0 | +0.02 | 0.55 | 0.55 |
| dd|XY4s - dd|XY4 | w2 | -0.04 | 0.62 | 0.62 |
| dd|XY4s - dd|XY4 | p_opt_post | +0.10 | 1.94 | 1.94 |
| dd|XY4s - dd|XY4 | p_opt_raw | +0.04 | 0.70 | 0.70 |

## Hash-ek

Lásd `contrasts_q1.json` `hashes` mezőjét és `hashes_q1.sha256`-ot.
