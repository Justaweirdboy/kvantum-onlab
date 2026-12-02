# A hatodik futás kiértékelése (KM r = 3 és három büntetőtagos kar, 15 új példány, twirling nélkül)

- **Futás:** `submit_20261125_180758` (ibm_kingston; job dc3hbr2nj2vs73dibgh0).
- **Jóslatfájl SHA-256:** `2a2825c72cce999da5e6597012ae0dca0e4a9aa0acb0478340d5cee0939a7682` (a rögzítettel egyezik).
- **Rögzített fájl-hash-ek:** mind egyezik (script_sha256: igen, package_meta_sha256: igen, runner_sha256: igen, eval_sha256: igen, terv_sha256: igen, lambda_noisy_sha256: igen, calib_sha256: igen).
- **Job-tagek a szerveren:** ['d2d_hw6', 'psha_a_2a2825c72cce999da5e6597012ae0dca', 'psha_b_0e4a9aa0acb0478340d5cee0939a7682']; a jóslat hash-éből várt: ['d2d_hw6', 'psha_a_2a2825c72cce999da5e6597012ae0dca', 'psha_b_0e4a9aa0acb0478340d5cee0939a7682']; egyezés: igen.

## Karok átlaga a 15 példányon (százalék; ± binomiális SE az átlagra / példányok közti SE)

| Kar | érvényes | nyers P(opt) | utószűrt P(opt) |
|---|---|---|---|
| cp_seq_r3 | 36,36 ± 0,27 / 0,43 | 3,98 ± 0,11 / 0,27 | 10,90 ± 0,29 / 0,67 |
| pen_r3_lam0.5gmax | 9,76 ± 0,17 / 0,59 | 0,81 ± 0,05 / 0,12 | 7,89 ± 0,49 / 1,04 |
| pen_r6_lam0.5gmax | 12,79 ± 0,19 / 0,56 | 1,26 ± 0,06 / 0,13 | 9,77 ± 0,47 / 0,88 |
| pen_r3_lamgmax+1 | 21,44 ± 0,23 / 0,47 | 0,68 ± 0,05 / 0,07 | 3,15 ± 0,21 / 0,31 |

## Páros különbségek (KM − pen, százalékpont)

| pen-kar | mérőszám | átlag | 95% CI (páros t) | 95% CI (példány + shot bootstrap) | győzelem / vereség / döntetlen |
|---|---|---|---|---|---|
| pen_r3_lam0.5gmax | nyers | 3,17 | [2,58; 3,76] | [2,60; 3,75] | 15 / 0 / 0 |
| pen_r3_lam0.5gmax | utószűrt | 3,01 | [0,77; 5,24] | [0,63; 5,14] | 12 / 3 / 0 |
| pen_r6_lam0.5gmax | nyers | 2,71 | [2,12; 3,31] | [2,14; 3,32] | 15 / 0 / 0 |
| pen_r6_lam0.5gmax | utószűrt | 1,12 | [-1,08; 3,32] | [-1,15; 3,33] | 10 / 5 / 0 |
| pen_r3_lamgmax+1 | nyers | 3,30 | [2,73; 3,86] | [2,76; 3,86] | 15 / 0 / 0 |
| pen_r3_lamgmax+1 | utószűrt | 7,74 | [6,32; 9,16] | [6,35; 9,19] | 15 / 0 / 0 |

(Bootstrap: 10000 replikáció, mag 20261125; leíró. Utószűrt: ha egy áramkörben nincs érvényes minta, értéke 0.)

## R4 részletei: mért 15 példányos átlag a jósolt sávban (százalék)

| Kar | mennyiség | jóslat | sáv | mért | sávban |
|---|---|---|---|---|---|
| cp_seq_r3 | érvényes | 36,85 | [29,48; 44,21] | 36,36 | igen |
| cp_seq_r3 | utószűrt P(opt) | 12,18 | [9,74; 14,61] | 10,90 | igen |
| pen_r3_lam0.5gmax | érvényes | 9,98 | [7,98; 11,98] | 9,76 | igen |
| pen_r3_lam0.5gmax | utószűrt P(opt) | 6,48 | [5,18; 7,77] | 7,89 | NEM |
| pen_r6_lam0.5gmax | érvényes | 14,09 | [11,27; 16,91] | 12,79 | igen |
| pen_r6_lam0.5gmax | utószűrt P(opt) | 8,58 | [6,87; 10,30] | 9,77 | igen |
| pen_r3_lamgmax+1 | érvényes | 20,14 | [16,12; 24,17] | 21,44 | igen |
| pen_r3_lamgmax+1 | utószűrt P(opt) | 3,06 | [2,06; 4,06] | 3,15 | igen |

## Példányonként (százalék; ± binomiális SE)

| Mag | Kar | érvényes | nyers P(opt) | utószűrt P(opt) | ideális utószűrt | CZ |
|---|---|---|---|---|---|---|
| 1039 | cp_seq_r3 | 35,11 ± 1,05 | 3,66 ± 0,42 | 10,43 ± 1,14 | 15,25 | 393 |
| 1039 | pen_r3_lam0.5gmax | 13,67 ± 0,76 | 1,46 ± 0,27 | 10,71 ± 1,85 | 11,34 | 338 |
| 1039 | pen_r6_lam0.5gmax | 15,58 ± 0,80 | 2,10 ± 0,32 | 13,48 ± 1,91 | 21,99 | 682 |
| 1039 | pen_r3_lamgmax+1 | 24,32 ± 0,95 | 1,27 ± 0,25 | 5,22 ± 1,00 | 4,46 | 338 |
| 1040 | cp_seq_r3 | 35,06 ± 1,05 | 3,61 ± 0,41 | 10,31 ± 1,13 | 11,55 | 393 |
| 1040 | pen_r3_lam0.5gmax | 10,16 ± 0,67 | 1,03 ± 0,22 | 10,10 ± 2,09 | 9,02 | 338 |
| 1040 | pen_r6_lam0.5gmax | 8,15 ± 0,60 | 0,34 ± 0,13 | 4,19 ± 1,55 | 24,04 | 682 |
| 1040 | pen_r3_lamgmax+1 | 19,48 ± 0,88 | 0,49 ± 0,15 | 2,51 ± 0,78 | 3,27 | 338 |
| 1041 | cp_seq_r3 | 35,16 ± 1,06 | 2,83 ± 0,37 | 8,06 ± 1,01 | 9,95 | 393 |
| 1041 | pen_r3_lam0.5gmax | 6,59 ± 0,55 | 0,20 ± 0,10 | 2,96 ± 1,46 | 9,04 | 338 |
| 1041 | pen_r6_lam0.5gmax | 11,43 ± 0,70 | 1,17 ± 0,24 | 10,26 ± 1,98 | 18,40 | 682 |
| 1041 | pen_r3_lamgmax+1 | 19,48 ± 0,88 | 0,54 ± 0,16 | 2,76 ± 0,82 | 2,95 | 338 |
| 1044 | cp_seq_r3 | 35,11 ± 1,05 | 3,03 ± 0,38 | 8,62 ± 1,05 | 11,57 | 393 |
| 1044 | pen_r3_lam0.5gmax | 10,74 ± 0,68 | 0,54 ± 0,16 | 5,00 ± 1,47 | 8,30 | 338 |
| 1044 | pen_r6_lam0.5gmax | 15,58 ± 0,80 | 1,12 ± 0,23 | 7,21 ± 1,45 | 19,93 | 682 |
| 1044 | pen_r3_lamgmax+1 | 22,31 ± 0,92 | 0,63 ± 0,18 | 2,84 ± 0,78 | 3,55 | 338 |
| 1045 | cp_seq_r3 | 35,55 ± 1,06 | 3,56 ± 0,41 | 10,03 ± 1,11 | 14,99 | 393 |
| 1045 | pen_r3_lam0.5gmax | 9,42 ± 0,65 | 0,49 ± 0,15 | 5,18 ± 1,60 | 12,11 | 338 |
| 1045 | pen_r6_lam0.5gmax | 14,75 ± 0,78 | 1,32 ± 0,25 | 8,94 ± 1,64 | 23,06 | 682 |
| 1045 | pen_r3_lamgmax+1 | 20,31 ± 0,89 | 0,34 ± 0,13 | 1,68 ± 0,63 | 4,21 | 338 |
| 1047 | cp_seq_r3 | 35,55 ± 1,06 | 2,15 ± 0,32 | 6,04 ± 0,88 | 12,23 | 393 |
| 1047 | pen_r3_lam0.5gmax | 10,89 ± 0,69 | 1,37 ± 0,26 | 12,56 ± 2,22 | 8,90 | 338 |
| 1047 | pen_r6_lam0.5gmax | 13,67 ± 0,76 | 0,88 ± 0,21 | 6,43 ± 1,47 | 21,26 | 682 |
| 1047 | pen_r3_lamgmax+1 | 25,15 ± 0,96 | 0,68 ± 0,18 | 2,72 ± 0,72 | 3,86 | 338 |
| 1048 | cp_seq_r3 | 35,35 ± 1,06 | 4,00 ± 0,43 | 11,33 ± 1,18 | 13,34 | 393 |
| 1048 | pen_r3_lam0.5gmax | 7,47 ± 0,58 | 0,29 ± 0,12 | 3,92 ± 1,57 | 12,39 | 338 |
| 1048 | pen_r6_lam0.5gmax | 11,08 ± 0,69 | 0,63 ± 0,18 | 5,73 ± 1,54 | 26,38 | 682 |
| 1048 | pen_r3_lamgmax+1 | 20,75 ± 0,90 | 0,54 ± 0,16 | 2,59 ± 0,77 | 3,61 | 338 |
| 1050 | cp_seq_r3 | 37,16 ± 1,07 | 4,64 ± 0,46 | 12,48 ± 1,20 | 13,68 | 393 |
| 1050 | pen_r3_lam0.5gmax | 14,06 ± 0,77 | 1,51 ± 0,27 | 10,76 ± 1,83 | 10,79 | 338 |
| 1050 | pen_r6_lam0.5gmax | 15,38 ± 0,80 | 1,86 ± 0,30 | 12,06 ± 1,84 | 17,12 | 682 |
| 1050 | pen_r3_lamgmax+1 | 23,24 ± 0,93 | 1,07 ± 0,23 | 4,62 ± 0,96 | 4,48 | 338 |
| 1051 | cp_seq_r3 | 38,43 ± 1,07 | 4,35 ± 0,45 | 11,31 ± 1,13 | 11,88 | 393 |
| 1051 | pen_r3_lam0.5gmax | 9,67 ± 0,65 | 0,44 ± 0,15 | 4,55 ± 1,48 | 8,49 | 338 |
| 1051 | pen_r6_lam0.5gmax | 12,26 ± 0,72 | 0,83 ± 0,20 | 6,77 ± 1,59 | 20,68 | 682 |
| 1051 | pen_r3_lamgmax+1 | 19,63 ± 0,88 | 0,73 ± 0,19 | 3,73 ± 0,95 | 4,03 | 338 |
| 1057 | cp_seq_r3 | 36,57 ± 1,06 | 5,71 ± 0,51 | 15,62 ± 1,33 | 17,50 | 393 |
| 1057 | pen_r3_lam0.5gmax | 7,96 ± 0,60 | 1,17 ± 0,24 | 14,72 ± 2,78 | 13,52 | 338 |
| 1057 | pen_r6_lam0.5gmax | 12,99 ± 0,74 | 1,22 ± 0,24 | 9,40 ± 1,79 | 34,47 | 682 |
| 1057 | pen_r3_lamgmax+1 | 21,63 ± 0,91 | 0,59 ± 0,17 | 2,71 ± 0,77 | 4,14 | 338 |
| 1060 | cp_seq_r3 | 35,84 ± 1,06 | 4,54 ± 0,46 | 12,67 ± 1,23 | 17,83 | 393 |
| 1060 | pen_r3_lam0.5gmax | 9,03 ± 0,63 | 1,27 ± 0,25 | 14,05 ± 2,56 | 13,64 | 338 |
| 1060 | pen_r6_lam0.5gmax | 12,45 ± 0,73 | 1,51 ± 0,27 | 12,16 ± 2,05 | 33,83 | 682 |
| 1060 | pen_r3_lamgmax+1 | 19,34 ± 0,87 | 1,07 ± 0,23 | 5,56 ± 1,15 | 5,18 | 338 |
| 1061 | cp_seq_r3 | 40,53 ± 1,08 | 3,96 ± 0,43 | 9,76 ± 1,03 | 10,54 | 393 |
| 1061 | pen_r3_lam0.5gmax | 8,98 ± 0,63 | 0,59 ± 0,17 | 6,52 ± 1,82 | 7,01 | 338 |
| 1061 | pen_r6_lam0.5gmax | 9,52 ± 0,65 | 1,27 ± 0,25 | 13,33 ± 2,43 | 18,80 | 682 |
| 1061 | pen_r3_lamgmax+1 | 23,00 ± 0,93 | 0,73 ± 0,19 | 3,18 ± 0,81 | 3,40 | 338 |
| 1062 | cp_seq_r3 | 34,77 ± 1,05 | 3,27 ± 0,39 | 9,41 ± 1,09 | 10,73 | 393 |
| 1062 | pen_r3_lam0.5gmax | 6,64 ± 0,55 | 0,15 ± 0,08 | 2,21 ± 1,26 | 8,55 | 338 |
| 1062 | pen_r6_lam0.5gmax | 12,06 ± 0,72 | 2,00 ± 0,31 | 16,60 ± 2,37 | 21,44 | 682 |
| 1062 | pen_r3_lamgmax+1 | 20,56 ± 0,89 | 0,24 ± 0,11 | 1,19 ± 0,53 | 2,98 | 338 |
| 1063 | cp_seq_r3 | 36,62 ± 1,06 | 4,20 ± 0,44 | 11,47 ± 1,16 | 12,65 | 393 |
| 1063 | pen_r3_lam0.5gmax | 12,26 ± 0,72 | 0,98 ± 0,22 | 7,97 ± 1,71 | 9,61 | 338 |
| 1063 | pen_r6_lam0.5gmax | 14,11 ± 0,77 | 1,27 ± 0,25 | 9,00 ± 1,68 | 20,66 | 682 |
| 1063 | pen_r3_lamgmax+1 | 20,65 ± 0,89 | 0,59 ± 0,17 | 2,84 ± 0,81 | 3,52 | 338 |
| 1064 | cp_seq_r3 | 38,62 ± 1,08 | 6,15 ± 0,53 | 15,93 ± 1,30 | 17,20 | 393 |
| 1064 | pen_r3_lam0.5gmax | 8,89 ± 0,63 | 0,63 ± 0,18 | 7,14 ± 1,91 | 13,04 | 338 |
| 1064 | pen_r6_lam0.5gmax | 12,79 ± 0,74 | 1,42 ± 0,26 | 11,07 ± 1,94 | 33,88 | 682 |
| 1064 | pen_r3_lamgmax+1 | 21,68 ± 0,91 | 0,68 ± 0,18 | 3,15 ± 0,83 | 4,77 | 338 |

## Horgonyok (mag 1013) a hw5-höz képest

| Áramkör | mérőszám | hw5 | most | különbség (z) |
|---|---|---|---|---|
| cp_seq_r3_seed1013 | érvényes | 39,70 | 37,89 | -1,81 (-1,2) |
| cp_seq_r3_seed1013 | nyers P(opt) | 6,30 | 5,91 | -0,39 (-0,5) |
| cp_seq_r3_seed1013 | utószűrt P(opt) | 15,87 | 15,59 | -0,27 (-0,2) |
| pen_r3_seed1013 | érvényes | 32,52 | 31,15 | -1,37 (-0,9) |
| pen_r3_seed1013 | nyers P(opt) | 0,73 | 0,34 | -0,39 (-1,7) |
| pen_r3_seed1013 | utószűrt P(opt) | 2,25 | 1,10 | -1,16 (-1,6) |

## Leíró jóslatok (nem döntenek)

```json
{
 "R1": {
  "comparison": "cp_seq_r3 - pen_r3_lam0.5gmax, utószűrt P(opt)",
  "pred_mean_diff": 0.057002491042233726,
  "pred_t_ci95": [
   0.0436573544695835,
   0.07034762761488396
  ],
  "expected_wins": 15,
  "expected_ci_above_zero": true,
  "uncorrected_sim_mean_diff": 0.04237725417411605,
  "uncorrected_sim_t_ci95": [
   0.02962992302520976,
   0.05512458532302234
  ],
  "uncorrected_expected_wins": 15,
  "note": "a korrigált különbség példányonként c_KM x sim_A - c_pen x sim_pen; a CI a példányok közti szórásból (páros t), a mintavételi zaj nélkül"
 },
 "R2": {
  "comparison": "cp_seq_r3 - pen_r6_lam0.5gmax, utószűrt P(opt)",
  "pred_mean_diff": 0.03593298374671732,
  "pred_t_ci95": [
   0.027671453247147745,
   0.0441945142462869
  ],
  "expected_wins": 15,
  "expected_ci_above_zero": true,
  "uncorrected_sim_mean_diff": 0.020444159196510266,
  "uncorrected_sim_t_ci95": [
   0.012041045212524217,
   0.028847273180496315
  ],
  "uncorrected_expected_wins": 12,
  "note": "a korrigált különbség példányonként c_KM x sim_A - c_pen x sim_pen; a CI a példányok közti szórásból (páros t), a mintavételi zaj nélkül"
 },
 "R3": {
  "comparison": "nyers P(opt): A > pen, várt győzelemszám a 15-ből",
  "per_arm": {
   "pen_r3_lam0.5gmax": {
    "expected_wins_corrected": 15,
    "expected_wins_uncorrected": 15
   },
   "pen_r6_lam0.5gmax": {
    "expected_wins_corrected": 15,
    "expected_wins_uncorrected": 15
   },
   "pen_r3_lamgmax+1": {
    "expected_wins_corrected": 15,
    "expected_wins_uncorrected": 15
   }
  }
 }
}
```

## Ítélet

| Szabály | Mit mér | Eredmény | Ítélet |
|---|---|---|---|
| R1 (elsődleges) | A − B utószűrt, páros t 95% CI | átlag 3,01 pp, CI [0,77; 5,24], 12/15 győzelem | **teljesül (KM jobb)** |
| R2 | A − C utószűrt, páros t 95% CI | átlag 1,12 pp, CI [-1,08; 3,32], 10/15 győzelem | **döntetlen (a CI átfedi a 0-t)** |
| R3 | nyers P(opt): A > B, C, D, mind ≥ 12/15 | pen_r3_lam0.5gmax: 15/15; pen_r6_lam0.5gmax: 15/15; pen_r3_lamgmax+1: 15/15 | **teljesül** |
| R4 | érvényes és utószűrt átlag a sávban; kell: legfeljebb 2 kívül a 8 párból | 1 kívül | **teljesül** |
| R5 | KM-horgony érvényes aránya 39,7% ± 5,0 pp | 37,89% (eltérés 1,81 pp) | **teljesül (nincs drift)** |
