# Kihagyott fájlok

| Típus | Db | Össz-méret | Miért maradt ki | Újra-előállítás |
|---|---|---|---|---|
| `.qpy` (áramkörök) | 10790 | ~1,51 GB | túl nagy, gépi úton generált | a csomagok build-szkriptjeiből (`d2d_qaoa/**/build_*`, `*package*` szkriptek) |
| `.npz` (M1-eloszlások) | 1958 | ~112 MB | nagy, bináris, generált | a zajos szimulációból (a megfelelő `d2d_*noise*` / `*calib*` szkriptek) |
| JSON > 1 MB (nem illő névvel/mappában) | 29 | ~74,5 MB | méretkorlát (lista lent) | az adott elemző/sweep szkript újrafuttatásával |
| `.lock` | 18 | ~1 KB | lock-fájl | nem szükséges |
| `.ps1` | 2 | ~2 KB | PowerShell-szkript (kizárási lista) | nem szükséges |
| `.tm1kori` | 2 | ~22 KB | kizárási lista | régi köztes fájl |
| `.js`, `.jsonl` | 1+1 | ~19 KB | kizárási lista | nem szükséges |
| érzékeny nevű fájlok | 3 | ~7 KB | névszűrés (kulcs/privát/beszélgetés jellegű) | nem része a repónak |
| külső PDF-ek szövegkivonata (`d2d_qaoa/review_checks/*.txt`) | 2 | ~62 KB | harmadik fél dokumentuma (személyes adattal), nem terjeszthető | nem része a repónak; a hivatkozások a `research_notes/`-ban |
| gyökér: `.venv/`, `__pycache__/`, `beszamolo/`, `*.html`, `runB.log` | - | - | kizárási lista | `.venv`: `requirements.txt`; többi generált |

## Kihagyott, 1 MB-nál nagyobb JSON-ok (méret bájtban)
- `d2d_qaoa/hid_cikk/static_results.json` - 17821517
- `d2d_qaoa/hid_cikk/symptom.json` - 3146331
- `d2d_qaoa/hullam1/termikus/raw/scale_p4_5_6_7_8.json` - 1908388
- `d2d_qaoa/hullam2/nehezseg/sweep_gap_old.json` - 1198057
- `d2d_qaoa/hullam2/nehezseg/sweep_main.json` - 9526123
- `d2d_qaoa/hullam2/nehezseg/sweep_main_20.json` - 3174841
- `d2d_qaoa/hullam2/nehezseg/sweep_main_old.json` - 3011943
- `d2d_qaoa/hullam2/nehezseg/sweep_quant.json` - 3798656
- `d2d_qaoa/hullam2/nehezseg/sweep_quant_20.json` - 1267245
- `d2d_qaoa/hullam2/nehezseg/sweep_quant_old.json` - 1204197
- `d2d_qaoa/results_hw2/hw/runs/local_20261118_182020/submission.json` - 1104866
- `d2d_qaoa/results_hw2/hw/runs/local_20261119_153349/result_J3_q15__local-J3_q15.json` - 1166775
- `d2d_qaoa/results_hw2/hw/runs/local_20261119_153349/submission.json` - 1105917
- `d2d_qaoa/results_hw2/hw/runs/selftest_20261118_181747/submission.json` - 1070715
- `d2d_qaoa/results_hw2/hw/runs/selftest_20261119_153149/submission.json` - 1070715
- `d2d_qaoa/results_hw4/hw/runs/local_20261120_133025/submission.json` - 1076764
- `d2d_qaoa/results_hw5/hw/runs/local_20261124_143348/submission.json` - 1071045
- `d2d_qaoa/results_hw6/hw/runs/local_20261125_162447/result_J7_pen_lam12__local-J7_pen_lam12.json` - 1315255
- `d2d_qaoa/results_hw6/hw/runs/local_20261125_162447/submission.json` - 1087532
- `d2d_qaoa/results_v3/fixed_ramp.json` - 1227663
- `d2d_qaoa/results_v3/interp.json` - 1747828
- `d2d_qaoa/results_v3/hw/runs/local_20261118_141428/submission.json` - 1053312
- `d2d_qaoa/results_v3/hw/runs/local_20261118_153109/submission.json` - 1061284
- `d2d_qaoa/results_v3/hw/runs/local_20261118_154414/submission.json` - 1053416
- `d2d_qaoa/results_v3/hw/runs/local_20261118_154639/submission.json` - 1053416
- `d2d_qaoa/results_v3_quick/hw/runs/local_20261118_145932/submission.json` - 1053311
- `d2d_qaoa/tovabb/nehezseg_koltseg/heur_results.json` - 7484077
- `d2d_qaoa/tovabb/teljes_modell/csomag_tm4/circuits_manifest_tm4.json` - 1335187
- `d2d_qaoa/tovabb/teljes_modell/csomag_tm4/logs/circuits_manifest_tm4_448_nogo_0204.json` - 1334891
