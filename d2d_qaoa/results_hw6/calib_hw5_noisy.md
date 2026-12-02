# A zajos szimuláció kalibrálása a hw5 mért értékeihez

- Módszer: `results_lambda/lambda_noisy.py` (importálva, nem módosítva): FakeKingston density_matrix, ALAP, DD nélkül, 4096 minta, rögzített gyűrű és elrendezés, 10 fordítómag. Seed-címke: `calibhw5`.
- Példányok: 1022, 1026, 1029, 1031, 1032, 1033, 1035, 1036, 1037, 1038 (a hw5 10 új példánya). Áramkörök: KM r = 3 és pen r = 3 (λ = 2γmax), a projekt rámpájával; egyeznek a `results_hw5/hw/qpy` logikai QPY-kkal (20/20).
- Mért oldal: `results_hw5\hw\runs\submit_20261124_150528\result_J6_newinst12__dc2pj9ts2omc738cdalg.json` (job dc2pj9ts2omc738cdalg), nyers countsból újraszámolva.

| Módszer | mennyiség | hw5 mért átlag | szimulált átlag | korrekciós szorzó c |
|---|---|---|---|---|
| KM | érvényes arány | 37,42% | 35,57% | 1,0519 |
| KM | utószűrt P(opt) | 13,43% | 12,11% | 1,1090 |
| KM | (tájékoztató) nyers P(opt) | 5,04% | 4,31% | 1,1701 |
| pen | érvényes arány | 33,33% | 28,00% | 1,1907 |
| pen | utószűrt P(opt) | 1,90% | 1,98% | 0,9606 |
| pen | (tájékoztató) nyers P(opt) | 0,63% | 0,55% | 1,1366 |

A döntéshez csak az érvényes arány és az utószűrt P(opt) szorzója számít; a nyers P(opt) csak tájékoztató.

