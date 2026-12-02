# Jóslat és döntési szabályok az ötödik hardveres futásra (új példányok, KM r = 3 és büntetőtagos r = 3)

- **Készült:** 2026-11-24 14:33:51 +0100 (UTC 2026-11-24T13:33:51Z), a futás **előtt**. Semmi nem lett beküldve.
- **`predictions_hw5.json` SHA-256:** `ced83dae55d4b3ecc42795deb565bd9526b6fc7d6531ec42203be415e41ae7e5`
- **`predict_hw5.py` SHA-256:** `309e3e0448bb0d879537b351108fb19dc7000d61981e86f804aee7f36bf3ebe4`
- **`hw/package_meta.json` SHA-256:** `b4fcfdab420bf14231b2f4bc43f41981d29c0162af9ca4e8d2c3ace77e366ef9`; **`hw/run_ibm_hw5.py`:** `8e0b4d8382b5a844a1a23449562d8367d7ef5a4e3c8c9a5b619ac97265640978` (bájtra azonos a `results_hw2/hw/run_ibm_hw2.py`-val).
- A fájl időbélyege önmagában nem bizonyíték; a fenti hash-t a beküldés előtt érdemes commitolni vagy elküldeni valakinek.
- Kiértékelés a futás után: `python results_hw5/eval_hw5.py RUN_DIR [--pred-sha HASH]` (a hash-t ellenőrzi).

## A futás

- **Egy job** (J6_newinst12): 37 áramkör × 2048 minta, 12 qubit, a rögzített gyűrű, **twirling ki, DD ki**.
- **Horgonyok:** a 2. futás csomagjának KM r = 3 és pen r = 3 áramkörei az 5 régi példányon (1013, 1016, 1019, 1020, 1021), 2 csak-W, 5 SPAM.
- **Új példányok:** a results_v3 példányfájl következő 10 (4,2)-es teszt-példánya, magok: 1022, 1026, 1029, 1031, 1032, 1033, 1035, 1036, 1037, 1038; KM r = 3 és pen r = 3 ugyanazzal a rögzített rámpával és lambda-szabállyal.
- **Becsült elszámolt idő:** 25.8 s (keret 45 s).

## Döntési szabályok (pontosan ezek)

- **H1 (elsődleges).** A 10 ÚJ példányon a KM r = 3 utószűrt P(opt)-ja nagyobb a pen r = 3 utószűrt P(opt)-jánál **legalább 8 példányon a 10-ből**, ÉS a páronkénti átlagkülönbség (KM − pen, utószűrt) 95%-os bootstrap-konfidenciaintervallumának alsó határa > 0 (újramintázás: áramkörönként a minták, multinomiális húzás az áramkör saját számlálásaiból, 10000 újramintázás, rögzített mag 20261124; percentilis-intervallum). Mindkettő teljesül → „KM jobb az új példányokon is”; különben jelentjük, melyik rész bukott.
- **H2.** A KM r = 3 nyers P(opt)-ja nagyobb a pen r = 3 nyers P(opt)-jánál legalább 8 példányon a 10 újból.
- **H3 (a zajszint általánosul).** A KM r = 3 érvényes aránya az új 10 példányon átlagosan 37,9% ± 5,0 százalékpont belül van; és a drift-ellenőrzés: a KM r = 3 érvényes aránya az 5 horgony-példányon átlagosan szintén 37,9% ± 5,0 százalékpont. Ha a horgonyok megbuknak, H1-H3 driftfigyelmeztetéssel együtt kerül jelentésre.
- **Döntés nélkül jelentjük:** a KM nyers P(opt) a 6,25%-os triviális alaphoz képest példányonként; az utószűrt / ideális arány; a horgonyok a 3. futáshoz képest példányonként.

## A hardveres jóslat (NYERS ARÁNYOSÍTÁS, nem modell)

A 3. futás (twirling ki) 5 régi példányra átlagolt értékeiből: az érvényes arány minden KM áramkörre ugyanaz (37,88%), minden pen áramkörre ugyanaz (31,38%). Az utószűrt P(opt) = az ideális utószűrt P(opt) × (a 3. futás átlagos utószűrt P(opt)-ja / az 5 régi példány átlagos ideális utószűrt P(opt)-ja), külön a KM-re és a pen-re. A nyers P(opt) = jósolt érvényes × jósolt utószűrt. **Ezek durva skálázások**: nem veszik figyelembe a példányfüggő zajt, a pen érvényes arányának példányfüggését, a driftet. A döntési szabályok nem rájuk épülnek.

| | KM r = 3 | pen r = 3 |
|---|---|---|
| 3. futás utószűrt P(opt) (átlag) | 12,74% | 1,75% |
| a 5 régi példány átlagos ideális utószűrt P(opt)-ja | 16,09% | 2,23% |
| skálázási arány | 0,792 | 0,785 |

| Példány | Csoport | CZ (KM / pen) | Ideális P(opt) KM / pen | Ideális érvényes pen | Ideális utószűrt KM / pen | Jósolt utószűrt KM / pen | Jósolt nyers KM / pen |
|---|---|---|---|---|---|---|---|
| 1013 | horgony | 393 / 338 | 18,35% / 1,29% | 53,9% | 18,35% / 2,38% | 14,54% / 1,87% | 5,51% / 0,59% |
| 1016 | horgony | 393 / 338 | 13,10% / 0,93% | 44,9% | 13,10% / 2,06% | 10,38% / 1,62% | 3,93% / 0,51% |
| 1019 | horgony | 393 / 338 | 14,27% / 1,00% | 49,6% | 14,27% / 2,01% | 11,30% / 1,58% | 4,28% / 0,50% |
| 1020 | horgony | 393 / 338 | 19,42% / 1,32% | 52,6% | 19,42% / 2,52% | 15,38% / 1,98% | 5,83% / 0,62% |
| 1021 | horgony | 393 / 338 | 15,31% / 1,17% | 53,9% | 15,31% / 2,17% | 12,13% / 1,70% | 4,59% / 0,53% |
| 1022 | új | 393 / 338 | 18,12% / 1,23% | 53,4% | 18,12% / 2,31% | 14,35% / 1,81% | 5,44% / 0,57% |
| 1026 | új | 393 / 338 | 16,44% / 1,16% | 55,2% | 16,44% / 2,11% | 13,02% / 1,66% | 4,93% / 0,52% |
| 1029 | új | 393 / 338 | 13,91% / 1,14% | 58,3% | 13,91% / 1,96% | 11,01% / 1,54% | 4,17% / 0,48% |
| 1031 | új | 393 / 338 | 20,31% / 1,28% | 53,7% | 20,31% / 2,39% | 16,09% / 1,88% | 6,09% / 0,59% |
| 1032 | új | 393 / 338 | 12,64% / 1,17% | 61,2% | 12,64% / 1,91% | 10,02% / 1,50% | 3,79% / 0,47% |
| 1033 | új | 393 / 338 | 18,21% / 1,25% | 52,6% | 18,21% / 2,38% | 14,42% / 1,87% | 5,46% / 0,59% |
| 1035 | új | 393 / 338 | 17,96% / 1,19% | 55,1% | 17,96% / 2,16% | 14,23% / 1,69% | 5,39% / 0,53% |
| 1036 | új | 393 / 338 | 10,50% / 1,14% | 57,1% | 10,50% / 1,99% | 8,31% / 1,56% | 3,15% / 0,49% |
| 1037 | új | 393 / 338 | 13,48% / 1,18% | 59,1% | 13,48% / 1,99% | 10,68% / 1,56% | 4,04% / 0,49% |
| 1038 | új | 393 / 338 | 12,90% / 1,14% | 55,3% | 12,90% / 2,06% | 10,22% / 1,62% | 3,87% / 0,51% |

A jóslat szerint az új példányokon a KM utószűrt P(opt) átlaga 12,23%, a pen-é 1,67% (KM > pen 10 példányon a 10-ből).
