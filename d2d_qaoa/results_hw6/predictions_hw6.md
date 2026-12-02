# Jóslat és döntési szabályok a hetedik kingstoni futásra (hw6)

- **Készült:** 2026-11-25 17:17:21 +0100 (UTC 2026-11-25T16:17:21Z), a futás **előtt**. Semmi nem lett beküldve.
- **`predictions_hw6.json` SHA-256:** `2a2825c72cce999da5e6597012ae0dca0e4a9aa0acb0478340d5cee0939a7682`; ez kerül a job tagjeibe (`psha_a_…`, `psha_b_…`), így az IBM szerver rögzíti, hogy a jóslat a job létrehozásakor már létezett.
- Rögzített hash-ek a JSON-ban: `predict_hw6.py`, `hw/package_meta.json`, `hw/run_ibm_hw6.py`, `eval_hw6.py`, `terv_hw6.md` (`7b1e66d832aa556f5f16113c30639fd462ad2a59bb6e294ec23c916cb16aa50f`), `lambda_noisy.json`, `calib_hw5_noisy.json`.

## Szabályok (a terv_hw6.md-ből)

- **R1 (elsődleges):** A (cp_seq_r3) − B (pen_r3_lam0.5gmax) utószűrt P(opt)-különbség, páros t 95% CI: > 0 teljesül; < 0 a pen jobb; átfedi a 0-t: döntetlen.
- **R2:** ugyanez A − C (pen_r6_lam0.5gmax).
- **R3:** nyers P(opt): A > B, A > C, A > D, mindegyik ≥ 12/15 példányon.
- **R4:** a 4 kar érvényes aránya és utószűrt P(opt)-ja (15 példányos átlag) a sávban; a 8 párból legfeljebb 2 lehet kívül. Sáv = jóslat ± max(2·SE, 20%, 1 pp).
- **R5:** a KM-horgony érvényes aránya 39,7% ± 5 pont.

## Korrekciós szorzók (hw5 mért / szimulált, 10 példány)

| Módszer | mennyiség | hw5 mért | szimulált | c |
|---|---|---|---|---|
| KM | érvényes | 37,42% | 35,57% | 1,0519 |
| KM | utószűrt P(opt) | 13,43% | 12,11% | 1,1090 |
| pen | érvényes | 33,33% | 28,00% | 1,1907 |
| pen | utószűrt P(opt) | 1,90% | 1,98% | 0,9606 |

## Jóslat és sáv karonként (15 példányos átlag, százalék)

| Kar | mennyiség | korrekció nélküli szimuláció | c | jóslat | sáv |
|---|---|---|---|---|---|
| cp_seq_r3 | érvényes | 35,03 (SE 0,20) | 1,0519 | 36,85 | [29,48; 44,21] (20%) |
| cp_seq_r3 | utószűrt P(opt) | 10,98 (SE 0,55) | 1,1090 | 12,18 | [9,74; 14,61] (20%) |
| pen_r3_lam0.5gmax | érvényes | 8,38 (SE 0,50) | 1,1907 | 9,98 | [7,98; 11,98] (20%) |
| pen_r3_lam0.5gmax | utószűrt P(opt) | 6,74 (SE 0,52) | 0,9606 | 6,48 | [5,18; 7,77] (20%) |
| pen_r6_lam0.5gmax | érvényes | 11,83 (SE 0,48) | 1,1907 | 14,09 | [11,27; 16,91] (20%) |
| pen_r6_lam0.5gmax | utószűrt P(opt) | 8,94 (SE 0,68) | 0,9606 | 8,58 | [6,87; 10,30] (20%) |
| pen_r3_lamgmax+1 | érvényes | 16,92 (SE 0,43) | 1,1907 | 20,14 | [16,12; 24,17] (20%) |
| pen_r3_lamgmax+1 | utószűrt P(opt) | 3,19 (SE 0,21) | 0,9606 | 3,06 | [2,06; 4,06] (1 pp) |

## Leíró jóslatok (nem döntenek)

- **R1** (cp_seq_r3 - pen_r3_lam0.5gmax, utószűrt P(opt)): várt átlagkülönbség 5,70 pp, várt páros-t CI [4,37; 7,03], várt győzelem 15/15; a CI 0 fölött várható: igen. (Korrekció nélkül: 4,24 pp, [2,96; 5,51], 15/15.)
- **R2** (cp_seq_r3 - pen_r6_lam0.5gmax, utószűrt P(opt)): várt átlagkülönbség 3,59 pp, várt páros-t CI [2,77; 4,42], várt győzelem 15/15; a CI 0 fölött várható: igen. (Korrekció nélkül: 2,04 pp, [1,20; 2,88], 12/15.)
- **R3** várt nyers győzelemszám (korrigált / korrekció nélkül): A>pen_r3_lam0.5gmax: 15/15 / 15/15, A>pen_r6_lam0.5gmax: 15/15 / 15/15, A>pen_r3_lamgmax+1: 15/15 / 15/15.
