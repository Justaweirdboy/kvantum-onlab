# Jóslat a harmadik hardveres futásra: mélység-sorozat twirling nélkül

- **Készült:** 2026-11-19 16:29:22 +0100 (UTC 2026-11-19T15:29:22Z), a futás **előtt**.
- **`predictions_hw3.json` SHA-256:** `983941e401efe9f2ee18d5ca90ee2d6408d3c9d467ca8b92e2915df41fff3ccc`
- **`predict_hw3.py` SHA-256:** `2384c578a1e25b0df34ebd6fe1b50edfd50f7f23b4da45f261a917fa68250799`
- **Alap:** a második futás (2026-11-19 16:18) twirlinges mélység-sorozata (J1) és a KM r = 3-as twirling-pár (J2_A1, J2_notwirl).

## A jóslat

- **P1, érvényes arány:** a twirling elhagyása CZ-nként állandó szorzóval javít. delta = 0.0904 %/CZ, a KM r = 3 párból. Ellenőrzésként ugyanez a csak W párból 0.0889 %/CZ, a γ = 0 párból 0.1386 %/CZ.
  A napi driftet az új futás twirlinges referenciája (KM r = 3 és csak W) méri, D(N) = exp(a + bN) alakban.
- **P2, utószűrt P(opt):** a twirling elhagyása nem változtat rajta.
- **Szabály:** a KM öt mélységét (r = 1, 2, 3, 4, 6) számoljuk. Egy jóslat megbukik, ha ebből 2 vagy több esik a 95%-os intervallumon kívül.
- **Ami nem számít bele:** a büntetőtagos, a csak W, a γ = 0 és a fordított előjelű áramkör (ezeket kiírjuk).

## Várt értékek drift nélkül (D = 1)

| Konfiguráció | r | CZ | Twirlinggel (16:18) érvényes | Jóslat twirling nélkül, érvényes | Utószűrt P(opt) (16:18 = jóslat) | Számít |
|---|---|---|---|---|---|---|
| cp_seq | 1 | 147 | 48,6% | 55,5% | 7,59% | igen |
| cp_seq | 2 | 269 | 36,1% | 46,0% | 9,51% | igen |
| cp_seq | 3 | 393 | 26,6% | 38,0% | 11,51% | igen |
| cp_seq | 4 | 522 | 17,7% | 28,4% | 11,80% | igen |
| cp_seq | 6 | 807 | 10,3% | 21,3% | 12,76% | igen |
| gamma0_cp_seq | 1 | 76 | 65,4% | 70,1% | 1,81% | nem |
| pen | 3 | 338 | 19,5% | 26,4% | 1,68% | nem |
| pen | 6 | 682 | 15,2% | 28,1% | 3,34% | nem |
| w_only | 0 | 40 | 73,7% | 76,5% | 1,09% | nem |
| wrong_cp_seq | 3 | 393 | 26,3% | 37,5% | 0,07% | nem |

Az intervallumok a kiértékeléskor készülnek, mert a drift-tag az új futás referenciájából jön; a számolás módja itt és a szkriptben rögzítve van.
