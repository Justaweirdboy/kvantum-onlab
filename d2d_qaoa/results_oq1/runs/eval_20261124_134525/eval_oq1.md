# OQ1 kiértékelés: IonQ Forte-1 vs ibm_kingston (1013-as példány)

Run: `submit_20261120_180859`, `submit_20261120_191255`; minták (kapott): w_only_r0_seed1013: 200, cp_seq_r3_seed1013: 300; configuration_data: `{}`; a jóslatfájl hash-e egyezik.

| Áramkör | 2q (IonQ / kingston CZ) | érvényes: IonQ / jóslat / kingston | nyers P(opt): IonQ / kingston | utószűrt P(opt): IonQ / kingston | ideális | P2 (modell) |
|---|---|---|---|---|---|---|
| w_only_r0_seed1013 | 16 / 40 | 54.5% ± 3.5 / 88.3% / 78.2% ± 0.9 | 0.00% ± 0.00 / 1.22% | 0.0% / 1.6% | 1.2% | elbukik |
| cp_seq_r3_seed1013 | 160 / 393 | 24.7% ± 2.5 / 49.6% / 38.7% ± 1.1 | 2.33% ± 0.87 / 6.15% | 9.5% / 15.9% | 18.4% | elbukik |

- **P1 (KM r = 3, jobb-e a kingstonnál):** d = -14.0 pont, 2s = 5.4 pont -> **rosszabb**.
- **P2 (modell):** elbukik (w_only_r0_seed1013, cp_seq_r3_seed1013; tűrés: 2·se + 5 pont).
- **Nyers P(opt):** csak kiírva; w_only_r0_seed1013: 200, cp_seq_r3_seed1013: 300 mintánál a 6,25%-os alapvonal átlépése nem dönthető el.
- **Út / kapuk:** w_only_r0_seed1013: teljes célgép, 2q=16, nem szabványos kapuk: nincs; cp_seq_r3_seed1013: csak CX-kapuk, 2q=160, nem szabványos kapuk: nincs
- **Kimeneti formátum:** w_only_r0_seed1013: bináris 12 bit; darabszám; cp_seq_r3_seed1013: bináris 12 bit; darabszám
- A kétqubites kapuszám a kliensoldali fordításé; az IonQ fordítója újrafordíthatja.
