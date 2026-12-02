# Q2 kontrasztjóslatok

Pont (százalékpont). M1; M1b = a T1-költség a Q1 várakozásához skálázva (leíró). A döntések a terv_q2_v2.md modellfüggetlen szabályai szerint születnek (H1a/b/c, H2: M-statisztika); az M1-jóslat csak leíró. Az 1016-os és 1019-es példány jóslata az 1013-as állapot átcímkézve; a p_opt jóslat nincs értékelve.

* **Q2-H1 (leíró M1):** explicit − explicit_delay -11.05, explicit_delay − merged -5.75 pont (döntés: CI-alapú, lásd a tervet)
* M1 érvényes arány: none 37.7, merged 36.3, explicit 19.5, explicit_delay 30.5; M1b: explicit − explicit_delay -13.85
* Q2-H2: Runtime-twirl − none: összevont-szerű M1 -1.41, explicit-szerű M1 -18.20 (Q1 hardver: −2,9 / −10,1; 3. futás Runtime-twirl: −11,25)
* Q2-H3 szivárgás nélküli modell-E: +0.000 pont; 2 SE = 0.71 pont
* Q2-H4: |C − A none| < 2 pont és |none_aa − none| < 2 pont (jóslat: 0)

## Összes kontraszt

| kontraszt | metrika | M1 jóslat | M1b | (b) burkoló |
|---|---|---|---|---|
| explicit - explicit_delay | valid | -11.05 | -13.85 | 8.75 |
| explicit - explicit_delay | w0 | +3.98 | +4.42 | 4.42 |
| explicit - explicit_delay | w2 | +3.44 | +3.96 | 5.04 |
| explicit - explicit_delay | p_opt_post | -1.32 | +0.31 | 3.22 |
| explicit - explicit_delay | p_opt_raw | -1.43 | -2.03 | 1.41 |
| merged - none | valid | -1.41 | -0.71 | 2.78 |
| merged - none | w0 | -1.91 | -1.28 | 0.96 |
| merged - none | w2 | +2.40 | +1.48 | 0.71 |
| merged - none | p_opt_post | +0.15 | +1.55 | 0.51 |
| merged - none | p_opt_raw | -0.10 | +0.54 | 0.17 |
| explicit - none | valid | -18.20 | -19.69 | 7.59 |
| explicit - none | w0 | +3.65 | +4.33 | 3.78 |
| explicit - none | w2 | +7.31 | +6.69 | 4.12 |
| explicit - none | p_opt_post | -1.95 | +0.47 | 3.58 |
| explicit - none | p_opt_raw | -2.43 | -2.85 | 1.05 |
| explicit_delay - none | valid | -7.16 | -5.84 | 3.09 |
| explicit_delay - none | w0 | -0.33 | -0.09 | 0.65 |
| explicit_delay - none | w2 | +3.87 | +2.73 | 0.93 |
| explicit_delay - none | p_opt_post | -0.63 | +0.17 | 0.36 |
| explicit_delay - none | p_opt_raw | -1.00 | -0.82 | 0.36 |
| explicit_delay - merged | valid | -5.75 | -5.13 | 0.35 |
| explicit_delay - merged | w0 | +1.57 | +1.19 | 0.32 |
| explicit_delay - merged | w2 | +1.47 | +1.25 | 0.22 |
| explicit_delay - merged | p_opt_post | -0.78 | -1.39 | 0.46 |
| explicit_delay - merged | p_opt_raw | -0.90 | -1.36 | 0.18 |
| leak_nomask - merged | valid | -0.86 | +nan | 0.00 |
| leak_nomask - merged | w0 | -0.26 | +nan | 0.00 |
| leak_nomask - merged | w2 | +0.69 | +nan | 0.00 |
| leak_nomask - merged | p_opt_post | -0.09 | +nan | 0.00 |
| leak_nomask - merged | p_opt_raw | -0.13 | +nan | 0.00 |
| leak_mask - leak_nomask | valid | -0.40 | +nan | 0.00 |
| leak_mask - leak_nomask | w0 | -0.49 | +nan | 0.00 |
| leak_mask - leak_nomask | w2 | +0.64 | +nan | 0.00 |
| leak_mask - leak_nomask | p_opt_post | +0.01 | +nan | 0.00 |
| leak_mask - leak_nomask | p_opt_raw | -0.04 | +nan | 0.00 |
| none_aa - none | valid | +0.00 | +0.00 | 0.00 |
| none_aa - none | w0 | +0.00 | +0.00 | 0.00 |
| none_aa - none | w2 | +0.00 | +0.00 | 0.00 |
| none_aa - none | p_opt_post | +0.00 | +0.00 | 0.00 |
| none_aa - none | p_opt_raw | +0.00 | +0.00 | 0.00 |
| none_C - none | valid | +0.00 | +0.00 | 0.00 |
| none_C - none | w0 | +0.00 | +0.00 | 0.00 |
| none_C - none | w2 | +0.00 | +0.00 | 0.00 |
| none_C - none | p_opt_post | +0.00 | +0.00 | 0.00 |
| none_C - none | p_opt_raw | +0.00 | +0.00 | 0.00 |
| runtime_twirl - none | valid | -1.41 | +nan | 16.80 |
| runtime_twirl - none | w0 | -1.91 | +nan | 5.56 |
| runtime_twirl - none | w2 | +2.40 | +nan | 4.91 |
| runtime_twirl - none | p_opt_post | +0.15 | +nan | 2.10 |
| runtime_twirl - none | p_opt_raw | -0.10 | +nan | 2.33 |
| runtime_twirl - none_C | valid | -1.41 | +nan | 16.80 |
| runtime_twirl - none_C | w0 | -1.91 | +nan | 5.56 |
| runtime_twirl - none_C | w2 | +2.40 | +nan | 4.91 |
| runtime_twirl - none_C | p_opt_post | +0.15 | +nan | 2.10 |
| runtime_twirl - none_C | p_opt_raw | -0.10 | +nan | 2.33 |
