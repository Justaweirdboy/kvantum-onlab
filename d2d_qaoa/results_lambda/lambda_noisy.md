# Zajos (FakeKingston) KM vs erősebb büntetőtagos változatok

15 példány (seed: 1039, 1040, 1041, 1044, 1045, 1047, 1048, 1050, 1051, 1057, 1060, 1061, 1062, 1063, 1064), 12 qubit, p=4, m=2, FakeKingston density_matrix, ALAP, DD nélkül, 4096 minta, rögzített gyűrű/elrendezés, a legkevesebb CZ-t adó 10 fordítómag. Átlagok mellett példányszintű 95%-os t-CI.

## Konfigurációk

| konfiguráció | λ | Δγ | Δβ | rámpa forrása |
|---|---|---|---|---|
| KM r3 | KM | 2.01 | 0.235 | results_v3/ramp_selection.json |
| KM r6 | KM | 2.26 | 0.19 | results_v3/ramp_selection.json |
| pen r3 λ=2γmax | 2gmax | 1.76 | 0.54 | results_v3/ramp_selection.json |
| pen r3 λ=γmax+1 | gmax+1 | 1.94 | 0.58 | lambda_sens.json entries[3|gmax+1] (energiaszabály) |
| pen r3 λ=0.5γmax | 0.5gmax | 2.6 | 0.85 | lambda_penfair.json pen|r3 per_lambda[0.5gmax] utószűrt szabály (λ rögzítve) |
| pen r6 λ=γmax+1 | gmax+1 | 1.44 | 0.67 | results_v3/ramp_selection.json |
| pen r6 λ=0.75γmax | 0.75gmax | 1.62 | 0.67 | lambda_sens.json entries[6|0.75gmax] (energiaszabály) |
| pen r6 λ=0.5γmax | 0.5gmax | 3.2 | 0.9 | lambda_penfair.json pen|r6 per_lambda[0.5gmax] utószűrt szabály (λ rögzítve) |

## Fő táblázat (zajos: átlag [95% CI]; ideális: átlag)

| konfiguráció | CZ | érvényes (zajos) | nyers P(opt) zajos | utószűrt P(opt) zajos | érvényes ideális | nyers P(opt) ideális | utószűrt P(opt) ideális |
|---|---|---|---|---|---|---|---|
| KM r3 | 393 | 35,0% [34,6%; 35,5%] | 3,85% [3,43%; 4,26%] | 10,98% [9,80%; 12,16%] | 100,0% | 13,39% | 13,39% |
| KM r6 | 807 | 17,3% [16,9%; 17,8%] | 2,08% [1,72%; 2,45%] | 12,00% [9,93%; 14,08%] | 100,0% | 19,47% | 19,47% |
| pen r3 λ=2γmax | 338 | 28,1% [27,4%; 28,8%] | 0,55% [0,48%; 0,62%] | 1,96% [1,69%; 2,24%] | 55,1% | 1,14% | 2,07% |
| pen r3 λ=γmax+1 | 338 | 16,9% [16,0%; 17,8%] | 0,54% [0,46%; 0,62%] | 3,19% [2,73%; 3,65%] | 27,4% | 1,06% | 3,89% |
| pen r3 λ=0.5γmax | 338 | 8,4% [7,3%; 9,4%] | 0,57% [0,43%; 0,71%] | 6,74% [5,62%; 7,87%] | 8,9% | 0,92% | 10,38% |
| pen r6 λ=γmax+1 | 682 | 26,2% [25,7%; 26,7%] | 0,92% [0,82%; 1,03%] | 3,52% [3,12%; 3,92%] | 75,7% | 4,21% | 5,57% |
| pen r6 λ=0.75γmax | 682 | 23,4% [22,5%; 24,2%] | 1,20% [1,05%; 1,35%] | 5,12% [4,51%; 5,72%] | 61,4% | 4,88% | 7,97% |
| pen r6 λ=0.5γmax | 682 | 11,8% [10,8%; 12,9%] | 1,06% [0,87%; 1,25%] | 8,94% [7,49%; 10,39%] | 21,0% | 4,85% | 23,73% |

## Párosított különbségek: KM r3 − pen (KM-előny, százalékpont)

| pen-változat | nyers: átlag [95% CI] | KM győz (nyers) | utószűrt: átlag [95% CI] | KM győz (utószűrt) | ideális nyers Δ | ideális utószűrt Δ |
|---|---|---|---|---|---|---|
| pen r3 λ=2γmax | 3,30% [2,87%; 3,72%] | 15/15 | 9,02% [7,78%; 10,26%] | 15/15 | 12,25% | 11,33% |
| pen r3 λ=γmax+1 | 3,31% [2,92%; 3,69%] | 15/15 | 7,80% [6,75%; 8,84%] | 15/15 | 12,33% | 9,50% |
| pen r3 λ=0.5γmax | 3,27% [2,88%; 3,67%] | 15/15 | 4,24% [2,96%; 5,51%] | 15/15 | 12,47% | 3,01% |
| pen r6 λ=γmax+1 | 2,92% [2,55%; 3,30%] | 15/15 | 7,46% [6,42%; 8,50%] | 15/15 | 9,18% | 7,82% |
| pen r6 λ=0.75γmax | 2,65% [2,31%; 2,99%] | 15/15 | 5,86% [4,99%; 6,73%] | 15/15 | 8,51% | 5,42% |
| pen r6 λ=0.5γmax | 2,79% [2,49%; 3,08%] | 15/15 | 2,04% [1,20%; 2,88%] | 12/15 | 8,55% | -10,34% |

## Párosított különbségek: KM r6 − pen (KM-előny, százalékpont)

| pen-változat | nyers: átlag [95% CI] | KM győz (nyers) | utószűrt: átlag [95% CI] | KM győz (utószűrt) | ideális nyers Δ | ideális utószűrt Δ |
|---|---|---|---|---|---|---|
| pen r3 λ=2γmax | 1,53% [1,14%; 1,93%] | 15/15 | 10,04% [7,87%; 12,20%] | 15/15 | 18,33% | 17,40% |
| pen r3 λ=γmax+1 | 1,55% [1,19%; 1,90%] | 15/15 | 8,82% [6,84%; 10,79%] | 15/15 | 18,40% | 15,57% |
| pen r3 λ=0.5γmax | 1,51% [1,16%; 1,86%] | 15/15 | 5,26% [3,41%; 7,10%] | 15/15 | 18,54% | 9,08% |
| pen r6 λ=γmax+1 | 1,16% [0,82%; 1,50%] | 15/15 | 8,48% [6,54%; 10,42%] | 15/15 | 15,25% | 13,89% |
| pen r6 λ=0.75γmax | 0,89% [0,59%; 1,18%] | 14/15 | 6,88% [5,21%; 8,56%] | 15/15 | 14,58% | 11,50% |
| pen r6 λ=0.5γmax | 1,02% [0,77%; 1,28%] | 15/15 | 3,06% [1,92%; 4,21%] | 14/15 | 14,62% | -4,26% |

Megjegyzés: a KM r = 6 összevetése a r = 6-os pen-változatokkal a méltányos (azonos mélységű) pár; a KM r = 3 mindkét mélységű pen-változattal össze van vetve a fenti két táblázatban.

**Korlát:** a FakeKingston-modell nem tartalmaz áthallást (crosstalk) és koherens hibát. A korábbi mérések szerint a valódi gép twirling nélkül a KM r = 3-on kicsit jobb volt ennél a zajos szimulációnál (érvényes 37,6% a szimulált 34–36% helyett), ezért ez a jóslat inkább óvatos a KM-re nézve.

