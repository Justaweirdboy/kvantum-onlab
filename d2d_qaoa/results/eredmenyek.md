# D2D QAOA eredmények

Beállítás: restarts=3, maxiter=150, shots=4096, r in [1, 2, 3], seedek: [0, 1, 2, 3, 4]. Átlag ± szórás (populációs szórás, ddof=0) a seedek felett. Futási idő: 721 s.

## Futtatások (változat, r)

| p | m | qubit | r | változat | érvényes | optimális | minőség | legjobb találat optimális | tanítási idő [s] |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 2 | 9 | 1 | Büntetőtagos (referencia) | 0.237 ± 0.103 | 0.014 ± 0.013 | 0.172 ± 0.074 | 1.00 | 0.4 |
| 3 | 2 | 9 | 1 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.260 ± 0.213 | 0.847 ± 0.082 | 1.00 | 1.0 |
| 3 | 2 | 9 | 2 | Büntetőtagos (referencia) | 0.590 ± 0.150 | 0.066 ± 0.036 | 0.441 ± 0.103 | 1.00 | 1.6 |
| 3 | 2 | 9 | 2 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.300 ± 0.169 | 0.865 ± 0.053 | 1.00 | 2.0 |
| 3 | 2 | 9 | 3 | Büntetőtagos (referencia) | 0.632 ± 0.241 | 0.108 ± 0.040 | 0.503 ± 0.172 | 1.00 | 2.6 |
| 3 | 2 | 9 | 3 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.404 ± 0.157 | 0.899 ± 0.030 | 1.00 | 2.6 |
| 4 | 2 | 12 | 1 | Büntetőtagos (referencia) | 0.175 ± 0.036 | 0.003 ± 0.004 | 0.123 ± 0.025 | 1.00 | 0.6 |
| 4 | 2 | 12 | 1 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.178 ± 0.125 | 0.878 ± 0.067 | 1.00 | 1.3 |
| 4 | 2 | 12 | 2 | Büntetőtagos (referencia) | 0.493 ± 0.227 | 0.041 ± 0.047 | 0.363 ± 0.142 | 1.00 | 2.5 |
| 4 | 2 | 12 | 2 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.171 ± 0.078 | 0.857 ± 0.060 | 1.00 | 3.0 |
| 4 | 2 | 12 | 3 | Büntetőtagos (referencia) | 0.479 ± 0.197 | 0.057 ± 0.038 | 0.382 ± 0.112 | 1.00 | 3.4 |
| 4 | 2 | 12 | 3 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.205 ± 0.035 | 0.888 ± 0.037 | 1.00 | 3.7 |
| 5 | 2 | 15 | 1 | Büntetőtagos (referencia) | 0.141 ± 0.039 | 0.004 ± 0.003 | 0.099 ± 0.028 | 0.60 | 1.7 |
| 5 | 2 | 15 | 1 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.076 ± 0.087 | 0.814 ± 0.063 | 1.00 | 4.3 |
| 5 | 2 | 15 | 2 | Büntetőtagos (referencia) | 0.224 ± 0.168 | 0.013 ± 0.011 | 0.176 ± 0.132 | 1.00 | 8.2 |
| 5 | 2 | 15 | 2 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.161 ± 0.181 | 0.852 ± 0.058 | 1.00 | 11.4 |
| 5 | 2 | 15 | 3 | Büntetőtagos (referencia) | 0.419 ± 0.291 | 0.024 ± 0.019 | 0.325 ± 0.198 | 1.00 | 14.5 |
| 5 | 2 | 15 | 3 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.208 ± 0.106 | 0.887 ± 0.043 | 1.00 | 15.4 |
| 4 | 3 | 16 | 1 | Büntetőtagos (referencia) | 0.130 ± 0.046 | 0.015 ± 0.009 | 0.097 ± 0.034 | 0.80 | 2.2 |
| 4 | 3 | 16 | 1 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.253 ± 0.114 | 0.896 ± 0.046 | 1.00 | 3.6 |
| 4 | 3 | 16 | 2 | Büntetőtagos (referencia) | 0.140 ± 0.112 | 0.025 ± 0.019 | 0.108 ± 0.080 | 1.00 | 9.8 |
| 4 | 3 | 16 | 2 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.374 ± 0.088 | 0.934 ± 0.019 | 1.00 | 11.5 |
| 4 | 3 | 16 | 3 | Büntetőtagos (referencia) | 0.171 ± 0.114 | 0.036 ± 0.039 | 0.132 ± 0.079 | 1.00 | 16.5 |
| 4 | 3 | 16 | 3 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.308 ± 0.147 | 0.909 ± 0.028 | 1.00 | 16.3 |

## Legjobb r változatonként (az ábra alapja; kiválasztás: legnagyobb átlagos minőség)

| p | m | változat | legjobb r | érvényes | optimális | minőség |
|---|---|---|---|---|---|---|
| 3 | 2 | Büntetőtagos (referencia) | 3 | 0.632 ± 0.241 | 0.108 ± 0.040 | 0.503 ± 0.172 |
| 3 | 2 | Kényszermegőrző (XY) | 3 | 1.000 ± 0.000 | 0.404 ± 0.157 | 0.899 ± 0.030 |
| 4 | 2 | Büntetőtagos (referencia) | 3 | 0.479 ± 0.197 | 0.057 ± 0.038 | 0.382 ± 0.112 |
| 4 | 2 | Kényszermegőrző (XY) | 3 | 1.000 ± 0.000 | 0.205 ± 0.035 | 0.888 ± 0.037 |
| 5 | 2 | Büntetőtagos (referencia) | 3 | 0.419 ± 0.291 | 0.024 ± 0.019 | 0.325 ± 0.198 |
| 5 | 2 | Kényszermegőrző (XY) | 3 | 1.000 ± 0.000 | 0.208 ± 0.106 | 0.887 ± 0.043 |
| 4 | 3 | Büntetőtagos (referencia) | 3 | 0.171 ± 0.114 | 0.036 ± 0.039 | 0.132 ± 0.079 |
| 4 | 3 | Kényszermegőrző (XY) | 2 | 1.000 ± 0.000 | 0.374 ± 0.088 | 0.934 ± 0.019 |

## Alapvonalak és mohó algoritmus

| p | m | optimum (átlag) | legrosszabb érvényes (átlag) | optimális megoldások száma (átlag) | véletlen P(opt) | véletlen minőség | mohó költség (átlag) | mohó rés (abs, átlag) | mohó rés (rel, átlag) | mohó optimális (arány) |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 2 | 2.60 | 45.00 | 2.40 | 0.089 | 0.642 | 2.60 | 0.000 ± 0.000 | 0.000 ± 0.000 | 1.00 |
| 4 | 2 | 4.20 | 60.00 | 2.40 | 0.030 | 0.637 | 4.20 | 0.000 ± 0.000 | 0.000 ± 0.000 | 1.00 |
| 5 | 2 | 8.20 | 75.00 | 4.80 | 0.020 | 0.653 | 8.40 | 0.200 ± 0.400 | 0.022 ± 0.044 | 0.80 |
| 4 | 3 | 2.00 | 60.00 | 26.40 | 0.103 | 0.716 | 2.00 | 0.000 ± 0.000 | 0.000 ± 0.000 | 1.00 |

## Áramköri erőforrások (transzpilált, átlag a példányokon)

| p | m | qubit | r | változat | mélység | CZ |
|---|---|---|---|---|---|---|
| 3 | 2 | 9 | 1 | Büntetőtagos (referencia) | 146 | 63 |
| 3 | 2 | 9 | 1 | Kényszermegőrző (XY) | 186 | 99 |
| 3 | 2 | 9 | 2 | Büntetőtagos (referencia) | 276 | 117 |
| 3 | 2 | 9 | 2 | Kényszermegőrző (XY) | 335 | 192 |
| 3 | 2 | 9 | 3 | Büntetőtagos (referencia) | 379 | 177 |
| 3 | 2 | 9 | 3 | Kényszermegőrző (XY) | 479 | 282 |
| 4 | 2 | 12 | 1 | Büntetőtagos (referencia) | 214 | 117 |
| 4 | 2 | 12 | 1 | Kényszermegőrző (XY) | 306 | 177 |
| 4 | 2 | 12 | 2 | Büntetőtagos (referencia) | 396 | 234 |
| 4 | 2 | 12 | 2 | Kényszermegőrző (XY) | 501 | 342 |
| 4 | 2 | 12 | 3 | Büntetőtagos (referencia) | 488 | 396 |
| 4 | 2 | 12 | 3 | Kényszermegőrző (XY) | 620 | 504 |
| 5 | 2 | 15 | 1 | Büntetőtagos (referencia) | 285 | 187 |
| 5 | 2 | 15 | 1 | Kényszermegőrző (XY) | 404 | 259 |
| 5 | 2 | 15 | 2 | Büntetőtagos (referencia) | 503 | 383 |
| 5 | 2 | 15 | 2 | Kényszermegőrző (XY) | 690 | 506 |
| 5 | 2 | 15 | 3 | Büntetőtagos (referencia) | 777 | 594 |
| 5 | 2 | 15 | 3 | Kényszermegőrző (XY) | 1131 | 777 |
| 4 | 3 | 16 | 1 | Büntetőtagos (referencia) | 316 | 213 |
| 4 | 3 | 16 | 1 | Kényszermegőrző (XY) | 298 | 280 |
| 4 | 3 | 16 | 2 | Büntetőtagos (referencia) | 680 | 492 |
| 4 | 3 | 16 | 2 | Kényszermegőrző (XY) | 723 | 575 |
| 4 | 3 | 16 | 3 | Büntetőtagos (referencia) | 966 | 807 |
| 4 | 3 | 16 | 3 | Kényszermegőrző (XY) | 1031 | 822 |
