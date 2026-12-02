# D2D QAOA eredmények

Beállítás: restarts=2, maxiter=150, shots=4096, r in [1, 2], seedek: [0, 1]. Átlag ± szórás (populációs szórás, ddof=0) a seedek felett. Futási idő: 6 s.

## Futtatások (változat, r)

| p | m | qubit | r | változat | érvényes | optimális | minőség | legjobb találat optimális | tanítási idő [s] |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 2 | 9 | 1 | Büntetőtagos (referencia) | 0.256 ± 0.007 | 0.012 ± 0.007 | 0.191 ± 0.004 | 1.00 | 0.3 |
| 3 | 2 | 9 | 1 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.491 ± 0.152 | 0.945 ± 0.005 | 1.00 | 0.6 |
| 3 | 2 | 9 | 2 | Büntetőtagos (referencia) | 0.443 ± 0.020 | 0.071 ± 0.031 | 0.326 ± 0.026 | 1.00 | 0.7 |
| 3 | 2 | 9 | 2 | Kényszermegőrző (XY) | 1.000 ± 0.000 | 0.335 ± 0.093 | 0.852 ± 0.039 | 1.00 | 1.1 |

## Legjobb r változatonként (az ábra alapja; kiválasztás: legnagyobb átlagos minőség)

| p | m | változat | legjobb r | érvényes | optimális | minőség |
|---|---|---|---|---|---|---|
| 3 | 2 | Büntetőtagos (referencia) | 2 | 0.443 ± 0.020 | 0.071 ± 0.031 | 0.326 ± 0.026 |
| 3 | 2 | Kényszermegőrző (XY) | 1 | 1.000 ± 0.000 | 0.491 ± 0.152 | 0.945 ± 0.005 |

## Alapvonalak és mohó algoritmus

| p | m | optimum (átlag) | legrosszabb érvényes (átlag) | optimális megoldások száma (átlag) | véletlen P(opt) | véletlen minőség | mohó költség (átlag) | mohó rés (abs, átlag) | mohó rés (rel, átlag) | mohó optimális (arány) |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 2 | 2.00 | 45.00 | 3.00 | 0.111 | 0.643 | 2.00 | 0.000 ± 0.000 | 0.000 ± 0.000 | 1.00 |

## Áramköri erőforrások (transzpilált, átlag a példányokon)

| p | m | qubit | r | változat | mélység | CZ |
|---|---|---|---|---|---|---|
| 3 | 2 | 9 | 1 | Büntetőtagos (referencia) | 146 | 63 |
| 3 | 2 | 9 | 1 | Kényszermegőrző (XY) | 186 | 99 |
| 3 | 2 | 9 | 2 | Büntetőtagos (referencia) | 276 | 117 |
| 3 | 2 | 9 | 2 | Kényszermegőrző (XY) | 335 | 192 |
