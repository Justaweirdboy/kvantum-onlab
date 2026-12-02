# D2D QAOA, v2 példányok: eredmények

Példánygenerátor: a nyers interferencia log10-értéke min-max lineárisan képezve az 1..Q egészekre (Q=8), az összes (k,l,j), k≠l hármason; γ_k egész, egyenletes eloszlású: [1.25*Q, 3.75*Q] = [10.0, 30.0]; szűrés: megtartva, ha a mohó nem optimális és az egyenletes véletlen érvényes P(opt) ≤ 0.02.

Optimumban elutasítás aránya: megtartott példányokon 0.00, az összes átvizsgált példányon 0.00. (Elutasít az optimum, ha nincs elutasítás nélküli optimális kiosztás.)

## Szűrési napló

| p | m | kipróbált seed | megtartott | elvetett: mohó optimális | elvetett: véletlen P(opt) > 0,02 | mindkettő | megtartott seedek |
|---|---|---|---|---|---|---|---|
| 4 | 2 | 3 | 2 | 1 | 0 | 0 | [0, 2] |

## Klasszikus alapvonalak a megtartott példányokon

Átlag ± szórás (ddof=1) 5 példányon; arányok: a példányok hányadában találja el az optimumot.

| p | m | qubit | optimum (átl.) | optimális megoldások száma (átl.) | elutasít az optimum | mohó optimális | mohó+1-opt optimális | SA legjobb optimális | SA újraindítások találati aránya | véletlen érvényes P(opt) | véletlen elutasítás nélkül P(opt) | egyenletes 2^n bitmintán P(opt) | véletlen érvényes: átl. rel. többletköltség |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 2 | 12 | 14.00 | 1.00 | 0.00 | 0.00 | 0.00 | 1.00 | 1.000 ± 0.000 | 0.012 ± 0.000 | 0.062 ± 0.000 | 0.000 ± 0.000 | 1.500 ± 0.224 |

A mohó költség az optimumhoz képest (átlagos relatív többlet):

| p | m | mohó | mohó+1-opt | SA legjobb |
|---|---|---|---|---|
| 4 | 2 | 0.179 ± 0.152 | 0.179 ± 0.152 | 0.000 ± 0.000 |

## QAOA (ideális statevektor, 4096 minta); minden r, átlag ± szórás (ddof=1) 5 példányon

COBYLA, 3 újraindítás, maxiter = 75·2r. A büntetőtagos változatnál minden λ külön sorban; a λ-választás a fejléc táblában mérettől függően a legjobb átlagos P(opt)-ú (a referenciának kedvez).

| p | m | r | változat | λ | érvényes | P(opt) | P(opt ∣ érvényes) | átl. rel. többletköltség (érvényes mintákon) | minőség (régi) | nfev (átl.) | maxiter elérve |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 2 | 1 | Büntetőtagos | gmax+1 | 0.234 ± 0.017 | 0.004 ± 0.001 | 0.019 ± 0.003 | 1.356 ± 0.181 | 0.152 ± 0.007 | 123 | 0/2 |
| 4 | 2 | 1 | Büntetőtagos | 2gmax | 0.218 ± 0.075 | 0.002 ± 0.002 | 0.009 ± 0.007 | 1.713 ± 0.610 | 0.128 ± 0.068 | 120 | 0/2 |
| 4 | 2 | 1 | Kényszermegőrző | - | 1.000 ± 0.000 | 0.041 ± 0.051 | 0.041 ± 0.051 | 1.089 ± 0.754 | 0.728 ± 0.169 | 356 | 1/2 |
| 4 | 2 | 2 | Büntetőtagos | gmax+1 | 0.245 ± 0.277 | 0.006 ± 0.007 | 0.025 ± 0.000 | 1.646 ± 0.777 | 0.166 ± 0.201 | 718 | 2/2 |
| 4 | 2 | 2 | Büntetőtagos | 2gmax | 0.450 ± 0.419 | 0.003 ± 0.004 | 0.006 ± 0.002 | 1.552 ± 0.025 | 0.264 ± 0.238 | 404 | 1/2 |
| 4 | 2 | 2 | Kényszermegőrző | - | 1.000 ± 0.000 | 0.083 ± 0.085 | 0.083 ± 0.085 | 0.860 ± 0.286 | 0.775 ± 0.094 | 882 | 2/2 |

### Fejléc: büntetőtagos legjobb λ (mérettel) vs. kényszermegőrző vs. alapvonalak, P(opt)

| p | m | r | büntető (legjobb λ) | KM | KM ablació (γ=0, r=1) | mohó | mohó+1-opt | SA újraind. találat | véletlen érvényes | véletlen elut. nélkül | 2^n bitminta |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 2 | 1 | 0.004 ± 0.001 (λ=gmax+1) | 0.041 ± 0.051 | 0.015 ± 0.003 | 0.00 | 0.00 | 1.000 ± 0.000 | 0.012 ± 0.000 | 0.062 ± 0.000 | 0.000 ± 0.000 |
| 4 | 2 | 2 | 0.006 ± 0.007 (λ=gmax+1) | 0.083 ± 0.085 | - | 0.00 | 0.00 | 1.000 ± 0.000 | 0.012 ± 0.000 | 0.062 ± 0.000 | 0.000 ± 0.000 |

### Ablació: kényszermegőrző, γ=0 (csak keverő), r=1, β rácson

| p | m | érvényes | P(opt) | P(opt) pontosan | véletlen érvényes P(opt) |
|---|---|---|---|---|---|
| 4 | 2 | 1.000 ± 0.000 | 0.015 ± 0.003 | 0.017 ± 0.001 | 0.012 ± 0.000 |
