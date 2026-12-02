# Hardverelőkészítés: 12 qubites v2 példányok, (4,2), seedek [0, 2]

Minden itt helyi szimuláció (FakeKingston, 156 qubit, heavy-hex); semmit nem küldtünk be IBM-hez. Átlag ± szórás (ddof=1) a példányokon. KM = kényszermegőrző.

## Alapvonalak

| véletlen érvényes P(opt) | véletlen elutasítás nélkül P(opt) | mohó megoldott | mohó+1-opt megoldott | SA találati arány |
|---|---|---|---|---|
| 0.0123 | 0.0625 | 0.00 | 0.00 | 1.00 |

## H1: ideális szimuláció (CVaR 0,1 + INTERP)

| keverő | r | P(opt) pontos | érvényes | P(opt ∣ érvényes) | átl. rel. többletköltség | nfev | maxiter elérve |
|---|---|---|---|---|---|---|---|
| sorozatos gyűrű (rxx·ryy) | 1 | 0.0347 ± 0.0011 | 1.0000 ± 0.0000 | 0.0347 ± 0.0011 | 1.5442 ± 0.2441 | 156 | 0/2 |
| sorozatos gyűrű (rxx·ryy) | 2 | 0.0669 ± 0.0469 | 1.0000 ± 0.0000 | 0.0669 ± 0.0469 | 1.5057 ± 0.2019 | 616 | 2/2 |
| pontos W-invariáns gyűrű | 1 | 0.0725 ± 0.0027 | 1.0000 ± 0.0000 | 0.0725 ± 0.0027 | 0.8070 ± 0.2031 | 242 | 1/2 |
| pontos W-invariáns gyűrű | 2 | 0.1080 ± 0.0101 | 1.0000 ± 0.0000 | 0.1080 ± 0.0101 | 0.6997 ± 0.2608 | 212 | 0/2 |

## H2: FakeKingston-ra fordított áramkörök (5 transzpiler-seed közül a legkevesebb CZ)

| keverő | r | CZ | mélység | időtartam [µs] | sikervalószínűség-becslés (kapuk+kiolvasás) |
|---|---|---|---|---|---|
| sorozatos gyűrű (rxx·ryy) | 1 | 118. ± 0. | 160. ± 2.8284 | 7.9160 ± 0.0226 | 0.6778 ± 0.0002 |
| sorozatos gyűrű (rxx·ryy) | 2 | 228. ± 0. | 331.5000 ± 4.9497 | 13.9520 ± 0.0453 | 0.5509 ± 0.0006 |
| pontos W-invariáns gyűrű | 1 | 207. ± 0. | 360. ± 2.8284 | 13.6640 ± 0.0453 | 0.5686 ± 0.0003 |
| pontos W-invariáns gyűrű | 2 | 400. ± 0. | 690.5000 ± 0.7071 | 23.8160 ± 0.0453 | 0.3868 ± 0.0007 |

A sikerbecslés a kapuhibák és a kiolvasási hibák szorzata a backend jelentett értékeiből; az üresjárati dekoherenciát nem tartalmazza (az az ütemezett H3 szimulációban jelenik meg).

## H3: zajos szimuláció, FakeKingston (4096 minta)

Nyers = az összes mintára; utószűrt = csak érvényes mintákon. 1/érvényes = a szűrés várható mintaköltsége.

| stratégia | mód | r | érvényes (nyers) | P(opt) nyers | P(opt ∣ érvényes) utószűrt | átl. rel. többletköltség utószűrt | 1/érvényes | ideális P(opt) | CZ |
|---|---|---|---|---|---|---|---|---|---|
| KM sorozatos, ütemezetlen | unsched | 1 | 0.7034 ± 0.0028 | 0.0236 ± 0.0033 | 0.0335 ± 0.0048 | 1.5294 ± 0.2200 | 1.4217 ± 0.0056 | 0.0347 ± 0.0011 | 118 |
| KM sorozatos, ütemezetlen | unsched | 2 | 0.5833 ± 0.0100 | 0.0331 ± 0.0223 | 0.0564 ± 0.0372 | 1.5134 ± 0.1671 | 1.7148 ± 0.0294 | 0.0669 ± 0.0469 | 228 |
| KM sorozatos, ALAP | alap | 1 | 0.5842 ± 0.0028 | 0.0188 ± 0.0003 | 0.0322 ± 0.0007 | 1.5468 ± 0.2076 | 1.7117 ± 0.0081 | 0.0347 ± 0.0011 | 118 |
| KM sorozatos, ALAP | alap | 2 | 0.3838 ± 0.0059 | 0.0183 ± 0.0138 | 0.0474 ± 0.0353 | 1.5274 ± 0.1906 | 2.6059 ± 0.0399 | 0.0669 ± 0.0469 | 228 |
| KM sorozatos, ALAP+DD | alap_dd | 1 | 0.5773 ± 0.0154 | 0.0175 ± 0.0026 | 0.0303 ± 0.0053 | 1.5174 ± 0.2186 | 1.7329 ± 0.0461 | 0.0347 ± 0.0011 | 118 |
| KM sorozatos, ALAP+DD | alap_dd | 2 | 0.3815 ± 0.0095 | 0.0201 ± 0.0098 | 0.0525 ± 0.0245 | 1.5184 ± 0.2175 | 2.6223 ± 0.0653 | 0.0669 ± 0.0469 | 228 |
| KM pontos keverő, ALAP+DD | alap_dd | 1 | 0.3542 ± 0.0090 | 0.0219 ± 0.0029 | 0.0616 ± 0.0067 | 0.8891 ± 0.2086 | 2.8238 ± 0.0716 | 0.0725 ± 0.0027 | 207 |
| KM pontos keverő, ALAP+DD | alap_dd | 2 | 0.1919 ± 0.0124 | 0.0133 ± 0.0022 | 0.0691 ± 0.0072 | 0.8716 ± 0.2499 | 5.2222 ± 0.3383 | 0.1080 ± 0.0101 | 400 |
| Büntetőtagos CVaR 0,1, ALAP+DD | alap_dd | 1 | 0.2384 ± 0.0181 | 0.0042 ± 0.0007 | 0.0173 ± 0.0016 | 1.4304 ± 0.1154 | 4.2067 ± 0.3199 | 0.0043 ± 0.0007 | 87 |
| Büntetőtagos CVaR 0,1, ALAP+DD | alap_dd | 2 | 0.2521 ± 0.0851 | 0.0040 ± 0.0009 | 0.0163 ± 0.0021 | 1.3108 ± 0.0581 | 4.2068 ± 1.4204 | 0.0088 ± 0.0002 | 218 |

## H4: beküldésre kész csomag (NEM küldtük be)

Választott konfiguráció: **cp_exact**, r = 2 (szomszéd r = 1), zajos utószűrt P(opt ∣ érvényes) = 0.0691 (ALAP+DD szimuláció). A rangsor: cp_exact r=2: 0.0691, cp_exact r=1: 0.0616, cp_seq r=2: 0.0525, cp_seq r=1: 0.0303.

8 áramkör, 4096 minta/áramkör. **BECSLÉS** a QPU-időre: 8.7 s tiszta mintavételi idő egy jobra (átlagos áramköridő 15.1 µs, +250 µs ismétlési késleltetés), azaz kb. 69.1 ilyen job fér 10 percbe. Nem tartalmazza az áramkörönkénti betöltési/fordítási többletet, a twirling többletét és a valódi gép eltérő időzítését; a számlázott QPU-idő jellemzően nagyobb.
