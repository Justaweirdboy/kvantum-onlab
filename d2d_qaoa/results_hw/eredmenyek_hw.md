# Hardverelőkészítés: 12 qubites v2 példányok, (4,2), seedek [0, 2, 3, 5, 7]

Minden itt helyi szimuláció (FakeKingston, 156 qubit, heavy-hex); semmit nem küldtünk be IBM-hez. Átlag ± szórás (ddof=1) a példányokon. KM = kényszermegőrző.

## Alapvonalak

| véletlen érvényes P(opt) | véletlen elutasítás nélkül P(opt) | mohó megoldott | mohó+1-opt megoldott | SA találati arány |
|---|---|---|---|---|
| 0.0123 | 0.0625 | 0.00 | 0.00 | 1.00 |

## H1: ideális szimuláció (CVaR 0,1 + INTERP)

| keverő | r | P(opt) pontos | érvényes | P(opt ∣ érvényes) | átl. rel. többletköltség | nfev | maxiter elérve |
|---|---|---|---|---|---|---|---|
| sorozatos gyűrű (rxx·ryy) | 1 | 0.0481 ± 0.0142 | 1.0000 ± 0.0000 | 0.0481 ± 0.0142 | 1.3050 ± 0.4505 | 152 | 0/5 |
| sorozatos gyűrű (rxx·ryy) | 2 | 0.0794 ± 0.0410 | 1.0000 ± 0.0000 | 0.0794 ± 0.0410 | 1.1475 ± 0.5369 | 577 | 4/5 |
| sorozatos gyűrű (rxx·ryy) | 3 | 0.1163 ± 0.0385 | 1.0000 ± 0.0000 | 0.1163 ± 0.0385 | 1.0631 ± 0.5050 | 586 | 2/5 |
| sorozatos gyűrű (rxx·ryy) | 4 | 0.1071 ± 0.0046 | 1.0000 ± 0.0000 | 0.1071 ± 0.0046 | 1.0947 ± 0.5098 | 377 | 1/5 |
| pontos W-invariáns gyűrű | 1 | 0.0707 ± 0.0132 | 1.0000 ± 0.0000 | 0.0707 ± 0.0132 | 0.7121 ± 0.1442 | 250 | 2/5 |
| pontos W-invariáns gyűrű | 2 | 0.1083 ± 0.0072 | 1.0000 ± 0.0000 | 0.1083 ± 0.0072 | 0.6664 ± 0.1869 | 261 | 1/5 |
| pontos W-invariáns gyűrű | 3 | 0.1086 ± 0.0460 | 1.0000 ± 0.0000 | 0.1086 ± 0.0460 | 0.8999 ± 0.4985 | 452 | 2/5 |
| pontos W-invariáns gyűrű | 4 | 0.1121 ± 0.0174 | 1.0000 ± 0.0000 | 0.1121 ± 0.0174 | 1.0677 ± 0.4926 | 469 | 1/5 |

## H2: FakeKingston-ra fordított áramkörök (5 transzpiler-seed közül a legkevesebb CZ)

| keverő | r | CZ | mélység | időtartam [µs] | sikervalószínűség-becslés (kapuk+kiolvasás) |
|---|---|---|---|---|---|
| sorozatos gyűrű (rxx·ryy) | 1 | 118.0 ± 0.0 | 161.6 ± 3.6 | 7.9256 ± 0.0417 | 0.6776 ± 0.0005 |
| sorozatos gyűrű (rxx·ryy) | 2 | 228.0 ± 0.0 | 333.6 ± 3.4 | 13.9776 ± 0.0417 | 0.5507 ± 0.0005 |
| sorozatos gyűrű (rxx·ryy) | 3 | 357.0 ± 0.0 | 564.4 ± 2.5 | 21.9808 ± 0.0286 | 0.3836 ± 0.0009 |
| sorozatos gyűrű (rxx·ryy) | 4 | 501.0 ± 0.0 | 699.6 ± 3.5 | 27.9624 ± 0.0417 | 0.3426 ± 0.0001 |
| pontos W-invariáns gyűrű | 1 | 207.0 ± 0.0 | 361.2 ± 1.9 | 13.7024 ± 0.0475 | 0.5683 ± 0.0004 |
| pontos W-invariáns gyűrű | 2 | 400.0 ± 0.0 | 689.0 ± 2.3 | 23.8352 ± 0.0485 | 0.3862 ± 0.0008 |
| pontos W-invariáns gyűrű | 3 | 615.0 ± 0.0 | 889.8 ± 7.0 | 30.5712 ± 0.1099 | 0.2647 ± 0.0004 |
| pontos W-invariáns gyűrű | 4 | 841.0 ± 0.0 | 1155.8 ± 5.3 | 40.0472 ± 0.0485 | 0.1712 ± 0.0004 |

A sikerbecslés a kapuhibák és a kiolvasási hibák szorzata a backend jelentett értékeiből; az üresjárati dekoherenciát nem tartalmazza (az az ütemezett H3 szimulációban jelenik meg).

## H3: zajos szimuláció, FakeKingston (4096 minta)

Nyers = az összes mintára; utószűrt = csak érvényes mintákon. 1/érvényes = a szűrés várható mintaköltsége.

| stratégia | mód | r | érvényes (nyers) | P(opt) nyers | P(opt ∣ érvényes) utószűrt | átl. rel. többletköltség utószűrt | 1/érvényes | ideális P(opt) | CZ |
|---|---|---|---|---|---|---|---|---|---|
| KM sorozatos, ütemezetlen | unsched | 1 | 0.7041 ± 0.0031 | 0.0327 ± 0.0096 | 0.0464 ± 0.0135 | 1.2948 ± 0.4388 | 1.4204 ± 0.0062 | 0.0481 ± 0.0142 | 118 |
| KM sorozatos, ütemezetlen | unsched | 2 | 0.5813 ± 0.0069 | 0.0399 ± 0.0191 | 0.0686 ± 0.0330 | 1.1573 ± 0.5230 | 1.7203 ± 0.0204 | 0.0794 ± 0.0410 | 228 |
| KM sorozatos, ütemezetlen | unsched | 3 | 0.4293 ± 0.0067 | 0.0415 ± 0.0155 | 0.0966 ± 0.0363 | 1.0995 ± 0.4883 | 2.3298 ± 0.0359 | 0.1163 ± 0.0385 | 357 |
| KM sorozatos, ütemezetlen | unsched | 4 | 0.3971 ± 0.0056 | 0.0343 ± 0.0043 | 0.0864 ± 0.0114 | 1.1392 ± 0.5046 | 2.5185 ± 0.0354 | 0.1071 ± 0.0046 | 501 |
| KM sorozatos, ALAP | alap | 1 | 0.5791 ± 0.0086 | 0.0255 ± 0.0076 | 0.0440 ± 0.0132 | 1.3038 ± 0.4312 | 1.7273 ± 0.0260 | 0.0481 ± 0.0142 | 118 |
| KM sorozatos, ALAP | alap | 2 | 0.3877 ± 0.0084 | 0.0252 ± 0.0138 | 0.0651 ± 0.0361 | 1.1721 ± 0.5410 | 2.5803 ± 0.0557 | 0.0794 ± 0.0410 | 228 |
| KM sorozatos, ALAP | alap | 3 | 0.2851 ± 0.0064 | 0.0209 ± 0.0059 | 0.0739 ± 0.0229 | 1.1224 ± 0.4882 | 3.5095 ± 0.0807 | 0.1163 ± 0.0385 | 357 |
| KM sorozatos, ALAP | alap | 4 | 0.2066 ± 0.0039 | 0.0121 ± 0.0035 | 0.0587 ± 0.0173 | 1.2052 ± 0.4768 | 4.8418 ± 0.0902 | 0.1071 ± 0.0046 | 501 |
| KM sorozatos, ALAP+DD | alap_dd | 1 | 0.5724 ± 0.0118 | 0.0243 ± 0.0078 | 0.0425 ± 0.0135 | 1.2989 ± 0.4236 | 1.7476 ± 0.0360 | 0.0481 ± 0.0142 | 118 |
| KM sorozatos, ALAP+DD | alap_dd | 2 | 0.3724 ± 0.0116 | 0.0225 ± 0.0107 | 0.0607 ± 0.0297 | 1.1900 ± 0.5341 | 2.6873 ± 0.0839 | 0.0794 ± 0.0410 | 228 |
| KM sorozatos, ALAP+DD | alap_dd | 3 | 0.2738 ± 0.0071 | 0.0201 ± 0.0065 | 0.0738 ± 0.0256 | 1.1213 ± 0.4720 | 3.6546 ± 0.0964 | 0.1163 ± 0.0385 | 357 |
| KM sorozatos, ALAP+DD | alap_dd | 4 | 0.1958 ± 0.0054 | 0.0133 ± 0.0032 | 0.0678 ± 0.0148 | 1.2046 ± 0.4851 | 5.1103 ± 0.1384 | 0.1071 ± 0.0046 | 501 |
| KM pontos keverő, ALAP+DD | alap_dd | 1 | 0.3607 ± 0.0084 | 0.0220 ± 0.0054 | 0.0610 ± 0.0143 | 0.8036 ± 0.1555 | 2.7736 ± 0.0651 | 0.0707 ± 0.0132 | 207 |
| KM pontos keverő, ALAP+DD | alap_dd | 2 | 0.1877 ± 0.0076 | 0.0136 ± 0.0019 | 0.0722 ± 0.0085 | 0.8131 ± 0.1874 | 5.3332 ± 0.2090 | 0.1083 ± 0.0072 | 400 |
| KM pontos keverő, ALAP+DD | alap_dd | 3 | 0.2151 ± 0.0045 | 0.0136 ± 0.0062 | 0.0634 ± 0.0295 | 1.0461 ± 0.4604 | 4.6509 ± 0.0978 | 0.1086 ± 0.0460 | 615 |
| KM pontos keverő, ALAP+DD | alap_dd | 4 | 0.1397 ± 0.0102 | 0.0062 ± 0.0013 | 0.0442 ± 0.0097 | 1.2230 ± 0.4791 | 7.1906 ± 0.5534 | 0.1121 ± 0.0174 | 841 |
| Büntetőtagos CVaR 0,1, ALAP+DD | alap_dd | 1 | 0.2635 ± 0.0275 | 0.0045 ± 0.0006 | 0.0173 ± 0.0016 | 1.3932 ± 0.3260 | 3.8298 ± 0.4127 | 0.0048 ± 0.0006 | 87 |
| Büntetőtagos CVaR 0,1, ALAP+DD | alap_dd | 2 | 0.2345 ± 0.0559 | 0.0052 ± 0.0037 | 0.0253 ± 0.0244 | 1.1122 ± 0.2483 | 4.4641 ± 1.0612 | 0.0112 ± 0.0059 | 218 |
| Büntetőtagos CVaR 0,1, ALAP+DD | alap_dd | 3 | 0.2230 ± 0.0515 | 0.0085 ± 0.0050 | 0.0366 ± 0.0196 | 0.9624 ± 0.2439 | 4.7385 ± 1.4070 | 0.0253 ± 0.0156 | 342 |

## H4: beküldésre kész csomag (NEM küldtük be)

Választott konfiguráció: **cp_seq**, r = 3 (szomszéd r = 4), zajos utószűrt P(opt ∣ érvényes) = 0.0738 (ALAP+DD szimuláció). A rangsor: cp_seq r=3: 0.0738, cp_exact r=2: 0.0722, cp_seq r=4: 0.0678, cp_exact r=3: 0.0634, cp_exact r=1: 0.0610, cp_seq r=2: 0.0607, cp_exact r=4: 0.0442, cp_seq r=1: 0.0425.

15 áramkör, 4096 minta/áramkör. **BECSLÉS** a QPU-időre: 16.8 s tiszta mintavételi idő egy jobra (átlagos áramköridő 23.9 µs, +250 µs ismétlési késleltetés), azaz kb. 35.7 ilyen job fér 10 percbe. Nem tartalmazza az áramkörönkénti betöltési/fordítási többletet, a twirling többletét és a valódi gép eltérő időzítését; a számlázott QPU-idő jellemzően nagyobb.
