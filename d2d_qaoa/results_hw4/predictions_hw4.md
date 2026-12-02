# Jóslat a negyedik hardveres futásra (M3 zajmodell)

- **Készült:** 2026-11-20 13:48:27 +0100 (UTC 2026-11-20T12:48:27Z), a futás **előtt**. Semmi nem lett beküldve.
- **`predictions_hw4.json` SHA-256:** `244efb900f143f9e7fa467e96589fb28a6b263a607c62bea8af8a577a1ae337a`
- **`predict_hw4.py` SHA-256:** `7e6a93c9c4775182eec1b30c6fe529c91a7b431497f524ab3c7ece40e9d5cf42`
- **`d2d_noise_m3.py` SHA-256:** `25bb86231c3b7970cdfb72e64730f7872f58b3c9857896675cf623c98b6ce7ec`
- **`results_m3/fit_m3.json` SHA-256:** `ad197cd1fc09059b20a4b375a776504a67f5af55eb5055420cd6c428b51d5500`
- **`hw/package_meta.json` SHA-256:** `a0887cf3af9f9199d4d502c0b06bbaea5cb4c6b7154d5849bf45bea6a83d6006`; **`hw/run_ibm_hw4.py`:** `42e9374f62cb85831e93690b18729677ef3570d81b4714069883f93f176d8a8d`
- A fájl időbélyege önmagában nem bizonyíték. Ha számít, hogy a jóslat a futás előtt készült, a fenti hash-t a beküldés előtt érdemes elküldeni valakinek vagy commitolni.
- Kiértékelés a futás után: `python results_hw4/predict_hw4.py --evaluate hw/runs/submit_...` (a hash-eket is ellenőrzi).

## A futás

- **Egy job** (J5_m3test): 47 áramkör × 2048 minta, 12 qubit, a rögzített gyűrű, **twirling ki, DD ki**.
- **Becsült elszámolt idő:** 34,2 s (modellidő 26,5 s; keret 45 s).

| Csoport | Szerep | Áramkör | CZ | Hossz (µs) | Ebből beszúrt várakozás (µs) |
|---|---|---|---|---|---|
| csak W | horgony | 5 | 40 | 3,6 | 0,0 |
| KM r = 3 | horgony | 5 | 393 | 16,0 | 0,0 |
| W + 16 µs | horgony | 3 | 40 | 19,6 | 16,0 |
| nyújtott KM (kb. 2× hossz) r = 3 | kihagyott (számít) | 5 | 393 | 29,6 | 13,6 |
| W + 8 µs | kihagyott (számít) | 3 | 40 | 11,6 | 8,0 |
| KM r = 6 | kihagyott (számít) | 5 | 807 | 29,3 | 0,0 |
| W + 32 µs | kihagyott (számít) | 3 | 40 | 35,6 | 32,0 |
| nyújtott KM (kb. 3× hossz) r = 3 | kihagyott (számít) | 5 | 393 | 43,2 | 27,3 |
| W + 48 µs | kihagyott (számít) | 3 | 40 | 51,6 | 48,0 |
| KM r = 8 | kihagyott (számít) | 5 | 1089 | 40,8 | 0,0 |
| SPAM egy-forró (0) | ellenőrzés (nem számít) | 1 | 0 | 2,3 | 0,0 |
| SPAM egy-forró (1) | ellenőrzés (nem számít) | 1 | 0 | 2,3 | 0,0 |
| SPAM egy-forró (2) | ellenőrzés (nem számít) | 1 | 0 | 2,3 | 0,0 |
| SPAM \|0…0⟩, \|1…1⟩ | kiolvasási mátrix | 2 | 0 | 2,3 | 0 |

## A modell és a paraméterei

Az M3 végső változata (`d2d_noise_m3.py`, a 2. és 3. futásra illesztve, lásd `results_m3/fit_m3.md`). Ebben a futásban a twirling nélküli paraméterek számítanak:

- ε_f (bitbillenés, %/CZ·qubit): 0,193 [0,187; 0,200]
- k_c (költségréteg-szorzó): 2,14 [2,04; 2,25]
- ε_z (altéren belüli hiba, %/CZ·qubit): 0,077 [0,053; 0,101]
- Γ_kapu (1/ms): 3,61 [3,49; 3,74]
- Γ_várakozás (1/ms): 7,15 [6,92; 7,52]
- π (%): 15,2 [14,7; 15,7]
- ρ (%): 77,6 [76,7; 78,3]

## Jóslatok

Jóslat [95%-os intervallum], %-ban, a csoport áramköreire átlagolva. Az itt felsorolt számok a csomag FakeKingston-fordításának CZ-számaival és hosszaival, valamint a 3. futás twirling nélküli jobjának kiolvasási hibáival készültek. **Az ítélet a 4. futás saját fordításával és saját SPAM-mérésével számol újra** (a kiolvasás a modellben mért bemenet), a paraméterek változatlanok.

| Csoport | Szerep | Érvényes | 0-súly | P(opt) utószűrve | Ideális P(opt) |
|---|---|---|---|---|---|
| csak W | horgony | 76,2 [75,2; 77,0] | 3,1 [3,0; 3,3] | 1,23 [1,01; 1,46] | 1,2 |
| KM r = 3 | horgony | 34,5 [33,6; 35,6] | 10,7 [10,3; 11,0] | 13,52 [12,17; 14,74] | 16,1 |
| W + 16 µs | horgony | 49,5 [48,1; 51,0] | 13,0 [12,4; 13,6] | – | – |
| nyújtott KM (kb. 2× hossz) r = 3 | **kihagyott** | 25,6 [24,8; 26,7] | 16,9 [16,6; 17,4] | 12,79 [11,54; 14,11] | 16,1 |
| W + 8 µs | **kihagyott** | 61,4 [60,1; 62,8] | 8,2 [7,9; 8,6] | – | – |
| KM r = 6 | **kihagyott** | 17,9 [16,9; 18,6] | 15,4 [15,0; 15,8] | 15,36 [13,68; 16,82] | 24,8 |
| W + 32 µs | **kihagyott** | 32,3 [30,4; 33,8] | 21,9 [21,0; 22,9] | – | – |
| nyújtott KM (kb. 3× hossz) r = 3 | **kihagyott** | 19,1 [18,1; 19,8] | 22,6 [22,1; 23,3] | 12,09 [10,72; 13,71] | 16,1 |
| W + 48 µs | **kihagyott** | 21,1 [19,7; 22,3] | 29,8 [28,9; 31,0] | – | – |
| KM r = 8 | **kihagyott** | 12,5 [11,9; 13,1] | 18,1 [17,6; 18,4] | 13,90 [11,63; 16,67] | 29,3 |
| SPAM egy-forró (0) | ellenőrzés | 87,0 [85,6; 88,4] | 1,3 [1,1; 1,6] | – | – |
| SPAM egy-forró (1) | ellenőrzés | 86,3 [84,9; 87,6] | 2,5 [2,1; 2,8] | – | – |
| SPAM egy-forró (2) | ellenőrzés | 88,3 [87,0; 89,6] | 1,1 [0,8; 1,3] | – | – |

## Mit választ szét a futás

| Csoport | Mennyiség | M3 | Ha a beszúrt várakozás nem számítana (CZ-szám alapú modell, M1/M2) | Ha a beszúrt várakozás úgy bomlana, mint a kapuidő |
|---|---|---|---|---|
| nyújtott KM (kb. 2× hossz) r = 3 | érvényes | 25,6 [24,8; 26,7] | 34,5 | 29,7 |
| nyújtott KM (kb. 2× hossz) r = 3 | 0-súly | 16,9 [16,6; 17,4] | 10,7 | 13,9 |
| nyújtott KM (kb. 3× hossz) r = 3 | érvényes | 19,1 [18,1; 19,8] | 34,5 | 25,6 |
| nyújtott KM (kb. 3× hossz) r = 3 | 0-súly | 22,6 [22,1; 23,3] | 10,7 | 16,9 |
| W + 32 µs | érvényes | 32,3 [30,4; 33,8] | 76,2 | 49,3 |
| W + 32 µs | 0-súly | 21,9 [21,0; 22,9] | 3,1 | 13,1 |
| W + 48 µs | érvényes | 21,1 [19,7; 22,3] | 76,2 | 39,7 |
| W + 48 µs | 0-súly | 29,8 [28,9; 31,0] | 3,1 | 17,7 |

- **Nyújtott KM r = 3:** a horgony lefordított áramköre, a mélységének 1/4, 2/4 és 3/4 részénél minden qubiten várakozással; a kapuk és a CZ-szám azonosak. Az M1/M2 szerint semmi nem változik. Az M3 a várakozásra a W + várakozás áramkörökön mért Γ_várakozás-t használja; ha az áramkör közepén a várakozás lassabban bont (a kapuidő rátájával), a harmadik oszlop értéke jön ki.
- **Az M3-ban nincs fázisvesztés.** A beszúrt várakozás az utószűrt P(opt)-ot csak a bomláson keresztül rontja. Ha a nyújtott áramkörök P(opt)-ja ennél jobban esik, az a hiányzó defázisos tag jele.
- **W + 8 / 32 / 48 µs:** a bomlási törvény alakja (egy exponenciális Γ_várakozás-sal) a 12–17 µs-os illesztett tartományon kívül.
- **KM r = 8 (és r = 6):** extrapoláció mélységben; r = 8-at egyik eddigi futás sem mérte.

## Mi cáfolná a modellt

A **kihagyott** csoportok 18 (csoport, mennyiség) párját számoljuk: nyújtott KM (2 csoport), KM r = 6, KM r = 8 (érvényes, 0-súly, utószűrt P(opt)), W + 8 / 32 / 48 µs (érvényes, 0-súly).

1. **S, szerkezeti próba (ez a fő).** A twirling nélküli öt paramétert (ε_f, k_c, ε_z, Γ_kapu, Γ_várakozás) újraillesztjük a 4. futás horgonyaira (KM r = 3, csak W, W + 16 µs); π és ρ rögzített. **A modell megbukott, ha 3-nál több pár esik a 95%-os intervallumán kívülre.**
2. **D, napok közti próba.** Ugyanezek a párok a `fit_m3.json` változatlan paramétereivel. Ha a D megbukik (3-nál több pár kint), de az S átmegy, a paraméterek változtak, a modell alakja megmaradt. **A napok közti drift nincs benne a D intervallumaiban.**

**Téves riasztás:** 100 szintetikus futáson, ahol az M3 pontosan igaz (2048 minta), a szabály az S próbán az esetek 6,0%-ában, a D próbán 0,0%-ában jelzett tévesen bukást. A kint lévő párok számának eloszlása: S {'0': 25, '1': 30, '2': 28, '3': 11, '4': 3, '5': 3}, D {'0': 66, '1': 26, '2': 7, '3': 1}. A párok nem függetlenek (az érvényes arány és a 0-súly ugyanabból a mintából jön), ezért a küszöb szimulációból van, nem binomiális képletből.


**Főpróba a 3. futáson (nem független, az illesztés látta ezt az adatot):** ugyanez az S eljárás a J4_notwirl12 jobon (horgony: KM r = 3, csak W, W + 12,4 µs; „kihagyott”: KM r = 1, 2, 4, 6 és W + 17,5 µs) **6 / 14** párt hagy kint: KM r = 1 (érvényes), KM r = 4 (érvényes), KM r = 6 (érvényes), KM r = 6 (0-súly), KM r = 6 (P(opt) utószűrve), W + 17,5 µs (érvényes). Ez mutatja, mire lehet számítani: a modell szisztematikus hibája nagyobb a mintavételi zajnál, ezért az S próba bukása a 4. futáson valószínű kimenet; a bukás helye (melyik csoport, melyik mennyiség) mondja meg, melyik összetevő hibás.

**Ami nem számít bele:** a horgonyok (az S próbán illesztettek), a SPAM egy-forró állapotok (paramétermentes kiolvasási ellenőrzés).

## Korlátok

- **Az M3 az illesztett adaton sem pontos a mintavételi hibán belül** (lásd `fit_m3.md`); a 95%-os intervallumok csak mintavételi zajt és paraméter-bizonytalanságot tartalmaznak. Az S próba bukása ezért előre nem kizárt.
- **A szimulált téves riasztási arány azt feltételezi, hogy a modell pontosan igaz.**
- **A CZ-számok és hosszak itt a FakeKingston-fordításból valók;** a rögzített gyűrűn eddig a valódi gépen ugyanezek adódtak.
