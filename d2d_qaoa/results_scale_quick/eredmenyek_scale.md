# D2D csatornakiosztás – skálázási vizsgálat: az ideális CP-QAOA rámpa és a klasszikus helyi keresés a méret függvényében

*Ezt a fájlt a `d2d_scale.py --report` állítja elő a `scale_m2.json` / `scale_m3.json` fájlokból. Minden QAOA-szám IDEÁLIS (zajmentes), egzakt állapotvektor-érték az érvényes altérben; a helyi keresés számai is egzaktak (minden indítás felsorolva). Csak a szimulált lehűtés mintavételezett. Hardveres futás nem volt.*

**Kérdés.** Hogyan csökken a mintánkénti P(optimum) a párok számával az ideális, tanítás nélküli CP-rámpánál és egy egyszerű klasszikus helyi keresésnél, és mekkora r* mélység kellene ahhoz, hogy a rámpa egy mintája annyit érjen, mint a helyi keresés EGY újraindítása?

## 1. Módszer

- m = 2: p = 4…6 (12…18 qubit), 2 SZŰRETLEN tesztpéldány méretenként (`make_instance_v2`, magok 2000-től), mélységek r ∈ {1, 2, 4, 8}.
- m = 3: p = 4…5 (16…20 qubit), 2 SZŰRETLEN tesztpéldány méretenként (`make_instance_v2`, magok 2000-től), mélységek r ∈ {1, 2, 4, 8}.
- A v3 szűrőjének két feltételét (a mohó nem optimális; egyenletes érvényes P(opt) ≤ 0,02) példányonként rögzítettük; minden táblázat megvan a szűrt részhalmazra is (5. szakasz).
- QAOA: one-hot regiszterek, W-kezdőállapot, sorozatos gyűrű-XY keverő, v3 előjel (`H_M = −Σ(XX+YY)`), rögzített lineáris rámpa. **Elsődleges rámpa:** minden r-re külön (Δγ, Δβ), a p = 4-es KIVÁLASZTÓ példányokon (2 db, magok 3000-től, szintén szűretlen) a v3 szabályával (a `⟨H⟩/⟨H⟩_W` átlaga; 0,05 × 0,025 rács automatikus tartománybővítéssel, majd 5-ször finomabb helyi rács), és változatlanul alkalmazva minden p-re. Mélyebb r-hez nem használtunk sekélyebb rámpát.
- Klasszikus alapszintek: egyenletes véletlen érvényes kiosztás; 1-opt helyi keresés (`d2d_v2.local_search` lépésrendje: a legjobb javító egy-pár-átsorolás, elutasítással együtt) egyenletes véletlen indításból, illetve elutasítás nélküli véletlen indításból (egyenletes az m^p elutasításmentes kiosztáson) – mindkettő egzaktul, az összes indítás felsorolásával; szimulált lehűtés a v2 beállításaival (20 újraindítás × 3000 lépés példányonként).
- Költségkiértékelés a helyi keresésnél: 1 + p·m·(javító lépések + 1), ahogy a `d2d_v2.local_search` ténylegesen számol (az utolsó kör csak megerősíti a helyi minimumot).
- N99 = ln 0,01 / ln(1 − P): ennyi független minta / újraindítás kell ahhoz, hogy 99% eséllyel legalább egyszer optimumot lássunk.

## 2. A választott rámpák (p = 4 kiválasztó halmaz)

| r | m = 2: Δγ; Δβ; ⟨H⟩/⟨H⟩_W; kiválasztó P(opt) %; belső pont? | m = 3: Δγ; Δβ; ⟨H⟩/⟨H⟩_W; kiválasztó P(opt) %; belső pont? |
|---|---|---|
| 1 | 1.89; 0.325; 0.628; 7.6; igen | 1.79; 0.365; 0.505; 4.1; igen |
| 2 | 1.91; 0.275; 0.584; 10.2; igen | 1.73; 0.340; 0.387; 7.7; igen |
| 4 | 2.39; 0.220; 0.510; 16.4; igen | 2.25; 0.260; 0.280; 15.6; igen |
| 8 | 2.63; 0.180; 0.470; 24.4; igen | 2.59; 0.205; 0.222; 27.0; igen |

## 3. P(optimum) a méret függvényében – szűretlen tesztpéldányok

Átlag [95% bootstrap CI a példányok fölött], %. QAOA: egy minta; helyi keresés és SA: egy újraindítás.

**m = 2**

| p | qubit | érvényes kiosztás | egyenletes | QAOA r = 4 | 1-opt, egyenletes indítás | 1-opt, elutasítás nélküli indítás | SA |
|---|---|---|---|---|---|---|---|
| 4 | 12 | 81 | 1.2 [1.2; 1.2] | 16.4 [13.0; 19.7] | **31.5 [22.2; 40.7]** | 43.8 [37.5; 50.0] | 100.0 [100.0; 100.0] |
| 5 | 15 | 243 | 0.41 [0.41; 0.41] | 9.5 [7.7; 11.2] | **17.9 [14.4; 21.4]** | 23.4 [15.6; 31.2] | 100.0 [100.0; 100.0] |
| 6 | 18 | 729 | 0.21 [0.14; 0.27] | 7.5 [6.1; 8.8] | **47.5 [45.7; 49.2]** | 55.5 [53.1; 57.8] | 100.0 [100.0; 100.0] |

**m = 3**

| p | qubit | érvényes kiosztás | egyenletes | QAOA r = 4 | 1-opt, egyenletes indítás | 1-opt, elutasítás nélküli indítás | SA |
|---|---|---|---|---|---|---|---|
| 4 | 16 | 256 | 0.78 [0.78; 0.78] | 11.6 [10.4; 12.7] | **31.4 [31.2; 31.6]** | 32.7 [32.1; 33.3] | 100.0 [100.0; 100.0] |
| 5 | 20 | 1024 | 0.20 [0.20; 0.20] | 4.9 [4.1; 5.7] | **27.3 [25.8; 28.9]** | 29.2 [25.1; 33.3] | 100.0 [100.0; 100.0] |

![P(opt) a méret függvényében](p_opt_meret.png)

### Csökkenési meredekség

A log2 P(opt) lineáris illesztése p-re: bit / hozzáadott pár (negatívabb = gyorsabban fogy). Első érték: a példányátlag logaritmusa; zárójelben a geometriai átlagé. [95% bootstrap CI, a példányok méretenkénti újramintavételezésével.] A mély rámpák kis p-n már telítődnek (P(opt) közel 100%), ott az illesztett egyenes nem aszimptotikus kitevő.

| módszer | m = 2 (p = 4…6) | m = 3 (p = 4…5) |
|---|---|---|
| egyenletes véletlen | n/a | n/a |
| QAOA r = 1 | n/a | n/a |
| QAOA r = 2 | n/a | n/a |
| QAOA r = 4 | n/a | n/a |
| QAOA r = 8 | n/a | n/a |
| **1-opt, egyenletes indítás** | n/a | n/a |
| 1-opt, elutasítás nélküli indítás | n/a | n/a |
| SA (v2 beállítás) | n/a | n/a |

## 4. Megtérülési mélység (r*) és a megoldásig szükséges minták

r*: a legkisebb mélység, amelynél a QAOA példányátlagos P(opt)-ja eléri a helyi keresés egy újraindításáét (log r-ben interpolálva a vizsgált mélységek között) [95% bootstrap CI]; „példánymedián”: a példányonként számolt r* mediánja.

**m = 2**

| p | qubit | r* az egyenletes indítású 1-opt ellen | példánymedián | r* az elutasítás nélküli indítású 1-opt ellen | példánymedián | QAOA > 1-opt a példányok ennyi %-án, r = 4 |
|---|---|---|---|---|---|---|

**m = 3**

| p | qubit | r* az egyenletes indítású 1-opt ellen | példánymedián | r* az elutasítás nélküli indítású 1-opt ellen | példánymedián | QAOA > 1-opt a példányok ennyi %-án, r = 4 |
|---|---|---|---|---|---|---|

![r* a méret függvényében](r_csillag.png)

### N99 és költségkiértékelés a megoldásig

N99 a példányátlagos P(opt)-ból (zárójelben a példányonkénti N99 mediánja). A helyi keresésnél és az SA-nál a megoldásig szükséges költségkiértékelés = N99 × kiértékelés / újraindítás (példánymedián). Egy QAOA-minta egy teljes áramkör-futtatás; egy költségkiértékelés egy O(p) klasszikus művelet – a két oszlop nem azonos egység.

**m = 2**

| p | N99 QAOA r = 4 | N99 1-opt (egyenletes) | N99 1-opt (elut. nélküli) | kiértékelés / 1-opt újraindítás (egyenletes; elut. nélküli) | 1-opt: kiértékelés a megoldásig (egyenletes; elut. nélküli) | SA: P(opt) / újraindítás %; kiértékelés a megoldásig |
|---|---|---|---|---|---|---|
| 4 | 25.7 (27.0) | 12.2 (13.6) | 8.0 (8.2) | 24; 18 | 328; 150 | 100.0; 3001 |
| 5 | 46.3 (48.0) | 23.3 (24.4) | 17.2 (19.7) | 32; 26 | 769; 516 | 100.0; 3001 |
| 6 | 59.4 (61.7) | 7.2 (7.2) | 5.7 (5.7) | 51; 44 | 366; 252 | 100.0; 3001 |

**m = 3**

| p | N99 QAOA r = 4 | N99 1-opt (egyenletes) | N99 1-opt (elut. nélküli) | kiértékelés / 1-opt újraindítás (egyenletes; elut. nélküli) | 1-opt: kiértékelés a megoldásig (egyenletes; elut. nélküli) | SA: P(opt) / újraindítás %; kiértékelés a megoldásig |
|---|---|---|---|---|---|---|
| 4 | 37.5 (37.9) | 12.2 (12.2) | 11.6 (11.6) | 35; 28 | 433; 329 | 100.0; 3001 |
| 5 | 91.2 (93.8) | 14.4 (14.5) | 13.3 (13.6) | 51; 40 | 729; 536 | 100.0; 3001 |

## 5. Szűrt és szűretlen példányok (kiválasztási torzítás)

Szűrt = a v3 szűrőjén átmenő példányok (a mohó nem optimális ÉS egyenletes érvényes P(opt) ≤ 0,02). Átlagos P(opt) % és r*.

**m = 2**

| p | n szűrt / összes | kiesik: mohó optimális | kiesik: P(opt) > 0,02 | 1-opt (egyenletes): összes → szűrt |  | r*: összes → szűrt |
|---|---|---|---|---|---|
| 4 | 2 / 2 | 0 | 0 | 31.5 → 31.5 |  | n/a → n/a (n < 5) |
| 5 | 2 / 2 | 0 | 0 | 17.9 → 17.9 |  | n/a → n/a (n < 5) |
| 6 | 2 / 2 | 0 | 0 | 47.5 → 47.5 |  | n/a → n/a (n < 5) |

Meredekség (bit / pár), összes → szűrt: .

**m = 3**

| p | n szűrt / összes | kiesik: mohó optimális | kiesik: P(opt) > 0,02 | 1-opt (egyenletes): összes → szűrt |  | r*: összes → szűrt |
|---|---|---|---|---|---|
| 4 | 1 / 2 | 1 | 0 | 31.4 → 31.6 |  | n/a → n/a (n < 5) |
| 5 | 2 / 2 | 0 | 0 | 27.3 → 27.3 |  | n/a → n/a (n < 5) |

Meredekség (bit / pár), összes → szűrt: .

## 6. Az átvitel ára: saját méreten újraválasztott rámpa

A rámpát a saját méret 10 kiválasztó példányán újraválasztottuk (ugyanaz az energia-szabály). Keresés: legfeljebb 600000 amplitúdóig durva-finom rács (v3 `select_ramp_c2f`, a p = 4-es optimumból is indítva), fölötte csak HELYI keresés a p = 4-es rámpa körül (7 × 7 ablak, szélre eső optimumnál újraközpontozva, majd 5 × 5). Ebben a futásban minden méret a durva-finom rácsot kapta (Δγ ≤ 4, Δβ ≤ 1 tartomány). A szabály az energiát minimalizálja, nem a P(opt)-ot, ezért a saját rámpa P(opt)-ja kisebb is lehet. Teszt P(opt) %, páros különbség [95% CI].

| m | p | qubit | r | p = 4 rámpa (Δγ; Δβ) | saját rámpa (Δγ; Δβ) | ⟨H⟩/⟨H⟩_W a kiválasztón: p = 4 → saját | teszt P(opt): p = 4 rámpa | saját rámpa | nyereség (százalékpont) | Wilcoxon p | belső pont? |
|---|---|---|---|---|---|---|---|---|---|---|---|

## 7. Futási idők

- m = 2: rámpaválasztás 0.0 perc; teljes futás 0.0 perc (4 BLAS-szál, BelowNormal prioritás).
- m = 3: rámpaválasztás 0.0 perc; teljes futás 0.0 perc (4 BLAS-szál, BelowNormal prioritás).

## 8. Fájlok

- `scale_m2.json`, `scale_m3.json`: rámpák, példányonkénti sorok, átviteli változat; `stats.json`: az összesítések.
- `p_opt_meret.png`
- `r_csillag.png`
