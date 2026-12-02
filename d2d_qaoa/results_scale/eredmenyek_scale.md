# D2D csatornakiosztás – skálázási vizsgálat: az ideális CP-QAOA rámpa és a klasszikus helyi keresés a méret függvényében

*Ezt a fájlt a `d2d_scale.py --report` állítja elő a `scale_m2.json` / `scale_m3.json` fájlokból. Minden QAOA-szám IDEÁLIS (zajmentes), egzakt állapotvektor-érték az érvényes altérben; a helyi keresés számai is egzaktak (minden indítás felsorolva). Csak a szimulált lehűtés mintavételezett. Hardveres futás nem volt.*

**Kérdés.** Hogyan csökken a mintánkénti P(optimum) a párok számával az ideális, tanítás nélküli CP-rámpánál és egy egyszerű klasszikus helyi keresésnél, és mekkora r* mélység kellene ahhoz, hogy a rámpa egy mintája annyit érjen, mint a helyi keresés EGY újraindítása?

## 0. Összefoglalás (kézzel írt; a számok az alábbi táblázatokból valók)

*Ezt a szakaszt a `kovetkeztetes.md` tartalmazza, a `--report` változatlanul beemeli. Ha a futás megismétlődik más beállítással, a számokat itt kézzel kell frissíteni.*

1. **Rögzített mélységen a QAOA gyorsabban veszít, mint a helyi keresés.** m = 2-nél (p = 4…12) a véletlen indítású 1-opt helyi keresés egy újraindításának P(opt)-ja 43,6 %-ról 13,0 %-ra csökken, ez −0,20 bit / pár. Az ideális rámpa r = 4-nél −1,04, r = 12-nél −0,53, r = 32-nél −0,31 bit / pár; az egyenletes véletlen −1,54. Csak r = 64 éri el a helyi keresés meredekségét (−0,20), de ott a kis méretek már telítődnek (84 % p = 4-en), tehát ez nem aszimptotikus kitevő. m = 3-nál (p = 4…9) ugyanez: 1-opt −0,55; QAOA r = 12 −0,93, r = 32 −0,59, r = 64 −0,41 bit / pár.
2. **A megtérülési mélység nő a mérettel.** A p = 4-en választott rámpával m = 2-nél r* = 13,4 (12 qubit) → 36,5 (36 qubit), nagyjából +3 réteg páronként; m = 3-nál 15–26 a kis méreteken (nem monoton, mert a helyi keresés ott gyorsan gyengül), majd 34,0 (36 qubit). Az erősebb, elutasítás nélküli indítású 1-opt ellen 2–6 réteggel több kell (m = 2: 19,0 → 40,0).
3. **Ennek a növekedésnek jó része a rámpa átvitelének ára, nem a módszeré.** A saját méreten újraválasztott rámpa p = 6-on nem ad nyereséget, p = 9-en és p = 12-n viszont jelentőset: m = 2, p = 12, r = 32: 10,5 % → 19,9 %; m = 3, p = 9, r = 32: 6,2 % → 9,3 %. A saját rámpával (három mélységből durván interpolálva) r* ≈ 15 / 18 / 21 m = 2-nél (p = 6 / 9 / 12) és ≈ 14 / 24 m = 3-nál (p = 6 / 9). A növekedés tehát megmarad, de lassabb. A saját méretű optimum Δγ-ja a mérettel nő (2,1–2,4 → 3,4–3,8 p = 12-n), és p = 12-n közel van a keresési tartomány 4,0-s határához, ezért ott a nyereség alsó becslés lehet.
4. **Nagyon mély ideális áramkör mintánként megelőzi az 1-opt egy újraindítását** (r = 64: 24,6 % vs 13,0 % 36 qubiten, m = 2; 16,1 % vs 7,0 % 36 qubiten, m = 3; a példányok 93 %-án jobb). Ez azonban nem előny a szó gyakorlati értelmében:
   - a szükséges mélység CZ-ben már 12 qubiten is kb. 1800 (r* = 13,4; becslés), miközben a v3 zajos szimulációja szerint r = 3–4 (400–550 CZ) fölött a zaj dönt;
   - az 1-opt egy újraindítása 23–163 klasszikus költségkiértékelés (m = 2, p = 4…12), a megoldásig (99 %) összesen néhány száz–néhány ezer; ez mikroszekundumos–ezredmásodperces klasszikus munka;
   - a szimulált lehűtés a v2 beállításával (3001 kiértékelés / újraindítás) minden vizsgált méreten többet ér újraindításonként (66 % 36 qubiten, m = 2), mint a legmélyebb rámpa egy mintája;
   - az 1-opt a lehető leggyengébb értelmes klasszikus viszonyítás, a példányok pedig kicsik (legfeljebb 531 441 érvényes kiosztás, teljes felsorolással megoldva).
5. **A v3 szűrője nem torzítja a következtetést.** A szűrő érdemben csak p ≤ 6-on ejt ki példányt (p = 4-en nagyjából a felét; m = 2-nél p = 7–8-on még 1–1 példányt); a szűrt halmazon minden módszer P(opt)-ja kicsit kisebb (a könnyű példányok esnek ki), de r* legfeljebb 0,7 réteggel, a meredekségek legfeljebb 0,05 bit / párral változnak.

**Korlátok.** Ideális szimuláció; 30 példány méretenként; a meredekségek 6–9 méretpontra illesztett egyenesek; r* a P(opt) példányátlagára vonatkozik és a log r-ben lineáris interpoláción múlik; a rámpát az energia, nem a P(opt) alapján választjuk; tanított (példányonkénti) paraméterek nem szerepelnek. A CZ-számok becslések (12 qubites mérés extrapolálva r ≤ 8-ról).

## 1. Módszer

- m = 2: p = 4…12 (12…36 qubit), 30 SZŰRETLEN tesztpéldány méretenként (`make_instance_v2`, magok 2000-től), mélységek r ∈ {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64}.
- m = 3: p = 4…9 (16…36 qubit), 30 SZŰRETLEN tesztpéldány méretenként (`make_instance_v2`, magok 2000-től), mélységek r ∈ {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64}.
- A v3 szűrőjének két feltételét (a mohó nem optimális; egyenletes érvényes P(opt) ≤ 0,02) példányonként rögzítettük; minden táblázat megvan a szűrt részhalmazra is (5. szakasz).
- QAOA: one-hot regiszterek, W-kezdőállapot, sorozatos gyűrű-XY keverő, v3 előjel (`H_M = −Σ(XX+YY)`), rögzített lineáris rámpa. **Elsődleges rámpa:** minden r-re külön (Δγ, Δβ), a p = 4-es KIVÁLASZTÓ példányokon (10 db, magok 3000-től, szintén szűretlen) a v3 szabályával (a `⟨H⟩/⟨H⟩_W` átlaga; 0,05 × 0,025 rács automatikus tartománybővítéssel, majd 5-ször finomabb helyi rács), és változatlanul alkalmazva minden p-re. Mélyebb r-hez nem használtunk sekélyebb rámpát.
- Klasszikus alapszintek: egyenletes véletlen érvényes kiosztás; 1-opt helyi keresés (`d2d_v2.local_search` lépésrendje: a legjobb javító egy-pár-átsorolás, elutasítással együtt) egyenletes véletlen indításból, illetve elutasítás nélküli véletlen indításból (egyenletes az m^p elutasításmentes kiosztáson) – mindkettő egzaktul, az összes indítás felsorolásával; szimulált lehűtés a v2 beállításaival (20 újraindítás × 3000 lépés példányonként).
- Költségkiértékelés a helyi keresésnél: 1 + p·m·(javító lépések + 1), ahogy a `d2d_v2.local_search` ténylegesen számol (az utolsó kör csak megerősíti a helyi minimumot).
- N99 = ln 0,01 / ln(1 − P): ennyi független minta / újraindítás kell ahhoz, hogy 99% eséllyel legalább egyszer optimumot lássunk.

## 2. A választott rámpák (p = 4 kiválasztó halmaz)

| r | m = 2: Δγ; Δβ; ⟨H⟩/⟨H⟩_W; kiválasztó P(opt) %; belső pont? | m = 3: Δγ; Δβ; ⟨H⟩/⟨H⟩_W; kiválasztó P(opt) %; belső pont? |
|---|---|---|
| 1 | 1.82; 0.315; 0.627; 8.8; igen | 1.74; 0.355; 0.510; 5.2; igen |
| 2 | 1.79; 0.265; 0.580; 11.6; igen | 1.57; 0.325; 0.402; 7.8; igen |
| 3 | 2.05; 0.245; 0.525; 16.0; igen | 1.96; 0.280; 0.316; 12.1; igen |
| 4 | 2.14; 0.220; 0.500; 19.2; igen | 2.08; 0.255; 0.283; 15.3; igen |
| 6 | 2.33; 0.195; 0.468; 25.4; igen | 2.26; 0.220; 0.250; 20.7; igen |
| 8 | 2.42; 0.185; 0.447; 31.1; igen | 2.41; 0.200; 0.233; 25.3; igen |
| 12 | 2.37; 0.175; 0.422; 40.6; igen | 2.40; 0.180; 0.210; 32.5; igen |
| 16 | 2.28; 0.170; 0.407; 48.2; igen | 2.34; 0.170; 0.194; 38.3; igen |
| 24 | 2.28; 0.150; 0.392; 58.7; igen | 2.28; 0.160; 0.177; 47.7; igen |
| 32 | 2.30; 0.135; 0.383; 65.4; igen | 2.25; 0.145; 0.166; 55.1; igen |
| 48 | 2.33; 0.135; 0.373; 77.5; igen | 2.29; 0.130; 0.154; 66.1; igen |
| 64 | 2.23; 0.125; 0.368; 83.8; igen | 2.25; 0.125; 0.146; 73.7; igen |

## 3. P(optimum) a méret függvényében – szűretlen tesztpéldányok

Átlag [95% bootstrap CI a példányok fölött], %. QAOA: egy minta; helyi keresés és SA: egy újraindítás.

**m = 2**

| p | qubit | érvényes kiosztás | egyenletes | QAOA r = 4 | QAOA r = 12 | QAOA r = 32 | QAOA r = 64 | 1-opt, egyenletes indítás | 1-opt, elutasítás nélküli indítás | SA |
|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 12 | 81 | 1.7 [1.4; 2.1] | 21.1 [18.5; 23.9] | 40.8 [36.6; 45.3] | 66.7 [61.7; 71.5] | 83.9 [79.1; 88.0] | **43.6 [39.2; 48.3]** | 52.9 [48.5; 57.9] | 100.0 [100.0; 100.0] |
| 5 | 15 | 243 | 0.73 [0.55; 0.93] | 12.6 [10.3; 15.3] | 32.4 [28.0; 37.4] | 56.3 [50.8; 62.2] | 75.2 [69.5; 80.6] | **36.7 [30.3; 43.9]** | 42.0 [35.6; 49.0] | 100.0 [100.0; 100.0] |
| 6 | 18 | 729 | 0.19 [0.15; 0.24] | 5.7 [4.7; 6.9] | 22.4 [19.1; 25.9] | 49.7 [44.1; 55.3] | 71.2 [65.1; 77.0] | **27.8 [23.4; 32.6]** | 32.8 [27.8; 38.2] | 100.0 [100.0; 100.0] |
| 7 | 21 | 2187 | 0.0747 [0.0579; 0.0945] | 3.0 [2.4; 3.6] | 15.4 [12.9; 18.0] | 41.3 [35.5; 47.2] | 66.0 [59.1; 72.8] | **23.5 [19.5; 27.9]** | 27.1 [22.7; 31.8] | 98.3 [97.3; 99.2] |
| 8 | 24 | 6561 | 0.0218 [0.0178; 0.0269] | 1.3 [1.0; 1.5] | 11.1 [9.2; 13.1] | 32.1 [27.8; 36.3] | 54.4 [47.9; 60.5] | **21.2 [17.1; 25.7]** | 23.2 [18.9; 27.8] | 92.5 [90.0; 94.7] |
| 9 | 27 | 19683 | 0.0095 [0.0075; 0.0124] | 0.7 [0.5; 0.9] | 8.4 [7.0; 9.9] | 28.8 [24.2; 33.5] | 50.7 [43.2; 58.0] | **21.3 [17.0; 25.9]** | 23.8 [19.4; 28.6] | 86.3 [80.5; 91.3] |
| 10 | 30 | 59049 | 0.0024 [0.0020; 0.0028] | 0.3 [0.2; 0.4] | 5.0 [3.9; 6.3] | 19.7 [15.9; 24.0] | 38.4 [32.2; 45.1] | **15.3 [12.7; 18.1]** | 17.5 [14.3; 20.9] | 78.5 [73.0; 83.8] |
| 11 | 33 | 177147 | 0.0012 [0.0009; 0.0015] | 0.2 [0.1; 0.2] | 3.7 [2.9; 4.7] | 18.1 [14.6; 21.8] | 38.6 [32.7; 44.7] | **17.2 [14.1; 20.7]** | 19.6 [16.6; 22.9] | 76.8 [70.7; 82.7] |
| 12 | 36 | 531441 | 0.0004 [0.0003; 0.0005] | 0.1 [0.0; 0.1] | 2.0 [1.4; 2.7] | 10.5 [8.2; 13.3] | 24.6 [20.6; 29.1] | **13.0 [10.4; 15.9]** | 14.7 [12.3; 17.2] | 66.0 [58.7; 72.8] |

**m = 3**

| p | qubit | érvényes kiosztás | egyenletes | QAOA r = 4 | QAOA r = 12 | QAOA r = 32 | QAOA r = 64 | 1-opt, egyenletes indítás | 1-opt, elutasítás nélküli indítás | SA |
|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 16 | 256 | 1.1 [1.0; 1.4] | 15.4 [13.0; 18.1] | 30.8 [26.8; 35.0] | 52.6 [47.3; 58.1] | 70.0 [64.2; 75.7] | **47.4 [41.4; 53.7]** | 49.9 [43.8; 56.2] | 100.0 [100.0; 100.0] |
| 5 | 20 | 1024 | 0.17 [0.13; 0.20] | 4.0 [3.3; 4.8] | 11.8 [9.7; 14.1] | 28.6 [24.6; 32.7] | 47.8 [42.5; 53.1] | **20.7 [17.9; 23.8]** | 22.9 [19.7; 26.4] | 99.2 [98.2; 100.0] |
| 6 | 24 | 4096 | 0.0464 [0.0366; 0.0578] | 2.2 [1.8; 2.7] | 7.1 [5.5; 8.8] | 19.5 [15.7; 23.5] | 35.2 [29.2; 41.4] | **9.3 [7.4; 11.3]** | 10.6 [8.5; 12.9] | 83.5 [77.5; 89.3] |
| 7 | 28 | 16384 | 0.0096 [0.0073; 0.0122] | 0.6 [0.5; 0.7] | 3.2 [2.5; 3.9] | 11.6 [9.4; 14.0] | 23.4 [19.6; 27.6] | **6.5 [5.3; 7.8]** | 7.8 [6.4; 9.4] | 59.7 [53.2; 66.2] |
| 8 | 32 | 65536 | 0.0037 [0.0026; 0.0049] | 0.2 [0.2; 0.3] | 2.1 [1.6; 2.9] | 9.9 [7.4; 12.8] | 22.7 [17.4; 28.5] | **6.7 [5.2; 8.5]** | 7.8 [6.0; 9.8] | 50.3 [42.3; 58.5] |
| 9 | 36 | 262144 | 0.0007 [0.0005; 0.0010] | 0.1 [0.1; 0.1] | 1.1 [0.8; 1.4] | 6.2 [4.9; 7.7] | 16.1 [13.0; 19.4] | **7.0 [5.6; 8.5]** | 7.7 [6.2; 9.3] | 46.0 [39.3; 52.8] |

![P(opt) a méret függvényében](p_opt_meret.png)

### Csökkenési meredekség

A log2 P(opt) lineáris illesztése p-re: bit / hozzáadott pár (negatívabb = gyorsabban fogy). Első érték: a példányátlag logaritmusa; zárójelben a geometriai átlagé. [95% bootstrap CI, a példányok méretenkénti újramintavételezésével.] A mély rámpák kis p-n már telítődnek (P(opt) közel 100%), ott az illesztett egyenes nem aszimptotikus kitevő.

| módszer | m = 2 (p = 4…12) | m = 3 (p = 4…9) |
|---|---|---|
| egyenletes véletlen | -1.54 [-1.59; -1.49] (-1.55) | -2.05 [-2.14; -1.97] (-2.10) |
| QAOA r = 1 | -1.46 [-1.50; -1.42] (-1.47) | -1.92 [-1.99; -1.85] (-1.96) |
| QAOA r = 2 | -1.33 [-1.37; -1.29] (-1.35) | -1.87 [-1.94; -1.80] (-1.92) |
| QAOA r = 3 | -1.16 [-1.21; -1.12] (-1.19) | -1.69 [-1.76; -1.62] (-1.72) |
| QAOA r = 4 | -1.04 [-1.09; -1.00] (-1.09) | -1.54 [-1.61; -1.47] (-1.57) |
| QAOA r = 6 | -0.83 [-0.89; -0.78] (-0.89) | -1.30 [-1.38; -1.23] (-1.34) |
| QAOA r = 8 | -0.68 [-0.73; -0.63] (-0.72) | -1.12 [-1.20; -1.04] (-1.17) |
| QAOA r = 12 | -0.53 [-0.57; -0.49] (-0.57) | -0.93 [-1.01; -0.86] (-1.00) |
| QAOA r = 16 | -0.49 [-0.53; -0.45] (-0.54) | -0.82 [-0.90; -0.74] (-0.89) |
| QAOA r = 24 | -0.39 [-0.43; -0.36] (-0.43) | -0.66 [-0.73; -0.59] (-0.72) |
| QAOA r = 32 | -0.31 [-0.35; -0.28] (-0.34) | -0.59 [-0.66; -0.53] (-0.65) |
| QAOA r = 48 | -0.24 [-0.27; -0.22] (-0.27) | -0.48 [-0.54; -0.42] (-0.53) |
| QAOA r = 64 | -0.20 [-0.23; -0.18] (-0.22) | -0.41 [-0.47; -0.36] (-0.47) |
| **1-opt, egyenletes indítás** | -0.20 [-0.24; -0.17] (-0.22) | -0.55 [-0.61; -0.49] (-0.60) |
| 1-opt, elutasítás nélküli indítás | -0.21 [-0.24; -0.18] (-0.22) | -0.53 [-0.59; -0.47] (-0.58) |
| SA (v2 beállítás) | -0.07 [-0.09; -0.06] (-0.08) | -0.26 [-0.30; -0.22] (-0.29) |

## 4. Megtérülési mélység (r*) és a megoldásig szükséges minták

r*: a legkisebb mélység, amelynél a QAOA példányátlagos P(opt)-ja eléri a helyi keresés egy újraindításáét (log r-ben interpolálva a vizsgált mélységek között) [95% bootstrap CI]; „példánymedián”: a példányonként számolt r* mediánja.

**m = 2**

| p | qubit | r* az egyenletes indítású 1-opt ellen | példánymedián | r* az elutasítás nélküli indítású 1-opt ellen | példánymedián | QAOA > 1-opt a példányok ennyi %-án, r = 4 | QAOA > 1-opt a példányok ennyi %-án, r = 12 | QAOA > 1-opt a példányok ennyi %-án, r = 32 | QAOA > 1-opt a példányok ennyi %-án, r = 64 |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 12 | **13.4** [11.8; 15.4] | 12.7 | 19.0 [16.5; 22.5] | 19.0 | 0 | 43 | 97 | 100 |
| 5 | 15 | **14.8** [12.6; 17.4] | 13.1 | 18.4 [15.6; 21.6] | 16.8 | 0 | 40 | 97 | 97 |
| 6 | 18 | **15.3** [12.7; 18.3] | 13.2 | 18.4 [15.6; 22.2] | 17.4 | 0 | 43 | 90 | 97 |
| 7 | 21 | **17.7** [15.5; 20.0] | 17.7 | 20.3 [17.5; 23.5] | 22.2 | 0 | 17 | 93 | 100 |
| 8 | 24 | **21.8** [19.0; 24.8] | 21.8 | 24.0 [20.6; 26.6] | 23.2 | 0 | 10 | 87 | 100 |
| 9 | 27 | **25.0** [21.5; 28.5] | 21.5 | 27.2 [24.0; 31.4] | 25.1 | 0 | 0 | 77 | 93 |
| 10 | 30 | **26.7** [24.5; 29.5] | 27.7 | 29.3 [26.4; 32.5] | 30.7 | 0 | 0 | 63 | 100 |
| 11 | 33 | **30.8** [27.8; 34.5] | 29.7 | 33.7 [30.5; 37.4] | 33.9 | 0 | 0 | 57 | 97 |
| 12 | 36 | **36.5** [32.8; 41.2] | 35.5 | 40.0 [35.8; 45.6] | 39.8 | 0 | 0 | 30 | 93 |

**m = 3**

| p | qubit | r* az egyenletes indítású 1-opt ellen | példánymedián | r* az elutasítás nélküli indítású 1-opt ellen | példánymedián | QAOA > 1-opt a példányok ennyi %-án, r = 4 | QAOA > 1-opt a példányok ennyi %-án, r = 12 | QAOA > 1-opt a példányok ennyi %-án, r = 32 | QAOA > 1-opt a példányok ennyi %-án, r = 64 |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 16 | **25.9** [21.2; 31.6] | 25.2 | 28.6 [23.8; 34.5] | 27.3 | 0 | 13 | 60 | 93 |
| 5 | 20 | **21.9** [19.0; 25.3] | 23.4 | 24.7 [21.4; 27.9] | 25.3 | 0 | 7 | 90 | 100 |
| 6 | 24 | **15.4** [13.2; 17.3] | 16.4 | 17.2 [15.0; 19.2] | 17.7 | 0 | 27 | 90 | 100 |
| 7 | 28 | **19.6** [17.3; 23.0] | 19.3 | 22.8 [19.5; 26.7] | 23.4 | 0 | 7 | 80 | 100 |
| 8 | 32 | **23.8** [21.4; 26.3] | 25.5 | 26.3 [24.0; 29.1] | 27.3 | 0 | 3 | 80 | 97 |
| 9 | 36 | **34.0** [29.3; 38.5] | 34.7 | 35.9 [32.2; 40.6] | 36.1 | 0 | 0 | 43 | 93 |

![r* a méret függvényében](r_csillag.png)

### N99 és költségkiértékelés a megoldásig

N99 a példányátlagos P(opt)-ból (zárójelben a példányonkénti N99 mediánja). A helyi keresésnél és az SA-nál a megoldásig szükséges költségkiértékelés = N99 × kiértékelés / újraindítás (példánymedián). Egy QAOA-minta egy teljes áramkör-futtatás; egy költségkiértékelés egy O(p) klasszikus művelet – a két oszlop nem azonos egység.

**m = 2**

| p | N99 QAOA r = 4 | N99 QAOA r = 12 | N99 QAOA r = 32 | N99 QAOA r = 64 | N99 1-opt (egyenletes) | N99 1-opt (elut. nélküli) | kiértékelés / 1-opt újraindítás (egyenletes; elut. nélküli) | 1-opt: kiértékelés a megoldásig (egyenletes; elut. nélküli) | SA: P(opt) / újraindítás %; kiértékelés a megoldásig |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 19.5 (22.1) | 8.8 (9.5) | 4.2 (3.9) | 2.5 (2.2) | 8.0 (9.2) | 6.1 (6.6) | 23; 17 | 212; 113 | 100.0; 3001 |
| 5 | 34.1 (43.3) | 11.7 (12.9) | 5.6 (6.3) | 3.3 (3.2) | 10.1 (11.6) | 8.5 (9.8) | 32; 26 | 384; 272 | 100.0; 3001 |
| 6 | 78.5 (90.7) | 18.2 (19.6) | 6.7 (6.9) | 3.7 (3.5) | 14.1 (15.2) | 11.6 (13.1) | 46; 40 | 668; 502 | 100.0; 3001 |
| 7 | 153 (195) | 27.4 (29.9) | 8.7 (8.5) | 4.3 (3.6) | 17.2 (18.8) | 14.6 (15.4) | 59; 55 | 1128; 922 | 98.3; 3001 |
| 8 | 358 (420) | 39.1 (44.0) | 11.9 (13.0) | 5.9 (5.8) | 19.3 (19.9) | 17.5 (20.7) | 77; 75 | 1552; 1473 | 92.5; 4613 |
| 9 | 669 (748) | 52.5 (57.0) | 13.6 (14.7) | 6.5 (6.5) | 19.2 (24.0) | 16.9 (19.3) | 95; 98 | 2139; 1871 | 86.3; 6002 |
| 10 | 1629 (2270) | 88.9 (112) | 21.0 (25.7) | 9.5 (11.2) | 27.8 (34.3) | 23.9 (29.9) | 117; 125 | 3702; 3822 | 78.5; 8587 |
| 11 | 2869 (3670) | 121 (157) | 23.0 (24.9) | 9.4 (9.3) | 24.4 (29.9) | 21.1 (23.5) | 139; 156 | 4106; 3498 | 76.8; 8587 |
| 12 | 6571 (8821) | 227 (306) | 41.6 (46.1) | 16.3 (16.4) | 33.1 (36.1) | 28.9 (27.4) | 163; 190 | 5986; 5298 | 66.0; 11479 |

**m = 3**

| p | N99 QAOA r = 4 | N99 QAOA r = 12 | N99 QAOA r = 32 | N99 QAOA r = 64 | N99 1-opt (egyenletes) | N99 1-opt (elut. nélküli) | kiértékelés / 1-opt újraindítás (egyenletes; elut. nélküli) | 1-opt: kiértékelés a megoldásig (egyenletes; elut. nélküli) | SA: P(opt) / újraindítás %; kiértékelés a megoldásig |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 27.5 (34.1) | 12.5 (13.7) | 6.2 (6.9) | 3.8 (4.2) | 7.2 (9.4) | 6.7 (8.6) | 36; 29 | 337; 253 | 100.0; 3001 |
| 5 | 113 (143) | 36.6 (41.4) | 13.7 (14.2) | 7.1 (7.2) | 19.9 (22.6) | 17.7 (20.2) | 52; 41 | 1258; 839 | 99.2; 3001 |
| 6 | 205 (294) | 63.0 (97.7) | 21.3 (31.4) | 10.6 (13.6) | 47.3 (59.9) | 41.2 (55.2) | 62; 47 | 3704; 2623 | 83.5; 6002 |
| 7 | 769 (1032) | 143 (183) | 37.4 (38.0) | 17.2 (17.3) | 68.5 (79.3) | 56.3 (58.5) | 82; 70 | 6175; 4277 | 59.7; 17307 |
| 8 | 2009 (2942) | 212 (298) | 44.0 (58.5) | 17.9 (23.5) | 66.0 (72.4) | 56.7 (64.0) | 107; 99 | 8327; 6497 | 50.3; 18623 |
| 9 | 7246 (8430) | 417 (564) | 71.6 (80.9) | 26.2 (30.6) | 63.2 (67.6) | 57.2 (63.1) | 144; 134 | 9073; 7729 | 46.0; 23117 |

### CZ-BECSLÉS az r* mélységre (m = 2)

**Ez becslés, nem mérés.** A v3 `hw_cost.json` 12 qubites, sorozatos keverős CZ-számaira (FakeKingston, r = 1…8) illesztett egyenes: rögzített gyűrűn -3 + 135·r CZ (3 példány), szabad útválasztással -30 + 130·r CZ (1 példány), r* -ig extrapolálva (a mért tartomány r ≤ 8). 15 qubitre nincs mért CZ-szám: a 12 qubites egyenest a logikai kétqubites kapuk rétegenkénti számának arányával szoroztuk (50 / 36), azonos útválasztási többletet feltételezve – ez inkább alsó becslés, és 15 qubitre a „rögzített gyűrű” csak névleges.

| qubit | viszonyítás | r* | CZ (rögzített gyűrű meredeksége) | CZ (szabad útválasztás meredeksége) |
|---|---|---|---|---|
| 12 | 1-opt, egyenletes indítás | 13.4 | ≈ 1800 | ≈ 1700 |
| 12 | 1-opt, elutasítás nélküli indítás | 19.0 | ≈ 2560 | ≈ 2430 |
| 15 | 1-opt, egyenletes indítás | 14.8 | ≈ 2780 | ≈ 2620 |
| 15 | 1-opt, elutasítás nélküli indítás | 18.4 | ≈ 3460 | ≈ 3280 |

Összevetésül: a v3 zajos szimulációja szerint a 12 qubites áramkörnél már r = 3–4 (kb. 400–550 CZ) mellett a zaj dönt.

## 5. Szűrt és szűretlen példányok (kiválasztási torzítás)

Szűrt = a v3 szűrőjén átmenő példányok (a mohó nem optimális ÉS egyenletes érvényes P(opt) ≤ 0,02). Átlagos P(opt) % és r*.

**m = 2**

| p | n szűrt / összes | kiesik: mohó optimális | kiesik: P(opt) > 0,02 | 1-opt (egyenletes): összes → szűrt | QAOA r = 12: összes → szűrt | QAOA r = 32: összes → szűrt | r*: összes → szűrt |
|---|---|---|---|---|---|---|---|
| 4 | 16 / 30 | 11 | 7 | 43.6 → 37.5 | 40.8 → 35.3 | 66.7 → 62.0 | 13.4 → 13.0 |
| 5 | 23 / 30 | 7 | 2 | 36.7 → 32.8 | 32.4 → 29.5 | 56.3 → 53.2 | 14.8 → 14.1 |
| 6 | 26 / 30 | 4 | 0 | 27.8 → 26.3 | 22.4 → 21.4 | 49.7 → 47.8 | 15.3 → 15.1 |
| 7 | 29 / 30 | 1 | 0 | 23.5 → 23.6 | 15.4 → 15.3 | 41.3 → 41.1 | 17.7 → 17.9 |
| 8 | 29 / 30 | 1 | 0 | 21.2 → 21.1 | 11.1 → 11.1 | 32.1 → 32.0 | 21.8 → 21.8 |
| 9 | 30 / 30 | 0 | 0 | 21.3 → 21.3 | 8.4 → 8.4 | 28.8 → 28.8 | 25.0 → 25.0 |
| 10 | 30 / 30 | 0 | 0 | 15.3 → 15.3 | 5.0 → 5.0 | 19.7 → 19.7 | 26.7 → 26.7 |
| 11 | 30 / 30 | 0 | 0 | 17.2 → 17.2 | 3.7 → 3.7 | 18.1 → 18.1 | 30.8 → 30.8 |
| 12 | 30 / 30 | 0 | 0 | 13.0 → 13.0 | 2.0 → 2.0 | 10.5 → 10.5 | 36.5 → 36.5 |

Meredekség (bit / pár), összes → szűrt: 1-opt: -0.20 → -0.18; 1-opt elut. nélküli: -0.21 → -0.19; QAOA r = 4: -1.04 → -1.00; QAOA r = 12: -0.53 → -0.51; QAOA r = 32: -0.31 → -0.30; QAOA r = 64: -0.20 → -0.20.

**m = 3**

| p | n szűrt / összes | kiesik: mohó optimális | kiesik: P(opt) > 0,02 | 1-opt (egyenletes): összes → szűrt | QAOA r = 12: összes → szűrt | QAOA r = 32: összes → szűrt | r*: összes → szűrt |
|---|---|---|---|---|---|---|---|
| 4 | 15 / 30 | 13 | 3 | 47.4 → 43.2 | 30.8 → 27.9 | 52.6 → 47.9 | 25.9 → 26.4 |
| 5 | 30 / 30 | 0 | 0 | 20.7 → 20.7 | 11.8 → 11.8 | 28.6 → 28.6 | 21.9 → 21.9 |
| 6 | 24 / 30 | 6 | 0 | 9.3 → 8.8 | 7.1 → 6.5 | 19.5 → 18.5 | 15.4 → 15.8 |
| 7 | 30 / 30 | 0 | 0 | 6.5 → 6.5 | 3.2 → 3.2 | 11.6 → 11.6 | 19.6 → 19.6 |
| 8 | 30 / 30 | 0 | 0 | 6.7 → 6.7 | 2.1 → 2.1 | 9.9 → 9.9 | 23.8 → 23.8 |
| 9 | 30 / 30 | 0 | 0 | 7.0 → 7.0 | 1.1 → 1.1 | 6.2 → 6.2 | 34.0 → 34.0 |

Meredekség (bit / pár), összes → szűrt: 1-opt: -0.55 → -0.53; 1-opt elut. nélküli: -0.53 → -0.51; QAOA r = 4: -1.54 → -1.51; QAOA r = 12: -0.93 → -0.91; QAOA r = 32: -0.59 → -0.57; QAOA r = 64: -0.41 → -0.40.

## 6. Az átvitel ára: saját méreten újraválasztott rámpa

A rámpát a saját méret 10 kiválasztó példányán újraválasztottuk (ugyanaz az energia-szabály). Keresés: legfeljebb 600000 amplitúdóig durva-finom rács (v3 `select_ramp_c2f`, a p = 4-es optimumból is indítva), fölötte csak HELYI keresés a p = 4-es rámpa körül (7 × 7 ablak, szélre eső optimumnál újraközpontozva, majd 5 × 5). Ebben a futásban minden méret a durva-finom rácsot kapta (Δγ ≤ 4, Δβ ≤ 1 tartomány). A szabály az energiát minimalizálja, nem a P(opt)-ot, ezért a saját rámpa P(opt)-ja kisebb is lehet. Teszt P(opt) %, páros különbség [95% CI].

| m | p | qubit | r | p = 4 rámpa (Δγ; Δβ) | saját rámpa (Δγ; Δβ) | ⟨H⟩/⟨H⟩_W a kiválasztón: p = 4 → saját | teszt P(opt): p = 4 rámpa | saját rámpa | nyereség (százalékpont) | Wilcoxon p | belső pont? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 6 | 18 | 4 | 2.14; 0.220 | 2.23; 0.200 | 0.6821 → 0.6800 | 5.70 | 5.65 | -0.04 [-0.17; +0.10] | 0.27 | igen |
| 2 | 6 | 18 | 12 | 2.37; 0.175 | 2.47; 0.155 | 0.6061 → 0.6045 | 22.40 | 22.18 | -0.22 [-0.71; +0.29] | 0.36 | igen |
| 2 | 6 | 18 | 32 | 2.30; 0.135 | 2.51; 0.115 | 0.5792 → 0.5775 | 49.73 | 50.11 | +0.39 [-0.61; +1.34] | 0.3 | igen |
| 2 | 9 | 27 | 4 | 2.14; 0.220 | 2.82; 0.190 | 0.7971 → 0.7872 | 0.69 | 0.97 | +0.29 [+0.25; +0.32] | 1.9e-09 | igen |
| 2 | 9 | 27 | 12 | 2.37; 0.175 | 2.97; 0.165 | 0.6981 → 0.6937 | 8.40 | 11.03 | +2.63 [+2.21; +3.07] | 1.9e-09 | igen |
| 2 | 9 | 27 | 32 | 2.30; 0.135 | 3.02; 0.110 | 0.6681 → 0.6656 | 28.81 | 34.43 | +5.61 [+4.38; +6.95] | 3.7e-09 | igen |
| 2 | 12 | 36 | 4 | 2.14; 0.220 | 3.53; 0.180 | 0.8104 → 0.7952 | 0.07 | 0.18 | +0.10 [+0.08; +0.14] | 1.9e-09 | igen |
| 2 | 12 | 36 | 12 | 2.37; 0.175 | 3.37; 0.155 | 0.7297 → 0.7170 | 2.01 | 3.75 | +1.73 [+1.34; +2.22] | 1.9e-09 | igen |
| 2 | 12 | 36 | 32 | 2.30; 0.135 | 3.81; 0.105 | 0.6980 → 0.6929 | 10.49 | 19.89 | +9.40 [+8.13; +10.70] | 1.9e-09 | igen |
| 3 | 6 | 24 | 4 | 2.08; 0.255 | 2.21; 0.225 | 0.5014 → 0.4941 | 2.22 | 2.31 | +0.09 [+0.05; +0.14] | 2.4e-05 | igen |
| 3 | 6 | 24 | 12 | 2.40; 0.180 | 2.65; 0.165 | 0.4238 → 0.4218 | 7.05 | 7.48 | +0.42 [+0.25; +0.63] | 8e-06 | igen |
| 3 | 6 | 24 | 32 | 2.25; 0.145 | 2.42; 0.135 | 0.3782 → 0.3768 | 19.47 | 19.59 | +0.12 [-0.23; +0.49] | 0.67 | igen |
| 3 | 9 | 36 | 4 | 2.08; 0.255 | 2.82; 0.190 | 0.7297 → 0.7058 | 0.06 | 0.09 | +0.02 [+0.02; +0.03] | 1.9e-09 | igen |
| 3 | 9 | 36 | 12 | 2.40; 0.180 | 2.97; 0.160 | 0.6333 → 0.6259 | 1.10 | 1.44 | +0.34 [+0.25; +0.45] | 3.7e-09 | igen |
| 3 | 9 | 36 | 32 | 2.25; 0.145 | 3.23; 0.125 | 0.5896 → 0.5819 | 6.23 | 9.31 | +3.08 [+2.15; +4.09] | 2.6e-08 | igen |

**r* a saját méreten választott rámpával** (durva: csak a három újraválasztott mélységből, log r-ben interpolálva; az egyenletes indítású 1-opt ellen). Összevetésül ugyanebből a három mélységből a p = 4-es rámpával, és a teljes mélységrácsból (4. szakasz):

| m | p | qubit | mélységek | r* saját rámpával | r* p = 4 rámpával (ugyanaz a 3 mélység) | r* p = 4 rámpával (teljes rács) |
|---|---|---|---|---|---|---|
| 2 | 6 | 18 | 4, 12, 32 | 14.6 | 14.6 | 15.3 |
| 2 | 9 | 27 | 4, 12, 32 | 18.5 | 22.3 | 25.0 |
| 2 | 12 | 36 | 4, 12, 32 | 21.0 | > 32 | 36.5 |
| 3 | 6 | 24 | 4, 12, 32 | 13.9 | 14.3 | 15.4 |
| 3 | 9 | 36 | 4, 12, 32 | 24.1 | > 32 | 34.0 |

## 7. Futási idők

- m = 2: rámpaválasztás 0.3 perc; teljes futás 39.0 perc (4 BLAS-szál, BelowNormal prioritás).
- m = 3: rámpaválasztás 0.8 perc; teljes futás 23.4 perc (4 BLAS-szál, BelowNormal prioritás).

## 8. Fájlok

- `scale_m2.json`, `scale_m3.json`: rámpák, példányonkénti sorok, átviteli változat; `stats.json`: az összesítések.
- `p_opt_meret.png`
- `r_csillag.png`
