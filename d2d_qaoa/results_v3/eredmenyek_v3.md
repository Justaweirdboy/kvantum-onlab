# D2D csatornakiosztás QAOA-val – v3: javított keverő-előjel, független tesztpéldányok

*Ezt a fájlt a `d2d_v3.py --report` állítja elő a `results_v3/` JSON-fájljaiból. A 2–6. szakasz számai a TESZT-példányokon mért, egzakt (mintavételi zaj nélküli) értékek; a 7. szakasz H3' zajos szimulációjának számai viszont MINTAVÉTELEZETT értékek (4096 minta futásonként). A rögzített rámpa hiperparamétereit (Δγ, Δβ, λ) kizárólag a KIVÁLASZTÓ példányokon választottuk. Három dolog NEM „csak kiválasztó”: (1) az INTERP szándékosan tesztpéldányonként tanít; (2) a γ = 0 kontroll β-ját tesztpéldányonként választjuk; (3) a zajos szimuláció és a hardvercsomag mélységeit a `choose_depths` a 12 qubites TESZT-példányok ideális értékeiből választotta (a 7. szakasz közli, mit adott volna ugyanez a szabály csak kiválasztó adatból).*

## 1. Konvenció és önellenőrzés

- Költségréteg: `U_C(γ) = exp(−i γ C / skála)`, keverőréteg: `U_M(β) = exp(−i β H_M)`, `γ, β ≥ 0`.
- Kényszermegőrző (CP) változat: `H_M = −Σ_gyűrű (XX + YY)`, ennek **alapállapota** a W-állapot (egy-gerjesztéses spektrum: −4, +2, +2). Kapukkal: élenként `rxx(−2β)·ryy(−2β)` (sorozatos keverő), illetve a „pontos (vonal)” keverő három számőrző kétqubites kapuból egy vonalon.
- **Mit jelent itt a „pontos”:** a vonalkeverő csak az egy-gerjesztéses (one-hot, azaz érvényes) altérben egyezik meg a gyűrű-XY exponenciálisával `exp(+iβ Σ_gyűrű(XX+YY))`; a két-gerjesztéses altérben eltér tőle (a teljes 8×8-as unitér NEM a gyűrű-exponenciális). Ideális szimulációban ez nem számít, mert az állapot az érvényes altérben marad; zaj alatt, amikor az állapot kiszivárog onnan, a két áramkör már nem ugyanazt a keverőt valósítja meg.
- Büntetőtagos változat: `H_M = −Σ X`, alapállapota `|+⟩^n`; kapukkal `rx(−2β)`.
- A korábbi szakaszok (v1, v2, train, hw) `rxx(2β)·ryy(2β)`-t, illetve `rx(2β)`-t használtak, vagyis `H_M = +Σ(...)`-t, amelynek a W / `|+⟩` a LEGFELSŐ sajátállapota: pozitív γ, β mellett a rámpa a legrosszabb költség felé visz. Itt ez csak kontrollként szerepel („fordított előjel”).
- `python d2d_v3.py --selftest`: 9 ellenőrzés (alapállapot; CP3 ≡ CPSim β → −β mellett; a v3 áramkörök Aer-állapotvektora ≡ CP3 / Pen3; a vonalas pontos keverő blokkhibája ~1e-14, W-invariáns, nulla nem érvényes tömeg; a bírálat példája: 18,4% ↔ 0,02%; statisztika; rögzített gyűrű; a hardvercsomag mérőszám-kódja szimulált counts-on; a helyi keresési alapszint egy függetlenül megírt ereszkedéshez képest).

## 2. Példányok és klasszikus alapszintek

Generátor és szűrő: a v2-é változatlanul (megtartva, ha a mohó nem optimális és az egyenletes véletlen érvényes P(opt) ≤ 0.02). Magok 1000-től, sorrendben: az első 10 megtartott a KIVÁLASZTÓ, a következő 30 a TESZT halmaz.

| méret | qubit | vizsgált magok | megtartva | elvetve: mohó optimális | elvetve: P(opt) > 0,02 | mindkettő | az optimum elutasít (vizsgáltak közül) |
|---|---|---|---|---|---|---|---|
| (4,2) | 12 | 1000–1064 (65) | 40 | 19 | 14 | 8 | 3 |
| (5,2) | 15 | 1000–1053 (54) | 40 | 14 | 0 | 0 | 23 |
| (6,2) | 18 | 1000–1041 (42) | 40 | 2 | 0 | 0 | 37 |

Klasszikus alapszintek a tesztpéldányokon (átlag [95% bootstrap CI], %):

| qubit | érvényes kiosztások | mohó optimális | mohó + 1-opt optimális | SA találati arány / újraindítás (költségkiértékelés) | **véletlen indítás + 1-opt helyi keresés: P(opt) / újraindítás (költségkiértékelés)** | egyenletes érvényes P(opt) | elutasítás nélküli véletlen P(opt) | legjobb közös marginális P(opt) (orákulum) | P(4096 egyenletes mintából legalább egy optimum) |
|---|---|---|---|---|---|---|---|---|---|
| 12 | 81 | 0 | 3 | 100.0 (3001 / újraindítás, 60020 összesen) | **35.8 [32.6; 39.2]** (24 / újraindítás) | 1.23 [1.23; 1.23] | 6.25 [6.25; 6.25] | 6.25 [6.25; 6.25] | 100.00 |
| 15 | 243 | 0 | 23 | 100.0 (3001 / újraindítás, 60020 összesen) | **33.7 [29.2; 38.6]** (33 / újraindítás) | 0.52 [0.44; 0.63] | 1.67 [0.94; 2.40] | 2.11 [1.41; 2.83] | 100.00 |
| 18 | 729 | 0 | 43 | 99.8 (3001 / újraindítás, 60020 összesen) | **32.9 [28.0; 38.2]** (46 / újraindítás) | 0.22 [0.17; 0.29] | 0.16 [0.00; 0.31] | 0.41 [0.27; 0.57] | 99.75 |

„Véletlen indítás + 1-opt helyi keresés”: egyenletesen véletlen kezdő kiosztásból (elutasítással együtt) a legjobb egyetlen-pár-átsorolást ismételjük, amíg van javító lépés (`d2d_v2.local_search`). A P(opt) nem mintavételezett: mind a (m+1)^p indítást felsoroltuk, a szám azon indítások aránya, amelyek optimumban végződnek; a kiválasztó példányokra is kiszámoltuk (`classical_ls.json`).

**Nyíltan:** ezek kis példányok. Az érvényes tér 81 / 243 / 729 elemű, a szimulált lehűtés EGY újraindítása több költségkiértékelést használ, mint ahány érvényes kiosztás van, és 4096 egyenletes véletlen minta gyakorlatilag biztosan tartalmazza az optimumot. A legolcsóbb klasszikus véletlenített heurisztika, a véletlen indítású 1-opt helyi keresés EGYETLEN újraindítása átlagosan 35.8 / 33.7 / 32.9 % valószínűséggel ér optimumba (24 / 33 / 46 költségkiértékeléssel; 12 / 15 / 18 qubit). Az ideális (zajmentes) CP rámpa r = 12-nél 33.9 / 26.7 / 22.9 %-ot ad, vagyis a legnagyobb vizsgált mélységben is legfeljebb egyetlen helyi keresési újraindítás szintjén van, kisebb mélységben és nagyobb méreten pedig alatta (páros összehasonlítás: 6. szakasz). **Ezeken a példányokon tehát a QAOA nem jobb a klasszikus heurisztikánál, mintánként sem.** Az „egyenletes érvényes” és a „legjobb közös marginális” alapszint struktúra nélküli mintavétel, nem versenyképes klasszikus módszer; a hozzájuk mért arányok csak azt mutatják, mennyit javít az áramkör a struktúra nélküli mintavételen. Az eredmények értéke a módszerek összehasonlítása (CP ↔ büntetőtagos; a keverő és a kezdőállapot illesztése, azaz az előjel) és a hardveres megvalósíthatóság. A „legjobb közös marginális” orákulum-alapszint: az optimum ismeretében hangolt, minden párra közös szorzateloszlás.

## 3. A. kísérlet – rögzített lineáris rámpa, PÉLDÁNYONKÉNTI TANÍTÁS NÉLKÜL

Ütemezés: `γ_l = Δγ·(l−½)/r`, `β_l = Δβ·(1−(l−½)/r)`. Minden r-re egyetlen (Δγ, Δβ) pár, a 12 qubites KIVÁLASZTÓ példányokon rácskereséssel választva; célfüggvény: a `⟨H⟩/⟨H⟩_W` átlaga (várható költség a kezdőállapot érvényes-átlagához képest; az optimum ismerete nélkül). Rács: CP 0,05 × 0,025, büntetőtagos 0,1 × 0,05, utána 5-ször finomabb helyi rács; a tartományt automatikusan bővítjük, amíg az optimum belső pont. Büntetőtagosnál λ ∈ {γmax+1; 1,5; 2; 3 × γmax}: minden λ-ra az energia-szabály választ rámpát, a λ-k közül a kiválasztó példányok átlagos P(opt)-ja dönt.

Választott paraméterek (12 qubites kiválasztó halmaz):

| r | CP, sorozatos gyűrűkeverő: Δγ; Δβ | CP, pontos (vonal) keverő: Δγ; Δβ | Büntetőtagos: Δγ; Δβ; λ | mind belső pont? |
|---|---|---|---|---|
| 1 | 1.81; 0.300 | 1.93; 0.290 | 0.76; 0.810; 1.5gmax | igen |
| 2 | 1.79; 0.255 | 1.81; 0.265 | 1.16; 0.550; 3gmax | igen |
| 3 | 2.01; 0.235 | 1.97; 0.275 | 1.76; 0.540; 2gmax | igen |
| 4 | 2.12; 0.215 | 1.94; 0.250 | 2.42; 0.570; gmax+1 | igen |
| 5 | 2.18; 0.200 | 1.98; 0.235 | 1.34; 0.770; gmax+1 | igen |
| 6 | 2.26; 0.190 | 2.06; 0.220 | 1.44; 0.670; gmax+1 | igen |
| 8 | 2.33; 0.180 | 2.14; 0.205 | 1.38; 0.550; gmax+1 | igen |
| 12 | 2.27; 0.170 | 2.13; 0.190 | 1.44; 0.540; gmax+1 | igen |

**P(optimum) [%]** – a 12 qubiten választott rámpa változatlanul minden méretre, tesztpéldányok, átlag [95% CI]:

| qubit | módszer | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=8 | r=12 |
|---|---|---|---|---|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | 8.0 [7.5; 8.5] | 10.6 [9.9; 11.3] | 14.5 [13.5; 15.6] | 17.4 [15.9; 18.9] | 19.7 [17.8; 21.5] | 22.0 [19.8; 24.3] | 26.3 [23.6; 29.0] | 33.9 [30.8; 37.0] |
| 12 | CP, pontos (vonal) keverő | 7.5 [6.9; 8.1] | 9.3 [8.7; 10.0] | 14.2 [13.1; 15.2] | 17.2 [15.8; 18.6] | 20.1 [18.4; 21.9] | 22.9 [20.8; 25.1] | 27.7 [25.1; 30.5] | 35.2 [32.0; 38.6] |
| 12 | Büntetőtagos | 0.4 [0.4; 0.4] | 0.8 [0.8; 0.8] | 1.2 [1.1; 1.2] | 2.1 [2.0; 2.2] | 2.9 [2.7; 3.1] | 4.4 [4.1; 4.7] | 6.1 [5.8; 6.5] | 10.5 [9.7; 11.4] |
| 15 | CP, sorozatos gyűrűkeverő | 3.6 [3.0; 4.2] | 4.9 [4.0; 5.8] | 7.3 [6.1; 8.6] | 9.6 [8.1; 11.3] | 11.9 [10.1; 13.9] | 14.5 [12.4; 16.7] | 19.3 [16.7; 22.1] | 26.7 [23.0; 30.4] |
| 15 | CP, pontos (vonal) keverő | 3.4 [2.9; 4.0] | 4.5 [3.8; 5.2] | 7.3 [6.2; 8.5] | 9.3 [7.9; 10.9] | 11.7 [10.0; 13.6] | 14.3 [12.2; 16.5] | 19.1 [16.3; 22.0] | 26.7 [22.9; 30.5] |
| 15 | Büntetőtagos | 0.1 [0.1; 0.1] | 0.3 [0.3; 0.4] | 0.4 [0.4; 0.5] | 0.7 [0.6; 0.8] | 1.0 [0.9; 1.2] | 1.7 [1.4; 2.0] | 2.5 [2.1; 3.0] | 4.5 [3.8; 5.3] |
| 18 | CP, sorozatos gyűrűkeverő | 1.4 [1.2; 1.7] | 2.1 [1.8; 2.6] | 3.7 [3.2; 4.3] | 5.6 [4.8; 6.4] | 7.7 [6.6; 8.8] | 10.2 [8.8; 11.8] | 15.3 [13.0; 17.8] | 22.9 [19.5; 26.5] |
| 18 | CP, pontos (vonal) keverő | 1.5 [1.2; 1.8] | 2.1 [1.8; 2.5] | 4.0 [3.4; 4.6] | 5.5 [4.7; 6.4] | 7.6 [6.5; 8.8] | 10.0 [8.6; 11.6] | 14.8 [12.7; 17.1] | 22.3 [19.1; 25.7] |
| 18 | Büntetőtagos | 0.0 [0.0; 0.0] | 0.1 [0.1; 0.1] | 0.1 [0.1; 0.2] | 0.2 [0.2; 0.3] | 0.3 [0.3; 0.4] | 0.6 [0.5; 0.8] | 1.0 [0.8; 1.2] | 1.9 [1.6; 2.2] |

**P(optimum | érvényes) [%] (CP-nél azonos a P(opt)-tal)** – a 12 qubiten választott rámpa változatlanul minden méretre, tesztpéldányok, átlag [95% CI]:

| qubit | módszer | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=8 | r=12 |
|---|---|---|---|---|---|---|---|---|---|
| 12 | Büntetőtagos | 1.6 [1.5; 1.6] | 1.4 [1.4; 1.5] | 2.1 [2.1; 2.2] | 6.2 [5.7; 6.6] | 5.3 [5.0; 5.7] | 5.9 [5.5; 6.2] | 6.6 [6.2; 7.0] | 13.2 [12.1; 14.3] |
| 15 | Büntetőtagos | 0.7 [0.6; 0.8] | 0.6 [0.5; 0.7] | 0.9 [0.8; 1.1] | 3.1 [2.7; 3.6] | 2.3 [2.0; 2.7] | 2.5 [2.2; 3.0] | 2.9 [2.4; 3.4] | 6.6 [5.6; 7.8] |
| 18 | Büntetőtagos | 0.3 [0.2; 0.4] | 0.3 [0.2; 0.3] | 0.4 [0.3; 0.6] | 1.6 [1.3; 2.0] | 1.1 [0.9; 1.3] | 1.1 [0.9; 1.4] | 1.3 [1.1; 1.6] | 3.5 [3.0; 4.2] |

**átlagos relatív többletköltség az érvényes mintákon [%]** – a 12 qubiten választott rámpa változatlanul minden méretre, tesztpéldányok, átlag [95% CI]:

| qubit | módszer | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=8 | r=12 |
|---|---|---|---|---|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | 86 [75; 97] | 71 [62; 81] | 52 [45; 61] | 44 [38; 52] | 39 [33; 46] | 34 [29; 41] | 28 [23; 34] | 20 [17; 24] |
| 12 | CP, pontos (vonal) keverő | 89 [79; 101] | 79 [69; 90] | 54 [46; 63] | 44 [38; 52] | 38 [32; 45] | 33 [28; 40] | 27 [23; 32] | 20 [17; 24] |
| 12 | Büntetőtagos | 201 [178; 224] | 206 [184; 230] | 181 [161; 202] | 99 [87; 112] | 110 [98; 124] | 104 [92; 117] | 97 [85; 110] | 55 [47; 65] |
| 15 | CP, sorozatos gyűrűkeverő | 52 [48; 57] | 42 [39; 46] | 31 [28; 35] | 26 [24; 29] | 23 [21; 26] | 20 [18; 23] | 16 [15; 18] | 12 [11; 14] |
| 15 | CP, pontos (vonal) keverő | 54 [50; 59] | 46 [42; 50] | 32 [29; 36] | 27 [24; 30] | 23 [21; 26] | 20 [18; 23] | 16 [15; 18] | 12 [11; 14] |
| 15 | Büntetőtagos | 109 [99; 118] | 112 [102; 122] | 98 [89; 107] | 55 [50; 60] | 64 [59; 70] | 61 [56; 66] | 57 [52; 62] | 33 [29; 36] |
| 18 | CP, sorozatos gyűrűkeverő | 47 [44; 50] | 37 [34; 40] | 28 [26; 31] | 24 [22; 25] | 20 [18; 21] | 17 [16; 18] | 13 [12; 14] | 9 [8; 10] |
| 18 | CP, pontos (vonal) keverő | 48 [44; 51] | 39 [36; 42] | 29 [26; 31] | 23 [22; 25] | 20 [18; 21] | 17 [16; 18] | 13 [12; 14] | 9 [9; 10] |
| 18 | Büntetőtagos | 77 [70; 84] | 79 [72; 87] | 69 [62; 76] | 41 [38; 45] | 50 [46; 54] | 48 [44; 52] | 45 [41; 48] | 27 [25; 30] |

Büntetőtagos: az érvényes minták aránya [%] (átlag):

| qubit | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=8 | r=12 |
|---|---|---|---|---|---|---|---|---|
| 12 | 25.5 | 57.9 | 54.7 | 34.3 | 54.5 | 75.1 | 92.2 | 80.3 |
| 15 | 18.1 | 49.1 | 44.1 | 23.0 | 43.2 | 65.6 | 86.2 | 68.4 |
| 18 | 12.6 | 40.8 | 34.2 | 14.5 | 33.3 | 55.9 | 78.1 | 54.8 |

**A büntetőtagos összehasonlítás méltányosságáról:** r = 4, 5, 6, 8, 12 esetén a választott λ a λ-rács ALSÓ széle (gmax+1), tehát a rács lefelé nem zárja közre a legjobb λ-t; a (Δγ, Δβ) párt ráadásul itt is az energia-szabály választja, nem a P(opt). A büntetőtagos számok ezért nem a módszer felső korlátját mutatják. A bíráló érzékenységvizsgálata (a három paraméter közvetlenül a kiválasztó P(opt) szerint választva) a 9. szakaszban szerepel: a büntetőtagos javul, de a CP többszörös előnye megmarad.

**Változat: a rámpa az adott méret saját kiválasztó halmazán választva** (P(optimum) [%], átlag [95% CI]; „–”: időkeret miatt nem futott):

| qubit | módszer | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=8 | r=12 |
|---|---|---|---|---|---|---|---|---|---|
| 15 | CP, sorozatos gyűrűkeverő | 3.6 [3.0; 4.3] | 5.0 [4.2; 6.0] | 7.6 [6.4; 9.0] | 10.1 [8.5; 11.8] | 12.9 [11.0; 14.9] | 15.5 [13.3; 17.8] | 20.1 [17.4; 22.9] | 28.2 [24.4; 32.0] |
| 15 | CP, pontos (vonal) keverő | 3.5 [3.0; 4.1] | 4.6 [4.0; 5.4] | 7.6 [6.4; 8.8] | 10.2 [8.7; 11.9] | 12.7 [10.8; 14.8] | 15.6 [13.3; 18.0] | 20.3 [17.4; 23.3] | 28.6 [24.7; 32.5] |
| 15 | Büntetőtagos | 0.1 [0.1; 0.1] | 0.3 [0.3; 0.4] | 0.4 [0.4; 0.5] | 0.7 [0.6; 0.8] | 1.0 [0.9; 1.2] | 1.7 [1.4; 2.0] | 2.5 [2.1; 3.0] | 4.6 [3.9; 5.4] |
| 18 | CP, sorozatos gyűrűkeverő | 1.4 [1.2; 1.7] | 2.2 [1.8; 2.6] | 3.8 [3.3; 4.5] | 5.8 [5.0; 6.7] | 8.2 [7.1; 9.5] | 11.0 [9.4; 12.7] | 16.1 [13.6; 18.8] | 24.2 [20.6; 27.9] |
| 18 | CP, pontos (vonal) keverő | 1.4 [1.2; 1.7] | 2.2 [1.9; 2.6] | 4.0 [3.4; 4.7] | 6.0 [5.1; 7.0] | 8.3 [7.1; 9.6] | 10.8 [9.3; 12.5] | 15.9 [13.6; 18.3] | 24.3 [20.8; 27.9] |
| 18 | Büntetőtagos | 0.0 [0.0; 0.0] | 0.1 [0.1; 0.1] | 0.2 [0.1; 0.2] | 0.2 [0.2; 0.3] | – | 0.6 [0.5; 0.8] | 1.0 [0.8; 1.2] | – |

A saját méreten választott paraméterek (Δγ; Δβ; λ a büntetőtagosnál):

| qubit | módszer | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=8 | r=12 |
|---|---|---|---|---|---|---|---|---|---|
| 15 | CP, sorozatos gyűrűkeverő | 1.88; 0.290 | 1.91; 0.250 | 2.18; 0.235 | 2.29; 0.215 | 2.43; 0.205 | 2.49; 0.195 | 2.49; 0.180 | 2.54; 0.165 |
| 15 | CP, pontos (vonal) keverő | 2.01; 0.280 | 1.91; 0.265 | 2.09; 0.275 | 2.19; 0.250 | 2.22; 0.235 | 2.32; 0.225 | 2.36; 0.205 | 2.42; 0.180 |
| 15 | Büntetőtagos | 0.71; 0.790; 2gmax | 1.15; 0.550; 3gmax | 1.62; 0.530; 3gmax | 2.41; 0.575; gmax+1 | 1.34; 0.770; gmax+1 | 1.48; 0.655; gmax+1 | 1.38; 0.550; gmax+1 | 1.49; 0.500; gmax+1 |
| 18 | CP, sorozatos gyűrűkeverő | 1.85; 0.250 | 1.99; 0.220 | 2.13; 0.225 | 2.23; 0.215 | 2.31; 0.205 | 2.35; 0.205 | 2.42; 0.190 | 2.45; 0.170 |
| 18 | CP, pontos (vonal) keverő | 1.94; 0.245 | 1.98; 0.230 | 2.05; 0.260 | 2.11; 0.245 | 2.17; 0.230 | 2.22; 0.220 | 2.30; 0.205 | 2.36; 0.175 |
| 18 | Büntetőtagos | 0.76; 0.823; 1.5gmax | 1.14; 0.550; 3gmax | 1.62; 0.530; 3gmax | 2.37; 0.583; gmax+1 | – | 1.47; 0.657; gmax+1 | 1.35; 0.550; gmax+1 | – |

Megjegyzés: a büntetőtagos „saját méret” keresés 15 qubiten durva (0,2 × 0,1) rács + helyi finomítás, 18 qubiten csak helyi keresés a 12 qubites optimum körül, 5 kiválasztó példányon (egy réteg szimulációja ott ~20 ms).

## 4. C. kísérlet – kontrollok (tesztpéldányok, P(optimum) [%], átlag [95% CI])

| qubit | módszer | csak kezdőállapot (r=0) | γ = 0, legjobb β (r=1) | fordított előjel r=1 | fordított előjel r=2 | fordított előjel r=3 | fordított előjel r=4 | fordított előjel r=5 | fordított előjel r=6 | fordított előjel r=8 | fordított előjel r=12 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | 1.23 [1.23; 1.23] | 1.68 [1.58; 1.75] | 0.06 [0.04; 0.09] | 0.01 [0.01; 0.02] | 0.03 [0.02; 0.04] | 0.01 [0.01; 0.03] | 0.01 [0.00; 0.03] | 0.01 [0.00; 0.03] | 0.01 [0.00; 0.02] | 0.01 [0.00; 0.02] |
| 12 | CP, pontos (vonal) keverő | 1.23 [1.23; 1.23] | 1.23 [1.23; 1.23] | 0.06 [0.04; 0.08] | 0.01 [0.01; 0.02] | 0.02 [0.01; 0.04] | 0.01 [0.01; 0.02] | 0.01 [0.00; 0.02] | 0.01 [0.00; 0.02] | 0.01 [0.00; 0.02] | 0.00 [0.00; 0.01] |
| 12 | Büntetőtagos | 0.02 [0.02; 0.02] | 0.02 [0.02; 0.02] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| 15 | CP, sorozatos gyűrűkeverő | 0.52 [0.44; 0.63] | 0.71 [0.57; 0.88] | 0.02 [0.01; 0.02] | 0.00 [0.00; 0.01] | 0.00 [0.00; 0.01] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| 15 | CP, pontos (vonal) keverő | 0.52 [0.44; 0.63] | 0.52 [0.44; 0.63] | 0.01 [0.01; 0.02] | 0.00 [0.00; 0.01] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| 15 | Büntetőtagos | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| 18 | CP, sorozatos gyűrűkeverő | 0.22 [0.17; 0.29] | 0.24 [0.19; 0.32] | 0.00 [0.00; 0.01] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| 18 | CP, pontos (vonal) keverő | 0.22 [0.17; 0.29] | 0.22 [0.17; 0.29] | 0.00 [0.00; 0.01] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| 18 | Büntetőtagos | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |

„Csak kezdőállapot”: CP-nél a W-állapotok = egyenletes eloszlás az érvényes kiosztásokon; büntetőtagosnál egyenletes mind a 2^n bitsoron. „γ = 0”: csak keverő, a β példányonként a várható költség szerinti legjobb 400 érték közül (a pontos keverőnél és a büntetőtagosnál a kezdőállapot a keverő sajátállapota, ezért ez azonos a kezdőállapottal). „Fordított előjel”: ugyanaz a rámpa β → −β-val, azaz a régi konvenció.

## 5. B. kísérlet – PÉLDÁNYONKÉNT TANÍTOTT INTERP, javított előjellel

COBYLA (rhobeg 0,1; maxiter 100·2r indításonként), indítás: a rögzített rámpa (r mélységű), és r > 1-re az r−1 mélységű optimum INTERP-kiterjesztése; a jobb végső célfüggvényű marad. Célfüggvény: átlagenergia, illetve CVaR 0,25 (0,1 nincs). Tesztpéldányok száma méretenként: 12 qubit: 30, 15 qubit: 30, 18 qubit: 30.

P(optimum) [%], átlag [95% CI]:

| qubit | keverő | célfüggvény | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 |
|---|---|---|---|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | energy | 8.6 [7.9; 9.3] | 13.2 [12.1; 14.4] | 17.7 [16.1; 19.3] | 21.8 [19.2; 24.8] | 25.5 [21.9; 29.5] | 29.6 [25.2; 34.4] |
| 12 | CP, sorozatos gyűrűkeverő | cvar0.25 | 9.3 [8.6; 10.0] | 15.0 [13.7; 16.4] | 19.4 [17.8; 21.0] | 21.9 [20.3; 23.4] | 24.3 [22.9; 25.5] | 26.3 [24.9; 27.7] |
| 12 | CP, sorozatos gyűrűkeverő | *(rögzített rámpa, ugyanezeken)* | 8.0 [7.5; 8.5] | 10.6 [9.9; 11.3] | 14.5 [13.5; 15.6] | 17.4 [15.9; 18.9] | 19.7 [17.8; 21.5] | 22.0 [19.8; 24.3] |
| 12 | CP, pontos (vonal) keverő | energy | 8.2 [7.5; 9.0] | 13.0 [11.8; 14.3] | 18.0 [16.3; 19.7] | 22.6 [20.0; 25.4] | 27.2 [23.7; 31.0] | 31.5 [27.2; 36.3] |
| 12 | CP, pontos (vonal) keverő | cvar0.25 | 8.8 [8.1; 9.6] | 15.1 [13.7; 16.5] | 19.8 [18.1; 21.4] | 22.5 [21.0; 23.9] | 24.5 [23.3; 25.7] | 26.5 [25.2; 27.9] |
| 12 | CP, pontos (vonal) keverő | *(rögzített rámpa, ugyanezeken)* | 7.5 [6.9; 8.1] | 9.3 [8.7; 10.0] | 14.2 [13.1; 15.2] | 17.2 [15.8; 18.6] | 20.1 [18.4; 21.9] | 22.9 [20.8; 25.1] |
| 15 | CP, sorozatos gyűrűkeverő | energy | 3.7 [3.1; 4.5] | 6.5 [5.3; 7.9] | 9.2 [7.6; 10.9] | 12.7 [10.6; 14.9] | 16.4 [13.8; 19.2] | 20.2 [17.0; 23.5] |
| 15 | CP, sorozatos gyűrűkeverő | cvar0.25 | 4.1 [3.4; 5.0] | 7.5 [6.1; 9.0] | 12.1 [10.2; 14.1] | 16.9 [14.6; 19.2] | 20.1 [17.7; 22.3] | 21.8 [19.6; 23.7] |
| 15 | CP, sorozatos gyűrűkeverő | *(rögzített rámpa, ugyanezeken)* | 3.6 [3.0; 4.2] | 4.9 [4.0; 5.8] | 7.3 [6.1; 8.6] | 9.6 [8.1; 11.3] | 11.9 [10.1; 13.9] | 14.5 [12.4; 16.7] |
| 15 | CP, pontos (vonal) keverő | energy | 3.6 [3.1; 4.3] | 6.6 [5.5; 7.9] | 9.3 [7.8; 11.0] | 12.6 [10.5; 14.8] | 16.2 [13.5; 19.0] | 19.9 [16.7; 23.2] |
| 15 | CP, pontos (vonal) keverő | cvar0.25 | 4.1 [3.4; 4.8] | 7.8 [6.5; 9.2] | 12.2 [10.3; 14.2] | 16.5 [14.3; 18.8] | 19.6 [17.3; 21.9] | 21.2 [19.2; 23.0] |
| 15 | CP, pontos (vonal) keverő | *(rögzített rámpa, ugyanezeken)* | 3.4 [2.9; 4.0] | 4.5 [3.8; 5.2] | 7.3 [6.2; 8.5] | 9.3 [7.9; 10.9] | 11.7 [10.0; 13.6] | 14.3 [12.2; 16.5] |
| 18 | CP, sorozatos gyűrűkeverő | energy | 1.4 [1.2; 1.7] | 3.0 [2.6; 3.5] | 5.3 [4.6; 6.0] | 8.3 [7.2; 9.5] | 12.2 [10.5; 14.1] | 16.1 [13.7; 18.7] |
| 18 | CP, sorozatos gyűrűkeverő | cvar0.25 | 1.6 [1.3; 2.0] | 4.2 [3.6; 4.8] | 8.3 [7.2; 9.5] | 13.1 [11.3; 15.0] | 16.7 [14.7; 18.9] | 18.9 [16.8; 21.0] |
| 18 | CP, sorozatos gyűrűkeverő | *(rögzített rámpa, ugyanezeken)* | 1.4 [1.2; 1.7] | 2.1 [1.8; 2.6] | 3.7 [3.2; 4.3] | 5.6 [4.8; 6.4] | 7.7 [6.6; 8.8] | 10.2 [8.8; 11.8] |
| 18 | CP, pontos (vonal) keverő | energy | 1.4 [1.2; 1.7] | 3.3 [2.8; 3.8] | 5.6 [4.8; 6.5] | 8.3 [7.2; 9.6] | 11.7 [10.0; 13.5] | 15.4 [13.1; 17.7] |
| 18 | CP, pontos (vonal) keverő | cvar0.25 | 1.7 [1.4; 2.0] | 4.6 [3.9; 5.3] | 8.7 [7.4; 10.0] | 13.2 [11.4; 15.1] | 16.9 [14.8; 19.0] | 19.3 [17.2; 21.3] |
| 18 | CP, pontos (vonal) keverő | *(rögzített rámpa, ugyanezeken)* | 1.5 [1.2; 1.8] | 2.1 [1.8; 2.5] | 4.0 [3.4; 4.6] | 5.5 [4.7; 6.4] | 7.6 [6.5; 8.8] | 10.0 [8.6; 11.6] |

Átlagos relatív többletköltség [%]:

| qubit | keverő | célfüggvény | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 |
|---|---|---|---|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | energy | 82 [72; 93] | 58 [50; 68] | 44 [38; 52] | 36 [30; 42] | 29 [25; 34] | 24 [21; 28] |
| 12 | CP, sorozatos gyűrűkeverő | cvar0.25 | 89 [78; 101] | 70 [61; 80] | 56 [47; 67] | 48 [41; 56] | 43 [38; 50] | 40 [34; 48] |
| 12 | CP, pontos (vonal) keverő | energy | 84 [74; 96] | 60 [51; 69] | 44 [37; 52] | 34 [29; 41] | 27 [23; 32] | 22 [19; 25] |
| 12 | CP, pontos (vonal) keverő | cvar0.25 | 91 [80; 103] | 73 [64; 84] | 57 [47; 68] | 48 [41; 56] | 40 [34; 47] | 35 [29; 43] |
| 15 | CP, sorozatos gyűrűkeverő | energy | 51 [47; 56] | 35 [32; 39] | 28 [25; 31] | 23 [20; 26] | 19 [17; 22] | 17 [15; 19] |
| 15 | CP, sorozatos gyűrűkeverő | cvar0.25 | 55 [51; 60] | 42 [38; 46] | 38 [34; 42] | 34 [30; 38] | 30 [27; 34] | 26 [23; 30] |
| 15 | CP, pontos (vonal) keverő | energy | 53 [49; 58] | 36 [33; 40] | 28 [25; 31] | 23 [20; 25] | 19 [17; 21] | 16 [14; 18] |
| 15 | CP, pontos (vonal) keverő | cvar0.25 | 57 [53; 62] | 44 [40; 49] | 38 [33; 42] | 34 [30; 38] | 29 [26; 33] | 25 [23; 28] |
| 18 | CP, sorozatos gyűrűkeverő | energy | 43 [40; 47] | 31 [29; 34] | 24 [22; 26] | 19 [18; 20] | 16 [15; 17] | 13 [12; 14] |
| 18 | CP, sorozatos gyűrűkeverő | cvar0.25 | 47 [43; 50] | 39 [36; 43] | 34 [31; 36] | 30 [28; 32] | 24 [23; 26] | 22 [20; 24] |
| 18 | CP, pontos (vonal) keverő | energy | 44 [41; 48] | 31 [29; 34] | 24 [22; 25] | 19 [18; 20] | 15 [14; 17] | 13 [12; 14] |
| 18 | CP, pontos (vonal) keverő | cvar0.25 | 48 [44; 52] | 40 [37; 43] | 33 [31; 36] | 29 [27; 31] | 25 [23; 26] | 22 [21; 24] |

Optimalizáló-diagnosztika (az összes sor aránya, %):

| qubit | célfüggvény | maxiter elérve | CVaR telített (célfüggvény = optimum) | a legjobb indítás a rámpa volt (r>1) | van negatív β a tanított paraméterekben |
|---|---|---|---|---|---|
| 12 | energy | 77.5 | 0.0 | 34.7 | 0.0 |
| 12 | cvar0.25 | 50.6 | 35.8 | 58.0 | 0.3 |
| 15 | energy | 79.4 | 0.0 | 42.3 | 0.0 |
| 15 | cvar0.25 | 64.7 | 18.9 | 31.3 | 0.0 |
| 18 | energy | 83.9 | 0.0 | 40.0 | 0.0 |
| 18 | cvar0.25 | 87.2 | 8.9 | 22.7 | 0.0 |

**Korlátok:** a tanított értékek melegindításból (a rögzített rámpa, illetve az előző mélység INTERP-kiterjesztése) kapott HELYI optimumok; véletlen újraindítás nem volt, így a globális optimumról nem mondanak semmit. A maxiter-t elért futások folytatása konvergenciáig alig változtat (a bíráló ellenőrzése, 9. szakasz), tehát a helyi optimumot a tárolt értékek jól közelítik.

Rögzített rámpa r = 12 a tanított (energia, sorozatos keverő) r = 6-hoz képest: 12 qubit: 33.9 vs 29.6 % (a rámpa jobb a példányok 93%-án); 15 qubit: 26.7 vs 20.2 % (a rámpa jobb a példányok 100%-án); 18 qubit: 22.9 vs 16.1 % (a rámpa jobb a példányok 97%-án). Ez **csak ideális (zajmentes) összehasonlítás, kétszeres rétegszám, azaz kb. kétszeres CZ-szám mellett**; hardveres jelentősége nincs (a 7. szakasz szerint már r = 3–4-nél is a zaj dönt), és nem állítja, hogy a tanítás fölösleges volna azonos mélységen.

## 6. Páros összehasonlítások (tesztpéldányok, P(optimum))

Wilcoxon-féle előjeles rangpróba (kétoldali), és azon példányok aránya, ahol A > B. A p-értékek korrigálatlanok; az utolsó oszlop a Bonferroni-korrekció az ebben a táblázatban közölt ÖSSZES próbára (116 próba, küszöb p < 0,05 / 116 = 4.31e-04).

| qubit | összehasonlítás (A vs B) | n | A átlag [%] | B átlag [%] | A > B aránya | Wilcoxon p | Bonferroni után szignifikáns |
|---|---|---|---|---|---|---|---|
| 12 | A r=4: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 17.19 | 17.36 | 47% | 0.4161 | nem |
| 12 | A r=4: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 17.36 | 2.09 | 100% | < 1e-4 | igen |
| 12 | A r=4: CP sorozatos rámpa vs legjobb közös marginális | 30 | 17.36 | 6.25 | 100% | < 1e-4 | igen |
| 12 | A r=4: CP sorozatos rámpa vs egyenletes érvényes | 30 | 17.36 | 1.23 | 100% | < 1e-4 | igen |
| 12 | C r=4: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 17.36 | 0.01 | 100% | < 1e-4 | igen |
| 12 | A r=8: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 27.73 | 26.32 | 77% | < 1e-4 | igen |
| 12 | A r=8: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 26.32 | 6.11 | 100% | < 1e-4 | igen |
| 12 | A r=8: CP sorozatos rámpa vs legjobb közös marginális | 30 | 26.32 | 6.25 | 100% | < 1e-4 | igen |
| 12 | A r=8: CP sorozatos rámpa vs egyenletes érvényes | 30 | 26.32 | 1.23 | 100% | < 1e-4 | igen |
| 12 | C r=8: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 26.32 | 0.01 | 100% | < 1e-4 | igen |
| 12 | A r=12: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 35.24 | 33.92 | 80% | < 1e-4 | igen |
| 12 | A r=12: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 33.92 | 10.53 | 100% | < 1e-4 | igen |
| 12 | A r=12: CP sorozatos rámpa vs legjobb közös marginális | 30 | 33.92 | 6.25 | 100% | < 1e-4 | igen |
| 12 | A r=12: CP sorozatos rámpa vs egyenletes érvényes | 30 | 33.92 | 1.23 | 100% | < 1e-4 | igen |
| 12 | C r=12: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 33.92 | 0.01 | 100% | < 1e-4 | igen |
| 12 | B vs A r=2: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 13.22 | 10.59 | 97% | < 1e-4 | igen |
| 12 | B r=2: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 15.00 | 13.22 | 97% | < 1e-4 | igen |
| 12 | B vs A r=2: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 13.02 | 9.33 | 100% | < 1e-4 | igen |
| 12 | B r=2: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 15.09 | 13.02 | 100% | < 1e-4 | igen |
| 12 | B r=2: INTERP (energia): CP pontos vs CP sorozatos | 30 | 13.02 | 13.22 | 37% | 0.1004 | nem |
| 12 | B vs A r=4: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 21.84 | 17.36 | 100% | < 1e-4 | igen |
| 12 | B r=4: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 21.91 | 21.84 | 70% | 0.2621 | nem |
| 12 | B vs A r=4: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 22.63 | 17.19 | 100% | < 1e-4 | igen |
| 12 | B r=4: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 22.50 | 22.63 | 63% | 0.3085 | nem |
| 12 | B r=4: INTERP (energia): CP pontos vs CP sorozatos | 30 | 22.63 | 21.84 | 63% | 0.0197 | nem |
| 12 | B vs A r=6: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 29.57 | 22.03 | 97% | < 1e-4 | igen |
| 12 | B r=6: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 26.28 | 29.57 | 40% | 0.1048 | nem |
| 12 | B vs A r=6: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 31.49 | 22.88 | 100% | < 1e-4 | igen |
| 12 | B r=6: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 26.50 | 31.49 | 33% | 0.0054 | nem |
| 12 | B r=6: INTERP (energia): CP pontos vs CP sorozatos | 30 | 31.49 | 29.57 | 83% | < 1e-4 | igen |
| 15 | A r=4: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 9.35 | 9.59 | 37% | 0.0523 | nem |
| 15 | A r=4: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 9.59 | 0.70 | 100% | < 1e-4 | igen |
| 15 | A r=4: CP sorozatos rámpa vs legjobb közös marginális | 30 | 9.59 | 2.11 | 100% | < 1e-4 | igen |
| 15 | A r=4: CP sorozatos rámpa vs egyenletes érvényes | 30 | 9.59 | 0.52 | 100% | < 1e-4 | igen |
| 15 | C r=4: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 9.59 | 0.00 | 100% | < 1e-4 | igen |
| 15 | A r=4: CP, sorozatos gyűrűkeverő: saját méreten vs 12 qubiten választott rámpa | 30 | 10.07 | 9.59 | 100% | < 1e-4 | igen |
| 15 | A r=4: CP, pontos (vonal) keverő: saját méreten vs 12 qubiten választott rámpa | 30 | 10.20 | 9.35 | 100% | < 1e-4 | igen |
| 15 | A r=4: Büntetőtagos: saját méreten vs 12 qubiten választott rámpa | 30 | 0.71 | 0.70 | 97% | < 1e-4 | igen |
| 15 | A r=8: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 19.07 | 19.34 | 33% | 0.2286 | nem |
| 15 | A r=8: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 19.34 | 2.50 | 100% | < 1e-4 | igen |
| 15 | A r=8: CP sorozatos rámpa vs legjobb közös marginális | 30 | 19.34 | 2.11 | 100% | < 1e-4 | igen |
| 15 | A r=8: CP sorozatos rámpa vs egyenletes érvényes | 30 | 19.34 | 0.52 | 100% | < 1e-4 | igen |
| 15 | C r=8: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 19.34 | 0.00 | 100% | < 1e-4 | igen |
| 15 | A r=8: CP, sorozatos gyűrűkeverő: saját méreten vs 12 qubiten választott rámpa | 30 | 20.06 | 19.34 | 97% | < 1e-4 | igen |
| 15 | A r=8: CP, pontos (vonal) keverő: saját méreten vs 12 qubiten választott rámpa | 30 | 20.31 | 19.07 | 100% | < 1e-4 | igen |
| 15 | A r=8: Büntetőtagos: saját méreten vs 12 qubiten választott rámpa | 30 | 2.50 | 2.50 | 0% | 1.0000 | nem |
| 15 | A r=12: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 26.66 | 26.69 | 37% | 0.3707 | nem |
| 15 | A r=12: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 26.69 | 4.54 | 100% | < 1e-4 | igen |
| 15 | A r=12: CP sorozatos rámpa vs legjobb közös marginális | 30 | 26.69 | 2.11 | 100% | < 1e-4 | igen |
| 15 | A r=12: CP sorozatos rámpa vs egyenletes érvényes | 30 | 26.69 | 0.52 | 100% | < 1e-4 | igen |
| 15 | C r=12: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 26.69 | 0.00 | 100% | < 1e-4 | igen |
| 15 | A r=12: CP, sorozatos gyűrűkeverő: saját méreten vs 12 qubiten választott rámpa | 30 | 28.19 | 26.69 | 97% | < 1e-4 | igen |
| 15 | A r=12: CP, pontos (vonal) keverő: saját méreten vs 12 qubiten választott rámpa | 30 | 28.58 | 26.66 | 97% | < 1e-4 | igen |
| 15 | A r=12: Büntetőtagos: saját méreten vs 12 qubiten választott rámpa | 30 | 4.61 | 4.54 | 87% | < 1e-4 | igen |
| 15 | B vs A r=2: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 6.54 | 4.86 | 100% | < 1e-4 | igen |
| 15 | B r=2: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 7.50 | 6.54 | 97% | < 1e-4 | igen |
| 15 | B vs A r=2: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 6.64 | 4.46 | 100% | < 1e-4 | igen |
| 15 | B r=2: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 7.78 | 6.64 | 97% | < 1e-4 | igen |
| 15 | B r=2: INTERP (energia): CP pontos vs CP sorozatos | 30 | 6.64 | 6.54 | 70% | 0.1460 | nem |
| 15 | B vs A r=4: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 12.67 | 9.59 | 97% | < 1e-4 | igen |
| 15 | B r=4: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 16.87 | 12.67 | 100% | < 1e-4 | igen |
| 15 | B vs A r=4: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 12.56 | 9.35 | 100% | < 1e-4 | igen |
| 15 | B r=4: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 16.54 | 12.56 | 97% | < 1e-4 | igen |
| 15 | B r=4: INTERP (energia): CP pontos vs CP sorozatos | 30 | 12.56 | 12.67 | 47% | 0.5978 | nem |
| 15 | B vs A r=6: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 20.20 | 14.49 | 97% | < 1e-4 | igen |
| 15 | B r=6: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 21.76 | 20.20 | 73% | 0.0310 | nem |
| 15 | B vs A r=6: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 19.87 | 14.27 | 97% | < 1e-4 | igen |
| 15 | B r=6: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 21.20 | 19.87 | 73% | 0.0577 | nem |
| 15 | B r=6: INTERP (energia): CP pontos vs CP sorozatos | 30 | 19.87 | 20.20 | 40% | 0.1642 | nem |
| 18 | A r=4: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 5.55 | 5.55 | 43% | 0.6408 | nem |
| 18 | A r=4: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 5.55 | 0.23 | 100% | < 1e-4 | igen |
| 18 | A r=4: CP sorozatos rámpa vs legjobb közös marginális | 30 | 5.55 | 0.41 | 100% | < 1e-4 | igen |
| 18 | A r=4: CP sorozatos rámpa vs egyenletes érvényes | 30 | 5.55 | 0.22 | 100% | < 1e-4 | igen |
| 18 | C r=4: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 5.55 | 0.00 | 100% | < 1e-4 | igen |
| 18 | A r=4: CP, sorozatos gyűrűkeverő: saját méreten vs 12 qubiten választott rámpa | 30 | 5.82 | 5.55 | 100% | < 1e-4 | igen |
| 18 | A r=4: CP, pontos (vonal) keverő: saját méreten vs 12 qubiten választott rámpa | 30 | 6.02 | 5.55 | 100% | < 1e-4 | igen |
| 18 | A r=4: Büntetőtagos: saját méreten vs 12 qubiten választott rámpa | 30 | 0.23 | 0.23 | 67% | 0.0234 | nem |
| 18 | A r=8: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 14.84 | 15.34 | 37% | 0.0879 | nem |
| 18 | A r=8: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 15.34 | 1.00 | 100% | < 1e-4 | igen |
| 18 | A r=8: CP sorozatos rámpa vs legjobb közös marginális | 30 | 15.34 | 0.41 | 100% | < 1e-4 | igen |
| 18 | A r=8: CP sorozatos rámpa vs egyenletes érvényes | 30 | 15.34 | 0.22 | 100% | < 1e-4 | igen |
| 18 | C r=8: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 15.34 | 0.00 | 100% | < 1e-4 | igen |
| 18 | A r=8: CP, sorozatos gyűrűkeverő: saját méreten vs 12 qubiten választott rámpa | 30 | 16.09 | 15.34 | 93% | < 1e-4 | igen |
| 18 | A r=8: CP, pontos (vonal) keverő: saját méreten vs 12 qubiten választott rámpa | 30 | 15.89 | 14.84 | 100% | < 1e-4 | igen |
| 18 | A r=8: Büntetőtagos: saját méreten vs 12 qubiten választott rámpa | 30 | 0.98 | 1.00 | 0% | < 1e-4 | igen |
| 18 | A r=12: CP pontos vs CP sorozatos (rögzített rámpa) | 30 | 22.30 | 22.90 | 33% | 0.0221 | nem |
| 18 | A r=12: CP sorozatos vs büntetőtagos (rögzített rámpa) | 30 | 22.90 | 1.89 | 100% | < 1e-4 | igen |
| 18 | A r=12: CP sorozatos rámpa vs legjobb közös marginális | 30 | 22.90 | 0.41 | 100% | < 1e-4 | igen |
| 18 | A r=12: CP sorozatos rámpa vs egyenletes érvényes | 30 | 22.90 | 0.22 | 100% | < 1e-4 | igen |
| 18 | C r=12: CP sorozatos rámpa vs fordított előjelű rámpa | 30 | 22.90 | 0.00 | 100% | < 1e-4 | igen |
| 18 | A r=12: CP, sorozatos gyűrűkeverő: saját méreten vs 12 qubiten választott rámpa | 30 | 24.18 | 22.90 | 100% | < 1e-4 | igen |
| 18 | A r=12: CP, pontos (vonal) keverő: saját méreten vs 12 qubiten választott rámpa | 30 | 24.26 | 22.30 | 100% | < 1e-4 | igen |
| 18 | B vs A r=2: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 3.02 | 2.13 | 100% | < 1e-4 | igen |
| 18 | B r=2: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 4.19 | 3.02 | 100% | < 1e-4 | igen |
| 18 | B vs A r=2: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 3.30 | 2.14 | 100% | < 1e-4 | igen |
| 18 | B r=2: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 4.58 | 3.30 | 100% | < 1e-4 | igen |
| 18 | B r=2: INTERP (energia): CP pontos vs CP sorozatos | 30 | 3.30 | 3.02 | 77% | 0.0008 | nem |
| 18 | B vs A r=4: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 8.35 | 5.55 | 100% | < 1e-4 | igen |
| 18 | B r=4: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 13.08 | 8.35 | 100% | < 1e-4 | igen |
| 18 | B vs A r=4: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 8.34 | 5.55 | 100% | < 1e-4 | igen |
| 18 | B r=4: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 13.18 | 8.34 | 100% | < 1e-4 | igen |
| 18 | B r=4: INTERP (energia): CP pontos vs CP sorozatos | 30 | 8.34 | 8.35 | 40% | 0.4161 | nem |
| 18 | B vs A r=6: CP, sorozatos gyűrűkeverő: INTERP (energia) vs rögzített rámpa | 30 | 16.10 | 10.21 | 100% | < 1e-4 | igen |
| 18 | B r=6: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia | 30 | 18.91 | 16.10 | 83% | 0.0002 | igen |
| 18 | B vs A r=6: CP, pontos (vonal) keverő: INTERP (energia) vs rögzített rámpa | 30 | 15.35 | 10.01 | 100% | < 1e-4 | igen |
| 18 | B r=6: CP, pontos (vonal) keverő: CVaR 0,25 vs energia | 30 | 19.32 | 15.35 | 90% | < 1e-4 | igen |
| 18 | B r=6: INTERP (energia): CP pontos vs CP sorozatos | 30 | 15.35 | 16.10 | 30% | 0.0120 | nem |
| 12 | A r=4: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 17.36 | 35.80 | 0% | < 1e-4 | igen |
| 12 | A r=8: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 26.32 | 35.80 | 20% | < 1e-4 | igen |
| 12 | A r=12: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 33.92 | 35.80 | 50% | 0.8078 | nem |
| 15 | A r=4: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 9.59 | 33.68 | 0% | < 1e-4 | igen |
| 15 | A r=8: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 19.34 | 33.68 | 3% | < 1e-4 | igen |
| 15 | A r=12: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 26.69 | 33.68 | 30% | 0.0022 | nem |
| 18 | A r=4: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 5.55 | 32.92 | 0% | < 1e-4 | igen |
| 18 | A r=8: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 15.34 | 32.92 | 0% | < 1e-4 | igen |
| 18 | A r=12: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás) | 30 | 22.90 | 32.92 | 10% | < 1e-4 | igen |

**Többszörös összehasonlítás.** A 116 próbából korrigálatlanul 99, Bonferroni-korrekcióval 91 szignifikáns 5%-os szinten. (A klasszikus helyi keresés 9 próbája nélkül: 107 próbából 91, illetve 84.) A 7. szakasz zajos szimulációs próbái (n = 10) nincsenek ebben a családban: ott a legkisebb elérhető kétoldali p 2/2^10 ≈ 0,002, ami semmilyen ilyen korrekciót nem élhet túl, ezért ott a példányonkénti arányt közöljük.

Korrigálatlanul szignifikáns, de a korrekciót NEM éli túl, ezért **nem tekintjük megalapozottnak**:

- 12 qubit, B r=4: INTERP (energia): CP pontos vs CP sorozatos: különbség +0.79 százalékpont, p = 0.0197
- 12 qubit, B r=6: CP, pontos (vonal) keverő: CVaR 0,25 vs energia: különbség -5.00 százalékpont, p = 0.0054
- 15 qubit, B r=6: CP, sorozatos gyűrűkeverő: CVaR 0,25 vs energia: különbség +1.55 százalékpont, p = 0.0310
- 18 qubit, A r=4: Büntetőtagos: saját méreten vs 12 qubiten választott rámpa: különbség +0.00 százalékpont, p = 0.0234
- 18 qubit, A r=12: CP pontos vs CP sorozatos (rögzített rámpa): különbség -0.60 százalékpont, p = 0.0221
- 18 qubit, B r=2: INTERP (energia): CP pontos vs CP sorozatos: különbség +0.28 százalékpont, p = 0.0008
- 18 qubit, B r=6: INTERP (energia): CP pontos vs CP sorozatos: különbség -0.75 százalékpont, p = 0.0120
- 15 qubit, A r=12: CP sorozatos rámpa vs véletlen indítás + 1-opt helyi keresés (egy újraindítás): különbség -6.99 százalékpont, p = 0.0022

**Pontos ↔ sorozatos keverő:** a 18 próbából 3 éli túl a korrekciót (12 qubit, A r=8: +1.41 pont; 12 qubit, A r=12: +1.31 pont; 12 qubit, B r=6: +1.92 pont). A különbség a többi méreten nem jelenik meg, a nem szignifikáns eltérések előjele pedig méretenként változik, tehát következetes különbség nincs: **ideális szimulációban a két keverőt megkülönböztethetetlennek tekintjük.**

**CVaR 0,25 ↔ energia:** a 18 próbából 12 éli túl a korrekciót, mind a CVaR javára (r = 2, r = 4, r = 6). Az a megfigyelés, hogy a legkisebb méreten, nagyobb mélységben a CVaR rosszabb az energiánál, a korrekció után nem megalapozott.

**Klasszikus helyi keresés ↔ CP rámpa (B = a véletlen indítású 1-opt helyi keresés egy újraindításának egzakt P(opt)-ja):** a helyi keresés jobb a rámpánál a példányok 12 qubit, r=4: 100%-án; 12 qubit, r=8: 80%-án; 12 qubit, r=12: 50%-án; 15 qubit, r=4: 100%-án; 15 qubit, r=8: 97%-án; 15 qubit, r=12: 70%-án; 18 qubit, r=4: 100%-án; 18 qubit, r=8: 100%-án; 18 qubit, r=12: 90%-án. A legnagyobb mélységű ideális rámpa tehát legjobb esetben is csak egyenrangú egyetlen helyi keresési újraindítással (a legkisebb méreten), nagyobb méreten pedig elmarad tőle.

## 7. Hardver-előkészítés (12 qubit, FakeKingston; minden HELYI szimuláció)

**Rögzített régió:** a 16 használható 12 qubites gyűrű (nehéz-hatszög cella) közül a legjobb kalibrációjú: fizikai qubitek `[51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58]` (pontszám -2.673; max. CZ-hiba 0.0019, max. kiolvasási hiba 0.0533, min. T1 196 µs, min. T2 59 µs). Pontszám: log-fidelity estimate of a nominal circuit: 300 CZ spread over the ring edges, 30 us idle (T1/T2), one readout per qubit. **Rögzített elrendezés** (i. logikai qubit → fizikai qubit): `[52, 53, 55, 71, 72, 74, 58, 73, 75, 51, 54, 59]`; minden áramkör ezt az `initial_layout`-ot kapja, és az útválasztás csak a gyűrű élein mehet (12 qubites cél-Target), tehát minden változat ugyanazt a 12 fizikai qubitet használja. Az elrendezést a három áramkörcsalád (r=2) SABRE-jelöltjei közül választottuk úgy, hogy a rögzített/szabad CZ-arányok összege a legkisebb legyen (rögzített [270, 276, 236] vs szabad [269, 269, 217] CZ a gyűrűn).

### H2'. CZ-költség (10 fordítómag; minimum / medián / maximum, átlag a költségelt tesztpéldányokon)

| módszer | r=1 | r=2 | r=3 | r=4 | r=6 | r=8 |
|---|---|---|---|---|---|---|
| CP, sorozatos gyűrűkeverő | 147 / 151 / 152 | 269 / 270 / 274 | 393 / 408 / 422 | 522 / 540 / 556 | 807 / 822 / 845 | 1089 / 1112 / 1129 |
| CP, pontos (vonal) keverő | 141 / 141 / 144 | 275 / 277 / 287 | 403 / 413 / 433 | 540 / 566 / 578 | 828 / 845 / 862 | 1113 / 1125 / 1145 |
| Büntetőtagos | 129 / 131 / 133 | 234 / 240 / 248 | 338 / 354 / 371 | 444 / 468 / 491 | 682 / 700 / 730 | 920 / 940 / 1019 |

Sikerességi becslés (a kapu- és kiolvasási hibák (1−hiba) szorzata a legjobb magra) és ALAP-időtartam [µs]:

| módszer | r=1 | r=2 | r=3 | r=4 | r=6 | r=8 |
|---|---|---|---|---|---|---|
| CP, sorozatos gyűrűkeverő | 0.585; 8.2 | 0.463; 11.8 | 0.366; 16.0 | 0.282; 21.0 | 0.162; 29.4 | 0.091; 40.8 |
| CP, pontos (vonal) keverő | 0.589; 8.1 | 0.448; 13.7 | 0.352; 19.3 | 0.266; 22.5 | 0.153; 34.3 | 0.087; 44.2 |
| Büntetőtagos | 0.605; 10.2 | 0.493; 12.9 | 0.400; 16.1 | 0.329; 19.1 | 0.206; 27.5 | 0.131; 34.0 |

Összevetés: szabad elrendezés és útválasztás a teljes 156 qubites gépen (nem rögzített; 1 példány, 10 mag, min / medián / max CZ):

| módszer | r=1 | r=2 | r=3 | r=4 | r=6 | r=8 |
|---|---|---|---|---|---|---|
| CP, sorozatos gyűrűkeverő | 118 / 125 / 136 | 228 / 251 / 273 | 342 / 366 / 402 | 486 / 506 / 539 | 734 / 778 / 829 | 1022 / 1070 / 1094 |
| CP, pontos (vonal) keverő | 111 / 117 / 135 | 204 / 220 / 240 | 312 / 329 / 361 | 435 / 449 / 478 | 641 / 687 / 718 | 868 / 926 / 968 |
| Büntetőtagos | 87 / 95 / 100 | 217 / 232 / 237 | 333 / 356 / 376 | 452 / 482 / 493 | 726 / 738 / 759 | 987 / 990 / 993 |

Ez az összevetés EGYETLEN példányon (1 mag) alapul: az, hogy szabad útválasztással a pontos (vonal) keverő olcsóbb-e a sorozatosnál, ebből nem általánosítható (a rögzített gyűrűn a sorrend fordított).

Kontrolláramkörök (rögzített gyűrű): gamma0_cp_exact r=1: 70 CZ; gamma0_cp_seq r=1: 76 CZ; w_only r=0: 40 CZ; wrong_cp_exact r=1: 141 CZ; wrong_cp_exact r=2: 275 CZ; wrong_cp_seq r=1: 147 CZ; wrong_cp_seq r=2: 269 CZ; wrong_pen r=1: 129 CZ; wrong_pen r=2: 234 CZ.

**Mélységválasztás a zajos szimulációhoz / hardverhez** (ideális adatból és a kalibrációs költségből, a zajos szimuláció eredménye nélkül): becslés = F·P_ideális + (1−F)·P_háttér, ahol F a sikerességi becslés. **Figyelem: a P_ideális és a P_háttér itt a 12 qubites TESZT-példányok átlaga, tehát ez a választás nem „csak kiválasztó” adatból született.**

| módszer | r=1 | r=2 | r=3 | r=4 | r=6 | r=8 |
|---|---|---|---|---|---|---|
| CP, sorozatos gyűrűkeverő (becsült zajos P(opt) [%]) | 5.18 | 5.57 | 6.09 | 5.78 | 4.61 | 3.53 |
| CP, pontos (vonal) keverő (becsült zajos P(opt) [%]) | 4.91 | 4.86 | 5.79 | 5.47 | 4.55 | 3.53 |
| Büntetőtagos (becsült zajos P(opt) [%]) | 0.25 | 0.42 | 0.48 | 0.71 | 0.93 | 0.82 |

Választás: **CP, sorozatos gyűrűkeverő**, r = [3, 4]; büntetőtagos r = [6].

Ugyanez a szabály csak KIVÁLASZTÓ adatból (P_ideális = a rámpaválasztáskor tárolt kiválasztó-átlag, `ramp_selection.json: sel_p_opt`; F és a háttér változatlan):

| módszer | r=1 | r=2 | r=3 | r=4 | r=6 | r=8 |
|---|---|---|---|---|---|---|
| CP, sorozatos gyűrűkeverő (becsült zajos P(opt) [%]) | 4.74 | 5.13 | 5.41 | 5.06 | 4.12 | 3.27 |
| CP, pontos (vonal) keverő (becsült zajos P(opt) [%]) | 4.27 | 4.35 | 5.06 | 4.84 | 4.16 | 3.35 |
| Büntetőtagos (becsült zajos P(opt) [%]) | 0.25 | 0.41 | 0.46 | 0.63 | 0.81 | 0.73 |

Így a választás: CP, sorozatos gyűrűkeverő, r = [3, 2]; büntetőtagos r = [6]. Az elsődleges CP-mélység és a büntetőtagos mélység mindkét esetben ugyanaz; a második CP-mélység (r = 4, kiválasztó adatból r = 2 lett volna) a tesztadatból származik. A zajos szimulációt és a hardvercsomagot a fenti (tesztadatos) választással készítettük, és nem futtattuk újra: az elsődleges eredmény az r = 3, a másik CP-mélység eredményei ennek tudatában olvasandók.

### H3'. Ütemezett zajos szimuláció (AerSimulator.from_backend(FakeKingston), ALAP, DD be / ki)

10 tesztpéldány (a 12 qubites teszthalmaz első 10 magja, nem teljesítmény szerint válogatva), 4096 minta futásonként – ezek tehát MINTAVÉTELEZETT értékek –, példányonkénti tanítás nélküli rögzített rámpa, minden futásnak saját `seed_simulator`. Átlag [95% CI] a példányok fölött, %. Elöl a nyers (utószűrés nélküli) számok állnak: egy hardveres minta értéke a nyers P(opt); a P(opt | érvényes) csak az érvényes minták arányával együtt értelmezhető (1 / érvényes arány mintát kell venni egy érvényesért).

| konfiguráció | r | DD | CZ | érvényes arány | P(opt) nyers | P(opt \| érvényes) | rel. többlet (érvényes) | ideális P(opt) | ideális P(opt \| érv.) |
|---|---|---|---|---|---|---|---|---|---|
| cp_seq | 3 | be | 393 | 33.9 [33.5; 34.4] | 4.45 [4.00; 4.93] | 13.12 [11.81; 14.55] | 81 [59; 107] | 16.19 | 16.19 |
| cp_seq | 3 | ki | 393 | 35.6 [35.0; 36.1] | 4.50 [4.03; 4.96] | 12.64 [11.34; 13.96] | 81 [60; 105] | 16.19 | 16.19 |
| cp_seq | 4 | be | 522 | 25.5 [25.2; 25.9] | 3.63 [3.26; 4.03] | 14.20 [12.80; 15.71] | 80 [60; 104] | 19.88 | 19.88 |
| cp_seq | 4 | ki | 522 | 27.0 [26.6; 27.5] | 3.92 [3.52; 4.30] | 14.50 [12.97; 16.02] | 77 [57; 102] | 19.88 | 19.88 |
| pen | 6 | be | 682 | 24.4 [23.4; 25.3] | 1.04 [0.88; 1.21] | 4.24 [3.65; 4.91] | 152 [118; 187] | 4.63 | 6.32 |
| pen | 6 | ki | 682 | 25.9 [25.1; 26.6] | 1.07 [0.94; 1.20] | 4.12 [3.69; 4.59] | 149 [115; 182] | 4.63 | 6.32 |
| w_only | 0 | be | 40 | 72.1 [71.6; 72.5] | 0.88 [0.77; 1.00] | 1.22 [1.07; 1.39] | 232 [184; 279] | 1.23 | 1.23 |
| w_only | 0 | ki | 40 | 72.6 [72.2; 73.0] | 0.94 [0.89; 0.99] | 1.29 [1.22; 1.37] | 233 [184; 280] | 1.23 | 1.23 |
| gamma0_cp_seq | 1 | be | 76 | 66.4 [65.8; 67.0] | 1.20 [1.08; 1.33] | 1.81 [1.63; 1.99] | 206 [162; 249] | 1.72 | 1.72 |
| gamma0_cp_seq | 1 | ki | 76 | 67.0 [66.6; 67.5] | 1.09 [1.00; 1.19] | 1.63 [1.49; 1.79] | 206 [163; 249] | 1.72 | 1.72 |
| wrong_cp_seq | 3 | be | 393 | 33.7 [33.4; 34.0] | 0.02 [0.00; 0.06] | 0.07 [0.01; 0.17] | 391 [314; 465] | 0.04 | 0.04 |
| wrong_cp_seq | 3 | ki | 393 | 35.4 [35.0; 35.9] | 0.02 [0.00; 0.05] | 0.06 [0.00; 0.13] | 393 [315; 467] | 0.04 | 0.04 |

**Hogyan olvasandó (DD be, rögzített gyűrű).** A fő konfiguráció (cp_seq, r = 3) NYERS P(opt)-ja 4.45 %, az érvényes minták aránya 33.9 %. Az elutasítás nélküli egyenletes véletlen kiosztás – a legegyszerűbb klasszikus mintavétel – ugyanezeken a példányokon 6.25 %: a nyers zajos CP mind a 10 példányon ez ALATT marad (legnagyobb példányonkénti érték 5.59 %). Érvényes mintákra szűrve 13.12 % (10/10 példányon az alapszint fölött), de ehhez mintánként átlagosan 2.9 lövés kell. A büntetőtagos (r = 6) nyersen 1.04 %, utószűrve 4.24 %: utószűrve is az alapszint ALATT marad mind a 10 példányon.

**Sorrend példányonként.** CP > büntetőtagos: nyersen 10/10, utószűrve 10/10 példányon (Wilcoxon p = 0.002, illetve 0.002; n = 10 mellett ez a legkisebb elérhető érték, 2/2^10). CP > minden kontroll: nyersen 10/10, utószűrve 10/10. Büntetőtagos > minden kontroll: utószűrve 10/10, NYERSEN viszont csak 3/10 példányon – a nyers büntetőtagos P(opt) nem különböztethető meg a „csak W” és a „γ = 0” kontrolltól, a teljes CP > büntetőtagos > kontrollok sorrend tehát csak utószűrve áll fenn.

**A zajos szimuláció 10 példánya könnyebb a teljes teszthalmaznál:** az ideális cp_seq r = 3 P(opt) ezeken 16.19 %, mind a 30 tesztpéldányon 14.53 %. A zajos számokat ezért csak a táblázat utolsó két oszlopával (ugyanezen példányok ideális értékével) szabad összevetni, a 3. szakasz teljes teszthalmazos átlagaival nem.

**DD:** az Aer zajmodellje (FakeKingston) markovi termikus relaxáció + kapu- és kiolvasási hiba; nincs benne kvázistatikus elhangolódás vagy áthallás, amit a dinamikus lecsatolás visszafordíthatna. A DD ezért ebben a szimulációban konstrukciósan nem segíthet (csak az X-impulzusok kapuhibáját adja hozzá); hogy itt a DD nem javít, az várható volt, és a valódi gépről SEMMIT nem mond – azt csak a hardveres futás két jobja (DD be / ki) döntheti el.

**Elrendezés-érzékenység** (cp_seq, r=3, DD be): ugyanaz az ISA-áramkör két másik gyűrűre áthelyezve.

| gyűrű | fizikai qubitek | gyűrű-pontszám | érvényes arány | P(opt) nyers | P(opt \| érvényes) |
|---|---|---|---|---|---|
| pinned | `[51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58]` | -2.673 | 33.9 [33.5; 34.4] | 4.45 [4.00; 4.93] | 13.12 [11.81; 14.55] |
| alt_best_disjoint | `[11, 12, 13, 14, 15, 19, 35, 34, 33, 32, 31, 18]` | -2.780 | 22.5 [22.2; 22.8] | 2.57 [2.26; 2.90] | 11.45 [10.02; 12.99] |
| alt_median | `[3, 4, 5, 6, 7, 17, 27, 26, 25, 24, 23, 16]` | -3.758 | 21.7 [21.4; 21.9] | 2.19 [1.93; 2.45] | 10.07 [8.93; 11.25] |

Rögzített vs alt_best_disjoint: P(opt | érvényes) különbség +1.66 százalékpont, Wilcoxon p = 0.002, rögzített jobb a példányok 100%-án.

Rögzített vs alt_median: P(opt | érvényes) különbség +3.05 százalékpont, Wilcoxon p = 0.002, rögzített jobb a példányok 100%-án.

**A gyűrű-pontszám a rangsort jelezte előre, a különbség nagyságát nem:** a rögzített és a(z) alt_best_disjoint gyűrű pontszáma alig tér el (-2.67 vs -2.78; a pontszám log-hűség, a különbség kb. 10% hűségvesztést jósol), az érvényes minták aránya viszont 33.9 % vs 22.5 %. A kalibrációból számolt pontszám tehát régióválasztásra jó, a várható eredmény becslésére nem.

Páros összehasonlítások a zajos szimulációban (DD be, rögzített gyűrű; n = 10, a legkisebb elérhető kétoldali p = 0.0020; többszörös összehasonlításra nem korrigálva, lásd 6. szakasz):

| A vs B | mérőszám | n | A [%] | B [%] | A > B aránya | Wilcoxon p |
|---|---|---|---|---|---|---|
| cp_seq r=3 vs cp_seq r=4 | P(opt) nyers | 10 | 4.45 | 3.63 | 100% | 0.0020 |
| cp_seq r=3 vs pen r=6 | P(opt) nyers | 10 | 4.45 | 1.04 | 100% | 0.0020 |
| cp_seq r=3 vs w_only r=0 | P(opt) nyers | 10 | 4.45 | 0.88 | 100% | 0.0020 |
| cp_seq r=3 vs gamma0_cp_seq r=1 | P(opt) nyers | 10 | 4.45 | 1.20 | 100% | 0.0020 |
| cp_seq r=3 vs wrong_cp_seq r=3 | P(opt) nyers | 10 | 4.45 | 0.02 | 100% | 0.0020 |
| pen r=6 vs w_only r=0 | P(opt) nyers | 10 | 1.04 | 0.88 | 60% | 0.1602 |
| pen r=6 vs gamma0_cp_seq r=1 | P(opt) nyers | 10 | 1.04 | 1.20 | 30% | 0.2891 |
| pen r=6 vs wrong_cp_seq r=3 | P(opt) nyers | 10 | 1.04 | 0.02 | 100% | 0.0020 |
| cp_seq r=3: DD be vs DD ki | P(opt) nyers | 10 | 4.45 | 4.50 | 60% | 0.9043 |
| cp_seq r=4: DD be vs DD ki | P(opt) nyers | 10 | 3.63 | 3.92 | 30% | 0.0488 |
| pen r=6: DD be vs DD ki | P(opt) nyers | 10 | 1.04 | 1.07 | 30% | 0.2637 |
| w_only r=0: DD be vs DD ki | P(opt) nyers | 10 | 0.88 | 0.94 | 40% | 0.4824 |
| gamma0_cp_seq r=1: DD be vs DD ki | P(opt) nyers | 10 | 1.20 | 1.09 | 70% | 0.2012 |
| wrong_cp_seq r=3: DD be vs DD ki | P(opt) nyers | 10 | 0.02 | 0.02 | 30% | 0.7500 |
| cp_seq r=3 vs cp_seq r=4 | P(opt \| érvényes) | 10 | 13.12 | 14.20 | 10% | 0.0645 |
| cp_seq r=3 vs pen r=6 | P(opt \| érvényes) | 10 | 13.12 | 4.24 | 100% | 0.0020 |
| cp_seq r=3 vs w_only r=0 | P(opt \| érvényes) | 10 | 13.12 | 1.22 | 100% | 0.0020 |
| cp_seq r=3 vs gamma0_cp_seq r=1 | P(opt \| érvényes) | 10 | 13.12 | 1.81 | 100% | 0.0020 |
| cp_seq r=3 vs wrong_cp_seq r=3 | P(opt \| érvényes) | 10 | 13.12 | 0.07 | 100% | 0.0020 |
| pen r=6 vs w_only r=0 | P(opt \| érvényes) | 10 | 4.24 | 1.22 | 100% | 0.0020 |
| pen r=6 vs gamma0_cp_seq r=1 | P(opt \| érvényes) | 10 | 4.24 | 1.81 | 100% | 0.0020 |
| pen r=6 vs wrong_cp_seq r=3 | P(opt \| érvényes) | 10 | 4.24 | 0.07 | 100% | 0.0020 |
| cp_seq r=3: DD be vs DD ki | P(opt \| érvényes) | 10 | 13.12 | 12.64 | 80% | 0.0645 |
| cp_seq r=4: DD be vs DD ki | P(opt \| érvényes) | 10 | 14.20 | 14.50 | 40% | 0.4922 |
| pen r=6: DD be vs DD ki | P(opt \| érvényes) | 10 | 4.24 | 4.12 | 60% | 0.4922 |
| w_only r=0: DD be vs DD ki | P(opt \| érvényes) | 10 | 1.22 | 1.29 | 40% | 0.4922 |
| gamma0_cp_seq r=1: DD be vs DD ki | P(opt \| érvényes) | 10 | 1.81 | 1.63 | 70% | 0.1934 |
| wrong_cp_seq r=3: DD be vs DD ki | P(opt \| érvényes) | 10 | 0.07 | 0.06 | 30% | 0.4375 |

### H4'. Csomag a valódi géphez: `results_v3/hw/`

- `run_ibm_v3.py`, `package_meta.json`, `qpy/` (30 logikai + 30 FakeKingstonra fordított áramkör), `dry_run.txt` (a fiók nélküli száraz futás kimenete), `selftest.txt`.
- Áramkörök: 5 tesztpéldány × [main: cp_seq fixed ramp (12-qubit selection set), r in [3, 4]; penalty: pen fixed ramp, r in [6]; w_only: W states measured directly; gamma0: r=1 mixer only (gamma=0); wrong: the r=3 ramp with the mixer sign flipped (same gates: noise-matched control)].
- Két job: DD be és DD ki, kapu-twirling mindkettőben; job mód (`SamplerV2(mode=backend)`), nincs Batch / Session. 2048 minta áramkörönként → összesen 122880 minta.
- **QPU-idő BECSLÉS (nem mérés):** kb. 16.3 s tiszta mintavételi idő jobonként, 32.6 s a két jobra; a twirling és az IBM-oldali többlet miatt a ténylegesen elszámolt idő jellemzően 1,5–3-szor ennyi.
- Alapértelmezés: száraz futás fiók nélkül (FakeKingston). `--real-dryrun`: fordítás a valódi kalibrációra beküldés nélkül. `--submit`: beküldés; előbb kiírja a gépet, a gyűrűt, az áramkörök és a minták számát és a QPU-idő becslését, és csak az `igen` begépelése után küld (`--yes`: kérdés nélkül). Jobonként végrehajtási időkorlát (`max_execution_time`, alapértelmezés 120 s, `--max-exec-s`). `--fetch JOB [JOB]`: nyers counts, job-azonosítók, ISA-áramkörök, elrendezés, kalibrációs pillanatkép mentése és mérőszámok; az eredményeket a beküldéskor mentett sorrend szerint párosítja az áramkörökhöz, és ellenőrzi az áramkör- és mintaszámot, valamint azt, hogy a job a várt DD-beállítású.
- Gyűrűválasztás: a rögzített gyűrű marad (így a `--real-dryrun` és a `--submit` ugyanazt használja), kivéve ha az élő kalibráción hibás qubitje vagy éle van – ekkor figyelmeztetéssel a legjobb gyűrűre vált. A gyűrű helyezését csak tájékoztatásul írja ki; `--ring auto`: a legjobb helyezésű gyűrű. A használt gyűrű a futás jegyzőkönyvébe kerül.
- **Valódi futás (2026-11-18):** a csomag lefutott az ibm_kingston gépen, a felhasználó IBM-fiókjával (két job, 2 × 21 s elszámolt gépidő). Nyers adatok és összevetés a zajos szimulációval: `hw/runs/submit_20261118_162738/` (`hw_vs_sim.txt`).
- **Megismételt futás (2026-11-19):** ugyanez a csomag változatlanul újra lefutott az ibm_kingston gépen, kb. 8 órával később, új kalibráción (két job, 2 × 21 s elszámolt gépidő). Nyers adatok és összevetés: `hw/runs/submit_20261119_004507/` (`hw_vs_sim.txt`). A két futás együttes kiértékelése az `ALLAPOT.md` „Valódi gép” részében van.

## 8. Ábrák

![p_opt_rampa.png](p_opt_rampa.png)

![p_opt_interp.png](p_opt_interp.png)

![cz_koltseg.png](cz_koltseg.png)

![hardver_zajos.png](hardver_zajos.png)

## 9. Mi változott a korábbi következtetésekhez képest

**A fő következtetés (a v3 független bírálata után pontosítva; a bírálatokat Claude AI-agentek végezték a kód és az adatok alapján).** A mért számok helytállók, a keretezésük volt túl erős. Ezeken a példányokon az ideális (zajmentes) CP rámpa a legnagyobb vizsgált mélységben (r = 12: 33,9 / 26,7 / 22,9 % P(opt) 12 / 15 / 18 qubiten) is legfeljebb annyit ér, mint a véletlen indítású 1-opt helyi keresés EGYETLEN újraindítása (35,8 / 33,7 / 32,9 %, 24 / 33 / 46 költségkiértékeléssel); a helyi keresés a rámpánál r = 12 mellett a példányok 50 / 70 / 90 %-án jobb. **A QAOA tehát nem jobb a klasszikus heurisztikánál, mintánként sem.** Az eredmények értéke: (1) a módszerek összehasonlítása azonos feltételek mellett (kényszermegőrző ↔ büntetőtagos), (2) a keverő és a kezdőállapot illesztésének, azaz az előjelnek a döntő szerepe, (3) a hardveres megvalósíthatóság felmérése (CZ-költség, rögzített régió, kontrollok).

| Korábbi állítás (v2 / train / hw) | Állapot a v3 után |
|---|---|
| „A lineáris rámpa zajos / gyenge.” | **Téves volt, a keverő előjele miatt.** A helyes előjellel a példányonkénti tanítás nélküli, méretenként NEM hangolt rámpa a tesztpéldányokon r = 4-nél 17,4 / 9,6 / 5,6 %, r = 8-nál 26,3 / 19,3 / 15,3 %, r = 12-nél 33,9 / 26,7 / 22,9 % P(opt)-ot ad (12 / 15 / 18 qubit). Ez az egyenletes mintavételhez képest sok (egyenletes érvényes: 1,23 / 0,52 / 0,22 %; „legjobb közös marginális”: 6,25 / 2,11 / 0,41 %), de ezek struktúra nélküli mintavételi alapszintek: a véletlen indítású 1-opt helyi keresés egy újraindítása 35,8 / 33,7 / 32,9 %. Ugyanez a rámpa fordított előjellel 0,01 % körüli (a legrosszabb költség felé visz). |
| „A paraméterátvitel nem működik.” | **Téves volt.** A 12 qubiten választott (Δγ, Δβ) változatlanul átvihető 15 és 18 qubitre; a saját méreten választott rámpa csak 0,3–2,0 százalékponttal jobb (bár ez a kis különbség példányonként következetes, p < 1e-4). Ez három méret (p = 4, 5, 6; m = 2) megfigyelése, skálázási állítás nem alapozható rá. |
| „Az INTERP + CVaR a legjobb.” | **Árnyalni kell.** A példányonkénti tanítás valóban javít a rámpán (r = 6: 22 → 30 %, 14 → 20–22 %, 10 → 16–19 %). Korlátok: (1) a tanított értékek melegindításból kapott HELYI optimumok, véletlen újraindítás nem volt; (2) az optimalizáló a sorok 50–87 %-ában elérte a maxiter-t, de a tárolt r = 6 optimumok konvergenciáig folytatása alig változtat: 12 qubiten 29,6 → 29,9 % (30 példány), 18 qubiten 17,0 → 17,1 % (12 példány; `review_v3/r4_train.out`), tehát a tárolt értékek a helyi optimumot jól közelítik; (3) az, hogy a rögzített rámpa r = 12-nél a tanított r = 6 fölött van (33,9 vs 29,6 %; 26,7 vs 20,2 %; 22,9 vs 16,1 %), csak ideális összehasonlítás, kétszeres CZ-szám mellett, hardveres jelentősége nincs. CVaR 0,25: 15 és 18 qubiten r = 2 és r = 4 mellett jobb az energiánál (18 qubit, r = 4: 13,1 vs 8,3 %), és ez a Bonferroni-korrekciót is túléli; az viszont, hogy 12 qubiten r ≥ 5-nél rosszabb volna az energiánál, a korrekció után NEM megalapozott (r = 6: p = 0,10, illetve 0,005). 12 qubiten a CVaR-sorok 36 %-ában a célfüggvény = optimum (telítődés). Az α = 0,1 eredményeket nem használjuk. |
| „A pontos keverő 1,7–1,8× drágább.” | **A korábbi fordítás hibája volt.** Három számőrző kapuból építve, szabad útválasztással olcsóbb a sorozatosnál (r = 3: 312 vs 342 CZ) – de ez EGYETLEN példányon mért összevetés (a bírálat 313 vs 357-et mért más példányon és paramétereken), és a rögzített 12 qubites gyűrűn, közös elrendezéssel az előny eltűnik (403 vs 393 CZ). **A „pontos” szó pontosítása:** a vonalkeverő csak az egy-gerjesztéses (one-hot) altérben egyezik a gyűrű-XY exponenciálisával (blokkhiba ~1e-14); a két-gerjesztéses altérben eltér tőle (blokkhiba 0,20 / 0,71 / 1,00 β = 0,05 / 0,19 / 0,30 mellett; `review_v3/r6_line.out`). Ideálisan ez nem számít, zaj alatt – amikor az állapot kiszivárog az érvényes altérből – igen; a pontos keverő zajos szimulációja nem futott. Ideális P(opt)-ban a két keverő megkülönböztethetetlen: a 18 páros próbából 3 éli túl a Bonferroni-korrekciót, mind 12 qubiten (a pontos 1,3–1,9 ponttal jobb), 15 és 18 qubiten egy sem, és ott az eltérés előjele is más. |
| „A CP és a büntetőtagos hardveren hasonló.” / hardveres rangsor | A korábbi rangsor az elrendezés-zajon belül volt. Most rögzített gyűrűn, kontrollokkal, 10 példányon, 4096 mintával (DD be). **Nyers számok:** CP r = 3: 4,45 % P(opt), az érvényes minták aránya 33,9 %; CP r = 4: 3,63 % (25,5 %); büntetőtagos r = 6: 1,04 % (24,4 %); csak W: 0,88 % (72,1 %); γ = 0: 1,20 % (66,4 %); fordított előjel: 0,02 %. **A nyers zajos CP r = 3 mind a 10 példányon az elutasítás nélküli véletlen kiosztás 6,25 %-os alapszintje ALATT van** (legnagyobb érték 5,59 %). Érvényes mintákra szűrve: CP r = 3: 13,1 %, r = 4: 14,2 % (ugyanezen 10 példány ideális értéke 16,2 / 19,9 %), büntetőtagos r = 6: 4,24 % – ez utószűrve is a 6,25 % alatt van mind a 10 példányon –, csak W: 1,2 %, γ = 0: 1,8 %, fordított előjel: 0,07 %. **Sorrend:** CP > büntetőtagos és CP > minden kontroll mind a 10 példányon, nyersen és utószűrve is (p = 0,002, ami n = 10 mellett a legkisebb elérhető érték). Büntetőtagos > kontrollok viszont csak utószűrve áll (10/10); nyersen a büntetőtagos nem különböztethető meg a „csak W” (60 %, p = 0,16) és a „γ = 0” (30 %, p = 0,29) kontrolltól. A két CP-mélység közül nyersen az r = 3 a jobb (10/10 példány); utószűrve az r = 4 1,1 ponttal magasabb (p = 0,06), ami kisebb, mint a régióváltás hatása (1,7–3,1 pont). **A 10 zajos példány (az első 10 tesztmag) könnyebb a 30-as teszthalmaznál** (ideális CP r = 3: 16,19 vs 14,53 %), a zajos számok ezért csak e 10 példány ideális értékével vethetők össze. **DD:** hatása nincs, de ez várható: az Aer zajmodellje markovi termikus relaxáció, amelyen a DD konstrukciósan nem segíthet; a valódi gépről ez semmit nem mond. **Gyűrű-pontszám:** a rangsort előre jelezte, a különbség nagyságát nem (−2,67 vs −2,78 pontszám, de 34 % vs 22,5 % érvényes arány). |
| Büntetőtagos referencia | A helyes előjelű rámpával is messze a CP alatt marad (r = 8: 6,1 / 2,5 / 1,0 %), és csak r ≥ 6–12-nél éri el a „legjobb közös marginális” alapszintet. **Méltányosság:** a λ-t a kiválasztó példányok P(opt)-ja választja (ez a büntetőtagosnak kedvez), de r ≥ 4-re a választott λ = γmax+1 a λ-rács alsó széle, a (Δγ, Δβ) párt pedig az energia-szabály adja. A bíráló érzékenységvizsgálata (`review_v3/r5_penfair.out`; mindhárom paraméter közvetlenül a kiválasztó P(opt) szerint, 12 qubit): a büntetőtagos 2,09 → 2,73 %, 6,11 → 8,06 %, 10,5 → 12,1 % (r = 4 / 8 / 12); ugyanezzel a szabállyal a CP 18,5 / 28,4 / 37,4 %, vagyis a CP 6,8× / 3,5× / 3,1× előnye megmarad. |

**Ami nem változott:** ezek kis példányok (81 / 243 / 729 érvényes kiosztás); a szimulált lehűtés gyakorlatilag mindig megtalálja az optimumot, és 4096 egyenletes mintában is szinte biztosan benne van. Kvantumelőnyről nincs szó, és a QAOA mintánként sem jobb a klasszikus heurisztikánál: egy példányonkénti tanítás nélküli, méretenként nem hangolt ütemezés a helyes előjellel az egyenletes mintavételhez képest sokszorosára növeli az optimum valószínűségét, de ideálisan is legfeljebb egy helyi keresési újraindítás szintjére, a zajos szimulációban pedig nyersen az elutasítás nélküli véletlen kiosztás szintje alá kerül.

**Többszörös összehasonlítás:** a 6. szakasz 116 Wilcoxon-próbájából Bonferroni-korrekcióval 91 szignifikáns (a 9 helyi keresési próba nélkül: 107-ből 84, ami megegyezik a bíráló számával). A korrekciót nem túlélő különbségeket (felsorolva a 6. szakaszban) nem tekintjük megalapozottnak.

**A bírálat számainak reprodukciója:** a 12 qubites példa (v2, 0. mag, r = 4, Δγ = 2,0, |Δβ| = 0,2) pontosan visszajön: 18,44 % ↔ 0,022 %. A rögzített rámpa a bírálat durva rácsán ~16 / 7,5 / 5,3 % (r = 4) és ~25 / 14 / 13 % (r = 8) volt; itt, finomabb ráccsal és más (független) példányokon 17,4 / 9,6 / 5,6 % és 26,3 / 19,3 / 15,3 %: r = 4-nél egyezik, r = 8-nál 15 és 18 qubiten magasabb. A „legjobb közös marginális” alapszint a bírálatban 6,25 / 1,1 / 0,5 %, itt 6,25 / 2,11 / 0,41 % (más példányok). A CVaR-telítődés α = 0,25-nél is megjelenik 12 qubiten. A v3 bírálatának helyi keresési alapszintje (35,8 / 33,7 / 32,9 %) itt, a `classical_ls.json`-ban pontosan visszajön.

## 10. Eltérések a feladatkiírástól és futási idők

- **r = 5** is bekerült a rámpa-rácsba (a kiírás: 1, 2, 3, 4, 6, 8, 12), mert az INTERP (r = 1..6) a rámpából indul.
- **Kiválasztási célfüggvény:** `⟨H⟩/⟨H⟩_W` példányonkénti átlaga (normált várható költség), hogy a nagy költségű példányok ne domináljanak. A büntetőtagos λ-t a kiválasztó példányok átlagos P(opt)-ja választja (az eltérő λ-jú büntetett energiák nem összemérhetők).
- **Rács:** CP 0,05 × 0,025; büntetőtagos 0,1 × 0,05 (12 qubit), mindkettő után 5× finomabb helyi rács. Minden 12 qubites optimum belső pont a (0; 4] × (0; 1] tartományban, bővítésre nem volt szükség. A büntetőtagos táj többmódusú (a választott (Δγ, Δβ, λ) r-ről r-re ugrik); a λ-rácsnak viszont r ≥ 4-re az alsó széle nyert (lásd 9. szakasz).
- **Büntetőtagos „saját méret” változat (időkeret):** 15 qubiten durva rács + helyi finomítás; 18 qubiten csak helyi keresés a 12 qubites optimum körül, 5 kiválasztó példányon, r = 5 és r = 12 nélkül.
- **Penalty szimuláció:** saját egzakt numpy-kód (Pen3), az Aer állapotvektorához 1e-9-en belül validálva (12 és 15 qubit, mindkét előjel).
- **INTERP:** mind a 30 tesztpéldányon futott mindhárom méreten (nem kellett 15-re vágni). COBYLA rhobeg = 0,1 (az alapértelmezett 1,0 eldobná a melegindítást); indítások: rámpa + INTERP(előző), véletlen indítás nincs. Az INTERP szándékosan a tesztpéldányokon tanít (példányonkénti optimalizálás), tehát nem „csak kiválasztó” eredmény.
- **γ = 0 kontroll:** r = 1, a β tesztpéldányonként a legjobb (ez orákulum-jellegű, a kontrollnak kedvez).
- **Klasszikus helyi keresési alapszint (a bírálat után):** `d2d_v3.py --classical-ls` → `classical_ls.json`. Mind a (m+1)^p indítás felsorolva, `d2d_v2.local_search`-csel (legjobb javító egyetlen-pár-átsorolás, elutasítással együtt); a költségkiértékelések száma a `D.assign_cost` hívásainak száma. Az `instances.json` változatlan.
- **H2':** a költség a rögzített gyűrűre és közös elrendezésre vonatkozik, 3 tesztpéldányon (a CZ-szám gyakorlatilag példányfüggetlen); a szabad útválasztás csak összevetésként, 1 példányon. A rögzítés ára: +15 % (sorozatos), +29 % (pontos), +2 % (büntetőtagos) CZ r = 3-nál.
- **Mélységválasztás (protokollhiba, közölve, nem javítva):** az F·P_ideális + (1−F)·P_háttér becslés P_ideális-ja a 12 qubites TESZT-példányok ideális átlaga volt, nem a kiválasztóké. A zajos szimuláció eredményét nem használta. CP: r = 3 és 4, büntetőtagos: r = 6. A kiválasztó példányok tárolt átlagával (`sel_p_opt`) ugyanez a szabály r = [3, 2]-t adott volna: az elsődleges mélység (r = 3) és a büntetőtagos mélység ugyanaz, a második CP-mélység (r = 4) a tesztadatból származik. A zajos szimulációt és a csomagot nem futtattuk újra. „Jobb keverő”: a sorozatos (a rögzített gyűrűn olcsóbb); a pontos keverő zajos szimulációja nem futott.
- **H3':** a zajos szimuláció `density_matrix` módszerrel futott (ugyanaz a FakeKingston-zajmodell, egzakt zajos állapot, ebből 4096 minta – a közölt számok tehát mintavételezettek), mert a trajektóriás állapotvektor ~4× lassabb volt. A fordított előjelű kontroll csak a CP r = 3-hoz futott, a büntetőtagoshoz nem. Az elrendezés-érzékenységnél a „két másik régió”: a legjobb diszjunkt gyűrű és a medián gyűrű. A 10 példány a teszthalmaz első 10 magja.
- **H4':** a `run_ibm_v3.py` forrása a `d2d_v3_run_ibm_template.py`, a `--hw-package` másolja a csomagba. Plusz kapcsolók: `--local-sim`, `--selftest`, `--shots`, és a bírálat után: `--yes` (a `--submit` egyébként az `igen` begépelését kéri), `--ring pinned|auto`, `--max-exec-s` (jobonkénti `max_execution_time`, alapértelmezés 120 s). A bírálat után a szkriptet az áramkörök (`qpy/`) és a `package_meta.json` áramköradatainak változtatása nélkül cseréltük (a `package_meta.json`-ban csak a `region_rule` szöveg változott). A `--submit`, `--real-dryrun` és `--fetch` utat a csomag elkészültekor valódi fiók nélkül nem lehetett kipróbálni (2026-11-18-án mindhárom lefutott a felhasználó fiókjával, és az IBM a 120 s-os korlátot elfogadta); a mentés, a párosítás-ellenőrzés és a mérőszámok útja a helyi SamplerV2(FakeKingston)-on, a megerősítés, a gyűrűválasztás és a `--fetch` ellenőrzései a `--selftest`-ben teszteltek. A helyi mód a DD / twirling / időkorlát opciókat figyelmen kívül hagyja.
- **Futási idők (folyamatidő):** példányok 0,8 perc; rámpa-kiválasztás 27 perc (ebből büntetőtagos ~25); kiértékelés + kontrollok 1,3 perc; INTERP 43,5 perc; H2' 0,5 perc; H3' 38 + 39 perc (két folyamat, 4-4 Aer-szál); csomag ~1 perc. Összesen kb. 2,5 óra számítás, kb. 1,5 óra falióra. Legfeljebb két nehéz folyamat futott egyszerre, BelowNormal prioritással, 2 BLAS-szállal, illetve 4 Aer-szállal. A bírálat utáni javítás nehéz szakaszt nem futtatott újra: a helyi keresési alapszint néhány másodperc, a jelentés és az ábrák kb. 10 másodperc.
- A korábbi eredménymappák és szkriptek változatlanok; git-commit nem történt. Az ALLAPOT.md 2026-11-18-án a v3 eredményeivel frissült.

## 11. Irodalmi elhelyezés

Ez a munka **nem új módszer**: az ismert, rögzített lineáris rámpájú QAOA (LR-QAOA) protokoll alkalmazása a D2D csatornakiosztási QUBO one-hot, XY-keverős megfogalmazására, a 12 qubiten választott ütemezést változatlanul átvíve a nagyobb méretekre.

- **Rögzített lineáris rámpa (X-keverővel):** J. A. Montañez-Barrera, K. Michielsen, „Towards a Linear-Ramp QAOA protocol: Evidence of a scaling advantage in solving some combinatorial optimization problems”, npj Quantum Information 11, 131 (2025), arXiv:2405.09169. Az itteni A. kísérlet ennek a protokollnak az XY-keverős, kényszermegőrző változata.
- **XY-keverők:** Z. Wang, N. C. Rubin, J. M. Dominy, E. G. Rieffel, „XY-mixers: analytical and numerical results for QAOA”, Phys. Rev. A 101, 012320 (2020), arXiv:1904.09314. Innen származik a gyűrű-XY keverő és a W-kezdőállapot.
- **A kezdőállapot és a keverő illesztése (az előjel-kérdés):** Z. He, R. Shaydulin, S. Chakrabarti, D. Herman, C. Li, Y. Sun, M. Pistoia, „Alignment between Initial State and Mixer Improves QAOA Performance for Constrained Optimization”, npj Quantum Information 9, 121 (2023), arXiv:2305.03857. Pontosan az a pont, amelyet a v3 javított: a kezdőállapotnak a keverő-Hamilton alapállapotának kell lennie; a korábbi szakaszokban a legfelső sajátállapota volt.
- **XY-keverők one-hot kényszerekre:** D. Bucher et al., „Efficient QAOA Architecture for Solving Multi-Constrained Optimization Problems”, arXiv:2506.03115 (IEEE QCE 2025).
- **Melegindított XY-keverők:** D. Bucher et al., „Constrained Quantum Optimization via Iterative Warm-Start XY-Mixers”, New J. Phys. 28, 084501 (2026), arXiv:2604.02083.

**Mit állítunk, és mit nem.** Állítjuk: ezen a problémacsaládon, azonos példányokon és azonos kiválasztási protokollal a kényszermegőrző (XY) rámpa többszörösen jobb a büntetőtagosnál; a keverő előjele (a kezdőállapot illesztése) nagyságrendi különbséget okoz; a 12 qubites ütemezés 15 és 18 qubiten is használható. Nem állítjuk: hogy ez új eljárás; hogy bármilyen klasszikus módszernél jobb (egyetlen helyi keresési újraindítás is eléri vagy megelőzi); és skálázási állítást sem teszünk – mindössze három méretet vizsgáltunk (p = 4, 5, 6 pár, m = 2 csatorna).

