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

Generátor és szűrő: a v2-é változatlanul (megtartva, ha a mohó nem optimális és az egyenletes véletlen érvényes P(opt) ≤ 0.02). Magok 1000-től, sorrendben: az első 2 megtartott a KIVÁLASZTÓ, a következő 3 a TESZT halmaz.

| méret | qubit | vizsgált magok | megtartva | elvetve: mohó optimális | elvetve: P(opt) > 0,02 | mindkettő | az optimum elutasít (vizsgáltak közül) |
|---|---|---|---|---|---|---|---|
| (4,2) | 12 | 1000–1007 (8) | 5 | 2 | 2 | 1 | 1 |
| (5,2) | 15 | 1000–1008 (9) | 5 | 4 | 0 | 0 | 3 |

Klasszikus alapszintek a tesztpéldányokon (átlag [95% bootstrap CI], %):

| qubit | érvényes kiosztások | mohó optimális | mohó + 1-opt optimális | SA találati arány / újraindítás (költségkiértékelés) | **véletlen indítás + 1-opt helyi keresés: P(opt) / újraindítás (költségkiértékelés)** | egyenletes érvényes P(opt) | elutasítás nélküli véletlen P(opt) | legjobb közös marginális P(opt) (orákulum) | P(4096 egyenletes mintából legalább egy optimum) |
|---|---|---|---|---|---|---|---|---|---|
| 12 | 81 | 0 | 0 | 100.0 (3001 / újraindítás, 60020 összesen) | **33.7 [25.9; 48.1]** (23 / újraindítás) | 1.23 [1.23; 1.23] | 4.17 [0.00; 6.25] | 4.69 [1.56; 6.25] | 100.00 |
| 15 | 243 | 0 | 33 | 100.0 (3001 / újraindítás, 60020 összesen) | **43.1 [35.0; 50.6]** (34 / újraindítás) | 0.82 [0.41; 1.23] | 4.17 [0.00; 9.38] | 4.66 [1.02; 9.50] | 100.00 |

„Véletlen indítás + 1-opt helyi keresés”: egyenletesen véletlen kezdő kiosztásból (elutasítással együtt) a legjobb egyetlen-pár-átsorolást ismételjük, amíg van javító lépés (`d2d_v2.local_search`). A P(opt) nem mintavételezett: mind a (m+1)^p indítást felsoroltuk, a szám azon indítások aránya, amelyek optimumban végződnek; a kiválasztó példányokra is kiszámoltuk (`classical_ls.json`).

**Nyíltan:** ezek kis példányok. Az érvényes tér 81 / 243 elemű, a szimulált lehűtés EGY újraindítása több költségkiértékelést használ, mint ahány érvényes kiosztás van, és 4096 egyenletes véletlen minta gyakorlatilag biztosan tartalmazza az optimumot. A legolcsóbb klasszikus véletlenített heurisztika, a véletlen indítású 1-opt helyi keresés EGYETLEN újraindítása átlagosan 33.7 / 43.1 % valószínűséggel ér optimumba (23 / 34 költségkiértékeléssel; 12 / 15 qubit). Az ideális (zajmentes) CP rámpa r = 3-nél 10.5 / 10.8 %-ot ad, vagyis a legnagyobb vizsgált mélységben is legfeljebb egyetlen helyi keresési újraindítás szintjén van, kisebb mélységben és nagyobb méreten pedig alatta (páros összehasonlítás: 6. szakasz). **Ezeken a példányokon tehát nincs klasszikus előny, mintánként sem.** Az „egyenletes érvényes” és a „legjobb közös marginális” alapszint struktúra nélküli mintavétel, nem versenyképes klasszikus módszer; a hozzájuk mért arányok csak azt mutatják, mennyit javít az áramkör a struktúra nélküli mintavételen. Az eredmények értéke a módszerek összehasonlítása (CP ↔ büntetőtagos; a keverő és a kezdőállapot illesztése, azaz az előjel) és a hardveres megvalósíthatóság. A „legjobb közös marginális” orákulum-alapszint: az optimum ismeretében hangolt, minden párra közös szorzateloszlás.

## 3. A. kísérlet – TANÍTÁS NÉLKÜLI, rögzített lineáris rámpa

Ütemezés: `γ_l = Δγ·(l−½)/r`, `β_l = Δβ·(1−(l−½)/r)`. Minden r-re egyetlen (Δγ, Δβ) pár, a 12 qubites KIVÁLASZTÓ példányokon rácskereséssel választva; célfüggvény: a `⟨H⟩/⟨H⟩_W` átlaga (várható költség a kezdőállapot érvényes-átlagához képest; az optimum ismerete nélkül). Rács: CP 0,05 × 0,025, büntetőtagos 0,1 × 0,05, utána 5-ször finomabb helyi rács; a tartományt automatikusan bővítjük, amíg az optimum belső pont. Büntetőtagosnál λ ∈ {γmax+1; 1,5; 2; 3 × γmax}: minden λ-ra az energia-szabály választ rámpát, a λ-k közül a kiválasztó példányok átlagos P(opt)-ja dönt.

Választott paraméterek (12 qubites kiválasztó halmaz):

| r | CP, sorozatos gyűrűkeverő: Δγ; Δβ | CP, pontos (vonal) keverő: Δγ; Δβ | Büntetőtagos: Δγ; Δβ; λ | mind belső pont? |
|---|---|---|---|---|
| 1 | 1.73; 0.285 | 1.83; 0.275 | 0.70; 0.790; 2gmax | igen |
| 2 | 1.72; 0.240 | 1.77; 0.245 | 1.20; 0.570; 2gmax | igen |
| 3 | 2.05; 0.225 | 2.06; 0.255 | 1.76; 0.540; 2gmax | igen |

**P(optimum) [%]** – a 12 qubiten választott rámpa változatlanul minden méretre, tesztpéldányok, átlag [95% CI]:

| qubit | módszer | r=1 | r=2 | r=3 |
|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | 6.4 [5.4; 7.9] | 8.0 [6.2; 10.0] | 10.5 [8.2; 13.1] |
| 12 | CP, pontos (vonal) keverő | 5.8 [5.0; 7.1] | 6.8 [5.6; 8.4] | 9.7 [7.8; 11.8] |
| 12 | Büntetőtagos | 0.4 [0.4; 0.4] | 0.8 [0.7; 0.8] | 1.1 [1.0; 1.2] |
| 15 | CP, sorozatos gyűrűkeverő | 5.3 [2.5; 9.1] | 7.2 [3.5; 12.8] | 10.8 [4.7; 18.9] |
| 15 | CP, pontos (vonal) keverő | 5.0 [1.9; 8.7] | 6.5 [2.4; 11.8] | 10.4 [3.8; 18.7] |
| 15 | Büntetőtagos | 0.2 [0.1; 0.3] | 0.4 [0.2; 0.6] | 0.6 [0.3; 0.9] |

**P(optimum | érvényes) [%] (CP-nél azonos a P(opt)-tal)** – a 12 qubiten választott rámpa változatlanul minden méretre, tesztpéldányok, átlag [95% CI]:

| qubit | módszer | r=1 | r=2 | r=3 |
|---|---|---|---|---|
| 12 | Büntetőtagos | 1.4 [1.4; 1.5] | 1.5 [1.5; 1.6] | 2.0 [1.9; 2.0] |
| 15 | Büntetőtagos | 1.0 [0.5; 1.5] | 1.0 [0.5; 1.5] | 1.4 [0.6; 2.1] |

**átlagos relatív többletköltség az érvényes mintákon [%]** – a 12 qubiten választott rámpa változatlanul minden méretre, tesztpéldányok, átlag [95% CI]:

| qubit | módszer | r=1 | r=2 | r=3 |
|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | 65 [49; 89] | 53 [40; 74] | 38 [27; 52] |
| 12 | CP, pontos (vonal) keverő | 67 [52; 93] | 59 [44; 82] | 40 [29; 53] |
| 12 | Büntetőtagos | 154 [116; 221] | 151 [114; 216] | 135 [102; 196] |
| 15 | CP, sorozatos gyűrűkeverő | 44 [32; 59] | 36 [23; 50] | 26 [13; 41] |
| 15 | CP, pontos (vonal) keverő | 46 [35; 60] | 40 [27; 55] | 28 [13; 43] |
| 15 | Büntetőtagos | 101 [86; 117] | 99 [84; 114] | 89 [76; 103] |

Büntetőtagos: az érvényes minták aránya [%] (átlag):

| qubit | r=1 | r=2 | r=3 |
|---|---|---|---|
| 12 | 26.1 | 50.4 | 56.2 |
| 15 | 18.7 | 41.0 | 46.3 |

**Változat: a rámpa az adott méret saját kiválasztó halmazán választva** (P(optimum) [%], átlag [95% CI]; „–”: időkeret miatt nem futott):

| qubit | módszer | r=1 | r=2 | r=3 |
|---|---|---|---|---|
| 15 | CP, sorozatos gyűrűkeverő | 5.4 [2.5; 9.2] | 7.6 [3.7; 13.7] | 11.1 [4.7; 19.6] |
| 15 | CP, pontos (vonal) keverő | 5.2 [1.9; 9.0] | 6.9 [2.5; 12.8] | 10.4 [3.6; 19.0] |
| 15 | Büntetőtagos | 0.2 [0.1; 0.3] | 0.4 [0.2; 0.6] | 0.6 [0.3; 0.9] |

A saját méreten választott paraméterek (Δγ; Δβ; λ a büntetőtagosnál):

| qubit | módszer | r=1 | r=2 | r=3 |
|---|---|---|---|---|
| 15 | CP, sorozatos gyűrűkeverő | 1.84; 0.275 | 1.82; 0.250 | 2.07; 0.240 |
| 15 | CP, pontos (vonal) keverő | 1.96; 0.270 | 1.81; 0.270 | 1.96; 0.280 |
| 15 | Büntetőtagos | 0.85; 0.850; gmax+1 | 1.21; 0.570; 2gmax | 1.75; 0.540; 2gmax |

Megjegyzés: a büntetőtagos „saját méret” keresés 15 qubiten durva (0,2 × 0,1) rács + helyi finomítás, 18 qubiten csak helyi keresés a 12 qubites optimum körül, 5 kiválasztó példányon (egy réteg szimulációja ott ~20 ms).

## 4. C. kísérlet – kontrollok (tesztpéldányok, P(optimum) [%], átlag [95% CI])

| qubit | módszer | csak kezdőállapot (r=0) | γ = 0, legjobb β (r=1) | fordított előjel r=1 | fordított előjel r=2 | fordított előjel r=3 |
|---|---|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | 1.23 [1.23; 1.23] | 1.60 [1.48; 1.79] | 0.08 [0.03; 0.11] | 0.03 [0.01; 0.05] | 0.02 [0.00; 0.04] |
| 12 | CP, pontos (vonal) keverő | 1.23 [1.23; 1.23] | 1.23 [1.23; 1.23] | 0.07 [0.03; 0.10] | 0.02 [0.01; 0.03] | 0.02 [0.00; 0.04] |
| 12 | Büntetőtagos | 0.02 [0.02; 0.02] | 0.02 [0.02; 0.02] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |
| 15 | CP, sorozatos gyűrűkeverő | 0.82 [0.41; 1.23] | 1.20 [0.78; 1.89] | 0.04 [0.02; 0.07] | 0.01 [0.01; 0.02] | 0.00 [0.00; 0.01] |
| 15 | CP, pontos (vonal) keverő | 0.82 [0.41; 1.23] | 0.82 [0.41; 1.23] | 0.03 [0.01; 0.06] | 0.01 [0.00; 0.01] | 0.00 [0.00; 0.01] |
| 15 | Büntetőtagos | 0.01 [0.00; 0.01] | 0.01 [0.00; 0.01] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] |

„Csak kezdőállapot”: CP-nél a W-állapotok = egyenletes eloszlás az érvényes kiosztásokon; büntetőtagosnál egyenletes mind a 2^n bitsoron. „γ = 0”: csak keverő, a β példányonként a várható költség szerinti legjobb 400 érték közül (a pontos keverőnél és a büntetőtagosnál a kezdőállapot a keverő sajátállapota, ezért ez azonos a kezdőállapottal). „Fordított előjel”: ugyanaz a rámpa β → −β-val, azaz a régi konvenció.

## 5. B. kísérlet – PÉLDÁNYONKÉNT TANÍTOTT INTERP, javított előjellel

COBYLA (rhobeg 0,1; maxiter 100·2r indításonként), indítás: a rögzített rámpa (r mélységű), és r > 1-re az r−1 mélységű optimum INTERP-kiterjesztése; a jobb végső célfüggvényű marad. Célfüggvény: átlagenergia, illetve CVaR 0,25 (0,1 nincs). Tesztpéldányok száma méretenként: 12 qubit: 3, 15 qubit: 3.

P(optimum) [%], átlag [95% CI]:

| qubit | keverő | célfüggvény | r=1 | r=2 |
|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | energy | 7.2 [5.3; 9.9] | 9.7 [6.7; 13.0] |
| 12 | CP, sorozatos gyűrűkeverő | cvar0.25 | 7.9 [6.0; 11.1] | 10.5 [7.7; 13.8] |
| 12 | CP, sorozatos gyűrűkeverő | *(rögzített rámpa, ugyanezeken)* | 6.4 [5.4; 7.9] | 8.0 [6.2; 10.0] |
| 12 | CP, pontos (vonal) keverő | energy | 6.5 [5.0; 8.9] | 8.6 [6.1; 11.1] |
| 12 | CP, pontos (vonal) keverő | cvar0.25 | 7.1 [5.6; 9.9] | 9.3 [7.1; 11.6] |
| 12 | CP, pontos (vonal) keverő | *(rögzített rámpa, ugyanezeken)* | 5.8 [5.0; 7.1] | 6.8 [5.6; 8.4] |
| 15 | CP, sorozatos gyűrűkeverő | energy | 5.9 [2.5; 10.9] | 9.5 [4.0; 17.5] |
| 15 | CP, sorozatos gyűrűkeverő | cvar0.25 | 6.3 [2.7; 11.4] | 10.9 [5.7; 18.2] |
| 15 | CP, sorozatos gyűrűkeverő | *(rögzített rámpa, ugyanezeken)* | 5.3 [2.5; 9.1] | 7.2 [3.5; 12.8] |
| 15 | CP, pontos (vonal) keverő | energy | 5.8 [1.9; 10.9] | 9.6 [2.9; 18.5] |
| 15 | CP, pontos (vonal) keverő | cvar0.25 | 6.3 [2.0; 11.8] | 11.2 [5.1; 19.0] |
| 15 | CP, pontos (vonal) keverő | *(rögzített rámpa, ugyanezeken)* | 5.0 [1.9; 8.7] | 6.5 [2.4; 11.8] |

Átlagos relatív többletköltség [%]:

| qubit | keverő | célfüggvény | r=1 | r=2 |
|---|---|---|---|---|
| 12 | CP, sorozatos gyűrűkeverő | energy | 61 [48; 78] | 43 [32; 56] |
| 12 | CP, sorozatos gyűrűkeverő | cvar0.25 | 69 [50; 93] | 50 [38; 62] |
| 12 | CP, pontos (vonal) keverő | energy | 63 [51; 79] | 45 [33; 56] |
| 12 | CP, pontos (vonal) keverő | cvar0.25 | 70 [52; 93] | 51 [39; 62] |
| 15 | CP, sorozatos gyűrűkeverő | energy | 43 [29; 58] | 31 [14; 48] |
| 15 | CP, sorozatos gyűrűkeverő | cvar0.25 | 46 [31; 63] | 39 [16; 60] |
| 15 | CP, pontos (vonal) keverő | energy | 45 [31; 59] | 32 [14; 52] |
| 15 | CP, pontos (vonal) keverő | cvar0.25 | 48 [34; 63] | 39 [16; 61] |

Optimalizáló-diagnosztika (az összes sor aránya, %):

| qubit | célfüggvény | maxiter elérve | CVaR telített (célfüggvény = optimum) | a legjobb indítás a rámpa volt (r>1) | van negatív β a tanított paraméterekben |
|---|---|---|---|---|---|
| 12 | energy | 33.3 | 0.0 | 50.0 | 0.0 |
| 12 | cvar0.25 | 41.7 | 0.0 | 66.7 | 0.0 |
| 15 | energy | 41.7 | 0.0 | 83.3 | 0.0 |
| 15 | cvar0.25 | 66.7 | 0.0 | 33.3 | 0.0 |

**Korlátok:** a tanított értékek melegindításból (a rögzített rámpa, illetve az előző mélység INTERP-kiterjesztése) kapott HELYI optimumok; véletlen újraindítás nem volt, így a globális optimumról nem mondanak semmit. A maxiter-t elért futások folytatása konvergenciáig alig változtat (a bíráló ellenőrzése, 9. szakasz), tehát a helyi optimumot a tárolt értékek jól közelítik.

## 6. Páros összehasonlítások (tesztpéldányok, P(optimum))

Wilcoxon-féle előjeles rangpróba (kétoldali), és azon példányok aránya, ahol A > B. A p-értékek korrigálatlanok; az utolsó oszlop a Bonferroni-korrekció az ebben a táblázatban közölt ÖSSZES próbára (0 próba, küszöb p < 0,05 / 0).

| qubit | összehasonlítás (A vs B) | n | A átlag [%] | B átlag [%] | A > B aránya | Wilcoxon p | Bonferroni után szignifikáns |
|---|---|---|---|---|---|---|---|

## 7. Hardver-előkészítés (12 qubit, FakeKingston; minden HELYI szimuláció)

**Rögzített régió:** a 16 használható 12 qubites gyűrű (nehéz-hatszög cella) közül a legjobb kalibrációjú: fizikai qubitek `[51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58]` (pontszám -2.673; max. CZ-hiba 0.0019, max. kiolvasási hiba 0.0533, min. T1 196 µs, min. T2 59 µs). Pontszám: log-fidelity estimate of a nominal circuit: 300 CZ spread over the ring edges, 30 us idle (T1/T2), one readout per qubit. **Rögzített elrendezés** (i. logikai qubit → fizikai qubit): `[75, 59, 54, 71, 58, 52, 72, 51, 53, 74, 55, 73]`; minden áramkör ezt az `initial_layout`-ot kapja, és az útválasztás csak a gyűrű élein mehet (12 qubites cél-Target), tehát minden változat ugyanazt a 12 fizikai qubitet használja. Az elrendezést a három áramkörcsalád (r=2) SABRE-jelöltjei közül választottuk úgy, hogy a rögzített/szabad CZ-arányok összege a legkisebb legyen (rögzített [271, 272, 245] vs szabad [269, 269, 217] CZ a gyűrűn).

### H2'. CZ-költség (10 fordítómag; minimum / medián / maximum, átlag a költségelt tesztpéldányokon)

| módszer | r=1 | r=2 |
|---|---|---|
| CP, sorozatos gyűrűkeverő | 147 / 149 / 151 | 272 / 272 / 273 |
| CP, pontos (vonal) keverő | 142 / 142 / 142 | 272 / 277 / 282 |
| Büntetőtagos | 131 / 131 / 131 | 245 / 252 / 258 |

Sikerességi becslés (a kapu- és kiolvasási hibák (1−hiba) szorzata a legjobb magra) és ALAP-időtartam [µs]:

| módszer | r=1 | r=2 |
|---|---|---|
| CP, sorozatos gyűrűkeverő | 0.583; 8.2 | 0.454; 13.3 |
| CP, pontos (vonal) keverő | 0.588; 8.0 | 0.458; 11.3 |
| Büntetőtagos | 0.599; 9.6 | 0.481; 13.5 |

Összevetés: szabad elrendezés és útválasztás a teljes 156 qubites gépen (nem rögzített; 1 példány, 10 mag, min / medián / max CZ):

| módszer | r=1 | r=2 |
|---|---|---|
| CP, sorozatos gyűrűkeverő | 123 / 126 / 128 | 228 / 247 / 266 |
| CP, pontos (vonal) keverő | 113 / 113 / 113 | 219 / 224 / 229 |
| Büntetőtagos | 87 / 93 / 99 | 218 / 227 / 236 |

Ez az összevetés EGYETLEN példányon (1 mag) alapul: az, hogy szabad útválasztással a pontos (vonal) keverő olcsóbb-e a sorozatosnál, ebből nem általánosítható (a rögzített gyűrűn a sorrend fordított).

Kontrolláramkörök (rögzített gyűrű): gamma0_cp_exact r=1: 61 CZ; gamma0_cp_seq r=1: 65 CZ; w_only r=0: 34 CZ; wrong_cp_exact r=1: 142 CZ; wrong_cp_exact r=2: 272 CZ; wrong_cp_seq r=1: 147 CZ; wrong_cp_seq r=2: 272 CZ; wrong_pen r=1: 131 CZ; wrong_pen r=2: 245 CZ.

**Mélységválasztás a zajos szimulációhoz / hardverhez** (ideális adatból és a kalibrációs költségből, a zajos szimuláció eredménye nélkül): becslés = F·P_ideális + (1−F)·P_háttér, ahol F a sikerességi becslés. **Figyelem: a P_ideális és a P_háttér itt a 12 qubites TESZT-példányok átlaga, tehát ez a választás nem „csak kiválasztó” adatból született.**

| módszer | r=1 | r=2 |
|---|---|---|
| CP, sorozatos gyűrűkeverő (becsült zajos P(opt) [%]) | 4.24 | 4.31 |
| CP, pontos (vonal) keverő (becsült zajos P(opt) [%]) | 3.92 | 3.80 |
| Büntetőtagos (becsült zajos P(opt) [%]) | 0.24 | 0.39 |

Választás: **CP, sorozatos gyűrűkeverő**, r = [2, 1]; büntetőtagos r = [2].

Ugyanez a szabály csak KIVÁLASZTÓ adatból (P_ideális = a rámpaválasztáskor tárolt kiválasztó-átlag, `ramp_selection.json: sel_p_opt`; F és a háttér változatlan):

| módszer | r=1 | r=2 |
|---|---|---|
| CP, sorozatos gyűrűkeverő (becsült zajos P(opt) [%]) | 4.61 | 5.08 |
| CP, pontos (vonal) keverő (becsült zajos P(opt) [%]) | 4.13 | 4.47 |
| Büntetőtagos (becsült zajos P(opt) [%]) | 0.24 | 0.38 |

Így a választás: CP, sorozatos gyűrűkeverő, r = [2, 1]; büntetőtagos r = [2]. A választás azonos, a tesztadat használata itt nem változtatott semmin. A zajos szimulációt és a hardvercsomagot a fenti (tesztadatos) választással készítettük, és nem futtattuk újra: az elsődleges eredmény az r = 2, a másik CP-mélység eredményei ennek tudatában olvasandók.

### H3'. Ütemezett zajos szimuláció (AerSimulator.from_backend(FakeKingston), ALAP, DD be / ki)

1 tesztpéldány (a 12 qubites teszthalmaz első 1 magja, nem teljesítmény szerint válogatva), 4096 minta futásonként – ezek tehát MINTAVÉTELEZETT értékek –, tanítás nélküli rögzített rámpa, minden futásnak saját `seed_simulator`. Átlag [95% CI] a példányok fölött, %. Elöl a nyers (utószűrés nélküli) számok állnak: egy hardveres minta értéke a nyers P(opt); a P(opt | érvényes) csak az érvényes minták arányával együtt értelmezhető (1 / érvényes arány mintát kell venni egy érvényesért).

| konfiguráció | r | DD | CZ | érvényes arány | P(opt) nyers | P(opt \| érvényes) | rel. többlet (érvényes) | ideális P(opt) | ideális P(opt \| érv.) |
|---|---|---|---|---|---|---|---|---|---|
| cp_seq | 2 | be | 271 | 44.9 [44.9; 44.9] | 4.10 [4.10; 4.10] | 9.13 [9.13; 9.13] | 93 [93; 93] | 10.00 | 10.00 |
| cp_seq | 2 | ki | 271 | 43.0 [43.0; 43.0] | 2.93 [2.93; 2.93] | 6.82 [6.82; 6.82] | 93 [93; 93] | 10.00 | 10.00 |
| cp_seq | 1 | be | 147 | 54.3 [54.3; 54.3] | 5.27 [5.27; 5.27] | 9.71 [9.71; 9.71] | 92 [92; 92] | 7.88 | 7.88 |
| cp_seq | 1 | ki | 147 | 54.7 [54.7; 54.7] | 3.52 [3.52; 3.52] | 6.43 [6.43; 6.43] | 89 [89; 89] | 7.88 | 7.88 |
| pen | 2 | be | 236 | 27.5 [27.5; 27.5] | 0.39 [0.39; 0.39] | 1.42 [1.42; 1.42] | 225 [225; 225] | 0.80 | 1.56 |
| pen | 2 | ki | 236 | 30.5 [30.5; 30.5] | 0.78 [0.78; 0.78] | 2.56 [2.56; 2.56] | 211 [211; 211] | 0.80 | 1.56 |
| w_only | 0 | be | 34 | 76.4 [76.4; 76.4] | 1.17 [1.17; 1.17] | 1.53 [1.53; 1.53] | 233 [233; 233] | 1.23 | 1.23 |
| w_only | 0 | ki | 34 | 76.2 [76.2; 76.2] | 1.95 [1.95; 1.95] | 2.56 [2.56; 2.56] | 230 [230; 230] | 1.23 | 1.23 |
| gamma0_cp_seq | 1 | be | 65 | 68.4 [68.4; 68.4] | 1.37 [1.37; 1.37] | 2.00 [2.00; 2.00] | 196 [196; 196] | 1.53 | 1.53 |
| gamma0_cp_seq | 1 | ki | 65 | 69.7 [69.7; 69.7] | 0.78 [0.78; 0.78] | 1.12 [1.12; 1.12] | 188 [188; 188] | 1.53 | 1.53 |
| wrong_cp_seq | 2 | be | 271 | 45.1 [45.1; 45.1] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 365 [365; 365] | 0.01 | 0.01 |
| wrong_cp_seq | 2 | ki | 271 | 47.5 [47.5; 47.5] | 0.00 [0.00; 0.00] | 0.00 [0.00; 0.00] | 380 [380; 380] | 0.01 | 0.01 |

**Hogyan olvasandó (DD be, rögzített gyűrű).** A fő konfiguráció (cp_seq, r = 2) NYERS P(opt)-ja 4.10 %, az érvényes minták aránya 44.9 %. Az elutasítás nélküli egyenletes véletlen kiosztás – a legegyszerűbb klasszikus mintavétel – ugyanezeken a példányokon 6.25 %: a nyers zajos CP mind a 1 példányon ez ALATT marad (legnagyobb példányonkénti érték 4.10 %). Érvényes mintákra szűrve 9.13 % (1/1 példányon az alapszint fölött), de ehhez mintánként átlagosan 2.2 lövés kell. A büntetőtagos (r = 2) nyersen 0.39 %, utószűrve 1.42 %: utószűrve is az alapszint ALATT marad mind a 1 példányon.

**Sorrend példányonként.** CP > büntetőtagos: nyersen 1/1, utószűrve 1/1 példányon. CP > minden kontroll: nyersen 1/1, utószűrve 1/1. Büntetőtagos > minden kontroll: utószűrve 0/1, NYERSEN viszont csak 0/1 példányon – a nyers büntetőtagos P(opt) nem különböztethető meg a „csak W” és a „γ = 0” kontrolltól, a teljes CP > büntetőtagos > kontrollok sorrend tehát csak utószűrve áll fenn.

**A zajos szimuláció 1 példánya könnyebb a teljes teszthalmaznál:** az ideális cp_seq r = 2 P(opt) ezeken 10.00 %, mind a 3 tesztpéldányon 8.01 %. A zajos számokat ezért csak a táblázat utolsó két oszlopával (ugyanezen példányok ideális értékével) szabad összevetni, a 3. szakasz teljes teszthalmazos átlagaival nem.

**DD:** az Aer zajmodellje (FakeKingston) markovi termikus relaxáció + kapu- és kiolvasási hiba; nincs benne kvázistatikus elhangolódás vagy áthallás, amit a dinamikus lecsatolás visszafordíthatna. A DD ezért ebben a szimulációban konstrukciósan nem segíthet (csak az X-impulzusok kapuhibáját adja hozzá); hogy itt a DD nem javít, az várható volt, és a valódi gépről SEMMIT nem mond – azt csak a hardveres futás két jobja (DD be / ki) döntheti el.

**Elrendezés-érzékenység** (cp_seq, r=2, DD be): ugyanaz az ISA-áramkör két másik gyűrűre áthelyezve.

| gyűrű | fizikai qubitek | gyűrű-pontszám | érvényes arány | P(opt) nyers | P(opt \| érvényes) |
|---|---|---|---|---|---|
| pinned | `[51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58]` | -2.673 | 44.9 [44.9; 44.9] | 4.10 [4.10; 4.10] | 9.13 [9.13; 9.13] |
| alt_best_disjoint | `[11, 12, 13, 14, 15, 19, 35, 34, 33, 32, 31, 18]` | -2.780 | 28.7 [28.7; 28.7] | 1.95 [1.95; 1.95] | 6.80 [6.80; 6.80] |
| alt_median | `[3, 4, 5, 6, 7, 17, 27, 26, 25, 24, 23, 16]` | -3.758 | 33.2 [33.2; 33.2] | 2.15 [2.15; 2.15] | 6.47 [6.47; 6.47] |

**A gyűrű-pontszám a rangsort jelezte előre, a különbség nagyságát nem:** a rögzített és a(z) alt_best_disjoint gyűrű pontszáma alig tér el (-2.67 vs -2.78; a pontszám log-hűség, a különbség kb. 10% hűségvesztést jósol), az érvényes minták aránya viszont 44.9 % vs 28.7 %. A kalibrációból számolt pontszám tehát régióválasztásra jó, a várható eredmény becslésére nem.

Páros összehasonlítások a zajos szimulációban (DD be, rögzített gyűrű; n = 1, a legkisebb elérhető kétoldali p = 1.0000; többszörös összehasonlításra nem korrigálva, lásd 6. szakasz):

| A vs B | mérőszám | n | A [%] | B [%] | A > B aránya | Wilcoxon p |
|---|---|---|---|---|---|---|

### H4'. Csomag a valódi géphez: `results_v3/hw/`

- `run_ibm_v3.py`, `package_meta.json`, `qpy/` (6 logikai + 6 FakeKingstonra fordított áramkör), `dry_run.txt` (a fiók nélküli száraz futás kimenete), `selftest.txt`.
- Áramkörök: 1 tesztpéldány × [main: cp_seq fixed ramp (12-qubit selection set), r in [2, 1]; penalty: pen fixed ramp, r in [2]; w_only: W states measured directly; gamma0: r=1 mixer only (gamma=0); wrong: the r=2 ramp with the mixer sign flipped (same gates: noise-matched control)].
- Két job: DD be és DD ki, kapu-twirling mindkettőben; job mód (`SamplerV2(mode=backend)`), nincs Batch / Session. 256 minta áramkörönként → összesen 3072 minta.
- **QPU-idő BECSLÉS (nem mérés):** kb. 0.4 s tiszta mintavételi idő jobonként, 0.8 s a két jobra; a twirling és az IBM-oldali többlet miatt a ténylegesen elszámolt idő jellemzően 1,5–3-szor ennyi.
- Alapértelmezés: száraz futás fiók nélkül (FakeKingston). `--real-dryrun`: fordítás a valódi kalibrációra beküldés nélkül. `--submit`: beküldés; előbb kiírja a gépet, a gyűrűt, az áramkörök és a minták számát és a QPU-idő becslését, és csak az `igen` begépelése után küld (`--yes`: kérdés nélkül). Jobonként végrehajtási időkorlát (`max_execution_time`, alapértelmezés 120 s, `--max-exec-s`). `--fetch JOB [JOB]`: nyers counts, job-azonosítók, ISA-áramkörök, elrendezés, kalibrációs pillanatkép mentése és mérőszámok; az eredményeket a beküldéskor mentett sorrend szerint párosítja az áramkörökhöz, és ellenőrzi az áramkör- és mintaszámot, valamint azt, hogy a job a várt DD-beállítású.
- Gyűrűválasztás: a rögzített gyűrű marad (így a `--real-dryrun` és a `--submit` ugyanazt használja), kivéve ha az élő kalibráción hibás qubitje vagy éle van – ekkor figyelmeztetéssel a legjobb gyűrűre vált. A gyűrű helyezését csak tájékoztatásul írja ki; `--ring auto`: a legjobb helyezésű gyűrű. A használt gyűrű a futás jegyzőkönyvébe kerül.
- **Semmi nem lett beküldve, és semmilyen IBM-hitelesítés nem történt.**

## 8. Ábrák

![p_opt_rampa.png](p_opt_rampa.png)

![p_opt_interp.png](p_opt_interp.png)

![cz_koltseg.png](cz_koltseg.png)

![hardver_zajos.png](hardver_zajos.png)

