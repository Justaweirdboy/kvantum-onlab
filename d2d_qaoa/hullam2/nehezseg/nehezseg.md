# D2D példánynehézség: elutasítási költség és csatornaaszimmetria söprése (hullam2/nehezseg)

Gépidő nélküli, ideális szimulációs vizsgálat (hardver, felhő, hitelesítő adat nem érintett). Minden szám a `nehezseg/` mappa szkriptjeiből és JSON-jaiból származik; a teljes táblák a `tablak.md`-ben vannak, a nyers sorok a `sweep_*.json`-okban.

## Röviden

- **A spin-1 (Blume–Emery–Griffiths) leképezés pontos**: 24 példányon (p = 3–7, aszimmetria-skála λ = 0 / 0,5 / 1, többféle γ) a legnagyobb eltérés az `all_costs`-tól 5,7·10⁻¹⁴. Pontos alak: J = K = (B⁰+B¹)/4, aszimmetria A = (B⁰−B¹)/4, kristálytér Δ_k = γ_k. A J = K egyenlőség a D2D-költség sajátossága: a két csatolás nem független.
- **Nincs fázisátmenet-szerű nehézségi csúcs p ≤ 8-ig.** Az elutasított párok aránya a γ-skála mentén folytonosan, kb. egy dekádon át nő (x ≈ 0,9-től 0,1-ig). Az egyensúlyok száma, az 1-opt, az SA és a LR-QAOA P(opt)-ja és a spektrális rés ezen nem ugrik. Ítéletem: **átmenet (crossover), nem fázisátmenet**; 60 példány/pont és p ≤ 8 mellett ennél erősebb állítás nem védhető.
- **A söprésnek van szerkezete, csak nem csúcs:**
  - **Páros p (6, 8):** az elutasítás megjelenése *könnyíti* a feladatot az 1-optnak (medence +7…+10 pont x = 0,4–0,6-nál, szigorú minimumok ×0,5–0,8) és a QAOA-nak is (P(opt) r = 12-n széles maximummal x ≈ 0,4–0,5-nél, 1,6–2,2-szer az elutasítás nélküli értéknél).
  - **Páratlan p (5, 7):** az 1-optnak *nehezebb* (szigorú minimumok ×1,8–4, medence −5…−13 pont), a QAOA-nak továbbra is könnyebb (+3…+6 pont). A QAOA/1-opt arány ezért p = 5-ön 0,52-ről 0,92-re, p = 7-en 0,26-ról 0,55–0,58-ra nő; a QAOA így sem előzi meg az 1-optot P(opt)-ban.
  - A páros/páratlan eltérés okát nem vizsgáltam [hipotézis, nem tesztelt: a páratlan p-nél a két csatorna kiegyensúlyozása nem lehet tökéletes].
- **Az ajánlott új család** (`nehezseg_gen.py`, 150 példány a `peldanykeszlet/`-ben): közös γ, amelyet példányonként arra kalibrálunk, hogy az optimum pontosan T(p) = 1, 2, 2, 3, 4 párt utasítson el (p = 4, 6, 8, 10, 12). Ezeken a nem-orákulumos triviális alapvonalak p ≥ 6-on ≤ 0,3%, az 1-opt medencéje p = 6 / 8 / 12-n 10,3 / 5,1 / 1,8%, a LR-QAOA r = 12 ideális P(opt)-ja 10,1 / 3,3 / 0,19%. **p = 4-en ez a család nem erős** (SA 99,5%, triviális max 6,25%): a 12 qubites hardveres méret erre a célra nem alkalmas.
- **A kalibrált közös γ lényegesen nehezebb példányokat ad, mint a heterogén γ_k** közel azonos elutasítás-számnál (p = 8, 2 pár vs x = 0,3 ≈ 2,8 pár: 1-opt medence 6,0% vs 23,9%, QAOA r = 12 4,0% vs 9,4%).

## 1. A leképezés

s_k ∈ {+1, −1, 0} ↔ 1. csatorna, 2. csatorna, elutasítás. B^j_kl = β[k,l,j] + β[l,k,j] (a két irány együtt). Projektorokkal P± = (s² ± s)/2, P⁰ = 1 − s²: a {k,l} pár költsége B⁰ P⁺_k P⁺_l + B¹ P⁻_k P⁻_l, ebből

H(s) = Σ_{k<l} [ J_kl s_k s_l + K_kl s_k² s_l² + A_kl (s_k² s_l + s_k s_l²) ] + Σ_k Δ_k (1 − s_k²)

| tag | együttható |
|---|---|
| bilineáris | J_kl = (B⁰_kl + B¹_kl) / 4 |
| bikvadratikus | K_kl = (B⁰_kl + B¹_kl) / 4 = J_kl |
| csatorna-aszimmetria | A_kl = (B⁰_kl − B¹_kl) / 4, az (s_k² s_l + s_k s_l²) tagon |
| kristálytér | Δ_k = γ_k (az elutasítás költsége; a tag −γ_k s_k² + állandó) |
| lineáris tér | nincs (h_k = 0) |

- Az aszimmetria nem helyi tér, hanem párcsatolás. A = 0 (λ = 0) esetén a csatornacsere (s → −s) szimmetria, és az optimum legalább 2-szeresen degenerált.
- Az aszimmetria skálája: B^j → B̄ + λ (B^j − B̄), B̄ = (B⁰+B¹)/2; λ = 1 az eredeti, λ = 0 csatornaszimmetrikus. λ ≤ 1 mellett az együtthatók nemnegatívak.
- **Ellenőrzés** (`beg_map.py`, `lekepezes_ellenorzes.json`): 24 példány, 27–2187 állapot, max |BEG − all_costs| = 5,7·10⁻¹⁴, max |J − K| = 0; a nyers `D.assign_cost` 30 véletlen állapoton is 0,0 eltérést ad.

## 2. A söprés felépítése

- **Tengelyek.**
  - γ: x = γ / Ī, ahol γ_k = x · Ī · G_k/20, G_k az eredeti [10, 30] egészek, Ī a példány átlagos összesített interferenciája (I_k = Σ_l csatornaátlag(B^j_kl), a `greedy_assign` „tot”-ja). A p-vel normálás azért kell, mert az átmenet p-vel tolódik. A projekt alap γ-ja x = 0,73 / 0,58 / 0,48 / 0,40 / 0,33 p = 4…8-ra (T0), vagyis p = 4-en az átmenetben, p ≥ 6-on mélyen az elutasítási tartományban van.
  - Aszimmetria: λ ∈ {0, 0,5, 1}.
  - p = 4–8, x: 12 érték 0,08–1,3.
- **Párosítás.** A β mag-onként rögzített (a `make_instance_v2`-ből, változatlanul), csak γ és λ változik, így a pontok közti különbségek párosított különbségek.
- **Példányszám: 60 / pont** (a kért 20 helyett; az első, 20 példányos futás pontbecslései ugyanabba az irányba mutattak, de a CI-k túl szélesek voltak). Magok: 5000–5059; SA-hangolás: 4000–4019; a példánykészlet: 100000 + 10000·p-től. A feladat javasolta 3000-es kezdés a `d2d_scale` 3000–3009 rámpaválasztó magjaival ütközne (a teszthalmaza 2000–2029, a v3 1000–1064), ezért 4000-től és 5000-től indultam.
- **Egyezés.** Mindenhol 1e-9 tolerancia (a nem egész β/γ miatt); az 1-opt a `d2d_scale.ls_table` szigorú javítási szabályával fut.
- **1-opt minimumok.** Két számot adok: „gyenge” (a projekt szabálya; az egyenlő költségű szomszédokból álló platók minden állapota minimum) és „szigorú” (minden szomszéd szigorúan drágább). A kalibrált közös γ-nál sok az egyenlőség, ott csak a szigorú szám a tiszta mérőszám. A kiosztás pontos potenciáljáték, ezért a szigorú minimumok a tiszta Nash-egyensúlyok.
- **SA.** Rögzített keret: 250 kiértékelés / futás (1 kezdő + 249 lépés), siker = a futás bármely meglátogatott állapota optimum; P(opt) / futás. A hőmérséklet T = f₀·S → f₁·S geometrikusan, S = a véletlen egylépéses költségváltozások átlagos nagysága, (f₀, f₁) p-nként külön magokon hangolva (`sa_cfg.json`). A régi 20 × 3000 lépéses SA nem alkalmas: mindent megold.
- **LR-QAOA.** A projekt rögzített rámpája (r = 4, 8, 12: (Δγ, Δβ) = (2,14; 0,22), (2,42; 0,185), (2,37; 0,175), a `results_scale/scale_m2.json`-ból), `d2d_scale.Sim`, ideális. A P(opt) mellett: **medencetömeg** h_r = az r-rétegű QAOA-minta valószínűsége, hogy a legjobb javításos 1-opt az optimumba jut (a QAOA + 1-opt hibrid sikere). A jelzett arányok h_r / (az optimum medencéje egyenletes kezdésből).
- **Triviális alapvonalak (egzakt):** egyenletes (n_opt / 3^p); elutasítás nélküli tipp; „p−1 véletlen elutasítás nélküli + 1 legjobb válasz” (a válaszadó párra átlagolva, döntetlen egyenletes); **elutasítás-tudatos** szabály (elutasít, ha γ_k < I_k/2, a többi véletlen csatorna); és egy **orákulumos** változat (ismeri az optimumbeli elutasítások számát, a legnagyobb I_k/γ_k párokat utasítja el). A „triv. max” az első négyből a legnagyobb (nem-orákulumos); az orákulumos külön oszlop.
- **Spektrális rés** (`nz_gap.py`): H(s) = (1−s) H_M + s H_C az érvényes (one-hot) altérben (3^p állapot), H_M = −Σ_regiszter Σ_él (XX+YY) (regiszterenként −2(J−I) a háromszögön, alapállapot: az egyenletes, regiszterenként −4), H_C = költség / `scale_of` (a QAOA normálása). Rés: s ≤ 0,9-en E₁−E₀; s ≥ 0,9-en E_n−E_{n−1} (n = az optimumok száma, így a degenerált optimum nem ad hamis nullát); λ = 0-nál a csatornacsere-szimmetrikus szektorban. Durva s-rács + finomítás, ritka `eigsh` / részleges `eigh`; p = 4–6: 20 példány, p = 7: 10 példány, 7 x-pont.

### Rampa-kontroll

A `scale_of` a γ-t is tartalmazza, ezért a rögzített rámpa effektív szöge x-szel változik. Kontrollként p = 5, r = 8 mellett három x-nél 10 külön példányon újraválasztottam a rámpát (`select_local_recentre`, ugyanaz a szabály):

#### T7. Rampa-kontroll (p = 5, r = 8): a rogzitett rampa vs a 10 kulon peldanyon ujravalasztott rampa; q8 atlag (60 peldany)
| x | rogzitett (dg, db) | ujravalasztott (dg, db) | q8 rogzitett | q8 ujravalasztott | kulonbseg [CI] |
|---|---|---|---|---|---|
| 0.2 | (2.42, 0.185) | (2.60, 0.147) | 13.0% | 12.6% | -0.4 [-0.7; -0.1] pont |
| 0.6 | (2.42, 0.185) | (2.52, 0.185) | 20.3% | 20.7% | +0.5 [+0.4; +0.5] pont |
| 1.0 | (2.42, 0.185) | (2.87, 0.223) | 18.2% | 20.7% | +2.4 [+2.0; +2.9] pont |

A rámpa elhangolódása legfeljebb 2,4 pontot visz el (a legnagyobb x-nél), a QAOA x-függésének kb. kétszeres változásához képest ez kicsi. A fő táblák a rögzített rámpát használják.

## 3. Söprési eredmények (λ = 1)

Az ábra: `abra_sopres.png` (p = 4–8, mind a hat mutató), `abra_modszerek.png` (módszerek és alapvonalak), `abra_aszimmetria.png`, `abra_res.png`.

![söprés](abra_sopres.png)

#### T1.6. p = 6 (18 qubit, 729 allapot), csatornaaszimmetria lam = 1; 20 peldany/pont (P(opt) ertekek atlagok)
| x | elutasitott arany | opt. elutasit (>=1) | n_opt (med) | 1-opt min. (gyenge, med) | szigoru min. (med) | optimum medencéje | SA | QAOA r=4 | r=8 | r=12 | medencetomeg r=12 | triv. max (nem-orak.) | informalt orakulum |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.08 | 62% | 100% | 2 | 26 | 26 | 24.1% | 78.9% | 3.5% | 8.0% | 11.9% | 28.0% | 0.3% | 27.7% |
| 0.2 | 41% | 100% | 1 | 10 | 10 | 31.9% | 67.5% | 2.3% | 6.8% | 13.1% | 35.5% | 0.2% | 9.3% |
| 0.3 | 32% | 100% | 1 | 19 | 19 | 27.1% | 70.7% | 3.9% | 11.6% | 20.3% | 36.7% | 0.2% | 6.3% |
| 0.4 | 26% | 98% | 1 | 14 | 12 | 29.8% | 73.6% | 5.3% | 14.6% | 23.1% | 39.2% | 0.4% | 5.3% |
| 0.5 | 19% | 87% | 1 | 10 | 8 | 31.8% | 75.8% | 5.2% | 14.5% | 21.9% | 39.8% | 1.2% | 4.3% |
| 0.6 | 12% | 63% | 1 | 11 | 8 | 30.8% | 76.5% | 5.1% | 12.1% | 18.5% | 39.2% | 2.2% | 3.7% |
| 0.8 | 2% | 13% | 1 | 12 | 11 | 25.5% | 75.2% | 5.4% | 10.8% | 16.5% | 32.0% | 3.6% | 2.3% |
| 1.0 | 0% | 2% | 1 | 15 | 13 | 21.5% | 77.5% | 5.5% | 10.6% | 15.7% | 27.5% | 3.8% | 2.0% |
| 1.3 | 0% | 0% | 1 | 15 | 13 | 21.6% | 80.9% | 5.3% | 9.9% | 14.1% | 26.7% | 4.0% | 2.0% |

#### T1.8. p = 8 (24 qubit, 6561 allapot), csatornaaszimmetria lam = 1; 20 peldany/pont (P(opt) ertekek atlagok)
| x | elutasitott arany | opt. elutasit (>=1) | n_opt (med) | 1-opt min. (gyenge, med) | szigoru min. (med) | optimum medencéje | SA | QAOA r=4 | r=8 | r=12 | medencetomeg r=12 | triv. max (nem-orak.) | informalt orakulum |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.08 | 68% | 100% | 2 | 28 | 28 | 24.2% | 46.4% | 1.5% | 3.4% | 4.4% | 25.9% | 0.0% | 20.3% |
| 0.2 | 49% | 100% | 1 | 56 | 54 | 14.2% | 40.0% | 0.7% | 3.2% | 6.5% | 20.0% | 0.0% | 4.4% |
| 0.3 | 35% | 100% | 1 | 22 | 17 | 23.9% | 49.9% | 0.9% | 4.6% | 9.4% | 28.9% | 0.0% | 2.8% |
| 0.4 | 27% | 100% | 1 | 28 | 27 | 18.1% | 46.0% | 1.3% | 5.6% | 10.5% | 24.1% | 0.0% | 1.8% |
| 0.5 | 21% | 98% | 1 | 30 | 25 | 18.5% | 46.3% | 1.3% | 5.2% | 9.5% | 24.5% | 0.1% | 1.2% |
| 0.6 | 16% | 87% | 1 | 24 | 20 | 20.9% | 48.1% | 1.3% | 4.6% | 8.1% | 25.3% | 0.4% | 1.0% |
| 0.8 | 4% | 30% | 1 | 31 | 26 | 17.1% | 44.7% | 1.3% | 3.2% | 5.5% | 20.7% | 0.9% | 0.6% |
| 1.0 | 0% | 0% | 1 | 43 | 38 | 11.7% | 45.2% | 1.4% | 3.2% | 5.5% | 15.4% | 1.0% | 0.5% |
| 1.3 | 0% | 0% | 1 | 46 | 40 | 11.2% | 47.4% | 1.4% | 3.0% | 4.7% | 14.4% | 1.0% | 0.5% |

(A többi p: `tablak.md`, T1.4–T1.7. Az „opt. elutasít” azon példányok aránya, amelyeken az optimum minden változata elutasít legalább egy párt.)

### Párosított különbségek az elutasítás nélküli (x = 1,3) referenciához

Pontok, ha nincs másként jelölve; átlag [95% bootstrap CI], 60 példány.

#### T3. Parositott kulonbsegek az elutasitas nelkuli referenciahoz (x = 1,3), lam = 1: atlag [95% bootstrap CI], 20 peldany
| p | x | elutasitott arany | log(szigoru min.) kulonbseg | medence (pont) | SA (pont) | QAOA r=12 (pont) | medencetomeg r=12 (pont) | QAOA-1opt: q12-medence (pont) |
|---|---|---|---|---|---|---|---|---|
| 4 | 0.2 | 38% | +0.45 [+0.37; +0.52] | +4.5 [-0.8; +9.5] | -1.0 [-1.7; -0.3] | -4.0 [-9.2; +1.3] | +9.2 [+2.3; +16.0] | -8.6 [-13.0; -4.0] |
| 4 | 0.4 | 18% | -0.22 [-0.32; -0.12] | +6.1 [+0.7; +11.1] | -1.6 [-2.0; -1.2] | -1.6 [-5.8; +2.8] | +8.6 [+3.4; +13.8] | -7.7 [-11.4; -3.9] |
| 4 | 0.6 | 5% | -0.15 [-0.23; -0.07] | +2.7 [-1.3; +6.5] | -0.8 [-1.1; -0.6] | -0.9 [-3.6; +2.0] | +4.8 [+1.4; +8.7] | -3.6 [-7.0; +0.0] |
| 4 | 0.8 | 1% | -0.02 [-0.05; +0.01] | +0.5 [-2.0; +2.6] | -0.3 [-0.6; -0.1] | +0.7 [-1.1; +2.1] | +1.6 [-0.3; +3.0] | +0.2 [-2.1; +2.4] |
| 5 | 0.2 | 38% | +0.64 [+0.50; +0.79] | -5.6 [-11.7; +0.6] | -9.5 [-11.7; -7.4] | +0.3 [-3.2; +3.8] | -1.8 [-8.8; +5.1] | +5.9 [+1.5; +10.2] |
| 5 | 0.4 | 20% | +1.01 [+0.88; +1.15] | -13.1 [-18.1; -8.4] | -9.0 [-11.0; -7.0] | +5.1 [+1.2; +9.2] | -7.4 [-12.6; -2.2] | +18.2 [+14.2; +22.4] |
| 5 | 0.6 | 13% | +0.70 [+0.57; +0.84] | -9.0 [-13.5; -4.9] | -5.7 [-7.4; -4.2] | +5.8 [+2.5; +9.2] | -5.1 [-10.0; -0.9] | +14.8 [+11.7; +18.2] |
| 5 | 0.8 | 3% | +0.34 [+0.24; +0.47] | -4.9 [-7.4; -2.7] | -3.1 [-4.4; -2.0] | +3.2 [+1.6; +4.7] | -2.7 [-5.5; -0.3] | +8.1 [+6.5; +9.7] |
| 6 | 0.2 | 41% | -0.40 [-0.56; -0.25] | +10.3 [+5.8; +15.2] | -13.4 [-17.5; -9.0] | -1.0 [-3.4; +1.6] | +8.8 [+4.1; +14.2] | -11.3 [-15.2; -7.6] |
| 6 | 0.4 | 26% | -0.20 [-0.37; -0.04] | +8.1 [+3.9; +12.7] | -7.3 [-10.8; -3.7] | +8.9 [+5.8; +12.4] | +12.4 [+7.9; +17.1] | +0.8 [-2.6; +3.8] |
| 6 | 0.6 | 12% | -0.50 [-0.65; -0.37] | +9.2 [+5.3; +13.2] | -4.4 [-7.7; -1.3] | +4.4 [+2.2; +6.6] | +12.5 [+8.0; +16.8] | -4.7 [-7.9; -1.9] |
| 6 | 0.8 | 2% | -0.21 [-0.30; -0.12] | +3.9 [+1.7; +6.5] | -5.8 [-7.8; -3.8] | +2.4 [+1.3; +3.6] | +5.3 [+2.8; +8.3] | -1.5 [-4.0; +0.8] |
| 7 | 0.2 | 44% | +1.43 [+1.23; +1.64] | -9.4 [-13.3; -5.3] | -16.2 [-21.1; -11.5] | +3.1 [+1.0; +5.5] | -5.7 [-10.1; -1.1] | +12.5 [+9.1; +15.8] |
| 7 | 0.4 | 25% | +0.58 [+0.40; +0.75] | -4.5 [-8.5; -0.2] | -11.2 [-15.6; -6.4] | +5.8 [+4.1; +7.6] | -2.2 [-6.2; +2.1] | +10.3 [+6.6; +14.0] |
| 7 | 0.6 | 12% | +0.91 [+0.78; +1.04] | -7.3 [-10.8; -3.3] | -9.4 [-13.8; -4.7] | +4.8 [+3.3; +6.4] | -4.1 [-8.0; +0.3] | +12.1 [+8.7; +15.5] |
| 7 | 0.8 | 5% | +0.54 [+0.40; +0.69] | -4.5 [-6.9; -2.1] | -5.7 [-9.3; -2.1] | +2.0 [+1.3; +2.7] | -3.3 [-5.7; -1.1] | +6.5 [+4.6; +8.5] |
| 8 | 0.2 | 49% | +0.23 [+0.07; +0.40] | +3.0 [+0.7; +5.3] | -7.4 [-11.7; -3.1] | +1.8 [+0.9; +2.8] | +5.5 [+2.9; +8.3] | -1.2 [-3.2; +0.7] |
| 8 | 0.4 | 27% | -0.43 [-0.58; -0.29] | +7.0 [+4.3; +9.7] | -1.4 [-5.8; +3.2] | +5.9 [+4.5; +7.3] | +9.7 [+6.6; +12.8] | -1.1 [-3.7; +1.1] |
| 8 | 0.6 | 16% | -0.67 [-0.86; -0.48] | +9.8 [+6.4; +13.3] | +0.7 [-4.2; +5.6] | +3.4 [+2.2; +4.8] | +10.8 [+7.2; +14.6] | -6.3 [-9.1; -3.7] |
| 8 | 0.8 | 4% | -0.43 [-0.56; -0.31] | +6.0 [+3.0; +9.2] | -2.7 [-6.6; +1.0] | +0.8 [+0.1; +1.7] | +6.2 [+3.1; +9.5] | -5.1 [-7.9; -2.6] |

### QAOA és a lokális keresés

Arányok (átlagok hányadosa): q12 / 1-opt = a LR-QAOA r = 12 P(opt)-ja per az 1-opt egyenletes kezdésű P(opt)-ja; a hibrid arány a medencetömeg per az 1-opt P(opt).

#### T4. QAOA es lokalis keresés kozti kulonbseg (lam = 1): P(opt)_QAOA(r) / P(opt)_1-opt, es a hibrid (QAOA+1-opt) / 1-opt aranya
| p | x | q12 / 1-opt | q12 / SA | hibrid/1-opt (medencetomeg r=4) | r=8 | r=12 |
|---|---|---|---|---|---|---|
| 4 | 0.2 | 0.77 | 0.33 | 1.01 | 1.10 | 1.24 |
| 4 | 0.4 | 0.80 | 0.36 | 0.99 | 1.08 | 1.18 |
| 4 | 0.8 | 0.98 | 0.38 | 0.95 | 1.05 | 1.17 |
| 4 | 1.3 | 0.97 | 0.37 | 0.98 | 1.06 | 1.14 |
| 5 | 0.2 | 0.61 | 0.26 | 1.04 | 1.17 | 1.23 |
| 5 | 0.4 | 0.92 | 0.32 | 1.06 | 1.21 | 1.35 |
| 5 | 0.8 | 0.67 | 0.28 | 1.02 | 1.09 | 1.18 |
| 5 | 1.3 | 0.52 | 0.23 | 1.02 | 1.06 | 1.11 |
| 6 | 0.2 | 0.41 | 0.19 | 1.04 | 1.11 | 1.11 |
| 6 | 0.4 | 0.77 | 0.31 | 1.05 | 1.20 | 1.31 |
| 6 | 0.8 | 0.65 | 0.22 | 1.04 | 1.14 | 1.25 |
| 6 | 1.3 | 0.65 | 0.17 | 1.07 | 1.16 | 1.23 |
| 7 | 0.2 | 0.55 | 0.21 | 1.12 | 1.29 | 1.35 |
| 7 | 0.4 | 0.55 | 0.24 | 1.02 | 1.12 | 1.22 |
| 7 | 0.8 | 0.40 | 0.15 | 1.03 | 1.09 | 1.17 |
| 7 | 1.3 | 0.26 | 0.11 | 1.04 | 1.06 | 1.10 |
| 8 | 0.2 | 0.46 | 0.16 | 1.13 | 1.30 | 1.41 |
| 8 | 0.4 | 0.58 | 0.23 | 1.04 | 1.19 | 1.33 |
| 8 | 0.8 | 0.32 | 0.12 | 1.04 | 1.13 | 1.21 |
| 8 | 1.3 | 0.42 | 0.10 | 1.11 | 1.22 | 1.29 |

- A LR-QAOA az 1-optot P(opt)-ban egyik pontban sem előzi meg (a legnagyobb arány 1,00, p = 4, x = 1,0), az SA-t még kevésbé (q12/SA 0,10–0,38).
- A hibrid (QAOA-minta + 1-opt) 1,1–1,4-szer annyi optimumot talál, mint az egyenletes kezdésű 1-opt, r = 12-n, szinte x-től függetlenül; r = 4-nél ≈ 1,0. A kutatási irányok jegyzete az `exp6_hardness.log`-ból hasonló 1,13–1,40-et idéz; a naplót nem nyitottam meg.
- Az arány szerkezete (a QAOA–1-opt rés szűkülése) páratlan p-nél a legerősebb, lásd fent.

### Az aszimmetria skálája

#### T2. A csatornaaszimmetria skalaja (lam) hatasa, p = 6 es 8; x = 0,3 / 0,6 / 1,0
| p | x | lam | elutasitott arany | n_opt (med) | szigoru min. (med) | optimum medencéje | SA | QAOA r=12 | medencetomeg r=12 |
|---|---|---|---|---|---|---|---|---|---|
| 6 | 0.3 | 0.0 | 34% | 2 | 20 | 35.1% | 87.0% | 27.1% | 45.6% |
| 6 | 0.3 | 0.5 | 34% | 1 | 19 | 23.1% | 65.7% | 16.8% | 30.2% |
| 6 | 0.3 | 1.0 | 32% | 1 | 19 | 27.1% | 70.7% | 20.3% | 36.7% |
| 6 | 0.6 | 0.0 | 13% | 2 | 10 | 48.0% | 93.4% | 24.6% | 52.6% |
| 6 | 0.6 | 0.5 | 12% | 1 | 10 | 26.9% | 70.7% | 14.2% | 31.7% |
| 6 | 0.6 | 1.0 | 12% | 1 | 8 | 30.8% | 76.5% | 18.5% | 39.2% |
| 6 | 1.0 | 0.0 | 0% | 2 | 16 | 31.8% | 93.5% | 21.4% | 35.5% |
| 6 | 1.0 | 0.5 | 0% | 1 | 15 | 19.0% | 73.7% | 12.6% | 22.4% |
| 6 | 1.0 | 1.0 | 0% | 1 | 13 | 21.5% | 77.5% | 15.7% | 27.5% |
| 8 | 0.3 | 0.0 | 36% | 2 | 18 | 38.3% | 67.6% | 13.4% | 43.0% |
| 8 | 0.3 | 0.5 | 35% | 1 | 19 | 22.3% | 43.5% | 7.5% | 26.3% |
| 8 | 0.3 | 1.0 | 35% | 1 | 17 | 23.9% | 49.9% | 9.4% | 28.9% |
| 8 | 0.6 | 0.0 | 15% | 2 | 22 | 30.0% | 61.9% | 9.5% | 31.8% |
| 8 | 0.6 | 0.5 | 16% | 1 | 23 | 17.8% | 40.2% | 5.7% | 19.8% |
| 8 | 0.6 | 1.0 | 16% | 1 | 20 | 20.9% | 48.1% | 8.1% | 25.3% |
| 8 | 1.0 | 0.0 | 0% | 2 | 44 | 16.2% | 58.8% | 6.6% | 18.0% |
| 8 | 1.0 | 0.5 | 0% | 1 | 43 | 9.2% | 36.5% | 3.9% | 11.0% |
| 8 | 1.0 | 1.0 | 0% | 1 | 38 | 11.7% | 45.2% | 5.5% | 15.4% |

λ = 0-nál az optimum 2-szeresen degenerált (a csatornacsere), ezért minden P(opt) magasabb. λ = 0,5 a legnehezebb (a szimmetriatörés a degeneráltságot megszünteti, de a tájkép kevésbé tagolt, mint λ = 1-nél). A hatás mérsékelt, és minden λ-nál ugyanaz az x-függés; a csatorna-aszimmetria nem hoz létre külön nehézségi csúcsot. (`abra_aszimmetria.png`)

## 4. A spektrális rés

#### T6. Legkisebb spektralis res a lineáris úton (érvényes altér, egzakt/ritka diagonalizálás), lam = 1; H_C = koltseg/scale_of
| p | x | elutasitott arany | gap_min (med) | belso res s<=0,9 (med) | gap_klasszikus = g(1) (med) | gap_min / gap_klasszikus (med) | s_min (med) | kozepso res, s in [0,2; 0,8] (med) | peldany |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.08 | 50% | 0.0054 | 0.441 | 0.0272 | 0.20 | 0.93 | 0.987 | 20 |
| 4 | 0.2 | 36% | 0.0702 | 0.335 | 0.1146 | 0.74 | 0.96 | 0.931 | 20 |
| 4 | 0.4 | 20% | 0.1125 | 0.254 | 0.1283 | 0.77 | 0.96 | 0.781 | 20 |
| 4 | 0.6 | 6% | 0.0790 | 0.265 | 0.0993 | 0.87 | 0.96 | 0.770 | 20 |
| 4 | 1.0 | 0% | 0.0638 | 0.284 | 0.0823 | 0.84 | 0.97 | 0.827 | 20 |
| 4 | 1.3 | 0% | 0.0498 | 0.307 | 0.0633 | 0.86 | 0.98 | 0.852 | 20 |
| 5 | 0.08 | 60% | 0.0074 | 0.461 | 0.0274 | 0.24 | 0.95 | 1.014 | 20 |
| 5 | 0.2 | 39% | 0.0534 | 0.371 | 0.0721 | 0.84 | 0.98 | 0.972 | 20 |
| 5 | 0.4 | 21% | 0.0854 | 0.280 | 0.0952 | 0.86 | 0.96 | 0.830 | 20 |
| 5 | 0.6 | 13% | 0.0624 | 0.287 | 0.0777 | 0.87 | 0.97 | 0.823 | 20 |
| 5 | 1.0 | 0% | 0.0427 | 0.320 | 0.0662 | 0.75 | 0.98 | 0.858 | 20 |
| 5 | 1.3 | 0% | 0.0323 | 0.338 | 0.0509 | 0.77 | 0.98 | 0.876 | 20 |
| 6 | 0.08 | 62% | 0.0090 | 0.477 | 0.0265 | 0.38 | 0.96 | 1.029 | 20 |
| 6 | 0.2 | 40% | 0.0305 | 0.404 | 0.0617 | 0.71 | 0.98 | 1.012 | 20 |
| 6 | 0.4 | 25% | 0.0584 | 0.311 | 0.1031 | 0.73 | 0.96 | 0.873 | 20 |
| 6 | 0.6 | 12% | 0.0419 | 0.315 | 0.0594 | 0.91 | 0.98 | 0.867 | 20 |
| 6 | 1.0 | 0% | 0.0391 | 0.344 | 0.0471 | 0.87 | 0.98 | 0.887 | 20 |
| 6 | 1.3 | 0% | 0.0336 | 0.359 | 0.0434 | 0.89 | 0.98 | 0.899 | 20 |
| 7 | 0.2 | 43% | 0.0199 | 0.438 | 0.0479 | 0.49 | 0.97 | 1.030 | 10 |
| 7 | 0.4 | 24% | 0.0427 | 0.330 | 0.0654 | 0.78 | 0.98 | 0.908 | 10 |
| 7 | 0.6 | 11% | 0.0380 | 0.317 | 0.0532 | 0.78 | 0.97 | 0.877 | 10 |
| 7 | 1.0 | 0% | 0.0306 | 0.343 | 0.0375 | 0.93 | 0.99 | 0.893 | 10 |

(λ-függés és Spearman-korrelációk: `tablak.md`, T6b, T6c.)

- **A legkisebb rés a pálya végén van** (s ≈ 0,96–0,99), a klasszikus költségrés/scale 0,7–0,9-szerese (x ≥ 0,2; kivétel p = 7, x = 0,2: 0,49). A belső rés (s ≤ 0,9) 0,25–0,48, a középső (s ∈ [0,2; 0,8]) mediánja 0,77–1,03: p ≤ 7-en a mediánokban **nincs szűk, elkerült keresztezés** a lineáris úton. A rés tehát lényegében a legjobb és a második legjobb kiosztás költségkülönbsége / scale, és p-vel szűkül (x = 1,3: 0,050 / 0,032 / 0,034 p = 4 / 5 / 6-on; p = 7, x = 1,0: 0,031).
- **Az elutasítás megjelenésénél (x ≈ 0,8–0,9) a rés nem szűkül**: p = 6-on 0,047 → 0,039 (x = 0,8 → 1,0) folytonos, kis csökkenés.
- **Nagyon mély elutasításnál (x = 0,08)** a rés az 1/4–1/5-ére esik (0,005–0,009): a két megtartott pár a két csatornán költségmentesen ül, sok közel egyenlő költségű kiosztással.
- A rés és a nehézség kapcsolata gyenge: a gap_min Spearman-korrelációja a q12-vel +0,30…+0,54, az 1-opt medencéjével −0,06…+0,19, az SA-val −0,29…+0,02, a szigorú minimumok számával −0,37…−0,09 (p = 4–6, minden x együtt, 240 pont).

## 5. Kvantilises változat

- **Szó szerinti kvantilis** (közös γ = az I_k összesített interferenciák q-kvantilise, q = 0,1…0,9): minden p-re és q-ra **0% elutasítás**: az összesített interferencia (a teljes kitettség) a véletlen csatornaválasztás várható értékének kétszerese, ezért a kvantilisei messze az elutasítási tartomány fölött vannak (T5a, `tablak.md`).
- **Kalibrált kvantilis:** a közös γ-t úgy állítottam, hogy az optimum a cél számú párt utasítsa el. Pontosan: az E_r (legolcsóbb interferencia r elutasítással) alsó konvex burkának megfelelő csúcsához tartozó γ-szakasz közepe, tehát a γ a mért elutasítási arányra van kalibrálva, nem a kvantilisre. A kvantilis-rang ebben a skálában nem informatív (a γ kisebb minden I_k-nál), ezért x_ekv = γ/Ī-t adok.
- Cél (db) = max(1, kerekítés(f·p)), legfeljebb p − 2; f = 0,1…0,5.

#### T5b. Kalibralt kozos gamma (az elutasitasi celra allitva a konvex burok szakaszanak kozepen); peldanyok: 60/pont
| p | cel arany | cel (db) | elert (db, atlag) | x_ekv = gamma/Ibar | n_opt (med) | szigoru min. (med) | medence | SA | QAOA r=12 | medencetomeg r=12 | triv. max | informalt orakulum |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.1 | 1 | 1.00 | 0.24 | 2 | 6 | 50.7% | 99.7% | 38.4% | 58.7% | 8.5% | 14.2% |
| 4 | 0.2 | 1 | 1.00 | 0.24 | 2 | 6 | 50.7% | 99.7% | 38.4% | 58.7% | 8.5% | 14.2% |
| 4 | 0.3 | 1 | 1.00 | 0.24 | 2 | 6 | 50.7% | 99.7% | 38.4% | 58.7% | 8.5% | 14.2% |
| 4 | 0.4 | 2 | 2.00 | 0.08 | 12 | 12 | 100.0% | 100.0% | 87.5% | 100.0% | 14.8% | 50.0% |
| 4 | 0.5 | 2 | 2.00 | 0.08 | 12 | 12 | 100.0% | 100.0% | 87.5% | 100.0% | 14.8% | 50.0% |
| 5 | 0.1 | 1 | 1.00 | 0.33 | 1 | 19 | 19.4% | 79.7% | 20.9% | 26.4% | 1.8% | 4.6% |
| 5 | 0.2 | 1 | 1.00 | 0.33 | 1 | 19 | 19.4% | 79.7% | 20.9% | 26.4% | 1.8% | 4.6% |
| 5 | 0.3 | 2 | 1.98 | 0.16 | 3 | 14 | 44.0% | 96.9% | 23.6% | 48.5% | 1.7% | 11.9% |
| 5 | 0.4 | 2 | 1.98 | 0.16 | 3 | 14 | 44.0% | 96.9% | 23.6% | 48.5% | 1.7% | 11.9% |
| 5 | 0.5 | 2 | 1.98 | 0.16 | 3 | 14 | 44.0% | 96.9% | 23.6% | 48.5% | 1.7% | 11.9% |
| 6 | 0.1 | 1 | 0.95 | 0.39 | 1 | 12 | 28.6% | 70.9% | 14.9% | 36.4% | 1.1% | 2.7% |
| 6 | 0.2 | 1 | 0.95 | 0.39 | 1 | 12 | 28.6% | 70.9% | 14.9% | 36.4% | 1.1% | 2.7% |
| 6 | 0.3 | 2 | 2.00 | 0.24 | 1 | 46 | 12.1% | 59.1% | 11.0% | 17.3% | 0.2% | 3.0% |
| 6 | 0.4 | 2 | 2.00 | 0.24 | 1 | 46 | 12.1% | 59.1% | 11.0% | 17.3% | 0.2% | 3.0% |
| 6 | 0.5 | 3 | 2.88 | 0.13 | 4 | 20 | 35.5% | 87.5% | 12.9% | 37.5% | 0.7% | 8.3% |
| 7 | 0.1 | 1 | 1.00 | 0.41 | 1 | 48 | 12.0% | 45.2% | 10.6% | 17.6% | 0.4% | 1.4% |
| 7 | 0.2 | 1 | 1.00 | 0.41 | 1 | 48 | 12.0% | 45.2% | 10.6% | 17.6% | 0.4% | 1.4% |
| 7 | 0.3 | 2 | 1.92 | 0.30 | 1 | 27 | 18.6% | 49.8% | 6.2% | 22.7% | 0.1% | 1.6% |
| 7 | 0.4 | 3 | 3.00 | 0.19 | 2 | 88 | 9.8% | 45.5% | 6.1% | 13.0% | 0.1% | 2.3% |
| 7 | 0.5 | 4 | 3.85 | 0.11 | 5 | 32 | 33.7% | 77.1% | 8.4% | 34.8% | 0.3% | 8.1% |
| 8 | 0.1 | 1 | 0.93 | 0.44 | 1 | 25 | 19.9% | 43.6% | 6.0% | 24.8% | 0.2% | 0.7% |
| 8 | 0.2 | 2 | 2.00 | 0.33 | 1 | 160 | 6.0% | 27.5% | 4.0% | 9.3% | 0.0% | 0.8% |
| 8 | 0.3 | 2 | 2.00 | 0.33 | 1 | 160 | 6.0% | 27.5% | 4.0% | 9.3% | 0.0% | 0.8% |
| 8 | 0.4 | 3 | 2.98 | 0.24 | 1 | 54 | 16.7% | 34.5% | 2.5% | 19.9% | 0.0% | 1.3% |
| 8 | 0.5 | 4 | 4.00 | 0.15 | 2 | 152 | 6.6% | 31.9% | 2.9% | 9.0% | 0.0% | 2.1% |

- p = 4-en 2 elutasított pár (a p − 2 plafon) triviális: a két megtartott pár külön csatornán 0 költséggel ül, az optimum 12-szeresen degenerált, 100% medence. Ezért a generátor T(p)-ben legfeljebb p − 3-at használ.
- **Közel azonos elutasítás-számnál a kalibrált közös γ sokkal nehezebb a heterogén γ_k-nál** (p = 8, 2 pár vs a heterogén x = 0,3, átlag 2,8 pár): medence 6,0% (vs 23,9%), szigorú minimumok 160 (vs 17), SA 27,5% (vs 49,9%), QAOA r = 12 4,0% (vs 9,4%). [Hipotézis, nem tesztelt: közös γ mellett az elutasított pár cseréje költségsemleges, és egylépéses mozgással nem járható, mert a közbülső állapot γ-nyi gátat jelent.]

## 6. Ítélet a nehézségi csúcsról

| kérdés | válasz (p ≤ 8, 60 példány/pont) |
|---|---|
| Van-e fázisátmenet-szerű csúcs? | Nincs. Folytonos átmenet x ≈ 0,9 → 0,1 között. |
| Ahol az elutasítás 0-ról nőni kezd (x ≈ 0,8–0,9): nő-e az egyensúlyok száma? | Páros p (6, 8): enyhén csökken (log-különbség −0,2…−0,4 x = 0,8-nál; p = 4: 0); páratlan p: nő (+0,3…+0,5). Nincs ugrás. |
| Csökken-e az 1-opt és az SA sikere? | Páros p: az 1-opt sikere nő; páratlan p: csökken. Az SA mindkét esetben mérsékelten csökken (−3…−6 pont x = 0,8-nál; egyes pontokban a CI tartalmazza a 0-t). |
| Szűkül-e a rés? | Nem; a rés a klasszikus költségréssel együtt mozog, és x = 0,08 alatt szűkül a degeneráltság miatt. |
| Hol nyílik/szűkül a QAOA–lokális keresés különbség? | Páratlan p-n szűkül az elutasítás-gazdag tartományban (q12/1-opt 0,52 → 0,92 p = 5-ön; 0,26 → 0,57 p = 7-en). Páros p-n nincs rendszeres változás. A QAOA sehol sem előzi meg az 1-optot. |
| Nehéz-e az elutasítás nélküli oldal? | Páros p-n igen: az 1-opt medencéje p = 8-on 24% (x = 0,3) → 11% (x = 1,3), a QAOA 9,4 → 4,7%. A legnehezebb pont tehát az elutasítás megszűnésénél van, nem az elutasítás megjelenésénél. |

Nem magyarázott maradék: p = 7-en és 8-on x = 0,2-nél a szigorú minimumok mediánja kiugrik (29 / 54 a szomszédos pontok 12–19-éhez képest), 60 példánnyal is. Lehet két elutasítás-szám közti verseny, nem vizsgáltam. A „csúcs” szó ezt a keskeny kiugrást sem fedi: egyetlen x-pont, p-ként más viselkedéssel.

## 7. Új példánycsalád ajánlása

**Melyik tartomány ad olyan példányokat, ahol (a) az elutasítás számít, (b) a triviális alapvonalak gyengék, (c) az 1-opt nem triviális, (d) a méret szimulálható?**

- **Heterogén γ_k, p = 6–8:** x ≈ 0,2–0,4. Az optimum minden példányon elutasít, p = 8-on az optimum a párok 27–49%-át utasítja el; triviális alapvonal ≈ 0 (p = 6: 0,2–0,4%; p = 8: 0,0%), az 1-opt medencéje 14–32%, QAOA r = 12 6,5–23%. Ez egyszerű, de az 1-opt még elég erős.
- **Kalibrált közös γ (ajánlott):** az elutasítás-szám pontosan megadható, a példányok nehezebbek, a méret p = 12-ig szimulálható (a `d2d_scale.Sim` 3^12 amplitúdón fut, ez a készlet 30 példányára r = 4, 8, 12 rétegre néhány perc).
- **Nem ajánlott:** p = 4 (12 qubit): az elutasítás ott x < 0,3-nál számít, de az SA 99,5%, az elutasítás-tudatos triviális alapvonal és a „p−1 véletlen + 1 legjobb válasz” együtt legfeljebb 6,25%. Az első hardveres méretnek p = 6 (18 qubit) javasolható: triviális max 0,27%, orákulumos 3,1%, QAOA r = 12 10,1%, 1-opt 10,3%. Hogy a hardver ezen a méreten mit ad, nem tudom: hardvert nem hívtam, a CZ-számot nem számoltam (a p = 4-es 393 CZ-hez képest nagyságrendileg másfélszeres [becslés, nem számolt]).

### A példánykészlet (`peldanykeszlet/`)

- `nehezseg_gen.py`: önálló (numpy), determinisztikus. A β a `make_instance_v2`-vel bitre egyezik (az önteszt 4 mérettel ellenőrzi). `generate(p, index)`.
- **Szűrő** (jelöltek a seedek növekvő sorrendjében, 100000 + 10000·p-től): (F1) az optimum legfeljebb 2-szeresen degenerált és minden optimum pontosan T(p) párt utasít el; (F2) elutasítás nélküli tipp = 0, „p−1 véletlen + 1 legjobb válasz” ≤ 10%, az elutasítás-tudatos szabály ≤ 5%; (F3) legalább 3 szigorú 1-opt minimum és az optimum medencéje egyenletes kezdésből ≤ 50%.
- **Elfogadási arány** (T8): p = 4: 30/49, 6: 30/38, 8: 30/32, 10: 30/41, 12: 30/39. A szűrő tehát enyhe; a nehézséget nem a szűrő, hanem a kalibrált közös γ adja.
- Formátum: egy JSON példányonként (`d2d_pNN_iMM.json`): p, m, qubits, β[k][l][j], γ, optimum, n_optimal, optimal_assignments (legfeljebb 20; a kódolás: 0..m−1 csatorna, m = elutasított), rejected_in_optimum, generator (modul, seed, index, célszám, közös γ), difficulty (elutasított arány, gyenge/szigorú minimumok, medencék, SA, LR-QAOA P(opt) és medencetömeg r = 4, 8, 12, alapvonalak). Az `index.json` az összes példány mutatóit tartalmazza.
- **Független ellenőrzés** (`verify_set.py`, `keszlet_ellenorzes.json`): mind a 150 példányon 0 hiba: a tárolt optimum és kiosztásai a projekt `assign_cost`-jával 0,0 eltérés; az optimum és a degeneráltság nyers `all_costs`-szal egyezik (p = 12-ig); az elutasítás-szám egyezik; a β a `make_instance_v2`-vel 0,0 eltérés; újragenerálás a seedből azonos; a `generate(p, index)` az első és utolsó példányon a fájlok sorrendjét adja.

#### T8. A peldanykeszlet (nehezseg_gen, kalibralt kozos gamma, T(p) elutasitas) mutatoi: p-nkent 30 peldany; atlag, ahol nincs jelolve
| p | qubit | elfogadas (elfogadott/jelolt) | elutasitott par | n_opt (med) | szigoru min. (med) | optimum medencéje | SA | QAOA r=4 | r=8 | r=12 | medencetomeg r=12 / medence | uniform 1/3^p | triv. max (nem-orak.) | informalt orakulum |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 12 | 30/49 (61%) | 1 | 2 | 6 | 38.5% | 99.5% | 13.11% | 23.48% | 34.58% | 1.28 | 1.2346% | 6.25% (max) | 12.08% |
| 6 | 18 | 30/38 (79%) | 2 | 1 | 48 | 10.3% | 53.5% | 2.03% | 5.64% | 10.14% | 1.49 | 0.1372% | 0.27% (max) | 3.12% |
| 8 | 24 | 30/32 (94%) | 2 | 1 | 138 | 5.1% | 24.0% | 0.40% | 1.60% | 3.34% | 1.52 | 0.0152% | 0.03% (max) | 0.57% |
| 10 | 30 | 30/41 (73%) | 3 | 1 | 148 | 10.7% | 23.5% | 0.05% | 0.27% | 0.68% | 1.22 | 0.0017% | 0.00% (max) | 0.21% |
| 12 | 36 | 30/39 (77%) | 4 | 1 | 2426 | 1.8% | 5.5% | 0.01% | 0.06% | 0.19% | 1.44 | 0.0002% | 0.00% (max) | 0.04% |

(Az „elutasított pár” és az alapvonalak a T8 szerint. Az uniform oszlop 1/3^p. A „triv. max” az egyes példányokon vett legnagyobb nem-orákulumos alapvonal maximuma a 30 közül.)

- p = 6–12-n a LR-QAOA ideális P(opt)-ja 10,1% → 0,19% (r = 12), az egyenletes 1/3^p-nél 74-szer (p = 6) … 1000-szer (p = 12) nagyobb. Az 1-opt medencéje 10,3% → 1,8%, vagyis a QAOA–1-opt arány p-vel romlik (≈ 1,0 → 0,1), a hibrid / 1-opt viszont 1,2–1,5 marad.
- Az SA p = 12-n is 5,5% / futás (250 kiértékelés), vagyis a család mérete és nehézsége mellett a klasszikus alapvonal nem triviális.

## 8. Korlátok

- Csak ideális szimuláció, egy rögzített rámpa (a projekt p = 4-en, alap γ-n választott rámpája); az újraválasztás hatását csak p = 5, r = 8 mellett mértem. r ≤ 12.
- A söprés p ≤ 8, 60 példány/pont; a rés p ≤ 7 (p = 7: 10 példány, 7 x-pont), λ-metszetek p ≤ 6. A p = 9–12 csak a generált készleten szerepel.
- A páros/páratlan p szerkezet és a x = 0,2-nél látott kiugrás magyarázat nélküli; kis p-n kis példányszám mellett (60) is előfordulhat, hogy a CI-k alulbecsülik a példányosztály-szórást (rögzített példányok, párosított bootstrap).
- A P(opt) „bármely optimum” a degenerált (λ = 0, p = 4) esetekben; a degeneráltság hatása a λ-táblában látszik.
- SA: egy keret (250) és az SA-hangolás a söprés tengelyén kívül választott magokon, x ∈ {0,2…0,8}, λ = 1-re; a kalibrált családra külön hangolva (p-nként 12 példány).
- A „triviális alapvonal” a nem-orákulumos négy; az orákulumos (az elutasítás-szám ismerete) p = 4-en 12%, p = 6-on 3,1%: erős, ha valaki tudja az elutasítások számát.
- A rés normálása (cost / `scale_of`) függ a γ-tól; abszolút értékei nem hasonlíthatók a más normálású irodalmi értékekhez. A gap_min lényegében a klasszikus költségrés, nem a „kvantum-elkerült keresztezés” mértéke.
- Az 1-opt minimum-számok gyenge/szigorú különbsége nagy a kalibrált családban; a táblák a szigorút használják.
- Nem hívtam hardvert vagy kvantumplatformot, nem nyúltam hitelesítő adathoz, nem commitoltam; meglévő projektfájlt nem módosítottam.
- Erőforrás: 2 szál (OMP_NUM_THREADS = 2), alacsony prioritás; a teljes söprés + készlet + rés kb. 1–1,5 óra falióra (az újrafuttatásokkal együtt), a 3 órás keretnél jóval kevesebb, ezért semmit nem hagytam el a kért p = 4–8 söprésből. Elhagytam: λ > 1, p > 8 söprés, a rés p = 7-re teljes rácson, a rámpa újraválasztása a teljes rácson.

## 9. Fájlok

| fájl | tartalom |
|---|---|
| `beg_map.py`, `lekepezes_ellenorzes.json` | leképezés és ellenőrzés |
| `nz_common.py` | közös mérőeszközök (példányok, alapvonalak, 1-opt, SA, QAOA-mutatók) |
| `nz_prescan.py`, `prescan.json` | elő-szkennelés (az x-rács kitűzése) |
| `nz_sweep.py` | söprés (tune, main, quant, ramp); `sweep_main.json`, `sweep_quant.json`, `ramp_kontroll.json`, `sa_cfg.json`, `sweep.log` |
| `nz_gap.py`, `nz_gap_run.py`, `sweep_gap.json` | spektrális rés |
| `nz_report.py`, `tablak.md`, `stats.json`, `abra_*.png` | táblák, ábrák |
| `nehezseg_gen.py`, `build_set.py`, `verify_set.py` | generátor, készlet építése, független ellenőrzés |
| `peldanykeszlet/` | 150 példány + `index.json`; `keszlet_ellenorzes.json` |
| `sweep_main_20.json` stb. | az első, 20 példányos futás (ellenőrzéshez) |
