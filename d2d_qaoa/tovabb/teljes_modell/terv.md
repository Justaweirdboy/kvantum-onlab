# Teljes (cellás) modell: előregisztrált terv

2026-11-30. A fő futások előtt rögzítve; SHA-256 a `terv.sha256` fájlban. Ami ezután változik, a `terv_kieg.md`-be kerül (szintén hash-elve), még mielőtt az érintett eredményt megnézném. Hardver, `QiskitRuntimeService`, hitelesítő adat nincs; commit nincs; csak ebbe a mappába írok.

## 1. Kérdés

A kiinduló cikk teljes modelljén (n hagyományos felhasználó, m csatorna, p D2D-pár; α-, β-, γ-tag, két kényszercsalád) nagyobb-e a kényszermegőrző (KM) QAOA nyers P(opt)-előnye a büntetőtagossal szemben, mint a lecsupaszított modellen (csak párok, β, γ), azonos qubitszám és mélység mellett? Ideális statevectorral; zajos M1 csak a legkisebb méreten.

## 2. Modell, felírások, qubitsorrend (m = 2)

Költség (a cikk 2. fejezete): C = Σ α_{i,k,j} x_{i,j} y_{k,j} + Σ_{k≠ℓ} β_{k,ℓ,j} y_{k,j} y_{ℓ,j} + Σ γ_k z_k; kényszerek: Σ_j x_{i,j} = 1 (1), z_k + Σ_j y_{k,j} = 1 (2). Hagyományos–hagyományos tag nincs. Érvényes hozzárendelések száma n_feas = m^n (m+1)^p.

- **(a) KM one-hot.** Qubitek: x_{i,j} → i·m + j; y_{k,j} → n·m + k(m+1) + j, z_k → n·m + k(m+1) + m. Kezdés: regiszterenként W (a felhasználóé (|10⟩+|01⟩)/√2). Költségréteg exp(−iγC/s_a), s_a = a csak-költség one-hot QUBO Ising-alakjának legnagyobb |együtthatója| (mint `CP3.scale`). Keverő (v3-konvenció): regiszterenként sorozatos XY-gyűrű, élenként exp(+iβ(XX+YY)); a felhasználói regiszterben egy él (`D.ring_edges(2)`), a páréban 3.
- **(b) Büntetőtagos one-hot.** Ugyanezek a qubitek, |+⟩^N, H = C + λ₁ Σ_i (Σ_j x_{i,j} − 1)² + λ₂ Σ_k (z_k + Σ_j y_{k,j} − 1)², skála s_b a büntetett Ising-alakból, keverő rx(−2β) minden qubiten.
- **(c) KM bináris.** Felhasználó i → qubit i (0 = 0. csatorna, 1 = 1. csatorna; érvénytelen kódszó nincs). Pár k → qubitek n+2k (a), n+2k+1 (b), `bin` kód: ch0 = (1,0), ch1 = (0,1), elutasítás = (0,0), tiltott (1,1). Kezdés: felhasználói qubit |+⟩, pár `enc8.init_uniform3`. Keverő: felhasználói qubit rx(−4β) = exp(+i2βX) (a 2 qubites XY-él képe), pár: a 3 szintű KM-keverő (`enc8.mixer4`, ugyanaz a 3×3 mátrix, mint (a) pár-regiszteréé). Költség s_a skálával. Így (c) ideálisan pontosan (a)-val azonos (validálom); a KM-kar ideálisan közös, a két kódolás csak a büntetőtagos karban és a zajban tér el.
- **(d) Büntetőtagos bináris.** (c) qubitjei, |+⟩^N, H = C_bin + λ Σ_k a_k b_k (a felhasználói qubitnek nincs kényszere), skála s_d, rx(−2β) minden qubiten.

Qubitszámok:

| modell | (n, p) | one-hot (a, b) | bináris (c, d) | n_feas |
|---|---|---|---|---|
| T(2,3) | (2, 3) | 13 | 8 | 108 |
| T(2,4) | (2, 4) | 16 | 10 | 324 |
| T(4,4) | (4, 4) | 20 | 12 | 1296 |
| L(4) | (0, 4) | 12 | 8 | 81 |
| L(5) | (0, 5) | 15 | 10 | 243 |
| L(6) | (0, 6) | 18 (nem fut) | 12 | 729 |

A lecsupaszított L(p) = a teljes modell n = 0-val (ugyanaz a generátor, szűrő, hangolás).

## 3. Generátor és feltevések

- **Párok:** `d2d_v2.make_instance_v2(p, 2, seed)` változatlanul (pozíció, P, Rayleigh-fading, γ ∈ {10..30}), az `rng([seed, p, m, 2])` folyammal.
- **Hagyományos felhasználók (feltevés, a cikk nem adja meg):** külön folyam, `rng([seed, n, p, m, 3])`: pozíció egyenletes az 500 × 500-as négyzetben, P_i ~ U(1, 10), két független Rayleigh(1)-fading csatornánként és irányonként (i→k és k→i), levágás mint a v2-ben. A pár egy pont (mint a v2-ben), d_{i,k} a felhasználó és a pár távolsága.
- **α (feltevés):** α_{i,k,j} = q(P_i f²_{i→k,j} / d^3,5) + q(P_k f²_{k→i,j} / d^3,5), vagyis a kölcsönös interferencia két irányának szintje, ugyanúgy, ahogy a β-tag a pár–pár költséget a rendezett (k, ℓ) és (ℓ, k) összegével adja. Indok: a két tag így azonos alapon áll (egy-egy irány 1–8, együtt 2–16).
- **Kvantálás:** q(·) a v2 szabálya (log10, min–max, kerekítés 1..8), de a min–max a példány **összes** irányított nyers interferenciaértékén (β és α két iránya) közösen. n = 0-nál ez pontosan a v2.
- **Szűrő és felosztás (mint a v3):** seed 1000-től sorban; megtartva, ha a mohó nem optimális és p_rand = n_opt / n_feas ≤ 0,02; az első 10 megtartott kiválasztó, a következő 30 teszt. A mohó: az összes szereplő (felhasználó és pár) a teljes interferenciája szerint csökkenő sorrendben (stabil rendezés, előbb a párok, aztán a felhasználók index szerint), mindegyik a legolcsóbb opcióját veszi a már elhelyezettekhez képest; n = 0-nál pontosan `D.greedy_assign`. Legfeljebb 20 000 seed.
- **Átláthatóság:** n = 0-val az L(4), L(5), L(6) a v3 (4,2), (5,2), (6,2) példányai (validálom). Ezekre korábbi eredmények ismertek (`results_v3`, `kodolas_8q/ramps8_eval.json`: L(4) bináris r = 3: KM 14,53%, büntetőtagos 6,84%). Az időmérő pilotok seedjei ≥ 90 000, a fő példányokkal nem fednek át.

## 4. Mélység és hangolás

- Lineáris rámpa (a projekté): γ_l = Δγ (l − ½)/r, β_l = Δβ (1 − (l − ½)/r), r = 1..6.
- **Energiaszabály:** (Δγ, Δβ) a 10 kiválasztó példányon az átlagos ⟨H⟩/⟨H⟩_W minimuma (H a büntetőtaggal együtt; ⟨H⟩_W az érvényes hozzárendelések átlagköltsége). Az optimumot nem használja.
- **λ-szabály (mint v3/ramps8 „nyers”):** minden λ-ra (λ-párra) és r-re a rámpa az energiaszabályból, majd a λ a kiválasztó példányok átlagos nyers P(opt)-ja szerint (a büntetőtagosnak kedvező, mert az optimumot használja).
- **Rámpakeresés, kódolásonként azonos a teljes és a lecsupaszított oldalon:**
  - KM (a = c), minden méret: `V3.select_ramp_full(…, 'cp_seq', r)` (teljes rács 0,05 × 0,025, automatikus kiterjesztés, 5× finomítás).
  - (d), minden méret (8–12 qubit): `V3.select_ramp_full(…, 'pen', r)` (0,1 × 0,05).
  - (b), minden méret: „c2f-ext”: durva rács 0,2 × 0,1 (Δγ ∈ [0,2; 4], Δβ ∈ [0,1; 1,0]), a `select_ramp_full` kiterjesztési szabályával (ha a durva optimum a felső széltől 15%-on belül: Δγ ≤ 12-ig, Δβ ≤ π/2-ig bővít), majd két helyi finomítás (7 × 7, 0,05 × 0,025; 5 × 5, 0,01 × 0,005). Az L(4)-en összevetem a teljes ráccsal (V6, csak közlöm).
- **λ-rácsok (a teljes és a lecsupaszított oldalon ugyanaz):**
  - (d): λ = f·γmax, f ∈ {0,5; 0,75; 1; γmax+1; 1,25; 1,5; 2; 2,5; 3; 4} (`enc8.LAM_FACTORS`).
  - (b): λ₂ = f₂·γmax, λ₁ = f₁·A, ahol A = max_{i,j} Σ_k α_{i,k,j} (egy felhasználó legnagyobb α-költsége egy csatornán; λ₁ > A mellett (1) pontos). f₁, f₂ ∈ {0,25; 0,5; 0,75; 1; 1,5}, teljes 5 × 5 rács. L(p)-n csak λ₂ (ugyanez az f₂-rács).
  - **Kiterjesztés:** ha a nyertes a rács szélén van, abban az irányban a következő érték (lefelé felezés: 0,125, 0,0625…; felfelé (b): 2, 3, 4; (d): 6, 8) az egész sorral/oszloppal kiértékelve, amíg belső nem lesz (irányonként legfeljebb 3 lépés; ha így is szélen marad, jelzem).

## 5. Méretek, protokoll és szűkítések (az időmérés alapján előre rögzítve)

Mérés terhelt gépen (másik session fut): büntetőtagos statevector rétegenként és ütemtervenként 13 q: 1,8 ms, 16 q: 8,5 ms, 20 q: 171 ms.

| kar | méretek | protokoll |
|---|---|---|
| KM (a = c) | mind a hat | teljes |
| (d) | T(2,3), T(2,4), T(4,4), L(4), L(5), L(6) | teljes |
| (b) | L(4) 12q, L(5) 15q, T(2,3) 13q | teljes |
| (b) | T(2,4) 16q | **szűkített, leíró:** λ helyi rácskeresés a T(2,3) azonos r-hez tartozó nyerteséből: 3 × 3 szomszédság, a legjobbra áthelyezve, amíg belső (legfeljebb 3 áthelyezés); c2f-ext rámpa, 10 kiválasztó példány |
| (b) | T(4,4) 20q | **szűkített, leíró:** λ rögzítve a T(2,4) nyerteséből (r-enként); rámpa csak helyi finomítás a T(2,4) rámpája körül (7 × 7, 0,1 × 0,05, majd 5 × 5, 0,025 × 0,0125), 5 kiválasztó példány; 30 tesztpéldány |
| (b) | L(6) 18q | nem fut (költség) |

Futási sorrend: validáció → példányok + klasszikus → KM → (d) → (b) L(4), T(2,3), L(5) → (b) 16q → (b) 20q → zajos M1. Egy futás ≤ 2–3 óra; ha nem fér bele, fordított sorrendben hagyom el (20q, 16q, …), és leírom.

## 6. Mérőszámok és döntés

P_X,i(r): az X kar nyers P(opt)-ja (egy érvényes optimális bitsztring mérésének valószínűsége) az i. tesztpéldányon, r mélységen. r = 0 sor: P_KM = n_opt/n_feas, P_pen = n_opt/2^q, a hányados 2^q/n_feas (tisztán kombinatorikus).

ℓ_i(r) = ln(P_KM,i(r) / P_pen,i(r)), a KM és a büntetőtagos ugyanazon a példányon párosítva.

**Elsődleges, kódolásonként külön ítélet (nem vonom össze):**
Δ = (1/6) Σ_{r=1..6} [ ℓ̄_T(r) − ℓ̄_L(r) ], ρ = e^Δ (a mértani átlagos KM/pen-arányok aránya). 95% percentilis bootstrap, 10 000 újramintavétel, a két példányhalmaz függetlenül, egy példány összes mélysége együtt, seed 12345.

- **D1 (bináris, c vs d; pontosan azonos qubitszám):** T(2,3)↔L(4) (8q), T(2,4)↔L(5) (10q), T(4,4)↔L(6) (12q).
- **D2 (one-hot, a vs b):** T(2,3) (13q) a közrefogó L(4) (12q) és L(5) (15q) qubitszám szerinti lineáris interpolációja ellen: ℓ̄_L(13q, r) = ⅔ ℓ̄_L(4)(r) + ⅓ ℓ̄_L(5)(r).
- **Ítélet összehasonlításonként:** NAGYOBB, ha ρ alsó határa > 1; KISEBB, ha a felső < 1; különben NEM DÖNTHETŐ. Mellé a nagyság: „lényeges”, ha ρ ≥ 1,25 vagy ≤ 0,8.
- **Kódolás szintjén:** D1: NAGYOBB, ha legalább 2 a 3-ból NAGYOBB és egy sem KISEBB; KISEBB fordítva; különben VEGYES. D2 = a T(2,3) ítélete.

**Másodlagos (előre rögzítve, leíró):**
- S1 kombinatorikusan normált: ℓ*_i(r) = ℓ_i(r) − ln(2^q/n_feas); Δ*, ρ*, ugyanazok a címkék. Ez a „számolás feletti” dinamikus rész. (Bináris 8q-n a kombinatorikus arány T(2,3): 2,37, L(4): 3,16, vagyis a teljes modell itt eleve hátrányból indul.)
- S2 az átlagos P(opt) aránya (a projekt fő számainak definíciója: 3,2–5,9×, 1,3×): R(r) = mean P_KM / mean P_pen méretenként, és ugyanígy ρ_átl, bootstrap CI-vel.
- S3 utószűrt P(opt | érvényes) aránya, érvényes arány.
- S4 mélységenkénti táblák (ℓ̄, Δ_r), a választott λ és rámpa, belső-e.
- S5 „levetkőztetett” példányok: a T(2,4) és T(4,4) tesztpéldányai a felhasználók nélkül (p = 4, ugyanazok a β, γ), az L(4) hangolásával, példányonként párosítva (ℓ_T − ℓ_D), mindkét kódolásban.
- S6 a one-hot 16q és 20q (szűkített) a legközelebbi L(5) ellen és az L(4)→L(5) trend mellett.

## 7. Klasszikus mérce (tesztpéldányonként)

Kimerítő keresés (optimum, n_opt; n_feas ≤ 1296, ILP nem kell); egyenletes érvényes tipp n_opt/n_feas; mohó és mohó + 1-opt; 1-opt véletlen kezdésből, pontosan az összes érvényes kezdésre átlagolva (lépés: egy szereplő opciójának cseréje, legjobb javító lépés, mint `V.local_search`); SA 20 újraindítás × 3000 lépés (mint `V.simulated_annealing`, T0 = γmax, T1 = 0,1; lépés: egy véletlen szereplő másik opciója), újraindításonkénti találati arány.

## 8. Zajos M1 (csak a legkisebb méret)

- T(2,3) bináris (8 logikai qubit) és L(4) bináris (8q), ugyanazon a csővezetéken: a rögzített 12 qubites gyűrű (`results_v3/hw_layout.json`), M1 (`hullam2/aer_ablacio/fit_M1.json`, Q1-kalibráció + SPAM, a `noisy8` központi változata), twirl és DD nélkül. A one-hot 13q nem fér a 12 qubites csővezetékbe.
- Elrendezés: `V3.choose_layout` egy kiválasztó példány r = 2 áramkörén, családonként és modellenként; fordítás `V3.transpile_pinned_all` (level 3, seed 0..9, a legkevesebb CZ). A `kodolas_8q` írófüggvényeit (isa8.get, noisy8.run, hwcost8) nem hívom; csak a tiszta függvényeit (local_ops, sim_m1, marginal, m1_params, cal), a gyorsítótár ebben a mappában.
- Karok: c r ∈ {2, 3, 4}, d r ∈ {2, 4, 6}, az ideálisan választott rámpával és λ-val. A zajos mélységet karonként a 10 kiválasztó példány átlagos M1 nyers P(opt)-ja választja; a 30 tesztpéldányon a választott mélység fut (és c r = 3, a hardveres horgony, ha nem az a választott).
- Mérőszámok: Δ_zaj = átlag (P_c − P_d) párosítva, 95% CI; az átlagok aránya; ρ_zaj (T vs L, mint az elsődlegesnél, a választott mélységeken).
- **„Érdemi KM-előny” küszöbe a hardverpróba vázlatához:** a T(2,3)-on M1 szerint Δ_zaj ≥ +1,0 pont, a 95% CI alsó határa > 0, és az átlagok aránya ≥ 1,2. Ha teljesül: legfeljebb kb. 20 s-os próba vázlata (lövésszám, erő); csak terv, nem csomag, nem küldöm be.

## 9. Validációs kapu (a fő futások előtt; ha bukik, javítom és a kiegészítésben rögzítem)

- V1: n = 0-val a generátor és a szűrő a `results_v3/instances.json` (4,2), (5,2), (6,2) példányait adja (seedek szerepenként, β, γ azonos).
- V2: n = 0-val a KM-szimulátor ≡ `V3.CP3`, a (b) ≡ `V3.Pen3`, a (d) ≡ `enc8.Pen8` (valószínűségek, ≤ 1e-10), 3 példányon.
- V3: L(4) bináris: a KM r = 3 rámpája a `results_v3` `cp_seq` bejegyzésével egyezik, és a teszt-átlagok a `ramps8_eval` értékei (14,53%, illetve 6,84% λ = 0,75γmax mellett).
- V4: az (a), (b), (c), (d) áramkör Aer-statevectorja egyezik a szimulátorral egy T(2,3)-példányon, r = 2, véletlen paraméterekkel (≤ 1e-8); (a) ≡ (c) az érvényes állapotokon, (c) érvénytelen súlya 0.
- V5: a QUBO-k diagonálisa az érvényes állapotokon a nyers költség; a büntetőtag az érvényeseken 0.
- V6 (csak közlöm): L(4) one-hot (b): c2f-ext vs teljes rács, r = 1..6.

## 10. Jelentés

`teljes_modell.md`: táblák, D1/D2 ítélet a fenti szabály szerint, korlátok, 5 soros bekezdés a beszámolóba, és ha a 8. pont küszöbe teljesül, a hardverpróba vázlata. A „kvantumelőny” szó csak tagadásként.
