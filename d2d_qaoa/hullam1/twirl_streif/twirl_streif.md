# Twirling-mechanizmus és Streif-újraillesztés meglévő hardveradatokon

Csak meglévő nyers `counts`-on számoltam (gépidő nélkül, hardverhívás nélkül). **A 2. feladat utólagos illesztés, nem jóslat.** A bitsorrend és a regiszterkiosztás a `run_ibm_hw2.py` `register_weights`/`metrics_from_counts` függvényéből másolva (jobb szélső karakter = 0. qubit; regiszter = 3 egymás utáni klasszikus bit). Ellenőrzés: a pooled r = 6 számok reprodukálják a projekt értékeit (twirlinggel w0 12,9%, w2 27,7%; nélküle 15,4%, 19,8%).

Szkriptek (mind ebben a mappában): `common.py`, `geometry.py`, `twirl_task1.py`, `twirl_perqubit.py`, `streif_task2.py`, `build_md.py`; kimenet: `task1.json`, `perqubit.json`, `streif.json`, `twirl_streif.json` (összefésült), `tables.md` (a teljes táblák; lent a melléklet).

**Megjegyzés a futásszámozáshoz:** a `stretch` áramkörök a `results_hw4` mappában vannak (a feladat táblázatának 5. sora, J5_m3test), nem a „4. futásban”.

## 0. Röviden

1. **Egyik mechanizmus sem magyarázza a twirling hatását.** A mért eltolódás három részre bontható: (i) a **(b) T1-szimmetrizálás jelen van, de kicsi**: a 0-s súly csökkenését (r ≥ 1 KM-en) és az `a` (1→0) ráta csökkenését jó közelítéssel megadja, de a 2-es súly növekedésének csak kb. 15–30%-át (az arány mért/(b) = 3–7); (ii) egy **nagy, paritástörő, felfelé (0→1) ható többlet**, amely a CZ-k számával arányos (kb. 1,3·10⁻³ qubitenként és CZ-nként, ~10× a (b) per-CZ értékénél), és a qubit T1-jétől nem függ; (iii) kis P3-többlet. A **(a) koherens számmegőrző XY-hiba mint domináns ok elvetve**: a regiszter-paritás és a globális paritás nem marad meg (Δ⟨(−1)^W⟩ = −4…−13 pont, (a) szerint 0).
2. **A Streif-p**: a regiszterenkénti effektív bitfordítási valószínűség r = 3-on (393 CZ, 15,9 µs) 0,133 twirlinggel, 0,099 nélküle; r = 6-on 0,231 / 0,175. A legjobb egyszerű modell: (1−2p) = exp(−c₀ − α·N_CZ − β·t) (bitfordítások összetevődése), α(twirl) ≈ 5,6·10⁻⁴/CZ, α(nincs) ≈ 3,4·10⁻⁴/CZ, β ≈ 0,005/µs mindkettőn. A **széthúzott (stretch) áramkörök esését egyik modell sem adja ki** olyan időtaggal, amelyet a tiszta várakozás (w_idle) azonosít: 4–10 pontot alulbecsülnek.

## 1. feladat: a twirling-mechanizmus

### 1.1 Módszer
- Párok: J2_A1 vs J2_notwirl (azonos job-blokk, 3 konfiguráció × 5 példány); J1_main12 vs J4_notwirl12 (a mélységsor minden r-je + kontrollok, 12 perc eltéréssel); padlók: A1 vs A2 (A/A, mindkettő twirlinges) és J1 vs J4_ref12 (twirlinges, 12 perc: drift-korlát).
- Áramkörönként és példányonként regiszterenkénti 0/1/2/3-súly-hisztogram, 4 regiszter átlaga, 5 példány átlaga. **Hiba:** a lövésekre bootstrap (B = 1000, példányonként külön újramintavétel; a 4 regiszter ugyanabban a lövésben korrelált, ezért nem 4N binomiális), valamint példányonkénti páros különbség (hány példányon pozitív). A twirl-randomizációk végességéből eredő szórás nincs benne; azt az A1/A2 padló méri: |Δ| ≲ 0,4 pont a P0, P2 értékén.
- **Mérés-twirling ki volt kapcsolva** minden twirlinges jobban (`enable_measure: False` a 3–4. futásban; az 1–2. futás jobjaiban nincs beállítva, ott az alapértelmezés = ki). Tehát a kiolvasás nincs szimmetrizálva; a kiolvasási aszimmetria a twirlinges és twirling nélküli ágon azonos, és a **különbségből első rendben kiesik**.
- **Kiolvasás:** qubitenkénti e01/e10 a job saját `spam_zeros`/`spam_ones` áramköreiből (átlag e01 ≈ 1,0%, e10 ≈ 1,8%: aszimmetrikus), tenzor-inverzió a regiszter 8 állapotán (nem a súlyokon). A tiszta kiolvasási padló (`spam_onehot*`): P0/P1/P2/P3 = 1,8/96,1/2,1/0,0%. Ez a w_only (40 CZ) P0 = 3,7% és P2 = 3,2% felét teszi ki; mélyebb áramkörön kicsi. A táblák nyers értékek; a korrigált Δ-k legfeljebb ~0,4 ponttal térnek el (T2, T3 a korrigált tartományban).
- A CZ-k geometriája: az ISA-áramkörökből (`isa_from_job_*.qpy`) és a `meas_phys` listából: a KM r = 3-on 260 CZ regiszteren belüli, 133 regiszterek közti. A CZ-ablak ideje a kalibráció `cz` `gate_length` adataiból (≈ 68 ns); egy qubit CZ-ablaka r = 3-on 4,45 µs a 15,9 µs-ból (28%).

### 1.2 Levezetés: jóslatok
Jelölés: egy regiszter egy gerjesztéssel indul (3 qubit, a gerjesztés a qubit q-n π_q valószínűséggel, Σπ = 1), P_w a w-súly valószínűsége.

**(b) T1-szimmetrizálás.** A CZ-t a twirl `P_a CZ P_b` alakúra cseréli; a kapuablakban a qubit fizikai állapota a logikaihoz képest 1/2 valószínűséggel X/Y-nal fordított. Az amplitúdócsillapítás (1→0 valószínűség γ az ablakban) a fordított keretben a logikai 0-t csillapítja fel: a hatás **logikai 0→1 γ/2, 1→0 γ/2** (nem γ és 0). Qubitenként a twirlelt ablak részére δ_q = Γ·t_cz,q/2 (Γ = 1/T1_eff), tehát a = a_nt − δ, b = b_nt + δ; a+b állandó. Elsőrendben egy regiszterre (a két 0-s qubit felfelé fordulhat, a gerjesztett lefelé): 
- ΔP0 = −δ, ΔP2 = +2δ, ΔP1 = −δ, ΔP3 = O(δ²) ≈ 0 (a 2-es súly növekménye a 0-s csökkenésének kétszerese: a fordítás a két 0-s qubitet is érheti);
- regiszter-paritás: Δ(P1+P3) = −δ; globális Z = ⟨(−1)^W⟩ változása: ΔZ = −2·N_reg·δ·Z_nt = −8δ·Z_nt.
- δ értékei: a kalibrációs T1-ből (~287 µs) és a tiszta várakozás (w_idle, twirling nélkül, 5. futás) P0(t) meredekségéből (Γ_eff = 4,0·10³ /s, T1_eff = 249 µs) 10%-on belül egyeznek. KM r = 3-on δ ≈ 0,8–0,9%, ΔP0 = −0,9, ΔP2 = +1,8 pont. **Felső korlát:** a teljes aszimmetria szimmetrizálása (a_t = b_t = (a_nt+b_nt)/2 az illesztett nt-ráták szerint).
- Másodrendben a 0-s súly nem elnyelő, ezért mély áramkörön a ΔP0 és ΔP2 kisebb, mint az elsőrendű jóslat; ezért a T2 tábla a ráta-modellből (a, b) számolt, nemlineáris jóslatot adja.

**(a) Koherens, számmegőrző XY-hiba.** U = exp(−iε(XX+YY)/2) = c² + s²ZZ − i s c (XX+YY) (c = cos ε/2, s = sin ε/2); Pauli-twirl után: XX és YY valószínűsége sin²ε/4 mind, ZZ: sin⁴(ε/2). Regiszteren belüli (a, b) párra az XX/YY az (1,0)↔(0,1) párt cseréli (súly marad), de a (0,0) párt (1,1)-be viszi: ha a gerjesztés a harmadik qubiten van (1/3), **w = 1 → 3**. Következmény: ΔP3 = −ΔP1 (1:−1 arány), **ΔP0 = ΔP2 = 0**, a regiszter-paritás és a globális paritás megmarad (Δparity = 0, ΔZ = 0). Nagyságrend: ΔP3 = N_intra/N_reg · π/3, π = sin²ε/2 (π a CZ-nkénti pár-fordítás valószínűsége). Regiszterek közti XX/YY: mindkét regiszter marginálisan egy-fordítás (0:2 = 1:2, ugyanaz, mint (b)), de a **globális paritás megmarad**, és a regiszterek közti együttes (2,2)/(0,0) események korrelációja nő (C2 ↑).

**Dekompozíció (nem azonosítás!).** Δw0 = −γ/2 + q, Δw2 = γ + 2q: két ismeretlen, két mérés, tehát nem bizonyíték, amíg γ nincs függetlenül becsülve (itt: kalibrációs T1 és w_idle) és a P3, paritás-jóslatok nem teljesülnek. Ezért a vizsgálat három független tesztre épül: (1) γ egyezése a függetlenül becsült δ-val, (2) a P3 és a paritás, (3) a regiszterpár-korreláció.

### 1.3 Eredmények (a teljes táblák a mellékletben: T1–T5)

Kulcsszámok, százalékpont, twirlinges mínusz twirling nélküli (95% CI a bootstrapből):

| áramkör | mért ΔP0 | (b) ΔP0 | mért ΔP2 | (b) ΔP2 | mért ΔP3 | Δ(páratlan reg.) | ΔZ_glob |
|---|---|---|---|---|---|---|---|
| csak W (40 CZ), A1/NT | +0,13 [−0,16, +0,38] | −0,09 | +0,62 [+0,34, +0,88] | +0,17 | +0,12 [+0,02, +0,21] | −0,75 | −3,7 |
| γ = 0 r = 1 (76 CZ), A1/NT | +0,19 [−0,07, +0,45] | −0,17 | +1,82 [+1,51, +2,11] | +0,33 | +0,24 | −2,00 | −11,4 |
| KM r = 3 (393 CZ), A1/NT | −1,24 [−1,64, −0,82] | −0,88 | +6,13 [+5,61, +6,64] | +1,40 | +1,09 [+0,88, +1,32] | −4,89 | −11,8 |
| KM r = 1 (147 CZ), J1/J4 | −0,35 | −0,34 | +4,23 | +0,60 | +0,54 | | |
| KM r = 6 (807 CZ), J1/J4 | −2,49 [−3,00, −2,00] | −1,69 | +7,95 [+7,38, +8,55] | +2,31 | +2,17 | | −3,0 |

(A/A padló: |ΔP0| ≤ 0,37, |ΔP2| ≤ 0,28; drift-korlát J1 vs J4_ref12: ΔP2 = +0,26 [−0,29, +0,82]; a ΔP2 előjele pozitív mind az 5 példányon minden áramkörön. A w_only J1/J4 párján a drift a +1,16-ból kb. 0,5 pontot tehet ki.)

**Ítélet (a): elvetve mint domináns ok.** ΔP2 ≠ 0 (+6,1, (a) szerint 0), a regiszter-paritás nem marad meg (−4,9 pont), a globális paritás sem (ΔZ = −11,8 pont, (a) szerint 0); a P3-többlet (+1,09) legfeljebb a ΔP1 (−5,98) 18%-át fedhetné (az (a) szerinti 1:−1 helyett). Ha a teljes ΔP3 (a) eredetű lenne, az ε ≈ 0,03 rad-nak felelne meg regiszteren belüli CZ-nként (π ≈ 5·10⁻⁴); ez a ΔP2-t akkor sem magyarázná. A regiszterek közti változat ellen: a regiszterpár-korreláció a twirling hatására **csökken** (C2: 2,58 → 2,29 w_only, 2,01 → 1,41 γ = 0, 1,45 → 1,15 KM r = 3), (a) inter-regiszter szerint nőnie kellene; a többlet regiszter-lokális, nem páros.

**Ítélet (b): részben egyezik, de nem elég.**
- **Egyezik:** a ΔP0 előjele és nagysága KM r = 1–4-en (mért −0,35/−1,07/−1,25/−1,23 vs (b) −0,34/−0,61/−0,89/−1,14); az `a` ráta csökkenése (r = 3: Δa = −0,52 [−1,07, −0,02] vs (b) −0,89).
- **Nem egyezik:** a ΔP2 a (b)-nél **3–7-szer nagyobb** (w_only 3,2×, γ = 0 5,5×, r = 1 7,0×, r = 3 4,6–5,1×, r = 6 3,6×), és r ≥ 1-en **meghaladja a teljes szimmetrizálás felső korlátját** is (r = 3: +6,5 vs ≤ +4,1; r = 6: +8,3 vs ≤ +5,1); ΔP3 mért +1,09 vs (b) +0,1; a paritásváltozás kb. 6× a (b)-nél (Δp­áratlan −4,9 vs −0,9; ΔZ −11,8 vs −1,4). A γ = 0 r = 1-en a (b) által jósolt P0-csökkenés (−0,17) a CI-n kívül van (+0,19 [−0,07, +0,45]).
- **A többlet (T3):** a (b) után fennmaradó rész szinte tisztán felfelé ható: Δb = +4,5 [+4,1, +4,9] pont qubitenként r = 3-on (a (b) szerint +0,9), Δa ≈ −0,5 (a (b) szerint −0,9). A mélységsoron Δb = 0,5 (40 CZ), 0,9 (76), 2,4 (147), 3,5 (269), 4,9 (393), 5,1 (522), 7,7 (807) pont: kb. (1,0–1,7)·10⁻⁴ CZ-nként, enyhén szublineáris. Qubitenkénti regresszió (T5, n = 300): a P(1)-változás a qubit CZ-számával (1−2P1)-gyel súlyozva arányos (R² = 0,71; meredekség 1,35·10⁻³ ± 0,05·10⁻³ qubit-CZ-nként), a T1_q-val osztva rosszabb (R² 0,59 vs 0,62): **nem a T1 skálája**. A (b) per-qubit-CZ értéke 1,4·10⁻⁴ lenne: a mért többlet ~10×.
- **Fordított előjelű (`wrong_cp_seq`) r = 3** ugyanazt mutatja (ΔP2 +7,4): a hatás kapuszám-arányos, nem az állapotdinamikán múlik.
- **Mi lehet a többlet (hipotézis, nem tesztelt):** (c) a twirl 1q-Pauli kapuinak hibája (durva becslés: ~0,03% qubit-CZ-nként, kb. 4× kevés); (d) a CZ fizikai megvalósítása a fizikai |11⟩ állapotra hat (|11⟩↔|02⟩); a fordított keretben a logikai |00⟩ (a regiszterekben gyakori) lesz fizikai |11⟩, így a CZ-nek az |11⟩-re jellemző hibái (szivárgás a |2⟩-be, amelyet a kiolvasás gyakran 1-nek ad) a logikai 00-ra kerülnek; ez 0→1 irányú és CZ-szám-arányos. Egyetlen jobból és hardver nélkül nem választható szét.

**Mélyebb áramkörök:** a 0-s súly nem elnyelő, ezért r = 3 és r = 6 ΔP0-ja nem elsőrendű bizonyíték; ezekre a T2 tábla a ráta-modellből számol (a, b), és az eredmény ugyanaz.

**Következmény a projektre:** a „twirling rontott” megfigyelés nem a koherens XY-hiba twirl utáni megjelenése, és csak kisebb részben a T1-szimmetrizálás: a fő rész ~1,3·10⁻³/qubit/CZ extra gerjesztésszám-növelő hiba a twirlelt kapukon. Ez illik a 3. futás XpXm-megfigyeléséhez is (extra egyqubites kapuk ront).

## 2. feladat: Streif-újraillesztés (UTÓLAGOS ILLESZTÉS)

### 2.1 Levezetés
Regiszterenként független, szimmetrikus bitfordítás p valószínűséggel; a regiszter 3 qubites, egy gerjesztéssel (100). Érvényes marad, ha a fordítások utáni súly 1:
- nincs fordítás: (1−p)³;
- a gerjesztett qubit fordul **és** pontosan egy 0-s is (kétszeres fordítás visszatér az érvényes altérbe): p · 2p(1−p).

**f(p) = (1−p)³ + 2p²(1−p) = 1 − 3p + 5p² − 3p³.** f′(p) = −(9p² − 10p + 3) < 0 minden p-n (diszkrimináns 100 − 108 < 0), tehát [0, 1]-en szigorúan csökkenő, f(0) = 1, f(1/2) = 3/8, f(1) = 0: invertálható. p = 1/2-nél 4 regiszterre (3/8)⁴ = 81/4096 = 1,98% (ellenőrizve a szkriptben, és kimerítő összegzéssel is).

A Streif-modell szerint P2 ≈ 2·P0 (első rendben): ez **tesztelhető**: a twirlinges KM-áramkörökön P2/P0 = 1,7–2,1 (megegyezik), a twirling nélküli áramkörökön 1,0–1,3 (nem: az aszimmetrikus T1 miatt). A modell tehát a twirlelt hardverre illik jobban; a twirling nélküli adatnál a modell **hibásan specifikált**, és az effektív p csak összefoglaló szám.

### 2.2 Összevetés az arXiv-cikkel (arXiv:2011.06873, Streif, Leib, Wudarski, Rieffel, Wang: „Quantum algorithms with local particle number conservation: noise effects and error correction”, PRA 103, 042412)
A PDF-et letöltöttem és a szövegét kinyertem (a képletek szimbólumai a kinyerésben részben elvesztek, ezért a szerkezetet olvastam, nem a jelöléseket). A cikk **lokális depolarizáló zajt** használ (Kraus K₂ = √(ε/3)X, K₃ = √(ε/3)Y, a Z-típus nem vált részecskeszámot), nem „p-s bitfordítást”: a rétegenkénti fordítási valószínűség 2ε/3, a λ̃ = 1 − 4ε/3 paraméterrel; d réteg után a hatékony fordítási valószínűség (1 − λ̃ᵈ)/2 (ez a (10) egyenlet olvasható részéből és a λ̃ definíciójából következik, a kinyert szövegben a képlet maga hiányos). A (11) egyenlet szerkezete: c_N = Σ_j C(N, j)·C(ℓ−N, j)·p̃^(ℓ−2j)·(1−p̃)^(2j) (p̃ = megmaradási valószínűség); N = 1, ℓ = 3-ra j = 0: p̃³, j = 1: 2p̃(1−p̃)²; ez a levezetésemmel azonos (p̃ = 1−p). A teljesen kevert határ a 2. ábrán: Tr(P_N/2^ℓ) = 3/8, és a rendszerre p_feas = c_N^n: n = 4-re 81/4096. **Különbség a feladat leírásától:** a cikk depolarizáló zajt ír, és a hatékony p = (1−λ̃ᵈ)/2 miatt (1−2p) = λ̃ᵈ, ami a (1−2p) ∝ exp(−…) alakot indokolja.

### 2.3 Inverzió és a p táblázat
Minden futás, minden áramkör (T6 a mellékletben, ~75 sor): p_joint = f⁻¹(V_joint^(1/n_reg)) és p_reg = f⁻¹(regiszterenkénti érvényes arány), regiszterek átlaga ± SD. Az 1–2. futás áramköreiben nincs `cz`/`duration_s`: a 3. futás J1_main12 azonos (config, r) áramköréből vettem (a CZ-számot az ISA-qpy-ből ellenőriztem: 120/120 egyezik; az időt nem tudtam külön ellenőrizni). A `pen*` áramkörök nem érvényes altérben indulnak (ideális érvényes arány 0,54): jelölve, nem illesztve. A 15 qubites J3_q15 5 regisztert használ. Kiolvasási padló (spam_onehot, p_reg): 0,011–0,013 (3–7. futás).

Összefoglaló (p_reg; p_joint zárójelben; twirlinges: J1 (3. futás); twirling nélküli: J4 (4. futás), 12 perc eltéréssel):

| áramkör | CZ | t (µs) | twirlinggel | twirling nélkül |
|---|---|---|---|---|
| csak W | 40 | 3,5 | 0,0295 (0,0255) | 0,0240 (0,0209) |
| γ = 0, r = 1 | 76 | 5,8 | 0,0394 (0,0356) | 0,0304 (0,0271) |
| KM r = 1 | 147 | 8,1 | 0,0725 (0,0610) | 0,0541 (0,0441) |
| KM r = 2 | 269 | 11,9 | 0,1032 (0,0869) | 0,0802 (0,0668) |
| KM r = 3 | 393 | 15,9 | 0,1334 (0,1142) | 0,0994 (0,0826) |
| KM r = 4 | 522 | 21,0 | 0,1728 (0,1523) | 0,1336 (0,1120) |
| KM r = 6 | 807 | 29,3 | 0,2314 (0,2074) | 0,1746 (0,1488) |
| W + várakozás (r3 / r4 hossz) | 40 | 15,9 / 21,0 | 0,0556 / 0,0687 | 0,0499 / 0,0604 |
| 5. futás (nincs twirl): KM r = 8 | 1089 | 40,9 | | 0,2194 (0,1911) |
| 5. futás: stretch2 / stretch3 (r = 3) | 393 | 29,5 / 43,1 | | 0,1688 (0,1540) / 0,2494 (0,2402) |
| 5. futás: w_idle 8/16/32/48 µs | 40 | 11,5–51,5 | | 0,0515 / 0,0677 / 0,0960 / 0,1246 |
| 15 qubit, KM r = 2 / r = 3 | 384 / 582 | 17,9 / 26,9 | 0,1576 / 0,2206 (nincs nt) | |

A twirling a KM r = 3-on p_reg-t 0,099-ről 0,133-ra (A1/NT blokkban 0,102 → 0,133), a DD ugyanazon (XpXm: 0,1435, XY4: 0,129, DD nélkül 0,133; twirlinges). A 6., 7. futás (új példányok, nincs twirl): KM r = 3 p_reg 0,099 / 0,103, a 4. futással egyező.

**A függetlenség próbája (J = együttes / regiszter-szorzat):** csak W és γ = 0: 1,04–1,05; KM r = 1: 1,12–1,14; r = 3: 1,21–1,23; r = 4: 1,23–1,26; r = 6: 1,24 (twirl), 1,30 (nincs twirl; a projekt 1,3-as értéke megvan); 15 qubiten 1,29–1,30. A hibák tehát mintánként halmozódnak, mélységgel erősödően. A twirling ezt alig érinti (r = 3: 1,23 vs 1,21).

### 2.4 Modellválasztás (T7)
Modellek (twirlinges: J1, twirling nélküli: J4 mélységsor + a két W+várakozás pont; 10 pont): L: p = a + bN + ct; E2: ln(1−2p) = −(c₀ + αN + βt); E1: ln(1−p) = −(…); mindhárom N+t, csak N, csak t változatban. Súlyozott legkisebb négyzetek, N 1000 CZ-ben, t 10 µs-ben.

| modell (p_reg) | tw RMS(p) | tw AIC | nt RMS(p) | nt AIC |
|---|---|---|---|---|
| L: a + bN + ct | 0,0063 | −125,9 | 0,0047 | −133,5 |
| **E2: (1−2p) = exp(−c₀ − αN − βt)** | **0,0024** | **−150,4** | **0,0035** | **−141,0** |
| E1: (1−p) = exp(−…) | 0,0041 | −137,0 | 0,0039 | −138,0 |
| csak N (E2) | 0,0120 | −110,9 | 0,0118 | −111,3 |
| csak t (E2) | 0,0321 | −85,4 | 0,0209 | −96,6 |

A p_joint-on E1 és E2 holtverseny (tw: −152,5 vs −150,7; nt: −148,9 vs −149,5), a lineáris minden esetben rosszabb. **Az E2 alak (a bitfordítások összetevődése) legalább olyan jó, mint bármelyik, és a lineárisnál egyértelműen jobb; mind N, mind t kell** (csak N és csak t RMS 0,012 és 0,02–0,03). E2 együtthatók: twirlinggel α = 0,56 /1000 CZ, β = 0,051 /10 µs; nélküle α = 0,34, β = 0,048. Tehát **a twirling a CZ-nkénti ütemet kb. 1,65-szörösére emeli, az időtagot nem változtatja**, ami összhangban van az 1. feladat felfelé ható, kapuszám-arányos többletével. Kollinearitás: az N és t a mélységsoron majdnem kollineáris; a szétválasztást csak a két W+várakozás pont adja (N = 40, t = 15,9/21), ezért az α, β egyedi értékét óvatosan kell venni.

**A stretch-teszt:** a tanítókészletben nincs stretch; (A) tanító: w_only, KM r = 3, 6, 8 (kollinearis): az N+t modellek stretch-hibái E2: +0,004/−0,016; a csak-t modell: 0,000/−0,022, a csak-N modell −0,07/−0,15 (a stretch azonos N-nel hosszabb, így az N-modell nem változik). (B) tanító + w_idle (az idő önállóan azonosított): **minden N+t modell 4–10 ponttal alulbecsüli** a stretch2/stretch3-at (−0,042/−0,098 az E2-re). A 4. futás illesztései a 5. futásra (másik nap) ugyanezt adják: stretch2 jóslat 0,127 vs mért 0,169; stretch3 0,150 vs 0,249, miközben a nem-stretch pontokat (KM r = 3, 6, 8) 0,01–0,03-on belül találják. **A széthúzott áramkör esését tehát egyik modell sem adja ki.** Az idő az aktív (kapukat tartalmazó) áramkörben ~2,5–3× többet ront, mint a tiszta W-várakozásban: p-meredekség a stretch2→3 között 0,0059/µs, a w_idle-n 0,0018/µs, az N+t illesztésben ~0,0022/µs. Hipotézis (nem tesztelt): a várakozás közbeni defázis a következő XY-keverők révén populációhibává alakul (T2-hatás), amit egy csak-T1 modell nem tartalmaz.

## 3. feladat: irodalmi ellenőrzés

- **arXiv:2610.01466** (megnyitva, de csak az absztrakt-oldalt olvastam; teljes szöveget nem): „Zero- Versus Infinite-Temperature Damping in Variational Quantum Circuits: Feature Scale, Sampling Cost, and Frame Gauge” (Nguyen, Truong, Nguyen, Le; 2026-10-01). Az amplitúdócsillapítás (AD, nulla hőmérséklet) és Pauli-twirlje (általánosított AD végtelen hőmérsékleten) összevetése: a twirl megtartja az AD összehúzását, de elhagyja a nem-unitális tagot. Szimulációs eredmények legfeljebb 8 qubites változó áramkörökön: a nullhőmérsékleti torzítás főleg a jellemzők skáláját változtatja (tanítható kimeneti skála eltávolítja a pontossági rés nagy részét; az AD legfeljebb ~3 ponttal vezet), a mintavételi költségben viszont megmarad az előny (10³ lövésnél a twirlelt osztályozók akár 33 pontot veszítenek). A csillapítás iránya mérőszabadság teljes összefonó rétegek és tanítható határok esetén, de fizikai egy felbontott kétqubites kapun belül. **Kapcsolat a mi eredményünkkel:** ugyanazt a szimmetrizálást írja le, mint a (b) mechanizmus (AD → szimmetrikus Pauli-csatorna); nem tartalmaz hardveradatot, nem szám-megőrző áramköröket és nem regiszter-szivárgást. A mi mért többletünket (kapuszám-arányos felfelé hiba) ez nem magyarázza.
- **Szimmetriához igazított twirl számmegőrző áramkörökre:** a célzott keresésekben (Z-twirl, phase-covariant twirl, dephasing twirl, partial twirling, symmetric Clifford twirling; WebSearch + megnyitott absztraktok) **nem találtam** olyat, amely kifejezetten számmegőrző (U(1)) áramkörökre szabott twirlt írna le. A legközelebbi: **Tsubouchi, Mitsuhashi, Sharma, Yoshioka, „Symmetric Clifford twirling for cost-optimal quantum error mitigation in early FTQC regime”, arXiv:2405.07720** (az absztraktot megnyitottam): csak olyan Clifford-operátorokkal twirlel, amelyek Pauli-részcsoportokkal felcserélhetők; az absztrakt nem említi a részecskeszám-megőrzést (a teljes szöveget nem olvastam, ezért „nem derül ki” a pontos állítás). Hasonló irányú: **arXiv:2309.15651** („Group twirling and noise tailoring for multi-qubit controlled phase gates”, az absztraktot megnyitottam): a twirl-csoport a kapuhoz szabva, nem szimmetriához. Az alábbiak csak keresési találatként jöttek, **[nem ellenőrzött]**: arXiv:2404.19005 (IQP, „z-twirl” fogalma; az absztrakt-oldal megnyitva, a z-twirl definíciója nem látszott), arXiv:2507.09479 (FSIM-csoportok részleges twirlje), arXiv:2305.06795, arXiv:2603.12054. A negatív eredmény csak a keresés szűk körét jelenti, nem bizonyítja a hiányt.
- **Következtetés a javaslatról (nem tesztelt, hardver nélkül nem is lehet):** ha a twirl-csoport az excitációszámmal felcserélhető, azaz csak diagonális (Z-típusú) Pauli-kat használ, akkor nincs fizikai X/Y keret a kapuablakban: a T1 nem szimmetrizálódik, és a 0→1 többletforrás ((d) hipotézis: fizikai |11⟩) sem jön létre. Egy ilyen csoport viszont a CZ-re triviális (a CZ diagonális), a Z-keret csak a koherens fázishibákat sztochasztikussá tenné; a számmegőrzés megtartásához az XY-kaput nem szabad CZ-ra bontott formában twirlelni.

## Korlátok
- **Nincs hardveres mérés ebben a munkában;** minden meglévő adat. A twirling részletei (randomizációk száma, Pauli-összevonás az 1q kapukkal, a kaput körülvevő ablak tényleges ideje) nem ismertek; (b)-ben a CZ-ablak = a kalibrációs `gate_length`, ez alsó becslés.
- A Γ_eff a 11-20-i (5. futás) w_idle sorozatból jön, a twirlinges/nélküli párok 11-19-iak; a kalibrációs T1-gyel való egyezés (249 vs 287 µs) mutatja, hogy a drift kicsi. A J1/J4 pár 12 perc eltérésű; a J4_ref12-vel mért drift-korlát P2-n ≈ +0,3.
- A dekompozíció (a, b, q) pontosan meghatározott (3 egyenlet, 3 ismeretlen), a q a P3-többletet nyeli (korrelált pár-flip vagy heterogén b): nem azonosítás. A regiszterek függetlenségét a modell feltételezi; a mért J = 1,2–1,3 ezt megsérti, ezért a CI-k az egy regiszterre vonatkozó modell-paraméterekre szűkebbek lehetnek a valóságosnál.
- A bootstrap a lövések mintavételét fedi; a twirl-randomizációk szórását az A/A padló (~±0,3 pont) tartalmazza.
- A Streif-illesztés utólagos: a modell-választás (E2 vs L) 10 pontos, részben kollineáris adaton alapul; a stretch-esés magyarázata hipotézis. A p_joint és p_reg különbsége (J ≈ 1,2) a függetlenség sérülését mutatja, nem hibát.
- Irodalmi állítás csak megnyitott absztraktra épül; a Streif-képlet ellenőrzéséhez a PDF szövegének olvasható részét használtam.

---
# Melléklet: részletes táblák (generált, `build_md.py`)

### T1. Regiszterenkenti sulyfrakciok (%), twirlinges (tw) vs twirling nelkuli (nt); atlag 4 regiszter x 5 peldany; kulonbseg 95%-os lovesi bootstrap CI-vel (B=1000)

| par | aramkor | tw P0/P2/P3 | nt P0/P2/P3 | dP0 [CI] | dP2 [CI] | dP3 [CI] | d(paratlan reg.) | dZ_glob | peld. dP2>0 |
|---|---|---|---|---|---|---|---|---|---|
| A1 vs notwirl | w_only r=0 | 3.87/3.84/0.57 | 3.74/3.22/0.45 | +0.13 [-0.16,+0.38] | +0.62 [+0.34,+0.88] | +0.12 [+0.02,+0.21] | -0.75 | -3.73 | 5/5 |
| A1 vs notwirl | gamma0_cp_seq r=1 | 3.77/5.97/1.20 | 3.59/4.15/0.96 | +0.19 [-0.07,+0.45] | +1.82 [+1.51,+2.11] | +0.24 [+0.09,+0.39] | -2.00 | -11.43 | 5/5 |
| A1 vs notwirl | cp_seq r=3 | 9.87/18.80/2.97 | 11.11/12.68/1.88 | -1.24 [-1.64,-0.82] | +6.13 [+5.61,+6.64] | +1.09 [+0.88,+1.32] | -4.89 | -11.76 | 5/5 |
| A2 vs notwirl | w_only r=0 | 3.74/3.99/0.56 | 3.74/3.22/0.45 | +0.00 [-0.26,+0.31] | +0.77 [+0.49,+1.05] | +0.11 [+0.02,+0.21] | -0.77 | -3.96 | 5/5 |
| A2 vs notwirl | gamma0_cp_seq r=1 | 3.75/6.05/1.33 | 3.59/4.15/0.96 | +0.16 [-0.10,+0.42] | +1.90 [+1.60,+2.20] | +0.37 [+0.22,+0.52] | -2.06 | -10.04 | 5/5 |
| A2 vs notwirl | cp_seq r=3 | 10.24/19.08/2.84 | 11.11/12.68/1.88 | -0.87 [-1.35,-0.46] | +6.41 [+5.92,+6.98] | +0.96 [+0.75,+1.19] | -5.54 | -10.35 | 5/5 |
| A1 vs A2 | w_only r=0 | 3.87/3.84/0.57 | 3.74/3.99/0.56 | +0.13 [-0.15,+0.40] | -0.15 [-0.43,+0.14] | +0.01 [-0.09,+0.11] | +0.02 | +0.23 | 1/5 |
| A1 vs A2 | gamma0_cp_seq r=1 | 3.77/5.97/1.20 | 3.75/6.05/1.33 | +0.02 [-0.23,+0.28] | -0.08 [-0.41,+0.22] | -0.13 [-0.29,+0.04] | +0.06 | -1.39 | 3/5 |
| A1 vs A2 | cp_seq r=3 | 9.87/18.80/2.97 | 10.24/19.08/2.84 | -0.37 [-0.78,+0.06] | -0.28 [-0.83,+0.28] | +0.12 [-0.12,+0.38] | +0.65 | -1.41 | 2/5 |
| J1 | w_only r=0 | 3.67/4.20/0.55 | 3.47/3.04/0.42 | +0.20 [-0.06,+0.45] | +1.16 [+0.87,+1.44] | +0.13 [+0.04,+0.23] | -1.36 | -5.49 | 5/5 |
| J1 | gamma0_cp_seq r=1 | 3.82/5.89/1.33 | 3.61/4.13/0.92 | +0.22 [-0.03,+0.50] | +1.76 [+1.45,+2.07] | +0.41 [+0.26,+0.56] | -1.97 | -8.40 | 5/5 |
| J1 | cp_seq r=1 | 6.61/11.21/1.40 | 6.96/6.98/0.85 | -0.35 [-0.71,+0.01] | +4.23 [+3.77,+4.66] | +0.54 [+0.39,+0.70] | -3.87 | -13.26 | 5/5 |
| J1 | cp_seq r=2 | 8.36/15.48/2.12 | 9.47/10.15/1.35 | -1.10 [-1.52,-0.73] | +5.33 [+4.85,+5.84] | +0.77 [+0.60,+0.96] | -4.23 | -9.28 | 5/5 |
| J1 | cp_seq r=3 | 10.12/18.80/2.85 | 11.40/11.96/1.78 | -1.28 [-1.71,-0.83] | +6.84 [+6.28,+7.36] | +1.07 [+0.84,+1.28] | -5.56 | -11.19 | 5/5 |
| J1 | cp_seq r=4 | 11.56/22.87/3.99 | 12.86/16.53/2.46 | -1.30 [-1.75,-0.83] | +6.34 [+5.78,+6.90] | +1.53 [+1.28,+1.80] | -5.05 | -7.95 | 5/5 |
| J1 | cp_seq r=6 | 12.94/27.73/5.69 | 15.42/19.78/3.52 | -2.49 [-3.00,-2.00] | +7.95 [+7.38,+8.55] | +2.17 [+1.87,+2.47] | -5.46 | -2.97 | 5/5 |
| J1 | wrong_cp_seq r=3 | 9.73/19.38/2.99 | 10.09/12.00/1.66 | -0.36 [-0.75,+0.06] | +7.38 [+6.85,+7.92] | +1.34 [+1.13,+1.56] | -7.02 | -11.72 | 5/5 |
| J1 | pen r=3 | 14.59/17.60/4.48 | 12.58/13.07/3.05 | +2.01 [+1.56,+2.45] | +4.53 [+4.01,+5.06] | +1.44 [+1.14,+1.72] | -6.54 | -7.99 | 5/5 |
| J1 | pen r=6 | 14.95/21.97/5.05 | 14.02/16.56/3.23 | +0.93 [+0.46,+1.41] | +5.42 [+4.82,+5.98] | +1.82 [+1.53,+2.10] | -6.34 | -2.87 | 5/5 |
| J1 vs J4_ref12 | cp_seq r=3 | 10.12/18.80/2.85 | 9.87/18.54/2.67 | +0.25 [-0.14,+0.66] | +0.26 [-0.29,+0.82] | +0.18 [-0.04,+0.40] | -0.51 | -2.19 | 3/5 |
| J1 vs J4_ref12 | w_only r=0 | 3.67/4.20/0.55 | 3.36/3.54/0.55 | +0.31 [+0.05,+0.60] | +0.66 [+0.39,+0.94] | -0.00 [-0.10,+0.09] | -0.97 | -2.75 | 5/5 |
| J4_ref12 | cp_seq r=3 | 9.87/18.54/2.67 | 11.40/11.96/1.78 | -1.53 [-1.94,-1.12] | +6.58 [+6.08,+7.04] | +0.88 [+0.69,+1.09] | -5.05 | -9.00 | 5/5 |
| J4_ref12 | w_only r=0 | 3.36/3.54/0.55 | 3.47/3.04/0.42 | -0.11 [-0.38,+0.15] | +0.51 [+0.26,+0.76] | +0.14 [+0.04,+0.23] | -0.40 | -2.73 | 5/5 |

A 4 regiszter egy lovesben korrelalt, ezert a CI a lovesekre bootstrapelt (peldanyonkent kulon), nem 4N binomialis. A twirl-randomizalasok szama miatti extra szoras nincs benne; az A1 vs A2 sorok (A/A padlo) mutatjak a valos padlot: |d| <~ 0,4 pont P0/P2-n.

### T2. (b) T1-szimmetrizalas jovoslata vs mert (kiolvasas-korrigalt hisztogram, szazalekpont)

delta_eff = regiszter-atlagos t_cz*Gamma_eff/2 (Gamma_eff = 4.01e+03 /s a 5. futas w_idle meredekseg-illesztesebol, T1_eff = 249 us); delta_cal ugyanez a kalibracios T1-gyel. "full" = TELJES szimmetrizalas (a_t=b_t=(a+b)/2 az nt-illesztesbol): felso korlat.

| par | aramkor | CZ/qubit-ido t_cz (us) | intra/inter CZ | delta_cal | delta_eff | mert dP0 | (b) dP0 | mert dP2 | (b) dP2 (eff) | full-szimm. dP2 | mert dP3 | (b) dP3 | mert/(b) dP2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A1/NT | w_only r=0 | 0.45 | 8/32 | 0.08 | 0.09 | -0.02 | -0.09 | +0.55 | +0.17 | +1.39 | +0.12 | +0.00 | 3.2 |
| A1/NT | gamma0_cp_seq r=1 | 0.86 | 56/20 | 0.16 | 0.17 | +0.08 | -0.17 | +1.80 | +0.33 | +0.84 | +0.25 | +0.00 | 5.5 |
| A1/NT | cp_seq r=3 | 4.45 | 260/133 | 0.80 | 0.89 | -1.24 | -0.88 | +6.49 | +1.40 | +4.14 | +1.08 | +0.10 | 4.6 |
| J1/J4 | w_only r=0 | 0.45 | 8/32 | 0.08 | 0.09 | +0.11 | -0.09 | +0.95 | +0.17 | +1.25 | +0.12 | +0.00 | 5.4 |
| J1/J4 | gamma0_cp_seq r=1 | 0.86 | 56/20 | 0.16 | 0.17 | +0.17 | -0.17 | +1.60 | +0.33 | +0.96 | +0.42 | +0.00 | 4.9 |
| J1/J4 | cp_seq r=1 | 1.67 | 95/52 | 0.30 | 0.33 | -0.37 | -0.34 | +4.17 | +0.60 | +2.69 | +0.52 | +0.02 | 7.0 |
| J1/J4 | cp_seq r=2 | 3.05 | 180/89 | 0.55 | 0.61 | -1.07 | -0.61 | +5.49 | +1.02 | +3.46 | +0.75 | +0.05 | 5.4 |
| J1/J4 | cp_seq r=3 | 4.45 | 260/133 | 0.80 | 0.89 | -1.25 | -0.89 | +7.09 | +1.40 | +4.78 | +1.03 | +0.09 | 5.1 |
| J1/J4 | cp_seq r=4 | 5.92 | 346/176 | 1.07 | 1.19 | -1.23 | -1.14 | +6.59 | +1.71 | +4.12 | +1.53 | +0.19 | 3.9 |
| J1/J4 | cp_seq r=6 | 9.15 | 550/257 | 1.66 | 1.83 | -2.46 | -1.69 | +8.27 | +2.31 | +5.08 | +2.18 | +0.36 | 3.6 |
| J1/J4 | wrong_cp_seq r=3 | 4.45 | 260/133 | 0.80 | 0.89 | -0.27 | -0.87 | +7.63 | +1.44 | +3.33 | +1.32 | +0.10 | 5.3 |

### T3. Dekompozicio: illesztett qubitenkenti (a: 1->0, b: 0->1) es regiszteren belueli XX-par (q) ráták, kiolvasas-korrigalt, szazalekpont

A 3 parameter a (P0,P2,P3)-ra pontosan illeszkedik (nincs szabadsagi fok), ezert a q NEM kulon bizonyiték: a P3-tobbletet nyeli el (korrelalt par-flip VAGY a qubitek heterogen b-je).

| par | aramkor | nt: a/b/q | tw: a/b/q | da [CI] | db [CI] | dq [CI] | d(a+b) [CI] | (b) jovolt da / db |
|---|---|---|---|---|---|---|---|---|
| A1/NT | w_only r=0 | 2.21/0.76/1.39 | 2.20/1.04/1.74 | -0.01 [-0.31,+0.30] | +0.30 [+0.16,+0.45] | +0.36 [+0.06,+0.67] | +0.29 [-0.05,+0.72] | -0.09 / +0.09 |
| A1/NT | gamma0_cp_seq r=1 | 2.12/1.23/3.04 | 2.23/2.19/3.81 | +0.08 [-0.18,+0.40] | +0.96 [+0.80,+1.15] | +0.76 [+0.28,+1.25] | +1.04 [+0.68,+1.40] | -0.17 / +0.17 |
| A1/NT | cp_seq r=3 | 12.05/6.76/5.69 | 11.56/11.22/7.98 | -0.52 [-1.07,-0.02] | +4.47 [+4.07,+4.87] | +2.28 [+1.28,+3.28] | +3.94 [+3.23,+4.54] | -0.89 / +0.89 |
| J1/J4 | w_only r=0 | 2.01/0.71/1.28 | 2.14/1.21/1.65 | +0.14 [-0.17,+0.43] | +0.50 [+0.35,+0.64] | +0.37 [+0.07,+0.68] | +0.64 [+0.32,+0.99] | -0.09 / +0.09 |
| J1/J4 | gamma0_cp_seq r=1 | 2.27/1.25/2.90 | 2.49/2.11/4.21 | +0.23 [-0.07,+0.49] | +0.85 [+0.67,+1.00] | +1.28 [+0.80,+1.72] | +1.07 [+0.73,+1.39] | -0.17 / +0.17 |
| J1/J4 | cp_seq r=1 | 6.04/3.03/2.56 | 5.92/5.45/3.85 | -0.13 [-0.53,+0.32] | +2.42 [+2.16,+2.75] | +1.28 [+0.80,+1.82] | +2.29 [+1.69,+2.98] | -0.33 / +0.33 |
| J1/J4 | cp_seq r=2 | 9.37/5.22/4.03 | 8.71/8.69/5.59 | -0.68 [-1.16,-0.16] | +3.49 [+3.15,+3.88] | +1.56 [+0.90,+2.22] | +2.81 [+2.18,+3.52] | -0.61 / +0.61 |
| J1/J4 | cp_seq r=3 | 12.43/6.34/5.50 | 12.08/11.22/7.40 | -0.35 [-0.86,+0.23] | +4.88 [+4.51,+5.32] | +1.91 [+0.96,+2.88] | +4.54 [+3.77,+5.24] | -0.89 / +0.89 |
| J1/J4 | cp_seq r=4 | 15.65/9.91/6.96 | 15.75/15.06/10.39 | +0.08 [-0.68,+0.81] | +5.14 [+4.67,+5.66] | +3.45 [+2.18,+4.87] | +5.22 [+4.21,+6.09] | -1.19 / +1.19 |
| J1/J4 | cp_seq r=6 | 21.01/12.95/10.77 | 20.64/20.66/14.77 | -0.39 [-1.22,+0.50] | +7.75 [+7.14,+8.43] | +3.87 [+1.83,+5.89] | +7.36 [+6.24,+8.57] | -1.83 / +1.83 |
| J1/J4 | wrong_cp_seq r=3 | 10.59/6.44/4.88 | 11.48/11.75/7.72 | +0.90 [+0.38,+1.46] | +5.34 [+4.93,+5.72] | +2.87 [+1.95,+3.82] | +6.24 [+5.56,+6.98] | -0.89 / +0.89 |

### T4. Korrelacio es kiolvasasi padlo

| par | aramkor | C2 tw / nt (P(w_k=2 & w_l=2) / szorzat) | J=P(mind valid)/Pi P(reg valid) tw / nt | Z_glob tw / nt |
|---|---|---|---|---|
| A1 vs notwirl | w_only r=0 | 2.29 / 2.58 | 1.05 / 1.05 | 0.613 / 0.650 |
| A1 vs notwirl | gamma0_cp_seq r=1 | 1.41 / 2.01 | 1.04 / 1.04 | 0.458 / 0.572 |
| A1 vs notwirl | cp_seq r=3 | 1.15 / 1.45 | 1.21 / 1.23 | 0.076 / 0.194 |
| J1_main12 | w_only r=0 | 2.19 / 2.38 | 1.05 / 1.04 | 0.600 / 0.655 |
| J1_main12 | gamma0_cp_seq r=1 | 1.53 / 1.79 | 1.04 / 1.04 | 0.481 / 0.565 |
| J1_main12 | cp_seq r=1 | 1.45 / 2.15 | 1.14 / 1.12 | 0.280 / 0.412 |
| J1_main12 | cp_seq r=2 | 1.29 / 1.63 | 1.20 / 1.17 | 0.163 / 0.255 |
| J1_main12 | cp_seq r=3 | 1.18 / 1.41 | 1.23 / 1.21 | 0.075 / 0.187 |
| J1_main12 | cp_seq r=4 | 1.08 / 1.29 | 1.23 / 1.26 | 0.027 / 0.107 |
| J1_main12 | cp_seq r=6 | 1.02 / 1.23 | 1.24 / 1.30 | -0.002 / 0.028 |
| J1_main12 | wrong_cp_seq r=3 | 1.20 / 1.46 | 1.24 / 1.18 | 0.074 / 0.191 |
| J1_main12 | pen r=3 | 1.24 / 1.47 | 1.21 / 1.22 | 0.039 / 0.119 |
| J1_main12 | pen r=6 | 1.18 / 1.40 | 1.34 / 1.29 | 0.029 / 0.057 |

Kiolvasasi padlo (spam_onehot, P0/P1/P2/P3 %): J1_main12 (tw): [1.76, 96.07, 2.14, 0.03]; J4_notwirl12: [1.57, 96.5, 1.93, 0.0]. Atlag e01/e10 (J1): [1.04, 1.78].

### T5. Qubitenkenti regresszio: a twirling okozta P(1)-valtozas (azonos peldany, qubitenkent)

| minta | n | k_T1 (x1=t_cz/(2T1)(1-2P1); (b) szerint 1) | R2 | k_ncz (N_CZ,q) | R2 | N_CZ,q(1-2P1): meredekseg, R2 | N_CZ,q(1-P1): R2 | N_CZ,q(1-P1)/T1: R2 |
|---|---|---|---|---|---|---|---|---|
| J1/J4, KM r=1..6 (pooled) | 300 | 10.8 +- 0.4 | 0.69 | 4.19e-04 | 0.51 | 1.35e-03 +- 4.9e-05, 0.71 | 0.62 | 0.59 |
| J1/J4, KM r=3,4,6 | 180 | 10.6 +- 0.5 | 0.74 | 4.00e-04 | 0.54 | 1.32e-03 +- 5.4e-05, 0.77 | 0.66 | 0.61 |
| A1/NT, KM r=3 | 60 | 11.5 +- 1.2 | 0.62 | 4.92e-04 | 0.48 | 1.35e-03 +- 1.2e-04, 0.67 | 0.60 | 0.51 |
| J1/J4, w_only + gamma0 r=1 | 120 | 7.3 +- 3.1 | 0.04 | 2.82e-04 | 0.03 | 1.00e-03 +- 3.7e-04, 0.06 | 0.04 | 0.03 |

### T6. Effektiv Streif-p (minden futas, minden aramkor; pen: NEM egy-forro kezdes, csak tajekoztato)

p_joint: a 4 (15 qubiten 5) regiszter egyuttes ervenyes aranyabol, p_joint = f^-1(V^(1/nreg)); p_reg: regiszterenkenti ervenyes aranyokbol (atlag +- SD a regiszterek kozott); J/P = egyuttes / regiszter-szorzat (fuggetlenseg). Padlo (spam_onehot, ugyanazon futas) p_reg: 3. futas: 0.0134; 4. futas: 0.0119; 5. futas: 0.0130; 6. futas: 0.0106; 7. futas: 0.0118.

| futas | job | tw | DD | aramkor | CZ | t (us) | valid % | p_joint | p_reg | J/P | P2/P0 | forras (CZ,t) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | J_DD_run1 | igen | igen | cp_seq r=3 | 393 | 15.9 | 23.8 | 0.1242 | 0.1413+-0.0276 | 1.19 | 2.08 | run3-bol |
| 1 | J_DD_run1 | igen | igen | cp_seq r=4 | 522 | 21.0 | 15.9 | 0.1624 | 0.1846+-0.0203 | 1.24 | 2.19 | run3-bol |
| 1 | J_DD_run1 | igen | igen | pen r=6 (pen!) | 682 | 27.4 | 13.4 | 0.1794 | 0.2074+-0.0163 | 1.30 | 1.65 | run3-bol |
| 1 | J_DD_run1 | igen | igen | w_only r=0 | 40 | 3.5 | 70.6 | 0.0292 | 0.0324+-0.0179 | 1.04 | 1.62 | run3-bol |
| 1 | J_DD_run1 | igen | igen | gamma0_cp_seq r=1 | 76 | 5.8 | 56.8 | 0.0477 | 0.0506+-0.0168 | 1.03 | 1.95 | run3-bol |
| 1 | J_DD_run1 | igen | igen | wrong_cp_seq r=3 | 393 | 15.8 | 25.3 | 0.1187 | 0.1373+-0.0206 | 1.22 | 2.22 | run3-bol |
| 1 | J_noDD_run1 | igen | nem | cp_seq r=3 | 393 | 15.9 | 26.4 | 0.1149 | 0.1327+-0.0190 | 1.21 | 1.91 | run3-bol |
| 1 | J_noDD_run1 | igen | nem | cp_seq r=4 | 522 | 21.0 | 19.3 | 0.1440 | 0.1678+-0.0157 | 1.28 | 2.12 | run3-bol |
| 1 | J_noDD_run1 | igen | nem | pen r=6 (pen!) | 682 | 27.4 | 15.7 | 0.1639 | 0.1886+-0.0133 | 1.28 | 1.50 | run3-bol |
| 1 | J_noDD_run1 | igen | nem | w_only r=0 | 40 | 3.5 | 71.8 | 0.0278 | 0.0311+-0.0172 | 1.04 | 1.58 | run3-bol |
| 1 | J_noDD_run1 | igen | nem | gamma0_cp_seq r=1 | 76 | 5.8 | 61.5 | 0.0408 | 0.0436+-0.0167 | 1.03 | 2.03 | run3-bol |
| 1 | J_noDD_run1 | igen | nem | wrong_cp_seq r=3 | 393 | 15.8 | 26.7 | 0.1137 | 0.1316+-0.0179 | 1.21 | 2.08 | run3-bol |
| 2 | J_DD_run2 | igen | igen | cp_seq r=3 | 393 | 15.9 | 27.2 | 0.1123 | 0.1279+-0.0053 | 1.19 | 1.88 | run3-bol |
| 2 | J_DD_run2 | igen | igen | cp_seq r=4 | 522 | 21.0 | 19.4 | 0.1434 | 0.1666+-0.0045 | 1.27 | 2.02 | run3-bol |
| 2 | J_DD_run2 | igen | igen | pen r=6 (pen!) | 682 | 27.4 | 14.8 | 0.1698 | 0.1970+-0.0166 | 1.30 | 1.46 | run3-bol |
| 2 | J_DD_run2 | igen | igen | w_only r=0 | 40 | 3.5 | 75.1 | 0.0239 | 0.0271+-0.0041 | 1.04 | 0.83 | run3-bol |
| 2 | J_DD_run2 | igen | igen | gamma0_cp_seq r=1 | 76 | 5.8 | 62.7 | 0.0392 | 0.0418+-0.0047 | 1.03 | 1.39 | run3-bol |
| 2 | J_DD_run2 | igen | igen | wrong_cp_seq r=3 | 393 | 15.8 | 28.4 | 0.1084 | 0.1249+-0.0069 | 1.20 | 1.90 | run3-bol |
| 2 | J_noDD_run2 | igen | nem | cp_seq r=3 | 393 | 15.9 | 31.3 | 0.0996 | 0.1165+-0.0017 | 1.21 | 1.79 | run3-bol |
| 2 | J_noDD_run2 | igen | nem | cp_seq r=4 | 522 | 21.0 | 22.4 | 0.1300 | 0.1520+-0.0026 | 1.26 | 1.96 | run3-bol |
| 2 | J_noDD_run2 | igen | nem | pen r=6 (pen!) | 682 | 27.4 | 17.8 | 0.1519 | 0.1765+-0.0146 | 1.28 | 1.32 | run3-bol |
| 2 | J_noDD_run2 | igen | nem | w_only r=0 | 40 | 3.5 | 76.2 | 0.0227 | 0.0260+-0.0036 | 1.04 | 0.89 | run3-bol |
| 2 | J_noDD_run2 | igen | nem | gamma0_cp_seq r=1 | 76 | 5.8 | 68.1 | 0.0323 | 0.0354+-0.0023 | 1.04 | 1.28 | run3-bol |
| 2 | J_noDD_run2 | igen | nem | wrong_cp_seq r=3 | 393 | 15.8 | 32.9 | 0.0951 | 0.1113+-0.0036 | 1.20 | 1.94 | run3-bol |
| 3 | J1_main12 | igen | nem | cp_seq r=1 | 147 | 8.1 | 48.6 | 0.0610 | 0.0725+-0.0058 | 1.14 | 1.70 | json |
| 3 | J1_main12 | igen | nem | cp_seq r=2 | 269 | 11.9 | 36.1 | 0.0869 | 0.1032+-0.0068 | 1.20 | 1.85 | json |
| 3 | J1_main12 | igen | nem | cp_seq r=3 | 393 | 15.9 | 26.6 | 0.1142 | 0.1334+-0.0138 | 1.23 | 1.86 | json |
| 3 | J1_main12 | igen | nem | cp_seq r=4 | 522 | 21.0 | 17.7 | 0.1523 | 0.1728+-0.0103 | 1.23 | 1.98 | json |
| 3 | J1_main12 | igen | nem | cp_seq r=6 | 807 | 29.3 | 10.3 | 0.2074 | 0.2314+-0.0030 | 1.24 | 2.14 | json |
| 3 | J1_main12 | igen | nem | pen r=3 (pen!) | 338 | 16.0 | 19.5 | 0.1432 | 0.1616+-0.0086 | 1.21 | 1.21 | json |
| 3 | J1_main12 | igen | nem | pen r=6 (pen!) | 682 | 27.4 | 15.2 | 0.1673 | 0.1972+-0.0145 | 1.34 | 1.47 | json |
| 3 | J1_main12 | igen | nem | w_only r=0 | 40 | 3.5 | 73.7 | 0.0255 | 0.0295+-0.0041 | 1.05 | 1.15 | json |
| 3 | J1_main12 | igen | nem | gamma0_cp_seq r=1 | 76 | 5.8 | 65.4 | 0.0356 | 0.0394+-0.0062 | 1.04 | 1.54 | json |
| 3 | J1_main12 | igen | nem | wrong_cp_seq r=3 | 393 | 15.8 | 26.3 | 0.1153 | 0.1352+-0.0133 | 1.24 | 1.99 | json |
| 3 | J1_main12 | igen | nem | w_delay_r3 r=0 | 40 | 15.9 | 54.0 | 0.0520 | 0.0556+-0.0117 | 1.04 | 0.31 | json |
| 3 | J1_main12 | igen | nem | w_delay_r4 r=0 | 40 | 21.0 | 46.4 | 0.0649 | 0.0687+-0.0187 | 1.04 | 0.26 | json |
| 3 | J2_A1 | igen | nem | cp_seq r=3 | 393 | 15.9 | 26.4 | 0.1150 | 0.1326+-0.0125 | 1.21 | 1.90 | json |
| 3 | J2_A1 | igen | nem | w_only r=0 | 40 | 3.5 | 74.5 | 0.0247 | 0.0290+-0.0037 | 1.05 | 0.99 | json |
| 3 | J2_A1 | igen | nem | gamma0_cp_seq r=1 | 76 | 5.8 | 65.1 | 0.0361 | 0.0390+-0.0076 | 1.04 | 1.58 | json |
| 3 | J2_A2 | igen | nem | cp_seq r=3 | 393 | 15.9 | 26.6 | 0.1144 | 0.1355+-0.0142 | 1.26 | 1.86 | json |
| 3 | J2_A2 | igen | nem | w_only r=0 | 40 | 3.5 | 74.3 | 0.0249 | 0.0291+-0.0051 | 1.05 | 1.07 | json |
| 3 | J2_A2 | igen | nem | gamma0_cp_seq r=1 | 76 | 5.8 | 65.2 | 0.0359 | 0.0397+-0.0063 | 1.05 | 1.61 | json |
| 3 | J2_notwirl | nem | nem | cp_seq r=3 | 393 | 15.9 | 37.6 | 0.0833 | 0.1018+-0.0080 | 1.23 | 1.14 | json |
| 3 | J2_notwirl | nem | nem | w_only r=0 | 40 | 3.5 | 77.1 | 0.0217 | 0.0258+-0.0025 | 1.05 | 0.86 | json |
| 3 | J2_notwirl | nem | nem | gamma0_cp_seq r=1 | 76 | 5.8 | 72.3 | 0.0272 | 0.0305+-0.0024 | 1.04 | 1.16 | json |
| 3 | J2_xpxm | igen | igen | cp_seq r=3 | 393 | 15.9 | 23.1 | 0.1271 | 0.1435+-0.0210 | 1.19 | 1.85 | json |
| 3 | J2_xpxm | igen | igen | w_only r=0 | 40 | 3.5 | 74.0 | 0.0253 | 0.0297+-0.0055 | 1.05 | 1.05 | json |
| 3 | J2_xpxm | igen | igen | gamma0_cp_seq r=1 | 76 | 5.8 | 58.5 | 0.0452 | 0.0486+-0.0094 | 1.04 | 1.53 | json |
| 3 | J2_xy4 | igen | igen | cp_seq r=3 | 393 | 15.9 | 27.1 | 0.1124 | 0.1292+-0.0130 | 1.20 | 1.86 | json |
| 3 | J2_xy4 | igen | igen | w_only r=0 | 40 | 3.5 | 74.0 | 0.0253 | 0.0295+-0.0039 | 1.05 | 0.99 | json |
| 3 | J2_xy4 | igen | igen | gamma0_cp_seq r=1 | 76 | 5.8 | 64.7 | 0.0365 | 0.0403+-0.0063 | 1.05 | 1.42 | json |
| 3 | J3_q15 | igen | nem | cp_seq r=2 | 384 | 17.9 | 14.0 | 0.1374 | 0.1576+-0.0052 | 1.30 | 1.88 | json |
| 3 | J3_q15 | igen | nem | cp_seq r=3 | 582 | 26.9 | 6.5 | 0.1985 | 0.2206+-0.0136 | 1.29 | 2.03 | json |
| 3 | J3_q15 | igen | nem | wrong_cp_seq r=3 | 582 | 26.7 | 6.7 | 0.1959 | 0.2175+-0.0122 | 1.28 | 2.07 | json |
| 3 | J3_q15 | igen | nem | w_only r=0 | 35 | 3.2 | 69.5 | 0.0244 | 0.0268+-0.0048 | 1.04 | 0.93 | json |
| 4 | J4_notwirl12 | nem | nem | cp_seq r=1 | 147 | 8.1 | 59.2 | 0.0441 | 0.0541+-0.0055 | 1.12 | 1.00 | json |
| 4 | J4_notwirl12 | nem | nem | cp_seq r=2 | 269 | 11.9 | 45.5 | 0.0668 | 0.0802+-0.0094 | 1.17 | 1.07 | json |
| 4 | J4_notwirl12 | nem | nem | cp_seq r=3 | 393 | 15.9 | 37.9 | 0.0826 | 0.0994+-0.0097 | 1.21 | 1.05 | json |
| 4 | J4_notwirl12 | nem | nem | cp_seq r=4 | 522 | 21.0 | 27.3 | 0.1120 | 0.1336+-0.0074 | 1.26 | 1.29 | json |
| 4 | J4_notwirl12 | nem | nem | cp_seq r=6 | 807 | 29.3 | 18.3 | 0.1488 | 0.1746+-0.0073 | 1.30 | 1.28 | json |
| 4 | J4_notwirl12 | nem | nem | pen r=3 (pen!) | 338 | 16.0 | 31.4 | 0.0993 | 0.1171+-0.0132 | 1.22 | 1.04 | json |
| 4 | J4_notwirl12 | nem | nem | pen r=6 (pen!) | 682 | 27.4 | 24.8 | 0.1207 | 0.1445+-0.0063 | 1.29 | 1.18 | json |
| 4 | J4_notwirl12 | nem | nem | w_only r=0 | 40 | 3.5 | 77.9 | 0.0209 | 0.0240+-0.0013 | 1.04 | 0.88 | json |
| 4 | J4_notwirl12 | nem | nem | gamma0_cp_seq r=1 | 76 | 5.8 | 72.3 | 0.0271 | 0.0304+-0.0025 | 1.04 | 1.15 | json |
| 4 | J4_notwirl12 | nem | nem | wrong_cp_seq r=3 | 393 | 15.8 | 39.8 | 0.0784 | 0.0928+-0.0094 | 1.18 | 1.19 | json |
| 4 | J4_notwirl12 | nem | nem | w_delay_r3 r=0 | 40 | 15.9 | 56.9 | 0.0474 | 0.0499+-0.0078 | 1.03 | 0.23 | json |
| 4 | J4_notwirl12 | nem | nem | w_delay_r4 r=0 | 40 | 21.0 | 50.3 | 0.0580 | 0.0604+-0.0102 | 1.03 | 0.19 | json |
| 4 | J4_ref12 | igen | nem | cp_seq r=3 | 393 | 15.9 | 27.1 | 0.1123 | 0.1296+-0.0145 | 1.21 | 1.88 | json |
| 4 | J4_ref12 | igen | nem | w_only r=0 | 40 | 3.5 | 75.9 | 0.0230 | 0.0260+-0.0033 | 1.04 | 1.06 | json |
| 5 | J5_m3test | nem | nem | w_only r=0 | 40 | 3.5 | 77.4 | 0.0215 | 0.0238+-0.0053 | 1.03 | 0.69 | json |
| 5 | J5_m3test | nem | nem | cp_seq r=3 | 393 | 15.9 | 38.6 | 0.0809 | 0.0961+-0.0083 | 1.19 | 1.02 | json |
| 5 | J5_m3test | nem | nem | w_idle_16us r=0 | 40 | 19.5 | 46.4 | 0.0650 | 0.0677+-0.0285 | 1.03 | 0.16 | json |
| 5 | J5_m3test | nem | nem | cp_seq_stretch2 r=3 | 393 | 29.5 | 17.4 | 0.1540 | 0.1688+-0.0211 | 1.16 | 1.28 | json |
| 5 | J5_m3test | nem | nem | w_idle_8us r=0 | 40 | 11.5 | 55.9 | 0.0490 | 0.0515+-0.0236 | 1.03 | 0.23 | json |
| 5 | J5_m3test | nem | nem | cp_seq r=6 | 807 | 29.3 | 19.5 | 0.1430 | 0.1684+-0.0055 | 1.30 | 1.22 | json |
| 5 | J5_m3test | nem | nem | w_idle_32us r=0 | 40 | 35.5 | 33.6 | 0.0932 | 0.0960+-0.0376 | 1.02 | 0.10 | json |
| 5 | J5_m3test | nem | nem | cp_seq_stretch3 r=3 | 393 | 43.1 | 7.7 | 0.2402 | 0.2494+-0.0368 | 1.07 | 1.49 | json |
| 5 | J5_m3test | nem | nem | w_idle_48us r=0 | 40 | 51.5 | 24.9 | 0.1204 | 0.1246+-0.0428 | 1.04 | 0.08 | json |
| 5 | J5_m3test | nem | nem | cp_seq r=8 | 1089 | 40.9 | 12.0 | 0.1911 | 0.2194+-0.0158 | 1.30 | 1.15 | json |
| 6 | J6_newinst12 | nem | nem | cp_seq r=3 | 393 | 15.9 | 37.8 | 0.0828 | 0.0994+-0.0078 | 1.21 | 1.16 | json |
| 6 | J6_newinst12 | nem | nem | pen r=3 (pen!) | 338 | 16.0 | 32.8 | 0.0953 | 0.1130+-0.0178 | 1.22 | 1.21 | json |
| 6 | J6_newinst12 | nem | nem | w_only r=0 | 40 | 3.5 | 77.1 | 0.0217 | 0.0252+-0.0031 | 1.04 | 0.74 | json |
| 7 | J7_pen_lam12 | nem | nem | cp_seq r=3 | 393 | 15.9 | 36.5 | 0.0860 | 0.1027+-0.0094 | 1.21 | 1.17 | json |
| 7 | J7_pen_lam12 | nem | nem | pen_lam0.5gmax r=3 (pen!) | 338 | 16.0 | 9.8 | 0.2129 | 0.2086+-0.0252 | 0.96 | 0.40 | json |
| 7 | J7_pen_lam12 | nem | nem | pen_lam0.5gmax r=6 (pen!) | 682 | 27.4 | 12.8 | 0.1844 | 0.2105+-0.0166 | 1.28 | 1.16 | json |
| 7 | J7_pen_lam12 | nem | nem | pen_lamgmax+1 r=3 (pen!) | 338 | 16.0 | 21.4 | 0.1341 | 0.1474+-0.0263 | 1.15 | 0.68 | json |
| 7 | J7_pen_lam12 | nem | nem | pen r=3 (pen!) | 338 | 16.0 | 31.2 | 0.1000 | 0.1123+-0.0206 | 1.14 | 1.07 | json |

### T7. Modellillesztes (utolagos; p_reg_mean-re es p_joint-ra; N: 1000 CZ, t: 10 us egysegben)

**tw (J1_main12, 3. futas) | p_reg_mean**

| modell | egyutthatok (c0, N, t) | RMS(p) | chi2 | AIC |
|---|---|---|---|---|
| L_N+t | 0.0139, 0.2041, 0.0223 | 0.0063 | 56.5 | -125.9 |
| L_N | 0.0275, 0.2654 | 0.0130 | 244.6 | -108.9 |
| L_t | 0.0010, 0.0691 | 0.0308 | 1369.1 | -86.5 |
| E2_N+t | -0.0171, -0.5642, -0.0509 | 0.0024 | 8.6 | -150.4 |
| E2_N | -0.0465, -0.7061 | 0.0120 | 209.2 | -110.9 |
| E2_t | 0.0028, -0.1536 | 0.0321 | 1488.2 | -85.4 |
| E1_N+t | -0.0113, -0.2375, -0.0239 | 0.0041 | 24.1 | -137.0 |
| E1_N | -0.0256, -0.3036 | 0.0123 | 219.4 | -110.3 |
| E1_t | 0.0007, -0.0737 | 0.0312 | 1402.7 | -86.2 |

**tw (J1_main12, 3. futas) | p_joint**

| modell | egyutthatok (c0, N, t) | RMS(p) | chi2 | AIC |
|---|---|---|---|---|
| L_N+t | 0.0111, 0.1705, 0.0224 | 0.0035 | 18.0 | -140.8 |
| L_N | 0.0248, 0.2320 | 0.0120 | 207.2 | -111.0 |
| L_t | 0.0003, 0.0614 | 0.0254 | 933.6 | -91.5 |
| E2_N+t | -0.0146, -0.4514, -0.0500 | 0.0024 | 8.4 | -150.7 |
| E2_N | -0.0436, -0.5907 | 0.0119 | 205.4 | -111.2 |
| E2_t | 0.0031, -0.1359 | 0.0265 | 1015.1 | -90.4 |
| E1_N+t | -0.0092, -0.1948, -0.0237 | 0.0022 | 7.3 | -152.5 |
| E1_N | -0.0234, -0.2603 | 0.0118 | 201.1 | -111.4 |
| E1_t | 0.0009, -0.0651 | 0.0258 | 961.2 | -91.1 |

**nt (J4_notwirl12, 4. futas) | p_reg_mean**

| modell | egyutthatok (c0, N, t) | RMS(p) | chi2 | AIC |
|---|---|---|---|---|
| L_N+t | 0.0103, 0.1339, 0.0218 | 0.0047 | 31.6 | -133.5 |
| L_N | 0.0236, 0.1937 | 0.0121 | 210.3 | -110.9 |
| L_t | 0.0018, 0.0524 | 0.0203 | 596.7 | -97.3 |
| E2_N+t | -0.0149, -0.3427, -0.0482 | 0.0035 | 17.8 | -141.0 |
| E2_N | -0.0428, -0.4771 | 0.0118 | 202.7 | -111.3 |
| E2_t | 0.0002, -0.1165 | 0.0209 | 631.8 | -96.6 |
| E1_N+t | -0.0089, -0.1506, -0.0229 | 0.0039 | 22.3 | -138.0 |
| E1_N | -0.0226, -0.2141 | 0.0119 | 204.4 | -111.2 |
| E1_t | -0.0007, -0.0555 | 0.0205 | 609.3 | -97.0 |

**nt (J4_notwirl12, 4. futas) | p_joint**

| modell | egyutthatok (c0, N, t) | RMS(p) | chi2 | AIC |
|---|---|---|---|---|
| L_N+t | 0.0086, 0.0992, 0.0219 | 0.0030 | 12.6 | -145.4 |
| L_N | 0.0221, 0.1594 | 0.0116 | 194.0 | -111.9 |
| L_t | 0.0024, 0.0446 | 0.0149 | 322.3 | -105.3 |
| E2_N+t | -0.0135, -0.2455, -0.0479 | 0.0025 | 9.2 | -149.5 |
| E2_N | -0.0412, -0.3795 | 0.0116 | 194.5 | -111.9 |
| E2_t | -0.0017, -0.0987 | 0.0154 | 341.6 | -104.5 |
| E1_N+t | -0.0077, -0.1099, -0.0229 | 0.0026 | 9.7 | -148.9 |
| E1_N | -0.0214, -0.1734 | 0.0116 | 193.2 | -112.0 |
| E1_t | -0.0016, -0.0470 | 0.0151 | 330.1 | -105.0 |

**Stretch-teszt (5. futas, twirling nelkul; a stretch aramkorok NINCSENEK a tanitoban)**

A: tanito = w_only, KM r=3,6,8 (kollinearis N~t) (n_tanito=4); stretch2/stretch3 mert p_reg: [0.1688, 0.2494]

| modell | RMS tanito | stretch2 hiba | stretch3 hiba |
|---|---|---|---|
| L_N+t | 0.0026 | -0.0832 | -0.1702 |
| L_N | 0.0026 | -0.0768 | -0.1575 |
| L_t | 0.0044 | -0.0044 | -0.0135 |
| E2_N+t | 0.0016 | +0.0044 | -0.0158 |
| E2_N | 0.0034 | -0.0705 | -0.1512 |
| E2_t | 0.0017 | +0.0004 | -0.0223 |
| E1_N+t | 0.0008 | -0.0462 | -0.1000 |
| E1_N | 0.0014 | -0.0742 | -0.1549 |
| E1_t | 0.0021 | -0.0022 | -0.0171 |

B: tanito = A + w_idle 8/16/32/48 us (N=40, t valtozik) (n_tanito=8); stretch2/stretch3 mert p_reg: [0.1688, 0.2494]

| modell | RMS tanito | stretch2 hiba | stretch3 hiba |
|---|---|---|---|
| L_N+t | 0.0037 | -0.0468 | -0.1003 |
| L_N | 0.0289 | -0.0519 | -0.1326 |
| L_t | 0.0409 | -0.0526 | -0.0942 |
| E2_N+t | 0.0039 | -0.0419 | -0.0983 |
| E2_N | 0.0298 | -0.0504 | -0.1311 |
| E2_t | 0.0408 | -0.0579 | -0.1048 |
| E1_N+t | 0.0033 | -0.0446 | -0.0993 |
| E1_N | 0.0292 | -0.0513 | -0.1320 |
| E1_t | 0.0406 | -0.0548 | -0.0987 |

**A 4. futas (twirling nelkuli) illesztesei -> 5. futas (masik nap), nem tanito**

| aramkor | mert p_reg | L_N+t | L_N | L_t | E2_N+t | E2_N | E2_t | E1_N+t | E1_N | E1_t |
|---|---|---|---|---|---|---|---|---|---|---|
| w_only r=0 (CZ 40, 3.5 us) | 0.0238 | 0.0232 | 0.0314 | 0.0202 | 0.0222 | 0.0300 | 0.0199 | 0.0227 | 0.0307 | 0.0200 |
| cp_seq r=3 (CZ 393, 15.9 us) | 0.0961 | 0.0974 | 0.0997 | 0.0850 | 0.1011 | 0.1029 | 0.0842 | 0.0991 | 0.1012 | 0.0848 |
| cp_seq_stretch2 r=3 (CZ 393, 29.5 us) | 0.1688 | 0.1270 | 0.0997 | 0.1565 | 0.1265 | 0.1029 | 0.1452 | 0.1268 | 0.1012 | 0.1515 |
| cp_seq r=6 (CZ 807, 29.3 us) | 0.1684 | 0.1820 | 0.1799 | 0.1554 | 0.1755 | 0.1740 | 0.1444 | 0.1792 | 0.1774 | 0.1505 |
| cp_seq_stretch3 r=3 (CZ 393, 43.1 us) | 0.2494 | 0.1567 | 0.0997 | 0.2279 | 0.1502 | 0.1029 | 0.1973 | 0.1537 | 0.1012 | 0.2133 |
| cp_seq r=8 (CZ 1089, 40.9 us) | 0.2194 | 0.2450 | 0.2345 | 0.2162 | 0.2214 | 0.2151 | 0.1893 | 0.2340 | 0.2256 | 0.2034 |
