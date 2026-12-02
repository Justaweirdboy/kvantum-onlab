# Kényszermegőrző QAOA mint Metropolis–Hastings-javaslat (kvantummal segített MCMC), szimulációban

Gépidő nélküli szimuláció (2026-11-29). Minden szkript és JSON ebben a mappában van (`d2d_qaoa/hullam2/mcmc/`), meglévő projektfájlt nem módosítottam, hardvert nem hívtam. Magyarázat a mappa végén.

## Ítélet röviden

1. **A javaslat szimmetrikus, ahol a levezetés szerint kell.** A palindrom keverő–költség–keverő alakra és a többször ismételt változatra Q = Qᵀ gépi pontossággal teljesül (≤ 3·10⁻¹⁶), de **csak, ha a keverő valós szimmetrikus.** A projekt soros élsorrendű keverője nem az: ott a Q-aszimmetria 1,4–3,6·10⁻² (és a projekt változó szögű rámpájáé ~2–5·10⁻²). Tükrözött élsorrenddel (Mᵀ·D·M) újra szimmetrikus. A feladat szövege szerint a Layden-féle exakt időfejlődés „nem szimmetrikus Trotter nélkül”; ez **fordítva igaz**: exp(−itH) valós szimmetrikus H-ra szimmetrikus, és az elsőrendű Trotter-sorozat (D·M)ⁿ is (a diagonális fázisokkal való konjugálás |U|-t nem változtatja). Az egyetlen valódi hiba a nem palindrom, változó szögű réteglánc és a nem szimmetrikus keverő.
2. **Triviális eset megerősítve.** D(γ/2)·M(β)·D(γ/2): Q a γ-tól gépi pontossággal független (≤ 1,4·10⁻¹⁶, γ = 0…5), és egyenlő a regiszterenkénti |M|² szorzatával. A keverő–költség–keverő (M D M) γ-függő (max. Q-eltérés 0,09–0,31).
3. **Rés-kitevők (δ ∝ 3^(−k·p), T = 1 absz. egység, p = 3…{{pmax}}; p = 7: 8 példány, csökkentett rács):** kvantum, **rácsoptimum (optimista)**: Q-a {{ex:1.0:a_best}}, Q-b {{ex:1.0:b_best}}, Q-c {{ex:1.0:c_best}}; **rögzített, előre választott beállítással**: Q-a {{ex:1.0:a_fixed}}, Q-b {{ex:1.0:b_fixed}}, Q-c {{ex:1.0:c_fixed}}; **egyenletes {{ex:1.0:egyenletes}}** (Layden 0,948); **lokális hőfürdő {{ex:1.0:lokalis_hofurdo}}** (Layden 0,94); a γ = 0 klasszikus szorzatjavaslat {{ex:1.0:a_gamma0}}. Layden kvantumra: 0,264. **A kvantum-előny a kitevőben nem reprodukálódik:** a rácsoptimum ~0,5–0,6 (nem 0,26), a rögzített beállításé 0,8–1,3 (Q-a, Q-c nagyobb, Q-b az egyenletessel egyező), a lokális k pedig ≤ 0 (nem 0,94). A kitevők a T-vel lefelé mennek (T = 0,5: ~0,7, T = 4: ~0,2), ami a „hidegebb → nagyobb k” Layden-képpel egyezik, de a mérettartomány (p ≤ 7) kicsi. Abszolút résben a rácsoptimum p = 7, T = 1-nél ~7×-ese az egyenletesének és ~10×-ese a lokális hőfürdőének; a γ = 0 szorzatjavaslat ebből ~2,4× az egyenleteshez képest, a költségréteg további ~2–3×-ot ad, de csak példányonként hangolt (γ, β) mellett; a **rögzített** Q-a p = 7-en már az egyenletessel azonos (0,0014 vs 0,0013), Q-c rosszabb.
4. **Találati idő** (p = {{pmax}}, egyenletes kezdés, legjobb T, 1 javaslat = 1 költségkiértékelés = 1 lövés): 1-opt {{hit:max:1-opt}}; SA {{hit:max:SA ujrahangolt (p-re, kivalaszto seedeken)}} (p-ra újrahangolva; a hullam1-es p = 4-re hangolt SA {{hit:max:SA hangolt (L=10)}}, a projekt 3000 lépéses SA-ja {{hit:max:SA projekt (3000 lepes)}}); QAOA-mintavétel r = 3: {{hit:max:QAOA r=3 mintavetel}}, r = 12: {{hit:max:QAOA r=12 mintavetel}} lövés; **MH lokális hőfürdő {{hit:max:MH lokalis hofurdo [legjobb T]}}** (klasszikus, csak T-t hangolva); **MH kvantumjavaslat, rögzített beállítás:** Q-a {{hit:max:MH Q-a MDM fixed [legjobb T]}}, Q-b {{hit:max:MH Q-b (MDM)^2 fixed [legjobb T]}}, Q-c {{hit:max:MH Q-c Layden fixed [legjobb T]}}; **rácsoptimum (példányonként és T-nként választott, optimista):** Q-a {{hit:max:MH Q-a MDM racs-opt [legjobb T]}}, Q-b {{hit:max:MH Q-b (MDM)^2 racs-opt [legjobb T]}}, Q-c {{hit:max:MH Q-c Layden racs-opt [legjobb T]}}. **A rögzített MH-javaslat 1,8–5×-ese az 1-optnak és az SA-nak; a példányonként hangolt (orákulum) rácsoptimum az 1-opt/SA ~0,5–0,8-szorosa, de a klasszikus lokális hőfürdős MH (csak T hangolva) ~ugyanott van ({{hit:max:MH lokalis hofurdo [legjobb T]}}).** Tehát az MH-javaslat optimalizálóként nem nyer megbízhatóan; a hangolási költség a kvantum oldalon nincs benne. A sima QAOA-mintavétel (r = 12) mintánként nagyságrendekkel jobb (ez a hullam1 QAOA-mintavételi eredménye, nem az MH-é).
5. **Zaj:** a regiszterenkénti bitfordítás az állandósult eloszlást alig mozdítja (TV ≤ 0,005), a találati idő a lassulás **1/érvényes-arány** (p = 0,05: 1,8–2,4×, p = 0,10: 3,2–5,9×, p = 4…6). Qubitenként eltérő csillapítás + kiolvasási hiba: TV = 1,4–4,3%, az optimum állandósult súlya ≤ 3%-kal változik; homogén csillapításnál TV ≈ 0 (≤ 2·10⁻⁴), ahogy várható. Kapuszintű, p = 3-as sűrűségmátrix-ellenőrzés közben csillapítással: TV 0,5–1%, tehát a kimeneti modell felső becslés.
6. **QPU:** 81 × 250 lövés = 20 250 lövés/példány ≈ 6,1 s lövésidő + 2 s/job → **~8 s példányonként egy 81 áramkörös jobbal (16 s 2 példányra); 81 külön jobbal ~168 s/példány.** 250 lövés/sor elég a **rés** nagyságrendjének és a találati időnek a becslésére (szimmetrizált Q^-ra a gap torzítása ≤ 8%, 10–90%-os sáv 18–66%), a rés **kitevőjéhez** viszont több méret (p = 3, 5) kellene.

## 1. Beállítás

- Állapottér: p pár, regiszterenként egy-gerjesztéses 3 qubites tér (két csatorna + elutasítás), N = 3^p; költség `d2d_v2`/`d2d_scale.cost_table` (egész értékű, a legkisebb nem nulla költségrés 1; σ_C ≈ 10–19).
- Példányok: `V.make_instance_v2(p, 2, 5000+i)`, p = 3…{{pmax}}; **n = 10 példány p ≤ 6-ra, p = 7-re 8 példány**, mert egy p = 7 példány rácskeresése 3–10 percig tartott a megosztott gépen, és a 3 órás keretet nem lehetett túllépni (szűkítés). Ezek nem a projekt szűrt példányai (a szűrő: mohó nem optimális, p_véletlen ≤ 2%); a szeedek a projektéitől és a kiválasztó seedektől (3000+) is különböznek.
- Szimulátor-validálás: a projekt `Sim.probs`-ával a p = 4, seed 2000 példányon a q3, q12, 1-opt találati arány és kiértékelés egyező (a gyári `scale_m2.json` értékekkel).
- Keverő: **exakt** exp(−iβH_M), H_M = −Σ(XX+YY), egy regiszteren (egy-gerjesztéses szektor) exp(2iβ(J−I)), valós szimmetrikus generátor. A projekt `Sim.mixer` élenként sorban szorzott változata más (és nem szimmetrikus); lásd 2. fejezet.
- Javaslatok: **Q-a** M(β)·D(γ)·M(β); **Q-b** (M D M)², azonos szögekkel; **Q-c** exakt exp(−it(α·H_C/‖H_C‖ + (1−α)·H_M)), ‖H_C‖ = max|c|, egy `eigh` α-nként; Q[s,s′] = |⟨s′|U|s⟩|², teljes 3^p × 3^p mátrix. A D = exp(−iγ·c) a nyers költségen (γ egy ciklus 2π, a költség egész).
- Rácsok: γ ∈ {0, 0,05, 0,15, 0,4, 1, 2, 3,14}, β ∈ {±0,45, ±0,3, ±0,15, ±0,07}; Layden: α ∈ {0,6; 0,8; 0,9; 0,95; 0,98}, t ∈ {0,5; 2; 8; 30; 100}. (Q(γ,β) = Q(−γ,−β) és β periódus π/3, így γ ∈ [0, π] a β két előjelével az egész tér.) **p = 7-re csökkentett rács** (γ ∈ {0; 0,15; 0,4; 1}, α ∈ {0,9; 0,95; 0,98}, t ∈ {8, 30, 100}, T ≥ 0,5); az illesztésekben a „rácsoptimum” minden p-re ugyanazt a részrácsot használja (`*_bestfull` a JSON-ban a teljes rácsé, p ≤ 6).
- **Rögzített beállítás:** a projekt p = 4 kiválasztó példányain (seed 3000–3004) a T ∈ {0,5; 1; 2; 4} átlagos log-rését maximalizáló pont, minden p-re változatlanul: {{FIXED}} (Q-a, Q-b: (γ, β); Q-c: (α, t)). A Q-c-é a rács szélén van (α = 0,98), tehát a rács túl szűk lehet.
- Hőmérséklet: **T abszolút egység** (T = 0,5…4; a legkisebb nem nulla költségrés 1, σ_C ≈ 15, tehát T ≈ 0,03–0,27 σ_C), és külön **T = τ·σ_C** (τ = 0,05…0,4, példányonként). A T = 0,1 × 1 és az az alatti hőmérséklet kimarad: a lokális javaslat rése ott 10⁻⁹ alá megy, és a dupla pontosságú sajátértékszámítás (hiba ~10⁻¹⁶) már nem ad megbízható rést (T = 0,25-nél a lokális rés 10⁻¹³…10⁻⁹, ezeket nem használom, de a JSON-ban megvan).
- Rés: δ = 1 − max(λ₂, |λ_min|) a π-szimmetrizált MH-mátrixból (a lánc konvergenciaütemét adja, a lazy-képpel szemben nincs +1/2 átskálázás). A JSON-ban az 1 − λ₂ is megvan (`*_l2`); a lokális és a Q-a szimmetrikus eseteiben a kettő ritkán tér el.
- Kitevő: log(geometriai átlag δ) ~ a − k·ln3·p, 95%-os bootstrap-CI a példányokon (példányokat p-nként újramintázva). A **2^(−k′n), n = 3p** alak k′ = k·ln3/(3 ln2) ≈ 0,53·k; Layden k-i (0,264; 0,94; 0,948) a 2^n állapottérre vonatkoznak, tehát **az összehasonlítható mennyiség a 3^p-ben mért k, nem a qubitszám szerinti**. Mi 3^(−kp)-t jelentünk.
- Klasszikus összehasonlítók: egyenletes új állapot; lokális, egy véletlen regiszter **hőfürdős** újrasorsolása (ez önmagában π-reverzibilis lánc, nincs MH-lépés); lokális egyenletes újrasorsolás + Metropolis; **γ = 0 szorzatjavaslat** (Q = ∏|M(β)|², regiszterenkénti független „maradj / ugorj” valószínűséggel, β-optimális; ez a klasszikus kontroll a költségréteg hatásához).
- Christmann és mtsai (arXiv:2411.17821, a HTML-változat alapján): nem új klasszikus szabály, hanem Layden áramkörének **MPS/TEBD-közelítése** (χ = 2…16), ahol a csonkítás megtöri a szimmetriát, és az elfogadást a Φ = Q(s|s′)/Q(s′|s) korrekciós taggal kell javítani. Ezen a mérettel (3^7 = 2187 amplitúdó, a teljes mátrix exakt) a csonkítás értelmetlen: az exakt Q-c a χ → ∞ határeset. A csonkított MPS-t **nem** valósítottam meg; a Φ-korrekciós MH-lépés (`mh_P(..., hastings=True)`) megvan, és a QPU-becslésnél a Q^-ra használom.

## 2. Szimmetria- és trivialitás-ellenőrzés (`checks.py`, `checks.json`)

{{CHECKS}}

Következtetések (p = 3…6, γ = 0,9, β = 0,23, a Layden-pont α = 0,9, t = 3):

- **Q-a és Q-b szimmetrikus** (≤ 3·10⁻¹⁶) és kettős sztochasztikus, ha a keverő valós szimmetrikus. Levezetés: U = Mᵀ·D·M = M·D·M = Uᵀ.
- **A projekt soros élsorrendű keverője (élenként kiszorzott forgatások) nem szimmetrikus** (max|M−Mᵀ| = 0,22), ezért M D M-ben Q nem szimmetrikus. A kvantumáramkörben ennek javítása az élsorrend tükrözése a költségréteg után (Mᵀ D M): ez 1,4·10⁻¹⁶-ra visszaviszi az aszimmetriát. A projekt rendes (változó szögű, nem palindrom) rámpája **nem** szimmetrikus javaslat.
- **A Q-c exakt időfejlődés szimmetrikus** (valós szimmetrikus H). **Az elsőrendű Trotter is szimmetrikus a Q-ra**, mert (D M)ⁿ = D (M D)ⁿ D⁻¹ és a diagonális fázis-konjugálás a |U| abszolút értékeket nem változtatja; a Trotter-hiba pedig n-nel 1/n szerint csökken (n = 48-nál 10⁻⁵-nél kisebb). Tehát a feladat előfeltevése („Trotter nélkül nem szimmetrikus”) nem igaz ebben a rendszerben; a szimmetriát csak változó szögek, nem palindrom sorrend vagy nem szimmetrikus keverő töri meg.
- **Triviális eset:** D(γ/2) M D(γ/2) → Q γ-független és szorzatalakú (a regiszterek függetlenek). M D M → nem triviális.

## 3. Spektrális rés

Rés = 1 − max|λ| a Q-ból, MH-lánccal (Metropolis-szabály, szimmetrikus javaslatnak véve), T abszolút egységben, a példányok geometriai átlaga. „opt” = a rács legjobb pontja példányonként és T-nként (optimista), „fix” = a p = 4-en kiválasztott rögzített beállítás.

**T = 1** (p = 3…{{pmax}}):

{{GAP1}}

**T = 2:**

{{GAP2}}

Kitevők, δ ∝ 3^(−kp), 95%-os CI zárójelben (Layden: 0,264 kvantum, 0,94 lokális, 0,948 egyenletes):

{{EXP}}

Hőmérséklet-normalizálás T = τ·σ_C (példányonként), csak rögzített beállítások és klasszikus javaslatok:

{{SEXP}}

Megállapítások:

- **Az egyenletes javaslat k-ja 0,84 (T = 1), 0,92 (T = 0,5)**, Layden 0,948-ához közelít, ahogy T csökken: az illesztési eljárás rendben van.
- **A rácsoptimális kvantumjavaslat k-ja kisebb**, mint az egyenleteseé minden T-n (T = 1: 0,54–0,62 vs 0,84; T = 4: 0,18–0,26 vs 0,48), de **nem közelíti Layden 0,264-ét T = 1-nél**; a CI-k a példányok szerint keskenyek, a kitevő viszont a rács (példányonként és T-nként választott legjobb pont), a méretek (p ≤ 7) és a részrács megválasztásától is függ, ezt a CI nem fedi.
- **A rögzített beállítás k-ja ≥ az egyenleteseé** (Q-a, Q-c), Q-b-é ≈ az egyenleteseé: a p = 4-en kiválasztott pont nem viszi át a rés-skálázást, p = 7-en a rögzített Q-a rése már az egyenletesével egyenlő. A rácsoptimum nem rögzíthető előre; ez az optimista és a valós szám közötti hézag. Layden minden n-re újrahangol.
- **A γ = 0 klasszikus szorzatjavaslat** (regiszterenkénti független „maradj / ugorj”) már k = 0,61 (T = 1; a rácsoptimális Q-a 0,54) és abszolút résben ~2,4× az egyenleteshez képest (p = 7, T = 1); a költségréteg további, hangolt nyeresége ~2–3× (p = 7, T = 1: Q-a opt {{gap:1.0:max:a_best}}, γ = 0 opt {{gap:1.0:max:a_gamma0}}, egyenletes {{gap:1.0:max:egyenletes}}, lokális hőfürdő {{gap:1.0:max:lokalis_hofurdo}}). **A kitevő-javulás tehát nagyrészt nem kvantumhatás**: a γ = 0 kontroll k-ja a rácsoptimális Q-a-éval megegyező tartományban van (0,61 vs 0,54; T = 4-en 0,30 vs 0,18).
- **A lokális javaslat k-ja ezeken a méreteken nem ~0,94, hanem ≤ 0** (a rés p-vel nő T ≥ 1-nél, T = 4-en ~0,1). Ez ellentmond Layden 0,94-ének, tehát a „kvantum vs lokális” kitevő-összevetés ezeken a méreteken nem végezhető el tisztán. Lehetséges okok (nem vizsgáltam külön): a p ≤ 7 mérettartomány, ahol a rés a példánytól függően nagyon változó; a költség páronkénti, nem Ising/SK-szerű struktúrája; a T abszolút egységben rögzített (σ_C-hez normálva is ≤ 0). Abszolút rés- és találatiidő-értékben a kvantumjavaslat rácsoptimuma a lokálisét többszörösen meghaladja (T = 1, p = 7: ~10×).

## 4. Optimalizálási mérce: várható találati idő

Egyenletes kezdőállapotból, pontos (lineáris egyenlet) várható lépésszám az optimum-halmazig; 1 lépés = 1 javaslat = 1 költségkiértékelés = 1 lövés. T ∈ {0,5; 1; 2; 4; 8; 16; ∞}, a „legjobb T” példányonként. Az 1-opt: kiértékelés/újraindítás ÷ újraindításonkénti találati arány (egyenletes kezdés a 3^p állapotból); SA: 400 független lánc átlagos első találata; „SA hangolt” = a `hullam1/merokeret` hangolt paraméterei [L = 10, T 0,05 → 0,005], „SA projekt” = `d2d_scale.sa_table` beállítása (3000 lépés, γ_max → 0,1); QAOA: 1/P(opt) a projekt rögzített rámpájával (r = 3: dg 2,05, db 0,245; r = 12: 2,37, 0,175), a projekt szekvenciális keverőjével (a `Sim`), geometriai átlag a példányokon.

{{HIT}}

(A „fixed” a rögzített beállítás, „racs-opt” a rács legjobb pontja példányonként és T-nként, ezért optimista; p = 7-en a rács csak a rögzített pont és a rés-optimális pontok, ezért ott az optimista szám gyengébb.)

- **Rögzített beállítással az MH-javaslat nem veri az 1-optot és az SA-t** (p = {{pmax}}: 1,8–5×-os hátrány), és a méretskálázása rosszabb (k_hit: Q-a {{hitk:MH Q-a MDM fixed [legjobb T]}}, Q-b {{hitk:MH Q-b (MDM)^2 fixed [legjobb T]}}, Q-c {{hitk:MH Q-c Layden fixed [legjobb T]}}, szemben az 1-opt {{hitk:1-opt}}-jával; a 3^(k·p) illesztés p = 3…{{pmax}}).
- **Az orákulum-hangolt rácsoptimum k_hit-je ({{hitk:MH Q-a MDM racs-opt [legjobb T]}}–{{hitk:MH Q-c Layden racs-opt [legjobb T]}}) az 1-opté és a lokális hőfürdős MH-é ({{hitk:MH lokalis hofurdo [legjobb T]}}) körüli**, vagyis nincs kimutatható skálázási előny a klasszikus lokális MH-hoz képest; p = 7-en a rácsoptimum a lokális hőfürdőnél ~1,0–1,4×-esen jobb. Ez egy felső becslés (példányonként ~56 beállítás × 7 T közül a legjobb), amit előre nem lehet tudni.
- Az SA a hullam1 p = 4-re hangolt paramétereivel p = 6–7-en gyengül; **p-ra újrahangolva (kiválasztó seedeken, `sa_tune.py`) p = 7-en az 1-optéval azonos ({{hit:max:SA ujrahangolt (p-re, kivalaszto seedeken)}} vs {{hit:max:1-opt}})**, így a „SA ellen” mérce az újrahangolt sor.
- **A sima QAOA-mintavétel (r = 12) a találati idő szempontjából messze az MH felett van** (p = {{pmax}}: {{hit:max:QAOA r=12 mintavetel}} lövés), de ez az időszámlálás mintánként ideális, zajmentes és az 1-opt/SA-val szemben a mintapontozáson kívül nem számol QPU-időt; az MH-nak minden lépéshez szintén 1 lövés + 1 kiértékelés kell.
- Fordított hőmérséklet-függés: az egyenletes javaslat találati ideje T-től független (N/n_opt); a lokális javaslatoké T-ben U-alakú, a kvantumjavaslatoké lapos (T ≈ 1–2 a legjobb), tehát a találati időnél a legjobb T melegebb, mint a rés-táblák T-je.

## 5. Zaj

Modell (a mért kimeneti csatorna, a 3 qubites regiszter kimenetére):

- **Bitfordítás** qubitenként p-vel; regiszter túlélése f(p) = (1−p)³ + 2p²(1−p); a másik két érvényes állapotba p²(1−p). A p effektív értéke a `twirl_streif.md`-ből: KM r = 1: ≈ 0,05, r = 3: ≈ 0,10 (M D M a kettő között van, ezért 0,02 / 0,05 / 0,10-et mértem).
- **Aszimmetrikus csillapítás + kiolvasás:** qubitenkénti csillapítás a_j = a·{0,5; 1; 1,5} (véletlen permutációban, regiszterenként), kiolvasási hiba P(0|1) = 0,03, P(1|0) = 0,01; a = 0,05 és 0,10.
- Az érvénytelen kimenet (nem egy-gerjesztéses regiszter) elutasított lépés; az MH-szabály **szimmetrikus** javaslatot feltételez, tehát az állandósult eloszlás π̃ ≠ Gibbs. TV = ½Σ|π̃ − Gibbs| a tényleges (nem reverzibilis) láncból, lineáris egyenletrendszerből.
- Rögzített Q-a és Q-c beállítások, T = 2 és 4 (a TV T = 1…8-ra a JSON-ban).

**p = 5, 10 példány, mediánok / mértani átlag:**

{{NOISE5}}

**p = 6:**

{{NOISE6}}

- **Bitfordítás:** a Q·N^⊗p (N a regiszterenkénti szimmetrikus zajmátrix) a Q szimmetriáját alig rontja: TV ≤ 0,005, az optimum állandósult súlya Gibbs-hez képest változatlan (≤ 0,4%). A **lassulás a találati időben ≈ 1/(érvényes arány)**: az érvénytelen kimenetek tiszta elutasítások, a lánc iránya nem torzul.
- **Homogén csillapítás** gyakorlatilag szimmetrikus (TV ≤ 2·10⁻⁴), csak lassít. Ez az, amit az ötlet magában hordoz: **csak a qubitenként különböző csillapítás (és a kiolvasási aszimmetria) töri meg a szimmetriát**. Ott TV = 1,4–4,3% (nő a/p-vel), de az optimum állandósult súlyát ≤ 3%-kal torzítja: **optimalizálásra nem számít**, mintavételre igen (a sorozat nem Gibbs).
- A kimeneti modell **felső becslés**: a kapuszintű p = 3 sűrűségmátrix-szimuláció (a csillapítás minden réteg után, amit a kimeneti modell az egész áramkörre összegez):

{{GATE}}

A kapuszintű TV kisebb (0,5–1,0%), mert a réteg közbeni csillapítás a regiszter gerjesztését elveszti (000), és a költségfázis az elveszett regiszterekre kiesik, az egymást követő rétegek kisebb állapotfüggő torzítást hagynak. A modellek a kapuszintű hibák egy részét (a CZ-nkénti többlet 0 → 1 hiba, a keresztbeszéd, a kiolvasás időfüggése) nem tartalmazzák.

## 6. QPU-gépidő-becslés (nincs beküldés)

Terv: p = 4 (12 qubit), 81 kezdőállapot × 250 lövés, 1–2 példány, a Q-a (M·D·M) áramkör, bázisállapot-előkészítés (X kapuk, nincs W-állapot). **A hardveren a keverő soros élsorrendje miatt Mᵀ·D·M-t kell futtatni (tükrözött élek), különben Q nem szimmetrikus** (2. fejezet).

| tétel | érték |
|---|---|
| lövés / példány | 81 × 250 = 20 250 |
| lövésidő / példány (0,3 s / 1000 lövés) | 6,1 s |
| 1 job = 81 áramkör | 6,1 + 2 = **8,1 s** / példány → **16,2 s 2 példányra** |
| 81 külön job | 81 × (0,075 + 2) = 168 s / példány → 337 s 2 példányra |
| 1000 lövés / sor, 1 job | 24,3 + 2 = 26,3 s / példány |

(A jobonkénti 2 s-ban a beállítási idő van; a jegyzet szerint ezt egyetlen, 81 áramkörös jobba érdemes csomagolni. Az áramkör-mélység ~1,5 réteg: 100–200 CZ-re becsülöm, a KM r = 1–3 hardver-p effektív zaja közé esik; ezt nem fordítottam le.)

Elég-e 250 lövés? Szimulált mintavétel a pontos / zajos Q-ból (az érvénytelen kimenet külön vödör), 40 ismétlés/pont, Q-a rögzített beállítás, p = 4, 2 példány. Q^[s, ·] = számláló/lövés; „sym” = ½(Q^ + Q^ᵀ) sima Metropolisszal; „Hastings” = a Q^ aszimmetriáját is korrigáló szabály (nulla visszafelé számláló → nulla elfogadás):

{{QPU}}

- **A szimmetrizált empirikus mátrix 250 lövés/sorral a rést ~1–8%-os torzítással adja** (a medián a valós érték 0,92–1,01-szerese), a 10–90%-os sáv 18–66%-os; ez **elég a rés és a találati idő nagyságrendjére** (a találati idő becslése 1–5%-on belül). 1000 lövés/sor mellett a sáv 11–34%, a torzítás ≤ 4%.
- A Hastings-korrekció a véges lövésszámú Q^-nál **rosszabb** (250 lövésnél 0,46–0,88×, 1000 lövésnél 0,87–0,99×), mert a hiányzó visszafelé átmenetek elfogadást nullázzák: a mérésből szimmetrizált mátrixot érdemes használni, és ellenőrizni, hogy a mért Q^ − Q^ᵀ a lövészaj szintjén van-e (ez egyben a T1-aszimmetria tesztje).
- A rés-**kitevőhöz** egy méret nem elég: p = 3 (27 sor) és p = 5 (243 sor × 250 = 60 750 lövés ≈ 18 s + 2 s) kellene mellé.
- A QPU csak a Q mátrixot adná; a találati idő optimalizálásról szóló ítéletet (4. fejezet) nem változtatná, mert a javaslat hardveres zajjal csak lassabb (5. fejezet).

## 7. Ítélet

- **Mintavételi mérce (rés):** a példányonként hangolt (γ, β) rácspontnál a kvantumjavaslat rése jóval nagyobb az egyenleteséné és a lokálisénál (p = 7, T = 1: ~7× és ~10×), és k-ja kisebb (0,54–0,62 vs 0,84 egyenletes). De (i) ez optimista (a rács legjobb pontja példányonként és T-nként), (ii) a **rögzített** beállítással nem teljesül (k = 0,8–1,3, p = 7-en a rés az egyenletessel egyenlő vagy rosszabb), (iii) a γ = 0 klasszikus szorzatjavaslat k-ja ugyanabban a sávban van (0,61), a költségréteg ~2–3× abszolút nyereséget ad hangolva, (iv) Layden k ≈ 0,264-ét nem látjuk, és a lokális referencia sem reprodukálja a 0,94-et (≤ 0). **A kvantum-előny a rés-kitevőben ezen a mérettartományon nem igazolható.**
- **Optimalizálási mérce:** rögzített beállítással az MH-javaslat 1,8–5× rosszabb találati idejű az 1-optnál és a p-ra újrahangolt SA-nál. Az orákulum-hangolt rácsoptimum p = 7-en 134–207, szemben az 1-opt 262-ével, az SA 268-ával és a klasszikus lokális hőfürdős MH 192-ével: tehát a hangolt kvantumjavaslat a klasszikus lokális MH-val azonos sávban van, hangolási költség nélkül számolva. A sima QAOA-mintavétel (r = 12: ~7 lövés p = 7-en) mintánként messze jobb, de ez a hullam1-es zajmentes mintavételi eredmény. Az MH-javaslat így a „becsületes mintavételi mérce” keretébe illik, optimalizálási előnyállításba nem.
- **Zaj:** a bitfordítás szimmetrikus és csak lassít (1/érvényes arány; p = 0,05: 1,8–2,4×, p = 0,10: 3,2–5,9×); a qubitenként eltérő csillapítás/kiolvasás 1,5–4%-os TV-eltérést ad a Gibbstől, az optimum súlyát ≤ 3%-ban torzítja: optimalizálásra irreleváns, pontos mintavételre kicsi, de mérhető.
- **QPU:** olcsó (~16 s 2 példányra egy-jobos csomagolással), a rés nagyságrendje 250 lövés/sorból ~2–7%-os torzítással becsülhető, de a kitevőhöz több méret kell. A haszon a mért Q − Qᵀ aszimmetria mint T1-teszt, nem a kvantum-előny.

## 8. Korlátok

- Kicsi méretek (p ≤ 7, N ≤ 2187), 6–10 példány/méret; p = 7-en csökkentett rács és kevesebb példány (idő). A kitevő-CI-k csak a példányok szórását fedik (nem a rács- és méretválasztást); a rácsoptimum minden p-re ugyanaz a részrács, de „opt” példányonként és T-nként választott, tehát optimista.
- **A rögzített beállítás p = 4-en, 5 példányon, a T-átlag log-résére lett kiválasztva**, a rácsszélen (Q-c); más szabállyal (pl. a találati időre) más pontot adna.
- T abszolút egységekben; a σ_C-normalizált sorozat külön táblában. A T ≤ 0,25 tartomány dupla pontossággal nem mérhető (a lokális rés 10⁻⁹ alatt van); a feladat „0,1 × legkisebb költségrés” alsó vége emiatt kimarad.
- A lokális javaslat k-ja ellentmond Layden 0,94-ének (a mi költségfüggvényünk, T-tartományunk és méreteink más); a „kvantum vs lokális” kitevő-ítélet ezért gyenge. Abszolút rés- és találatiidő-összevetést jelentek.
- A Q-c-t csak exakt időfejlődéssel (és Trotter-szimmetria-ellenőrzéssel) számoltam, nem Trotter-hibás mátrixszal a rés-táblában; a Trotter-hiba 1/n-nel csökken, n = 48-ra < 3·10⁻⁵ (Q-egyezés).
- A zaj kimeneti csatorna-modell (és p = 3-on kapuszintű sűrűségmátrix); a CZ-nkénti többlethibát (hullam1 nyitott kérdés), a keresztbeszédet és az előkészítési hibát nem modelleztem; p = 7-en nincs zajfuttatás.
- Christmann csonkított MPS-proposalját nem valósítottam meg (3^7-en a csonkítás nem értelmezett; a Φ-korrekció megvan, de MPS nincs).
- A találati idő: a példányok nem a projekt szűrt példányai (nincs mohó-szűrés), p = 7-en a rács szűkebb.
- A QPU-lövésidő-becslés a megadott 0,3 s/1000 lövés + 2 s/job alapú; a valós fordítás, sorbanállás és a nem ideális csomagolás nincs benne.

## Fájlok

| fájl | tartalom |
|---|---|
| `mcmc_core.py` | közös mag: keverő, Q-a/b/c, Layden, MH, rés, találati idő, klasszikus javaslatok |
| `checks.py` → `checks.json` | szimmetria- és trivialitás-ellenőrzés |
| `gap_run.py` → `results/gap_test_p*.json`, `gap_sel_p4.json` | rácskeresés + rés minden (p, példány, család, T) |
| `select_fixed.py` → `results/fixed.json` | rögzített beállítás (kiválasztó seedek) |
| `sigma_run.py` → `results/sigma_p*.json` | T = τ·σ_C rés |
| `hit_run.py`, `bench_lib.py` → `results/hit_p*.json` | találati idők, 1-opt, SA, QAOA-mintavétel |
| `sa_tune.py` → `results/sa_tune.json` | SA újrahangolása p = 6, 7-re |
| `chain7c.sh`, `t_time.py`, `t_explore.py` | p = 7 futtatási lánc, időmérés és előzetes feltérképezés |
| `noise_run.py`, `noise_lib.py` → `results/noise_p*.json`, `noise_gate_p3.json` | zaj |
| `qpu_est.py` → `results/qpu_est.json` | QPU-becslés (szimulált mintavétel) |
| `analyze.py` → `results/summary.json`, `tables_gap.md` | összesítés, illesztések |
| `build_tables.py`, `build_md.py`, `mcmc_text.md` | ennek a jegyzetnek az előállítása |
