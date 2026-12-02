# Termikus (pszeudo-Boltzmann) illesztés a KM-QAOA ideális kimenetein

## Jóslati szabály (a futtatás előtt rögzítve, 2026-11-25)

<!-- REGEL-KEZDET -->

Jelölések: x egy érvényes kiosztás (3^p db), C(x) a költsége, C_opt a minimum, n_opt az optimális kiosztások száma, g(C) a pontos állapotsűrűség (a 3^p költség hisztogramja), σ_C a költség szórása az érvényes tér egyenletes eloszlása szerint (példányonként), P_r(x) a KM-QAOA (cp_seq, W-kezdés, szekvenciális XY-gyűrű, a skálázási kód rögzített rámpája, p = 4-en választva) eloszlása r rétegnél.

1. **T_eff definíciója (a jóslathoz): maximum-likelihood / momentumillesztés.** A P_r(x) ∝ g-től független Boltzmann-alak q_T(x) = exp(−C(x)/T)/Z(T), Z(T) = Σ_C g(C) exp(−C/T). Az ML-hőmérséklet az a T, amelyre ⟨C⟩_{q_T} = ⟨C⟩_{P_r} (a KL(P_r ‖ q_T) minimuma; a q_T exponenciális család). Dimenziótlan alak: τ = T_ML/σ_C (a költségskála a példány saját σ_C-je; másodlagos normálások: T/scale, ahol scale a kód költségrétegének normálása, és T nyers egységben).
2. **Tanítás:** τ(r) := a τ_ML(i, r) számtani átlaga az összes p = 4, 5, 6, 7, 8 példányon (30 példány/méret, magok 2000–2029), r = 1, 2, 3, 4, 6, 8, 12 külön-külön. p = 9 kimarad (se tanítás, se próba).
3. **Jóslat:** a p ∈ {10, 11, 12} példányokra, példányonként a saját pontos g(C)-jével: T = τ(r)·σ_C(i), P̂_opt(i, r) = n_opt·exp(−C_opt/T)/Z_i(T). Nincs szabad paraméter a próbaméreteken.
4. **Másodlagos (előre megadott) változatok:** (a) az OLS-regresszió meredekségéből (T_OLS = −1/meredekség) számolt τ_OLS csak T_eff-összevetésre szolgál, jóslathoz nem használom; (b) ln τ_ML(r) lineáris extrapolációja p-ben (a p = 4–8 pontokra illesztve) a p = 10–12 próbaméretekre, külön sorban közölve.
5. **Értékelés:** csoportszinten (példányok átlaga) az átlagos P̂_opt / átlagos tényleges P_opt hányados, és példányonként log2(P̂/P) átlaga és szórása, minden (p, r)-re.
   - **S1 (siker, szint):** p = 10, 11, 12 mindegyikén és minden r-en az átlagos P̂ / átlagos P ∈ [0,67; 1,5].
   - **S2 (siker, meredekség):** a log2(átlagos P_opt) p = 8 → 12 közti meredeksége (bit/pár) a jósolt és a tényleges közt legfeljebb 0,15 bittel tér el, minden r-en.
   - **Ítéletlogika:** S1 és S2 teljesül, és τ(r) mérettől való drifje p = 4 → 12 között kicsi (|d ln τ / dp| < 0,05/pár) → „a romlás lényegében entrópikus (rögzített T_eff + állapotsűrűség)”. S1 sikerül, de a T_eff drifel → „részben entrópikus, a T_eff is mozog”. Ha a jóslat rendszeresen több mint 1,5-szörösen téved → „nem (csak) termikus”. Köztes esetek így, szövegesen.
   - **Normálási érzékenység (előre megadott másodlagos sorok):** ugyanez a jóslat τ' = T_ML/scale (a kód költségrétegének normálása) és nyers T (τ'' = T_ML, normálás nélkül) mellett; a kérdés, hogy melyik egységben mozog legkevésbé a T_eff a mérettel. A fő jóslat a σ_C-s marad.
   - **Hibaforrások szétválasztása (diagnosztika):** a P̂_opt a próbapéldány *saját* T_ML-jéből (nincs T-átvitel) a tényleges P_opt-hoz; ez csak az alakhibát (Boltzmann-alak a g(C)-vel) méri, az átvitt τ(r)-es jóslat ehhez képest a T-átvitel hibáját teszi hozzá.
<!-- REGEL-VEGE -->

6. **Nem előre rögzített, utólagos elemzések** (maradékok szerkezete, KZ, egységes kitevők, HW) külön jelölve szerepelnek lent.

## 1. Ellenőrzés és adatok

- Skálázási család: m = 2, p = 4–12, magok 2000–2029, 30 példány/méret (nem szűrt), a `results_scale/scale_m2.json` rámpája (p = 4-en választva, `cp_seq`). A teljes P(x) az érvényes altérben ({3^p} amplitúdó) számolva, r = 1, 2, 3, 4, 6, 8, 12.
- 12 qubites v3-tesztpéldányok: a 30 `test` példány (`results_v3/instances.json`), a `fixed_ramp.json` `sel12` rámpájával.
- **P(opt) egyezés a tárolt értékekkel:** skálázási család 1890 érték, max |Δ| = 2.6e-15; v3 12 qubit 210 érték (30 példány × 7 mélység, soronkénti tárolt dg/db), max |Δ| = 6.7e-16; a példányok újragenerálása azonos. A teljes eloszlás a független `d2d_v3.CP3` szimulátorral is egyezik (28 eset, max |ΔP| = 4.4e-16). Küszöb: 1e-9, teljesül.
- **Projekt-meredekségek újraszámolva** a saját P(opt)-omból (log2 a példányátlagból, p = 4–12): r = 4: -1,04 [-1,09; -1,00]; r = 12: -0,53 [-0,57; -0,49] bit/pár (ALLAPOT: −1,04 és −0,53). Egyezik.
- A jóslati szabály blokkjának SHA-256-ja a futtatáskor és most azonos: `63bfbbb12fba98bf…` (változatlan).
- Minden futtatás gépidő nélküli, ideális szimuláció; hardvert, IBM Runtime-ot nem hívtam. Bájtkód nem íródott a projektbe (`PYTHONDONTWRITEBYTECODE`).

## 2. Termikus illesztés, T_eff(r, p)

**Költségnormálás.** A fő egység σ_C, a költség szórása az érvényes tér egyenletes eloszlása szerint (példányonként, a 3^p állapoton). Másodlagos: `scale`, a kód költségrétegének normálása (a nem büntetett QUBO legnagyobb Ising-együtthatója; a rámpa γ-ja ebben az egységben értendő), és nyers költség. (A legkisebb nem nulla rést nem használtam: a költségek egészek, a rés mindenütt 1, így nem skáláz.)

**T_eff fő becslője: ML/momentumillesztés** a pontos állapotsűrűséggel (⟨C⟩_Boltzmann = ⟨C⟩_QAOA). Ez nem a log P ~ C regresszió: a regresszió meredeksége a kimenet nagy költségű tömegén múlik, és a mérettel egyre rosszabb (lásd R² lent).

**2.1 τ = T_ML/σ_C**, 30 példány átlaga (az utolsó oszlop d ln τ / dp, 95%-os bootstrap-CI, példányszintű regresszió p = 4–12):

| r | p=4 | p=5 | p=6 | p=7 | p=8 | p=9 | p=10 | p=11 | p=12 | dlnτ/dp |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0,582 | 0,665 | 0,856 | 1,218 | 1,545 | 1,940 | 1,919 | 2,067 | 1,829 | 0,166 [0,151; 0,182] |
| 2 | 0,462 | 0,479 | 0,525 | 0,586 | 0,618 | 0,612 | 0,590 | 0,572 | 0,522 | 0,023 [0,016; 0,031] |
| 3 | 0,338 | 0,342 | 0,364 | 0,386 | 0,404 | 0,395 | 0,375 | 0,359 | 0,321 | 0,001 [-0,006; 0,008] |
| 4 | 0,295 | 0,286 | 0,294 | 0,299 | 0,307 | 0,298 | 0,281 | 0,271 | 0,245 | -0,016 [-0,023; -0,010] |
| 6 | 0,240 | 0,222 | 0,217 | 0,212 | 0,209 | 0,201 | 0,185 | 0,178 | 0,163 | -0,042 [-0,047; -0,037] |
| 8 | 0,207 | 0,185 | 0,177 | 0,170 | 0,161 | 0,152 | 0,138 | 0,130 | 0,119 | -0,064 [-0,070; -0,059] |
| 12 | 0,166 | 0,148 | 0,139 | 0,129 | 0,122 | 0,116 | 0,105 | 0,100 | 0,091 | -0,069 [-0,075; -0,063] |

**2.2 τ' = T_ML/scale** (a kód saját költségegysége):

| r | p=4 | p=5 | p=6 | p=7 | p=8 | p=9 | p=10 | p=11 | p=12 | dlnτ'/dp |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0,627 | 0,737 | 0,951 | 1,330 | 1,667 | 2,087 | 2,134 | 2,336 | 2,190 | 0,174 [0,163; 0,186] |
| 2 | 0,498 | 0,532 | 0,586 | 0,646 | 0,670 | 0,664 | 0,659 | 0,651 | 0,632 | 0,031 [0,027; 0,036] |
| 3 | 0,365 | 0,380 | 0,406 | 0,427 | 0,438 | 0,429 | 0,419 | 0,408 | 0,388 | 0,009 [0,004; 0,014] |
| 4 | 0,319 | 0,318 | 0,328 | 0,330 | 0,332 | 0,324 | 0,313 | 0,308 | 0,296 | -0,008 [-0,012; -0,005] |
| 6 | 0,260 | 0,246 | 0,242 | 0,235 | 0,226 | 0,218 | 0,207 | 0,202 | 0,197 | -0,034 [-0,038; -0,031] |
| 8 | 0,224 | 0,206 | 0,199 | 0,188 | 0,174 | 0,165 | 0,154 | 0,147 | 0,143 | -0,056 [-0,061; -0,052] |
| 12 | 0,179 | 0,165 | 0,156 | 0,143 | 0,132 | 0,126 | 0,118 | 0,113 | 0,110 | -0,061 [-0,067; -0,055] |

**2.3 Nyers T_ML** (költségegység): r = 4: p=4: 4,3, p=8: 5,7, p=12: 7,7; r = 12: p=4: 2,4, p=8: 2,3, p=12: 2,8. d ln T / dp (nyers) = 0,081 (r = 4), 0,026 (r = 12).

**Tanulság.** T_eff a mérettől nem független. σ_C-egységben r ≤ 3-nál nagyjából állandó (r = 3: ±0,00/pár), r ≥ 4-nél a QAOA a mérettel hűl (r = 12: τ 0,166 → 0,091, d ln τ/dp = −0,069/pár), r = 1-nél melegszik (0,58 → 1,8; itt az ML-hőmérséklet is megbízhatatlan, mert az eloszlás alig hűlt). A `scale`-egységben r = 3–4-nél lényegében állandó (r = 4: −0,008/pár, a p = 4–12 tartományon 0,32 → 0,30), r ≥ 6-nál itt is hűl (−0,034 … −0,061). Nyers egységben T növekszik a mérettel, mert σ_C ~ √p.

**2.4 Más T_eff-becslők** (τ egysége σ_C, 30 példány átlaga; a regresszió nem normált egyenes, csak összevetésre):

| p | r | ML | OLS (összes állapot) | OLS (P < 1e-6/N kihagyva) | P-súlyozott | alsó 10% ablak | költségszint-illesztés |
|---|---|---|---|---|---|---|---|
| 8 | 2 | 0,62 | 0,86 | 0,86 | 1,10 | 0,54 | 4,43 |
| 8 | 4 | 0,31 | 0,70 | 0,70 | 0,42 | 0,27 | 1,49 |
| 8 | 12 | 0,12 | 1,05 | 1,06 | 0,23 | 0,11 | 1,90 |
| 12 | 2 | 0,52 | 0,85 | 0,85 | 0,77 | 0,48 | 32,76 |
| 12 | 4 | 0,25 | 0,68 | 0,68 | 0,34 | 0,18 | 2,23 |
| 12 | 12 | 0,09 | 0,82 | 0,84 | 0,11 | 0,08 | 1,36 |

Az ML és az alsó-ablak becslő r ≥ 4-en ±30%-on belül egyezik, a P-súlyozott 1,2–1,9-szer melegebb, az összes állapotra illesztett OLS 1,4–9-szer melegebb (p = 12: 1,6× r = 2-n, 2,8× r = 4-en, 9× r = 12-n): a teljes tartományon a ln P(C) nem egyenes (a kimenet tömege és az alacsony energiájú farok más meredekségű). A költségszintes illesztés r = 2-n instabil (R² ~ 0,03–0,5), mert kevés, szétszórt szinten gyenge az illesztés.

**2.5 R²** (30 példány átlaga):

| p | r | R² állapotszint, OLS | R² P-súlyozott | R² alsó 10% | R² költségszint (szintek egyenlő súlya) | R² költségszint (állapotszámmal súlyozva) | P·N<1e-6 állapotok átl. száma | KL(P‖Boltzmann) | TV (költségszint-eloszlás) |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 2 | 0,80 | 0,75 | 0,58 | 0,82 | 0,83 | 0 | 0,12 | 0,12 |
| 4 | 4 | 0,79 | 0,85 | 0,78 | 0,84 | 0,84 | 0 | 0,09 | 0,11 |
| 4 | 12 | 0,71 | 0,84 | 0,77 | 0,74 | 0,75 | 1 | 0,09 | 0,11 |
| 8 | 2 | 0,44 | 0,51 | 0,73 | 0,17 | 0,55 | 0 | 0,19 | 0,08 |
| 8 | 4 | 0,34 | 0,73 | 0,58 | 0,46 | 0,50 | 0 | 0,25 | 0,06 |
| 8 | 12 | 0,10 | 0,63 | 0,67 | 0,20 | 0,11 | 28 | 0,29 | 0,11 |
| 12 | 2 | 0,46 | 0,68 | 0,77 | 0,03 | 0,64 | 2 | 0,11 | 0,06 |
| 12 | 4 | 0,33 | 0,52 | 0,31 | 0,31 | 0,72 | 53 | 0,85 | 0,03 |
| 12 | 12 | 0,20 | 0,84 | 0,74 | 0,41 | 0,22 | 2720 | 0,20 | 0,06 |

Az egyenes jól illik p = 4-en (R² ≈ 0,7–0,8) és egyre rosszabbul nagyobb p-n, mély körökben (p = 12, r = 12: R² = 0,20 az állapotokra). A P-súlyozott és az alsó-ablak R² (0,6–0,8) nagyobb: a **farokban és ott, ahol a valószínűség van, a kép közelítőleg termikus**, a bulkban nem. A közel nulla valószínűségű állapotok (n_tiny) a trimmelt illesztés szerint a meredekséget alig mozgatják (OLS vs. trimmelt τ: p = 12-n r = 4: 0,676 vs. 0,676; r = 8: 0,593 vs. 0,597; r = 12: 0,818 vs. 0,836, azaz ≤ 2%). n_zero = 0 mindenhol, nem kellett semmit padlózni.

## 3. Az optimum helye az illesztett egyeneshez képest (ln P_opt maradéka)

Az érték az optimális állapot(ok) ln P-jének eltérése az illesztett egyenestől, nat; pozitív = fölötte. A maradékot négy egyeneshez adom meg, mert az előjel az illesztéstől függ.

| p | r | az összes állapotra illesztett OLS-hez | része fölötte | P-súlyozotthoz | része fölötte | alsó 10% ablakhoz | része fölötte | log2(P_Boltzmann,ML(opt) / P_tényleges(opt)) |
|---|---|---|---|---|---|---|---|---|
| 4 | 1 | 0,25 | 0,80 | -0,01 | 0,50 | -0,05 | 0,33 | 0,14 |
| 4 | 2 | 0,12 | 0,77 | -0,00 | 0,47 | -0,07 | 0,30 | 0,18 |
| 4 | 4 | 0,92 | 0,97 | -0,11 | 0,20 | -0,14 | 0,13 | 0,30 |
| 4 | 12 | 3,23 | 1,00 | -0,06 | 0,23 | -0,39 | 0,03 | 0,21 |
| 8 | 1 | 1,33 | 1,00 | 0,89 | 1,00 | 0,00 | 0,57 | -1,16 |
| 8 | 2 | 1,31 | 1,00 | 0,81 | 1,00 | -0,09 | 0,27 | -0,23 |
| 8 | 4 | 3,57 | 1,00 | 0,36 | 0,93 | -0,23 | 0,17 | 0,10 |
| 8 | 12 | 10,66 | 1,00 | 0,54 | 0,97 | 0,18 | 0,57 | 0,22 |
| 12 | 1 | 1,64 | 1,00 | 1,17 | 1,00 | 0,07 | 0,80 | -1,68 |
| 12 | 2 | 1,79 | 1,00 | 0,81 | 1,00 | -0,04 | 0,27 | -0,22 |
| 12 | 4 | 5,72 | 1,00 | -0,07 | 0,40 | -0,47 | 0,23 | 0,22 |
| 12 | 12 | 13,07 | 1,00 | 0,01 | 0,53 | -0,25 | 0,37 | 0,61 |

- **A globális egyeneshez képest az optimum mindig fölötte van** (r ≥ 4-nél a példányok 97–100%-ában; p = 12-n +6 … +13 nat), mert a bulkra illesztett egyenes lapos. Ez inkább a lineáris alak elégtelenségét mutatja, mint az optimum különlegességét.
- A **P-súlyozott egyeneshez** képest ≈ 0 (kis r, p ≥ 6: enyhén fölötte, +0,4 … +1,2; mély körökben mindkét előjel).
- Az **alsó ablak egyeneséhez** és az **ML-Boltzmann görbéhez** képest közepes és mély körökben (r = 4–8, p ≥ 10) az optimum **alatta** van: −0,43 … −0,78 nat (a példányok 3–23%-a van fölötte); r = 12-n kisebb és bizonytalan (+0,02 … −0,37 nat, 30–47% fölötte). Az ML-Boltzmann görbe r ≥ 6, p ≥ 10-en 1,25–1,5-szer túlbecsüli P_opt-ot (0,3–0,6 bit). **r = 1-en fordított:** a Boltzmann 3-szor alulbecsli (az optimum fölötte).
- Összefoglalva: a legalsó farokban (az optimum) a QAOA nem követi pontosan az egyenest; az irány r-től függ (r ≤ 2: fölötte, r ≥ 6: alatta), a nagysága tipikusan 0,3–1,1 nat (0,2–0,6 bit).

**Maradékok szerkezete: Hamming-távolság az optimumtól** (regiszterek száma, amelyben az állapot eltér a legközelebbi optimumtól). A maradék az összes-állapot OLS-hez képest, 30 példány átlaga, nat:

| p | r | d=0 | d=1 | d=2 | d=3 | d=4 | d=5 | d=6 | d=7 | d=8 | d=9 | d=10 | d=11 | d=12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 4 | 3,57 | 2,14 | 1,10 | 0,60 | 0,24 | 0,01 | -0,20 | -0,44 | -0,77 |  |  |  |  |
| 12 | 4 | 5,72 | 4,39 | 3,02 | 2,07 | 1,36 | 0,82 | 0,43 | 0,12 | -0,13 | -0,35 | -0,54 | -0,69 | -0,79 |
| 12 | 12 | 13,07 | 9,82 | 6,55 | 4,21 | 2,64 | 1,51 | 0,71 | 0,15 | -0,28 | -0,59 | -0,85 | -1,01 | -1,03 |

| p | r | d parciális együtthatója (nat/regiszter) | C együtthatója közös illesztésben | ΔR² (d hozzáadása) | corr(C, d) | ln P szórása azonos költségszinten (nat) |
|---|---|---|---|---|---|---|
| 4 | 2 | -0,18 | -0,155 | 0,004 | 0,45 | 0,71 |
| 4 | 4 | -0,22 | -0,193 | 0,004 | 0,45 | 0,86 |
| 4 | 12 | -0,34 | -0,217 | 0,006 | 0,45 | 1,02 |
| 8 | 2 | -0,11 | -0,063 | 0,006 | 0,29 | 0,99 |
| 8 | 4 | -0,29 | -0,073 | 0,022 | 0,29 | 1,44 |
| 8 | 12 | -0,72 | -0,039 | 0,080 | 0,29 | 1,56 |
| 12 | 2 | -0,08 | -0,036 | 0,005 | 0,35 | 0,96 |
| 12 | 4 | -0,32 | -0,043 | 0,035 | 0,35 | 1,71 |
| 12 | 12 | -0,55 | -0,030 | 0,088 | 0,35 | 1,68 |

A maradék **erősen függ a Hamming-távolságtól**: monoton csökken d-vel (p = 12, r = 12: +13 nat d = 0-nál, −1,0 nat d = 12-nél). C rögzítése mellett is marad parciális hatás: **−0,1 … −0,2 nat/regiszter r ≤ 2-nél, −0,3 (r = 4), −0,55 … −0,75 (r = 8–12)** p ≥ 6-on, vagyis a QAOA a közel-optimális konfigurációknak (Hamming-értelemben) több valószínűséget ad, mint amennyit a költségük indokolna (kb. e^0,55 ≈ 1,7-szeres regiszterenként). A d javítja az illesztést, de keveset (ΔR² 0,01–0,09). A fő hibaforrás ezzel együtt a degeneráció feloldása: azonos költségű állapotokon ln P szórása 0,5 … 1,8 nat (a P tényezője akár 6-szoros), ami egy tisztán C-től függő eloszlásban nulla lenne. Megjegyzés: a d korrelál C-vel (≈ 0,3–0,4), és a lineáris C-tag a nemlineáris ln P(C)-t nem fogja meg, így a d egy része a nemlinearitást is átveszi.

## 4. Jóslat p = 10–12-re, a p = 4–8 T_eff-ből (a rögzített szabály szerint)

Tanított τ(r) (σ_C-egység, p = 4–8 átlag): r=1: 0,973, r=2: 0,534, r=3: 0,367, r=4: 0,296, r=6: 0,220, r=8: 0,180, r=12: 0,141.

Csoportszintű hányados: mean(P̂_opt) / mean(P_opt tényleges). Zárójelben a példányonkénti log2(P̂/P) átlaga (σ_C-s jóslat). `scale`: τ' átvitele; `saját T`: a próbapéldány saját T_ML-je (nincs T-átvitel, csak a Boltzmann-alak hibája); `extrap`: ln τ lineáris extrapolációja p-ben.

| p | r | tényleges P_opt | σ_C-s jóslat / tényleges (log2) | `scale` jóslat / tényleges | nyers T / tényleges | extrap. / tényleges | saját T / tényleges |
|---|---|---|---|---|---|---|---|
| 10 | 1 | 0.023% | 0,69 (-0.47) | 0,71 | 1,23 | 0,23 | 0,37 |
| 10 | 2 | 0.051% | 1,03 (+0.09) | 1,06 | 2,54 | 0,52 | 0,88 |
| 10 | 3 | 0.139% | 1,03 (+0.13) | 1,06 | 3,00 | 0,61 | 0,98 |
| 10 | 4 | 0.282% | 0,97 (+0.12) | 1,00 | 3,03 | 0,84 | 1,14 |
| 10 | 6 | 0.902% | 0,79 (-0.13) | 0,81 | 2,55 | 1,22 | 1,35 |
| 10 | 8 | 2.067% | 0,66 (-0.51) | 0,68 | 2,07 | 1,42 | 1,46 |
| 10 | 12 | 5.049% | 0,60 (-0.77) | 0,61 | 1,71 | 1,46 | 1,32 |
| 11 | 1 | 0.010% | 0,73 (-0.45) | 0,78 | 1,78 | 0,22 | 0,32 |
| 11 | 2 | 0.024% | 0,99 (-0.01) | 1,09 | 3,83 | 0,44 | 0,85 |
| 11 | 3 | 0.074% | 0,86 (-0.12) | 0,95 | 4,21 | 0,45 | 0,93 |
| 11 | 4 | 0.160% | 0,77 (-0.17) | 0,86 | 4,20 | 0,64 | 1,04 |
| 11 | 6 | 0.578% | 0,59 (-0.48) | 0,66 | 3,38 | 1,05 | 1,24 |
| 11 | 8 | 1.460% | 0,47 (-0.96) | 0,53 | 2,65 | 1,35 | 1,47 |
| 11 | 12 | 3.750% | 0,44 (-1.19) | 0,49 | 2,21 | 1,55 | 1,34 |
| 12 | 1 | 0.003% | 0,64 (-0.65) | 0,76 | 2,17 | 0,16 | 0,32 |
| 12 | 2 | 0.009% | 0,83 (-0.30) | 1,05 | 5,26 | 0,31 | 0,86 |
| 12 | 3 | 0.031% | 0,67 (-0.59) | 0,89 | 5,95 | 0,30 | 0,98 |
| 12 | 4 | 0.070% | 0,59 (-0.72) | 0,80 | 6,02 | 0,47 | 1,10 |
| 12 | 6 | 0.291% | 0,41 (-1.18) | 0,56 | 4,53 | 0,87 | 1,25 |
| 12 | 8 | 0.786% | 0,32 (-1.64) | 0,44 | 3,42 | 1,25 | 1,48 |
| 12 | 12 | 2.011% | 0,32 (-1.73) | 0,44 | 2,96 | 1,64 | 1,49 |

**S1 (szint, [0,67; 1,5] minden p = 10–12, r esetén): elbukott minden változatra.** A legrosszabb hányados tényező: σ_C-s 3,10×, `scale` 2,27×, nyers T 6,02×, extrapolált 6,09×, saját T 3,15×. A fő (σ_C-s) szabály r = 2–4-en p = 10-en jó (0,97–1,03), de p = 12-n r = 3–4-en 0,67/0,59, r ≥ 6-on 0,4–0,3 (a jóslat 2,5–3-szor **alulbecsli** P_opt-ot, mert a valódi QAOA a mérettel hűl).

**S2 (meredekség p = 8 → 12, bit/pár; |eltérés| ≤ 0,15 minden r-en kellene):**

| r | tényleges | σ_C-s fix τ | `scale` fix τ' | extrap. τ(p) | saját T (alak + DOS) |
|---|---|---|---|---|---|
| 1 | -1,42 | -1,45 (-0.03) | -1,40 (+0.03) | -1,74 (-0.32) | -1,57 (-0.15) |
| 2 | -1,31 | -1,40 (-0.10) | -1,32 (-0.02) | -1,65 (-0.34) | -1,32 (-0.02) |
| 3 | -1,15 | -1,34 (-0.19) | -1,24 (-0.10) | -1,55 (-0.40) | -1,14 (+0.00) |
| 4 | -1,05 | -1,29 (-0.24) | -1,18 (-0.13) | -1,35 (-0.30) | -1,05 (+0.00) |
| 6 | -0,86 | -1,18 (-0.33) | -1,07 (-0.21) | -0,98 (-0.12) | -0,83 (+0.03) |
| 8 | -0,72 | -1,10 (-0.38) | -0,98 (-0.26) | -0,72 (-0.00) | -0,63 (+0.09) |
| 12 | -0,61 | -0,98 (-0.37) | -0,86 (-0.25) | -0,51 (+0.10) | -0,52 (+0.09) |

S2 elbukott a σ_C-s (eltérés −0,24 … −0,38 bit/pár r ≥ 4-nél) és a `scale`-es szabályra is (−0,13 … −0,26); az extrapolált τ(p) r ≥ 6-nál jó meredekséget ad (±0,12), de r ≤ 4-nél és a szinten rossz. A saját T-vel (T-átvitel nélkül) a meredekség r ≥ 2-nél ≤ 0,09 bit/pár eltéréssel jó (r = 1: −0,15).

**Meredekség p = 4–12 felett** (bit/pár; számtani/mértani példányátlag, jósolt fix-τ, jósolt saját-T): r=1: -1,46/-1,47, -1,44, -1,72; r=2: -1,33/-1,35, -1,34, -1,39; r=3: -1,16/-1,19, -1,23, -1,21; r=4: -1,04/-1,09, -1,14, -1,06; r=6: -0,83/-0,89, -1,01, -0,80; r=8: -0,68/-0,72, -0,90, -0,61; r=12: -0,53/-0,57, -0,77, -0,47.

**Hibaforrások szétválasztása:** a T-átvitel hibája a domináns, nem a Boltzmann-alak. A saját-T diagnosztika p = 10–12-n r = 2–4-en 0,85–1,14-szeres hányadossal találja el P_opt-ot, r ≥ 6-on 1,25–1,5-szörösen túlbecsüli, r = 1-en 0,32-szeresen alulbecsüli. Az átvitt τ(r)-es jóslat r ≥ 6-nál 2,4–3,1-szeresen alulbecsül, azaz kb. kétszer rosszabb, mint a saját-T. A **tanulság**: ha a QAOA által elért energiasűrűség (⟨C⟩) adott, a pontos állapotsűrűség és a Boltzmann-alak P_opt-ot tényezőn belül megadja; azt azonban, hogy a QAOA mennyi energiát vesz ki, nem rögzített hőmérséklet adja. (A saját-T diagnosztika részben körkörös: a T az energiából jön.)

## 5. Kibble–Zurek-kép: regiszterenkénti hibasűrűség

ε_j = annak valószínűsége, hogy a j. regiszter nem az (első) optimumbeli értéket veszi fel; ε az átlag a regisztereken és a példányokon. Csak egyértelmű optimumú példányok (n_opt = 1): p = 4: 23/30, p = 8: 22/30, p = 12: 18/30 (a többi többszörös optimumú, kihagyva; p = 11-n csak 14/30 egyértelmű).

| r | ε, p=4 | ε, p=6 | ε, p=8 | ε, p=10 | ε, p=12 | Π(1−ε)/P_opt, p=4 | Π(1−ε)/P_opt, p=8 | Π(1−ε)/P_opt, p=12 |
|---|---|---|---|---|---|---|---|---|
| 1 | 0,547 | 0,588 | 0,608 | 0,614 | 0,608 | 0,49 | 0,42 | 0,55 |
| 2 | 0,530 | 0,569 | 0,591 | 0,598 | 0,592 | 0,44 | 0,31 | 0,32 |
| 3 | 0,514 | 0,540 | 0,553 | 0,556 | 0,542 | 0,37 | 0,25 | 0,21 |
| 4 | 0,505 | 0,517 | 0,520 | 0,519 | 0,501 | 0,34 | 0,23 | 0,19 |
| 6 | 0,484 | 0,474 | 0,459 | 0,452 | 0,436 | 0,31 | 0,21 | 0,19 |
| 8 | 0,460 | 0,437 | 0,414 | 0,410 | 0,406 | 0,30 | 0,21 | 0,18 |
| 12 | 0,412 | 0,389 | 0,373 | 0,377 | 0,374 | 0,33 | 0,20 | 0,14 |

**Kitevő** (ε ∝ r^(−μ), a példányátlag ε-ra illesztve, 95%-os bootstrap-CI a példányokon):

| p | μ, r = 1–12 | μ, r = 2–12 | μ, r = 4–12 |
|---|---|---|---|
| 4 | 0,106 [0,091; 0,123] | 0,133 [0,115; 0,153] | 0,184 [0,155; 0,217] |
| 5 | 0,137 [0,111; 0,166] | 0,172 [0,138; 0,211] | 0,217 [0,173; 0,260] |
| 6 | 0,169 [0,146; 0,193] | 0,214 [0,184; 0,245] | 0,260 [0,214; 0,303] |
| 7 | 0,152 [0,128; 0,180] | 0,193 [0,159; 0,227] | 0,231 [0,184; 0,286] |
| 8 | 0,209 [0,188; 0,228] | 0,267 [0,244; 0,292] | 0,305 [0,276; 0,336] |
| 9 | 0,216 [0,198; 0,234] | 0,281 [0,255; 0,311] | 0,331 [0,292; 0,369] |
| 10 | 0,215 [0,199; 0,228] | 0,273 [0,255; 0,294] | 0,296 [0,268; 0,322] |
| 11 | 0,209 [0,186; 0,233] | 0,265 [0,238; 0,295] | 0,282 [0,255; 0,321] |
| 12 | 0,216 [0,202; 0,232] | 0,269 [0,248; 0,290] | 0,265 [0,241; 0,290] |

- **ε intenzív:** rögzített r-en alig függ p-től (d ln ε / dp = r=1: +0.012, r=4: -0.000, r=12: -0.013/pár). Ez a mérettől független regiszterenkénti hibasűrűség képe.
- **μ ≈ 0,2–0,3** p ≥ 8-on (p = 12: 0,22 [0,20; 0,23] r = 1–12-re, 0,27 r ≥ 2-re); kisebb p-n kisebb (p = 4: 0,11–0,18), vagyis a kitevő a mérettel nő, és nem univerzális. Ez lassú hatványtörvény, és a fedés csak egy nagyságrend (r = 1–12), nincs scaling-ablak.
- **A szorzatalak megbukott:** Π(1−ε_j)/P_opt = 0,14–0,55 (r = 4: 0,34 → 0,19, r = 12: 0,33 → 0,14, p = 4 → 12), a szorzat 2–7-szer **alulbecsli** P_opt-ot: a regiszterhibák pozitívan korreláltak (ha a többi jó, ez is nagyobb eséllyel jó). A meredekség viszont közelítőleg megvan: a szorzatalak p = 4–12 meredeksége r = 4-en -1,21 vs. tényleges -1,10, r = 12-n -0,75 vs. -0,58 bit/pár (egyértelmű optimumú példányok): az intenzív ε a romlás nagyságrendjét adja, a korrelációk 0,1–0,17 bit/pár enyhítést.
- **Korlát:** r nem tiszta lassulási idő: a rámpa (Δγ, Δβ) mélységenként újra van választva (Δγ 1,82 → 2,37, Δβ 0,315 → 0,175), ε ≈ 0,4–0,6, messze a kis hibasűrűségű KZ-tartománytól. A kitevő leírása, nem KZ-tesztje.

![T_eff](fig_teff.png)

![KZ és jóslat](fig_kz_pred.png)

## 6. Egységes mértékegység: bit a keresési tér bitjére

A keresési tér bitjei: p pár → p·log2 3 bit (log2 3 = 1,585 bit/pár); súlyozott MaxCut-nál 1 bit/csúcs. A projekt meredekségét osztom 1,585-tel; a Linear-Ramp QAOA η-ja (a feladatban megadott 0,22 és 0,05 bit/csúcs; a cikkből nem ellenőriztem újra) változatlan. Zárójelben a bit/qubit (3 qubit/pár), hogy látszódjon, mennyit számít az egység.

| módszer (a projekt p = 4–12, m = 2) | bit/pár | bit/keresési-tér-bit | bit/qubit |
|---|---|---|---|
| QAOA r=4 | -1,04 | -0,658 | -0,348 |
| QAOA r=12 | -0,53 | -0,335 | -0,177 |
| QAOA r=32 | -0,31 | -0,197 | -0,104 |
| QAOA r=64 | -0,20 | -0,128 | -0,067 |
| 1-opt | -0,20 | -0,128 | -0,067 |
| SA | -0,07 | -0,047 | -0,025 |
| Linear-Ramp QAOA, 10 réteg (MaxCut) | — | −0,22 | −0,22 |
| Linear-Ramp QAOA, 100 réteg (MaxCut) | — | −0,05 | −0,05 |

- Hasonló mélységen a projekt QAOA-ja a keresési tér bitjeire vetítve meredekebb: r = 12 (−0,34) vs. 10 réteg (−0,22): 1,52-szeres; r = 64 (−0,13) vs. 100 réteg (−0,05): 2,55-szeres. A romlás r-rel mindkét helyen enyhül, a sorrend ugyanaz.
- **Az összevetés nem tisztességes**, mert: (i) más a példányosztály (itt: egész együtthatós, páronként 3 értékű, kényszeres D2D-feladat, szűretlen véletlen példányok; ott: súlyozott MaxCut); (ii) más a keverő és a tér (XY-gyűrű az egy-gerjesztéses altérben W-kezdéssel vs. X-keverő a teljes térben), a mélység fogalma sem azonos kapurétegszámban; (iii) a rámpa itt p = 4-en, 10 példányon választott két paraméter, ott a cikk saját szabálya; (iv) p = 4–12 szűk tartomány (a meredekség a p = 4–12 görbe illesztése, nem aszimptotika), a MaxCut-méret nem azonos; (v) a mértékegység a nevezőben qubit vs. keresési bit 1,9-szeres eltérést jelent; (vi) a mért mennyiség egyezése (várható P(opt) vs. valószínűségi/geometriai átlag, a MaxCut Z2-szimmetriája miatti 2-es tényező) a cikkből nem ellenőrzött. A számok nagyságrendi összevetésre jók, nem azt mutatják, hogy az egyik protokoll jobb.

## 7. Hardveres minták (opcionális): T_eff(zaj) és Gibbs-alapvonal

Bemenet: a 6. futás (`submit_20261124_150528`, ibm_kingston, KM r = 3, twirling és DD nélkül, 15 példány × 2048 minta). A bitsorrendet, az érvényességet, a költséget és az optimumot a `run_ibm_hw2.metrics_from_counts` szerint másoltam; a tárolt `feasible_raw`, `p_opt_raw`, `p_opt_post` értékeket mind a 15 példányon 1e-12-n belül reprodukáltam (assert). Az utószűrt (érvényes) minták 81 állapoton vett gyakoriságára momentumillesztést végeztem (OLS a nullás gyakoriságok miatt torz, csak tájékoztató), bootstrap-CI-vel a mintákon. A Gibbs-mintavevő: P(x) ∝ exp(−C/T_hw) a 81 érvényes állapoton, P_opt = n_opt·exp(−C_opt/T)/Z.

| mennyiség (15 példány átlaga) | érték | 95%-os intervallum a példányok közt |
|---|---|---|
| érvényes arány (nyers) | 0,378 | [0,357; 0,408] |
| τ_hw = T_hw/σ_C (utószűrt minták) | 0,438 | [0,377; 0,533] |
| τ_ideális (ugyanaz az áramkör, szimuláció) | 0,355 | [0,293; 0,472] |
| τ_hw / τ_ideális (átlag) | 1,242 |  |
| utószűrt P_opt, hardver (mért) | 0,137 | [0,084; 0,184] |
| Gibbs P_opt T_hw-n | 0,148 | [0,077; 0,220] |
| utószűrt P_opt, ideális szimuláció | 0,157 | [0,112; 0,200] |
| Gibbs P_opt az ideális T-n | 0,194 | [0,100; 0,285] |
| nyers P_opt lövésenként, hardver (mért) | 0,052 | [0,031; 0,071] |
| egyenletes érvényes tipp P_opt | 0,012 |  |
| R² (OLS, csak a nem nulla gyakoriságok) | 0,65 |  |
| KL(hardver ‖ Gibbs T_hw-n), nat | 0,16 |  |

- **T_eff(zaj):** a zaj a hőmérsékletet σ_C-egységben 0,355-ről 0,438-ra emeli (×1,24) r = 3-nál, p = 4-en. A tisztán termikus kép (T-nek csak a kiolvasott energiáját tartva meg) szerint a zaj kb. 24%-kal melegebb eloszlást ad.
- **Gibbs-alapvonal:** a T_hw-s Gibbs-mintavevő P_opt-ja 0,148 egy érvényes mintára, a hardver utószűrt értéke 0,137 (különbség 0,011 [-0,002; 0,022], 0-t tartalmaz): **az utószűrt hardveres kimenet P_opt-ja statisztikailag nem különböztethető meg egy ugyanolyan energiájú Boltzmann-mintavevőétől.** Lövésenként (a Gibbs-mintavevő mindig érvényes mintát ad) a Gibbs-mintavevő 0,148, a hardveré nyersen 0,052 (a 37,8%-os érvényes arány miatt). A példányok 47%-án esik a hardveres érték a bootstrap-sávba (a sáv csak a minta zaját fedi).
- Mivel a Boltzmann-alak p = 4, r = 3-on már az ideális szimulációt is ~1,2-szeresen túlbecsüli (saját-T diagnosztika), a „hardver ≈ Gibbs” egyezés részben ennek a hibának és a 15 példány szórásának a keveréke; ebből nem következik, hogy a hardver kimenete termikus mintavétel lenne.

## 8. Ítélet: entrópikus-e a romlás?

**Röviden: részben igen, de a rögzített T_eff-es entrópikus szabály, ahogy előre leírtam, megbukott.**

- **Ami igaz:** a P_opt méretfüggésének fő forrása az állapotsűrűség. Ha a QAOA által elért átlagos költségből (⟨C⟩) számolt Boltzmann-eloszlást vesszük a pontos g(C)-vel, a P_opt p = 4–12-n tényezőn belül (r = 2–4-en ±15%, r ≥ 6-on +25 … +50%, r = 1-en ×0,32) és a meredekség r ≥ 2-nél ≤ 0,09 bit/pár eltéréssel egyezik a tényleges −1,05 (r = 4) és −0,61 (r = 12, p = 8–12) bit/párral. A farok (P-súlyozott és alsó-ablak illesztés) közelítőleg termikus (R² 0,6–0,8).
- **Ami nem igaz:** T_eff mérettől független. σ_C-egységben r ≥ 4-nél a QAOA a mérettel hűl (r = 12: d ln τ/dp = −0,069/pár, τ(p=12)/τ(p=4) = 0,55), r = 1-nél melegszik. Az előre rögzített jóslat (τ(r) a p = 4–8-ról) p = 10–12-n S1-en és S2-n is elbukott: r ≥ 6-on 2,5–3-szorosan alulbecsli P_opt-ot, és a meredekséget 0,24–0,38 bit/párral túlbecsli (r ≥ 4; azaz a fix-T-s kép szerint a romlás gyorsabb lenne, mint a valódi). Ahol T_eff (`scale`-egységben) tényleg állandó (r = 3–4), a jóslat 20%-on belül jó p = 10-ig, p = 12-n 0,8–0,9 (r = 3, 4).
- **A hőmérséklet nem a teljes történet:** (i) az optimum mély körökben a Boltzmann-görbe alatt (kb. 0,4–0,6 bit), r = 1-en fölötte van; (ii) a maradék a Hamming-távolsággal rendszeresen csökken (−0,3 … −0,75 nat/regiszter), vagyis a QAOA nem csak a költséget, hanem a konfigurációs szerkezetet is érzi; (iii) azonos költségű állapotok P-je 3–6-szoros szórású; (iv) a regiszterhibák korreláltak, a szorzatalak 2–7-szeresen alulbecsli P_opt-ot.
- **Az irány:** a valódi romlás lassabb, mint amit fix T_eff adna, mert a mélyebb körök (r ≥ 4) nagyobb p-n relatíve hidegebb eloszlást adnak. A QAOA és az 1-opt közti romlási különbség (−1,04 és −0,53 vs. −0,20 bit/pár) nagy részét tehát az entrópia és a QAOA által elért energiasűrűség együtt adja; azt viszont, hogy az energiasűrűség a mérettel hogyan változik (r ≥ 4-en javul σ_C-egységben), ez a kép nem magyarázza, ahhoz a dinamikát kellene érteni.

## 9. Korlátok

- Egy példánycsalád (m = 2, szűretlen véletlen D2D-példányok, egész együtthatók), egy rámpa (p = 4-en választott, rögzített), hét mélység; a jóslat próbamérete csak p = 10–12 (30 példány), p = 9 kimaradt; a p = 10–12 már szoros szomszédja a tanító p = 8-nak, a „méreten kívüli” próba rövid.
- A T_eff ML-definíciója az energiára támaszkodik, ezért a „saját T” diagnosztika részben körkörös; a regresszió-alapú T_eff, a farokra illesztett és az ML-becslők eltérnek, T_eff értéke becslőfüggő (a fő jóslat csak az ML-t használja).
- A normálás befolyásolja a drift nagyságát (σ_C vs. `scale` vs. nyers); a verdikt irányát nem, a mértékét igen. A normálásokat előre megadtam, de a `scale`-egységben jobb egyezést (r = 3–4) utólag veszem észre és nem a fő szabályban használtam.
- r = 1-nél az ML-hőmérséklet gyengén meghatározott (az eloszlás alig hűlt), és p = 12-n a P_opt ~ 1e-5 nagyságrendű.
- A maradék-elemzés (Hamming, szintek közti szórás, R² változatok) és a KZ-rész utólagos, nem előre rögzített; a KZ-kitevő nem tiszta KZ-teszt (r nem tiszta lassulási idő, ε nagy). A KZ-részben a többszörös optimumú példányok (p-től függően 20–53%: p = 11-n 16/30) kimaradnak, ez torzíthat.
- A tényleges P_opt statisztikai bizonytalanságát nem mintavétel adja (pontos szimuláció), hanem a példányok közti szórás; az aggregátumok CI-i csak ezt fedik, rögzített magokra.
- A hardveres rész: 15 példány, egy gép, egy nap, utószűrt (érvényes) 750 körüli minta példányonként; a T_hw becslése torzított lehet (a zaj nem termikus, a Boltzmann-alak p = 4, r = 3-on is 1,2-szeres hibával jár). A LR-QAOA összevetés számai a feladatleírásból valók.
- A skálázási szabály az ideális szimulációra vonatkozik; hardveren a zaj a döntő, így a hardveres romlás magyarázatához ez csak kontextus.

## Fájlok

`termikus_core.py` (szimuláció + illesztések), `verify.py` (1e-9-es ellenőrzés, `verify_result.json`), `analysis.py` (aggregáció, jóslat, KZ, egységek, ábrák), `hw_thermal.py` (hardveres rész, `hw_thermal.json`), `make_md.py` (ez a jelentés), `raw/` (példányonkénti nyers kimenet), `termikus.json` (összesített eredmények), `fig_teff.png`, `fig_kz_pred.png`.
