#!/usr/bin/env python
"""Appends the results sections to termikus.md (the pre-registered rule block is left byte-identical)."""
import os, sys, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "termikus.json"), encoding="utf-8"))
md = open(os.path.join(HERE, "termikus.md"), encoding="utf-8").read()
cut = md.index("6. **Nem előre rögzített")
cut = md.index("\n", cut) + 1
head = md[:cut]
T, P, K = d["table"], d["prediction"], d["kz"]
RS = [1, 2, 3, 4, 6, 8, 12]
PS = list(range(4, 13))
f = lambda x, n=2: (("%." + str(n) + "f") % x).replace(".", ",")
L = []
def tbl(h, rows):
    L.append("| " + " | ".join(h) + " |"); L.append("|" + "---|" * len(h))
    for r in rows: L.append("| " + " | ".join(str(c) for c in r) + " |")
    L.append("")

L.append("\n## 1. Ellenőrzés és adatok\n")
v = json.load(open(os.path.join(HERE, "verify_result.json")))
L.append(f"- Skálázási család: m = 2, p = 4–12, magok 2000–2029, 30 példány/méret (nem szűrt), a `results_scale/scale_m2.json` rámpája (p = 4-en választva, `cp_seq`). A teljes P(x) az érvényes altérben ({{3^p}} amplitúdó) számolva, r = 1, 2, 3, 4, 6, 8, 12.")
L.append(f"- 12 qubites v3-tesztpéldányok: a 30 `test` példány (`results_v3/instances.json`), a `fixed_ramp.json` `sel12` rámpájával.")
L.append(f"- **P(opt) egyezés a tárolt értékekkel:** skálázási család 1890 érték, max |Δ| = {v['scale_vs_stored']['max_abs_diff']:.1e}; v3 12 qubit 210 érték (30 példány × 7 mélység, soronkénti tárolt dg/db), max |Δ| = {v['v3_vs_fixed_ramp']['max_abs_diff']:.1e}; a példányok újragenerálása azonos. A teljes eloszlás a független `d2d_v3.CP3` szimulátorral is egyezik (28 eset, max |ΔP| = {v['cp3_vs_sim_full_distribution']['max_abs_diff_P']:.1e}). Küszöb: 1e-9, teljesül.")
L.append(f"- **Projekt-meredekségek újraszámolva** a saját P(opt)-omból (log2 a példányátlagból, p = 4–12): r = 4: {f(d['slopes_bit_per_pair']['4']['arith']['slope'])} [{f(d['slopes_bit_per_pair']['4']['arith']['lo'])}; {f(d['slopes_bit_per_pair']['4']['arith']['hi'])}]; r = 12: {f(d['slopes_bit_per_pair']['12']['arith']['slope'])} [{f(d['slopes_bit_per_pair']['12']['arith']['lo'])}; {f(d['slopes_bit_per_pair']['12']['arith']['hi'])}] bit/pár (ALLAPOT: −1,04 és −0,53). Egyezik.")
L.append(f"- A jóslati szabály blokkjának SHA-256-ja a futtatáskor és most azonos: `{d['meta']['rule_sha256_now'][:16]}…` ({'változatlan' if d['meta']['rule_unchanged_since_run'] else 'VÁLTOZOTT'}).")
L.append("- Minden futtatás gépidő nélküli, ideális szimuláció; hardvert, IBM Runtime-ot nem hívtam. Bájtkód nem íródott a projektbe (`PYTHONDONTWRITEBYTECODE`).\n")

L.append("## 2. Termikus illesztés, T_eff(r, p)\n")
L.append("**Költségnormálás.** A fő egység σ_C, a költség szórása az érvényes tér egyenletes eloszlása szerint (példányonként, a 3^p állapoton). Másodlagos: `scale`, a kód költségrétegének normálása (a nem büntetett QUBO legnagyobb Ising-együtthatója; a rámpa γ-ja ebben az egységben értendő), és nyers költség. (A legkisebb nem nulla rést nem használtam: a költségek egészek, a rés mindenütt 1, így nem skáláz.)\n")
L.append("**T_eff fő becslője: ML/momentumillesztés** a pontos állapotsűrűséggel (⟨C⟩_Boltzmann = ⟨C⟩_QAOA). Ez nem a log P ~ C regresszió: a regresszió meredeksége a kimenet nagy költségű tömegén múlik, és a mérettel egyre rosszabb (lásd R² lent).\n")
L.append("**2.1 τ = T_ML/σ_C**, 30 példány átlaga (az utolsó oszlop d ln τ / dp, 95%-os bootstrap-CI, példányszintű regresszió p = 4–12):\n")
tbl(["r"] + [f"p={p}" for p in PS] + ["dlnτ/dp"], [[r] + [f(T[f"{p}|{r}"]["tau_ml"]["mean"], 3) for p in PS] + [f"{f(d['drift'][str(r)]['sigma']['dlnT_dp_inst'],3)} [{f(d['drift'][str(r)]['sigma']['dlnT_dp_inst_ci'][0],3)}; {f(d['drift'][str(r)]['sigma']['dlnT_dp_inst_ci'][1],3)}]"] for r in RS])
L.append("**2.2 τ' = T_ML/scale** (a kód saját költségegysége):\n")
tbl(["r"] + [f"p={p}" for p in PS] + ["dlnτ'/dp"], [[r] + [f(T[f"{p}|{r}"]["taus_ml"]["mean"], 3) for p in PS] + [f"{f(d['drift'][str(r)]['scale']['dlnT_dp_inst'],3)} [{f(d['drift'][str(r)]['scale']['dlnT_dp_inst_ci'][0],3)}; {f(d['drift'][str(r)]['scale']['dlnT_dp_inst_ci'][1],3)}]"] for r in RS])
L.append("**2.3 Nyers T_ML** (költségegység): r = 4: " + ", ".join(f"p={p}: {f(T[f'{p}|4']['T_ml']['mean'],1)}" for p in (4, 8, 12)) + "; r = 12: " + ", ".join(f"p={p}: {f(T[f'{p}|12']['T_ml']['mean'],1)}" for p in (4, 8, 12)) + f". d ln T / dp (nyers) = {f(d['drift']['4']['raw']['dlnT_dp'],3)} (r = 4), {f(d['drift']['12']['raw']['dlnT_dp'],3)} (r = 12).\n")
L.append("**Tanulság.** T_eff a mérettől nem független. σ_C-egységben r ≤ 3-nál nagyjából állandó (r = 3: ±0,00/pár), r ≥ 4-nél a QAOA a mérettel hűl (r = 12: τ 0,166 → 0,091, d ln τ/dp = −0,069/pár), r = 1-nél melegszik (0,58 → 1,8; itt az ML-hőmérséklet is megbízhatatlan, mert az eloszlás alig hűlt). A `scale`-egységben r = 3–4-nél lényegében állandó (r = 4: −0,008/pár, a p = 4–12 tartományon 0,32 → 0,30), r ≥ 6-nál itt is hűl (−0,034 … −0,061). Nyers egységben T növekszik a mérettel, mert σ_C ~ √p.\n")
L.append("**2.4 Más T_eff-becslők** (τ egysége σ_C, 30 példány átlaga; a regresszió nem normált egyenes, csak összevetésre):\n")
rows = []
for p in (8, 12):
    for r in (2, 4, 12):
        e = T[f"{p}|{r}"]
        rows.append([p, r] + [f(e[k]["mean"], 2) for k in ("tau_ml", "tau_ols", "tau_ols_trim", "tau_w", "tau_low", "tau_lev")])
tbl(["p", "r", "ML", "OLS (összes állapot)", "OLS (P < 1e-6/N kihagyva)", "P-súlyozott", "alsó 10% ablak", "költségszint-illesztés"], rows)
L.append("Az ML és az alsó-ablak becslő r ≥ 4-en ±30%-on belül egyezik, a P-súlyozott 1,2–1,9-szer melegebb, az összes állapotra illesztett OLS 1,4–9-szer melegebb (p = 12: 1,6× r = 2-n, 2,8× r = 4-en, 9× r = 12-n): a teljes tartományon a ln P(C) nem egyenes (a kimenet tömege és az alacsony energiájú farok más meredekségű). A költségszintes illesztés r = 2-n instabil (R² ~ 0,03–0,5), mert kevés, szétszórt szinten gyenge az illesztés.\n")
L.append("**2.5 R²** (30 példány átlaga):\n")
rows = []
for p in (4, 8, 12):
    for r in (2, 4, 12):
        e = T[f"{p}|{r}"]
        rows.append([p, r] + [f(e[k]["mean"], 2) for k in ("r2", "r2_w", "r2_low", "r2_lev", "r2_lev_w")] + [f(e["n_tiny"]["mean"], 0), f(e["kl"]["mean"], 2), f(e["tv_levels"]["mean"], 2)])
tbl(["p", "r", "R² állapotszint, OLS", "R² P-súlyozott", "R² alsó 10%", "R² költségszint (szintek egyenlő súlya)", "R² költségszint (állapotszámmal súlyozva)", "P·N<1e-6 állapotok átl. száma", "KL(P‖Boltzmann)", "TV (költségszint-eloszlás)"], rows)
L.append("Az egyenes jól illik p = 4-en (R² ≈ 0,7–0,8) és egyre rosszabbul nagyobb p-n, mély körökben (p = 12, r = 12: R² = 0,20 az állapotokra). A P-súlyozott és az alsó-ablak R² (0,6–0,8) nagyobb: a **farokban és ott, ahol a valószínűség van, a kép közelítőleg termikus**, a bulkban nem. A közel nulla valószínűségű állapotok (n_tiny) a trimmelt illesztés szerint a meredekséget alig mozgatják (OLS vs. trimmelt τ: p = 12-n r = 4: 0,676 vs. 0,676; r = 8: 0,593 vs. 0,597; r = 12: 0,818 vs. 0,836, azaz ≤ 2%). n_zero = 0 mindenhol, nem kellett semmit padlózni.\n")

L.append("## 3. Az optimum helye az illesztett egyeneshez képest (ln P_opt maradéka)\n")
L.append("Az érték az optimális állapot(ok) ln P-jének eltérése az illesztett egyenestől, nat; pozitív = fölötte. A maradékot négy egyeneshez adom meg, mert az előjel az illesztéstől függ.\n")
rows = []
for p in (4, 8, 12):
    for r in (1, 2, 4, 12):
        e = T[f"{p}|{r}"]
        rows.append([p, r, f(e["res_opt"]["mean"], 2), f(e["res_opt_frac_pos"], 2), f(e["res_opt_w"]["mean"], 2), f(e["res_opt_w_frac_pos"], 2), f(e["res_opt_low"]["mean"], 2), f(e["res_opt_low_frac_pos"], 2), f(e["log2_popt_own_over_actual"]["mean"], 2)])
tbl(["p", "r", "az összes állapotra illesztett OLS-hez", "része fölötte", "P-súlyozotthoz", "része fölötte", "alsó 10% ablakhoz", "része fölötte", "log2(P_Boltzmann,ML(opt) / P_tényleges(opt))"], rows)
L.append("- **A globális egyeneshez képest az optimum mindig fölötte van** (r ≥ 4-nél a példányok 97–100%-ában; p = 12-n +6 … +13 nat), mert a bulkra illesztett egyenes lapos. Ez inkább a lineáris alak elégtelenségét mutatja, mint az optimum különlegességét.\n- A **P-súlyozott egyeneshez** képest ≈ 0 (kis r, p ≥ 6: enyhén fölötte, +0,4 … +1,2; mély körökben mindkét előjel).\n- Az **alsó ablak egyeneséhez** és az **ML-Boltzmann görbéhez** képest közepes és mély körökben (r = 4–8, p ≥ 10) az optimum **alatta** van: −0,43 … −0,78 nat (a példányok 3–23%-a van fölötte); r = 12-n kisebb és bizonytalan (+0,02 … −0,37 nat, 30–47% fölötte). Az ML-Boltzmann görbe r ≥ 6, p ≥ 10-en 1,25–1,5-szer túlbecsüli P_opt-ot (0,3–0,6 bit). **r = 1-en fordított:** a Boltzmann 3-szor alulbecsli (az optimum fölötte).\n- Összefoglalva: a legalsó farokban (az optimum) a QAOA nem követi pontosan az egyenest; az irány r-től függ (r ≤ 2: fölötte, r ≥ 6: alatta), a nagysága tipikusan 0,3–1,1 nat (0,2–0,6 bit).\n")

L.append("**Maradékok szerkezete: Hamming-távolság az optimumtól** (regiszterek száma, amelyben az állapot eltér a legközelebbi optimumtól). A maradék az összes-állapot OLS-hez képest, 30 példány átlaga, nat:\n")
rows = []
for (p, r) in ((8, 4), (12, 4), (12, 12)):
    rr = d["res_by_d_mean"][f"{p}|{r}"]
    rows.append([p, r] + [f(x, 2) for x in rr] + [""] * (13 - len(rr)))
tbl(["p", "r"] + [f"d={i}" for i in range(13)], rows)
rows = []
for p in (4, 8, 12):
    for r in (2, 4, 12):
        e = T[f"{p}|{r}"]
        rows.append([p, r, f(e["joint_d"]["mean"], 2), f(e["joint_c"]["mean"], 3), f(e["r2_joint"]["mean"] - e["r2"]["mean"], 3), f(e["corr_cd"]["mean"], 2), f(e["within_level_std"]["mean"], 2)])
tbl(["p", "r", "d parciális együtthatója (nat/regiszter)", "C együtthatója közös illesztésben", "ΔR² (d hozzáadása)", "corr(C, d)", "ln P szórása azonos költségszinten (nat)"], rows)
L.append("A maradék **erősen függ a Hamming-távolságtól**: monoton csökken d-vel (p = 12, r = 12: +13 nat d = 0-nál, −1,0 nat d = 12-nél). C rögzítése mellett is marad parciális hatás: **−0,1 … −0,2 nat/regiszter r ≤ 2-nél, −0,3 (r = 4), −0,55 … −0,75 (r = 8–12)** p ≥ 6-on, vagyis a QAOA a közel-optimális konfigurációknak (Hamming-értelemben) több valószínűséget ad, mint amennyit a költségük indokolna (kb. e^0,55 ≈ 1,7-szeres regiszterenként). A d javítja az illesztést, de keveset (ΔR² 0,01–0,09). A fő hibaforrás ezzel együtt a degeneráció feloldása: azonos költségű állapotokon ln P szórása 0,5 … 1,8 nat (a P tényezője akár 6-szoros), ami egy tisztán C-től függő eloszlásban nulla lenne. Megjegyzés: a d korrelál C-vel (≈ 0,3–0,4), és a lineáris C-tag a nemlineáris ln P(C)-t nem fogja meg, így a d egy része a nemlinearitást is átveszi.\n")

L.append("## 4. Jóslat p = 10–12-re, a p = 4–8 T_eff-ből (a rögzített szabály szerint)\n")
L.append("Tanított τ(r) (σ_C-egység, p = 4–8 átlag): " + ", ".join(f"r={r}: {f(d['tau_train']['sigma'][str(r)],3)}" for r in RS) + ".\n")
L.append("Csoportszintű hányados: mean(P̂_opt) / mean(P_opt tényleges). Zárójelben a példányonkénti log2(P̂/P) átlaga (σ_C-s jóslat). `scale`: τ' átvitele; `saját T`: a próbapéldány saját T_ML-je (nincs T-átvitel, csak a Boltzmann-alak hibája); `extrap`: ln τ lineáris extrapolációja p-ben.\n")
rows = []
for p in (10, 11, 12):
    for r in RS:
        e = P[f"{p}|{r}"]
        rows.append([p, r, f"{100*e['actual_mean']:.3f}%", f"{f(e['sigma']['ratio_of_means'])} ({e['sigma']['log2_ratio_mean']:+.2f})", f(e["scale"]["ratio_of_means"]), f(e["raw"]["ratio_of_means"]), f(e["extrap"]["ratio_of_means"]), f(e["own"]["ratio_of_means"])])
tbl(["p", "r", "tényleges P_opt", "σ_C-s jóslat / tényleges (log2)", "`scale` jóslat / tényleges", "nyers T / tényleges", "extrap. / tényleges", "saját T / tényleges"], rows)
s1 = d["S1"]
L.append(f"**S1 (szint, [0,67; 1,5] minden p = 10–12, r esetén): elbukott minden változatra.** A legrosszabb hányados tényező: σ_C-s {f(s1['sigma']['worst_factor'])}×, `scale` {f(s1['scale']['worst_factor'])}×, nyers T {f(s1['raw']['worst_factor'])}×, extrapolált {f(s1['extrap']['worst_factor'])}×, saját T {f(s1['own']['worst_factor'])}×. A fő (σ_C-s) szabály r = 2–4-en p = 10-en jó (0,97–1,03), de p = 12-n r = 3–4-en 0,67/0,59, r ≥ 6-on 0,4–0,3 (a jóslat 2,5–3-szor **alulbecsli** P_opt-ot, mert a valódi QAOA a mérettel hűl).\n")
L.append("**S2 (meredekség p = 8 → 12, bit/pár; |eltérés| ≤ 0,15 minden r-en kellene):**\n")
rows = []
for r in RS:
    e = d["S2"][str(r)]
    rows.append([r, f(e["actual"]), f"{f(e['sigma'])} ({e['sigma_diff']:+.2f})", f"{f(e['scale'])} ({e['scale_diff']:+.2f})", f"{f(e['extrap'])} ({e['extrap_diff']:+.2f})", f"{f(e['own'])} ({e['own_diff']:+.2f})"])
tbl(["r", "tényleges", "σ_C-s fix τ", "`scale` fix τ'", "extrap. τ(p)", "saját T (alak + DOS)"], rows)
L.append("S2 elbukott a σ_C-s (eltérés −0,24 … −0,38 bit/pár r ≥ 4-nél) és a `scale`-es szabályra is (−0,13 … −0,26); az extrapolált τ(p) r ≥ 6-nál jó meredekséget ad (±0,12), de r ≤ 4-nél és a szinten rossz. A saját T-vel (T-átvitel nélkül) a meredekség r ≥ 2-nél ≤ 0,09 bit/pár eltéréssel jó (r = 1: −0,15).\n")
sl = d["slopes_bit_per_pair"]
L.append("**Meredekség p = 4–12 felett** (bit/pár; számtani/mértani példányátlag, jósolt fix-τ, jósolt saját-T): " + "; ".join(f"r={r}: {f(sl[str(r)]['arith']['slope'])}/{f(sl[str(r)]['geo']['slope'])}, {f(sl[str(r)]['pred_sigma'])}, {f(sl[str(r)]['own'])}" for r in RS) + ".\n")
L.append("**Hibaforrások szétválasztása:** a T-átvitel hibája a domináns, nem a Boltzmann-alak. A saját-T diagnosztika p = 10–12-n r = 2–4-en 0,85–1,14-szeres hányadossal találja el P_opt-ot, r ≥ 6-on 1,25–1,5-szörösen túlbecsüli, r = 1-en 0,32-szeresen alulbecsüli. Az átvitt τ(r)-es jóslat r ≥ 6-nál 2,4–3,1-szeresen alulbecsül, azaz kb. kétszer rosszabb, mint a saját-T. A **tanulság**: ha a QAOA által elért energiasűrűség (⟨C⟩) adott, a pontos állapotsűrűség és a Boltzmann-alak P_opt-ot tényezőn belül megadja; azt azonban, hogy a QAOA mennyi energiát vesz ki, nem rögzített hőmérséklet adja. (A saját-T diagnosztika részben körkörös: a T az energiából jön.)\n")

L.append("## 5. Kibble–Zurek-kép: regiszterenkénti hibasűrűség\n")
L.append("ε_j = annak valószínűsége, hogy a j. regiszter nem az (első) optimumbeli értéket veszi fel; ε az átlag a regisztereken és a példányokon. Csak egyértelmű optimumú példányok (n_opt = 1): p = 4: " + str(K["4|4"]["n_unique"]) + "/30, p = 8: " + str(K["8|4"]["n_unique"]) + "/30, p = 12: " + str(K["12|4"]["n_unique"]) + "/30 (a többi többszörös optimumú, kihagyva; p = 11-n csak 14/30 egyértelmű).\n")
rows = []
for r in RS:
    rows.append([r] + [f(K[f"{p}|{r}"]["eps_mean"], 3) for p in (4, 6, 8, 10, 12)] + [f(K[f"{p}|{r}"]["ratio_of_means"], 2) for p in (4, 8, 12)])
tbl(["r"] + [f"ε, p={p}" for p in (4, 6, 8, 10, 12)] + [f"Π(1−ε)/P_opt, p={p}" for p in (4, 8, 12)], rows)
L.append("**Kitevő** (ε ∝ r^(−μ), a példányátlag ε-ra illesztve, 95%-os bootstrap-CI a példányokon):\n")
rows = []
for p in PS:
    e = d["kz_fits"][str(p)]
    rows.append([p] + [f"{f(e[k]['exponent'],3)} [{f(e[k]['lo'],3)}; {f(e[k]['hi'],3)}]" for k in ("r1-12", "r2-12", "r4-12")])
tbl(["p", "μ, r = 1–12", "μ, r = 2–12", "μ, r = 4–12"], rows)
L.append("- **ε intenzív:** rögzített r-en alig függ p-től (d ln ε / dp = " + ", ".join(f"r={r}: {d['eps_vs_p_dln_dp'][str(r)]:+.3f}" for r in (1, 4, 12)) + "/pár). Ez a mérettől független regiszterenkénti hibasűrűség képe.\n- **μ ≈ 0,2–0,3** p ≥ 8-on (p = 12: 0,22 [0,20; 0,23] r = 1–12-re, 0,27 r ≥ 2-re); kisebb p-n kisebb (p = 4: 0,11–0,18), vagyis a kitevő a mérettel nő, és nem univerzális. Ez lassú hatványtörvény, és a fedés csak egy nagyságrend (r = 1–12), nincs scaling-ablak.\n- **A szorzatalak megbukott:** Π(1−ε_j)/P_opt = 0,14–0,55 (r = 4: 0,34 → 0,19, r = 12: 0,33 → 0,14, p = 4 → 12), a szorzat 2–7-szer **alulbecsli** P_opt-ot: a regiszterhibák pozitívan korreláltak (ha a többi jó, ez is nagyobb eséllyel jó). A meredekség viszont közelítőleg megvan: a szorzatalak p = 4–12 meredeksége r = 4-en " + f(d["kz_product_slopes"]["4"]["slope_prod"]) + " vs. tényleges " + f(d["kz_product_slopes"]["4"]["slope_true"]) + ", r = 12-n " + f(d["kz_product_slopes"]["12"]["slope_prod"]) + " vs. " + f(d["kz_product_slopes"]["12"]["slope_true"]) + " bit/pár (egyértelmű optimumú példányok): az intenzív ε a romlás nagyságrendjét adja, a korrelációk 0,1–0,17 bit/pár enyhítést.\n- **Korlát:** r nem tiszta lassulási idő: a rámpa (Δγ, Δβ) mélységenként újra van választva (Δγ 1,82 → 2,37, Δβ 0,315 → 0,175), ε ≈ 0,4–0,6, messze a kis hibasűrűségű KZ-tartománytól. A kitevő leírása, nem KZ-tesztje.\n")
L.append("![T_eff](fig_teff.png)\n\n![KZ és jóslat](fig_kz_pred.png)\n")

L.append("## 6. Egységes mértékegység: bit a keresési tér bitjére\n")
u = d["units"]
L.append("A keresési tér bitjei: p pár → p·log2 3 bit (log2 3 = 1,585 bit/pár); súlyozott MaxCut-nál 1 bit/csúcs. A projekt meredekségét osztom 1,585-tel; a Linear-Ramp QAOA η-ja (a feladatban megadott 0,22 és 0,05 bit/csúcs; a cikkből nem ellenőriztem újra) változatlan. Zárójelben a bit/qubit (3 qubit/pár), hogy látszódjon, mennyit számít az egység.\n")
rows = []
for k, v in u["project"].items():
    rows.append([k, f(v["bit_per_pair"]), f(v["bit_per_searchbit"], 3), f(v["bit_per_qubit"], 3)])
rows += [["Linear-Ramp QAOA, 10 réteg (MaxCut)", "—", "−0,22", "−0,22"], ["Linear-Ramp QAOA, 100 réteg (MaxCut)", "—", "−0,05", "−0,05"]]
tbl(["módszer (a projekt p = 4–12, m = 2)", "bit/pár", "bit/keresési-tér-bit", "bit/qubit"], rows)
L.append(f"- Hasonló mélységen a projekt QAOA-ja a keresési tér bitjeire vetítve meredekebb: r = 12 (−0,34) vs. 10 réteg (−0,22): {f(u['ratio_project_r12_over_lr10'])}-szeres; r = 64 (−0,13) vs. 100 réteg (−0,05): {f(u['ratio_project_r64_over_lr100'])}-szeres. A romlás r-rel mindkét helyen enyhül, a sorrend ugyanaz.\n- **Az összevetés nem tisztességes**, mert: (i) más a példányosztály (itt: egész együtthatós, páronként 3 értékű, kényszeres D2D-feladat, szűretlen véletlen példányok; ott: súlyozott MaxCut); (ii) más a keverő és a tér (XY-gyűrű az egy-gerjesztéses altérben W-kezdéssel vs. X-keverő a teljes térben), a mélység fogalma sem azonos kapurétegszámban; (iii) a rámpa itt p = 4-en, 10 példányon választott két paraméter, ott a cikk saját szabálya; (iv) p = 4–12 szűk tartomány (a meredekség a p = 4–12 görbe illesztése, nem aszimptotika), a MaxCut-méret nem azonos; (v) a mértékegység a nevezőben qubit vs. keresési bit 1,9-szeres eltérést jelent; (vi) a mért mennyiség egyezése (várható P(opt) vs. valószínűségi/geometriai átlag, a MaxCut Z2-szimmetriája miatti 2-es tényező) a cikkből nem ellenőrzött. A számok nagyságrendi összevetésre jók, nem azt mutatják, hogy az egyik protokoll jobb.\n")

if "hw" in d:
    h = d["hw"]; s = h["summary"]
    L.append("## 7. Hardveres minták (opcionális): T_eff(zaj) és Gibbs-alapvonal\n")
    L.append("Bemenet: a 6. futás (`submit_20261124_150528`, ibm_kingston, KM r = 3, twirling és DD nélkül, 15 példány × 2048 minta). A bitsorrendet, az érvényességet, a költséget és az optimumot a `run_ibm_hw2.metrics_from_counts` szerint másoltam; a tárolt `feasible_raw`, `p_opt_raw`, `p_opt_post` értékeket mind a 15 példányon 1e-12-n belül reprodukáltam (assert). Az utószűrt (érvényes) minták 81 állapoton vett gyakoriságára momentumillesztést végeztem (OLS a nullás gyakoriságok miatt torz, csak tájékoztató), bootstrap-CI-vel a mintákon. A Gibbs-mintavevő: P(x) ∝ exp(−C/T_hw) a 81 érvényes állapoton, P_opt = n_opt·exp(−C_opt/T)/Z.\n")
    g = lambda k, n=3: f(s[k]["mean"], n)
    tbl(["mennyiség (15 példány átlaga)", "érték", "95%-os intervallum a példányok közt"], [
        ["érvényes arány (nyers)", g("feasible"), f"[{f(s['feasible']['lo'],3)}; {f(s['feasible']['hi'],3)}]"],
        ["τ_hw = T_hw/σ_C (utószűrt minták)", g("tau_hw"), f"[{f(s['tau_hw']['lo'],3)}; {f(s['tau_hw']['hi'],3)}]"],
        ["τ_ideális (ugyanaz az áramkör, szimuláció)", g("tau_ideal"), f"[{f(s['tau_ideal']['lo'],3)}; {f(s['tau_ideal']['hi'],3)}]"],
        ["τ_hw / τ_ideális (átlag)", f(s["tau_hw_over_ideal"]["mean"], 3), ""],
        ["utószűrt P_opt, hardver (mért)", g("p_opt_post"), f"[{f(s['p_opt_post']['lo'],3)}; {f(s['p_opt_post']['hi'],3)}]"],
        ["Gibbs P_opt T_hw-n", g("p_gibbs_hw"), f"[{f(s['p_gibbs_hw']['lo'],3)}; {f(s['p_gibbs_hw']['hi'],3)}]"],
        ["utószűrt P_opt, ideális szimuláció", g("p_opt_ideal"), f"[{f(s['p_opt_ideal']['lo'],3)}; {f(s['p_opt_ideal']['hi'],3)}]"],
        ["Gibbs P_opt az ideális T-n", g("p_gibbs_ideal"), f"[{f(s['p_gibbs_ideal']['lo'],3)}; {f(s['p_gibbs_ideal']['hi'],3)}]"],
        ["nyers P_opt lövésenként, hardver (mért)", g("p_opt_raw"), f"[{f(s['p_opt_raw']['lo'],3)}; {f(s['p_opt_raw']['hi'],3)}]"],
        ["egyenletes érvényes tipp P_opt", g("p_uniform"), ""],
        ["R² (OLS, csak a nem nulla gyakoriságok)", g("r2_ols_post", 2), ""],
        ["KL(hardver ‖ Gibbs T_hw-n), nat", g("kl_hw_gibbs", 2), ""],
    ])
    L.append(f"- **T_eff(zaj):** a zaj a hőmérsékletet σ_C-egységben 0,355-ről 0,438-ra emeli (×{f(s['tau_hw_over_ideal']['mean'],2)}) r = 3-nál, p = 4-en. A tisztán termikus kép (T-nek csak a kiolvasott energiáját tartva meg) szerint a zaj kb. 24%-kal melegebb eloszlást ad.\n- **Gibbs-alapvonal:** a T_hw-s Gibbs-mintavevő P_opt-ja {f(s['p_gibbs_hw']['mean'],3)} egy érvényes mintára, a hardver utószűrt értéke {f(s['p_opt_post']['mean'],3)} (különbség {f(s['gibbs_hw_minus_post_opt']['mean'],3)} [{f(s['gibbs_hw_minus_post_opt']['ci'][0],3)}; {f(s['gibbs_hw_minus_post_opt']['ci'][1],3)}], 0-t tartalmaz): **az utószűrt hardveres kimenet P_opt-ja statisztikailag nem különböztethető meg egy ugyanolyan energiájú Boltzmann-mintavevőétől.** Lövésenként (a Gibbs-mintavevő mindig érvényes mintát ad) a Gibbs-mintavevő {f(s['p_gibbs_hw']['mean'],3)}, a hardveré nyersen {f(s['p_opt_raw']['mean'],3)} (a 37,8%-os érvényes arány miatt). A példányok {f(100*s['frac_hw_inside_gibbs_ci'],0)}%-án esik a hardveres érték a bootstrap-sávba (a sáv csak a minta zaját fedi).\n- Mivel a Boltzmann-alak p = 4, r = 3-on már az ideális szimulációt is ~1,2-szeresen túlbecsüli (saját-T diagnosztika), a „hardver ≈ Gibbs” egyezés részben ennek a hibának és a 15 példány szórásának a keveréke; ebből nem következik, hogy a hardver kimenete termikus mintavétel lenne.\n")

L.append("## 8. Ítélet: entrópikus-e a romlás?\n")
L.append("""**Röviden: részben igen, de a rögzített T_eff-es entrópikus szabály, ahogy előre leírtam, megbukott.**

- **Ami igaz:** a P_opt méretfüggésének fő forrása az állapotsűrűség. Ha a QAOA által elért átlagos költségből (⟨C⟩) számolt Boltzmann-eloszlást vesszük a pontos g(C)-vel, a P_opt p = 4–12-n tényezőn belül (r = 2–4-en ±15%, r ≥ 6-on +25 … +50%, r = 1-en ×0,32) és a meredekség r ≥ 2-nél ≤ 0,09 bit/pár eltéréssel egyezik a tényleges −1,05 (r = 4) és −0,61 (r = 12, p = 8–12) bit/párral. A farok (P-súlyozott és alsó-ablak illesztés) közelítőleg termikus (R² 0,6–0,8).
- **Ami nem igaz:** T_eff mérettől független. σ_C-egységben r ≥ 4-nél a QAOA a mérettel hűl (r = 12: d ln τ/dp = −0,069/pár, τ(p=12)/τ(p=4) = 0,55), r = 1-nél melegszik. Az előre rögzített jóslat (τ(r) a p = 4–8-ról) p = 10–12-n S1-en és S2-n is elbukott: r ≥ 6-on 2,5–3-szorosan alulbecsli P_opt-ot, és a meredekséget 0,24–0,38 bit/párral túlbecsli (r ≥ 4; azaz a fix-T-s kép szerint a romlás gyorsabb lenne, mint a valódi). Ahol T_eff (`scale`-egységben) tényleg állandó (r = 3–4), a jóslat 20%-on belül jó p = 10-ig, p = 12-n 0,8–0,9 (r = 3, 4).
- **A hőmérséklet nem a teljes történet:** (i) az optimum mély körökben a Boltzmann-görbe alatt (kb. 0,4–0,6 bit), r = 1-en fölötte van; (ii) a maradék a Hamming-távolsággal rendszeresen csökken (−0,3 … −0,75 nat/regiszter), vagyis a QAOA nem csak a költséget, hanem a konfigurációs szerkezetet is érzi; (iii) azonos költségű állapotok P-je 3–6-szoros szórású; (iv) a regiszterhibák korreláltak, a szorzatalak 2–7-szeresen alulbecsli P_opt-ot.
- **Az irány:** a valódi romlás lassabb, mint amit fix T_eff adna, mert a mélyebb körök (r ≥ 4) nagyobb p-n relatíve hidegebb eloszlást adnak. A QAOA és az 1-opt közti romlási különbség (−1,04 és −0,53 vs. −0,20 bit/pár) nagy részét tehát az entrópia és a QAOA által elért energiasűrűség együtt adja; azt viszont, hogy az energiasűrűség a mérettel hogyan változik (r ≥ 4-en javul σ_C-egységben), ez a kép nem magyarázza, ahhoz a dinamikát kellene érteni.
""")

L.append("## 9. Korlátok\n")
L.append("""- Egy példánycsalád (m = 2, szűretlen véletlen D2D-példányok, egész együtthatók), egy rámpa (p = 4-en választott, rögzített), hét mélység; a jóslat próbamérete csak p = 10–12 (30 példány), p = 9 kimaradt; a p = 10–12 már szoros szomszédja a tanító p = 8-nak, a „méreten kívüli” próba rövid.
- A T_eff ML-definíciója az energiára támaszkodik, ezért a „saját T” diagnosztika részben körkörös; a regresszió-alapú T_eff, a farokra illesztett és az ML-becslők eltérnek, T_eff értéke becslőfüggő (a fő jóslat csak az ML-t használja).
- A normálás befolyásolja a drift nagyságát (σ_C vs. `scale` vs. nyers); a verdikt irányát nem, a mértékét igen. A normálásokat előre megadtam, de a `scale`-egységben jobb egyezést (r = 3–4) utólag veszem észre és nem a fő szabályban használtam.
- r = 1-nél az ML-hőmérséklet gyengén meghatározott (az eloszlás alig hűlt), és p = 12-n a P_opt ~ 1e-5 nagyságrendű.
- A maradék-elemzés (Hamming, szintek közti szórás, R² változatok) és a KZ-rész utólagos, nem előre rögzített; a KZ-kitevő nem tiszta KZ-teszt (r nem tiszta lassulási idő, ε nagy). A KZ-részben a többszörös optimumú példányok (p-től függően 20–53%: p = 11-n 16/30) kimaradnak, ez torzíthat.
- A tényleges P_opt statisztikai bizonytalanságát nem mintavétel adja (pontos szimuláció), hanem a példányok közti szórás; az aggregátumok CI-i csak ezt fedik, rögzített magokra.
- A hardveres rész: 15 példány, egy gép, egy nap, utószűrt (érvényes) 750 körüli minta példányonként; a T_hw becslése torzított lehet (a zaj nem termikus, a Boltzmann-alak p = 4, r = 3-on is 1,2-szeres hibával jár). A LR-QAOA összevetés számai a feladatleírásból valók.
- A skálázási szabály az ideális szimulációra vonatkozik; hardveren a zaj a döntő, így a hardveres romlás magyarázatához ez csak kontextus.

## Fájlok

`termikus_core.py` (szimuláció + illesztések), `verify.py` (1e-9-es ellenőrzés, `verify_result.json`), `analysis.py` (aggregáció, jóslat, KZ, egységek, ábrák), `hw_thermal.py` (hardveres rész, `hw_thermal.json`), `make_md.py` (ez a jelentés), `raw/` (példányonkénti nyers kimenet), `termikus.json` (összesített eredmények), `fig_teff.png`, `fig_kz_pred.png`.
""")
open(os.path.join(HERE, "termikus.md"), "w", encoding="utf-8").write(head + "\n".join(L))
print("ok", len(head), len("\n".join(L)))
