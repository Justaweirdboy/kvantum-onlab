# eval_q2.py önteszt (terv_q2_v2.md szabályai)

Mintavétel: multinomiális a szimulált (mért-bit) eloszlásokból, a manifest pubjainak lövésszámával és köreivel, rögzített seedekkel. SD-forrás: empirikus egységszintű SE (12 egység), t(11) = 2,201.

| eset | H1a | H1b | H1c | s | H2 | H3 | H4 | elvárt |
|---|---|---|---|---|---|---|---|---|
| A) a modell jóslata (Runtime-twirl ≈ összevont) | impulzushatás kimutatva | időhatás kimutatva | főleg impulzus | értelmezett | összevont-szerű | nincs kimutatható szivárgás | áll | TELJESÜL |
| B) explicit := explicit_delay (Δ_imp = 0): főleg idő | impulzushatás nem kimutatható | időhatás kimutatva | főleg idő | értelmezett | köztes / eldöntetlen | nincs kimutatható szivárgás | áll | TELJESÜL |
| C) explicit és explicit_delay felcserélve: H1a ellentétes | ellentétes | időhatás kimutatva | főleg idő | értelmezett | összevont-szerű | nincs kimutatható szivárgás | áll | TELJESÜL |
| D) merged elrontva: H1b ellentétes | impulzushatás kimutatva | ellentétes | főleg impulzus | értelmezett | összevont-szerű | nincs kimutatható szivárgás | áll | TELJESÜL |
| E) explicit_delay := (explicit+merged)/2: D ≈ 0, vegyes | impulzushatás kimutatva | időhatás kimutatva | vegyes / nem eldönthető | értelmezett | összevont-szerű | nincs kimutatható szivárgás | áll | TELJESÜL |
| F) explicit := merged (összbüntetés 0): s nem értelmezett | ellentétes | időhatás kimutatva | főleg idő | nem értelmezett | köztes / eldöntetlen | nincs kimutatható szivárgás | áll | TELJESÜL |
| G) Runtime-twirl ≈ explicit-szerű | impulzushatás kimutatva | időhatás kimutatva | főleg impulzus | értelmezett | explicit-szerű | nincs kimutatható szivárgás | áll | TELJESÜL |
| H) Runtime-twirl a kettő között (λ ≈ 0,5): köztes | impulzushatás kimutatva | időhatás kimutatva | főleg impulzus | értelmezett | köztes / eldöntetlen | nincs kimutatható szivárgás | áll | TELJESÜL |
| I) none_C sodródik: H4 elbukik, H2 eldöntetlen | impulzushatás kimutatva | időhatás kimutatva | főleg impulzus | értelmezett | eldöntetlen (a H4 elbukott) | nincs kimutatható szivárgás | elbukik | TELJESÜL |
| J) leak_mask elrontva: H3 nem értelmezhető | impulzushatás kimutatva | időhatás kimutatva | főleg impulzus | értelmezett | összevont-szerű | nem értelmezhető (a maszk nélküli konzisztencia sérül) | áll | TELJESÜL |
| K) 2%-os szivárgás: H3 kimutatva | impulzushatás kimutatva | időhatás kimutatva | főleg impulzus | értelmezett | összevont-szerű | szivárgás kimutatva (E > 2 SE) | áll | TELJESÜL |

A) részletek: {"H1a": {"name": "Δ_imp = explicit − explicit_delay (érv.)", "mean_pt": -11.140950520833332, "se_pt": 0.6650236309947312, "ci95_pt": [-12.604667532652735, -9.67723350901393], "verdict": "impulzushatás kimutatva"}, "H1b": {"name": "Δ_idő = explicit_delay − merged (érv.)", "mean_pt": -5.297851562500002, "se_pt": 0.7704804904528928, "ci95_pt": [-6.993679121986819, -3.602024003013185], "verdict": "időhatás kimutatva"}, "H1c": {"name": "D = explicit + merged − 2·explicit_delay", "mean_pt": -5.8430989583333295, "se_pt": 1.2316233453598415, "ci95_pt": [-8.55390194147034, -3.1322959751963184], "verdict": "főleg impulzus"}, "H1_desc": {"total_explicit_minus_merged_pt": -16.438802083333336, "total_ci95_pt": [-18.0783582400491, -14.799245926617576], "s": 0.6777227722772277, "s_status": "értelmezett"}, "H2": {"name": "Runtime-twirl besorolás (M = Δ_rt − (Δ_m+Δ_e)/2)", "delta_rt_pt": -0.5859375000000028, "delta_m_pt": -1.974826388888887, "delta_e_pt": -18.41362847222222, "M_pt": 9.608289930555552, "M_se_pt": 1.217234743663251, "SD_d_pt": 0.5, "ci95_pt": [6.711937487217661, 12.504642373893443], "verdict": "összevont-szerű", "lambda_desc": -0.0844884488448842, "lambda_ci95": [-0.22208191747842312, 0.06717226121640026], "note": "λ≈0,72 (Q1 Runtime-szerű 50%) mellett a 0,5-ös vágás az egészen explicit és a félig esetet nem választja szét"}}

## Szivárgásbecslő torzítása (Q1-ben −1,30 ± 0,33 pont volt)
* ideális (pontos valószínűség, mintavétel nélkül), szivárgás nélkül: E = +0.000 pont → **torzítás +0.000 pont**
* mintavételezve szivárgás nélkül (A eset): E = -0.03 ± 0.35 pont (2 SE = 0.71); nincs kimutatható szivárgás
* ideális, 2%-os r2=1 szivárgással: E = +2.017 pont (várt ≈ +2,02); mintavételezve (K eset): +2.10 ± 0.35 pont; szivárgás kimutatva (E > 2 SE)
* **Megjegyzés:** ez az önteszt a modellben tautológia: a szimuláció a maszkos és maszk nélküli pubot azonos kiolvasással állítja elő, így a torzítatlanság konstrukció szerint adott. A valódi gépen a záró x hibája és a kiolvasás állapotfüggése torzíthat; a maszk nélküli konzisztencia-ellenőrzés és a H3 'nem értelmezhető' szabály ezt hivatott jelezni.

* **TELJESÜL**: minden döntési ág kipróbálva (11 eset), a becslő ideális counton torzítatlan (< 0,2 pont).
