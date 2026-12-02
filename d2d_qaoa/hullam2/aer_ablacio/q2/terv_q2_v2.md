# Q2 QPU-csomag: előregisztrált terv, 2. változat (a döntési szabályok javítása)

**Ez a fájl felváltja a `terv_q2.md` (v1) döntési szabályait.** A v1 SHA-256-ja `1493bf99b42e257611e77907785bcc97c2ce996bd90a88692accd7e350c4a139`; a v1 változatlan marad. A szabályokat az M1-jóslat és a Q1 hardveres adatai után, de **minden Q2-hardveradat előtt** írtuk át (egy független review két blokkoló hibája miatt a v1 döntési szabályaiban: a küszöb az M1-jóslat felezőpontja volt, ami modellfüggő és SX-érzékeny; a H2 szabály kar-különbségeket hasonlított, SD-forrásuk nem volt egységes). Az áramkörök (63 qpy) változatlanok; a manifestben csak az A job pubjainak lövésszáma változik (5. pont). A Q1 fájljai változatlanok.

## 1. Egyetlen, megnevezett SD-forrás
**Empirikus, egységszintű SE, t-eloszlással.** Egység = (példány i, kör/keret k), i ∈ {1013,1016,1019}, k ∈ {0,1,2,3} → **12 egység**. Egy kar egység-értéke az adott (i, k) pub/áramkör érvényes aránya: a keretes karokon (merged, explicit, explicit_delay, leak) a k. keret áramköre, a nem keretes karokon (none, none_aa, runtime_twirl, none_C) a k. kör pubja. Egy kontraszt egység-értéke az arm-értékek lineáris kombinációja ugyanazon (i, k) egységben; a becslés az egységek átlaga, SE = s/√12 (s: az egységértékek tapasztalati szórása), a 95%-os CI: átlag ± t₀,₉₇₅(df = 11)·SE, **t₀,₉₇₅(11) = 2,201**. Ez magában foglalja a lövészajt, a keretszórást és a példányok közti szórást; **a kiértékelő mást nem használ** (a Q1-ben a keret-SD forrása eltért a tervtől). Az explicit és az explicit_delay közös Pauli-húzáson osztozik, ezért a különbségük párosított; a merged és a többi kar független keretekből jön (a k index csak az egység-címke).

## 2. Q2-H1: impulzus vagy időtartam, modellfüggetlenül (érvényes arány, 3 példány)
* Δ_imp = explicit − explicit_delay; Δ_idő = explicit_delay − merged; mindkettő 95%-os CI-vel.
* **H1a:** a Δ_imp CI-je 0 alatt → „impulzushatás kimutatva”; 0 fölött → „ellentétes”; különben „nem kimutatható”.
* **H1b:** ugyanígy a Δ_idő-re.
* **H1c:** D = explicit + merged − 2·explicit_delay (= Δ_imp − Δ_idő). Ha a CI(D) kizárja a 0-t: D < 0 → „főleg impulzus”, D > 0 → „főleg idő”; különben „vegyes / nem eldönthető”.
* Leíró: s = Δ_imp/(Δ_imp + Δ_idő); ha az összbüntetés (explicit − merged) CI-je tartalmazza a 0-t, s „nem értelmezett”. Az M1-alapú −5,52-es küszöb **kikerül a döntésből**; az M1-jóslat csak leíró.

## 3. Q2-H2: Runtime-twirl besorolás
* ref = [érv.(A none) + érv.(C none)]/2 (a B a kettő között fut); Δ_rt = érv.(B runtime_twirl) − ref; Δ_m = érv.(A merged) − érv.(A none); Δ_e = érv.(A explicit) − érv.(A none); **M = Δ_rt − (Δ_m + Δ_e)/2**.
* Sodródás-tag: SD_d = max(0,5 pont, |C none − A none|/2); CI(M) = M ± t·√(SE(M)² + SD_d²).
* Döntés: CI(M) 0 fölött → „összevont-szerű”; 0 alatt → „explicit-szerű”; különben „köztes / eldöntetlen”; **ha a Q2-H4 elbukik → „eldöntetlen”**.
* Leíró: λ = (Δ_rt − Δ_m)/(Δ_e − Δ_m) CI-vel. **A Q1 „Runtime-szerű 50%” kar λ ≈ 0,72-nél volt, ezért a 0,5-ös vágás az „egészen explicit” és a „félig” esetet nem választja szét.**
* Korlát: a B jobban a Runtime a pubonkénti lövésszámhoz auto randomizációszámot választ; az A jobbeli kliensoldali twirl 4 rögzített keret/példány. A 3. futás (`d2d_hw2_template.py:733-736`) is így futott: `enable_gates=True`, `enable_measure=False`, `num_randomizations="auto"`, shots_per_randomization alapértelmezés. A randomizációk száma pubonként eltér, ez a B-job twirl-szórását az A-jobétól eltérővé teszi.

## 4. Q2-H3 és Q2-H4
* **H3:** a Q2 v1 becslője változatlan (kiegyensúlyozott, azonos áramkörön, 2 SE). **Új:** ha a maszk nélküli konzisztencia-ellenőrzés |értéke| > 2 SE, a H3 **„nem értelmezhető”**. Az önteszt D része a modellben tautológia (a szimuláció azonos kiolvasású párt ad, így a torzítatlanság konstrukció szerint adott); a valódi gépen a záró x hibája a becslőt elronthatja.
* **H4:** változatlan: |C none − A none| < 2 pont és |none_aa − none| < 2 pont (átlagokon).

## 5. Erőtábla (Q1-hez horgonyzott forgatókönyvek) és a lövésszám-döntés
Anchor: Q1 hardver: összbüntetés explicit − merged = −7,2 pont (Δ_m = −2,9, Δ_e = −10,1). H1-forgatókönyvek: impulzusrész −2,4 / −3,6 / −5,4 / −7,2, a többi időtartam. H2: λ = 0 / 0,5 / 0,72 / 1. A szórásban benne van a keretszórás (Q1: merged 0.48, explicit 1.47 pont/keret; explicit–explicit_delay korreláció 0.8), a lövészaj (c = 0.485/√n) és egy 1.0 pontos példányhatás; job-sodródás SD 0.5 pont. Monte Carlo (6000 kísérlet/forgatókönyv), a jelzett szabályokkal. **Régi lövésszám → új lövésszám.**

**H1a (Δ_imp kimutatva) és H1b (Δ_idő kimutatva), P(kimutatva):**

| forgatókönyv | h1a | h1b |
|---|---|---|
| impulzusrész 2.4 / 7,2 | 56% → **86%** | 95% → **100%** |
| impulzusrész 3.6 / 7,2 | 88% → **99%** | 78% → **98%** |
| impulzusrész 5.4 / 7,2 | 100% → **100%** | 27% → **53%** |
| impulzusrész 7.2 / 7,2 | 100% → **100%** | 2% → **2%** |

**H1c (D előjele), P(helyes besorolás); a 3,6/7,2-es forgatókönyv D = 0, ott a „vegyes” a helyes:**

| forgatókönyv | h1c_idő | h1c_mix | h1c_imp |
|---|---|---|---|
| impulzusrész 2.4 / 7,2 | 20% → **41%** | 80% → **59%** | 0% → **0%** |
| impulzusrész 3.6 / 7,2 | 2% → **2%** | 95% → **95%** | 3% → **3%** |
| impulzusrész 5.4 / 7,2 | 0% → **0%** | 58% → **26%** | 42% → **74%** |
| impulzusrész 7.2 / 7,2 | 0% → **0%** | 7% → **0%** | 93% → **100%** |

**H2, P(összevont-szerű / köztes / explicit-szerű):**

| forgatókönyv | h2_m | h2_mid | h2_e |
|---|---|---|---|
| λ = 0.0 | 73% → **78%** | 27% → **22%** | 0% → **0%** |
| λ = 0.5 | 2% → **2%** | 95% → **95%** | 2% → **2%** |
| λ = 0.72 | 0% → **0%** | 79% → **77%** | 21% → **23%** |
| λ = 1.0 | 0% → **0%** | 27% → **22%** | 73% → **78%** |

**Lövésszám-döntés.** A D SD-je (12 egység): régi 1.91 pont (lövészaj 1.82, keret 0.59), új 1.27 pont (lövészaj 1.13, keret 0.59): **33% javulás** (≥ 20% a feltétel). A lövészaj dominál (a keretszórás a Q1-ből fix, a keretek száma most nem növelhető), ezért az A job lövésszáma nő a meglévő qpy-ken: merged 1024 → **3072**, explicit 1536 → **3072**, explicit_delay 1536 → **4096** lövés/példány (a többi változatlan). Az A job lövésszáma 37888 → **56320**, a B és C 4608-4608, összesen 47104 → **65536**. A runner-szabály szerinti becsült elszámolt idő (A+B+C): 25.0 s → **30.2 s** (A 19.7, B 5.2, C 5.2); feltétel ≤ 35 s: TELJESÜL. A QPU-idő 0,27–0,32 ms/lövéssel és 2 s/jobbal ≈ 24–27 s; a v1-ben szereplő 19–21 s helyett a **25 s-os (runner-szabály) becslés a mérvadó keret**, és az új lövésszámmal 30 s. A keretek száma (4/példány) korlát: a termék a **CI-s becslés**, a „vegyes / köztes” kimenet valószínű, ha a valódi hatás közel van a döntési határhoz.

## 6. Kiegészítések a v1-hez
* **Időzítés:** az explicit_delay és az explicit renderelt áramkörei CZ-kezdési ideje legfeljebb **17 dt = 68 ns**-mal tér el (a v1 ≤ 16 dt célját 1 dt-vel nem teljesítettem); a teljes időtartam eltérése ≤ 4 dt (16 ns). Műveletlista-szinten az egyezés pontos.
* **Példányok jóslata:** az 1016-os és 1019-es példány M1-jóslata az **1013-as állapot átcímkézve** („1013-másolat”): a valid/w0/w2 jóslatuk ezt a címkét kapja, a p_opt jóslatuk **kimarad a sávlefedésből**.
* **Futtató:** a `--dry-run` hívja a `verify_all`-t; a B job twirl-opciói explicit módon beállítva (`enable_gates=True`, `enable_measure=False`, `num_randomizations="auto"`, `shots_per_randomization="auto"`), a ténylegesen beállított `options` naplózva és a `submission.json`-ban; részleges beküldés utáni folytatás `--submit --jobs B,C`, betűnkénti duplikáció-védelemmel (helyi `submission.json` + szerveroldali `d2d_q2<betű>` tag, `service.jobs(job_tags=…)`); a `--fetch` jobonként azonnal ír, ellenőrzi a tageket és a backend nevét, a kalibrációt a job idejére menti, és kezeli a többszörös beküldési jegyzőkönyvet.

## 7. Szabályok
A v1 fennmaradó pontjai (karok, seedek, kockázatok) érvényesek. A hash rögzítése után a szkriptek nem módosulnak; változtatás új fájlnévvel és új hash-sel.
