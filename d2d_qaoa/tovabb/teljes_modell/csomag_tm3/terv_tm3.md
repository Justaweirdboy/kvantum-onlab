# tm3: modell vagy méret? KM és büntetőtagos QAOA 12 bináris qubiten, a teljes T(4,4) és a csak párokból álló L(6) modellen, négy jobban (előre rögzített terv)

**Mikor készült:** 2026-12-01 kb. 03:30, a friss példányok generálása, minden friss jóslat és minden csomagáramkör előtt. Hash: `terv_tm3.sha256`. A végrehajtás paraméterei a `tm3_config.json`-ban vannak; ennek hashe alább szerepel, és a csomag minden lépése ellenőrzi.

tm3_config.json SHA-256: f0897865814741950f2fd9c39d755c7d889d80b0291e482f259457e91310882d

## 0. Amit e terv előtt láttam

- **14. futás (tm1, `HARDVER_EREDMENY_tm1.md`):** T(4,4), 12 qubit, kb. 850 CZ; Δ = −0,43 pont [−0,61; −0,25] (a büntetőtagos jobb); KM hardver/M1 0,68, büntetőtagos 0,93. Példányonként: gépi Δ_i-szórás 0,841 pont, az M1-jóslat Δ_i-szórása 0,491 pont, a lövészaj (624 lövés) 0,549 pont; korreláció 0,32.
- **15. futás (tm2b, `HARDVER_EREDMENY_tm2b.md`):** 8 qubit; I = +0,89 pont [−0,16; +1,94], nincs kimutatható különbség; L(4)-en Δ = +1,29 pont, T(2,3)-on +0,39 pont.
- **T(4,4) M1-hangolás** (`noisy2_T4_4.json`, terv2 2.): c r = 4, d 0,25γmax r = 4. A 30 tesztpéldányon (M1, q1): c r4 1,102%, d r4 1,112%; c r2 (`noisy2\part_T4_4_terv3_c.json`) 0,980%, c r3 1,098%.
- **L(6) M1-hangolás (ebben a sessionben, a terv2 2. pontja szerint, változatlan szabállyal; `noisy2_L6.json`):**
  - kiválasztó átlagok (10 példány, nyers P(opt)): c r = 1…6: 1,164 / 1,386 / 1,749 / 1,795 / **1,865** / 1,712%;
  - d (λ × r): 0,5γmax 0,697 / 1,421 / 2,574 / 2,886 / 3,120% (r = 1, 2, 4, 6, 8); **0,75γmax** 0,737 / 1,651 / 3,112 / **3,430** / 3,235%; γmax+1 0,702 / 1,602 / 2,832 / 3,096 / 2,788%; 1,5γmax 0,561 / 1,151 / 1,999 / 2,066 / 2,083%;
  - kiterjesztések a szabály szerint: c r = 5, majd r = 6 (a nyertes r = 4, majd r = 5 volt a rács szélén); d r = 8 minden λ-ra (a nyertes r = 6 volt a szélen). λ belső, ezért λ-kiterjesztés nem kellett;
  - **választás: c r = 5 (824 CZ, 31,1 µs), d 0,75γmax r = 6 (612 CZ, 16,0 µs).** Ideális P(opt) a kiválasztó példányokon 12,3% és 10,3%; M1 1,865% és 3,430%.
  - tesztsorok (30 példány, M1, q1): c r5 **1,237%** (ideális 8,23%, érvényes 56,7%), d 0,75γmax r6 **2,339%** (ideális 6,72%, érvényes 58,6%); M1-Δ_L = −1,10 pont.
- **A terv2 3. pontjának sávja L(6)-ra** (a tesztátlagokból): Δ_hw ∈ [−1,16; −0,77] pont, a 0-t nem tartalmazza. A szimuláció tehát L(6)-on már önmagában a büntetőtagost teszi előre; a gépi kérdés itt a kölcsönhatás és a 12 qubites Δ_L előjele, mert az M1 a 14. futásban a KM gépi veszteségét alábecsülte (z = −2,9).
- **Tervezési erőtábla** (`terv_ero_tm3.py` → `terv_ero_tm3.json`, a 30–30 tesztpéldány M1-soraiból, nem a friss példányokból): lásd 6. pont.
- **Nem láttam:** egyetlen friss (tm3) példányt, csomagáramkört vagy friss jóslatot sem. A szülő session run-14-horgonyzott sekély-KM elemzése (`terv3_B86.json`) a terv írásakor még nem készült el; nem használom.

## 1. Kérdés

12 bináris qubiten, ugyanazon a napon, ugyanazon a 12 qubites gyűrűn: más-e a gépen a kényszermegőrző (KM) és a hangolt büntetőtagos QAOA különbsége a cikk teljes modelljén (T(4,4): 4 hagyományos felhasználó + 4 D2D-pár), mint a csak párokból álló modellen (L(6): 6 pár)? Ha nem más, és a KM a csak párokból állón is veszít, a 14. futás fordulása nem a felhasználóknak (modellnek), hanem a méretnek, illetve a mélységnek tulajdonítható.

## 2. Mérendő mennyiségek és döntési szabály (elsődleges)

- **Δ_i = P_KM,i − P_pen,i,** nyers P(opt), korrekció nélkül, példányonként. A KM-kar a „km” szerepű kar (T(4,4)-en c r4, L(6)-on c r5); a sekély kar (km_shallow) az elsődleges próbában nem szerepel.
- **Jobok mint blokkok:** J = 4 job (A, B, C, D); jobonként n = 34 T(4,4)- és 34 L(6)-példány.
- I_j = Δ̄_L,j − Δ̄_T,j; **I = (1/J)·Σ_j I_j.**
- SE² = (1/J²)·Σ_j (s²_L,j/n_L,j + s²_T,j/n_T,j); szabadságfok: Welch–Satterthwaite a 2J varianciakomponensre (komponensenként n − 1).
- Kétoldali t-próba, α = 5%.
- **Kimenetek** (semleges megfogalmazás, mert mindkét Δ lehet negatív):
  - I > 0, elutasítva: „a KM–büntetőtagos különbség a csak párokból álló modellen kedvezőbb a KM-nek, mint a teljes modellen”;
  - I < 0, elutasítva: „a KM–büntetőtagos különbség a teljes modellen kedvezőbb a KM-nek, mint a csak párokból álló modellen”;
  - különben: „nincs kimutatható különbség” (nem ekvivalencia).
- **Teljesség:** egy job akkor teljes, ha a `problems` lista üres, a tagek és a backend helyesek, és pontosan a manifest pubjai jöttek vissza, mindegyik a manifest lövésszámával.
  - **Legalább 2 teljes job:** ítélet a fenti szabállyal, csak a teljes jobokon (J helyett a teljes jobok száma); a nem teljes jobokat és okukat a jelentés felsorolja.
  - **Pontosan 1 teljes job:** leíró ág, az I_j a saját Welch-CI-jével, „egy job, leíró, nincs ítélet”.
  - **Nincs teljes job:** „nincs adat”.
- **Beküldési sorrend:** mind a négy jobot egymás után küldöm be, mielőtt bármelyik eredményét lekérném vagy megnézném; egy job elmaradása így nem függhet az adatoktól. Ha egy job beküldése technikai okból vagy a keret miatt elmarad, az hiányzó job.
- Ismétlés, utólagos jobpótlás és összevonás korábbi futásokkal nincs.

## 3. Másodlagos (leíró, ítélet nélkül)

- **Kulcs-másodlagos: az M1-hez viszonyított eltérés modellenként.** E_m = a mért Δ̄_m − a befagyasztott M1-jóslat Δ̄_m-je ugyanazokon a (teljes) jobokon, m = T, L; a CI a mért Δ_m job-blokkolt SE-jével. Továbbá E_L − E_T = a mért I − a jósolt I (SE(I)-vel). Ez mutatja, hogy a gép mindkét modellen ugyanúgy tér-e el az M1-től, ami a 14. futás meglepetéséhez (KM hardver/M1 0,68 azonos költségű karokkal) közvetlenül szól:
  - E_T < 0 és E_L < 0 (mindkettő szignifikáns): a KM M1-en felüli gépi többletvesztesége nem a felhasználókhoz kötött;
  - E_T < 0 szignifikáns, E_L nem kimutatható: a többletveszteség a teljes modell áramköréhez kötött;
  - mellé: a KM-karok hardver/M1 aránya (T c4, T c2, L c5) a büntetőtagosokéhoz képest.
- **Δ_T és Δ_L külön** (job-blokkolt átlag, 95% CI, „szignifikánsan < 0 / > 0 / nem kimutatható” címkével).
- **Jobonkénti I_j** és a jobok közti heterogenitás (Cochran-féle Q).
- **Karonként:** nyers P(opt), érvényes arány, utószűrt P(opt), M1-jóslat, hardver/M1 (bootstrap 95%, a példányokon), korreláció a jóslattal.
- **Sekély KM-kar (T(4,4), c r = 2, kb. 393 CZ):**
  - Δ_T2 = P_c2 − P_d4 (job-blokkolt, 95% CI);
  - Δ_len = P_c2 − P_c4 (ugyanazon a példányon), összevetve két, a befagyasztáskor rögzített jóslattal: „hossz” (a KM-arány a CZ-szám log-lineáris függvénye, 0,88 @ 282 → 0,68 @ 840) és „család” (mindkét KM-karra lapos 0,68). Leíró: melyik jóslat esik a mért CI-be.
- Horgony (1013 c8) és SPAM jobonként; a mért I, Δ_T és Δ_L összevetése a jóslattal (z).

## 4. Olvasat (előre rögzítve)

| eredmény | olvasat |
|---|---|
| I > 0 szignifikáns, Δ_L > 0 szignifikáns | **modellhatás:** 12 qubiten a csak párokból álló modellen a KM jobb, a teljesen nem; a 14. futás fordulásában (legalább részben) a felhasználók szerepet játszanak |
| I > 0 szignifikáns, Δ_L nem kimutatható vagy < 0 | a felhasználók rontják a KM helyzetét, de 12 qubiten a csak párokból álló modellen sem mutatható ki KM-előny; vegyes |
| I nem kimutatható, Δ_L < 0 szignifikáns | a KM 12 qubiten felhasználók nélkül is veszít; modellhatás nem mutatható ki. A 14. futás fordulásának okát ez nem dönti el (lásd az E_m-et) |
| I < 0 szignifikáns, Δ_L < 0 szignifikáns | **a KM 12 qubiten a hangolt karokkal felhasználók nélkül is veszít, sőt jobban:** a KM vesztéséhez nem kellenek a felhasználók. Mivel L(6)-on a karok költsége erősen eltér (824 vs 612 CZ, 31 vs 16 µs), ez **nem** mondja ki, hogy a 14. futás (azonos költségű karokkal mért) fordulása nem a modellnek tulajdonítható; arra az E_m szól (3. pont) |
| I < 0 szignifikáns, Δ_L nem kimutatható vagy > 0 | a KM-nek a teljes modell a kedvezőbb; a felhasználók nem rontják a KM helyzetét; a 14. futás fordulása nem a felhasználókból ered (leírva) |
| I nem kimutatható, Δ_L > 0 szignifikáns | a KM 12 qubiten felhasználók nélkül jobb; a modellhatás nem mutatható ki (leírva) |
| I nem kimutatható, Δ_L nem kimutatható | eldöntetlen |
| bármely más kombináció | leírva; ítélet csak I-re |

- Ítélet csak I-re születik; a táblázat az I és a Δ_L együttes olvasata, az E_m (3. pont) mellett.
- **Előre látható:** a terv2-sáv L(6)-ra a 0-t nem tartalmazza, és I ereje az M1 mellett ≈ 1, ezért az „I < 0, Δ_L < 0” sor az M1 szerint szinte biztos. A kísérlet érdemi része ezért az, hogy a gép (a 14. futáshoz hasonlóan) eltér-e az M1-től, és ha igen, mindkét modellen-e (E_T, E_L).
- **Korlát, előre:** a két modell hangolt karjai nem azonos költségűek. T(4,4)-en a KM és a büntetőtagos kb. azonos (840 és 854 CZ); L(6)-on a KM rétegenként kb. 1,6× annyi CZ-t igényel (164 vs 102), és a választott karok 824 és 612 CZ-sek (31 és 16 µs). A „modell” itt a modell teljes áramköri költségszerkezetét is jelenti; ezt a kísérlet nem választja szét.
- Ha Δ_T ezúttal nem < 0, a 14. futás fordulása nem ismétlődött meg; ezt külön közlöm.

## 5. Karok és áramkörök

| modell | szerep | kar | r | λ | rámpa (Δγ; Δβ) | elrendezés (`noisy2\layouts.json`) | CZ (hangolási ISA) |
|---|---|---|---|---|---|---|---|
| T(4,4) | km | c | 4 | – | (2,34; 0,26) | T4_4\|c | 840 |
| T(4,4) | pen | d | 4 | 0,25γmax | (1,70; 0,76) | T4_4\|d | 854 |
| T(4,4) | km_shallow | c | 2 | – | (2,10; 0,235) | T4_4\|c | 393 |
| L(6) | km | c | 5 | – | (2,31; 0,205) | L6\|c | 824 |
| L(6) | pen | d | 6 | 0,75γmax | (1,64; 0,68) | L6\|d | 612 |

- Rámpák csak olvasva: c a `sel_km.json`-ból, d a `sel_penbin.json` `per_lambda`-jából; a logikai áramkör a `tm_noisy2.logical` (a hangolással azonos).
- Közös: 12 qubites gyűrű 51–52–53–54–55–59–75–74–73–72–71–58; `V3.transpile_pinned_all` (10 mag, a legkevesebb CZ); ALAP-ütemezés explicit 16 dt-s várakozásokkal (`pkg8.render8`, a 15. futás kalibrációjának kapuidőivel); twirl, mérés-twirl és DD ki.
- Dekóder: T(4,4) felhasználók clbit 0–3, k. pár (4+2k, 5+2k); L(6) k. pár (2k, 2k+1); „11” tiltott (= `BinBase.feas`, példányonként ellenőrizve). Horgony: 8 bit, L(4)-típus.
- **Regressziós ellenőrzés (megtörtént, a terv előtt):** a tm3 fordítási útja a 14. futás 5000-es példányára a tm1 csomaggal azonos CZ-számot (840, 854) és ideális P(opt)-ot ad.

## 6. Méretezés, J és a sekély kar (a tervezési erőtáblából)

**Bemenet:** a 30–30 tesztpéldány M1-sorai (T(4,4): c r4 1,102%, d r4 1,112%, c r2 0,980%; L(6): c r5 1,237%, d r6 2,339%), a §9 szórásmodellje és forgatókönyvei, a hangolási ISA-k időtartamai. Ezek nem a friss példányok; a kapu a friss példányokon újra számol (9. pont).

| J | sekély kar | n / job | lövés | job (s) | össz. (s) | I (M1) | SE(I) | erő, M1 | erő, alacsony (min) | erő I/2-nél (pesszimista σ) | SE(Δ_T) | SE(Δ_len) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | nincs | 43 | 464 | 29,2 | 58 | −1,09 | 0,19 | 1,00 | 1,00 | 0,83 (0,74) | 0,12 | – |
| 3 | nincs | 43 | 464 | 29,2 | 87 | −1,09 | 0,15 | 1,00 | 1,00 | 0,95 (0,89) | 0,09 | – |
| 4 | nincs | 43 | 464 | 29,2 | 117 | −1,09 | 0,13 | 1,00 | 1,00 | 0,99 (0,96) | 0,08 | – |
| 2 | van | 34 | 480 | 29,5 | 59 | −1,09 | 0,21 | 1,00 | 1,00 | 0,74 (0,64) | 0,13 | 0,105 |
| 3 | van | 34 | 480 | 29,5 | 89 | −1,09 | 0,17 | 1,00 | 1,00 | 0,89 (0,81) | 0,11 | 0,086 |
| **4** | **van** | **34** | **480** | **29,5** | **118** | −1,09 | 0,15 | 1,00 | 1,00 | **0,96 (0,91)** | 0,09 | **0,074** |
| 6 | van | 34 | 480 | 29,5 | 177 | −1,09 | 0,12 | 1,00 | 1,00 | 1,00 (0,98) | 0,07 | 0,061 |

(pontban; a teljes tábla J = 2…8-ra a `terv_ero_tm3.json`-ban.)

- **Az M1 negatív kölcsönhatást vár** (I ≈ −1,1 pont): L(6)-on a büntetőtagos kar sokkal rövidebb (612 CZ, 16 µs) a KM-nél (824 CZ, 31 µs), és az M1 szerint ez dönt. A két alacsony forgatókönyv ezt alig változtatja (−1,05 pont). A kapu ezért az M1-jóslat mellett biztosan teljesülne; az M1 viszont a 12 qubites KM-veszteséget a 14. futásban alábecsülte, a 15. futásban a mért kölcsönhatás a jósoltnak kb. fele volt.
- **J szabálya:** a legkisebb J, amellyel az erő a jósolt |I| felénél is ≥ 90% az elsődleges σ-val, a sekély karral együtt. Ez **J = 4** (96%; pesszimista σ-val 91%). Becsült gépidő 4 × 29,5 = 118 s.
- **A sekély kar bekerül.** Ára az, hogy jobonként 43 helyett 34 példánypár fér a 175 pubba; az I ereje ettől gyakorlatilag nem változik. Haszna: a 14. futás KM-veszteségéről (hossz vagy család) a két nevesített jóslat a tesztpéldányokon Δ_len = +0,070 pont („hossz”) és −0,083 pont („család”); a különbségük (0,15 pont) J = 4-nél kb. 2,1 SE. Ez leíró, gyenge-közepes felbontás; ítéletet nem kötök hozzá.
- A lövésszám végleges értékét a megépített ISA-k időtartamai adják (8. pont); a fenti 480 tervezési becslés.

## 7. Példányok és jobkiosztás

- **Generátor és szűrő:** a projekté (`tm_core.select_instances_full`, `make_instance_full`; megtartva, ha a mohó nem optimális és p_rand ≤ 0,02), m = 2.
- **Seedek:** mindkét modellre 7000-től, az első J·n = 136 megtartott példány modellenként.
- **Átfedés:** a csomag a korábbi hardveres és csomagolt példánylistákat (`csomag_tm1`, `csomag_tm2`, `csomag_tm2b`, `kodolas_8q` összes manifestje és példánylistája) és a kiválasztó/teszthalmazt (`instances.json`) átnézi; azonos méretű (méret, seed) átfedés esetén leáll. L(6) gépen még sosem futott; T(4,4) a 14. futásban 5000–5085-ös seedekkel.
- **Kiosztás** modellenként: seed szerint növekvő sorrend, a k. példány (0-tól) a `jobs[k mod 4]` jobba.

## 8. Job-felépítés és lövésszám

- **Pubok jobonként:** SPAM csupa 0 és csupa 1 (2 × 512 lövés), a horgony (`kodolas_8q\csomag\qpy\c8_r3__i1013.qpy`, bájtazonosan, SHA `d435c01a…`, 512 lövés), majd k = 0…33-ra: a k. T(4,4)-példány három karja, utána a k. L(6)-példány két karja.
- **Kiegyensúlyozott sorrend:** T(4,4) három karja a (km, pen, sekély) hat permutációján körbe (k mod 6, rögzített sorrendben); L(6) két karja páros k-ra (km, pen), páratlanra (pen, km).
- Jobonként 3 + 34·5 = **173 pub** (≤ 175).
- **Lövésszám:** a legnagyobb 16-tal osztható érték (≤ 8192), amellyel minden job becsült elszámolt ideje ≤ 30 s. Képlet: max(1,047·m + 3,95; 1,29·m), m = Σ lövés·(időtartam + 250 µs), a megépített ISA-k időtartamaival. Összesen ≤ 4 × 30 = 120 s (a tm3 kerete 300 s).

## 9. Jóslat, kapu, befagyasztás

- **Sorrend:** terv (hash) → friss példányok → áramkörök → M1-jóslat → kapu → (GO esetén) befagyasztás → önteszt, ellenőrzések, független review → beküldés.
- **Eltérés a tm2b-től:** a kapu a csomag saját M1-jóslatán fut (egyetlen M1-menet a ténylegesen futó példányokon). NO-GO esetén nincs befagyasztás és nincs beküldés; a csomag áramkörei és jóslata leíróként maradnak.
- **Jóslat:** M1 a 15. futás kalibrációjával a megépített ISA-kon: `csomag_tm2b\runs\fetch_A_dc71k5anj2vs73dnkd00\job_meta.json` `calibration_at_job_time`, SPAM ugyanonnan a `counts_tm2b.json`-ból. Leíró; a döntés a mért Δ_i-n alapul.
- **Szórásmodell (csoportonként, (modell, job)):** σ² = Var_i(Δ_i, jósolt, a forgatókönyv tényezőivel) + átlagos binomiális lövésvariancia + σ_extra,m².
  - **σ_extra,T = 0,41 pont,** a 14. futásból: Var_gép(Δ_i) − Var_M1(Δ_i) − lövésvariancia = 0,841² − 0,491² − 0,549². Ez a modell a 14. futás gépi Δ_i-szórását (0,84) adja vissza.
  - **σ_extra,L = 0,41 · max(1; P̄_L/P̄_T),** ahol P̄ a modell km- és pen-karjainak átlagos M1 nyers P(opt)-ja (a gépi többletszórás a szinttel nő; L(6)-ra nincs gépi adat).
  - Érzékenység: 0,62 pont (a jósolt és mért Δ_i különbségének szórásából, pesszimista) és 0.
- **Forgatókönyvek** (a karonkénti M1 P(opt) szorzói): M1 (1; 1); alacsony log-lineáris (KM 0,82 @ 282 → 0,62 @ 840 CZ, log-lineárisan, pen 0,93); családtípusú (KM lapos 0,68, pen 0,93; a 14. futás mért arányai); magas (KM 0,91 → 0,74, pen 0,85; leíró). A sekély kar a KM-szorzót kapja, a saját CZ-számával.
- **Erő:** a fenti blokkolt SE-vel, nemcentrális t-vel, kétoldali α = 5%, |I|-nél.
- **GO:** erő ≥ 70% az M1-forgatókönyvben **és** ≥ 50% a két alacsony forgatókönyv (log-lineáris, családtípusú) mindegyikében, az elsődleges σ-val.
- **Befagyasztás:** `predictions_tm3.json` (+ `.sha256`), benne a kapu, a Δ_len két nevesített jóslata és minden csomagfájl hashe; `hashes_tm3.sha256`. Tagek: `d2d_tm3`, `d2d_tm3_{J}`, a jóslat hashe két tagban.

## 10. Ellenőrzések és beküldés

- `run_ibm_tm3.py --verify`; FakeKingston `--dry-run` minden jobra (pubszám, 16 dt-s rács, időtartam, keret); `eval_tm3.py --selftest`.
- **Független review** (más modell, a terv és a csomag alapján, a saját következtetéseim nélkül); a talált hibák javítása és újrafagyasztás, gépi adat előtt.
- Valódi targetes dry-run jobonként (`--real-backend --account uj`).
- Beküldés jobonként `--account uj`, `--max-exec` ≈ 2 × becslés; a futtató helyi és szerveroldali duplikációvédelme jobonként, és összesített QPU-őr (a beküldött jobok becslése + az új ≤ 300 s).
- Kiértékelés a befagyasztott `eval_tm3.py`-jal, változtatás nélkül.

## 11. A közös kódban és fájlokban a terv előtt tett változtatások

- `tm_noisy2.py`: a `MODELS` listába bekerült az `L6` (más változás nincs). SHA előtte `70b16a71…` (= a tm1 jóslatában rögzített), utána `eb61f1db…`.
- `noisy2\layouts.json`: új `L6|c` és `L6|d` kulcs (a hangolás szabályával számolva); a többi kulcs változatlan. SHA előtte `8aa75dbb…` (= tm1), utána `c0ade9dd…`; az eredeti másolata `csomag_tm3\logs\noisy2_layouts_pre_tm3.json`.
- `noisy2\ramps_extra.json`: új fájl, az L(6) d r = 8 rámpái (négy λ), a `tm_noisy2.ramp_d` szabályával (`2553bc5e…`).
- Új: `noisy2_L6.json` (`404643c6…`), `noisy2\part_L6_tm3_*.json`, `noisy2\isa\L6_*`; `csomag_tm3\l6_test_rows.py` (`4710343e…`; a tesztsorok példányrészekre bontott számolása, ugyanazzal a `tm_noisy2.one` függvénnyel); `csomag_tm3\terv_ero_tm3.py` (`e9f4966f…`) és kimenete, `terv_ero_tm3.json` (`a9abd71a…`).
- A csomag kódja (`pkg_tm3.py`, `eval_tm3.py`, `run_ibm_tm3.py`) a terv előtt elkészült, és a befagyasztáskor kerül a hash-listába. A review nyomán gépi adat előtt még javítható; ilyenkor újrafagyasztok, és az eltérést közlöm.

## 12. Keretek

- Gépidő: legfeljebb 300 s a tm3-ra (jobonként becsült ≤ 30 s), az `uj` fiókon.
- CPU: csak egyszálas folyamatok (OMP/OPENBLAS/MKL = 1), a megadott folyamatszám-korláttal.
- Hitelesítő adatot a session nem olvas és nem ír; csak a mentett `uj` fióknevet használja.
