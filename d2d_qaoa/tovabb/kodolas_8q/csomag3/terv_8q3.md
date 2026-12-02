# 8q3: a KM és a büntetőtagos keverő összevetése ugyanabban a 8 qubites bináris kódban, előre rögzített terv

Készült a b8 kiválasztása, a jóslat és minden 8q3-hardveradat előtt; a hash-e a `terv_8q3.sha256`-ban. A kiválasztás után egy külön hash-elt kiegészítés (`terv_8q3_kieg.md`) rögzíti a nyertest, a lövésszámot és a költséget, még a jóslat előtt.

## Kérdés

A projekt fő állítása (a kényszermegőrző keverő nyersen jobb a büntetőtagosnál) csak a one-hot kódra igaz, vagy a 8 qubites bináris kódban is? A 8q2 (11. futás) szerint a c8_r3 a gépen 6,06%-ot ad 86 példányon; a szimuláció (M1) szerint 8 qubiten a bináris büntetőtagos majdnem utoléri a KM-et (r = 6: 7,16–7,35% a c8_r3 7,71%-ához). A hardveren eddig csak a d8_r4 futott büntetőtagosként, de az kódban, keverőben és mélységben is eltért.

## A kódválasztás (elvi döntés, nem M1-szám alapján)

- A büntetőtagos kar **ugyanazt a kódot** használja, mint a c8: bináris, 2 qubit / pár, ch0 = (a = 1), ch1 = (b = 1), 00 = elutasítás, 11 tiltott; a költség ugyanaz a 12 ZZ + Z, plusz a büntetés λ·x_a·x_b (4 ZZ). Kezdés |+⟩⁸, keverő X (exp(+iβΣX)).
- A két kar között így csak a keverő (és a hozzá tartozó kezdőállapot és büntetőtag), valamint a mélység tér el. A domain-wall (d8) kimarad, mert más kód.

## A b8 kiválasztási szabálya (a kiválasztás előtt rögzítve)

- **Jelöltek:** r ∈ {3, 4, 5, 6} × λ ∈ {0.5gmax, 0.75gmax, 1gmax, gmax+1, 1.25gmax, 1.5gmax, 2gmax, 2.5gmax, 3gmax, 4gmax} (a meglévő λ-rács). A rámpa minden (r, λ)-ra a meglévő, energiaszabállyal a 10 kiválasztó példányon választott (Δγ, Δβ) (`ramps8_selection.json`, SHA-256 `76b3016c58bb9a39…`).
- **Mérték:** a zajos M1 nyers P(opt)-jának átlaga a **10 kiválasztó példányon** (1002, 1003, 1004, 1006, 1007, 1008, 1009, 1010, 1011, 1012); a tesztpéldányok és az új példányok nem szerepelnek. A legnagyobb átlag nyer; egyezésnél (1e-6-on belül) a kevesebb CZ, majd a kisebb r.
- **Modell:** M1 (`hullam2/aer_ablacio/core.py`, `fit_M1.json`) a **11. kingstoni futás** (`dc68dbqnj2vs73dmemlg`) `calibration_at_job_time` kalibrációjával és a futás SPAM-pubjaiból (2 × 512 lövés) becsült kiolvasási hibákkal.
- **Áramkörök:** ugyanúgy, mint a csomagban lesz: a rögzített 12 qubites gyűrű, preset level 3, 10 fordítómagból a legkevesebb CZ, explicit 16 dt-s ALAP-várakozások (`pkg8.render8`).
- **A b8 elrendezése:** ugyanaz a 12 fizikai qubit, mint eddig (51–52–53–54–55–59–75–74–73–72–71–58), de a logikai → fizikai hozzárendelés karonként a projekt szabályával (`V3.choose_layout`, kiválasztó példány, r = 2) van választva (`hwcost8.json`): c8 → [54, 55, 59, 75, 52, 53, 74, 73], b8 → [54, 55, 53, 59, 52, 75, 51, 74]. Indok: a c8 elrendezése a b8-nak többe kerül (az 1002-es példányon r = 3/4/5/6: 239/319/397/477 CZ a saját 204/284/364/444 helyett, és 2–4 µs-mal hosszabb), ez a b8-at hátrányba hozná.

## Példányok (szabály)

- Ugyanaz a generátor és szűrő, mint a 8q2-ben: `d2d_v2.make_instance_v2(4, 2, seed)`, a v3 szűrője, plusz egyedi, nem elutasító optimum.
- **Sorrend:** először az `instances_8q2.json` 14 fel nem használt jogosult magja (a 8q2 tartaléka), majd 1278-tól ID-sorrendben, amíg N = 86 össze nem jön. A jósolt P(opt) nem szerepel.
- **Kizárva:** minden eddig hardveren futott példány (116 különböző (4,2)-es: a 30 v3-tesztpéldány és a 8q2 86 példánya), a 10 kiválasztó példány (a b8 kiválasztására szolgál), és a 15 qubites, illetve a régi v2-példányok. A teljes lista a kiegészítésben.

## Karok és futás

- **`c8_r3`** (a csomag2 szabályával fordítva) és **`b8_r*`** (a nyertes) minden példányon, ugyanannyi lövéssel, váltakozó sorrendben (páros sorszám: c8 előbb, páratlan: b8 előbb). SPAM 2 × 512 a job elején. Kis horgony: a `csomag\qpy\c8_r3__i1013.qpy` bájtra azonosan, 1024 lövés (a 10. futásban 10,12%, a 11.-ben 10,25%); a döntésben nem szerepel.
- Twirl, mérés-twirl és DD kikapcsolva; egy job; tag `d2d_8q3`.
- **N és lövésszám:** N = 86 (2N + 3 = 175 pub, a már elfogadott legnagyobb jobméret); a lövés / kar / példány a legnagyobb 16-tal osztható szám, amellyel a becsült elszámolt idő (a hw6/Q2 szabálya, max(1,047·modell + 3,95 s; 1,29·modell)) a megépített áramkörök hosszával legfeljebb 40 s. A konkrét értéket a kiegészítés rögzíti (a nyertes hosszától függ; várhatóan 650–690).

## Döntési szabályok (előre rögzítve)

Példányonként Δᵢ = c8ᵢ − b8ᵢ (nyers P(opt), az optimum kulcsának aránya a kar lövéseiben, korrekció nélkül). A t-próbák a példányonkénti Δᵢ-kből számolnak (s = minta-szórás, N − 1-gyel), így a lövészaj is bennük van.

- **D1a (kétoldali 95%-os t-intervallum, df = N − 1, t₀,₉₇₅;₈₅ = 1,988):** ha az intervallum 0 fölött van: **„a KM jobb”**; ha 0 alatt: **„a büntetőtagos jobb”**; különben **„nincs kimutatható különbség”**.
  > Ha nincs kimutatható különbség (szó szerint): „A c8 − b8 nyers P(opt)-különbség példányátlaga X pont, a kétoldali 95%-os t-intervallum [lo; hi] tartalmazza a 0-t: a KM és a büntetőtagos keverő között ezen a populáción nincs kimutatható különbség. Ez önmagában nem jelenti, hogy egyformák; az ekvivalenciáról a D1b dönt.”
- **D1b (ekvivalencia, TOST, 90%-os t-intervallum, t₀,₉₅;₈₅ = 1,663):** ha az intervallum a (−1,0; +1,0) pontos sávon belül van: **„ekvivalens ±1,0 ponton belül”**; különben **„az ekvivalencia nem mutatható ki”**.
  > Ha nem mutatható ki (szó szerint): „A c8 − b8 nyers P(opt)-különbség 90%-os t-intervalluma [lo; hi] nem fér bele a ±1,0 pontos sávba: ekvivalencia ±1,0 ponton belül nem mutatható ki.”
- **A δ = 1,0 pont indoka:** fele a 8q2-ben mért kódolási hatásnak (c8 − a12 = +1,99 pont), a c8 szintjének kb. hatoda, és jóval kisebb a one-hot kódban a hardveren mért KM–büntetőtagos különbségnél (7. futás: KM 3,98% vs 0,68–1,26%, kb. 2,7–3,3 pont). Egy ±1 ponton belüli ekvivalencia tehát azt jelentené, hogy a one-hot kódban látott nagy KM-előny a bináris kódban nem jelenik meg.
- **A két ítélet együttes olvasása:**

| D1a | D1b | olvasat |
|---|---|---|
| a KM jobb | ekvivalens | a KM jobb, de kevesebb mint 1 ponttal: gyakorlatilag kicsi különbség |
| a KM jobb | nem mutatható ki | a KM jobb, és a különbség 1 pontnál nagyobb is lehet: a fő állítás a bináris kódban is áll |
| nincs kimutatható különbség | ekvivalens | a két keverő ±1 ponton belül egyforma: a KM-előny a bináris kódban nem jelenik meg |
| nincs kimutatható különbség | nem mutatható ki | eldöntetlen |
| a büntetőtagos jobb | ekvivalens | a büntetőtagos jobb, de kevesebb mint 1 ponttal |
| a büntetőtagos jobb | nem mutatható ki | a büntetőtagos jobb, a különbség 1 pontnál nagyobb is lehet |

- Ugyanezen D1 alatt nincs ismétlés és nincs összevonás más futásokkal (a 8q2-vel sem). Egy esetleges új mérés új, előre rögzített terv.
- **A c8_r3-ra nincs alapvonal-döntés:** itt csak páros referencia; a 8q2 rögzített szövege szerint a 8q2 D1-jével nem vonható össze.
- **Teljesség:** mind a 86 példány mindkét karja kell, a manifest szerinti pontos lövésszámmal; példányt nem hagyunk el és nem pótolunk. Sikertelen vagy részleges job = nincs adat, a D1 nem értékelhető.
- **Leíró (nem döntés):** a két kar példányátlaga, az érvényes arány, az utószűrt P(opt), az alapvonal (6,25%) fölötti példányok száma karonként, a hardver/M1 arány karonként, a Δᵢ > 0 példányok száma, a horgony.
- **Kiértékelő:** `eval8q3.py`; leáll, ha a hash-ek nem egyeznek, a `problems` kulcs hiányzik vagy nem üres, egy pub kétszer szerepel, ismeretlen (a manifestben nem szereplő) pub van, hiányzik egy pub, egy pub lövésszáma eltér, vagy a példányszám nem 86. A szó szerinti értelmezéseket kitöltve írja ki.

## Erő (N = 86; Monte Carlo, 400 000 húzás)

σ = a párosított különbség példányok közti szórása, a lövészajjal együtt (kb. 700 lövés / kar): 1,48 pont (a 8q2 c8 − a12 különbségéé) és egy óvatosabb 2,0 pont. A Δ = 0 sorban a „KM jobb” vagy „büntetőtagos jobb” valószínűsége az első fajú hiba (≈ 5%).

| σ | valódi Δ (pont) | D1a: „KM jobb” | D1a: „nincs különbség” | D1b: „ekvivalens ±1” | együtt: KM jobb és ekvivalens | eldöntetlen |
|---|---|---|---|---|---|---|
| 1,48 | 0,0 | 3% | 95% | 100% | 3% | 0,0% |
| 1,48 | 0,5 | 87% | 13% | 93% | 80% | 0,0% |
| 1,48 | 1,0 | 100% | 0% | 5% | 5% | 0,0% |
| 1,48 | 2,0 | 100% | 0% | 0% | 0% | 0,0% |
| 2,00 | 0,0 | 3% | 95% | 100% | 2% | 0,0% |
| 2,00 | 0,5 | 63% | 37% | 74% | 37% | 0,0% |
| 2,00 | 1,0 | 100% | 0% | 5% | 5% | 0,0% |
| 2,00 | 2,0 | 100% | 0% | 0% | 0% | 0,0% |

A D1b ereje Δ = 0-nál a ±1 pontos sávra közel 1; Δ = 1,0-nál ≈ 5% (a sáv szélén, ahogy kell). A D1a Δ = 0,5 pontot σ = 1,48-nál kb. 85%-kal, σ = 2,0-nál kb. 60%-kal mutat ki.

## Jóslat (a kiválasztás és a kiegészítés UTÁN)

- M1 a 11. futás kalibrációjával minden áramkörre (mindkét kar, minden példány, horgony), a csomag pontos áramkörein.
- **Előre kimondva:** a 11. futáson az M1 a c8-at túlbecsülte (hardver/M1 = 0,82; érvényes arány 67,2 vs 76,5%), az a12-t közel jól adta (0,93). A büntetőtagos 8 qubites karra nincs hardveres összevetés (a d8_r4-et a 10. futásban túlbecsülte: 3,93 vs 5,64–7,19%).

## Korlátok

- Egy nap, egy gép, egy gyűrű; a b8-at a modell választja (a kiválasztó példányokon), így a b8 a modell hibáit örökli.
- A c8 és a b8 mélysége eltérhet; a D1 a két, külön-külön a saját szabályával választott beállítás összevetése, nem azonos mélységeké.
- A 6,25% fölötti érték sem klasszikus előny: ezen a méreten a kimerítő keresés és az 1-opt is megtalálja az optimumot.
