# 8q4: a b8 mélységskálája a hardveren a c8_r3 ellen, előre rögzített terv

Készült az áramkörök végleges építése, a jóslat (M1) és minden 8q4-hardveradat előtt; a hash-e a `terv_8q4.sha256`-ban.

## Kérdés

A 8q3-ban (12. futás) a c8_r3 − b8_r6 különbség +1,72 pont [1,02; 2,42] volt, de a b8 nyertese a kiválasztási rács szélén (r = 6) volt, és az M1 szerint r-rel még nőne. **Van-e olyan b8-mélység, ahol a büntetőtagos kar a gépen utoléri a c8_r3-at?**

## Karok (modellfüggetlen mélységválasztás)

- `c8_r3` (referencia): bináris kód, 3 szintű KM-keverő, a csomag2/3 szabályával fordítva.
- `b8_r6`, `b8_r8`, `b8_r10`: ugyanaz a bináris kód és dekódolás, büntetőtag λ = γmax+1 (a 8q3 nyertes λ-ja), X-keverő, |+⟩-kezdés.
  - **Rámpák** (a meglévő szabály: `V3.select_ramp_full`, energiaszabály a 10 kiválasztó példányon, ideális szimuláció, M1 nélkül): r = 6: (Δγ, Δβ) = (1,14; 0,77) a `ramps8_selection.json`-ból; r = 8 és r = 10: a rács a `ramps8_selection.json`-ban r ≤ 6-ig volt meg, ezért ugyanazzal a szabállyal most számoltam (`ramps_b8_8q4.json`): r = 8: (1,14; 0,71), belső optimum: igen; r = 10: (1,16; 0,64), belső optimum: igen.
- **Költség** (az 1002-es kiválasztó példányon, FakeKingston, level 3, 10 mag, a 12 qubites gyűrű; `costs_8q4.json`):

| kar | CZ | időtartam (µs) | sikerproxy |
|---|---|---|---|
| `c8_r3` | 282 | 13,4 | 0,539 |
| `b8_r6` | 444 | 18,6 | 0,382 |
| `b8_r8` | 604 | 24,2 | 0,283 |
| `b8_r10` | 764 | 30,0 | 0,210 |

  A b8_r10 (764 CZ, 30 µs) a gépen futtatható méret: a projekt 5. futása a 12 qubites KM-et r = 8-ig futtatta, a 12 qubites r = 6 (807 CZ) is futott már. A várható jel viszont kicsi (a sikerproxy 0,21); a kar a mélységprofil mérésére kell, nem a b8 javítására.
- **Elrendezés:** ugyanaz a 12 fizikai qubit (51–52–53–54–55–59–75–74–73–72–71–58); a c8 a saját, a b8 a saját (8q3) logikai elrendezésével (`hwcost8.json`: c8 → [54, 55, 59, 75, 52, 53, 74, 73], b8 → [54, 55, 53, 59, 52, 75, 51, 74]); explicit 16 dt-s ALAP-várakozások.
- Twirl, mérés-twirl és DD kikapcsolva; egy job; tag `d2d_8q4`.
- **Sorrend:** példányonként a négy kar egy Williams-féle kiegyensúlyozott latin négyzet sora szerint (sorok: c8, b6, b10, b8 / b6, b8, c8, b10 / b8, b10, b6, c8 / b10, c8, b8, b6), a példányok sorrendjében ciklikusan; így minden kar minden pozícióban és minden másik kar után közel egyformán gyakran fut, és a sodródás nem egy karon csapódik le.
- **Horgony:** a `csomag\qpy\c8_r3__i1013.qpy` bájtra azonosan, 512 lövés (10./11./12. futás: 10,12 / 10,25 / 11,33%), leíró. SPAM 2 × 512.
- **Lövés:** a legnagyobb 16-tal osztható szám, amellyel a becsült elszámolt idő (max(1,047·modell + 3,95 s; 1,29·modell)) a megépített áramkörökkel ≤ 30 s; az 1002-es példány hosszaival **480 lövés / kar / példány**, 175 pub, becsült elszámolt idő 29,4 s. A végleges számot a manifest rögzíti (a példányok közti hosszeltérés miatt legfeljebb 16-tal kevesebb lehet).

## Példányok

- 1402-től ID-sorrendben, ugyanazzal a szűrővel (v3-szűrő, egyedi, nem elutasító optimum), az első **N = 43** (1402–1493, 92 mag; elutasítva: mohó optimális 38, véletlen P(opt) > 0,02 25, elutasító optimum 3, nem egyedi 0).
- **A 43 példány:** 1402, 1403, 1404, 1405, 1407, 1408, 1411, 1414, 1415, 1416, 1417, 1419, 1424, 1432, 1433, 1436, 1437, 1441, 1442, 1444, 1445, 1449, 1451, 1452, 1454, 1456, 1458, 1459, 1460, 1461, 1462, 1466, 1468, 1469, 1471, 1474, 1476, 1484, 1486, 1487, 1489, 1492, 1493.
- **Kizárva** (hardveren már futott): 202 különböző (4,2)-es példány — a 30 v3-tesztpéldány (1013–1064), a 8q2 86 példánya (1065–1247) és a 8q3 86 példánya (1248–1401) —, továbbá a 15 qubites és a régi v2-példányok, és a 10 kiválasztó példány. Mindegyik mag < 1402. A teljes lista: `instances_8q4.json`.

## Döntési szabályok (elsődleges, előre rögzítve)

Példányonként Δ_r,i = c8_r3,i − b8_r,i (nyers P(opt), korrekció nélkül), r = 6, 8, 10. Három párosított t-próba a példányokon (df = N − 1 = 42, s = minta-szórás), kétoldali p-értékkel, **Holm-korrekcióval** a háromra, családi α = 5%: a p-értékeket növekvő sorrendbe téve a k-adikat α/(4 − k)-val vetjük össze, és az első el nem utasításnál megállunk (a többi sem elutasított).

- Elutasított Δ_r, pozitív átlaggal: **„a KM jobb r-en”**; elutasított, negatív átlaggal: **„a b8 r-en jobb”**; el nem utasított: **„r-nél nincs kimutatható különbség”**.
- Ha mindhárom „a KM jobb”: az ítélet **„a KM minden vizsgált b8-mélységnél jobb”**.
- A „nincs kimutatható különbség” értelmezése (szó szerint, r-enként kitöltve):
  > „A c8_r3 − b8_r{r} nyers P(opt)-különbség példányátlaga X pont; a Holm-korrekció után a különbség nem szignifikáns (korrigált p = P). Ez nem jelenti, hogy a két kar egyforma: ekvivalenciát ez a próba nem vizsgál.”
- Ugyanezen döntés alatt nincs ismétlés és nincs összevonás más futásokkal (a 8q3-mal sem). Egy esetleges új mérés új, előre rögzített terv.
- **Teljesség:** mind a 43 példány mind a négy karja kell, a manifest szerinti pontos lövésszámmal; részleges job = nincs adat.
- **Alapvonal-döntés nincs.**
- **Leíró (nem döntés):** a b8 nyers P(opt)-ja r szerint (a hardveres mélységprofil, a maximum helye), az érvényes arány, az utószűrt P(opt), a hardver/M1 arány karonként, a Δ_r > 0 példányok száma, a Holm-korrigált p-értékek és a 95%-os t-intervallumok r-enként, a b8_r6 a 8q3-hoz képest (csak leíró, összevonás nincs), a horgony.
- **Kiértékelő:** `eval8q4.py`; leáll a hash-eltérésnél, hiányzó vagy nem üres `problems` mezőnél, duplikált, ismeretlen vagy hiányzó pubnál, lövésszám-eltérésnél és N ≠ 43-nál.

## Erő (Monte Carlo, 200 000 húzás, Holm-korrekcióval)

σ = a párosított különbség szórása; a 8q3-ban 656 lövésnél 3,27 pont, és egy óvatosabb 4,0. A 480 lövésre átszámolva (több lövészaj): 3,37, illetve 4,08 pont. A három Δ_r korrelációja ρ = 0,5 (a közös c8 tag miatt). A valódi Δ mindhárom mélységen ugyanaz. „Mindhárom”: P(a KM minden mélységnél jobb); „egy adott r”: P(az adott Δ_r „a KM jobb”).

| σ (656 lövésnél) | valódi Δ (pont) | P(mindhárom: KM jobb) | P(egy adott r: KM jobb) | P(legalább egy: KM jobb) | P(bármelyik: b8 jobb) |
|---|---|---|---|---|---|
| 3,27 | 0,0 | 0% | 1% | 2% | 2,2% |
| 3,27 | 0,5 | 3% | 9% | 17% | 0,1% |
| 3,27 | 1,0 | 20% | 36% | 54% | 0,0% |
| 3,27 | 1,7 | 76% | 86% | 95% | 0,0% |
| 3,27 | 2,5 | 99% | 100% | 100% | 0,0% |
| 4,00 | 0,0 | 0% | 1% | 2% | 2,2% |
| 4,00 | 0,5 | 2% | 6% | 13% | 0,2% |
| 4,00 | 1,0 | 11% | 24% | 39% | 0,0% |
| 4,00 | 1,7 | 52% | 68% | 83% | 0,0% |
| 4,00 | 2,5 | 93% | 97% | 99% | 0,0% |

A Δ = 0 sor a családi első fajú hiba (≤ 5%). Érzékenység a korrelációra (σ = 3,27): ρ = 0,0, Δ = 1,0: mindhárom 9%; ρ = 0,0, Δ = 1,7: mindhárom 71%; ρ = 0,8, Δ = 1,0: mindhárom 29%; ρ = 0,8, Δ = 1,7: mindhárom 80%.

**Értékelés:** 1,7 pontos valódi különbséget (a 8q3-ban mértet) egy adott mélységen 86% (σ = 3,27), illetve 68% (σ = 4,0) eséllyel mutat ki a terv, mindhárom mélységen együtt 76%, illetve 52% eséllyel; 1,0 pontosat egy mélységen csak 36%-kal, 0,5 pontosat gyakorlatilag nem. Egy „nincs kimutatható különbség” ítélet ezért nem jelent ekvivalenciát; r = 8-on és 10-en a valódi különbség kisebb vagy nagyobb is lehet, mint r = 6-on.

## Jóslat (az áramkörök után, leíró)

- M1 (`fit_M1.json`) a **12. futás** (`dc69eklhdvas73bs4npg`) `calibration_at_job_time` kalibrációjával és SPAM-jával, minden áramkörre. A döntéseket nem befolyásolja.
- **Előre kimondva:** a 12. futáson az M1 a b8_r6-ot túlbecsülte (hardver/M1 = 0,83), a c8_r3-at kevésbé (0,91); a mélyebb b8-karokon a túlbecslés várhatóan nagyobb (több CZ, hosszabb áramkör).

## Korlátok

- Egy nap, egy gép, egy gyűrű; 480 körüli lövésnél a példányonkénti értékek zajosak (±1,2 pont körül), a döntés az átlagokra szól.
- A λ = γmax+1 a 8q3-ban r = 6-ra nyert; mélyebben más λ lehetne jobb, ezt a 8q4 nem vizsgálja.
- A 6,25% fölötti érték sem klasszikus előny.
