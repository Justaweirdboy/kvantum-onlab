# 8q2: a 8 qubites kódolás megismétlése új példányokon (populációs próba), előre rögzített terv

Készült a jóslat (zajos szimuláció) és minden 8q2-hardveradat előtt; a hash-e a `terv_8q2.sha256`-ban, a később készülő `predictions_8q2.json` is rögzíti. Előzmény: a 10. kingstoni futás (`dc67j95s…`, terv `terv_v2.md` `98982002fe275a08…`) D1-je teljesült (c8 7,25% a 3 rögzített példány átlagában), de a CI ott csak lövészajos volt, és a példányok közti szórás dominált (10,12 / 6,75 / 4,87%). **Ez a próba a példány-populációról szól.**

## Kérdés

A populáció (lent) egy véletlen példányán a 8 qubites KM (`c8_r3`) nyers P(opt)-jának várható értéke nagyobb-e a 6,25%-os triviális alapvonalnál, és nagyobb-e, mint a 12 qubites KM-é (`a12_r3`) ugyanazon a példányon?

## Példányok (a szabály a jóslat ismerete nélkül rögzítve)

- **Generátor és család:** `d2d_v2.make_instance_v2(4, 2, seed)` változatlanul, a v3 szűrőjével (a mohó nem optimális, és az egyenletes véletlen érvényes P(opt) ≤ 0,02), mint az 1013/1016/1019.
- **Magok:** 1065-től növekvő sorrendben (a v3 (4,2)-es szkennelése 1064-nél állt meg).
- **Alapvonal-feltétel:** csak olyan példány, amelynek optimuma **egyedi és egyik párt sem utasítja el**. Így az elutasítás nélküli véletlen tipp alapvonala minden példányon pontosan 1/16 = 6,25%, és a D1 ugyanazt az alapvonalat használja, mint a 10. futásé. A példányonként helyes triviális alapvonal (elutasító optimumnál 0) helyett ezt választom, mert (i) így egyetlen, előre ismert küszöb van, (ii) az elutasító optimumú példányokon a 6,25%-os tipp nem értelmes viszonyítás, (iii) a kizárt arány kicsi (9 a szűrőn átjutó 109 közül). **A populáció tehát:** a v3-szűrőn átjutó, egyedi, nem elutasító optimumú (4,2)-es példányok.
- **Választás:** a feltételeken átjutó magok közül az első **N = 86**, magsorrendben (a jósolt P(opt) nem szerepel). Szkennelt magok: 1065–1277 (213 mag; elutasítva: mohó optimális 89, véletlen P(opt) > 0,02 51 (a kettő átfedhet), elutasító optimum 9, nem egyedi optimum 0).
- **A 86 példány:** 1065, 1070, 1071, 1072, 1073, 1074, 1076, 1078, 1081, 1082, 1083, 1085, 1088, 1089, 1096, 1097, 1098, 1099, 1108, 1109, 1110, 1114, 1115, 1117, 1118, 1119, 1123, 1125, 1126, 1131, 1132, 1133, 1135, 1136, 1137, 1139, 1140, 1142, 1143, 1152, 1153, 1154, 1155, 1156, 1157, 1162, 1168, 1170, 1171, 1172, 1177, 1178, 1179, 1181, 1182, 1183, 1184, 1185, 1186, 1189, 1190, 1194, 1195, 1198, 1199, 1203, 1205, 1207, 1208, 1214, 1216, 1217, 1219, 1221, 1223, 1225, 1227, 1229, 1231, 1234, 1236, 1238, 1242, 1244, 1245, 1247.
- **Tartalék** (nem használt, csak a szabály átláthatóságáért): 1248, 1253, 1254, 1255, 1258, 1262, 1263, 1265, 1267, 1271, 1274, 1275, 1276, 1277.
- **Kizárva** (eddig hardveren futott; az `ALLAPOT.md` futástáblája és a csomagok manifestjei szerint):
  - 1-2. kingstoni futás: 12q_1013, 12q_1016, 12q_1019, 12q_1020, 12q_1021
  - 3. futás: 12q_1013, 12q_1016, 12q_1019, 12q_1020, 12q_1021, 15q_1016, 15q_1017, 15q_1018, 15q_1019, 15q_1022
  - 4. futás: 12q_1013, 12q_1016, 12q_1019, 12q_1020, 12q_1021, 15q_1016, 15q_1017, 15q_1018, 15q_1019, 15q_1022
  - 5. futás: 12q_1013, 12q_1016, 12q_1019, 12q_1020, 12q_1021
  - 6. futás: 12q_1013, 12q_1016, 12q_1019, 12q_1020, 12q_1021, 12q_1022, 12q_1026, 12q_1029, 12q_1031, 12q_1032, 12q_1033, 12q_1035, 12q_1036, 12q_1037, 12q_1038
  - 7. futás: 12q_1013, 12q_1039, 12q_1040, 12q_1041, 12q_1044, 12q_1045, 12q_1047, 12q_1048, 12q_1050, 12q_1051, 12q_1057, 12q_1060, 12q_1061, 12q_1062, 12q_1063, 12q_1064
  - 8. futás (Q1): 12q_1013, 12q_1016, 12q_1019
  - 9. futás (Q2): 12q_1013, 12q_1016, 12q_1019
  - 10. futás (kodolas_8q): 12q_1013, 12q_1016, 12q_1019
  - régi v2-csomag (results_hw, rossz előjel): v2_12q_seed0, v2_12q_seed2, v2_12q_seed3, v2_12q_seed5, v2_12q_seed7
  - IonQ-1, IonQ-2 (results_oq1): 12q_1013
  - Összesen 30 különböző (4,2)-es v3-példány: a 30 tesztpéldány mind (1013–1064). A 10 kiválasztó példány (1002, 1003, 1004, 1006, 1007, 1008, 1009, 1010, 1011, 1012) hangolásra szolgált, ezért szintén kimarad. Mindegyik mag < 1065, így az új készlet egyikkel sem fed át.

## Karok és futás

- **`c8_r3`** és **`a12_r3`** minden példányon, 720 lövés / kar / példány. Ugyanaz a fordítási szabály és elrendezés, mint a `csomag\`-ban: c8 a `hwcost8.json` c8-elrendezésével, a12 a `results_v3/hw_layout.json` elrendezésével, a rögzített 12 qubites gyűrűn, preset level 3, 10 fordítómagból a legkevesebb CZ; mindkettő explicit, 16 dt-re kerekített ALAP-várakozásokkal (a Q1 `build_q1.render` módszere). A 12 qubites kar itt új fordítás (a 10. futás a Q1 ISA-ját használta); a CZ-szám az 1013-on azonos (393).
- **Pub-sorrend:** SPAM (`spam12_zeros`, `spam12_ones`, 2 × 512), a horgony, majd példányonként a két kar egymás után, a sorrendjük példányonként váltakozik (páros sorszám: c8 előbb, páratlan: a12 előbb).
- **Horgony:** a `csomag\qpy\c8_r3__i1013.qpy` bájtra azonosan, 2048 lövés (a napok közti sodródás jelzésére; a 10. futásban 10,12%). A döntésekben nem szerepel.
- **Runtime:** twirl, mérés-twirl és DD kikapcsolva; egy job; tag `d2d_8q2`.
- **Összesen** 175 pub, 126912 lövés. Becsült elszámolt idő (a hw6/Q2 szabálya, max(1,047·modell + 3,95 s; 1,29·modell), a 10. futás áramkörhosszaival): **43,3 s** (keret 45 s; a 10. futásnál a becslés 19,5 s, az elszámolt 18 s volt). Ha a megépített áramkörök hosszával a becslés 45 s fölé menne, a lövés / kar / példány 16-os lépésekben csökken, amíg belefér; a végleges számot a manifest rögzíti.
- **Lövésszám-döntés:** a D1 ereje a példányszámmal monoton nő (rögzített összlövésnél), mert a példányok közti szórás jóval nagyobb a lövészajnál. Az N = 86 a legnagyobb, amellyel a job a már elfogadott legnagyobb méreten (Q1: 175 pub) belül marad; az eszköz korlátja 300, de ekkora jobot még nem futtattunk.

## Döntési szabályok (előre rögzítve)

Példányonkénti érték: a nyers P(opt) = az optimum kulcsának aránya a kar lövéseiben (korrekció nélkül). A t-próbák a példányonkénti értékekből számolnak, így a lövészaj is bennük van.

- **D1:** a `c8_r3` nyers P(opt)-jának példányátlaga x̄, szórása s, N = 86. Egyoldali 95%-os t-határok: x̄ ∓ t₀,₉₅;N−1 · s/√N. Ha az alsó határ > 6,25%: **TELJESÜL**; ha a felső határ < 6,25%: **MEGBUKIK**; különben **NEM DÖNTHETŐ**. s a minta-szórás (N − 1-gyel), t₀,₉₅;₈₅ = 1,663.
  - A NEM DÖNTHETŐ értelmezése (szó szerint):
    > „A c8 nyers P(opt)-jának példányátlaga X%, az egyoldali 95%-os t-határok [lo; hi] tartalmazzák a 6,25%-ot. Az eredmény sem azt nem igazolja, hogy a példány-populáció átlaga az alapvonal fölött van, sem azt, hogy alatta. Ugyanezen D1 alatt nincs ismétlés és nincs összevonás más futásokkal. Egy esetleges új mérés új, előre rögzített terv.”
- **D2:** dᵢ = c8ᵢ − a12ᵢ példányonként párosítva; ugyanez a háromállású t-szabály 0-hoz. A D2 a kódolás **és a hozzá választott elrendezés** együttes hatását méri (ideálisan a két kar eloszlása azonos); a „8 qubites” a logikai qubitek száma, a c8 is 12 aktív fizikai qubitet használ (8 adat + 4 útválasztó).
  - A NEM DÖNTHETŐ értelmezése (szó szerint):
    > „A c8 − a12 nyers P(opt)-különbség példányátlaga X pont, az egyoldali 95%-os t-határok [lo; hi] tartalmazzák a 0-t. Az eredmény sem azt nem igazolja, hogy a 8 qubites kar a populáción jobb, sem azt, hogy rosszabb. Ugyanezen D2 alatt nincs ismétlés és nincs összevonás más futásokkal. Egy esetleges új mérés új, előre rögzített terv.”
- **Leíró (nem döntés):** az alapvonal fölötti példányok aránya (a c8-nál, nyersen; a lövészaj miatt példányonként ±1 pont körüli bizonytalansággal), az utószűrt P(opt) és az érvényes arány karonként, a c8 − a12 példányonként, a horgony a 10. futáshoz képest, és példányonkénti modellsávok: SÁVBAN, ha a mért érték a [M1 + Δmin − 1,96·SE; M1 + Δmax + 1,96·SE] intervallumban van, ahol M1 a példány M1-jóslata, Δ a v1-csomag M1-paraméterváltozatainak eltolása (c8: az 1013-on, `noisy8.json`; a12: a 3 horgonypéldány átlagán, `noisy8_anchor.json`), SE a példány lövészaja.
- **Teljesség:** a kiértékeléshez mind a 86 példány mindkét karja kell, a manifest szerinti pontos lövésszámmal; példányt nem hagyunk el, nem cserélünk és nem pótolunk. Sikertelen vagy részleges job = nincs adat: a D1 és a D2 nem értékelhető, egy újabb mérés új, előre rögzített terv.
- **Kiértékelő:** `eval8q2.py`; leáll, ha a hash-ek nem egyeznek, a `problems` lista nem üres, egy pub kétszer szerepel, a példányszám nem 86, vagy egy pub lövésszáma eltér a manifesttől. A NEM DÖNTHETŐ ágon a fenti szöveget kitöltve írja ki.

## Erő

Erő = P(D1 = TELJESÜL) nem-centrális t-eloszlással; a példányonkénti szórás √(σ² + μ(1 − μ)/n), n = lövés / példány. σ-feltevések:

- **(b)** a hardveren mért 3 példány szórása (10. futás): 2,66 pont (lövészaj nélkül 2,65); 3 példányból becsülve, maga is nagyon bizonytalan.
- **(a0)** az M1-jóslat szórása a 30 régi tesztpéldányon (`noisy8*.json`): 1,44 pont. **Az (a) tábla** ugyanígy, de az M1-jóslat szórásával az új 86 példányon. Ez a jóslat után, **minden hardveradat előtt** egy hash-elt kiegészítésben (`terv_8q2_kieg.md`) jelenik meg, amelyet a `predictions_8q2.json` is hash-el. Az N és a lövésszám választása nem függ az (a)-tól.
- **(c)** köztes feltevés: az (a0) szorozva 1,18-del = 1,69 pont. Az arány a 12 qubites KM 6–7. futásbeli hardveres példányszórásából jön: 25 példányon a mért szórás 1,25 pont (lövészajjal), az M1-é 1,06 pont, korreláció 0,71 (`a12_hw_vs_m1_runs6_7.json`). Ez arra utal, hogy a 3 példányos (b) valószínűleg pesszimista, de a c8-ra nincs ilyen adat.

**(b) hardveres szórás:**

| N | lövés / kar / példány | pub | becsült elszámolt (s) | erő, μ = 6,8% | 7,25% | 7,7% | MEGBUKIK esélye, 6,8% |
|---|---|---|---|---|---|---|---|
| 16 | 3920 | 35 | 43,9 | 19% | 41% | 66% | 0,755% |
| 24 | 2608 | 51 | 43,8 | 25% | 55% | 82% | 0,445% |
| 32 | 1952 | 67 | 43,7 | 30% | 65% | 90% | 0,282% |
| 48 | 1296 | 99 | 43,5 | 39% | 80% | 97% | 0,128% |
| 64 | 976 | 131 | 43,7 | 47% | 89% | 99% | 0,065% |
| 80 | 784 | 163 | 43,9 | 54% | 93% | > 99% | 0,035% |
| 86 **(választott)** | 720 | 175 | 43,3 | 56% | 95% | > 99% | 0,029% |

**(c) köztes: (a0) × a 12 qubites hardver/M1 szórásarány:**

| N | lövés / kar / példány | pub | becsült elszámolt (s) | erő, μ = 6,8% | 7,25% | 7,7% | MEGBUKIK esélye, 6,8% |
|---|---|---|---|---|---|---|---|
| 16 | 3920 | 35 | 43,9 | 33% | 71% | 94% | 0,216% |
| 24 | 2608 | 51 | 43,8 | 44% | 85% | 99% | 0,088% |
| 32 | 1952 | 67 | 43,7 | 52% | 93% | > 99% | 0,041% |
| 48 | 1296 | 99 | 43,5 | 66% | 98% | > 99% | 0,011% |
| 64 | 976 | 131 | 43,7 | 75% | 99% | > 99% | 0,004% |
| 80 | 784 | 163 | 43,9 | 82% | > 99% | > 99% | 0,001% |
| 86 **(választott)** | 720 | 175 | 43,3 | 83% | > 99% | > 99% | 0,001% |

**(a0) M1, 30 régi tesztpéldány:**

| N | lövés / kar / példány | pub | becsült elszámolt (s) | erő, μ = 6,8% | 7,25% | 7,7% | MEGBUKIK esélye, 6,8% |
|---|---|---|---|---|---|---|---|
| 16 | 3920 | 35 | 43,9 | 41% | 82% | 98% | 0,113% |
| 24 | 2608 | 51 | 43,8 | 53% | 93% | > 99% | 0,038% |
| 32 | 1952 | 67 | 43,7 | 63% | 97% | > 99% | 0,015% |
| 48 | 1296 | 99 | 43,5 | 76% | > 99% | > 99% | 0,003% |
| 64 | 976 | 131 | 43,7 | 84% | > 99% | > 99% | 0,001% |
| 80 | 784 | 163 | 43,9 | 89% | > 99% | > 99% | 0,000% |
| 86 **(választott)** | 720 | 175 | 43,3 | 90% | > 99% | > 99% | 0,000% |

**Értékelés:** a (b) mellett N = 86-nál az erő 7,25%-os valódi átlagnál 95%, 6,8%-nál 56%. Ez értelmes erő a 7,25%-os (a 10. futásban mért) szintre, a 6,8%-osra csak közepes. A kért, minden példányon kétkaros elrendezés mellett ennél jobbat 45 s-on belül csak nagyobb job (az eszköz korlátja 300 pub) adna; ha az a12 csak a példányok egy részén futna (a D2 ereje bőven elég), a D1 ereje nőne. Ezt nem alkalmazom, a terv a kért kiegyensúlyozott elrendezést követi.

## Jóslat (a terv hash-elése UTÁN készül)

- **Modell:** M1 (`hullam2/aer_ablacio/core.py`, `fit_M1.json`), a **10. kingstoni futás** (`dc67j95s…`) `calibration_at_job_time` kalibrációjával és a futás SPAM-pubjaiból (2 × 512 lövés) becsült kiolvasási hibákkal; minden új példányra, mindkét karra, a csomag pontos áramkörein. Csak a központi jóslat (paraméterváltozatok nincsenek; a sáv a fenti Δ-eltolásokkal).
- **Előre kimondva:** a 10. futáson az M1 a c8 érvényes arányát **túlbecsülte** (mért 69,4%, sáv 72,4–79,8%), a nyers P(opt)-ot nem (7,25% a 7,18–8,38%-os sávban), a d8-at igen. A c8 érvényes arányára szóló jóslatot ezért felülről torzítottnak tekintem.
- **Horgonyellenőrzés a 10. futás kalibrációjával** (a csomag hat mért áramköre, a terv előtt; `anchor_check_run10.json`): c8 nyers 7,36% (mért 7,25%), érvényes 76,8% (mért 69,3%); a12 nyers 4,49% (mért 4,90%). Példányonként a c8 (M1 vs mért): 8,76 vs 10,12 / 6,07 vs 6,75 / 7,24 vs 4,87%. Az átlag jó, a példányok közti szórást a modell alábecsüli; ezért döntő a (b) és a (c) tábla.
- A jóslat a döntéseket nem befolyásolja; a D1/D2 küszöbe a 6,25%, illetve a 0.

## Korlátok

- Egy nap, egy gép, egy gyűrű; a populáció a fenti szűrt (4,2)-es család, nem a kiinduló cikk modellje.
- A t-próba a példányokat véletlen mintának tekinti a populációból; a magsorrendű választás ezt csak közelíti (a magok nem a példányok tulajdonságai szerint jönnek).
- 720 lövésnél a példányonkénti értékek zajosak (±1 pont körül), ezért a leíró, példányonkénti állítások gyengék; a döntés az átlagra szól.
- A 6,25% fölötti átlag sem klasszikus előny: ezen a méreten a kimerítő keresés és az 1-opt is megtalálja az optimumot.
