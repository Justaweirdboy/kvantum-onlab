# Hibaminta a 14. kingstoni futáson (tm1): KM (`c_r4`) kontra büntetőtagos (`d_r4`)

Utólagos, leíró adatelemzés a már lekért számlálókon (`counts_tm1.json`); gépidő és IBM-hívás nincs. Kód: `hibaminta_tm1.py` (egy szál; az ideális eloszlások gyorsítótára a rendszer temp mappájában, `hibaminta_tm1_ideal_cache.npz`, törölhető), minden szám: `hibaminta_tm1.json`. A csomag 363 hash-elt fájla az elemzés után is egyezik a `hashes_tm1.sha256`-tal.
Jelölés: **[M]** mérés (a számlálókból vagy a jóslatból közvetlenül kiszámolt érték), **[É]** értelmezés (nem mért, nem előre rögzített).
Az ideális eloszlás a qpy-áramkörök statevector-szimulációja (a 12 aktív qubiten); P(opt)-ja 7·10⁻¹⁴-en belül egyezik a `predictions_tm1.json` ideális értékeivel, az M1 eloszlásoké 5·10⁻⁸-en belül.
Átlagok: 86 példány, karonként 624 lövés; ± az átlag szórása (SE), a CI a páros t-próbáé, ha nincs mást írva.

## Röviden

1. **A KM-nél a hardver/M1 arány 0,68 [0,60; 0,78], a büntetőtagosnál 0,93 [0,85; 1,02]** (bootstrap a példányokon; a különbség CI-je [−0,40; −0,12]). [M] Két összegző mutatóban a két kar közel egyformán veszít az M1-hez képest: érvényes arány −9,6 és −9,0 pont (különbség −0,6 pont, p = 0,20), az optimumtól mért átlagos eltérés +0,134 és +0,132 eszköz. Más mutatókban a KM jobban tér el az M1-től (keverék-w 0,69 kontra 0,77; teljes TVD-többlet az alapszint fölött 0,081 kontra 0,066). A különbség a **közel-optimális farokban** látszik: P(távolság ≤ 1) hardver/M1 0,71 (KM) kontra 0,88 (büntetőtagos). [M]
2. **A KM többletvesztesége a pár-regisztereken koncentrálódik, nem a felhasználói qubiteken.** [M] A hardver–M1 marginális TVD (a lövészaj-alapszint levonása után) a négy pár-regiszterre KM: 0,065 / 0,032 / 0,096 / 0,112 (átlag 0,076), büntetőtagos: 0,063 / 0,040 / 0,034 / 0,069 (átlag 0,052); a felhasználói qubiteken 0,029 és 0,027 (gyakorlatilag egyforma). A KM legrosszabb regiszterei a `pair2` (fizikai 74, 75) és a `pair3` (73, 59). Az érvénytelen (`11`) kód aránya viszont mindkét karon hasonlóan nő az M1-hez képest (átlag +4,0 és +3,7 pont regiszterenként), ez tehát nem a KM sajátja. [M]
3. **Egyetlen egyenletes keverék a KM-kar globális összegzőit visszaadja, a regiszterek szintjén nem.** Pubonként illesztett w·M1 + (1−w)·egyenletes: w = 0,689 (KM) és 0,765 (büntetőtagos), különbség −0,076 [−0,088; −0,063]. [M] A KM-nél a keverék P(opt)-ot (0,76% jósolt, 0,74% mért; p = 0,69) és az átlagos távolságot visszaadja, az érvényes arányt nem (a mért 1,2 ponttal fölötte; p = 0,0002), és a pár-regiszterek nem hígulnak egyformán: regiszterenkénti effektív w KM: 0,72 / 0,85 / 0,59 / 0,50 (`pair3`, `pair2` jóval hígabb, `pair1` kevésbé), büntetőtagos: 0,73 / 0,80 / 0,81 / 0,68. A büntetőtagosnál a hígulás a regiszterek közt egyenletesebb, de a mért P(opt) (1,17%) 0,20 ponttal a keverék (0,97%) fölött van (p = 0,0009). [M] Értelmezés: a KM többletvesztesége regiszter-szerkezetes (leginkább `pair2`, `pair3`), nem egy közös hígulási tényező; a büntetőtagosé egyenletesebb, az optimum-csúcsa jobban megmarad. [É]
4. **„Érvénytelen felé szivárgó” tag nem indokolt.** A háromkomponensű illesztésben (M1, egyenletes az érvényesen, egyenletes az érvénytelenen) az érvénytelen részre jutó többlet aránya (0,60 KM, 0,67 büntetőtagos) az egyenletes keverék 0,68-as arányával egyezik vagy alatta marad; a KM-nél a likelihood-nyereség szignifikáns (LR = 174), de az érvényes oldal felé tolja a többletet (érvényes arány 0,40, egyenletes esetben 0,32). [M]
5. **A kiolvasási korrekció nem változtat a két kar viszonyán.** A saját SPAM-pubokból tenzorált korrekció P(opt)-ot ×1,084 (KM) és ×1,090 (büntetőtagos) emeli: 0,740 → 0,802% és 1,172 → 1,278%; a KM/büntetőtagos arány 0,631 → 0,627, a páros különbség −0,43 → −0,48 pont [−0,68; −0,28]. [M] A korrigált/ideális arány 0,110 (KM) és 0,180 (büntetőtagos). [M]
6. **Ami nem rajzolódik ki:** a fizikai qubitenkénti többlet-eltérés nem korrelál a két kar között (Spearman ρ = −0,03, n = 12) és a SPAM-hibával sem (ρ = −0,11, n = 24); a két kar ugyanazon 12 qubitet használja, de más logikai szerepben. [M] Az ok (kapustruktúra, elrendezés, hossz) ebből nem olvasható ki. [É]

## 0. Áttekintés

| | `c_r4` (KM) | `d_r4` (büntetőtagos) |
|---|---|---|
| CZ / időtartam | 840 / 34,1 µs | 854 / 31,8 µs |
| P(opt): hardver / M1 / ideális | 0,740% / 1,086% / 7,29% | 1,172% / 1,257% / 7,10% |
| hardver / M1 (példányátlagok aránya) | 0,68 [0,60; 0,78] | 0,93 [0,85; 1,02] |
| érvényes arány: hardver / M1 / ideális | 57,0% / 66,6% / 100% | 60,1% / 69,2% / 82,2% |
| TVD hardver–M1 (teljes, 4096 kimenet) [lövészaj-alapszint] | 0,718 [0,637] | 0,656 [0,590] |
| TVD hardver–M1 a távolság-hisztogramon [alapszint] | 0,076 [0,039] | 0,065 [0,040] |

A teljes TVD nagy része lövészaj (624 lövés, 4096 kimenet); az alapszint az M1-ből húzott 624 lövéses minták TVD-je az M1-hez (20 húzás/pub). A büntetőtagos ideális érvényes aránya 82% (a büntetőtag nem zárja ki teljesen az érvénytelen kódot), a KM-é 100%.

## 1. Kódregiszterek és fizikai qubitek

Pár-regiszterek (kód: `00` = elutasítás, `10` = 0. csatorna, `01` = 1. csatorna, `11` = érvénytelen):

| kar | regiszter (fiz. qubit) | `11` hardver | `11` M1 | `11` ideális | marginális TVD hw–M1 (többlet az alapszint fölött) | `00` hw → M1 |
|---|---|---|---|---|---|---|
| KM | pair0 (52, 53) | 14,8% | 11,0% | 0 | 0,065 | 31,9% → 38,9% |
| KM | pair1 (72, 55) | 10,7% | 8,7% | 0 | 0,032 | 40,9% → 44,0% |
| KM | pair2 (74, 75) | 13,8% | 9,6% | 0 | 0,096 | 30,8% → 42,1% |
| KM | pair3 (73, 59) | 15,5% | 9,4% | 0 | 0,112 | 32,0% → 44,6% |
| büntetőtagos | pair0 (75, 54) | 11,9% | 7,7% | 3,4% | 0,063 | 42,3% → 49,3% |
| büntetőtagos | pair1 (74, 51) | 11,9% | 8,7% | 5,4% | 0,040 | 41,0% → 45,8% |
| büntetőtagos | pair2 (73, 58) | 12,2% | 9,1% | 5,4% | 0,034 | 41,6% → 44,8% |
| büntetőtagos | pair3 (72, 71) | 13,8% | 9,5% | 4,8% | 0,069 | 37,2% → 43,8% |

(SE a `11` arányokra 0,2–0,6 pont.) [M] Mindkét karon, minden regiszterben az M1-hez képest a hardveren az `00` kód súlya kisebb (3–13 ponttal), az `11` kódé nagyobb; a két közbülső kód vegyesen mozog. Az `00` az egyenletes 25% felé tolódik. [M]

Felhasználói qubitek (1 bites marginális TVD-többlet az M1-hez képest, a lövészaj-alapszint levonása után):

| kar | user0 | user1 | user2 | user3 |
|---|---|---|---|---|
| KM (fiz. 71, 58, 51, 54) | 0,032 | 0,021 | 0,014 | 0,048 |
| büntetőtagos (fiz. 52, 53, 59, 55) | 0,016 | 0,030 | 0,026 | 0,037 |

Fizikai qubitenként (1 bites marginális TVD-többlet az M1-hez képest; ΔP(1) = hardver − M1; SE kb. 0,003–0,006):

| fiz. qubit | KM szerep | KM többlet | KM ΔP(1) | büntetőtagos szerep | bünt. többlet | bünt. ΔP(1) |
|---|---|---|---|---|---|---|
| 51 | user2 | 0,014 | −0,017 | pair1.b | 0,038 | +0,050 |
| 52 | pair0.a | 0,023 | +0,025 | user0 | 0,016 | −0,003 |
| 53 | pair0.b | 0,067 | +0,082 | user1 | 0,030 | −0,039 |
| 54 | user3 | 0,047 | +0,060 | pair0.b | 0,059 | +0,070 |
| 55 | pair1.b | 0,020 | +0,022 | user3 | 0,037 | +0,012 |
| 58 | user1 | 0,021 | +0,018 | pair2.b | 0,023 | +0,026 |
| 59 | pair3.b | 0,071 | +0,082 | user2 | 0,026 | −0,032 |
| 71 | user0 | 0,031 | +0,037 | pair3.b | 0,070 | +0,079 |
| 72 | pair1.a | 0,022 | +0,029 | pair3.a | 0,026 | +0,029 |
| 73 | pair3.a | 0,091 | +0,105 | pair2.a | 0,029 | +0,037 |
| 74 | pair2.a | 0,036 | +0,050 | pair1.a | 0,027 | +0,031 |
| 75 | pair2.b | 0,090 | +0,105 | pair0.a | 0,036 | +0,043 |

[M] A KM-n a legnagyobb eltérés négy qubiten van (73, 75, 59, 53; mind pár-regiszter), mindegyiken a P(1) nő az M1-hez képest (+0,08–0,105). A büntetőtagoson a legnagyobb a 71, 54, 51 (+0,05–0,08). Ugyanazon fizikai qubit két karon eltérő szerepben eltérően viselkedik (pl. a 73: 0,091 és 0,029), a qubitenkénti többlet nem korrelál a karok között (Spearman −0,03) és a SPAM-átlaggal sem (−0,11). [M]

## 2. Távolság az optimumtól és közelítési arány

A „távolság” azon eszközök (4 felhasználó + 4 pár) száma, amelyek csatornája eltér a legközelebbi optimális hozzárendeléstől; az érvénytelen pár-kód mindig eltérésnek számít. Minden kimenetre (a lövések %-ában, példányátlag):

| távolság | KM hw | KM M1 | KM ideális | bünt. hw | bünt. M1 | bünt. ideális | egyenletes bitsztring |
|---|---|---|---|---|---|---|---|
| 0 | 0,74 | 1,09 | 7,29 | 1,17 | 1,26 | 7,10 | 0,03 |
| 1 | 3,37 | 4,67 | 12,52 | 4,56 | 5,28 | 13,77 | 0,52 |
| 2 | 8,89 | 11,09 | 16,45 | 10,48 | 11,99 | 16,22 | 3,42 |
| 3 | 16,27 | 17,39 | 13,59 | 16,48 | 18,12 | 13,83 | 12,20 |
| 4 | 21,84 | 20,07 | 11,25 | 20,61 | 20,23 | 11,38 | 25,15 |
| 5 | 21,11 | 18,24 | 10,00 | 19,69 | 17,92 | 9,92 | 29,17 |
| 6 | 15,99 | 15,02 | 12,13 | 15,60 | 14,40 | 12,36 | 19,61 |
| 7 | 9,19 | 9,61 | 12,74 | 9,13 | 8,58 | 12,54 | 8,34 |
| 8 | 2,60 | 2,83 | 4,02 | 2,28 | 2,23 | 2,88 | 1,55 |
| átlagos távolság | 4,44 | 4,31 | 3,75 | 4,32 | 4,18 | 3,68 | 4,79 |
| P(távolság ≤ 1) | 4,11 | 5,75 | 19,81 | 5,73 | 6,53 | 20,87 | 0,56 |

[M] Páros különbség KM − büntetőtagos (hardver): átlagos távolság +0,123 [+0,079; +0,167], P(≤ 1) −1,61 pont [−2,02; −1,20], P(≤ 2) −3,20 pont. A hardver−M1 többletveszteség az átlagos távolságban azonos (+0,134 és +0,132, különbség +0,002 [−0,055; +0,059]), a P(≤ 1)-ben a KM-é nagyobb (−1,64 és −0,81 pont, különbség −0,83 pont [−1,29; −0,37]). A távolság-hisztogram TVD-je hardver–M1: 0,076 (KM) és 0,065 (büntetőtagos), alapszint 0,039 és 0,040. [M]

Normált költség q = (c − opt)/(worst − opt) az érvényes kimeneteken (0 = optimum, 1 = a legrosszabb megengedett); közelítési arány r = opt/c; a lövések %-ában (az „érvénytelen” a q nélküli rész):

| q-sáv | KM hw | KM M1 | KM ideális | bünt. hw | bünt. M1 | bünt. ideális |
|---|---|---|---|---|---|---|
| optimum | 0,74 | 1,09 | 7,29 | 1,17 | 1,26 | 7,10 |
| 0 < q ≤ 0,05 | 2,84 | 4,04 | 20,72 | 3,93 | 4,28 | 18,66 |
| 0,05 < q ≤ 0,10 | 3,40 | 4,94 | 16,17 | 4,80 | 5,44 | 14,48 |
| 0,10 < q ≤ 0,20 | 18,14 | 23,28 | 39,37 | 21,10 | 26,95 | 32,40 |
| 0,20 < q ≤ 0,35 | 25,39 | 27,90 | 14,57 | 23,48 | 26,79 | 8,39 |
| 0,35 < q ≤ 0,50 | 5,22 | 4,51 | 1,16 | 4,61 | 3,83 | 0,99 |
| q > 0,50 | 1,25 | 0,84 | 0,73 | 1,04 | 0,62 | 0,16 |
| érvénytelen | 43,03 | 33,41 | 0 | 39,87 | 30,84 | 17,82 |
| átlagos q (érvényesen) | 0,224 | 0,206 | 0,120 | 0,208 | 0,198 | 0,109 |
| átlagos r (érvényesen) | 0,538 | 0,559 | 0,698 | 0,561 | 0,568 | 0,719 |

Véletlen megengedett hozzárendelés: átlagos q = 0,305, r = 0,450. [M] Az érvényes kimenetek átlagos q-ja a hardveren KM − büntetőtagos = +0,016 [+0,013; +0,019] (a KM rosszabb), r: −0,022 [−0,027; −0,018]; az M1 szerint ez +0,008 [+0,006; +0,010]. [M]

## 3. Szerkezetes vagy egyenletes a többletveszteség?

Modell: p = w·M1 + (1−w)·egyenletes(4096). Illesztés: multinomiális likelihood maximuma, pubonként és a 86 példányra közös w-vel.

| | KM | büntetőtagos |
|---|---|---|
| w pubonként: átlag ± SE (szórás) | 0,689 ± 0,005 (0,050) | 0,765 ± 0,004 (0,033) |
| w közös, 95% bootstrap a példányokon | 0,690 [0,679; 0,701] | 0,765 [0,758; 0,772] |
| w különbség KM − büntetőtagos | pubonként −0,076 [−0,088; −0,063]; közös −0,075 [−0,087; −0,063] | |
| likelihood-nyereség az M1-hez (w = 1) képest, nat/lövés | 0,095 | 0,093 |
| háromkomponensű (M1, egyenletes érvényes, egyenletes érvénytelen) súlyok | 0,662 / 0,134 / 0,204 | 0,763 / 0,077 / 0,160 |
| LR a kétkomponensű ellen (1 szabadsági fok) | 174 (p < 10⁻⁹) | 1,1 (p = 0,29) |

Az illesztett keverék előrejelzése a közös w-val (SE a páros próbából):

| | KM mért | KM keverék | KM M1 | bünt. mért | bünt. keverék | bünt. M1 |
|---|---|---|---|---|---|---|
| P(opt) | 0,74% | 0,76% | 1,09% | 1,17% | 0,97% | 1,26% |
| érvényes arány | 57,0% | 55,8% | 66,6% | 60,1% | 60,3% | 69,2% |
| átlagos távolság | 4,439 | 4,455 | 4,305 | 4,316 | 4,326 | 4,184 |

Maradék (mért − keverék): P(opt) KM −0,02 pont (p = 0,69), büntetőtagos +0,20 pont [+0,09; +0,32] (p = 0,0009); érvényes arány KM +1,2 pont (p = 0,0002), büntetőtagos −0,2 pont (p = 0,42). [M]

Az „érvénytelen felé szivárgó” tag (a háromkomponensű modell) a büntetőtagosnál nem javít érdemben, a KM-nél javít (ez összefér az egyetlen-w keverék érvényes arányban mutatott +1,2 pontos maradékával), de nem az érvénytelen oldal felé: a többlet 40%-a jut az érvényes kimenetekre (egyenletes eloszlásnál 32%). [M] A teljes 4096 kimenetes TVD-t ez a vizsgálat nem használja, mert a lövészaj dominálja (a keverék a TVD-ben nem jobb az M1-nél); a likelihood-ot használtuk. [M]

Regiszterszintű ellenőrzés (az egyetlen w a regisztereket egyformán hígítaná). Regiszterenkénti effektív w: a regiszter-marginális (4 kód) illesztése w·M1 + (1−w)·egyenletes(¼)-re, példányokon közösen; 95% bootstrap a példányokon. TVD-többlet: hardver–keverék marginális TVD a lövészaj-alapszint (M1-ből húzott minták) fölött.

| regiszter | KM effektív w | KM TVD-többlet a keverékhez | bünt. effektív w | bünt. TVD-többlet a keverékhez |
|---|---|---|---|---|
| pair0 | 0,72 [0,69; 0,76] | 0,046 | 0,73 [0,71; 0,74] | 0,017 |
| pair1 | 0,85 [0,83; 0,87] | 0,030 | 0,80 [0,79; 0,81] | 0,012 |
| pair2 | 0,59 [0,57; 0,62] | 0,053 | 0,81 [0,80; 0,82] | 0,012 |
| pair3 | 0,50 [0,46; 0,53] | 0,053 | 0,68 [0,65; 0,70] | 0,031 |

[M] A KM-nél a regiszterek hígulása széles sávban szór (w 0,50–0,85), a büntetőtagosnál szűkebben (0,68–0,81); a keverék a KM pár-regisztereit mind a négyen rosszabbul adja vissza (TVD-többlet 0,030–0,053), mint a büntetőtagosét (0,012–0,031). Az érvénytelen kód aránya a KM-nél a keverékhez képest `pair1`-ben alacsonyabb (10,7% mért, 13,8% keverék), `pair3`-ban magasabb (15,5% mért, 14,2% keverék). A felhasználói bitek effektív w-ja nem értelmezhető hígulásként (a P(1) eltérés iránya vegyes: a KM-nél +0,06 és −0,02, a büntetőtagosnál −0,04 és +0,01 között; az illesztett w 0,25 és 1 között ugrál), ezért ezt nem közöljük; a JSON-ban megvan.

Értelmezés [É]: a mérés nem mondja meg, mi okozza a hígulást. Annyi látszik, hogy az M1-hez képest a KM-kar globális összegzői (P(opt), átlagos távolság) egy kb. 0,69-es egyenletes hígulással megegyeznek, de ez a regiszterek eltérő hígulásának átlaga; a büntetőtagosé egyenletesebb, és az optimum-csúcsa a hígulásnál is jobban megmarad. Az „egyenletes” alak kényelmi választás; a mérés (624 lövés / 4096 kimenet) ennél finomabb szerkezetet nem old fel.

## 4. Kiolvasási (SPAM) korrekció

A futás saját `spam12_zeros` / `spam12_ones` pubjaiból (2 × 512 lövés, ugyanazon a 12 fizikai qubiten) qubitenkénti 2×2 hozzárendelési mátrix, a korrekció az inverzek tenzorszorzata a körök fizikai qubit-hozzárendelése szerint. Átlagos átfordulás: 0,81% (csupa 0) és 1,86% (csupa 1); qubitenként 0–4,9%, a legnagyobbak: 72 (1→0: 4,9%), 54 (4,5%), 58 (0→1: 3,1%). A korrekció lineáris (kvázi-valószínűség, lehet negatív), ezért P(opt)-ra torzítatlan; a levágott és újranormált változat is szerepel.

| | KM | büntetőtagos |
|---|---|---|
| P(opt) nyers | 0,740% | 1,172% |
| P(opt) korrigált (kvázi) ± SE | 0,802 ± 0,077% | 1,278 ± 0,097% |
| P(opt) korrigált (levágott, újranormált) | 0,715% | 1,146% |
| korrekciós tényező (kvázi/nyers) | ×1,084 | ×1,090 |
| korrigált P(opt) / ideális (nyers / ideális) | 0,110 (0,101) | 0,180 (0,165) |
| érvényes arány nyers → korrigált (kvázi) | 57,0% → 56,6% | 60,1% → 60,2% |

| KM / büntetőtagos | nyers | korrigált (kvázi) | korrigált (levágott) |
|---|---|---|---|
| arány | 0,631 | 0,627 | 0,624 |
| páros különbség KM − bünt., pont [95% CI] | −0,43 [−0,61; −0,25] | −0,48 [−0,68; −0,28] | −0,43 [−0,61; −0,25] |

[M] A SPAM-ráták bizonytalansága (512 lövés qubitenként; parametrikus bootstrap) a korrigált arányt csak [0,619; 0,635] közé mozgatja; a példányok közötti szórás (fenti CI) ennél sokkal nagyobb. A korrekció a kiolvasás qubitenként független hibáját fedi, az áthallást és a körökön belüli kiolvasási eltéréseket nem; az M1 maga is tartalmaz SPAM-ot (a 13. futásból), ezért a korrigált értéket az ideálishoz viszonyítottuk, nem az M1-hez. [M]

## 5. Ami kirajzolódik (tárgyilagosan, okozati állítás nélkül)

- [M] A KM-kar hardver/M1 aránya (0,68) a büntetőtagosénál (0,93) kisebb, de a két kar a teljes eloszlásban közel ugyanannyit veszít az M1-hez képest (érvényes arány, átlagos távolság). A különbség az optimumhoz közeli tömegben van: a KM-é 0,71×-ére esik a P(d ≤ 1), a büntetőtagosé 0,88×-ára.
- [M] A KM többlet-eltérése a pár-regiszterekben van (különösen `pair2`, `pair3`), nem a felhasználói qubiteken, és nem az érvénytelen kód többletében (az hasonló a két karon). Az eltérés iránya: a regiszter-marginálisok az egyenletes felé mozdulnak (az `00` kód súlya csökken).
- [M] Az M1 + egyenletes keverék a KM-nél a globális P(opt)-ot és átlagos távolságot visszaadja (w ≈ 0,69), az érvényes arányt és a regiszterek hígulását nem (regiszterenkénti w 0,50–0,85); a büntetőtagosnál a regiszterek hígulása egyenletesebb (0,68–0,81), de a P(opt) a keverék fölött van.
- [M] A SPAM-korrekció mindkét karon ~8–9%-kal emel, a viszonyt nem változtatja.
- [É] A fentiek összefér azzal a képpel, hogy a KM-nél a gépi veszteség regiszter-szerkezetes (a `pair2`, `pair3` jobban hígul), és a közel-optimális tömeg nagyobb részét viszi el, a büntetőtagosnál egyenletesebb és kisebb. Hogy ezt a KM kapustruktúrája, a pár-regiszterek elrendezése vagy a hossz okozza, a mérés nem dönti el; a fizikai qubitenkénti minta nem ismétlődik a két karon.

## Korlátok

- **Utólagos, leíró elemzés.** A szempontok (regiszterek, távolság, keverék, SPAM) a megnyitott adat ismeretében, nem előre rögzítve készültek; a p-értékek és CI-k leíró jellegűek, többszörös összehasonlításra nincs korrekció.
- **Egy futás, egy nap, egy gép (ibm_kingston), egy méret, egy mélység (r = 4).** A karok elrendezése eltér (más logikai–fizikai hozzárendelés), ezért a „qubit” és a „szerep” hatása nem választható szét.
- A példányonkénti eloszlás 624 lövésből áll 4096 kimeneten: a finom szerkezet nem látszik, a teljes TVD nagyrészt lövészaj (alapszint megadva). A regiszter- és távolság-szintű összevonások pontosabbak.
- A „többlet” mindig az M1-hez viszonyított; az M1 maga is közelítés (13. futás kalibrációja és SPAM-ja), így a hardver–M1 eltérés az M1 hibáját és a gép napi eltérését együtt tartalmazza.
- Az egyenletes keverék és az érvényes/érvénytelen-egyenletes komponensek kényelmi alakok; más széles eloszlás ugyanilyen jól illeszkedhet.
- A kiolvasási korrekció csak a qubitenként független, a SPAM-pubokban mért hibát fedi (512 lövés/qubit).
- A fizikai qubitenkénti kép 12 pontra épül.
