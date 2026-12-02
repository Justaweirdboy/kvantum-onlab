# D2D példánynehézség: elutasítási költség és csatornaaszimmetria söprése (hullam2/nehezseg)

Gépidő nélküli, ideális szimulációs vizsgálat (hardver, felhő, hitelesítő adat nem érintett). Minden szám a `nehezseg/` mappa szkriptjeiből és JSON-jaiból származik; a teljes táblák a `tablak.md`-ben vannak, a nyers sorok a `sweep_*.json`-okban.

## Röviden

- **A spin-1 (Blume–Emery–Griffiths) leképezés pontos**: 24 példányon (p = 3–7, aszimmetria-skála λ = 0 / 0,5 / 1, többféle γ) a legnagyobb eltérés az `all_costs`-tól 5,7·10⁻¹⁴. Pontos alak: J = K = (B⁰+B¹)/4, aszimmetria A = (B⁰−B¹)/4, kristálytér Δ_k = γ_k. A J = K egyenlőség a D2D-költség sajátossága: a két csatolás nem független.
- **Nincs fázisátmenet-szerű nehézségi csúcs p ≤ 8-ig.** Az elutasított párok aránya a γ-skála mentén folytonosan, kb. egy dekádon át nő (x ≈ 0,9-től 0,1-ig). Az egyensúlyok száma, az 1-opt, az SA és a LR-QAOA P(opt)-ja és a spektrális rés ezen nem ugrik. Ítéletem: **átmenet (crossover), nem fázisátmenet**; 60 példány/pont és p ≤ 8 mellett ennél erősebb állítás nem védhető.
- **A söprésnek van szerkezete, csak nem csúcs:**
  - **Páros p (6, 8):** az elutasítás megjelenése *könnyíti* a feladatot az 1-optnak (medence +7…+10 pont x = 0,4–0,6-nál, szigorú minimumok ×0,5–0,8) és a QAOA-nak is (P(opt) r = 12-n széles maximummal x ≈ 0,4–0,5-nél, 1,6–2,2-szer az elutasítás nélküli értéknél).
  - **Páratlan p (5, 7):** az 1-optnak *nehezebb* (szigorú minimumok ×1,8–4, medence −5…−13 pont), a QAOA-nak továbbra is könnyebb (+3…+6 pont). A QAOA/1-opt arány ezért p = 5-ön 0,52-ről 0,92-re, p = 7-en 0,26-ról 0,55–0,58-ra nő; a QAOA így sem előzi meg az 1-optot P(opt)-ban.
  - A páros/páratlan eltérés okát nem vizsgáltam [hipotézis, nem tesztelt: a páratlan p-nél a két csatorna kiegyensúlyozása nem lehet tökéletes].
- **Az ajánlott új család** (`nehezseg_gen.py`, 150 példány a `peldanykeszlet/`-ben): közös γ, amelyet példányonként arra kalibrálunk, hogy az optimum pontosan T(p) = 1, 2, 2, 3, 4 párt utasítson el (p = 4, 6, 8, 10, 12). Ezeken a nem-orákulumos triviális alapvonalak p ≥ 6-on ≤ 0,3%, az 1-opt medencéje p = 6 / 8 / 12-n 10,3 / 5,1 / 1,8%, a LR-QAOA r = 12 ideális P(opt)-ja 10,1 / 3,3 / 0,19%. **p = 4-en ez a család nem erős** (SA 99,5%, triviális max 6,25%): a 12 qubites hardveres méret erre a célra nem alkalmas.
- **A kalibrált közös γ lényegesen nehezebb példányokat ad, mint a heterogén γ_k** közel azonos elutasítás-számnál (p = 8, 2 pár vs x = 0,3 ≈ 2,8 pár: 1-opt medence 6,0% vs 23,9%, QAOA r = 12 4,0% vs 9,4%).

## 1. A leképezés

s_k ∈ {+1, −1, 0} ↔ 1. csatorna, 2. csatorna, elutasítás. B^j_kl = β[k,l,j] + β[l,k,j] (a két irány együtt). Projektorokkal P± = (s² ± s)/2, P⁰ = 1 − s²: a {k,l} pár költsége B⁰ P⁺_k P⁺_l + B¹ P⁻_k P⁻_l, ebből

H(s) = Σ_{k<l} [ J_kl s_k s_l + K_kl s_k² s_l² + A_kl (s_k² s_l + s_k s_l²) ] + Σ_k Δ_k (1 − s_k²)

| tag | együttható |
|---|---|
| bilineáris | J_kl = (B⁰_kl + B¹_kl) / 4 |
| bikvadratikus | K_kl = (B⁰_kl + B¹_kl) / 4 = J_kl |
| csatorna-aszimmetria | A_kl = (B⁰_kl − B¹_kl) / 4, az (s_k² s_l + s_k s_l²) tagon |
| kristálytér | Δ_k = γ_k (az elutasítás költsége; a tag −γ_k s_k² + állandó) |
| lineáris tér | nincs (h_k = 0) |

- Az aszimmetria nem helyi tér, hanem párcsatolás. A = 0 (λ = 0) esetén a csatornacsere (s → −s) szimmetria, és az optimum legalább 2-szeresen degenerált.
- Az aszimmetria skálája: B^j → B̄ + λ (B^j − B̄), B̄ = (B⁰+B¹)/2; λ = 1 az eredeti, λ = 0 csatornaszimmetrikus. λ ≤ 1 mellett az együtthatók nemnegatívak.
- **Ellenőrzés** (`beg_map.py`, `lekepezes_ellenorzes.json`): 24 példány, 27–2187 állapot, max |BEG − all_costs| = 5,7·10⁻¹⁴, max |J − K| = 0; a nyers `D.assign_cost` 30 véletlen állapoton is 0,0 eltérést ad.

## 2. A söprés felépítése

- **Tengelyek.**
  - γ: x = γ / Ī, ahol γ_k = x · Ī · G_k/20, G_k az eredeti [10, 30] egészek, Ī a példány átlagos összesített interferenciája (I_k = Σ_l csatornaátlag(B^j_kl), a `greedy_assign` „tot”-ja). A p-vel normálás azért kell, mert az átmenet p-vel tolódik. A projekt alap γ-ja x = 0,73 / 0,58 / 0,48 / 0,40 / 0,33 p = 4…8-ra (T0), vagyis p = 4-en az átmenetben, p ≥ 6-on mélyen az elutasítási tartományban van.
  - Aszimmetria: λ ∈ {0, 0,5, 1}.
  - p = 4–8, x: 12 érték 0,08–1,3.
- **Párosítás.** A β mag-onként rögzített (a `make_instance_v2`-ből, változatlanul), csak γ és λ változik, így a pontok közti különbségek párosított különbségek.
- **Példányszám: 60 / pont** (a kért 20 helyett; az első, 20 példányos futás pontbecslései ugyanabba az irányba mutattak, de a CI-k túl szélesek voltak). Magok: 5000–5059; SA-hangolás: 4000–4019; a példánykészlet: 100000 + 10000·p-től. A feladat javasolta 3000-es kezdés a `d2d_scale` 3000–3009 rámpaválasztó magjaival ütközne (a teszthalmaza 2000–2029, a v3 1000–1064), ezért 4000-től és 5000-től indultam.
- **Egyezés.** Mindenhol 1e-9 tolerancia (a nem egész β/γ miatt); az 1-opt a `d2d_scale.ls_table` szigorú javítási szabályával fut.
- **1-opt minimumok.** Két számot adok: „gyenge” (a projekt szabálya; az egyenlő költségű szomszédokból álló platók minden állapota minimum) és „szigorú” (minden szomszéd szigorúan drágább). A kalibrált közös γ-nál sok az egyenlőség, ott csak a szigorú szám a tiszta mérőszám. A kiosztás pontos potenciáljáték, ezért a szigorú minimumok a tiszta Nash-egyensúlyok.
- **SA.** Rögzített keret: 250 kiértékelés / futás (1 kezdő + 249 lépés), siker = a futás bármely meglátogatott állapota optimum; P(opt) / futás. A hőmérséklet T = f₀·S → f₁·S geometrikusan, S = a véletlen egylépéses költségváltozások átlagos nagysága, (f₀, f₁) p-nként külön magokon hangolva (`sa_cfg.json`). A régi 20 × 3000 lépéses SA nem alkalmas: mindent megold.
- **LR-QAOA.** A projekt rögzített rámpája (r = 4, 8, 12: (Δγ, Δβ) = (2,14; 0,22), (2,42; 0,185), (2,37; 0,175), a `results_scale/scale_m2.json`-ból), `d2d_scale.Sim`, ideális. A P(opt) mellett: **medencetömeg** h_r = az r-rétegű QAOA-minta valószínűsége, hogy a legjobb javításos 1-opt az optimumba jut (a QAOA + 1-opt hibrid sikere). A jelzett arányok h_r / (az optimum medencéje egyenletes kezdésből).
- **Triviális alapvonalak (egzakt):** egyenletes (n_opt / 3^p); elutasítás nélküli tipp; „p−1 véletlen elutasítás nélküli + 1 legjobb válasz” (a válaszadó párra átlagolva, döntetlen egyenletes); **elutasítás-tudatos** szabály (elutasít, ha γ_k < I_k/2, a többi véletlen csatorna); és egy **orákulumos** változat (ismeri az optimumbeli elutasítások számát, a legnagyobb I_k/γ_k párokat utasítja el). A „triv. max” az első négyből a legnagyobb (nem-orákulumos); az orákulumos külön oszlop.
- **Spektrális rés** (`nz_gap.py`): H(s) = (1−s) H_M + s H_C az érvényes (one-hot) altérben (3^p állapot), H_M = −Σ_regiszter Σ_él (XX+YY) (regiszterenként −2(J−I) a háromszögön, alapállapot: az egyenletes, regiszterenként −4), H_C = költség / `scale_of` (a QAOA normálása). Rés: s ≤ 0,9-en E₁−E₀; s ≥ 0,9-en E_n−E_{n−1} (n = az optimumok száma, így a degenerált optimum nem ad hamis nullát); λ = 0-nál a csatornacsere-szimmetrikus szektorban. Durva s-rács + finomítás, ritka `eigsh` / részleges `eigh`; p = 4–6: 20 példány, p = 7: 10 példány, 7 x-pont.

### Rampa-kontroll

A `scale_of` a γ-t is tartalmazza, ezért a rögzített rámpa effektív szöge x-szel változik. Kontrollként p = 5, r = 8 mellett három x-nél 10 külön példányon újraválasztottam a rámpát (`select_local_recentre`, ugyanaz a szabály):

{{T7}}

A rámpa elhangolódása legfeljebb 2,4 pontot visz el (a legnagyobb x-nél), a QAOA x-függésének kb. kétszeres változásához képest ez kicsi. A fő táblák a rögzített rámpát használják.

## 3. Söprési eredmények (λ = 1)

Az ábra: `abra_sopres.png` (p = 4–8, mind a hat mutató), `abra_modszerek.png` (módszerek és alapvonalak), `abra_aszimmetria.png`, `abra_res.png`.

![söprés](abra_sopres.png)

{{T1_6}}

{{T1_8}}

(A többi p: `tablak.md`, T1.4–T1.7. Az „opt. elutasít” azon példányok aránya, amelyeken az optimum minden változata elutasít legalább egy párt.)

### Párosított különbségek az elutasítás nélküli (x = 1,3) referenciához

Pontok, ha nincs másként jelölve; átlag [95% bootstrap CI], 60 példány.

{{T3}}

### QAOA és a lokális keresés

Arányok (átlagok hányadosa): q12 / 1-opt = a LR-QAOA r = 12 P(opt)-ja per az 1-opt egyenletes kezdésű P(opt)-ja; a hibrid arány a medencetömeg per az 1-opt P(opt).

{{T4}}

- A LR-QAOA az 1-optot P(opt)-ban egyik pontban sem előzi meg (a legnagyobb arány 1,00, p = 4, x = 1,0), az SA-t még kevésbé (q12/SA 0,10–0,38).
- A hibrid (QAOA-minta + 1-opt) 1,1–1,4-szer annyi optimumot talál, mint az egyenletes kezdésű 1-opt, r = 12-n, szinte x-től függetlenül; r = 4-nél ≈ 1,0. A kutatási irányok jegyzete az `exp6_hardness.log`-ból hasonló 1,13–1,40-et idéz; a naplót nem nyitottam meg.
- Az arány szerkezete (a QAOA–1-opt rés szűkülése) páratlan p-nél a legerősebb, lásd fent.

### Az aszimmetria skálája

{{T2}}

λ = 0-nál az optimum 2-szeresen degenerált (a csatornacsere), ezért minden P(opt) magasabb. λ = 0,5 a legnehezebb (a szimmetriatörés a degeneráltságot megszünteti, de a tájkép kevésbé tagolt, mint λ = 1-nél). A hatás mérsékelt, és minden λ-nál ugyanaz az x-függés; a csatorna-aszimmetria nem hoz létre külön nehézségi csúcsot. (`abra_aszimmetria.png`)

## 4. A spektrális rés

{{T6}}

(λ-függés és Spearman-korrelációk: `tablak.md`, T6b, T6c.)

- **A legkisebb rés a pálya végén van** (s ≈ 0,96–0,99), a klasszikus költségrés/scale 0,7–0,9-szerese (x ≥ 0,2; kivétel p = 7, x = 0,2: 0,49). A belső rés (s ≤ 0,9) 0,25–0,48, a középső (s ∈ [0,2; 0,8]) mediánja 0,77–1,03: p ≤ 7-en a mediánokban **nincs szűk, elkerült keresztezés** a lineáris úton. A rés tehát lényegében a legjobb és a második legjobb kiosztás költségkülönbsége / scale, és p-vel szűkül (x = 1,3: 0,050 / 0,032 / 0,034 p = 4 / 5 / 6-on; p = 7, x = 1,0: 0,031).
- **Az elutasítás megjelenésénél (x ≈ 0,8–0,9) a rés nem szűkül**: p = 6-on 0,047 → 0,039 (x = 0,8 → 1,0) folytonos, kis csökkenés.
- **Nagyon mély elutasításnál (x = 0,08)** a rés az 1/4–1/5-ére esik (0,005–0,009): a két megtartott pár a két csatornán költségmentesen ül, sok közel egyenlő költségű kiosztással.
- A rés és a nehézség kapcsolata gyenge: a gap_min Spearman-korrelációja a q12-vel +0,30…+0,54, az 1-opt medencéjével −0,06…+0,19, az SA-val −0,29…+0,02, a szigorú minimumok számával −0,37…−0,09 (p = 4–6, minden x együtt, 240 pont).

## 5. Kvantilises változat

- **Szó szerinti kvantilis** (közös γ = az I_k összesített interferenciák q-kvantilise, q = 0,1…0,9): minden p-re és q-ra **0% elutasítás**: az összesített interferencia (a teljes kitettség) a véletlen csatornaválasztás várható értékének kétszerese, ezért a kvantilisei messze az elutasítási tartomány fölött vannak (T5a, `tablak.md`).
- **Kalibrált kvantilis:** a közös γ-t úgy állítottam, hogy az optimum a cél számú párt utasítsa el. Pontosan: az E_r (legolcsóbb interferencia r elutasítással) alsó konvex burkának megfelelő csúcsához tartozó γ-szakasz közepe, tehát a γ a mért elutasítási arányra van kalibrálva, nem a kvantilisre. A kvantilis-rang ebben a skálában nem informatív (a γ kisebb minden I_k-nál), ezért x_ekv = γ/Ī-t adok.
- Cél (db) = max(1, kerekítés(f·p)), legfeljebb p − 2; f = 0,1…0,5.

{{T5b}}

- p = 4-en 2 elutasított pár (a p − 2 plafon) triviális: a két megtartott pár külön csatornán 0 költséggel ül, az optimum 12-szeresen degenerált, 100% medence. Ezért a generátor T(p)-ben legfeljebb p − 3-at használ.
- **Közel azonos elutasítás-számnál a kalibrált közös γ sokkal nehezebb a heterogén γ_k-nál** (p = 8, 2 pár vs a heterogén x = 0,3, átlag 2,8 pár): medence 6,0% (vs 23,9%), szigorú minimumok 160 (vs 17), SA 27,5% (vs 49,9%), QAOA r = 12 4,0% (vs 9,4%). [Hipotézis, nem tesztelt: közös γ mellett az elutasított pár cseréje költségsemleges, és egylépéses mozgással nem járható, mert a közbülső állapot γ-nyi gátat jelent.]

## 6. Ítélet a nehézségi csúcsról

| kérdés | válasz (p ≤ 8, 60 példány/pont) |
|---|---|
| Van-e fázisátmenet-szerű csúcs? | Nincs. Folytonos átmenet x ≈ 0,9 → 0,1 között. |
| Ahol az elutasítás 0-ról nőni kezd (x ≈ 0,8–0,9): nő-e az egyensúlyok száma? | Páros p (6, 8): enyhén csökken (log-különbség −0,2…−0,4 x = 0,8-nál; p = 4: 0); páratlan p: nő (+0,3…+0,5). Nincs ugrás. |
| Csökken-e az 1-opt és az SA sikere? | Páros p: az 1-opt sikere nő; páratlan p: csökken. Az SA mindkét esetben mérsékelten csökken (−3…−6 pont x = 0,8-nál; egyes pontokban a CI tartalmazza a 0-t). |
| Szűkül-e a rés? | Nem; a rés a klasszikus költségréssel együtt mozog, és x = 0,08 alatt szűkül a degeneráltság miatt. |
| Hol nyílik/szűkül a QAOA–lokális keresés különbség? | Páratlan p-n szűkül az elutasítás-gazdag tartományban (q12/1-opt 0,52 → 0,92 p = 5-ön; 0,26 → 0,57 p = 7-en). Páros p-n nincs rendszeres változás. A QAOA sehol sem előzi meg az 1-optot. |
| Nehéz-e az elutasítás nélküli oldal? | Páros p-n igen: az 1-opt medencéje p = 8-on 24% (x = 0,3) → 11% (x = 1,3), a QAOA 9,4 → 4,7%. A legnehezebb pont tehát az elutasítás megszűnésénél van, nem az elutasítás megjelenésénél. |

Nem magyarázott maradék: p = 7-en és 8-on x = 0,2-nél a szigorú minimumok mediánja kiugrik (29 / 54 a szomszédos pontok 12–19-éhez képest), 60 példánnyal is. Lehet két elutasítás-szám közti verseny, nem vizsgáltam. A „csúcs” szó ezt a keskeny kiugrást sem fedi: egyetlen x-pont, p-ként más viselkedéssel.

## 7. Új példánycsalád ajánlása

**Melyik tartomány ad olyan példányokat, ahol (a) az elutasítás számít, (b) a triviális alapvonalak gyengék, (c) az 1-opt nem triviális, (d) a méret szimulálható?**

- **Heterogén γ_k, p = 6–8:** x ≈ 0,2–0,4. Az optimum minden példányon elutasít, p = 8-on az optimum a párok 27–49%-át utasítja el; triviális alapvonal ≈ 0 (p = 6: 0,2–0,4%; p = 8: 0,0%), az 1-opt medencéje 14–32%, QAOA r = 12 6,5–23%. Ez egyszerű, de az 1-opt még elég erős.
- **Kalibrált közös γ (ajánlott):** az elutasítás-szám pontosan megadható, a példányok nehezebbek, a méret p = 12-ig szimulálható (a `d2d_scale.Sim` 3^12 amplitúdón fut, ez a készlet 30 példányára r = 4, 8, 12 rétegre néhány perc).
- **Nem ajánlott:** p = 4 (12 qubit): az elutasítás ott x < 0,3-nál számít, de az SA 99,5%, az elutasítás-tudatos triviális alapvonal és a „p−1 véletlen + 1 legjobb válasz” együtt legfeljebb 6,25%. Az első hardveres méretnek p = 6 (18 qubit) javasolható: triviális max 0,27%, orákulumos 3,1%, QAOA r = 12 10,1%, 1-opt 10,3%. Hogy a hardver ezen a méreten mit ad, nem tudom: hardvert nem hívtam, a CZ-számot nem számoltam (a p = 4-es 393 CZ-hez képest nagyságrendileg másfélszeres [becslés, nem számolt]).

### A példánykészlet (`peldanykeszlet/`)

- `nehezseg_gen.py`: önálló (numpy), determinisztikus. A β a `make_instance_v2`-vel bitre egyezik (az önteszt 4 mérettel ellenőrzi). `generate(p, index)`.
- **Szűrő** (jelöltek a seedek növekvő sorrendjében, 100000 + 10000·p-től): (F1) az optimum legfeljebb 2-szeresen degenerált és minden optimum pontosan T(p) párt utasít el; (F2) elutasítás nélküli tipp = 0, „p−1 véletlen + 1 legjobb válasz” ≤ 10%, az elutasítás-tudatos szabály ≤ 5%; (F3) legalább 3 szigorú 1-opt minimum és az optimum medencéje egyenletes kezdésből ≤ 50%.
- **Elfogadási arány** (T8): p = 4: 30/49, 6: 30/38, 8: 30/32, 10: 30/41, 12: 30/39. A szűrő tehát enyhe; a nehézséget nem a szűrő, hanem a kalibrált közös γ adja.
- Formátum: egy JSON példányonként (`d2d_pNN_iMM.json`): p, m, qubits, β[k][l][j], γ, optimum, n_optimal, optimal_assignments (legfeljebb 20; a kódolás: 0..m−1 csatorna, m = elutasított), rejected_in_optimum, generator (modul, seed, index, célszám, közös γ), difficulty (elutasított arány, gyenge/szigorú minimumok, medencék, SA, LR-QAOA P(opt) és medencetömeg r = 4, 8, 12, alapvonalak). Az `index.json` az összes példány mutatóit tartalmazza.
- **Független ellenőrzés** (`verify_set.py`, `keszlet_ellenorzes.json`): mind a 150 példányon 0 hiba: a tárolt optimum és kiosztásai a projekt `assign_cost`-jával 0,0 eltérés; az optimum és a degeneráltság nyers `all_costs`-szal egyezik (p = 12-ig); az elutasítás-szám egyezik; a β a `make_instance_v2`-vel 0,0 eltérés; újragenerálás a seedből azonos; a `generate(p, index)` az első és utolsó példányon a fájlok sorrendjét adja.

{{T8}}

(Az „elutasított pár” és az alapvonalak a T8 szerint. Az uniform oszlop 1/3^p. A „triv. max” az egyes példányokon vett legnagyobb nem-orákulumos alapvonal maximuma a 30 közül.)

- p = 6–12-n a LR-QAOA ideális P(opt)-ja 10,1% → 0,19% (r = 12), az egyenletes 1/3^p-nél 74-szer (p = 6) … 1000-szer (p = 12) nagyobb. Az 1-opt medencéje 10,3% → 1,8%, vagyis a QAOA–1-opt arány p-vel romlik (≈ 1,0 → 0,1), a hibrid / 1-opt viszont 1,2–1,5 marad.
- Az SA p = 12-n is 5,5% / futás (250 kiértékelés), vagyis a család mérete és nehézsége mellett a klasszikus alapvonal nem triviális.

## 8. Korlátok

- Csak ideális szimuláció, egy rögzített rámpa (a projekt p = 4-en, alap γ-n választott rámpája); az újraválasztás hatását csak p = 5, r = 8 mellett mértem. r ≤ 12.
- A söprés p ≤ 8, 60 példány/pont; a rés p ≤ 7 (p = 7: 10 példány, 7 x-pont), λ-metszetek p ≤ 6. A p = 9–12 csak a generált készleten szerepel.
- A páros/páratlan p szerkezet és a x = 0,2-nél látott kiugrás magyarázat nélküli; kis p-n kis példányszám mellett (60) is előfordulhat, hogy a CI-k alulbecsülik a példányosztály-szórást (rögzített példányok, párosított bootstrap).
- A P(opt) „bármely optimum” a degenerált (λ = 0, p = 4) esetekben; a degeneráltság hatása a λ-táblában látszik.
- SA: egy keret (250) és az SA-hangolás a söprés tengelyén kívül választott magokon, x ∈ {0,2…0,8}, λ = 1-re; a kalibrált családra külön hangolva (p-nként 12 példány).
- A „triviális alapvonal” a nem-orákulumos négy; az orákulumos (az elutasítás-szám ismerete) p = 4-en 12%, p = 6-on 3,1%: erős, ha valaki tudja az elutasítások számát.
- A rés normálása (cost / `scale_of`) függ a γ-tól; abszolút értékei nem hasonlíthatók a más normálású irodalmi értékekhez. A gap_min lényegében a klasszikus költségrés, nem a „kvantum-elkerült keresztezés” mértéke.
- Az 1-opt minimum-számok gyenge/szigorú különbsége nagy a kalibrált családban; a táblák a szigorút használják.
- Nem hívtam hardvert vagy kvantumplatformot, nem nyúltam hitelesítő adathoz, nem commitoltam; meglévő projektfájlt nem módosítottam.
- Erőforrás: 2 szál (OMP_NUM_THREADS = 2), alacsony prioritás; a teljes söprés + készlet + rés kb. 1–1,5 óra falióra (az újrafuttatásokkal együtt), a 3 órás keretnél jóval kevesebb, ezért semmit nem hagytam el a kért p = 4–8 söprésből. Elhagytam: λ > 1, p > 8 söprés, a rés p = 7-re teljes rácson, a rámpa újraválasztása a teljes rácson.

## 9. Fájlok

| fájl | tartalom |
|---|---|
| `beg_map.py`, `lekepezes_ellenorzes.json` | leképezés és ellenőrzés |
| `nz_common.py` | közös mérőeszközök (példányok, alapvonalak, 1-opt, SA, QAOA-mutatók) |
| `nz_prescan.py`, `prescan.json` | elő-szkennelés (az x-rács kitűzése) |
| `nz_sweep.py` | söprés (tune, main, quant, ramp); `sweep_main.json`, `sweep_quant.json`, `ramp_kontroll.json`, `sa_cfg.json`, `sweep.log` |
| `nz_gap.py`, `nz_gap_run.py`, `sweep_gap.json` | spektrális rés |
| `nz_report.py`, `tablak.md`, `stats.json`, `abra_*.png` | táblák, ábrák |
| `nehezseg_gen.py`, `build_set.py`, `verify_set.py` | generátor, készlet építése, független ellenőrzés |
| `peldanykeszlet/` | 150 példány + `index.json`; `keszlet_ellenorzes.json` |
| `sweep_main_20.json` stb. | az első, 20 példányos futás (ellenőrzéshez) |
