# A D2D-feladat valódi nehézsége és a kvantumos út költsége (2026-11-29)

Csak klasszikus számolás és ideális szimuláció. Hardverre semmi nem ment, kvantumplatformot nem hívtam. Az előre rögzített terv a `terv.md`, és azt is rögzíti, mit láttam már a megírásakor. A teljes táblák a `tablak.md`-ben vannak (az `nk_report.py` generálja). A nyers adatok:
- `ilp_results.json`
- `heur_results.json`
- `qaoa_hard.json`
- `ablak.json`
- `hardx_instances.json`

## Röviden

- **A heurisztikák mindenhol megtalálják az igazolt optimumot.**
  - Mind a 264 igazolt példányon:
    - v2: 110, p = 6–40;
    - nehéz család: 120, p = 6–12;
    - kiterjesztés: 34, p = 14–20.
  - 10⁶ kiértékelésen belül (újraindításokkal) a tabu minden példányon kb. 100%-os valószínűséggel találja meg az optimumot. Az SA legalább 44%-kal, az 1-opt legalább 59%-kal; a legnehezebb példány a v2 p = 40, mag 2003.
  - Egyik heurisztika sem adott sehol az igazolt optimumnál kisebb értéket, és az A és a B modell optimuma mind a 198 közös példányon egyezik.
  - A tabu TTS₉₉-e a v2 p = 40-en (120 qubit) medián 45 000 kiértékelés.
- **Az egzakt megoldó határa a felíráson múlik.**
  - **Alap linearizáció** (HiGHS, 5000 csomópontos keret): elfogy a v2-n p = 24-nél (72 qubit), a nehéz kiterjesztésen p = 16-nál (48 qubit).
    - A határ keretfüggő: a csomópontszám a v2-n kb. 5 páronként tízszereződik.
    - A korábbi 120 s-os próba p = 24-et medián 10 504 csomóponttal még igazolta.
  - **2(p − 1) globális klikkvágással:**
    - a v2-n p = 40-ig minden példányon igazol, 5000 csomóponton belül is (medián ≤ 1100);
    - a nehéz kiterjesztésen p = 20-nál (60 qubit) fogy el, 5000-es és 10 000-es kerettel is.
  - **A vágás hatása családfüggő.** A v2-n drámai (72 → > 120 qubit). A nehéz családon csak néhányszoros csomópont-megtakarítás (p = 14: 601 vs 3 460), és a határ csak 4 párral tolódik.
- **A döntő mennyiség:** az a p, ahol az egzakt megoldó elfogy, de a heurisztika még igazolhatóan optimális.
  - Alap ILP-vel, 5000 csomópontos kerettel: **p = 24 (v2, 72 qubit)**, illetve **p = 16 (nehéz, 48 qubit)**. Itt a heurisztika 10/10 példányon az erősített ILP által igazolt optimumot adja.
  - Az erősített ILP-vel: a v2-n **p > 40 (> 120 qubit)**, a nehéz családon **p = 20 (60 qubit)**.
  - A távoli jelentés mércéje szerint (> 100 qubit) a v2 a belátható gépméretekig klasszikusan könnyű.
  - A nehéz családon 60 qubittől nincs teljes igazolás: p = 20-on 4/10, p ≥ 24-en 0. A heurisztikák ott egyetértenek, és sosem rosszabbak az ILP-incumbensnél. A legjobb alsó korláttól viszont rés marad: p = 20-on 3,7%, p ≥ 24-en 8–10% (medián).
- **w\*:** az a lövésár kiértékelésben, amely alatt a KM QAOA TTS₉₉-e az 1-opt újraindításoké alatt van. Ideális szimulációban, a nehéz családon, p = 4–12, medián:
  - r = 3: −1,7 … 3,1;
  - r = 4: −1,5 … 4,7;
  - r = 12: 4 … 33.
  - p ≥ 10-en r = 3–4 mellett negatív: a KM ingyenes lövéssel is veszít.
  - A hibrid (QAOA-minta + 1-opt) w\*-ja 4–101. Ez nagyrészt a rövidebb lejtmenetből jön, nem medence-dúsításból.
  - A tabuval szemben a hibrid w\*-ja minden pontban negatív, egy kivétellel: p = 6, r = 12 (0,1).
- **A valódi lövésár kb. 4 600–6 800 kiértékelés (p = 4–12):** 0,3 ms/lövés a vektoros kód kb. 50–70 ns/kiértékelésével szemben. A lassú, tiszta Python projektkóddal szemben 9–88.
  - A rés a legjobb ideális esetben (hibrid, r = 12, p = 12) is kb. 70×.
  - A gépen futtatható r = 3-on a hibridnél kb. 300×, a sima KM-nél p ≥ 10-en w\* < 0.
- **A munkaterv konstruktív referenciái gyengék.**
  - A projekt mohója és a súlyozott (adaptált) DSatur p ≥ 10-től egyetlen példányon sem optimális; a medián 7–26%-kal drágább.
  - A megbánás-alapú DSatur-változat 3–12%-kal, 1-opt után 1–5%-kal drágább.
  - Ezért a QAOA klasszikus mércéje a tabu/SA és az ILP, nem a mohó (T2b).
- **Grover-mérce:** azonos körszámon a KM P(opt)-ja p ≤ 10-ig a strukturálatlan keresés 13–50%-a, a legjobb r' ≤ r körszámú Groverhez mérve. Csak p = 12, r = 12-n lépi át (1,2×).
- **[Spekulatív] 1 ms.**
  - Egy CPU-magon a vektoros numpy 1-opt p ≤ 16-ig 16–256 indítást fut le. A siker valószínűsége 1 ms alatt 36–100%.
  - QPU-ból legfeljebb kb. 3 lövés fér bele, elszámolt idő szerint, sor, fordítás és jobköltség nélkül. r = 3-on, p ≥ 6-on ez ideálisan is ≤ 5% siker.
  - Az NR sidelinkben a választásra szánt idő T_proc,1 ≈ 2–3 ms [forrással]. Az „1 ms-os döntési ablak” maga [nem ellenőrzött].

## Keretmondat a beszámolóba

> A D2D-csatornakiosztás a vizsgált tartományban klasszikusan könnyű. Tabukeresés legfeljebb 10⁶ költségkiértékeléssel mind a 264 egzaktul igazolt példány optimumát megtalálja. Ez a szűretlen családon 120 qubitig igazolt, ahol nagy méreten a párok 67–79%-a elutasított; a kalibrált nehéz családon 54 qubitig teljesen, 60 qubiten 4/10 példányon.
> Az egzakt igazolás a felíráson is múlik. A naiv linearizált ILP a szűretlen családon 5000 csomóponttal 72 qubitnál elfogy, egyetlen vágáscsaláddal viszont 120 qubitig igazol. A kalibrált nehéz családon a vágás is csak 60 qubitig igazol, de a heurisztikák ott is egybehangzóak.
> A kényszermegőrző QAOA ideális szimulációban is csak akkor előzné meg az 1-opt újraindításokat, ha egy lövés legfeljebb kb. 35 költségkiértékelésbe kerülne (hibrid utófeldolgozással kb. 100-ba). A valódi ár kb. 5 000 kiértékelés.
> A különbség tehát legalább két nagyságrend. A gépen futtatható r = 3-on a sima KM w\*-ja p ≥ 10-en negatív, azaz ingyenes lövéssel is veszítene.
> A rögzített rámpájú KM QAOA tehát ideális szimulációban (r ≤ 12, legfeljebb 36 qubit, egy példánycsalád) sem a megoldás megtalálásában, sem a költségben nem versenyképes. Ha valahol hozhat valamit, az legfeljebb a felírás (a párhuzamos híd-elemzés tárgya).

## 1. ILP mint nehézségi mérce

**Beállítás.**
- `scipy.optimize.milp` (HiGHS, scipy 1.18.1), mip_rel_gap = 0.
- **A** = alap linearizáció: x one-hot, y ≥ x + x − 1.
- **B** = A + 2(p − 1) globális klikkvágás: Σ y_j ≥ q·Σ x_j − q(q+1)/2.
- **A költségkeret csomópontszám:** A-nál 5000, B-nél 10 000. Az időplafon csak biztonsági.
- **Egyszálú futás.** A CPU/falióra arány B-nél 0,43–0,69 (medián). A gép a futás alatt a testvérsessionök miatt kb. 100%-on terhelt volt (`load_start`). **A futásidőket ezért nem értelmezem, csak a csomópontszámot.**

### T1. Az egzakt megoldó határa

| család | p (qubit) | A igazolt | A csomópont, medián | B igazolt | B csomópont, medián [max] | LP 3szög+glob / opt | elutasított hányad |
|---|---|---|---|---|---|---|---|
| v2 | 12 (36) | 10/10 | 104 | 10/10 | 6 [19] | 0,96 | 0,48 |
| v2 | 18 (54) | 9/10 | 1 722 | 10/10 | 35 [117] | 0,96 | 0,61 |
| v2 | 21 (63) | 8/10 | 2 768 | 10/10 | 33 [53] | 0,96 | 0,64 |
| v2 | **24 (72)** | **3/10** | 5 000 (korlát) | 10/10 | 93 [644] | 0,96 | 0,67 |
| v2 | 30 (90) | 0/3 | 5 000 (korlát) | 10/10 | 150 [477] | 0,96 | 0,73 |
| v2 | 36 (108) | – | – | 10/10 | 1 088 [3 125] | 0,95 | 0,76 |
| v2 | 40 (120) | – | – | 10/10 | 514 [810] | 0,96 | 0,79 |
| nehéz | 12 (36) | 30/30 | 924 | 30/30 | 168 [403] | 0,91 | 0,33 |
| hardx | 14 (42) | 8/10 | 3 460 | 10/10 | 601 [905] | 0,92 | 0,29 |
| hardx | **16 (48)** | **0/10** | 5 000 (korlát) | 10/10 | 2 074 [3 452] | 0,91 | 0,31 |
| hardx | 18 (54) | 0/3 | 5 000 (korlát) | 10/10 | 3 886 [5 594] | 0,91 | 0,28 |
| hardx | **20 (60)** | – | – | **4/10** | 10 000 (korlát) | 0,91 | 0,30 |
| hardx | 24–40 (72–120) | – | – | 0/3 (p = 24), utána nem fut | 10 000 (korlát) | (0,91–0,92)* | – |

\* nem igazolt: a legjobb alsó korlát / legjobb ismert érték. A kimaradt kisebb méretek mind igazoltak, ezek a `tablak.md` T1-ben vannak.

- **A naiv LP-korlát mindenhol 0** (x = ½ a két csatornán).
  - A globális klikkvágás egymaga az optimum 81–97%-át adja.
  - Háromszögvágással együtt 91–100%-ot.
  - Ezt a korlátot a HiGHS gyökérvágásai nem találják meg: a gyökér duális korlátja a pilotban 44–106 volt, a 122–608-as optimumokhoz képest.
- **A nehézség a családon múlik.** A v2-ben a γ ∈ [10, 30] rögzített, az interferencia viszont p-vel nő. Ezért az optimum elutasított hányada 0,20-ról 0,79-re nő, és a feladat nagy p-n egyre inkább „kit utasítsunk el” típusú.
  - A hardx a T(p) ≈ 0,3p elutasításra kalibrált. Ezt minden igazolt példányon pontosan tartja (34/34).
  - A hardx csomópontszáma B-vel hasonló p-n kb. két nagyságrenddel nagyobb, mint a v2-é (p = 18: 3 886 vs 35).
- **A pilot a korábbi kis próbát is ellenőrzi** (`iranyok_tavoli.md` 3. szakasz, a 120 s-os korláttal; p = 24-en medián 10 504 csomópont, skálázott γ-val 6-ból 3 időtúllépés).
  - Az alap modell a v2-n p = 24-től nem igazol, és az incumbense sem mindig optimális: a 365 a 364 helyett, p = 30-on a 401 a 398 helyett.
  - A korábbi időtúllépések tehát nem a feladat, hanem a felírás határát mutatták.
  - **Az A csomópont-mediánja a korábbi próbát visszaadja** (átfedő magok, 2000–2005 vs 2000–2009): p = 6: 2 vs 2; p = 12: 104 vs 106; p = 18: 1 722 vs 1 722.
  - p = 24-en a korábbi próba medián 10 504 csomóponttal még igazolt. Itt az 5000-es keret levágja, ezért az A határa (p = 24) keretfüggő: a csomópontszám kb. 5 páronként tízszereződik.
- **Az igazolások ellenőrzése** (a mentett JSON-okból):
  - az A és a B optimuma mind a 198 közös igazolt példányon egyezik;
  - a B a nehéz család mind a 120 tárolt (kimerítő) optimumát visszaadja;
  - az ILP-hozzárendelés újraszámolt költsége minden soron egyezik az ILP-célértékkel;
  - egyetlen heurisztikus érték sem kisebb egyetlen igazolt optimumnál sem.
- **A B határa 5000-es kerettel ugyanaz:** a v2 p = 40-ig 110/110, a hardx p = 18-on 9/10, p = 20-on 0/10.

### T2. Heurisztikák az igazolt optimumhoz

Azonos kiértékelés-keretben, egy kiértékelés egy szomszéd költsége (a projekt konvenciója).
- **1-opt:** egyenletes kezdés, a `d2d_v2.local_search` szabálya. Az önteszt 240/240 végállapot-egyezést ad.
- **SA:** f0 = 0,3, f1 = 0,03, külön magokon hangolva; L = 10³–10⁵.
- **Tabu:** 32 futás, tabu-idő U[p/8, p/4].

| család | p | igazolt | megtalálja ≤ 10⁶ | P(≤ 10⁶): 1-opt / SA / tabu | TTS₉₉, kiértékelés: 1-opt / SA / tabu (medián) |
|---|---|---|---|---|---|
| v2 | 12 | 10 | 10/10 | 100 / 100 / 100% | 6 512 / 5 428 / 2 131 |
| v2 | 24 | 10 | 10/10 | 100 / 100 / 100% | 90 912 / 39 041 / 8 650 |
| v2 | 40 | 10 | 10/10 | 99 / 100 / 100% | 8,8·10⁵ / 4,3·10⁵ / 45 356 |
| nehéz | 12 | 30 | 30/30 | 100 / 100 / 100% | 35 947 / 27 513 / 5 282 |
| hardx | 16 | 10 | 10/10 | 100 / 100 / 100% | 38 473 / 20 335 / 7 035 |
| hardx | 20 | 4 | 4/4 | 99 / 100 / 100% | 9,6·10⁵ / 1,2·10⁵ / 20 960 |
| hardx | 24–40 | 0 | – | a legjobb ismerthez: 0–100 / 96–100 / 100% | tabu 2,5·10⁴ – 2,6·10⁵ |

- **A K2 feltétel minden méreten teljesül, ahol van igazolás:** 264/264 példány.
  - P(≤ 10⁶) példányonkénti minimuma: tabu ≈ 100%, SA 44%, 1-opt 59%. Mindkét minimum a v2 p = 40, mag 2003-on van.
  - A 32 tabufutásból legalább 28% (9 futás) az optimumban végez.
- **Ahol az ILP nem igazol** (hardx p = 20, 24), a heurisztika legjobbja 6 példányon kisebb az ILP-incumbensnél, és egyszer sem nagyobb.
- **p ≥ 24-en (hardx) csak konszenzus van.** A tabu minden példányon a legjobb ismertet adja. A három módszer 4–10/10 példányon egyezik: az 1-opt újraindítás p ≥ 28-on lemarad.
  - A legjobb alsó korláthoz (háromszög + glob LP, vagy a B duálisa) képest 8–10% rés marad, a maximum 10,4%.
  - Ennél többet a vágásos LP nem tud. Az SDP-korláthoz a `cvxpy` telepítését a jogosultság-ellenőrzés megtagadta, ezért SDP nem készült.

### T2b. A munkaterv referenciamegoldói: mohó és DSatur (`nk_dsatur.py` → `dsatur_results.json`)

A kiegészítést a munkaterv („mohó/DSatur, ILP”) miatt kérte a szülő session, a terv után. Ugyanazokon a példányokon fut, mint az ILP; a referencia az igazolt optimum, igazolás nélkül a legjobb ismert érték.

**A módszerek.**
- **Mohó:** a projekt `d2d_qaoa.greedy_assign`-ja, változatlanul. A párok csökkenő össz-interferencia szerint jönnek, és mindegyik a legolcsóbb opciót kapja: csatornát vagy elutasítást.
- **A DSatur csak adaptálva értelmezhető.** Az interferenciagráf teljes (minden párra W ≥ 2), ezért a klasszikus telítettség (a szomszédok különböző színeinek száma) minden csúcsnál ugyanaz lenne. 2 színnel a klasszikus DSatur p − 2 pár elutasítását jelentené.
- **DSatur-W:**
  - A telítettség itt a legolcsóbb *csatorna* növekményes ára a már kiosztott párok mellett.
  - Mindig a legtelítettebb kiosztatlan pár következik. Döntetlennél a nagyobb össz-interferencia dönt (a DSatur fokszám-szabálya), az első lépésben ezért a legnagyobb fokú pár indul.
  - A pár a legolcsóbb opciót kapja. Az elutasítás külön „szín” γ_k áron, és senkivel nem interferál.
- **DSatur-R:** változat, amelyben a telítettség helyére a megbánás lép: a második és a legolcsóbb opció árának különbsége.
- **+1-opt:** a kapott kiosztásból indított legjobb-javításos 1-opt.
- Mindegyik determinisztikus, O(p²), egyetlen futás.

**A tábla.** Cellánként: siker (= referencia) · a költség/referencia medián [max].

| család | p (qubit) | ref. igazolt | mohó | DSatur-W | DSatur-R | mohó + 1-opt | DSatur-R + 1-opt |
|---|---|---|---|---|---|---|---|
| v2 | 6 (18) | 10/10 | 20% · 1,142 [1,326] | 10% · 1,142 [1,326] | 40% · 1,056 [1,326] | 60% · 1,000 [1,068] | 60% · 1,000 [1,200] |
| v2 | 12 (36) | 10/10 | 0% · 1,209 [1,336] | 0% · 1,199 [1,336] | 0% · 1,066 [1,197] | 20% · 1,032 [1,043] | 20% · 1,035 [1,065] |
| v2 | 24 (72) | 10/10 | 0% · 1,139 [1,234] | 0% · 1,160 [1,233] | 0% · 1,084 [1,195] | 10% · 1,016 [1,031] | 0% · 1,018 [1,036] |
| v2 | 40 (120) | 10/10 | 0% · 1,108 [1,132] | 0% · 1,109 [1,130] | 0% · 1,063 [1,099] | 10% · 1,012 [1,025] | 10% · 1,008 [1,028] |
| nehéz | 6 (18) | 30/30 | 0% · 1,212 [1,333] | 0% · 1,258 [1,346] | 0% · 1,123 [1,250] | 0% · 1,182 [1,333] | 0% · 1,117 [1,250] |
| nehéz | 12 (36) | 30/30 | 0% · 1,139 [1,246] | 0% · 1,154 [1,262] | 0% · 1,060 [1,096] | 0% · 1,051 [1,099] | 3% · 1,034 [1,072] |
| hardx | 18 (54) | 10/10 | 0% · 1,104 [1,143] | 0% · 1,126 [1,143] | 0% · 1,041 [1,068] | 0% · 1,018 [1,042] | 0% · 1,015 [1,037] |
| hardx | 40 (120) | 0/10* | 0% · 1,072 [1,084] | 0% · 1,080 [1,095] | 0% · 1,032 [1,038] | 0% · 1,011 [1,018] | 0% · 1,011 [1,021] |

\* a legjobb ismert értékhez mérve. Minden méret (v2: 11, nehéz: 4, hardx: 9) a `dsatur_tabla.md`-ben és a `dsatur_results.json`-ban van, a DSatur-W + 1-opt oszloppal együtt.

**Mit mutat.**
- **Az egylövéses konstruktív módszerek szinte sosem optimálisak.** A mohó és a DSatur-W p ≥ 10-től 0%-ban adja az optimumot, a medián 7–26%-kal drágább.
- **A DSatur-W nem jobb a mohónál.** A súlyozott telítettség itt nagyjából ugyanazt a sorrendet adja, mint a statikus össz-interferencia.
- **A megbánás-alapú DSatur-R a legjobb konstruktív módszer:** medián 3–12% többlet.
- **Az 1-opt utófeldolgozással** a többlet p ≥ 10-en 1–5%-ra esik; a nehéz család p = 6–8-án 6–18% marad, mert az 1-opt rossz lokális minimumban akad el. A siker 0–60%, a nehéz családon p ≥ 12-n 0–3%.
- **A relatív többlet p-vel csökken** (v2: 1,21 → 1,11). Nagy p-n a költséget a sok, jól eldönthető elutasítás és a sok kis tag uralja.
- **A munkaterv referenciamegoldóinak sorrendje ezen a feladaton:**
  1. ILP: az igazolt optimum, a 2. rész határáig;
  2. tabu/SA: mind a 264 igazolt optimumot megtalálja;
  3. 1-opt utófeldolgozott konstruktív módszer;
  4. DSatur-R;
  5. mohó ≈ DSatur-W.
- **A „mohó = alapvonal” tehát gyenge mérce.** A QAOA-t ehhez mérni túlbecsülné a kvantumos utat.

## 2. Költségegység-keret

**Bemenet.**
- A nehéz család 150 példánya (p = 4–12).
- Ideális KM QAOA (W-kezdés, soros XY-gyűrű, a projekt rögzített lineáris rámpája, `d2d_scale.Sim`). r = 3, 4, 12.
- Ellenőrzés: a tárolt q4, q12 és az 1-opt medence 0 eltéréssel visszajön.

**Képletek.**
- **KM:** TTS₉₉ = n99(q)·(w + 2). Ez a feladat szerinti képlet. A (w + 1) a w\*-ot pontosan 1-gyel emeli.
- **Hibrid:** n99(h)·(w + 1 + E), ahol h a medencetömeg (a minta 1-opt-tal az optimumba fut), és E a mintából indított 1-opt kiértékelésszáma.
- **1-opt újraindítás:** Eu·n99(medence), egzakt.
- **Grover:** P = sin²((2r+1)·asin(√(n_opt/3^p))).

### T3. w\* (lövésár kiértékelésben, ahol a QAOA TTS₉₉-e = az 1-opt újraindításoké), példányonkénti medián

| p (qubit) | 1-opt TTS₉₉ | w\*, KM r = 3 / 4 / 12 | w\*, KM r = 12, a legjobb klasszikushoz (tabu) | w\*, hibrid r = 3 / 4 / 12 | hibrid h/medence, r = 3 / 12 |
|---|---|---|---|---|---|
| 4 (12) | 192 | 2,5 / 3,5 / 15,7 | – | 4,0 / 5,7 / 14,9 | 1,04 / 1,28 |
| 6 (18) | 1 556 | 3,1 / 4,7 / 31,9 | 11,2 | 9,7 / 13,7 / 34,4 | 1,10 / 1,53 |
| 8 (24) | 5 222 | 0,9 / 2,3 / 33,2 | 8,4 | 9,9 / 14,5 / 57,5 | 0,98 / 1,53 |
| 10 (30) | 4 516 | −1,7 / −1,5 / 4,1 | 1,0 | 13,1 / 20,2 / 63,9 | 0,97 / 1,19 |
| 12 (36) | 35 029 | −1,6 / −1,3 / 12,4 | 0,0 | 21,0 / 30,5 / 100,7 | 1,00 / 1,47 |

- **Az előző tábla visszaszámolva.** Az `iranyok_algoritmus.md` 2(a) táblája (r = 12: 16 / 31 / 35 / 5 / 11; r = 4: 4,7 / 5,2 / 3,2 / < 0 / < 0) **pontosan a P-k átlagával összevont, (w + 1)-es változat.** Én ebből 16,3 / 31,2 / 34,5 / 5,1 / 10,9-et, illetve 4,7 / 5,2 / 3,2 / −0,6 / −0,5-öt kapok.
  - A feladat (w + 2)-es képletével minden érték 1-gyel kisebb.
  - A példányonkénti medián p = 12, r = 12-n 12,4, az összevont 9,9. Az összevonást a könnyű példányok húzzák.
- **A hibrid w\*-ja r = 3–4-en szinte csak lejtmenet-megtakarítás.**
  - A h/medence ≈ 1,0: a QAOA-minta nem gyakrabban esik az optimum medencéjébe, mint egy egyenletes kezdés. Csak rövidebb úton jut le (Eu − E = 22 kiértékelés p = 12-n, ami a w\* = 21-et adja).
  - Medence-dúsítás csak r = 12-n van (1,2–1,5×), ami a gépen nem futtatható mélység.
  - Egy olcsó klasszikus jó kezdés ugyanilyen megtakarítást adhat. Ezt nem mértem.
- **A legjobb klasszikus (tabu) ellen** a KM w\*-ja r = 3–4-en p ≥ 8-tól negatív, a hibridé mindenhol negatív, egy kivétellel: p = 6, r = 12 (0,1).

**A valódi lövésár (w_valódi = t_lövés / t_kiért.).**
- t_lövés = 0,29–0,34 ms (`merokeret.md`: elszámolt QPU-idő; sor, fordítás és jobköltség nélkül, tehát alsó becslés).
- t_kiért. a T5-ből:
  - vektoros numpy 1-opt: **w_valódi ≈ 4 600–6 800 (p = 4–12)**;
  - a projekt tiszta Python `local_search`-e: 88 → 9 (p = 4 → 12).
- **Az előre rögzített döntés (vektoros mérce): a KM és a hibrid egyetlen (p, r) pontban sem versenyképes.**
  - A legkisebb arány w_valódi / w\* ≈ 67: hibrid, r = 12, p = 12.
  - r = 3-on kb. 320.
  - **A hibridnél a rés p-vel szűkül** (r = 12: 360× → 67×, r = 3: 1 350× → 320×, p = 4 → 12), de korlátos.
    - Ha a h/medence ≈ 1, ahogy r = 3–4-en, akkor w\*_hibrid ≈ Eu − E < Eu: a QAOA legfeljebb a teljes 1-opt-lejtmenetet spórolhatja meg.
    - Az Eu p = 40-en is csak kb. 1 200 kiértékelés (T5), a w_valódi ≥ 3 700. Medence-dúsítás nélkül a hibrid tehát p = 40-ig sem érné utol [extrapoláció a T5 Eu-jával; a QAOA-t p > 12-n nem szimuláltam].
- **A lassú projektkódhoz mérve** p = 12-n a KM r = 12 (12,4 > 9) és a hibrid (21–101 > 9) „nyerne”. Ez a referencia-implementáció lassúsága, nem a feladat tulajdonsága.
- **Mindkét becslés a QAOA javára torzít.**
  - Ideális (zajmentes) a P(opt), a gépen a 2. hullám szerint ennél jóval kisebb.
  - A t_lövés a fix költségek nélküli alsó becslés.
  - Lefordított klasszikus kód a t_kiért.-et tovább csökkentené [becslés, nem mért].

### T4. Grover-mérce (ismert optimumú strukturálatlan keresés, azonos r körszám)

| p | KM P(opt), r = 3 / 12 | Grover, valódi n_opt, r = 3 / 12 | Grover, n_opt = 1, r = 12 | KM / Grover, r = 3 / 12 |
|---|---|---|---|---|
| 4 | 10,9 / 34,6% | 79,8 / 51,8% (a legjobb r' ≤ 12: 97,8%) | 12,3% | 0,14 / 0,67 |
| 6 | 1,55 / 10,1% | 9,3 / 76,7% | 63,9% | 0,17 / 0,13 |
| 8 | 0,26 / 3,3% | 0,87 / 10,7% | 9,2% | 0,30 / 0,31 |
| 10 | 0,03 / 0,68% | 0,11 / 1,37% | 1,05% | 0,28 / 0,50 |
| 12 | 0,01 / 0,19% | 0,01 / 0,16% | 0,12% | 0,41 / 1,22 |

- **Az előző jelentés Grover-oszlopa** (63,9 / 9,2 / 1,05 / 0,12%) **az n_opt = 1 feltevésből jön.** A nehéz család példányainak méretenként 17–100%-ában viszont n_opt = 2. A valódi n_opt-tal a Grover-mérce magasabb, p = 6-on 76,7%.
  - A „12 qubiten r = 3-on Grover 49%, KM 16%” állítás Grover-fele n_opt = 1-gyel stimmel (49,4%).
  - A nehéz családon p = 4-en minden példány n_opt = 2, ott 79,8%. A KM r = 3-on 10,9%; a 16% más példánycsaládból jöhet.
- **A következtetés nem változik.** A rámpa körönként csak p = 12, r = 12-n lépi át a strukturálatlan keresést. Ez mérce, nem versenytárs: az orákulum ismeri az optimumot.

## 3. [Spekulatív] Mi fér egy 1 ms-os ablakba

### T5. Egyszálú idők

Az 5 (vagy 3) ismétlés minimuma, 100%-os gépterhelés mellett, ezért a valós egymagos idő valószínűleg ennél rövidebb.

| p (qubit) | kiért./indítás | projekt: ms/indítás | vektoros, 1024-es köteg: µs/indítás · ns/kiért. | indítás 1 ms alatt: projekt / vektoros | 1-opt q/indítás | P(siker) 1 ms alatt: projekt / vektoros |
|---|---|---|---|---|---|---|
| 4 (12) | 20 | 0,07 | 1,2 · 59 | 14 / 256 | 38% | 99,9 / 100% |
| 6 (18) | 32 | 0,23 | 2,2 · 69 | 4 / 256 | 9,3% | 32 / 100% |
| 8 (24) | 54 | 0,59 | 3,0 · 56 | 1 / 64 | 4,7% | 4,7 / 96% |
| 12 (36) | 113 | 3,7 | 4,9 · 47 | 0 / 64 | 1,4% | 0 / 59% |
| 16 (48) | 221 | 11 | 9,5 · 43 | 0 / 16 | 2,7% | 0 / 36% |
| 24 (72) | 520 | 62 | 32 · 63 | 0 / 1 | 1,1% | 0 / 1% |
| 40 (120) | 1 200 | 547 | 102 · 85 | 0 / 0 | ≈ 0 | – |

- **Az 1 ms alatti indításszám a kötegmérettől függ.** A legjobb köteget számolom, amely 1 ms-on belül lefut.
  - A vektoros kód p ≥ 24-en a Python-hívások fix költsége miatt 1 ms alatt legfeljebb 1 indítást fut le, pedig amortizálva 32–102 µs/indítás.
  - Lefordított kód itt nagyságrendekkel többet adna [becslés, nem mért].
- **QPU:** 1 ms / 0,29–0,34 ms ⇒ **legfeljebb kb. 3 lövés.** Ez elszámolt idő; a sor, a fordítás és a jobköltség (másodpercek) nincs benne.
  - Ideális P(opt)-tal a siker 1 ms alatt 1 − (1 − q)³:
    - p = 6: r = 3-on 4,6%, r = 12-n 27%;
    - p = 12: r = 3-on 0,03%, r = 12-n 0,6%.
  - A vektoros 1-optnál p = 6-on 100%, p = 12-n 59%.

**NR sidelink időzítés.**
- **Forrás:** Garcia és mtsai, „A Tutorial on 5G NR V2X Communications”, IEEE Communications Surveys & Tutorials, 2021 (arXiv:2102.04538). Ez másodlagos forrás, a TS 38.214 §8.1.4-re hivatkozik. A szöveget a letöltött PDF-ből nyertem ki; a képletjelek kiestek, ezért csak a megmaradt mondatokra hivatkozom.
- **Ellenőrzött:**
  - A slot a legkisebb SL-ütemezési egység, mini-slot nincs.
  - Az alkeret 1 ms, és nagyobb SCS mellett a slot rövidebb.
  - A Mode 2 választási ablak [n+T1, n+T2].
    - T1 ≤ T_proc,1 = 3, 5, 9, 17 slot (15, 30, 60, 120 kHz). A slothosszal (2^−μ ms) ez kb. 3 / 2,5 / 2,25 / 2,1 ms; az átváltás az én számolásom.
    - T2min ∈ {1, 5, 10, 20} ms, és T2 ≤ PDB.
  - A forrás PQI-táblájában (a TS 23.287 5.4.4-1 táblája alapján) a legszigorúbb, a PQI 91 PDB-je 3 ms („Emergency trajectory alignment”).
- **[nem ellenőrzött]:**
  - A központi (gNB-ütemezett) Mode 1 időzítését nem találtam meg a kinyert szövegben. A D2D-csatornakiosztás erre képeződik le.
  - Maga az „1 ms-os döntési ablak” sem ellenőrzött. A Mode 2 választásra és előkészítésre szánt idő a forrás szerint inkább 2–3 ms.
- **A következtetés ettől nem függ.** 1 és 3 ms között a klasszikus 1-opt a p ≤ 16 tartományban kényelmesen belefér, a QPU (≤ 3–10 lövés, az 5. szakasz fix költsége nélkül) nem.

## Korlátok és eltérések a tervtől

- **Gépterhelés.** A futás alatt a testvérsessionök kb. 100%-on terhelték a gépet. Az ILP-nél csak a csomópontszámot értelmezem. A T5 idői k-ismétlés minimumai, felülről torzítottak.
- **A HiGHS eredménye megoldófüggő.** Kereskedelmi megoldó (Gurobi, CPLEX) valószínűleg tovább jutna, ami a „klasszikusan könnyű” állítást csak erősíti.
- **SDP nincs:** a `cvxpy` telepítését a jogosultság-ellenőrzés megtagadta. A vágásos LP (háromszög + glob) a korlát.
- **A hardx eltér a nehéz családtól.**
  - A γ heurisztikus hull-sétából jön. Ez a kimerítő kalibrációt 15/15 példányon visszaadja.
  - Az F1–F3 szűrő kimarad.
  - 98 magból 8 esett ki, ez tabufüggő kiválasztás. Ezért a v2 az elsődleges bizonyíték.
  - Az ILP-optimum minden igazolt hardx-példányon pontosan T(p) párt utasít el (34/34).
- **Eltérés a tervtől.** A B-re utólag ugyanaz a leállási szabály került, mint az A-ra. Ezt a hardx p = 16–18 csomópontszámai alapján döntöttem el, a p ≥ 20 eredmények előtt. Így a hardx p = 24-en 3 példány fut B-vel, p = 28–40-en csak LP-korlát készül.
  - Ok: a futásidő; 50 példány × 10 000 csomópont kb. 4–6 óra lett volna.
  - A hardx p = 20 mind a 10 példányon B-vel futott.
- **További eltérések a tervtől.**
  - A hibrid képlete (w + 1 + E), nem a tervbeli (w + E). Ez a w\*-ot pontosan 1-gyel csökkenti.
  - Az 1-opt leállási szabálya: ≥ 4096 indítás és a legkisebb talált értéken ≥ 50 találat, vagy 2·10⁷ kiértékelés. A tervben ≥ 200 találat vagy 2·10⁶ kiértékelés szerepelt.
- **A hangolás határa.** Az SA hangolt f0-ja (0,3) a rács alsó szélén van; jobb SA lehet. A tabu-idő nincs hangolva. Mindkettő a klasszikus oldalt gyengíti, nem a QAOA-t.
- **A w\* ideális szimulációból van, 150 példányon, p ≤ 12.** A legjobb klasszikus TTS a T2 futásaiból jön (p = 4-en nincs).

## Fájlok

- **Közös kód és önteszt:**
  - `nk_common.py`: példányok, vektoros költség, 1-opt, SA, tabu, ILP, LP-korlátok;
  - `nk_selftest.py`: egyezés a `d2d_qaoa.assign_cost`-tal, a `d2d_v2.local_search`-csel és a tárolt optimumokkal; OK.
- **A hardx:** `nk_gen_hardx.py` → `hardx_instances.json`, `hardx_validate.json`, `gen_hardx.log`.
- **Futtatók:**
  - `nk_ilp.py` → `ilp_results.json`, `ilp_run.log`;
  - `nk_heur.py` → `heur_results.json`, `sa_tune.json`, `heur_run.log`;
  - `nk_qaoa.py` → `qaoa_hard.json`;
  - `nk_ablak.py` → `ablak.json`;
  - `nk_dsatur.py` → `dsatur_results.json` (mohó és DSatur, utólagos kiegészítés a munkaterv miatt).
- **Elemzés:** `nk_report.py` → `tablak.md`, `osszegzes.json`.
- **Pilot:** `pilot_ilp.py`, `pilot_ilp.log` (a terv előtt, lásd `terv.md` 0. szakasz).
