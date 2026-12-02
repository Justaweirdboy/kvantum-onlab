# Magyarázd meg a zajt, ne mélyíts tovább

Most nem egy mélyebb QAOA adja a legtöbb betekintést, hanem két dolog: megmagyarázni a már mért anomáliákat, és tisztességes keretbe tenni a meglévő számokat. A hét legjobb irány közül négy teljesen ingyenes, a meglévő adatokon fut:

- **A twirling-büntetés két versengő mechanizmusa** a sekély áramkörök regiszterenkénti súlyhisztogramjából szétválasztható. Ha a T1-lecsengés szimmetrizálása az ok, egy nulla költségű, csak Z-vel végzett twirl ezt közvetlenül teszteli. A jóslat szerint az érvényes arányban a twirl nélküli szintet hozza; hogy az utószűrt P(opt)-on ennél többet ad-e, azt mérni kell, nem feltételezni.
- **A mérettel gyorsuló romlás valószínűleg entrópikus.** Egy pszeudo-Boltzmann-illesztés ezt egy hét alatt eldönti, és ezzel feloldja a Linear-Ramp QAOA-val való, eddig nem vizsgált ellentmondást.
- **A kidobott lövések egy része regiszterszintű javítással menthető,** de csak a kontrollokhoz mérve érdekes.
- **Közös mérőszámkeret kell** (lövésenkénti hozam, TTS, alapvonal-létra), e nélkül sem a +3,0 pontos hardveres különbség, sem a 6,25%-os alapvonal nem értelmezhető.

Utána két szimulációs irány jön. Az egyik egy olyan példánygenerátor, amelyben az elutasítás valóban számít. A mostani 12 qubites optimumok szinte sosem utasítanak el, ezért ilyen erős az elutasítás nélküli tipp. A másik a QAOA mint MCMC-javaslat.

A QPU-t csak a végén, előre rögzített jóslatokkal érdemes használni. A teljes zaj- és fordítási program kb. 70–125 s, így a maradék 250 s legalább fele tartalék marad.

Két óvatosság. A jegyzetek több „csináld először” javaslata már kész a projektben: a pontos keverő, az INTERP- és CVaR-tanítás, a méretenkénti rámpa, az exp3-hibrid és a kiolvasáskorrekció. Az exp3 naplója szerint pedig r = 3-on a QAOA-minták + 1-opt hibrid még ideálisan sem ad nyereséget.

## Hét irány adja a legtöbb betekintést egységnyi munkára

A rangsor a várható betekintés és a ráfordítás arányát követi. A „Kérdés” oszlop azt mutatja, melyik kérdésedre felel az irány: 1 = mit lehet javítani, 2 = merre lehet továbblépni, 3 = milyen távoli terület kapcsolódik. A gépidőt a korábbi elszámolásaidból számoltam át (lásd a harmadik hullámot).

| # | Irány | Kérdés | Hullám | QPU a 250 s-ból | Miért éri meg |
|---|---|---|---|---|---|
| 1 | A twirling-büntetés oka, a Z-twirl mint mechanizmusteszt | 1, 3 | 1 → 2 → 3 | kb. 10–15 s | A projekt legsajátosabb hardveres eredménye. Az első lépés ingyenes. Publikált QAOA-receptet nem találtak rá |
| 2 | A méretromlás termikus (pszeudo-Boltzmann) magyarázata | 2, 3 | 1 | 0 | Az ALLAPOT szerint „az okát nem vizsgáltam”. Egy hét, meglévő adatokon |
| 3 | Regiszterszintű javítás a kidobott lövésekre, kontrollokkal | 1, 3 | 1 | 0 | A lövések kb. 62%-a most elvész. A kontroll mondja meg, van-e bennük QAOA-információ |
| 4 | Közös mérőszámkeret és alapvonal-létra | 1 | 1 | 0 | Enélkül a +3,0 pont és a 6,25% sem értelmezhető |
| 5 | Idő- és CZ-költségvetés, a várakozás helye, DD, olcsóbb fordítás | 1 | 1 → 2 → 3 | kb. 25–35 s | A széthúzott futás szerint az idő a fő hibaforrás |
| 6 | Példánynehézség: valódi elutasítás, spin-1 fázisdiagram, egyensúlyok | 2, 3 | 2 | 0 | 12 qubiten az optimum szinte sosem utasít el |
| 7 | A QAOA mint MCMC-javaslat az érvényes téren | 2, 3 | 2 → 3 | kb. 8–15 s | Új, becsületes felhasználás, ahol a zaj csak lassít |

**Így felelnek az irányok az öt fő eredményedre:**

- **A nagy ideális nyers előny (2,3–5,6×), amelyet utószűrve egy hangolt büntetőtagos majdnem utolér.** A 10. irány (klasszikus Potts-kontroll) és a 11. (a redundancia ára) dönti el, hogy ez a felírás vagy a kvantumkeverés hatása.
- **A hardveres +3,0 pont és az r = 6 elleni döntetlen.** A 4. irány teszi értelmezhetővé (lövésenkénti hozam, TTS), a 3. irány pedig „mindkettő javítva” alakra hozza. Magára a döntetlenre a jegyzetek nem adnak célzott javaslatot.
- **A 6,25% alatti nyers P(opt).** Erre az 5. (rövidebb áramkör), az 1. (Z-twirl), a 3. (javítás) és a 6. irány felel (olyan példányok, ahol az elutasítás számít).
- **A mérettel gyorsabb romlás.** Erre a 2. (termikus modell), a 6. (medencék) és a 9. irány felel (melegindítás).

**Jelölések:**

- **[levezetés]:** a kutatási jegyzetek saját levezetése vagy becslése, nem forrásból.
- **[saját számolás]:** ennek a jelentésnek a számolása vagy következtetése a projekt fájljaiból.
- **[nem ellenőrzött]:** csak keresési kivonatból vagy emlékezetből ismert hivatkozás vagy állítás. A jegyzetekben ezt [S], (snippet), [unverified] vagy [UNVERIFIED-ID] jelöli.

Ha egy hivatkozást az egyik jegyzet ellenőrzött, a másik nem, az ellenőrzött státuszt vettem át.

## A jegyzetek több javaslata már kész, ezért a maradékot rangsoroltam

A jegyzetek nem látták a projekt teljes állapotát. Az alábbi táblázat azt mutatja, mi van már meg, és mi maradt nyitva. A rangsor a maradékra vonatkozik.

| Javaslat a jegyzetekben | Állapot a projektben | Ami maradt |
|---|---|---|
| Pontos, a W-hez illesztett keverő a szekvenciális gyűrű helyett | Megvan (`d2d_v3.py`, pontos vonalas keverő). Ideálisan 12 qubiten +1,3–1,9 pont, 15–18 qubiten nincs különbség. A rögzített gyűrűn 403 vs 393 CZ (`ALLAPOT.md`) | Csak az olcsóbb nyitott út-XY keverő, lásd az 5. irányt |
| Gyűrű vs teljes gráf | `exp2_mixers_binary.log`: m = 3, 4-nél a teljes gráf többnyire jobb. m = 2-nél nincs mit választani (lásd lent) | – |
| Méretenként újraválasztott rámpa | Megvan: az utolérési mélység r* kb. 15/19/21 (p = 6/9/12). Lassabban nő, de nő | Az extrapolációs változat alacsony prioritású |
| Skálázási kitevők | Megvan bit/pár egységben (`ALLAPOT.md`, „Skálázás”) | Egységes mértékegység és termikus magyarázat, lásd a 2. irányt |
| INTERP- és CVaR-tanítás | Megvan. A CVaR 0,25 12 qubiten telítődik | A hardveres CVaR csak mérőszámként, lásd a 4. irányt |
| Hardveres minták → kitöltés → 1-opt | `exp3_hw_ls.log`: 34,4% az egyenletes kezdésű 32,8% mellett, de a γ = 0 kontroll 39,3%, az ideális r = 3 → 1-opt pedig 32,8% | Törlésdekódolás kontrollokkal a twirling nélküli futásokon, lásd a 3. irányt |
| Kiolvasáskorrekció (az mthree csomaggal; nem azonos a projekt M3 zajmodelljével) | `ideas_hw/error_budget.txt`: tenzorszorzatos mátrixszal az 1. futáson az érvényes arány 26,4 → 29,8% | Ha kell, olcsón megismételhető a twirling nélküli futásokon |
| Regiszterenkénti súlyhisztogramok | Az 1. futásra megvan (`error_budget.txt`), a twirl r = 6-os számai az ALLAPOT-ban | A sekély twirlinges és twirling nélküli párokon, lásd az 1. irányt |
| „Megkülönböztethető-e a véletlentől” r-sorozat | Megvan a twirling nélküli mélységsor, r = 1–8 (4–5. futás) | Csak átkeretezés, lásd a 4. irányt |
| Domain-wall és bináris felírás | `exp5_precision.log` (együttható-pontosság). `exp2`: a bináris Gray + X keverő 4 lehetőségre azonos a gyűrű-XY-nal, heavy-hex-en azonos CZ-vel | Kapualapú zajos összevetés m = 2-nél, lásd a 11. irányt |
| Az IonQ-futás regiszterszintű elemzése | Megvan: a 0. regiszterben egy hibás qubit | A csak-W megismétlése, ha megújul a kredit |

### Egy összevont tény: a 3 qubites gyűrű = teljes gráf = regiszterenkénti Grover-keverő

Mindkét jegyzet ugyanezt mondja, más szóval (`qaoa_modszer_javitasok.md` Q1; `tavoli_teruletek.md` 4. híd). Az egy-gerjesztéses szektorban Σ(XX + YY)/2 a gráf szomszédsági mátrixa. A háromszögre ez J − I = 3|W⟩⟨W| − I. A gyűrű-XY pontos exponenciálisa így regiszterenként egy W körüli szelektív fázis, a teljes keverő pedig kvantumséta a H(p,3) Hamming-gráfon [levezetés; a tavoli jegyzet numpy-val ellenőrizte].

Három következménye van:

- **m = 2-nél nincs mit választani** a gyűrű és a teljes gráf között. A Wang és mtsai-féle összevetés csak m ≥ 3-nál releváns ([Wang és mtsai 2020](https://arxiv.org/abs/1904.09314)).
- **A projekt pontos vonalas keverője éppen ez a lokális Grover-keverő** [saját számolás: az ALLAPOT szerint a keverő az egy-gerjesztéses szektorban pontos, ezt forrás nem mondja ki] ([Choi, Lee, Ryu 2026](https://arxiv.org/abs/2606.11530)). A szekvenciális gyűrű ennek egylépéses Trotter-közelítése, és a W-t nem hagyja helyben [levezetés], de a különbség ideálisan legfeljebb 1,9 pont.
- **A globális Grover-keverőre bizonyított korlátok** („legfeljebb négyzetes gyorsulás”) a regiszterenkénti szorzatra nem nyilvánvalóan érvényesek [levezetés] ([Bridi & Marquezino 2024](https://arxiv.org/abs/2401.11056); [Benchasattabuse és mtsai 2025](https://arxiv.org/abs/2308.15442)).

### Három premisszát a projekt fájljai alapján javítani kell

- **A 6,25%-os alapvonal.** A qaoa jegyzet azt találgatja, melyik alapvonalról van szó. Az ALLAPOT szerint ez az elutasítás nélküli véletlen tipp (1/16). Azt a tudást használja, hogy az optimum nem utasít el, és ez mind a 15 hardveres példányon így van. Az egyenletes érvényes tipp ennél sokkal gyengébb: 1/81 = 1,23%.
- **A heavy-hex topológia.** A qaoa jegyzet ezt nem tudta ellenőrizni, az ALLAPOT megerősíti (rögzített heavy-hex gyűrű).
- **A lokális keresés skálázása.** A tavoli jegyzet szerint a lokális keresés sikere a mérettel közel állandó. Ez csak a szűrt, 12–18 qubites példányokra igaz. A szűretlen skálázási adatokon az 1-opt 43,6%-ról 13,0%-ra esik 12 és 36 qubit között. A 2. irányban ennek a következményeit kezelem.

## Rangsorolt irányok: hét kidolgozott pont

### 1. A twirling-büntetés két oka a meglévő adatokból szétválasztható

*Kérdés: 1 (javítás), 3 (távoli terület: rácsmérték-elmélet, zajszabás).*

**Mit csinálnál.** A twirling 11,3 ponttal rontja az érvényes arányt (5/5 példányon), ez a munkád legsajátosabb hardveres eredménye. Két versengő magyarázat van:

- **(b) T1-szimmetrizálás.** A Pauli-twirl az amplitúdócsillapítást szimmetrikus bitfordítássá alakítja, amely a regiszter két 0-s qubitjét is eléri. Ekkor a regiszterenkénti szivárgás kb. 1,5-szeresére nő, a 0-s súly csökken, a 2-es nő, kb. 2:1 növekmény-aránnyal [levezetés].
- **(a) Koherens hiba.** Egy koherens, számmegőrző XY-hiba a twirl után sztochasztikus XX/YY-hibává válik. Ennek jele a 3-as súlyú többlet, megőrzött paritással [levezetés].

A zaj jegyzet mennyiségi ellenvetése: a túlélési kitevők 1,40-es aránya csak akkor jönne ki pusztán T1-ből, ha a twirl nélküli szivárgás kb. 81%-a amplitúdócsillapítás lenne. Ez ütközik a széthúzott futás szimmetrikus bitfordításával [levezetés]. Valószínűleg tehát több ok keveredik: a mérés-twirl, a koherens kioltás elvesztése, a drift és a többlet egyqubites kapuk.

A lépések:

1. **Súlyhisztogram (ingyenes).** A twirlinges és a twirling nélküli párokon számold ki a regiszterenkénti 0/1/2/3-súly hisztogramot. Ezt a sekély áramkörökön csináld (csak W, γ = 0 r = 1, KM r = 1). Az r = 6-os számokban (0-s súly 15,4 → 12,9%, 2-es 19,8 → 27,7%) lövésenként már túl sok hiba van ahhoz, hogy az elsőrendű arányteszt érvényes legyen.
2. **Aer-abláció.** 12 qubites sűrűségmátrix-szimulációval rögzítsd a jóslatokat. A zajcsatornák: csak T1, csak T2, koherens ZZ, SX-túlforgatás. Mindegyiket futtasd twirl nélkül, Pauli-twirllel és csak Z-twirllel.
3. **QPU, csak ezután.** Négy kar:
   - twirl nélkül;
   - kapu-twirl;
   - kapu- és mérés-twirl;
   - kliensoldali Z-twirl: véletlen RZ(0 vagy π) a CZ-rétegek körül, 16–32 randomizációval. Ez ingyenes, mert a Z virtuális.

   A Runtime twirl-beállítása jobszintű: a 3. futásban a DD/twirl blokk öt egymás utáni job volt, A/A kerettel. Ezért két lehetőséged van. Vagy minden kart kliensoldalon építesz (előre randomizált áramkörök), és akkor egy jobba fér; a kliensoldali Pauli-twirl azonban nem pontosan a Runtime-é. Vagy egymás utáni jobokat futtatsz A/A kerettel, jobonként kb. +2 s-mal.
4. **Ha az 1. lépés koherens hibára mutat,** a Z-twirl helyett két nulla CZ-költségű mértéktrükköt tegyél a karok közé [levezetés]:
   - rétegenként regiszterenként közös véletlen Rz(φ_j) mind a három qubitre; ez az egy-gerjesztéses szektoron globális fázis;
   - inkommenzurábilis Σ c_j N_j egytest-védelem a költségrétegben.

**Alap.** A twirl általános keretei:

- A randomizált fordítás tetszőleges zajt sztochasztikus Pauli-zajjá szab ([Wallman & Emerson 2016](https://arxiv.org/abs/1512.01098)).
- A szimmetrikus Clifford-twirl csak egy választott szimmetriával kompatibilis Cliffordokkal randomizál ([Tsubouchi és mtsai 2025](https://arxiv.org/abs/2405.07720)). A Z-twirl ennek U(1)-es speciális esete.
- A virtuális Z IBM-en impulzus nélkül, keretváltásként fut ([McKay és mtsai 2017](https://arxiv.org/abs/1612.00858)).
- A σz felcserélhető a részecskeszám-projektorokkal, a σx és σy töri a szimmetriát ([Streif és mtsai 2021](https://arxiv.org/abs/2011.06873)).

A mértéktrükkök a rácsmérték-elmélet szimulációjából jönnek:

- A véletlen mértéktranszformációk véletlen bolyongássá szelídítik a koherens driftet ([Lamm, Lawrence, Yamauchi](https://arxiv.org/abs/2005.12688); a részletek kivonatszintűek).
- Az egytest-védelem exponenciálisan hosszú ideig zárja el a nem fizikai szektorokat ([Halimeh és mtsai 2021](https://arxiv.org/abs/2007.00668)).

A twirlelt csillapítás p_X = p_Y = (1 − e^(−t/T1))/4 képletének forrása bizonytalan ([1210.5799](https://arxiv.org/abs/1210.5799) [nem ellenőrzött]).

Mielőtt bármi újdonságot állítasz, olvasd el a csak címről ismert [arXiv:2610.01466](https://arxiv.org/abs/2610.01466)-ot („Zero- versus infinite-temperature damping … frame gauge”). Keress rá a „Z-twirl”, „phase-covariant twirl”, „dephasing twirl” és „partial twirling” kifejezésekre is: a 3 korábbi keresés ezeket nem használta.

**Ráfordítás.**

- Ingyenes lépés: fél–egy nap.
- Aer: 2–4 nap. A `d2d_noise_model.py --aer` már tud ütemezett sűrűségmátrixot.
- QPU: 4 kar × kb. 8000 lövés = 32 000 lövés, kb. 10–15 s [saját számolás]. A sok rövid randomizált áramkör miatt inkább a felső érték a valószínű. A tavoli jegyzet 10–20 s-ot becsült.

**Ha igen / ha nem.**

- **Ha a Z-twirl az érvényes arányban a twirl nélküli szintet hozza (ez a jóslat), a teljes Pauli-twirl pedig többlet 2-es súlyt ad,** a (b) mechanizmus megerősítést nyer. Ekkor tudod, miért árt a twirl gerjesztésszám-megőrző áramkörön, és van egy szimmetriához igazított twirl-recepted. A lecsengés detektálható, törlésszerű (0-s súlyú) hiba marad, ami a 3. irányt segíti.
- **Hogy a Z-twirl a twirl nélküli futásnál többet ad-e az utószűrt P(opt)-on** (mert a koherens X/Y-hibákat sztochasztikussá teszi), azt mérni kell, nem feltételezni. A mostani adatokban a teljes twirl az utószűrt P(opt)-on sem segített: r = 3-on 12,1% a twirl nélküli 13,8% mellett, r = 4–6-on 3,5 ponttal rosszabb volt (`ALLAPOT.md`).
- **Ha a mértéktrükkök emelik az érvényes arányt,** létezik koherens szivárgási csatorna, és kapsz egy ingyenes, virtuális Z-s mitigációt.
- **Ha egyik sem segít,** a büntetés a többletidőből vagy a koherens kioltás elvesztéséből jön. Az Aer ezeket szétválasztja, és az anomália egy gyakorlati szabállyal zárul.

**Forrás.** `zaj_es_hardver.md` 2. szakasz (az 1. szakasz súlyhisztogramjával, Aer-ablációjával és twirl-kísérletével: Z1, Z3, F2); `tavoli_teruletek.md` 2. híd.

### 2. A méretromlás valószínűleg entrópia, és egy termikus illesztés eldönti

*Kérdés: 2 (továbblépés), 3 (statisztikus fizika).*

**Mit csinálnál.** Az ALLAPOT a Linear-Ramp QAOA-val való ellentmondást „kihasználatlannak” nevezi, és azt írja, az okát nem vizsgáltad. A meglévő ideális adatokon dolgozz (`results_scale/`, `ideas_science/exp1_scaling`, `exp1b`):

1. **Termikus illesztés.** Példányonként és mélységenként illeszd a log P(x)-et a C(x) költségre, az összes érvényes x-en. Nézd az R²-et, az effektív hőmérsékletet (T_eff) és a maradékok szerkezetét: az optimum a Boltzmann-illesztés fölött vagy alatt van-e.

   Ha P(x) ∝ exp(−C(x)/T_eff), akkor rögzített mélységnél ln Z a párok számával nagyjából lineárisan nő. Így P(opt) pusztán entrópiából exponenciálisan csökken, ugyanabban az alakban, mint a LR-QAOA 2^(−η·N) törvénye [levezetés].
2. **Jóslás 36 qubitre.** A T_eff(r)-ből és a pontos állapotsűrűségből jósold meg a 36 qubites ideális P(opt)-ot, és vesd össze a mérttel.
3. **Kibble–Zurek-kép.** Mérd a regiszterenkénti hibasűrűséget (ε_j), teszteld a szorzatalakot, és ábrázold ε-t r függvényében log–log skálán.
4. **Hardveres minták.** Ugyanezt az illesztést futtasd az utószűrt hardveres mintákra is. Így kapsz egy T_eff(zaj)-t, és egy ugyanezen a hőmérsékleten futó Gibbs-mintavevő olcsó, a 6,25%-nál erősebb klasszikus alapvonal lesz.
5. **Közös mértékegység.** A te meredekségeid bit/pár egységben vannak, a LR-QAOA η-ja bit/qubit egységben. Mindkettőt oszd el a keresési tér bitjeivel: nálad log₂3 ≈ 1,585 bit/pár, MaxCut-nál 1 bit/csúcs. Csak ezután hasonlítsd össze őket [saját számolás]. Ez elemzési lépés, nem eredmény.

**Két premisszát javíts ki:**

- **A lokális keresés is romlik.** A tavoli jegyzet szerint a sikere közel állandó a mérettel. A szűretlen skálázási adataid szerint nem: az 1-opt 12 és 36 qubit között 43,6%-ról 13,0%-ra esik, ez −0,20 bit/pár. A QAOA r = 12-n −0,53, r = 4-en −1,04 bit/pár, az SA −0,07 bit/pár (`ALLAPOT.md`). A különbség tehát a meredekségben van, nem abban, hogy a lokális keresés nem romlik.
- **Az α kitevőt máshogy illeszd.** A jegyzet α ≈ 1-es Kibble–Zurek-kitevője a rögzített rámpás r* ≈ 3p + 1-ből jön. A méretenként újraválasztott rámpával r* kb. 15/19/21 (p = 6/9/12), és a lokális keresés sikere sem állandó. Ezért az α-t közvetlenül ε_j(r)-ből illeszd.

**Alap.**

- Az egyrétegű QAOA kimenete egy Boltzmann-eloszlás körül ingadozik, és az effektív hőmérséklet a szögektől, a feladattól és a mérettől függ ([Díez-Valle, Porras, García-Ripoll 2023](https://arxiv.org/abs/2201.03358)).
- MaxCut-on a kimenet közelítőleg Boltzmann-eloszlású ([Lotshaw és mtsai](https://arxiv.org/abs/2212.01857)). A T_eff ∼ C_min/(n√p) skálázás [nem ellenőrzött].
- A LR-QAOA skálatörvénye: 10 rétegnél η = 0,22, 100 rétegnél η = 0,05 bit/qubit súlyozott MaxCut-on (ott a „p” a mélység, nem a párok száma) ([Montañez-Barrera & Michielsen 2025](https://arxiv.org/abs/2405.09169)).
- A Kibble–Zurek-mechanizmus: véges sebességű átmenet véges hibasűrűséget hagy ([Zurek, Dorner, Zoller 2005](https://arxiv.org/abs/cond-mat/0503511)).
- XY-keverős vagy 3 állapotú regiszteres pszeudo-Boltzmann-vizsgálatot a jegyzet nem talált.

**Ráfordítás.** Ingyenes, kb. egy hét, néhány új ideális futással. QPU nem kell.

**Ha igen / ha nem.**

- **Ha a termikus kép p-től független T_eff-fel tart,** a romlás entrópikus és előre jelezhető. A QAOA itt termikus mintavevő, és a LR-QAOA-val való ellentmondás egyszerűen más alapvonalból jön: ott SA, tabu és branch-and-bound volt az ellenfél, más példányosztályon.
- **Ha az optimum rendszeresen a Boltzmann-jóslat fölött van,** azokon a példányokon segít a koherens interferencia, és ott érdemes tovább ásni.
- **Ha a termikus kép nem tart,** a maradékok szerkezete mutatja meg, mi a különleges a kényszermegőrző kimenetben.
- **Az α értéke** (≈ 1 vagy ≈ 1/2) a diabatikus és az adiabatikus KZ-képet választja szét [levezetés].

**Forrás.** `tavoli_teruletek.md` 1. híd; `qaoa_modszer_javitasok.md` Q2 (M6) és Q3 (M13).

### 3. A kidobott lövések egy része menthető, de csak a kontrollhoz mérve számít

*Kérdés: 1 (javítás), 3 (kvantumhibajavítás, törléskonverzió).*

**Ami már megvan.** Az `ideas_science/exp3_hw_ls.log` az 1. futás mintáin (twirlinges, 5 példány) lefuttatta a „véletlen kitöltés + 1-opt” utat:

- a javított minták 1-optja 34,4%, az egyenletes kezdésű 1-opté 32,8% (4/5);
- a γ = 0 kontroll ugyanígy 39,3%;
- az ideális r = 3 QAOA mintáiból indított 1-opt is csak 32,8%.

A hibrid nyereség tehát r = 3-on még ideálisan sem várható [saját számolás a naplóból], és itt maguk a kontrollok a kísérlet.

**Mit csinálnál.** Egy 3 qubites one-hot regiszter bitfordításra 2 távolságú kód: minden egyes fordítást jelez, de egyet sem javít [levezetés]. A T1-lecsengés |000⟩-t ad, ez ismert helyű törlés. A 0 → 1 fordítás 2-es súlyt ad, két jelölttel.

1. **Szindrómák.** A twirling nélküli futások mintáin (a 4–7. futás és a 3. futás twirling nélküli jobja, főleg a 6–7. futás 25 új példánya) osztályozd a regiszter-szindrómákat: 000, 2-es súly, 111.
2. **Javítási szabályok.** Hasonlíts négy szabályt:
   - R0: utószűrés (a mostani);
   - R1: véletlen kitöltés;
   - R2: az egyetlen törölt regiszter legjobb válasza a többi rögzítésével (feltételes argmin a 3 lehetőségen);
   - R3: a 2-es súlyú regiszterek maximum-likelihood dekódolása, a csak-W és a SPAM-áramkörökből mért aszimmetrikus 0 → 1 / 1 → 0 rátákkal.
3. **Mérőszámok.** Jelents lövésenkénti és CZ-nkénti P(opt)-ot.
4. **Kontrollok (ez a kulcs).** Ugyanezt a javítást futtasd:
   - egyenletes érvényes mintákon, ugyanazzal a törlésmintázattal;
   - a csak-W és a γ = 0 mintákon;
   - a büntetőtagos mintákon is. Így a KM és a büntetőtagos utószűrt összevetése „mindkettő javítva” alakú lesz.

Csak a kontroll fölötti többlet QAOA-információ.

**Hozamplafon.** Független regisztereket feltételezve, regiszterenként 0,785 érvényességgel annak valószínűsége, hogy 4 regiszterből pontosan egy hibás, kb. 0,42. A használható lövések aránya így 38%-ról legfeljebb kb. 80%-ra nőhet [levezetés]. Ez felső becslés: a méréseid szerint r = 6-on az együttes érvényes arány 1,3-szorosa a regiszterenkénti arányok szorzatának, vagyis a hibák lövésekben halmozódnak (`ALLAPOT.md`).

**Alap.**

- A törléskonverzió ismert helyű hibává alakítja a domináns hibákat ([Wu és mtsai 2022](https://arxiv.org/abs/2201.03540); [Kubica és mtsai 2023](https://arxiv.org/abs/2208.05461); mindkettő cím- és kivonatszinten, a számszerű küszöbeiket nem használom).
- A kettős sínű transzmonnál a relaxáció |00⟩-ba szivárgásként, törlésként látszik ([Levine és mtsai 2024](https://arxiv.org/abs/2307.08737); a részletek keresési összefoglalóból [nem ellenőrzött]).
- A szimmetria-ellenőrzés a megmaradó mennyiséget sértő lövéseket dobja el ([Bonet-Monroig és mtsai 2018](https://arxiv.org/abs/1807.10050)).
- A Q-CTRL-féle munkafolyamat ugyanazt a mohó utófeldolgozást véletlen bitsztringeken is lefuttatja alapvonalként ([Sachdeva és mtsai](https://arxiv.org/abs/2406.01743)). Az „error suppression nélkül a véletlentől megkülönböztethetetlen” megfogalmazás csak kivonatból ismert [nem ellenőrzött].
- Az IWS-QAOA az ibm_boston gépen 144 qubiten mohó javítással kezelte a zaj okozta érvénytelen mintákat ([Bucher és mtsai 2026](https://arxiv.org/abs/2604.02083)).

**Ráfordítás.** Ingyenes, kb. egy hét. QPU nem kell.

**Ha igen / ha nem.**

- **Ha az R2/R3 a QAOA-mintákon egyértelműen veri ugyanezt a kontrollokon,** a QAOA-korrelációk túlélnek a részben sérült lövésekben, és az utószűrés valódi információt dob ki. Ez minden one-hot QAOA-ra újrahasznosítható, számszerű eredmény.
- **Ha a többlet eltűnik,** a nyereség tisztán klasszikus. Ez kijelöli azt a tisztességes alapvonalat, amelyet minden one-hot hardveres állításnak meg kell haladnia, és az exp3-at kiegészíti azzal, hogy a javítást és az 1-optot szétválasztja.

**Forrás.** `tavoli_teruletek.md` 3. híd; `qaoa_modszer_javitasok.md` Q4 (M15).

### 4. Közös mérőszámkeret nélkül a +3,0 pont nem értelmezhető

*Kérdés: 1 (javítás).*

**Mit csinálnál.** Minden megoldóra ugyanazt a táblát készítsd el:

- **Valószínűségek:** P(érvényes), P(opt | érvényes), és a kettő szorzata, a lövésenkénti P(opt). Csak ez utóbbi számít az időben mért megoldáshoz.
- **Bizonytalanság:** lövésszinten Wilson- vagy Clopper–Pearson-intervallum, efölött klaszteres bootstrap a példányokon, a randomizációkon és a jobokon.
- **TTS₉₉ = t_run · ln(0,01)/ln(1 − p),** a kidobott lövéseket is felszámolva. A hangolás ideje az adott módszert terheli: a rámpa és a λ kiválasztása a QAOA-t, a hőmérséklet hangolása az SA-t.

Az alapvonal-létra:

- pontos optimum (teljes leszámolás, MILP);
- egyenletes érvényes tipp (1/81 = 1,23%);
- elutasítás nélküli tipp (6,25%); mondd ki, hogy ez azt a tudást használja, hogy az optimum nem utasít el;
- mohó;
- 1-opt;
- hangolt SA, tabu és párhuzamos temperálás azonos költségkeretben;
- a 2. irány Gibbs-mintavevője;
- a 3. irány „véletlen + ugyanaz az utófeldolgozás” kontrollja.

A meglévő twirling nélküli mélységsort (r = 1–8) fogalmazd át a LR-QAOA „megkülönböztethető-e a véletlentől” görbéjévé: P(érvényes) a 81/4096 = 1,98%-hoz, P(opt) az 1/4096-hoz képest. Ehhez nem kell új futás.

Opcionálisan a hardveres minták CVaR_α-ját is számold az ideálishoz képest.

**A 7. futás r = 6-os döntetlenjére a jegyzetek nem adnak célzott javaslatot.** Amit adnak: a lövésenkénti hozam itt egyértelmű. A KM 3,98%-a a büntetőtagos 0,68–1,26%-a mellett 3–6-szoros, és TTS-ben ez számít, nem az utószűrt +3,0 pont. A +1,1 pontos különbség intervallumának szűkítéséhez kb. négyszer ennyi példány kellene, ez kb. 250 000 lövés, nagyjából 75 s [saját számolás]. Ez sok gépidő kevés betekintésért.

**Alap.**

- Négy irányelv a robusztus kvantum–klasszikus összevetéshez: modern pontos és heurisztikus klasszikus ellenfél, futásidő–minőség mérőszám ([Bucher és mtsai 2024](https://arxiv.org/abs/2405.07624)).
- Problémaközpontú, közösségi benchmarkok ([Abbas és mtsai 2024](https://arxiv.org/abs/2312.02279); [QOBLIB, Koch és mtsai 2026](https://arxiv.org/abs/2504.03832)).
- A paraméterkeresés ideje gyakran kimarad, pedig dominálhat; ez csak kivonatból ismert ([McGeoch 2024](https://arxiv.org/abs/2411.08860)).
- A futásidő-előnyös állítások az elszámolás módjától függenek: a BF-DCQO előnye működési alapú definícióval eltűnik ([Tuziemski és mtsai 2026](https://arxiv.org/abs/2510.06337)).
- A LR-QAOA 24 QPU-n vizsgálta, mikor válik a kimenet a véletlentől megkülönböztethetetlenné ([Montañez-Barrera és mtsai 2025](https://arxiv.org/abs/2502.06471)).
- A zajos minták CVaR-ja korlátot ad a zajmentes várható értékre, a rétegfidelitáshoz kötött mintaszámmal ([Barron és mtsai 2024](https://arxiv.org/abs/2312.00733)).
- Ugyanez az ansatz (W-kezdés, XY-gyűrű) egy másik alkalmazásban aszimptotikus lövésskálázási mérőszámot használ ([Stewart és mtsai 2026](https://arxiv.org/abs/2609.31077)).
- A napok közti drift miatt a különböző napok eredményei nem vonhatók össze ([2201.02899](https://arxiv.org/abs/2201.02899) [nem ellenőrzött]). A klasszikus TTS-definíció forrása (Rønnow és mtsai 2014) [nem ellenőrzött].

**Ráfordítás.** Ingyenes, 2–4 nap, részben írás. QPU nem kell.

**Ha igen / ha nem.**

- **Ha a KM lövésenkénti TTS-e** a felszámolt eldobással is veri az egyenletes érvényes tippet és a büntetőtagost, de az 1-optot nem, a védhető állítás ez: „ilyen feltételek mellett a QAOA-minták csökkentik a klasszikus munkát”. Nem az, hogy „a QAOA veri az SA-t”.
- **Ha az egyenletes érvényes tippet sem veri,** a hardveres futások zajjellemzések, nem optimalizálás, és így is közölhetők.

A keret mindkét esetben a beszámoló gerince lesz.

**Forrás.** `qaoa_modszer_javitasok.md` Q3 (M12–M14) és Q2 (M9); `vezetek_nelkuli_alkalmazas.md` 2. szakasz; `zaj_es_hardver.md` 5. szakasz.

### 5. Az idő drágább a kapunál: hol fáj a várakozás, és mennyi faragható le

*Kérdés: 1 (javítás).*

**Ami már megvan** (`ALLAPOT.md`):

- A kétszer széthúzott KM r = 3 érvényes aránya 38,6%-ról 17,4%-ra esik, miközben az ugyanilyen hosszú, kétszer annyi CZ-t tartalmazó r = 6 19,5%-ot ad.
- Az XpXm DD rontott, az XY4 semleges volt.
- A pontos vonalas keverő a rögzített gyűrűn 403 CZ, a szekvenciális 393.

**Mit csinálnál.**

1. **Költségvetés csak fordítással.** Rendeld hozzá az r = 3-as áramkör minden CZ-jét és minden µs-át a W-előkészítéshez, a költségréteghez, a keverőhöz vagy az útválasztó SWAP-okhoz.

   A meglévő számokból durván [saját számolás]: a csak-W 40 CZ, a γ = 0 r = 1 76 CZ, tehát egy keverőréteg útválasztással kb. 36 CZ. Ebből a W kb. 10%, a keverő kb. 27%, a költségréteg az útválasztással együtt kb. 60%. Ez összhangban van a qaoa jegyzet becslésével: a keverő a 393 CZ-ből nagyjából 72 logikai CZ, plusz az útválasztás [levezetés].

   Próbáld ki:
   - azt az elrendezést, ahol az interferáló párok azonos csatornás qubitjei szomszédosak;
   - a Heron tört szögű (fractional) RZZ(θ)-kapuját a ZZ-tagokra (2 CZ helyett 1 RZZ; az XY-tagokon nem nyer);
   - a nyitott út-XY keverőt: regiszterenként 2 XY-kapu a 3 helyett, a kezdőállapot ekkor (|100⟩ + √2|010⟩ + |001⟩)/2 [levezetés].

   Az ütemezett hosszt hasonlítsd, ne csak a CZ-számot.
2. **Aer, csak T2-zajjal.** Tedd ugyanazt a Δt várakozást három helyre:
   - az XY-rétegek határára (számítási bázis);
   - egy XY-felbontás belsejébe (forgatott bázis);
   - az áramkör végére.

   A jóslat [levezetés]: csak a forgatott bázisú várakozás rontja érdemben az érvényes arányt; a határon lévő az utószűrt P(opt)-ot rontja; a kiszivárgott sztringek 0/2-súlya szimmetrikus.
3. **QPU:**
   - a három várakozási kar és egy kontroll;
   - DD-karok: DD nélkül, szinkron XY4, és a heavy-hex részgráf 2-színezése szerint félintervallummal eltolt XY4;
   - ha az 1. lépés legalább kb. 15%-kal rövidebb ütemezést ad, a jobb fordítási változat a mostani ellen.

   A DD is jobszintű Runtime-beállítás volt az eddigi futásokban. Egy jobba csak akkor fér minden kar, ha a DD-t kliensoldalon, saját ütemező passzal teszed be. Az eltolt XY4-hez ez amúgy is kell. Ha nem így csinálod, egymás utáni jobokat futtass A/A kerettel.

**Nyitott ellentmondás, amit előbb tisztázz.** A zaj jegyzet levezetése szerint az egyszerre adott X-impulzusok nem fókuszálják újra a szomszédok ZZ-jét, mert (X⊗X)(Z⊗Z)(X⊗X) = Z⊗Z. Egy keresési kivonat szerint viszont a mindkét qubitre adott X újrafókuszál, talán időben eltolva. Ezt a szinkópált DD cikkében ellenőrizd. Az is [nem ellenőrzött], hogy a Heron hangolható csatolói erősen elnyomják a statikus ZZ-t. Az eltolt és a szinkron DD összevetése ezt is eldönti.

**Alap.**

- IBM-eszközökön a robusztus UR- és QDD-sorozatok verik a többit. Az XY4 és a CPMG hangolt impulzusközzel majdnem utoléri őket, és az optimális köz jóval a minimum fölött van ([Ezzell és mtsai 2023](https://arxiv.org/abs/2207.03670)).
- A ZZ csak akkor halmozódik, ha a két qubit egyszerre várakozik ([szinkópált DD](https://arxiv.org/abs/2403.07836) [nem ellenőrzött]).
- Az eltolt és a környezetfüggő DD jobb a szabványosnál ([Niu és mtsai 2024](https://arxiv.org/abs/2403.05391) [nem ellenőrzött]; [Seif és mtsai](https://arxiv.org/abs/2403.06852): +18,5% rétegfidelitás [nem ellenőrzött]).
- 65%-kal hosszabb kapuk mellett az EPLG 95%-kal nőtt ([Lozano Palacio és mtsai 2025](https://arxiv.org/abs/2510.16915) [nem ellenőrzött]).
- A tört szögű (fractional) kapuk egyes hibacsökkentési funkciókkal nem kompatibilisek ([IBM-dokumentáció](https://quantum.cloud.ibm.com/docs/en/guides/fractional-gates) [nem ellenőrzött]).
- Az útválasztás drasztikusan rontja a túlélést ([Streif és mtsai 2021](https://arxiv.org/abs/2011.06873)).
- SWAP-hálózatos útválasztás heavy-hexen ([Weidenfeller és mtsai](https://arxiv.org/abs/2202.03459) [nem ellenőrzött]).

**Ráfordítás.**

- Fordítás: 1–2 nap, ingyenes.
- Aer: 2–3 nap.
- QPU: a várakozás és a DD kb. 28 000 lövés ≈ 10 s; a fordítási változat 15 példányon, 2 karral kb. 61 000 lövés ≈ 20 s [saját számolás].

**Ha igen / ha nem.** A konkrét cél: a nyers P(opt) a 6,25% fölé.

A 6. futás példányain, 13,7%-os utószűrt P(opt) mellett ehhez kb. 46%-os érvényes arány kellene. A twirling nélküli mélységsor alapján (269 CZ: 45,5%, 393 CZ: 37,9%) ez nagyjából 270 CZ-nyi hibaköltségnek felel meg a mostani 393 helyett [saját számolás]. A 7. futás nehezebb példányain (utószűrve 10,9%) ennél is több kellene.

- **Ha sikerül,** ez az első hardveres eredményed, amely lövésenként veri a triviális tippet.
- **Ha nem,** egy mért idő- és CZ-költségvetés akkor is beszámolóábra, és a várakozási kísérlet közvetlenül teszteli a forgatott bázis mechanizmusát. Ha a határon lévő várakozás is rontja az érvényes arányt, az nem markovi vagy TLS-zajra, illetve a DD mellékhatására utal.

**Forrás.** `zaj_es_hardver.md` 3. szakasz és a 6. szakasz tervtáblája (Z6, F1, F3, F4); `qaoa_modszer_javitasok.md` Q1 (M0, M1).

### 6. A mostani 12 qubites példányokban az elutasítás alig számít

*Kérdés: 2 (továbblépés), 3 (spin-1 spinüvegek, játékelmélet).*

**Mit csinálnál.** A 6,25%-os tipp azért erős, mert 12 qubiten az optimum a vizsgált magok közül csak 3/65-ben utasít el, és a 15 hardveres példány egyikén sem. 18 qubiten már 37/42-ben (`ALLAPOT.md`). A kiinduló cikkben ugyanez volt a gyenge pont: ott γ = 2·max β mellett az elutasítás lényegében sosem optimális ([Nemkin és mtsai](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf)).

**A spin-1 leképezés.** A tavoli jegyzet levezetése szerint s ∈ {+1, −1, 0} választással (1. csatorna, 2. csatorna, elutasítás) a D2D-költség pontosan egy spin-1 Blume–Emery–Griffiths-modell:

- bilineáris, bikvadratikus és csatorna-aszimmetria taggal;
- γ a kristálytér.

A jegyzet ezt három példányon az `all_costs` ellen számszerűen ellenőrizte (a legnagyobb eltérés 0,0) [levezetés].

**A söprés.** Söpörd végig a `GAMMA_MULT`-ot (és a csatorna-aszimmetria skáláját) p = 4–8 párra, pontonként 20 példánnyal. Ha az elutasítást még erősebben akarod versenyeztetni, a γ_k-t a pár összesített interferenciájának egy kvantiliséből is állíthatod, úgy, hogy a párok 10–50%-a essen ki. Mérd:

- az optimumban elutasított párok arányát;
- az 1-opt lokális minimumok számát és medenceméretét;
- a rámpa mentén a legkisebb spektrális rést az érvényes altérben (3⁷ = 2187 állapotig egzakt diagonalizálással);
- az 1-opt, az SA és a LR-QAOA P(opt)-ját.

**Játékelméleti kép.** Kooperatív hasznossággal (a kapott és az okozott interferencia együtt) a kiosztás pontos potenciáljáték, amelynek potenciálja a te költséged [levezetés]. Így az 1-opt lépés legjobb válasz, az 1-opt minimum pedig tiszta Nash-egyensúly.

**Medencetömeg.** A QAOA-kimenet medencetömege annak valószínűsége, hogy egy minta az optimum medencéjébe esik. Ez a QAOA + 1-opt hibrid természetes sikermérője. Az `exp6_hardness.log` szerint ideálisan a QAOA r = 12 → 1-opt hibrid és az egyenletes kezdésű 1-opt aránya m = 2-nél 1,13–1,40, nagyjából p-vel nőve (p = 4-en 1,14, p = 10-en 1,40) [saját számolás a naplóból]. Ezt a medencetömeg magyarázhatja. Egy r = 12-es minta azonban kb. 1800 CZ, tehát ez csak ideális jelenség.

**Alap.**

- A spin-1 Ghatak–Sherrington-üveg fázisdiagramjában egy folytonos és egy elsőrendű vonal trikritikus pontban találkozik ([Crisanti & Leuzzi 2005](https://arxiv.org/abs/cond-mat/0504677); kivonatszintű [nem ellenőrzött]).
- A klaszteresedési és kondenzációs átmenetek jelzik, hol kezdenek elbukni a lokális algoritmusok ([Krzakala és mtsai 2007](https://arxiv.org/abs/cond-mat/0612365)).
- Lapos alacsony energiájú tájképen az optimalizált adiabatikus algoritmus négyzetes gyorsulást ad egy sor MCMC-módszerhez képest ([Cain és mtsai](https://arxiv.org/abs/2306.13123)).
- Potenciáljátékok ([Monderer & Shapley 1996](https://tildesites.bowdoin.edu/~mirfan/files/3210/Monderer_Shapley_1996_Potential%20Games.pdf)); csatornakiosztás potenciáljátékként ([Nie & Comaniciu](https://arxiv.org/abs/cs/0602019), keresési szint).
- Az „elsőrendű átmenet → exponenciálisan kicsi rés” lépés (Jörg és mtsai 2010) [nem ellenőrzött]. A nehézségi csúcs jóslata erre épül, ezért használat előtt ellenőrizd.

**Ráfordítás.** Szimuláció, 2–3 hét. QPU nem kell.

**Ha igen / ha nem.**

- **Ha van nehézségi csúcs,** kapsz egy fizikailag megalapozott példánygenerátort, és megnézheted, ott szűkül vagy nő-e a rés a QAOA és a lokális keresés között.
- **Ha ezeken a méreteken nincs csúcs,** a mostani példányok könnyű fázisban vannak. Ez hivatkozható indok a példányosztály megtartására vagy cseréjére.
- **Ha kevés az egyensúly és egy medence dominál,** ez megmagyarázza, miért erős az 1-opt.
- **Ha sok az egyensúly, de a lokális keresés mégis sikeres,** a medencegeometria a kulcs.

A generátor nyilvános, QOBLIB-szerű példánykészletté is bővíthető.

**Forrás.** `tavoli_teruletek.md` 5. és 7. híd; `vezetek_nelkuli_alkalmazas.md` 1., 3. és 5. szakasz.

### 7. MCMC-javaslatként az érvénytelen minta csak elutasított lépés

*Kérdés: 2 (továbblépés), 3 (kvantummal segített MCMC).*

**Mit csinálnál.** Egy rövid KM-áramkör, amelyet a lánc aktuális bázisállapotából indítasz, Metropolis–Hastings-javaslatot ad: Q(s′|s) = |⟨s′|U|s⟩|².

- **Szimmetrikus javaslat.** Palindrom rétegsorrenddel, például a költség(γ/2) · keverő(β) · költség(γ/2) sorrend ismétlésével, a generátorok valós szimmetrikusak. Így U = Uᵀ, és a javaslat szimmetrikus az érvényes halmazon. Ekkor az MH a pontos Gibbs-eloszlást adja, bármilyenek is a szögek [levezetés; a qaoa jegyzet szerint numerikusan ellenőrizendő].
- **Egy ismétlés nem elég.** Ebből az alakból egyetlen ismétlés triviális: bázisállapotból indítva az első költségréteg globális fázis, az utolsó pedig nem változtat a mérési valószínűségeken. Q így nem függ γ-tól, és regiszterenkénti független lépésekre esik szét, ami tisztán klasszikus [saját számolás]. A legkisebb értelmes áramkör a keverő–költség–keverő, ami szintén palindrom, vagy a fenti alak legalább kétszer ismételve. Numerikusan ellenőrizd, hogy Q függ-e γ-tól.
- **Hardveren** az érvénytelen mérés egyszerűen elutasított lépés, vagyis a mostani kb. 1/3-os érvényes arány elfogadási aránnyá válik.

A lépések:

1. **Szimuláció p = 4–7-re.** Építsd fel Q-t néhány beállítással, és számold az MH spektrális rését alacsony hőmérsékleten. Hasonlítsd három javaslathoz: a lokálishoz (egy regiszter hőfürdős újrasorsolása), az egyenleteshez és Christmannék klasszikus, „kvantum-ihlette” javaslatához. Illeszd a rés-kitevőt 3^p-ben.
2. **Zaj.** Adj hozzá amplitúdócsillapítást és kiolvasási hibát, és mérd, mennyire tér el az állandósult eloszlás a pontos Gibbstől, mert a T1 megtöri a szimmetriát. Optimalizálásnál a találati idő számít, nem a stacionaritás.
3. **QPU.** Egy empirikus javaslatmátrix elég: 81 kezdőállapot × kb. 250 lövés, 1–2 példányon. A láncot utána klasszikusan futtatod.

**Alap.**

- Layden és mtsai ([Nature 2023](https://arxiv.org/abs/2203.12497)):
  - a spektrális rés ∝ 2^(−kn), ahol k ≈ 0,264 a kvantumjavaslatra, 0,94 a lokálisra és 0,948 az egyenletesre;
  - n = 3–10, hardveresen n = 10 az ibmq_mumbai gépen;
  - az előny T ≲ 1-nél jelenik meg, a hibák csak lassítják a konvergenciát.
- QAOA-típusú javaslatokkal négyzetes gyorsulást állítanak ([Nakano és mtsai 2024](https://arxiv.org/abs/2305.08789)).
- A javaslat klasszikus tenzorhálós szimulációja is megtarthat skálázási előnyt, tehát kis méreten az előnyhöz nem feltétlenül kell kvantumeszköz ([Christmann és mtsai 2025](https://arxiv.org/abs/2411.17821)).
- A gyorsuláshoz finomhangolt kvencsek kellenek, és a legrosszabb esetben a rés O(2^(−N)) ([Orfi & Sels](https://arxiv.org/abs/2408.07881); [Orfi & Sels](https://arxiv.org/abs/2403.03087)).
- Kényszeres precedens: MIS 117 IBM-qubiten, de ezeket a példányokat a CPLEX könnyen megoldja ([Marshall és mtsai 2026](https://arxiv.org/abs/2602.06171)).

**Ráfordítás.** Szimuláció, 2–4 hét. QPU opcionális: 20 000–40 000 lövés ≈ 8–15 s [saját számolás]. A tavoli jegyzet 30–60 s-ot becsült, de az a korábbi csomagok teljes idejéből jött, nem a lövésszámból.

**Ha igen / ha nem.**

- **Ha a kvantumjavaslat rés-kitevője alacsony hőmérsékleten veri a lokális javaslatét,** a kényszermegőrző áramkör ott is hasznos mintavevő, ahol optimalizálóként gyenge. Ez pozitív, közölhető átkeretezés.
- **Ha nem,** az eredmény összhangban van Orfi és Sels korlátaival, és egy one-hot változatot dokumentál hardverközeli zajelemzéssel.

Mindkét esetben a „verje az 1-optot” mérce helyére egy becsületes mintavételi mérce kerül.

**Forrás.** `qaoa_modszer_javitasok.md` Q4 (M17); `tavoli_teruletek.md` 8. híd.

## További irányok röviden, ugyanazokkal a mezőkkel

| # | Irány (kérdés) | Mit csinálnál | Alap | Ráfordítás, QPU | Eredmény mindkét esetben | Forrás |
|---|---|---|---|---|---|---|
| 8 | Előrejelző, keretérzékeny szivárgásmodell (1) | A bukott exp(−λ·N_CZ) helyett Streif zárt alakja, regiszterenkénti q-val. A formulában benne van az 1,98%-os padló és a visszalépés. A homogén q kb. 8,1% (alap), 11,6% (twirl), 15,4% (széthúzott), 12,1% (IonQ) [levezetés]. Utána Aer-ben minden hibahelyre és Pauli-hibára a kilépési valószínűség (kb. 400 CZ × 15 Pauli, laptopon) | [Streif és mtsai 2021](https://arxiv.org/abs/2011.06873) (a képletet vesd össze a PRA-változattal); rétegfidelitás, EPLG ([McKay és mtsai](https://research.ibm.com/publications/benchmarking-quantum-processor-performance-at-scale), számok [nem ellenőrzött]) | Streif-újraillesztés 1 nap, keretmodell 3–5 nap, ingyenes; az 1. és az 5. irány Aer-kódjára épül. 0 s | Ha visszaadja az alap, a twirl, a széthúzott és az IonQ értékeit, egy előre rögzíthető jóslatot ad a QPU-hullámhoz. Ha nem, megmutatja, melyik fizika hiányzik (ZZ, TLS). Mintavételi zajon belüli jóslatot az ALLAPOT szerint ne célozz ebben a félévben | `zaj_es_hardver.md` 4. sz. |
| 9 | Melegindítású XY-keverő, IWS-QAOA (2) | Regiszterenként az 1-opt- vagy SA-megoldás felé torzított kezdőállapot, olyan keverővel, amelynek ez az alapállapota. A torzítást a mintákból iterálod. Szándékosan nem optimális melegindítással is futtasd | Nagyságrendekkel nagyobb P(opt) Max-k-Cut-on és TSP-n, 144 qubit az ibm_boston gépen ([Bucher és mtsai 2026](https://arxiv.org/abs/2604.02083)); [do Carmo és mtsai 2025](https://arxiv.org/abs/2504.19934); illesztés ([He és mtsai 2023](https://arxiv.org/abs/2305.03857)) | Szimuláció 1–2 hét (a keverő áramkörét a teljes cikkből kell kiolvasni). Opcionális QPU: 15 példány × r = 1, 2 ≈ 20 s | Ha a felszámolt klasszikus költséggel és rossz melegindítással is nő a P(opt), közvetlenül támadja a mélységigényt. Ha csak jó melegindítással nő, a nyereség triviális, és ezt ki kell mondani | `qaoa_modszer_javitasok.md` Q1 (M2), Q4 (M18) |
| 10 | Klasszikus Ising- vagy Potts-gép mint kontroll (3) | Ugyanazokon a példányokon: ballisztikus szimulált bifurkáció a one-hot büntetőtagos QUBO-n λ-söpréssel, natív 3 fázisú Potts-oszcillátor és domain-wall. Mérd a nyers érvényes arányt, a P(opt\|érvényes)-t és a nyers P(opt)-ot | Max-3-Cut-on a magasabb rendű felírás simább tájképet ad a one-hotnál ([De Prins és mtsai 2025](https://arxiv.org/abs/2508.00565)); Potts-modell QUBO-ban ([Okada és mtsai](https://arxiv.org/abs/1904.01522), keresési szint) | numpy, 1–2 hét. 0 s | Ha a klasszikus analóg is „nagy nyers, kicsi utószűrt rést” ad, az 1–2. fő eredményed felírási hatás, és nem a kvantumkeverésnek kell tulajdonítani. Ha nem, a minta a koherens keverésre jellemző, és ez erősebb állítás | `tavoli_teruletek.md` 6. híd |
| 11 | A redundancia ára: domain-wall, bináris, qutrit (1, 3) | m = 2-nél a domain-wall 2 qubit/pár: 00/10/11 érvényes, 01 érvénytelen. Az indikátorok lineárisak, a költség 2-lokális marad [levezetés]. Hasonlítsd a one-hothoz azonos N-nél: ideális P(opt), fordított CZ, zajos szimuláció. Számold ki a qutrit megtérülési pontját is (elutasítás = \|0⟩, így a T1 „biztonságos” hiba [levezetés]) | [Chancellor 2019](https://arxiv.org/abs/1903.05068); a domain-wall a D-Wave-en veri a one-hotot ([Chen, Stollenwerk, Chancellor](https://arxiv.org/abs/2102.12224) [nem ellenőrzött]); tartalék állapotok ([Fuchs és mtsai 2025](https://arxiv.org/abs/2411.08594)); qutrites színezés ([Bottrill és mtsai](https://arxiv.org/abs/2308.08050)) | Szimuláció 1–2 hét. 0 s | Ha a domain-wall zajjal is nyer, 33%-kal kevesebb qubit kell. Ha a one-hot nyer, a redundancia (a hibajelzés) megéri a qubiteket, ami a 3. irány kódképét erősíti | `qaoa_modszer_javitasok.md` Q1 (M3, M4); `tavoli_teruletek.md` 9. híd; `vezetek_nelkuli_alkalmazas.md` 3. sz. |
| 12 | Grover-mérce: lokális vs globális Grover-keverő (2) | Körönkénti P(opt) négy változatra: a mostani regiszterenkénti Grover-keverő, globális GM-QAOA, küszöb-QAOA és ismert optimumú Grover-keresés (81 állapotnál r = 3-on 50%, r = 7-en 99% [levezetés]). Utána körönként fordított CZ | [Bärtschi & Eidenbenz 2020](https://arxiv.org/abs/2006.00354); [Golden és mtsai 2021](https://arxiv.org/abs/2106.13860); [Benchasattabuse és mtsai 2025](https://arxiv.org/abs/2308.15442); [Choi és mtsai 2026](https://arxiv.org/abs/2606.11530) | Szimuláció, néhány nap. 0 s | Ha a strukturált keverő körönként rosszabb a struktúrálatlan Grovernél, ezeken a méreteken nem használja ki a struktúrát, és ez hivatkozható állítás. Ha jobb, közvetlen bizonyíték, hogy kihasználja | `tavoli_teruletek.md` 4. híd; `qaoa_modszer_javitasok.md` Q1 |
| 13 | Kényszermegőrző RQAOA (2) | r = 1–2 QAOA-ból ⟨n_{i,c}⟩ és a regiszterek közti korrelációk. A legpolarizáltabb párt rögzíted, a regiszterét törlöd, és rekurzió. Hasonlítsd a sima QAOA-hoz, az 1-opthoz és az SA-hoz N függvényében | Konstans mélységű QAOA színezésen alig veri a véletlent, az RQAOA 300 qutritig veri az SDP-kerekítést ([Bravyi és mtsai 2022](https://arxiv.org/abs/2011.13420)); vezeték nélküli 4×4 ([Chen és mtsai 2026](https://arxiv.org/abs/2602.07483)) | Szimuláció 2–3 hét. QPU legfeljebb az első lépésre | Ha jobban skálázik a sima QAOA-nál, a legerősebb publikált kényszeres irány átvihető. Ha nem, valószínűleg a teljes interferenciagráf az ok | `qaoa_modszer_javitasok.md` Q2 (M8); `vezetek_nelkuli_alkalmazas.md` 1. sz. |
| 14 | Alkalmazási oldal: valódi SINR-cél, keretek közti melegindítás, robusztusság (2, 3) | Három rész: (1) a valódi összráta vagy SINR-küszöb HUBO-ként; a kapus QAOA a magasabb rendű fázistagokat natívan kezeli; mérd a helyettesítő cél hibáját. (2) Gauss–Markov fading ρ korrelációval: az előző keret szögeinek és állapotának újrahasznosítása egy melegindított SA ellen. (3) Forgatókönyv-átlagolt β | Bináris → HUBO ([Sano és mtsai 2023](https://arxiv.org/abs/2208.05181)); Dicke-XY a CBRS-ben, 24 qubit ([Min és mtsai 2026](https://arxiv.org/abs/2601.16396)); fordított hőkezelés ([IoT-ResQ](https://collaborate.princeton.edu/en/publications/warm-started-quantum-sphere-decoding-via-reverse-annealing-for-ma/)) | Szimuláció, irányonként 2–3 hét. 0 s | Számszerű helyettesítési hiba. ρ ≥ 0,9-nél legalább 2× kevesebb lövés a hideg indításhoz képest egy becsületes melegindított SA mellett, vagy tiszta „nem” | `vezetek_nelkuli_alkalmazas.md` 3. és 5. sz. |
| 15 | Kapcsolódó irodalom, gyors „nem” válaszokkal (3) | DQI-szerkezetellenőrzés: a sűrű teljes gráf miatt a kódtávolság d ≤ 3, ℓ ≤ 1 [levezetés]. Rydberg-MWIS G□K₂-re küszöbölt interferenciával. OGP-közelítés: a teljes gráf miatt a lokalitási korlátok üresek. ML-mintavevők | [Jordan és mtsai 2025](https://arxiv.org/abs/2408.08292); [Parekh 2025](https://arxiv.org/abs/2509.19966); [Ebadi és mtsai 2022](https://arxiv.org/abs/2202.09372); [Nguyen és mtsai 2023](https://arxiv.org/abs/2209.03965); [Farhi, Gamarnik, Gutmann](https://arxiv.org/abs/2004.09002); [Angelini & Ricci-Tersenghi](https://arxiv.org/abs/2206.13211) | DQI 2–3 nap, Rydberg 2–4 hét szimuláció, a többi irodalom. 0 s | Várhatóan tiszta „nem” a kapcsolódó munkák fejezetébe. Meglepetés lenne, ha egy átfogalmazás d > 3-at adna, vagy ha a G□K₂ egységkorong-gráf lenne | `tavoli_teruletek.md` 10–13. híd |

## Amit nem érdemes csinálni

A jegyzetek és a projekt fájljai alapján ezekre ne költs időt:

- **Globális GM-QAOA vagy küszöb-QAOA.** Bizonyítottan legfeljebb négyzetes gyorsulást ad, a többszörösen vezérelt fázis heavy-hexen mély, és numerikusan kikap a strukturált keverőktől ([Golden és mtsai 2023](https://arxiv.org/abs/2202.00648)).
- **Áramkör közbeni szimmetria-ellenőrzés IBM-en** ([Botelho és mtsai 2022](https://arxiv.org/abs/2108.10927)). Minden réteg regiszterenként megőrzi a súlyt, így csak a visszalépést fogná meg, és közben várakozást ad hozzá, ami a legdrágább hibaforrásod. Az Open Plan dinamikus áramköreit amúgy sem ellenőrizte senki.
- **A széthúzott futás bemutatása ZNE-ként.** A várakozás a fázisvesztést sokkal jobban erősíti, mint a kapuzajt, így a ZNE egyenletes zajszorzási feltevése nem teljesül.
- **Szimmetria-kiterjesztés, virtuális desztilláció, TREX, ZNE, PEC.** Ezek várható értéket adnak, mintát nem ([Cai és mtsai](https://arxiv.org/abs/2210.00921)).
- **Iceberg-kód és Streif bitfordító kódja IBM-en.** A kód 36 qubitet kérne, a kb. 400 CZ-s áramkörön a többletköltség megfizethetetlen. Csak ioncsapdán vagy Aer-ben ([Self és mtsai 2024](https://arxiv.org/abs/2211.06703); [He és mtsai 2025](https://arxiv.org/abs/2409.12104)).
- **ADAPT-QAOA és ellendiabatikus tagok.** Drágák, és kényszermegőrző változatukról a jegyzetek nem találtak irodalmat.
- **Ami már kész:** a kiolvasáskorrekció újra, az r-sorozat, a méretenkénti rámpa, a további CVaR-tanítás és a GNN-alapú paraméterjóslás (a rögzített rámpa tanítás nélkül is átvihető).
- **Az r = 6-os hardveres döntetlen intervallumának szűkítése** (kb. 75 s [saját számolás]).

## Javasolt sorrend három hullámban

Mindhárom hullám a betekintés/ráfordítás arányt követi, és minden QPU-kar az előző hullámok eredményéhez kötött.

**A gépidő átszámítása [saját számolás].** Az 1., 3., 6. és 7. futás elszámolásából: kb. 0,28–0,34 ms/lövés, plusz kb. 2 s/job. Kerekítve kb. 0,3 s / 1000 lövés + 2 s jobonként. Ezek a jobok mind 2048 lövés/áramkörrel mentek, így a sok 250 lövéses randomizáció és a széthúzott áramkör drágább lehet. Ezért adok mindenhol sávot.

### 1. hullám: ingyenes, a meglévő adatokon (kb. 3–4 hét)

| Sorrend | Lépés | Irány | Munka |
|---|---|---|---|
| 1 | Súlyhisztogram a sekély twirlinges és twirling nélküli párokon; az [arXiv:2610.01466](https://arxiv.org/abs/2610.01466) elolvasása; célzott keresés a Z-twirlre | 1 | 1 nap |
| 2 | CZ- és időköltségvetés fordítással; RZZ, út-XY, elrendezés | 5 | 1–2 nap |
| 3 | Streif-újraillesztés | 8 | 1 nap |
| 4 | Regiszterszintű javítás kontrollokkal a twirling nélküli futásokon (4–7. futás és a 3. futás twirling nélküli jobja) | 3 | 1 hét |
| 5 | Termikus illesztés és egységes kitevők | 2 | 1 hét |
| 6 | Mérőszámkeret, alapvonal-létra, LR-QAOA-görbe a meglévő mélységsorból | 4 | 2–4 nap |

### 2. hullám: szimuláció (kb. 6–8 hét)

| Sorrend | Lépés | Irány | Munka |
|---|---|---|---|
| 1 | Aer-abláció (twirl-változatok, a várakozás helye, DD), és ebből előre rögzített, hash-elt jóslatok a 3. hullámra | 1, 5, 8 | 1 hét |
| 2 | Példánynehézségi söprés (spin-1 modell, egyensúlyok, spektrális rés) | 6 | 2–3 hét |
| 3 | QeMCMC: spektrális rés és zajtorzítás | 7 | 2–4 hét |
| 4 | Potts- és SB-kontroll | 10 | 1–2 hét |
| 5 | IWS-QAOA rossz melegindítással is | 9 | 1–2 hét |
| ha marad idő | Redundancia, Grover-mérce, RQAOA, alkalmazási oldal | 11–14 | – |

### 3. hullám: QPU, előre rögzített jóslatokkal

Ahol lehet, egy kísérlet egy job legyen, összefésült karokkal és SPAM-áramkörökkel. Twirl és DD csak ott legyen, ahol az a kar. A twirl és a DD az eddigi futásokban jobszintű Runtime-beállítás volt. Egy jobba ezért csak kliensoldalon épített karokkal férnek (előre randomizált áramkörök, saját DD-passz). Ha nem így építed őket, egymás utáni jobok kellenek A/A kerettel, jobonként kb. +2 s-mal. A jóslatot hash-sel rögzítsd beküldés előtt, ahogy eddig. A gyűrű kiválasztását közöld, mert a lánc megválasztása 40–70%-kal mozgatja az EPLG-t ([Lozano Palacio és mtsai 2025](https://arxiv.org/abs/2510.16915) [nem ellenőrzött]).

| Job | Tartalom | Feltétel | Lövés | Idő [saját számolás] |
|---|---|---|---|---|
| Q1 | 4 twirl-kar, 3 várakozási kar, kontroll, 2 DD-kar, SPAM | Az Aer-jóslatok rögzítve | kb. 70 000 | 20–35 s egy jobban; kb. 30–45 s öt egymás utáni jobbal |
| Q2 | A Q1 kulcskontrasztja (twirl nélkül vs Pauli-twirl, forgatott bázisú várakozás) más napon és másik gyűrűn | Q1 után; a twirl- és a DD-hatás eddig egy napon, egy gyűrűn jelent meg | kb. 20 000 | 8–12 s |
| Q3 | A jobb fordítási változat a mostani r = 3 ellen, 15 példányon | Az 1. hullámban legalább kb. 15%-kal rövidebb ütemezés | kb. 61 000 | 15–25 s |
| Q4 | QeMCMC empirikus javaslatmátrix | A szimulációban rés-előny | 20 000–40 000 | 8–15 s |
| Q5 | IWS r = 1, 2, 15 példányon (opcionális) | A szimulációban nyereség rossz melegindítással is | kb. 61 000 | 15–25 s |
| **Összesen** | | | **kb. 230 000–250 000** | **kb. 70–125 s; tartalék 125–180 s** |

Két tervezési tény:

- **A keret 28 napos gördülő ablak** (`ALLAPOT.md`). Az 1–5. futás 287 s-a ezért nagyjából 2026-12-16 és 12-18 között visszajön, a 6–7. futás 63 s-a 12-22 és 12-23 körül [saját számolás]. Ha a Q1 csúszik, decemberben bőven lesz idő a Q3–Q5-re és egy második napi ismétlésre.
- **Az IonQ-n** először a csak-W megismétlése érdemes, hogy kiderüljön, tartós-e a hibás qubit. Ez az Open Quantum 90 napos megújulásából vagy IonQ-kutatói kreditből mehet, nem az IBM-keretből.
