# Első hullám: gépidő nélküli újraelemzések (2026-11-26)

A `reports/Kényszermegőrző QAOA új kutatási irányok.md` első hullámának öt elemzése. Mindegyik a meglévő hardveres countsokon vagy ideális szimuláción fut, gépidő nélkül. A részletek, szkriptek és JSON-ok a mappák `*.md` fájljaiban vannak:
- `twirl_streif/`
- `cz_ido/`
- `javitas/`
- `termikus/`
- `merokeret/`

Az R2-javítás 6. futásbeli értékét független kóddal újraszámoltam: R0 5,20%, R2 10,05% lövésenként, egyezik.

## Röviden

- **A KM a gépen lövésenként 3–6-szor több optimumot ad**, mint az egyenletes érvényes tipp (3,7×) vagy a büntetőtagos változatok (3,1–5,8×, a 7. futás 15/15 példányán).
- **A TTS₉₉-hez 99 lövés kell.** Ez darabszámban kevesebb, mint az 1-opt újraindításainak kiértékelése (134–245) vagy a hangolt SA (250). A leszámolás (81), az elutasítás nélküli tipp (71) és a tabu (84) viszont jobb, időben pedig a klasszikus nyer (≈30 ms QPU vs < 1 ms CPU).
- **A kidobott lövésekben van QAOA-információ.** Az egyetlen hibás regiszter legjobb válaszos javítása (R2) a lövésenkénti hozamot kb. kétszeresére emeli (5,2 → 10,1%). Ez +8,3 pont [7,4; 9,3] a javítási szabály saját hozamához képest.
- **Egy triviális klasszikus eljárás ugyanilyen javítással is 12,5%-ot ad:** 3 pár elutasítás nélkül, véletlen csatornán, a 4. pár legjobb válasszal, ugyanazzal a 3 kiértékeléssel. Ezeken a példányokon ez pontosan 1/8, mert az optimum egyedi és nem utasít el. A javított KM tehát ezt sem éri el. 1-opt folytatással a QAOA-többlet ≈ 0.
- **A twirling-büntetés nem koherens XY-hiba, és csak kis részben T1-szimmetrizálás.** Egy nagy, CZ-számmal arányos 0 → 1 többlet marad. Az oka nyitott.
- **A gyűrű-keverős áramkört fordítással nem lehet tovább javítani.** A 393 CZ 59%-a útválasztás. Egyik változat sem viszi a nyers P(opt)-ot 6,25% fölé.
- **A mérettel romlás nagyrészt entrópikus, de nem rögzített hőmérsékleten:** a QAOA r ≥ 4-nél a mérettel hűl. Az előre rögzített fix-T_eff jóslat megbukott.

## 1. Twirling-mechanizmus és Streif-illesztés (`twirl_streif/`)

Twirlinges − twirling nélküli, regiszterenkénti súlyfrakciók, százalékpont, 95% CI. Az A/A-padló ±0,3 pont.

| áramkör | ΔP0 mért | ΔP0, (b) jóslat | ΔP2 mért | ΔP2, (b) jóslat |
|---|---|---|---|---|
| csak W (40 CZ) | +0,13 [−0,16; +0,38] | −0,09 | +0,62 [+0,34; +0,88] | +0,17 |
| KM r = 3 (393 CZ) | −1,24 [−1,64; −0,82] | −0,88 | +6,13 [+5,61; +6,64] | +1,40 |
| KM r = 6 (807 CZ) | −2,49 | −1,69 | +7,95 | +2,31 |

- **(a) Koherens, számmegőrző XY-hiba: elvetve mint fő ok.** Ennek ΔP0 = ΔP2 = 0-t kellene adnia, megőrzött paritással. A mért ΔP2 nagy, a regiszterparitás −4,9 pontot változik.
- **(b) T1-szimmetrizálás: a ΔP0-t jól adja, a ΔP2-t 3–7-szer alábecsüli.** r = 3-on a mért ΔP2 a teljes szimmetrizálás felső korlátját is meghaladja.
- **Maradék:** egy felfelé ható (0 → 1) többlet, kb. 1,3·10⁻³ qubit-CZ-nként. Ez kb. tízszerese a T1-ből várhatónak, és nem a qubitek T1-étől függ.
  - Hipotézis, nem tesztelt: a CZ-hibák a twirl keretében a logikai |00⟩-ra kerülnek, vagy a twirl egyqubites kapuinak hibája okozza.
- **Streif-féle túlélés.** Egy regiszterre f(p) = (1−p)³ + 2p²(1−p), ellenőrzés: p = ½-nél 81/4096.
  - A legjobb modell (1 − 2p) = exp(−c₀ − αN − βt). Twirlinggel α = 5,6·10⁻⁴/CZ, nélküle 3,4·10⁻⁴/CZ, β ≈ 0,005/µs. A twirling tehát a CZ-nkénti rátát kb. 1,65-szörösére emeli, az időtagot nem.
  - A széthúzott áramkör esését egyik modell sem adja ki: aktív áramkörben az idő kb. 2,5–3-szor többet ront, mint tiszta várakozásban.
  - Ez utólagos illesztés.
- **Irodalom.**
  - Az arXiv:2610.01466 (Nguyen és mtsai) a (b) elméleti megfelelője, csak szimulációval.
  - Számmegőrző áramkörhöz igazított twirlt nem találtunk. A legközelebbi a Tsubouchi és mtsai, arXiv:2405.07720.

## 2. CZ- és időköltségvetés (`cz_ido/`)

| Rész | tiszta CZ | marginális CZ | marginális idő |
|---|---|---|---|
| W-előkészítés | 16 | 40 | 1,3 µs |
| költségréteg | 72 | 124 | 3,9 µs |
| keverő | 72 | 229 | 8,5 µs |
| összesen | 160 | 393 (ebből 233 útválasztás) | 13,7 + 2,3 µs mérés |

- **Az elrendezés gyakorlatilag optimális.** Más kapusorrend és magasabb fordítási szint nem segít. Az `approximation_degree` a szektort sérti.
- **A nyitott út-keverő kevesebb CZ-vel jár, de ideálisan gyengébb.** 349 CZ-vel fut (keresett elrendezéssel), de az ideális P(opt)-ja kisebb: újrahangolt rámpával 13,5%, a gyűrűé 14,5%.
- **Tört szögű RZZ:** a FakeKingstonban nincs. Kézzel módosított targettel 363 RZZ jön ki; a hibája és az ideje ismeretlen.
- **46%-os érvényes arányt** csak az RZZ + út kombináció érne el, és csak a csak-CZ modellben. A nyers P(opt) egyik változattal sem megy 6,25% fölé; a legjobb becslés 5,9%.
- **Egy értelmes QPU-próba marad:** az út-keverő (−44 CZ, de csak −0,8 µs) a CZ-szám és az idő hatását választaná szét. A különbség kb. 3,5 pont, 10 példány × 2048 mintán ez kimutatható. *[2026-11-29, utólag: a Q1-ben (8. kingstoni futás) az út-keverő −2,8 pont érvényes arányt adott a jósolt +2,2 helyett, nyersen −0,8 pontot; a hardver nem igazolja. Lásd `hullam2/OSSZEFOGLALO.md`, „Q1 eredménye”.]*

## 3. Regiszterszintű javítás kontrollokkal (`javitas/`)

**Lövésenkénti P(opt), KM r = 3, %:**

| futás | R0 utószűrés | R1 véletlen kitöltés | R2 legjobb válasz | R2b koordinátánként | R3 ML-dekódolás |
|---|---|---|---|---|---|
| 6. (15 példány) | 5,2 | 7,4 | 10,1 | 14,8 | 8,7 |
| 7. (15 új + horgony) | 4,1 | 6,2 | 8,7 | 13,4 | 7,8 |

- **Szindrómák.** A lövések kb. 34%-ában pontosan egy regiszter hibás. A függetlenség kb. 42%-ot jósolna; a hibák pozitívan korreláltak (φ ≈ +0,10). A legfeljebb egy hibás regiszterű lövések aránya r = 3-on 71–73%.
- **QAOA-többlet R2-vel**, az egyenletes érvényes mintákon ugyanazzal a hibamintázattal futó kontrollhoz képest: +8,3 [7,4; 9,3] (6. futás). A 4., 5. és 7. futáson +7,0 … +8,5, minden példányon pozitív. A csak-W és a γ = 0 kontroll kb. 0–0,6.
- **KM − pen, mindkettő R2-vel javítva:**
  - 7. futás, a λ = 0,5γmax-os r = 3 ellen: +3,9 [3,1; 4,7], 15/15;
  - ugyanez r = 6-on: +3,6 [2,6; 4,7], 14/15.
  - Az R2b-vel ugyanez −1,1 [−2,3; −0,1]: a KM itt nem jobb.
- **A hibás regiszter bitmintája nem hordoz kimutatható többletet.** Az R2c ≈ R2, az R3 < R2. Az információ az ép regiszterekben van.
- **1-opt folytatással a QAOA-többlet ≈ 0** (+0,1…+0,3, a CI tartalmazza a 0-t). Ez megegyezik az exp3-mal.
- **A tisztességes klasszikus összevetés (saját számolás).** A „3 pár elutasítás nélküli véletlen + a 4. pár legjobb válasza” lövésenként pontosan 12,5%-ot ad, ugyanannyi, 3 költségkiértékeléssel. A javított KM 10,1%-a ez alatt van.

## 4. Pszeudo-Boltzmann-illesztés (`termikus/`)

- **Ellenőrzés.** A tárolt P(opt)-okat 1e-15-ön belül reprodukálja: 1890 skálázási érték és 210 v3-érték. A projekt meredekségei is egyeznek.
- **T_eff nem állandó.** A σ_C-vel normált τ r = 3-on állandó. r ≥ 4-nél a QAOA a mérettel hűl (r = 12: 0,166 → 0,091, p = 4 → 12), r = 1-en melegszik.
- **R² a mérettel romlik.** p = 12-n, állapotszinten R² = 0,20; P-súlyozva 0,5–0,8. A farok közelítőleg termikus, a teljes tér nem.
- **Az előre rögzített jóslat megbukott.** Fix τ(r) a p = 4–8-ból p = 10–12-re, S1 és S2 szabály. r ≥ 6-on 2,4–3,1-szer alábecsül.
- **A meredekséget nagyrészt az állapotsűrűség adja.** A saját energiájú Boltzmann-kép r ≥ 2-nél ≤ 0,09 bit/páron belül eltalálja.
- **Az optimum a Boltzmann-görbéhez képest:**
  - r = 4–8 és p ≥ 10 mellett alatta van (−0,4…−0,8 nat);
  - r = 1-en fölötte.
- **A regiszterhibák korreláltak.** A Π(1−ε) szorzatalak 0,14–0,55-szörösen becsli a P(opt)-ot. A KZ-kitevő μ ≈ 0,2, és p-függő.
- **Hardver (6. futás).** A zaj kb. 1,24-szeresére melegít. Egy ugyanezen a hőmérsékleten futó Gibbs-mintavevő 14,8%-ot ad, a gép utószűrve 13,7%-ot. Ez egyezés, de nem bizonyíték arra, hogy a gép termikusan mintavételez.
- **Egységes kitevők (bit/keresési-tér-bit).**
  - QAOA r = 12: −0,34; r = 64: −0,13.
  - 1-opt: −0,13; SA: −0,05.
  - LR-QAOA MaxCut 10 / 100 réteg: −0,22 / −0,05.
  - Az összevetés nem tisztességes: más a példányosztály és más a keverő.

## 5. Közös mérőszámkeret (`merokeret/`)

| Módszer | TTS₉₉ (lövés vagy kiértékelés) | idő |
|---|---|---|
| KM r = 3, zajmentes | 28 | – |
| elutasítás nélküli tipp (1/16) | 71 | 0,3 ms CPU |
| pontos leszámolás | 81 | 0,3 ms |
| tabu (hangolt) | 84 | 0,3 ms |
| **KM r = 3, hardver (30 példány, kiegyensúlyozott)** | **99 [91; 109]** | **≈30 ms QPU** |
| 1-opt (elutasítás nélküli / egyenletes kezdés) | 134 / 245 | 0,5 / 0,9 ms |
| SA / PT (hangolt) | 250 / 287 | ≈1 ms |
| büntetőtagos r = 6, λ = 0,5γmax, hardver | 362 | 106 ms QPU |
| egyenletes érvényes tipp (1/81) | 371 | 1,4 ms |

- **Megkülönböztethető-e a véletlentől** (twirling nélküli mélységsor):
  - P(érvényes) r = 1–8-ig mindenhol a 1,98% fölött van (r = 8: 12,0%);
  - a lövésenkénti P(opt) az 1/81-hez képest r = 8-on már nem megkülönböztethető (1,43%, p = 0,08; egy futás, 5 példány);
  - a 6,25%-ot egyik mélység sem lépi át.
- **Védhető állítás:**
  - Lövésenként a KM-minták 3,7-szer annyi optimumot adnak, mint az egyenletes érvényes tipp, és 3–6-szor annyit, mint a büntetőtagos változatok.
  - Darabszámban kevesebb lövésből érik el a 99%-ot, mint az 1-opt újraindításai a kiértékelésekből.
  - A leszámolást, az elutasítás nélküli tippet és a tabut nem előzik meg.
  - Időben a klasszikus egyértelműen nyer.
  - Nem állítható: klasszikus előny, és hogy az utószűrt mérőszám a hasznosságot méri.

## Mit jelent ez a további hullámokra

- **A 2. hullám elejére (szimuláció) a twirling-maradék Aer-ablációja kerül.** Szétválasztja a twirl egyqubites kapuinak hibáját, a CZ-hiba keretbeli hatását és a T1-et. Ugyanez az abláció kell az aktív és a tiszta várakozás 2,5–3-szoros különbségére is.
- **A javításos eredmény helye.** Mérőszám-kiegészítésként érdemes közölni („mindkettő javítva”), mindig a 12,5%-os triviális klasszikus társával együtt. Önálló előnyállításként nem.
- **A példánygenerátor fontosabb lett.** Ezeken a példányokon az elutasítás nélküli tipp (1/16) és a „3 véletlen + 1 legjobb válasz” (1/8) azért ilyen erős, mert az optimum sosem utasít el. A 2. hullám példánygenerátora, amelyben az elutasítás valóban számít, ezt a torzítást is megszünteti.
- **3. hullám (QPU, a 250 s-ból).** Két kis, előre rögzíthető kar maradt:
  - (1) az út-keverő a CZ és az idő szétválasztására, kb. 15–20 s;
  - (2) a Z-twirl és a teljes twirl összevetése a maradék 0 → 1 többlet forrására, kb. 10–15 s.
  - *[2026-11-29, utólag] Mindkét kar lefutott a Q1-ben (30 s). Az eredmény a `hullam2/OSSZEFOGLALO.md`-ben, a „Q1 eredménye” szakaszban.*
