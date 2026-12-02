# Második hullám: szimulációs elemzések (2026-11-29)

A `reports/Kényszermegőrző QAOA új kutatási irányok.md` második hullámának öt elemzése. Mind ideális vagy zajos szimuláción fut, gépidő nélkül, hardverre semmi nem ment. A részletek, szkriptek és JSON-ok a mappák `*.md` fájljaiban vannak:
- `nehezseg/` (`nehezseg.md`)
- `iws_qaoa/` (`iws_qaoa.md`, `eda_tables.md`)
- `potts_sb/` (`potts_sb.md`)
- `mcmc/` (`mcmc.md`)
- `aer_ablacio/` (`aer_ablacio.md`, `predictions_q1.json`)

A fő számokat a nyers JSON-okból visszaolvastam (lásd a végén). Ahol a saját olvasatom eltér az elemző ügynökétől, külön jelölöm.

## Röviden

- **Nincs nehézségi csúcs, de van jobb példánycsalád.** A spin-1 (Blume–Emery–Griffiths) leképezés pontos. p ≤ 8-ig az elutasítás mentén folytonos átmenet van, nem fázisátmenet. Az új, kalibrált közös γ-jú család (150 példány) p ≥ 6-on nehéz, a 12 qubites p = 4-en viszont nem: ott az SA 99,5%-ot ér el.
- **Az IWS-QAOA nyeresége a kvantumrétegekből jön, de klasszikusan is elérhető.** Egyenletes indítással p = 12, r = 12-n a P(opt) 2,0%-ról 69,8%-ra nő. Kvantumrétegek nélkül (r = 0) csak 0,0%-ról 0,6%-ra. Az r = 0 + 1-opt viszont 74,7%-ot ad. TTS₉₉-ben akkor jobb az IWS-nél, ha egy lövés legalább ennyi klasszikus kiértékelés árú: r = 3-on kb. 3–5, r = 12-n kb. 14–35. Egy valódi lövés valószínűleg ennél is drágább [saját becslés].
- **A KM–büntetőtagos minta nagy része felírási hatás.** Klasszikus SA-val a natív/büntetőtagos hányados nyersen 1,2–3,1×, a QAOA-nál 2,8–12,6×. A büntetőtagos bSB nyersen 87–94%-ot ér el. Utószűrve a QAOA hányadosa 1,3–1,7×, ha a λ-t külön választja. Közös (Δγ, Δβ, λ)-választással ez 0,9–1,4×-re esik, ami a klasszikus SA sávjába esik (0,4–1,3×). A nyers rés r = 3–6-on fennmaradó többletét ez a kontroll nem dönti el.
- **QAOA mint MCMC-javaslat: nincs kimutatható kvantumelőny.** A rés-kitevő példányonként hangolva 0,54, rögzített beállítással 0,78–1,32. A γ = 0 klasszikus szorzatjavaslat 0,61. Layden 0,264-e sehol nem jön ki. Találati időben a rögzített kvantumjavaslat 1,8–5×-ösen lassabb az 1-optnál.
- **A hardveren a keverő élsorrendjét tükrözni kell, ha MCMC-javaslatnak használod.** A projekt soros keverőjével a javaslat nem szimmetrikus (1,4–3,6·10⁻²), tükrözött sorrenddel (Mᵀ·D·M) gépi pontossággal az.
- **A twirl-büntetésből a kliensoldali, összevont Pauli-twirl csak a T1-szimmetrizálást adja.** Ez kiadja a ΔP0-t, de a ΔP2-nek csak kb. 36%-át, az érvényes arány esésének 14%-át. A maradék 0 → 1 többlet csak akkor jön ki, ha a twirl Paulijai külön fizikai impulzusok. A CZ-számmal arányos CZ-hiba nem ok. Egyik változat sem adja egyszerre mindhárom mért számot.
- **A működő áramkörben a várakozás azért drágább, mert a koherens ZZ (kb. 9 kHz) forgatott bázisban populációhibát okoz.** Ez illesztett magyarázat (a ZZ-t ugyanezen az adaton becsülte), nem jóslat. Éles próbája a Q1: forgatott bázisú várakozásnál a 2-es súly kb. 9 ponttal nagyobb, mint számítási bázisúnál.
- **A modellben a DD ront** (2,6–2,9 pont érvényes arány). **Az út-keverő** az érvényes arányt 2,1 ponttal emeli, a nyers P(opt)-ot kb. 0,4 ponttal csökkenti. A 6,25%-os alapvonalat semmi nem éri el.
- **A Q1-jóslatok hash-sel rögzítve vannak, de még nem beküldhetők.** A sávok abszolútak és szélesek, mert a közös modellhiba uralja őket. A beküldés előtt karkülönbségekre (kontrasztokra) adott jóslat kell, új hash-sel.
- **[2026-11-29, utólag] A Q1 lefutott kontrasztjóslattal** (8. kingstoni futás, 30 s; a végén „Q1 eredménye”):
  - mind a 4 előre rögzített döntés a modell oldalára esett;
  - a kliensoldali összevont twirl csak kb. 3 pontot veszít, az explicit kb. 10-et;
  - a forgatott bázisú várakozás bázisfüggése megerősítve;
  - a DD ront;
  - az út-keverőt a hardver nem igazolja.
- **[2026-11-29, utólag] A Q2 és a 8 qubites futás lefutott** (9. és 10. kingstoni futás; a végén külön szakasz): a twirl-többlet kb. ¾-e időtartam, a Runtime-twirl ezen az előre ütemezett, kliensoldali várakozásokat tartalmazó áramkörön −16,3 pontot veszít (a korábbi futásokra nem vihető át); a 8 qubites (logikai; a gépen 12 aktív fizikai qubit) KM nyers P(opt)-ja 7,25% [7,05; 7,44], a 6,25% fölött, de 3 rögzített példányon, egy napon, csak lövészajos CI-vel, és az 1019 (4,87%) az alapvonal alatt van. [2026-11-29, utólag: 86 új példányon (11. futás) a c8 átlaga 6,06% [5,75; 6,37], NEM DÖNTHETŐ; a 7,25% nem általánosít, a 8 qubites előnye a 12 qubiteshez képest viszont megmaradt: +2,0 pont, 79/86.] Kvantumelőnyt ez nem jelent.

## 1. Példánynehézség (`nehezseg/`)

- **A leképezés pontos.** 24 példányon (p = 3–7, többféle aszimmetria és γ) a legnagyobb eltérés 5,7·10⁻¹⁴. Alakja: J = K = (B⁰+B¹)/4, A = (B⁰−B¹)/4, Δ_k = γ_k. A J = K a D2D-költség sajátossága.
- **Nincs fázisátmenet-szerű csúcs p ≤ 8-ig** (60 példány pontonként). Az elutasított párok aránya kb. egy dekádon át folytonosan nő. Ezen az egyensúlyok száma, az 1-opt, az SA, a QAOA és a spektrális rés sem ugrik.
  - A legnehezebb pont (páros p-n) az elutasítás megszűnésénél van, nem a megjelenésénél.
  - Páros és páratlan p másként viselkedik. Páratlan p-n az elutasítás az 1-optnak nehezebb, a QAOA-nak könnyebb. Az okát nem vizsgálta.
  - **A QAOA P(opt)-ja sehol nem előzi meg az 1-opt medencéjét.**
- **Ajánlott új család** (`peldanykeszlet/`, `nehezseg_gen.py`):
  - Közös γ, amelyet példányonként úgy kalibrál, hogy az optimum pontosan T(p) = 1, 2, 2, 3, 4 párt utasítson el (p = 4, 6, 8, 10, 12). Mérete 5 × 30 példány.
  - A független ellenőrzés mind a 150 példányon 0 hibát adott.
- **A 12 qubites hardveres méret erre nem alkalmas:** p = 4-en az SA 99,5%, a triviális alapvonal 6,25%.
- **Első hardveres méretnek p = 6 (18 qubit) javasolt:**
  - triviális alapvonal ≤ 0,27%;
  - LR-QAOA r = 12 ideálisan 10,1%;
  - 1-opt medence 10,3%.
  - A CZ-számot nem számolta ki.
- **[Saját számolás a T8-ból]** A nehéz családon a QAOA r = 12 P(opt)-ja p = 6 → 12 között 10,1% → 0,19%, ez 3^(−k·p)-ben k ≈ 0,60.
  - Az 1-opt medencéje ugyanott 10,3 / 5,1 / 10,7 / 1,8%: nem monoton, és a T(p) a méretekkel változik. A végpontokból kb. k ≈ 0,26 jön, de ez durva becslés.
  - A szilárd rész a QAOA–1-opt arány romlása a mérettel (≈ 1,0 → 0,1).

## 2. IWS-QAOA rossz melegindítással (`iws_qaoa/`)

Bucher és mtsai (2026) iteratív melegindításos QAOA-ja, k = 3 állapotú one-hot regiszterre illesztve. Az e = 0,2 sorok szerepelnek itt. A w egy QPU-lövés ára klasszikus kiértékelésben.

- **A megvalósítás helyes.** Nulla torzításnál a projekt W-kezdése és keverője 10⁻¹⁵ pontossággal visszajön.
- **Jó melegindítással a nyereség triviális.** Az 1-opt minimum a példányok 12–36%-ában, a 3000 lépéses SA 68–100%-ában már maga az optimum.
- **Rossz melegindítással a P(opt) nő**, de ez az iteráció érdeme. Az egyenletes indítás (a cikk eredeti algoritmusa) még többet ad.

| p = 12, egyenletes indítás | P(opt), 1. → 8. iteráció | TTS₉₉ (w = 1) |
|---|---|---|
| IWS r = 12 | 2,0% → 69,8% | 599 |
| IWS r = 3 | 0,0% → 19,7% | 3 124 |
| r = 0 EDA (kvantumréteg nélkül) | 0,0% → 0,6% | 24 093 |
| r = 0 + 1-opt | 12,9% → 74,7% | 7 487 (w-független) |
| sima KM r = 3 / r = 12 | – | 28 763 / 447 |
| 1-opt újraindítások | – | 5 441 |

- **Az r = 0 kontroll szerint az IWS előnye a kvantumrétegekből jön** (ideális szimulációban), nem a klasszikus frissítésből.
- **A legjobb klasszikus kontroll nagy w-nél nyer.** A TTS₉₉ a w-ben lineáris: lövésszám × (w + 2). Ebből a küszöb, ahonnan az r = 0 + 1-opt jobb, mint az egyenletes indítású IWS [saját számolás a fenti táblából]:
  - r = 3: w* ≈ 3–5 (p = 4–12);
  - r = 12: w* ≈ 14–35;
  - az 1-opt újraindításokkal szemben r = 12-n w* ≈ 18–25.
- **w = 100-nál a klasszikus 14–22×-ösen jobb.**
- **[Saját becslés] Egy valódi lövés valószínűleg jóval 35 kiértékelésnél drágább.** Az 1. hullámban 99 lövés kb. 30 ms QPU-idő, tehát kb. 0,3 ms/lövés. Egy kiértékelés µs nagyságrendű.
- **CZ-költség:** a CZ-szám azonos a projektével (396). Csak 23 virtuális rz és 8 sx kapu jön hozzá.
- **A Q5 QPU-futás nem indokolt.**

## 3. Potts- és SB-kontroll (`potts_sb/`)

**Kérdés:** a KM–büntetőtagos minta (nagy nyers, kicsi utószűrt hányados) kvantumhatás, vagy már a felírásból következik? Ugyanezt a hányadost klasszikus mintavevőkön is megmérte:
- egy-forró bitszintű vs regiszterszintű SA;
- bSB;
- Potts-gép;
- domain-wall felírás.

Az előre rögzített „minta”: nyers hányados ≥ 2× és utószűrt hányados ≲ 1,5×, illesztett költségen.

| | nyers natív/büntetőtagos | utószűrt natív/büntetőtagos |
|---|---|---|
| QAOA (r = 3, 4, 6, 12) | 12,6 / 7,5 / 4,3 / 2,8× | 1,6 / 1,7 / 1,7 / 1,3× |
| SA, P(opt)-illesztett (K* = 1,6–8,4) | 3,1 / 1,3 / 1,2 / 1,3× | 0,6 / 0,4 / 0,6 / 1,0× |

- **A nyers rés iránya klasszikusan is megjelenik, a mértéke kisebb.** Az r = 3–6 tartományban (QAOA 4,3–12,6×) a klasszikus keret 1 söprés alá esik, ott nincs tiszta összevetés.
- **A büntetőtagos bSB nagyon erős:** K = 100-nál 86,8%, K = 300-nál 94,4% nyers P(opt), 100% érvényes aránnyal. A büntetőtagos felírás tehát jó klasszikus mintavevővel nem hátrány.
- **A domain-wall (8 qubit)** a regiszterszintű SA szintjén van. Az egy-forró felírás redundanciája tehát klasszikusan is a nyers rés fő forrása.
- **A Potts-gép gyenge** (27,8% K = 300-nál). A rács durva volt, ezért ebből nem szabad erős következtetést levonni.
- **Az ügynök ítélete:** „vegyes, de a felírási magyarázat dominál”. A „kvantumra jellemző” olvasat nem támasztható alá.
- **[Saját olvasat] Az ítélet 1. pontja rosszul fogalmaz.** Azt mondja, hogy a QAOA utószűrt rése „nem nagyobb, mint amit a klasszikus SA ad, sőt a klasszikus még kisebb”. A fenti táblában a QAOA 1,3–1,7×-e valóban nagyobb, mint a regiszterszintű SA 0,4–1,0×-e.
  - **A különbség nagyrészt a hangolásból jön.** A `results_lambda/lambda_penfair.md` közös (Δγ, Δβ, λ)-választással a QAOA utószűrt hányadosa csak 0,9–1,4× (r = 3–12). A klasszikus sa_reg3 oszlop K ≥ 2-nél 0,7–1,3×.
  - A két sáv átfed. Az utószűrt rés így érdemben felírási és hangolási hatás, nem kvantumhatás.

## 4. QAOA mint MCMC-javaslat (`mcmc/`)

A kvantumjavaslat típusai:
- **Q-a:** keverő–költség–keverő (M·D·M);
- **Q-b:** ugyanez kétszer, (M·D·M)²;
- **Q-c:** Layden-féle exakt időfejlődés.

- **Szimmetria.** A palindrom alak csak valós szimmetrikus keverővel ad szimmetrikus javaslatot.
  - A projekt soros élsorrendű keverője nem ilyen: az aszimmetria 1,4–3,6·10⁻². Tükrözött sorrenddel (Mᵀ·D·M) újra 10⁻¹⁶.
  - A feladatszöveggel ellentétben az exakt exp(−itH) szimmetrikus.
- **A D(γ/2)·M·D(γ/2) alak triviális.** γ-tól független, és megegyezik a regiszterenkénti klasszikus szorzatjavaslattal.
- **Rés-kitevők** (δ ∝ 3^(−k·p), T = 1, p = 3–7):

| javaslat | k |
|---|---|
| kvantum, példányonként hangolt (optimista) | Q-a 0,54 · Q-b 0,57 · Q-c 0,62 |
| kvantum, rögzített beállítás | 0,93 · 0,78 · 1,32 |
| egyenletes | 0,84 |
| γ = 0 klasszikus szorzatjavaslat | 0,61 |
| lokális hőfürdő | −0,34 |
| Layden (kvantum) | 0,264 |

  - **A kvantumelőny a kitevőben nem reprodukálódik.** A nyereség nagy része a γ = 0 klasszikus szorzatjavaslatból is kijön.
  - A lokális referencia Layden 0,94-ét sem adja (≤ 0), ezért a „kvantum vs lokális” kitevő-összevetés ezen a méreten gyenge.
- **Találati idő p = 7-en.** Egy lépés egy javaslat, egy kiértékelés, egy lövés.

| módszer | találati idő |
|---|---|
| 1-opt | 262 |
| SA (p-re újrahangolt) | 268 |
| klasszikus lokális hőfürdős MH | 192 |
| kvantum-MH, rögzített beállítás | 475–1332 |
| kvantum-MH, orákulum-hangolt | 134–207 |
| sima QAOA-mintavétel, r = 12 | 7,3 (k_hit 0,28) |

  - A sima mintavétel ideális, és ezek a példányok szűretlenek. A nehéz családon a k ≈ 0,60 (1. szakasz).
- **Zaj.** A regiszterenkénti bitfordítás csak lassít (az érvényes arány reciprokával). A qubitenként eltérő csillapítás 1,4–4,3%-os TV-eltérést ad.
- **A Q4 feltétele (rés-előny a szimulációban) nem teljesül.** A QPU-mérés egyetlen haszna a mért Q − Qᵀ aszimmetria lenne mint T1-diagnosztika (kb. 16 s).

## 5. Aer-abláció és Q1-jóslatok (`aer_ablacio/`)

**Modell.** 12 qubites, ütemezett sűrűségmátrix az ISA-áramkörökből, a futás saját kalibrációjával és mért SPAM-jával. A csatornák külön kapcsolhatók: T1, T2/Tφ, ZZ, CZ-depolarizáció, 1q-hiba, SX-túlforgatás, kiolvasás.
- **M0:** a 3–4. futás twirl nélküli adatain illesztve, 6 paraméterrel.
- **M1:** M0, csak a ZZ újrabecsülve az 5. futás stretch-pontjain (33 → 9 kHz). Az ablációk és a jóslatok M1-gyel készültek.
- **Futásszámozás:** a `results_hw4` mappa az 5. futás (stretch, várakozás). A feladatszövegben „4. futás” szerepelt.

**Mintán kívüli pontosság (M0, 5–7. futás, szimulált − mért):**
- KM r = 3: érvényes arány RMS 2,8 pont, utószűrt P(opt) RMS 2,6 pont. Ez csak 3 csoporton (futásonként egy R3) alapul.
- Mély áramkörök (r = 6, 8): az érvényes arányt 4–6 ponttal alulbecsüli.
- A 33 kHz-es ZZ a stretch-et rosszul adta (2,9% a mért 18,8% helyett). Ezért kellett az M1.

**Twirl-mechanizmus** (KM r = 3; mérve ΔP0 −1,24, ΔP2 +6,13, Δérvényes −11,25 pont):

| twirl-megvalósítás a modellben | ΔP0 | ΔP2 | Δérvényes |
|---|---|---|---|
| összevont (a Paulik az 1q-kapukban) | −1,58 | +2,19 | −1,53 |
| explicit (külön x-impulzusok, +5 µs) | +2,40 | +6,71 | −15,19 |
| mért (Runtime-twirl) | −1,24 | +6,13 | −11,25 |

- **Összevont twirlnél csak a T1 számít.** A T2/Tφ és a CZ-depolarizáció Pauli-kovariáns, ezeken a twirl pontosan 0-t ad. A csak-Z twirl minden csatornakészletre pontosan 0-t ad.
- **Explicit twirlnél a maradék ΔP2-t ez a három adja:**
  - SX-túlforgatás (+3,9);
  - T1 a hosszabb áramkörben (+3,9);
  - 1q-depolarizáció (+1,8).

  A hatások nem additívak.
- **A ZZ nem lehet az ok.** A mért ΔP2-höz kb. 80 kHz kellene, de akkor a twirl nélküli érvényes arány kb. 25% lenne a mért 37,6% helyett.
- **Kapcsolat az 1. hullámmal.** Az 1. hullám két hipotéziséből a „CZ-hibák a twirl keretében” itt nem működik. A „twirl egyqubites kapuinak hibája” jobban illik, de a ΔP0 előjelét rosszul adja.
- **Feszültség [saját megjegyzés]:** az 1. hullám szerint a maradék nem függ a qubitek T1-étől, itt viszont az explicit twirlben a T1 az egyik fő tag.

**Működő vs tiszta várakozás.**
- A p_reg-meredekség aránya mérve 3,1 (6,32 vs 2,06·10⁻³/µs), M1-ben 3,3. ZZ nélkül az arány 1,1.
- Számítási bázisban a várakozás csak a T1-en át árt, ugyanannyit, mint tiszta várakozásban. Forgatott bázisban a ZZ és a defázis populációhibává alakul.
- **Ez nem független megerősítés.** Az M1 ZZ-jét éppen ezeken a stretch-pontokon illesztette. A független próba a Q1 várakozási karja.

**DD (M1).**
- Mindkét DD ront: XpXm −2,6, XY4 −2,9 pont érvényes arány.
- Az eltolt XY4 nem jobb a szinkronnál (≤ 0,1 pont). Nyerni csak kb. 40 kHz-es ZZ fölött kezdene.
- A mért adatban XpXm −3,3, XY4 +0,7 pont. Ezt a különbséget a modell nem adja. *[2026-11-29 javítás: ez a 3. kingstoni futás DD-tesztje, Runtime-DD-vel és twirlinggel, nem az 5. futás stretch-adata.]*

**Út-keverő** (M1, a 7. futás kalibrációjával):

| | CZ | idő | érvényes | utószűrt P(opt) | nyers P(opt) |
|---|---|---|---|---|---|
| alap | 393 | 15,86 µs | 38,2% | 13,1% | 4,98% |
| út-keverő | 349 | 15,06 µs | 40,3% | 11,3% | 4,57% |

Ez a tábla a `path_results_M1.json`-ból jön. A lenti jóslattábla ugyanezt a két kart a `predictions_q1.json` szerint adja (38,0 / 40,1% érvényes, 4,7 / 4,4% nyers), ezért az értékek kissé eltérnek. Az 1. hullám ideális eredményével együtt az út-keverő nyers P(opt)-ban nem segít. Csak a CZ-szám és az idő hatásának szétválasztására jó.

**Q1-jóslatok** (`predictions_q1.json`, SHA-256 `94462efeab5916c06f8ee83c1f06d7c7428c914366f72a20bf926c08238514ba`, 2026-11-29 02:22). 14 kar: 6 twirl-, 4 várakozási, 3 DD-kar és az út-keverő. A karonkénti sávban szerepel:
- az M0 mintán kívüli RMS-e;
- a ZZ-burkoló;
- a twirl-megvalósítás;
- a randomizáció;
- a lövészaj.

| kar | érvényes | 2-es súly | nyers P(opt) |
|---|---|---|---|
| twirl nélkül (ref.) | 38,0 [32,3; 43,6]% | 11,7 [9,2; 14,2]% | 4,7 [2,5; 7,0]% |
| összevont Pauli-twirl | 36,1 [27,7; 44,4]% | 14,2 [10,6; 17,9]% | 4,3 [1,3; 7,3]% |
| explicit Pauli-twirl | 21,2 [12,7; 29,7]% | 19,0 [15,3; 22,8]% | 2,1 [0,2; 4,0]% |
| csak-Z twirl | 38,0 [32,3; 43,6]% | 11,7 [9,3; 14,2]% | 4,7 [2,6; 6,9]% |
| várakozás a végén | 23,2 [16,0; 30,4]% | 10,4 [9,0; 11,7]% | 2,8 [1,0; 4,6]% |
| várakozás forgatott bázisban | 14,8 [3,1; 26,5]% | 19,2 [16,3; 22,2]% | 1,3 [0,0; 3,1]% |
| DD XpXm / XY4 | 35,1 / 34,8% | 13,9 / 14,0% | 4,2 / 4,1% |
| út-keverő | 40,1 [31,8; 48,5]% | 11,8 [8,2; 15,5]% | 4,4 [1,1; 7,7]% |

**[Saját értékelés] A sávok így kevéssé cáfolhatók.** A legtöbb kar sávja átfed a referenciáéval: twirl nélkül, összevont twirl, DD, út-keverő. A sávot a közös modellhiba uralja (az M0 RMS-e 2,6–3,9 pont). Ez azonos jobon belül a karok között nagyrészt kiesik.
- A beküldés előtt **karkülönbségekre kell jóslat**, olyan sávval, amelyből a közös hiba kimarad. A fájl maga is rögzíti, hogy nem végleges, és módosítás esetén új hash kell.
- **Éles kontrasztok:**
  - **csak-Z − twirl nélkül:** a hét csatornán pontosan 0. Ha a hardveren lövészajon túl eltér, a hatás a modellen kívüli fizika.
  - **forgatott bázisú − végén várakozás:** ΔP2 kb. +8,8 pont.
  - **összevont twirl − twirl nélkül:** Δérvényes kb. −2 pont. A Runtime-twirlnél ez −11 volt. Ha ez beigazolódik, a kliensoldali twirl gyakorlati haszon.
  - **DD XpXm − XY4:** a modell szerint kb. 0. Ez nem tiszta jóslat, hanem egy ismert modellhiba újramérése: a 3. futás DD-tesztjében −3,3 vs +0,7 pont volt (javítva 2026-11-29; korábban tévesen „5. futás stretch-adata”).
- **Ismert gyengeségek:**
  - A mintán kívüli RMS 3 csoportból becsült.
  - Az ablációban cellánként 2 randomizáció futott a kért 16–32 helyett.
  - A `build_predictions.py` a hash után változott, újrafuttatva más hash-t adna. A rögzített bájtok a `predictions_q1.json`-ban vannak.

## Mit jelent ez a 3. hullámra

| Job | Feltétel a kutatási jelentésben | Teljesül? |
|---|---|---|
| Q1 | Az Aer-jóslatok rögzítve | A futás előtt csak részben: kontrasztjóslat kellett. **Lefutott 2026-11-29-én** kontrasztjóslattal (8. kingstoni futás), lásd „Q1 eredménye” lent. |
| Q2 | Q1 után | Q1-től függ [2026-11-29, utólag: lefutott, lásd „Q2 és a 8 qubites futás eredménye” lent] |
| Q3 | Legalább kb. 15%-kal rövidebb ütemezés | Nem. Az út-keverő −44 CZ, de csak −0,8 µs (kb. −5%, 1. hullám). |
| Q4 | Rés-előny a szimulációban | Nem (4. szakasz) |
| Q5 | Nyereség rossz melegindítással is | Érdemben nem: a nyereség klasszikusan is elérhető (2. szakasz) |

**Új lehetőség, ami nincs az eredeti tervben:** a p = 6-os nehéz család 18 qubiten. Ehhez új gyűrűt kellene választani és CZ-költséget számolni. Előtte szimulációban érdemes megnézni, hogy zajosan marad-e jel a 0,27%-os triviális alapvonal fölött.

## Ellenőrzés

- **Visszaolvasott fő számok:**
  - `potts_sb.json`: QAOA és illesztett klasszikus hányadosok;
  - `eda_analysis.json`: p = 12 IWS és EDA-pályák;
  - `mcmc/results/summary.json`: kitevők és találati idők;
  - `keszlet_ellenorzes.json`: 0 hiba;
  - `lekepezes_ellenorzes.json`: max. 5,7·10⁻¹⁴;
  - `aer_ablacio/`: a `predictions_q1.sha256` egyezik (`sha256sum -c` OK), a jóslattábla a JSON-ból származik. A működő/tiszta várakozás meredekség-aránya 6,32/2,06 = 3,07 (mérve), illetve 7,42/2,27 = 3,27 (M1). A twirl-tábla és a csatornánkénti +3,9 / +3,9 / +1,8 egyezik az újragenerált `aer_ablacio.md` 0. és 2. szakaszával, de ezeket nem számoltam újra az `abl_results_M1.json`-ból.
  - `results_lambda/lambda_penfair.md`: a közös választású utószűrt QAOA-hányados 1,4 / 1,2 / 0,9 / 1,0 / 1,2× (r = 3, 4, 6, 8, 12).
  - Az IWS-küszöbök a TTS = lövésszám × (w + 2) összefüggésből jönnek, ami a w = 1 és w = 100 oszlopokra pontosan teljesül (például p = 12, r = 12: 599/3 × 102 = 20 366).
- **Az ügynökök saját ellenőrzései** (`iws_qaoa/checks.json`, `mcmc/checks.json`): a szimmetria- és trivialitás-ellenőrzések gépi pontosságon belül vannak, ahol a levezetés ezt várja.
- **Nem futtattam újra:** egyik elemzés fő számításait sem futtattam újra független kóddal. Ez csak az 1. hullám R2-értékére történt meg.

## Q1 eredménye (2026-11-29, 8. kingstoni futás; utólag hozzáadva)

Az 5. szakasz a futás előtti állapot, változatlanul hagytam.

**A futás:**
- Job `dc64r82nj2vs73dma05g`, egyetlen job: 175 pub, 99 328 lövés.
- QPU-idő 30 s, a keretből 220 s maradt.
- A kontrasztjóslat (`q1/contrasts_q1.json`, `9c884e72…`) és a 3. terv a futás előtt hash-elve volt, a job tagjeiben a hash szerepel.
- Egy független reviewer előtte „beküldhető” ítéletet adott.
- Részletek: `aer_ablacio/q1/Q1_EREDMENY.md`.

| Hipotézis | Mért ± SD | Ítélet (előre rögzített küszöb) |
|---|---|---|
| H1 zajpadló (csak-Z − twirl nélkül) | Δw2 +0,49 ± 0,26, Δérv. −0,56 ± 0,71 | teljesül, a küszöb közelében |
| H2 Δw2(összevont twirl − nélkül) | +3,51 ± 0,31 (modell +2,68, versengő +6,1) | a modell oldala |
| H3 Δw2(forgatott − végén várakozás) | +8,15 ± 0,32 (modell +8,81) | bázisfüggés áll |
| H4 Δérv.(XpXm − XY4) | +0,20 ± 0,88 (modell +0,35, versengő −4,0) | nincs különbség |

Mind a négy döntés mind a 3 példányon ugyanígy dől el, kivéve a H1 Δw2-jét: ez két példányon a 0,5 fölött van.

**Leíró eredmények:**
- **Twirl:** a jobon belül az összevont kliensoldali twirl −2,9, az explicit −10,1 pont érvényes arányt veszít.
  - Hogy a különbség az impulzusokból vagy a kb. 5 µs-mal hosszabb áramkörből jön, nem dőlt el.
  - Hogy a korábbi Runtime-twirl (−11,25) is ezért drága, hipotézis. [2026-11-29, utólag: a Q2 tesztelte, lásd lent.]
- **Várakozás:**
  - A számítási bázisú várakozás költségét a modell kb. 40%-kal túlbecsüli (−4,9 a −8,2 helyett).
  - A forgatott bázisú többletet a kalibrált ZZ (átlag 5,8 kHz) egyedül nem adja ki. Hogy kb. 8–9,5 kHz-es ZZ-szerű tag vagy más defázis okozza, nem választható szét.
- **DD:** −3,0 / −3,2 / −4,1 pont, ahogy a modell jósolta. Ezen az áramkörön a DD ront.
- **Út-keverő:** −2,8 pont a jósolt +2,2 helyett, mindkét sávon kívül. A hardver nem igazolja.
- **Szivárgás:** −0,12 ± 0,31 pont. Torzított, gyenge becslő, csak nagy szivárgást zár ki.
- **Nyers P(opt):** twirl nélkül 4,54%. Egyik kar sem éri el a 6,25%-ot.
- **Sávlefedés** (érvényes arány és w2, 36 érték): a statisztikai sáv 21-et, a modellsáv 31-et fed le.

## Q2 és a 8 qubites futás eredménye (2026-11-29; utólag hozzáadva)

Az 5. szakasz és a Q1 eredménye a futás előtti, illetve a Q1 utáni állapot, változatlanul hagytam. Részletek: `aer_ablacio/q2/Q2_EREDMENY.md` és `../tovabb/kodolas_8q/HARDVER_EREDMENY.md`.

**Q2 (9. kingstoni futás, 3 job, QPU 25 s, 195 s maradt):**
- Az explicit és az összevont twirl különbségéből (−7,5 pont) az időtartam −5,5 [−6,7; −4,3], a külön impulzusok −2,0 [−3,6; −0,4] pontot adnak: a többlet kb. ¾-e idő.
- A Runtime-twirl ezen az előre ütemezett, kliensoldali várakozásokat tartalmazó áramkörön a twirl nélkülihez képest −16,3 pont (λ = 1,55 [1,22; 2,11]), az explicit kliensoldali twirlnél (−11,9) is több. Hogy a stratégia vagy az időtartam miatt, nem dőlt el. A korábbi futások twirl-büntetésének forrása a 3. futás saját be/ki párja (érvényes arány 26 → 38%, nyers P(opt) 3,2 → 5,2%); a λ > 1 rájuk nem vihető át.
- A szétválasztás ezen a három példányon, ezen a napon dől el.
- A modell az impulzusok kárát kb. ötszörösen túlbecsüli (−11,0 jósolt, −2,0 mért). Szivárgás nem kimutatható, a sodródás < 2 pont. Nyers P(opt): twirl nélkül 4,99%, Runtime-twirllel 1,97%.

**8 qubites kódolás (10. kingstoni futás, 1 job, QPU 18 s, 177 s maradt):**
- A „8 qubites” a logikai qubitszám: a gépen 12 aktív fizikai qubit fut (8 adat-, 4 útválasztó), a megtakarítás CZ-ben és időben van.
- A 8 qubites KM (`c8_r3`) nyers P(opt)-ja 7,25% [7,05; 7,44] a 3 példány átlagában, a 6,25%-os alapvonal fölött; a 12 qubites KM ugyanott 4,90%, a különbség +2,34 pont [+1,78; +2,90]. [2026-11-29, utólag: 86 új példányon (11. futás) a c8 átlaga 6,06% [5,75; 6,37], NEM DÖNTHETŐ; a 7,25% nem általánosít, a 8 qubites előnye a 12 qubiteshez képest viszont megmaradt: +2,0 pont, 79/86.]
- **Korlátok:** 3 rögzített példány, egy nap, a CI csak lövészajt tartalmaz, az 1019 (4,87%) az alapvonal alatt van, és az átlagot az 1013 viszi (10,1%). Utószűrve a 12 qubites a jobb (13,70 ± 0,85% vs 10,42 ± 0,17%, leíró összevetés; az ok értelmezés, nem mért mechanizmus).
- Kvantumelőnyt ez nem jelent: a klasszikus módszerek ezeken a példányokon megtalálják az optimumot.

**8 qubites kódolás új példányokon (11. kingstoni futás, 8q2, 1 job, QPU 37 s, 140 s maradt):** 86 új példányon a c8 átlaga 6,06% [5,75; 6,37], NEM DÖNTHETŐ (a 7,25% nem általánosít); a c8 − a12 különbség +1,99 pont [+1,73; +2,26], 79/86 példányon pozitív; a modell a sűrűbb kódot túlbecsüli (`tovabb/kodolas_8q/HARDVER_EREDMENY_8q2.md`). Kvantumelőnyt ez nem jelent.

**KM kontra büntetőtagos a bináris kódban (12. kingstoni futás, 8q3, 1 job, QPU 34 s, 106 s maradt):** 86 új példányon a c8_r3 (KM) nyersen jobb a b8_r6-nál (büntetőtagos): +1,72 pont [+1,02; +2,42], 58/86 példányon; az ekvivalencia (δ = ±1 pont) nem mutatható ki. Az arány kb. 1,3× (a 12 qubites one-hot kódon, 7. futás, 3,2–5,9× volt); a b8 nyertese a rács szélén van (r = 6), az ítélet a legfeljebb 6 rétegű b8-ra érvényes (`tovabb/kodolas_8q/HARDVER_EREDMENY_8q3.md`). Kvantumelőnyt ez nem jelent.

**A büntetőtagos mélységskálája (13. kingstoni futás, 8q4, 1 job, QPU 26 s, 80 s maradt):** 43 új példányon a c8_r3 (KM) nyersen jobb a b8-nál r = 6/8/10-en is: +1,66 / +1,50 / +1,80 pont (Holm-p 0,0098 / 0,0117 / 0,0046; a 95%-os intervallumok korrigálatlanok, a döntés a Holm-p-ken alapul); a b8 profilja lapos (5,28 / 5,43 / 5,13%), a „rács széle” korlát a b8 r = 6, 8 és 10 mélységén lezárva; a c8 6,93%-a leíró (`tovabb/kodolas_8q/HARDVER_EREDMENY_8q4.md`). Kvantumelőnyt ez nem jelent.

**A cikk teljes modellje a gépen (14. kingstoni futás, tm1, 1 job, QPU 34 s, 46 s maradt):** [14. futás, 2026-11-30: 86 új példányon, 12 bináris qubiten, a cikk célfüggvényével és kényszereivel, T(4,4)-en, mindkét karon r = 4-gyel (kb. 850 CZ: 840 és 854) az előre rögzített ítélet szerint a hangolt büntetőtagos nyersen jobb: Δ = KM − büntetőtagos = −0,43 pont [−0,61; −0,25], p = 7,6·10⁻⁶ (nyers P(opt): KM 0,74%, büntetőtagos 1,17%, 0,63×); a zajmodell (−0,17 pont) és a CZ-túlélési görbe (+0,08 pont) is tévedett. A KM gépi előnyét a lecsupaszított (csak párokból álló) modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A modell, a méret és a mélység hatása nem választható szét. (`tovabb/teljes_modell/HARDVER_EREDMENY_tm1.md`). Kvantumelőnyt ez nem jelent]
