# Kritikai review: kényszermegőrző QAOA D2D csatornakiosztásra (2026-11-24)

**Mit néztünk:** az `ALLAPOT.md`, az `onlab_oldal.html`, a `hw_alternativak.md`, az `onlab_irodalom.html`, a `qaoa_magyarazo.html`, valamint a `results_v3/`, `results_hw2/`–`results_hw5/`, `results_oq1/` mappák adatai és a fő kód.

**Hogyan:** négy független Fable-bíráló dolgozott, egymás eredményeit nem látták. A szempontok: állítások és adatok, statisztika és kísérlettervezés, módszer és kód, keretezés és újdonság. A kritikus és fontos találatok fő számait és idézeteit magam is visszaellenőriztem a fájlokban. Ahol nem, vagy csak egy bíráló számolta, azt a találatnál jelöltem. Ami csak vélekedés, azt is jelöltem.

**Mit nem csináltunk:**
- Projektfájl nem módosult; ezt `find -newermt` ellenőrzéssel néztem meg az elején és a végén.
- Hardverre semmi nem ment, hitelesítő adathoz senki nem nyúlt.
- Egyetlen kivétel a „csak helyi” szabály alól: a keretezési bíráló 21 hivatkozást az arXiv nyilvános oldalain ellenőrzött. Projektadatot nem küldött ki.

Rövidítések: **A** = `d2d_qaoa/ALLAPOT.md`, **H** = `onlab_oldal.html` (a HTML-forrás sorszámával), **ALT** = `d2d_qaoa/hw_alternativak.md`, **IRO** = `onlab_irodalom.html`.

## Összefoglaló

- **A számok rendben vannak.** Három bíráló a nyers countsból újraszámolta a fő számokat, eltérés nélkül; a QUBO, a keverők és a mérőszámok független kóddal is egyeznek.
- **A legsúlyosabb gond az 5. futás „10/10”-ének keretezése.**
  - A büntetőtagos r = 3 nyersen ideálisan is véletlenszintű (1,19% vs 1,23%).
  - A λ-ját a nyers mérőszámra választottad, a H1 viszont az utószűrtet méri.
  - A saját jóslatod szerint a H1 nem bukhatott el.
- **A büntetőtagos alapvonal gyengébb a lehetségesnél.** A λ-rács alsó széle nem valódi határ; kisebb λ-val a nyers előny r = 12-n ~2,5×, nem 3,1×.
- **A „hasznosnak csak utószűréssel látszik” félrevezető.** Lövésenként 5,2% az optimum, ami a triviális 6,25% alatt van.
- **A bizonytalanság alá van becsülve.** A CI csak shotzaj; a 20/20 ugyanazt az 5 példányt és gyűrűt számolja többször; az IonQ-„egyezés” utólagos és alulméretezett.
- **Ami kibírja:** a „nincs klasszikus előny”, a KM > büntetőtagos nyersen, az előjel-kontroll, a twirling-hatás, a bukások őszinte közlése.

---

## Kritikus

### K-1. Az 5. futás „10/10”-e egy nyersen véletlenszintű, más mérőszámra hangolt büntetőtagos ellen nyert, gyakorlatilag kockázatmentes próba

*A besorolás az én összevonásom. A négy bíráló közül egyik sem jelölt semmit kritikusnak, de mind a négy fontosnak jelölte ennek egy-egy darabját: a gyenge ellenfelet, a λ-választást, a kockázatmentes szabályt és a szűk CI-t. Együtt ez a legsúlyosabb gond.*

**Hol:**
- A:14 és A:37 („mind a 10 új példányon … mindhárom szabály teljesült”);
- A:548–566, A:617;
- H:137, H:143, H:573–591;
- `results_hw5/predictions_hw5.md:19–22, 52`;
- `results_v3/ramp_selection.json` (`pen|4,2|3`).

**Mi a gond:** a számok helyesek, a keretezés nem. A Röviden és a bemutató oldal úgy állítja be a futást, mintha egy kemény, előre rögzített próba lett volna KM és büntetőtagos QAOA között. Valójában négy dolog együtt áll fenn:

1. **Az ellenfél nyersen ideálisan is véletlenszintű, utószűrve alig jobb.**
   - Pen r = 3 az új 10 példányon: ideális nyers P(opt) 1,14–1,28% (átlag 1,19%), ideális utószűrt 1,91–2,39% (átlag 2,12%).
   - Az egyenletes érvényes tipp 1/81 = 1,23%.
   - A KM ideálisan 10,5–20,3%. A legkisebb példányonkénti rés 8,5 pont.
   - A mért pen utószűrt (1,89%) szignifikánsan a véletlen fölött van, tehát nem halott az áramkör, csak gyenge.
2. **A λ-t nem a H1 mérőszámára választottad.**
   - A `d2d_v3.py:765–768` a λ-t a kiválasztó példányok nyers P(opt)-ja alapján választja.
   - r = 3-on a 2γmax a negyedik tizedesen nyert: 0,0111 vs a γmax+1 0,0098.
   - Utószűrve ugyanezeken a példányokon fordított a sorrend: γmax+1 → 3,9%, 2γmax → 2,1% (`sel_p_opt/sel_feasible`, saját újraszámolás).
   - Az A:617 állítása („a λ-t … választottam, ami neki kedvez”) ezen a mélységen és mérőszámon nem igaz. Az A:617 maga is csak r ≥ 4-re írja, hogy λ = γmax+1.
3. **A H1 nem bukhatott el.**
   - A `predictions_hw5.json` saját jóslataival példányonként a legkisebb z ≈ 6,1, a bukás esélye ~5·10⁻¹⁰ (saját számolás).
   - A beküldés előtti FakeKingston-futás (`hw/runs/local_20261124_143348/eval_hw5.md`, 14:43) ugyanezt adta: H1 10/10, +10,87 pont.
   - A jóslatfájl is 10/10-et vár (`predictions_hw5.md:52`).
   - Egyszerű modellben (utószűrt = f·ideális + (1−f)/81, 2048 shot) a H1 már akkor is 99,3%-os eséllyel teljesül, ha a jelnek csak 10%-a marad meg (f = 0,10). A korábbi futások f ≈ 0,8-at mutattak (Statisztika-bíráló).
4. **A H3 driftet mér, nem általánosítást.**
   - A ±5 pontos sáv a három korábbi twirling nélküli job (37,6 / 37,9 / 38,6%) szórásának kb. 10-szerese.
   - Mind a 15 KM-áramkör ugyanaz a lefordított szerkezet (393 CZ, csak a szögek mások).

Mindhárom szabály tehát olyan kérdésre felelt, amire az 1–4. futás és a szimuláció már válaszolt. Közben a kockázatos rész, a példányonkénti számszerű jóslat, a szabály szerint nem dönt.
- Ebből a 30 utószűrt jóslatból 5 esik a ±1,96 SE-n kívül a mért arány SE-jével, és 8 a jósolt arány SE-jével (várható: 1,5).
- Mind pozitív irányú eltérés, magam számoltam újra.
- Az A:563 ezt nem közli.

**Miért kritikus:** ez a projekt legfrissebb, a Röviden-ben kiemelt pozitív hardveres eredménye, „előre rögzített szabállyal” kiemelve. Egy vizsgáztató elsőként ezt fogja szétszedni: „egy nyersen véletlenszintű ellenfelet vert meg, és ezt előre tudta”.
- Az irány nyers P(opt)-ban is áll: KM 5,20%, pen 0,66%.
- A „+11,5 pont” nagysága viszont a büntetőtagos QAOA-val szembeni előnyként nem védhető.
- Az előre rögzítés kiemelése azt sugallja, hogy a szabály megbukhatott volna, pedig nem bukhatott.

**Javítás:**
- **Átfogalmazás:** a Röviden és a H:143 legyen „megerősítő ismétlés új példányokon”, azzal a mondattal, hogy a szimuláció alapján a teljesülés esélye ≈ 1 volt.
- **Kontextus a H1 mellé:** a pen ideális utószűrt értéke (2,2%), az egyenletes érvényes tipp (1,23%), és hogy a λ a nyers mérőszámra lett választva.
- **A H3 neve** legyen „driftellenőrzés”, és a kívül eső jóslatok száma (5–8/30, mind pozitív irányú) kerüljön be a szövegbe.
- **Ha még futtatsz:** pen r = 3 γmax+1-gyel (vagy kisebb λ-val) és pen r = 6 is legyen az új példányokon. A λ-t az utószűrt mérőszámra kell választani.

---

## Fontos

### F-1. A büntetőtagos alapvonal λ-rácsa lefelé nincs lezárva; a „3,1–6,8-szoros” túlzó, utószűrve a különbség el is tűnhet

**Hol:**
- A:11 („sokkal jobb a büntetőtagosnál”), A:123 („akkor is 3,1–6,8-szoros”), A:617;
- H:134, H:232, H:626;
- `d2d_v2.py:36` (`LAMBDA_FACTORS`), `results_v3/megjegyzesek_v3.md:12`, `eredmenyek_v3.md:97`.

**Mi a gond:**
- Az A:617 indoklása szerint a γmax+1 „a legkisebb érték, amelynél az érvénytelen kiosztás biztosan drágább”. Ez csak a legrosszabb esetre igaz korlát.
  - A 40 db 12 qubites példányon a büntetett QUBO globális minimuma 1,0·γmax-nál és 0,75·γmax-nál is mind a 40-en érvényes, és az igazi optimum.
  - 0,5·γmax-nál 35/40-en igaz ez (Módszer-bíráló).
- r ≥ 6-on a kisebb λ már nyersen is jobb a büntetőtagosnak.
- A bemutató oldal a rácsszélt nem említi. A H:626 annyit mond: „ami neki kedvez. A KM így is jobb.”
- A büntetőtagos példányonkénti tanítást (INTERP) sem kapott, az csak a KM-re futott (`d2d_v3.py:914`).

**Bizonyíték:**
- Ideális szimuláció, 30 tesztpéldány. A rámpát a kiválasztó példányokon választottuk P(opt)-szabállyal, ami a pen-nek kedvez.
- Ezért a KM r = 12-n itt 37,40%. A fő táblázat energia-szabállyal 33,9%-ot ad.
- A γmax+1-, 0,75γmax- és 0,5γmax-oszlopot két bíráló egymástól függetlenül számolta, ±0,2 ponton belül egyezően.
- A 0,25γmax-oszlop csak az egyiktől van, és ott nem ellenőrizte senki, hogy a büntetett minimum érvényes-e. Már 0,5γmax-nál 5/40 példányon nem az.

Részlet (nyers / utószűrt P(opt), %):

| r | pen γmax+1 (r ≥ 4-en a projekté; r = 3-on a projekt 2γmax-ot használt) | pen 0,75γmax | pen 0,5γmax | pen 0,25γmax (egy bíráló) | KM |
|---|---|---|---|---|---|
| 3 | 1,63 / 4,42 | 1,73 / 6,36 | 1,46 / 10,15 | 0,49 / 16,11 | 16,07 / 16,07 |
| 6 | 5,40 / 7,98 | 7,32 / 11,23 | 8,36 / 18,43 | 2,90 / 25,37 | 23,97 / 23,97 |
| 12 | 12,09 / 14,30 | 14,87 / 18,96 | 16,03 / 29,06 | 5,10 / 22,24 | 37,40 / 37,40 |

- **Nyersen:** a KM/pen arány r = 12-n 3,1× helyett ~2,3–2,6× (P(opt)-szabállyal: 37,6 / 16,06), r = 4-en 6,8× helyett 5,6×.
- **Utószűrve:**
  - r = 3-on és r = 6-on a 0,25γmax-os pen eléri a KM-et (16,1 vs 16,1; 25,4 vs 24,0), de csak 3–11%-os érvényes aránnyal, ami zaj mellett tovább esne. Ezt csak egy bíráló számolta, a kódolás érvényessége ellenőrizetlen.
  - A két bíráló által egyezően számolt 0,5γmax-nál: r = 6-on 18,4 vs 24,0, r = 12-n 29,1 vs 37,4.

**Javítás:**
- **Az állítás:** „nyers P(opt)-ban legalább ~2,5-szörös” (vagy a bővített rács értéke).
- **A λ-rács** bővítése 0,5–1,0·γmax-ra, a büntetett minimum érvényességének példányonkénti ellenőrzésével.
- **A rácsszél-megjegyzés** a bemutató oldalra is kerüljön.
- **A hardveres állításokhoz** (amelyek utószűrtek) mondd ki, hogy erősebb büntetőtagos változattal nem vetetted össze.

### F-2. Az 5. futás 95%-os intervalluma csak a shotzajt tartalmazza

**Hol:** A:37, A:552; H:143, H:573; `results_hw5/eval_hw5.py:104–110`.

**Mi a gond:**
- A bootstrap áramkörönként a mintákat húzza újra multinomiálisan, a KM-et és a pen-t egymástól függetlenül. A 10 példányt rögzítve hagyja.
- Ez a rögzített szabálynak megfelel (`predictions_hw5.md:19`). A dokumentumok viszont megszorítás nélkül közlik, ami a „15 példányon” mellett általánosításnak olvasható.

**Bizonyíték** (három bíráló egybehangzóan; a kódot magam is megnéztem):

| Módszer | 95%-os intervallum |
|---|---|
| csak shotok (a projekté) | [10,71; 12,38] |
| példány + shot | [9,42; 13,67] |
| párosított t, n = 10 | [9,35; 13,71] |

A példányok közti szórás (3,05 pont) 2,3-szorosa a példányonkénti shotszórásnak.

**Javítás:** „[10,7; 12,4] (csak mintavételi zaj, rögzített példányok); a példányok közti szórással [9,4; 13,7]”. A H1 ítélete nem változik.

### F-3. „Hasznosnak csak utószűréssel látszik”: lövésenként utószűréssel sem hasznos

**Hol:** A:14, H:137, `qaoa_magyarazo.html:362`.

**Mi a gond:**
- Az utószűrés nem termel több optimális mintát, csak eldobja az érvényteleneket.
- Lövésenként a KM 5,20% optimumot ad (15 példány átlaga), a triviális mintavevő 6,25%-ot, és annak minden mintája érvényes.
- Az utószűrt 13,7% a feltételes eloszlás minőségét méri, nem hasznosságot. A mondat így implicit előnyállítás.
- Máshol helyesen fogalmazol: H:629 („Utószűrés nélkül a zajos KM nem ver egy triviális véletlen mintavevőt”), A:217.

**Javítás:** „Az érvényes mintákon belül az eloszlás az optimum felé tolódik (13,7% az egyenletes 1,23% helyett), de lövésenként az optimum hozama utószűréssel együtt is a triviális mintavevő 6,25%-a alatt van.”

### F-4. A valódi mintaegység kicsi; a futásokon átívelő „megerősítés” időbeli stabilitás, nem általánosítás

**Hol:** A:14, 17, 282–299, 620; H:137, 342–356, 627.

**Mi a gond:**
- **Ugyanaz a hardver mindenhol:** mind a 6 IBM-beküldés 12 qubites jobjai ugyanazt a 12 fizikai qubitet használják (51–55, 58, 59, 71–75; magam is ellenőriztem a result-fájlokból). Az 1–4. futás ugyanazt az 5 példányt használja.
- **Ismételt számolás:** a „20/20” és a „10 páron 10/10” ugyanazt az 5 példányt számolja többször.
- **Minden ± a binomiális szintre vonatkozik:**
  - 5 példányon az előjelpróba legkisebb kétoldali p-je 0,0625.
  - A példányok közti SE az utószűrt P(opt)-nál a binomiális 1–3-szorosa. Például a 4. futás r = 6: 2,83 vs 0,87 pont.
  - Job szinten a binomiális hiba alábecsül: ugyanaz az r = 6 áramkör azonos beállítással 16,24% → 18,81% két nap között (binomiális z = 2,1).
- **A Korlátok tudja, a törzsszöveg nem:** a Korlátok (A:620) kimondja a függetlenség hiányát, a törzsszöveg mégis n = 20-ként és n = 10-ként közli.

**Javítás:**
- „5 példány, 2 futás” a „10 pár” helyett;
- a hardveres táblákba a példányok közti SE is kerüljön;
- a Röviden mondja ki: minden hardveres eredmény egy gyűrűn, egy gépen készült.

### F-5. IonQ: a „másik háromban a két gép egyezik” és a „tehát a SWAP-ok hiánya nem hozott előnyt” nem következik

**Hol:** A:41–42, 586, 590–591; H:144, 638, 733; ALT:13–14, 31; `results_oq1/runs/eval_20261124_134525/diag_oq1.md:54–61`.

**Mi a gond:**
1. **Kizárás az adat láttán.** A kizárt regisztert az adat láttán választottad, és csak az IonQ-n volt a legrosszabb.
2. **A nem szignifikáns nem egyezés.** n = 300 mellett a különbség intervalluma ±6 pont, 80%-os erővel csak ≥ 8,6 pontos eltérés lenne kimutatható.
3. **A csak-W ott is rosszabb.** Ugyanezen a három regiszteren a csak-W szignifikánsan rosszabb az IonQ-n. Ezt az A:591 közli is, de a Röviden „egyezést” mond.

**Bizonyíték** (két bíráló egybehangzóan, a nyers kimenetből):

| Mennyiség | IonQ | kingston | különbség [95%] |
|---|---|---|---|
| KM r = 3, érvényes | 74/300 = 24,7% | 792/2048 = 38,7% | −14,0 [−19,0; −8,4] |
| KM, a 0. regiszter nélkül | 46,3% | 46,6% | −0,3 [−6,3; +5,8] |
| KM, mindkét gép a saját legrosszabb regisztere nélkül | 46,3% | 49,2% | −2,8 [−8,8; +3,2] |
| csak W, a 0. regiszter nélkül | 73,0% | 82,0% | −9,0 [−15,7; −3,0], p = 0,003 |
| KM, utószűrt P(opt) | 7/74 = 9,5% [4,7; 18,3] | 15,9% | a dokumentumban hibahatár nélkül (A:586) |

További gondok:
- **„Rosszabb” vagy „nem jobb”?** A „rosszabb lett” (H:638, H:733, ALT:31) és a „nem jobb” (A:40) felváltva szerepel.
- **Két jóslatfájl.** A `results_ionq/predictions_ionq.md` (16:00) egyoldali H1-et és 499 mintát rögzített, a `results_oq1/predictions_oq1.md` (17:44) kétoldali P1-et, P2-t és 300 + 200 mintát. Mindkettő a beküldés előtt készült, de az átírást sehol nem említed.

**Javítás:**
- „A 0. regiszter utólagos kihagyásával a különbség −0,3 pont [−6; +6]; ekkora mintán ennél kisebb eltérés nem zárható ki.”
- Az A:42-be: „ebben a futásban”.
- Egységesen: „P1 szerint rosszabb, de csak a »nem jobb« szilárd”.
- Egy mondat a jóslat átírásáról.

### F-6. „Minden kontrollnál … 15 példányon”: a 10 új példányon nem futott kontroll

**Hol:** A:14, H:137.

**Mi a gond:** az 5. futás csomagja (`results_hw5/hw/package_meta.json`) 37 áramkörből áll:
- 15 db `cp_seq_r3` és 15 db `pen_r3`;
- 2 db csak-W, csak a horgonyokon (1013, 1016);
- 5 db SPAM.

γ = 0 és fordított előjelű kontroll nincs benne, a pen r = 6 sem. A kontrollokkal és a pen r = 6-tal szembeni fölény továbbra is csak a régi 5 példányon mért.

**Javítás:** „a büntetőtagos r = 3-nál 15 példányon jobb; a kontrolloknál és a büntetőtagos r = 6-nál a régi 5 példányon”.

### F-7. Az „Ami ebből szilárd” két pontját a saját adatod cáfolja vagy nem méri

**Hol:** A:30–33, 473–479; H:506–510; ALT:178.

**Mi a gond:**
- **„A várakozás kb. 1/140 µs rátával viszi el a gerjesztést.”** Ez a 2–3. futásra illesztett érték.
  - A 4. futás mintán kívüli próbáján a W + 8 / 32 / 48 µs csoport érvényes aránya és 0-súlya az S- és a D-táblában is KINT van (`results_hw4/hw/runs/submit_20261120_140428/eval_hw4.md:16, 18, 20, 34, 36, 38`; magam is megnéztem).
  - A nyers adatból visszaszámolt ráta a várakozás hosszától függ: 1/98 µs (8 µs) és 1/169 µs (48 µs) között. Az A:522 maga írja, hogy a lecsengés nem tisztán exponenciális.
- **„A twirling a lecsengést szimmetrikus bitfordítássá alakítja.”** Az A:478 szerint ez „értelmezés, nem mérés”, a Röviden mégis szilárd tényként közli. Mért tény csak a súlyeloszlás eltolódása (r = 6: 0-s súly 12,9 / 15,4%, 2-es súly 27,7 / 19,8%).
- **A harmadik pont** („a hibák mintánként halmozódnak”, arány 1,24–1,30) megáll.

**Javítás:** megfigyelésként közöld: „a várakozás a T1-nél gyorsabban visz, 1/100–1/170 µs közötti, nem egyetlen exponenciális szerint; twirlinggel kevesebb a 0-s és több a 2-es súly (az ok értelmezés)”.

### F-8. A hozzájárulás nincs pozitívan megnevezve, és a saját munka nincs elhatárolva az AI-agentekétől

**Hol:** A:15, 47, 54, 458, 601; H:139, 152, 155, 612; IRO:70, 77.

**Mi a gond:**
- **A hozzájárulásról csak tagadás van.** A vizsgáztató azt olvassa, mi nem a munka („nem új módszer”, „nem előny”), azt nem, hogy mi. Pozitív megnevezés csak egy belső fájlban van (`results_v3/megjegyzesek_v3.md:3`).
- **A saját munka nincs elkülönítve.** A dokumentumok tisztességesen közlik, hogy a review-kat, az irodalomkutatást, az M3-illesztést és a 4. csomagot AI-agentek készítették. Azt viszont nem, hogy mi a saját tervezésed, kódod és ellenőrzésed.
- **A „független review” erős szó.** A szerző által megbízott agent nem független a szó bírálati értelmében (A:47, 54; IRO:77: „Három független Fable-agent…”).

**Mi a hozzájárulás valójában (vélekedés):**
1. **Mennyiségi negatív eredmény:** a utolérési mélység (12 qubiten ~1800 CZ) és a hardveren elérhető 400–550 CZ közti rés.
2. **Hardveres vizsgálat** kontrollokkal és cáfolható, meg is bukott zajmodell-jóslatokkal.
3. **A gerjesztésszám-megőrző áramkörök sajátos zajérzékenysége:** a twirling 11 pontot ront, a középső várakozás többe kerül, mint a kapuk.
4. **Az előjel/alapállapot-kontroll.**
5. **Kihasználatlan feszültség:** az LR-QAOA-cikk címe skálázási előnyt ígér, itt ugyanez a protokoll gyorsabban romlik, mint az 1-opt. Ezt sehol nem tárgyalod.

**Javítás:** a bemutató oldal elejére egy 4–5 pontos „Hozzájárulás” és egy „Ki mit csinált” bekezdés. A „független review” helyett: „külön AI-agenttel végzett ellenőrzés, független kóddal”.

### F-9. Egyetlen megmaradt elsőségi állítás ütközik a „nem új” keretezéssel

**Hol:** IRO:281.

**Mi a gond:**
- Szó szerint ez áll ott: „…csak szimulációk, ez lenne az első hardveres adat erre a feladatosztályra.”
- A november 6-i tervből maradt bent, forrás és szűkítés nélkül.
- Ugyanez a fájl idéz hardveres one-hot / XY-QAOA futásokat (IRO:368, 392, 393). Tág olvasatban tehát nem igaz, szűk olvasatban (vezeték nélküli csatornakiosztás) ellenőrizetlen.

**Javítás:** töröld, vagy szűkítsd: „tudomásom szerint D2D-csatornakiosztásra kényszermegőrző QAOA hardveres futását nem közölték; one-hot XY-QAOA más feladatokra már futott hardveren (Niroula, He, Bucher)”.

### F-10. A kiinduló cikkhez vezető híd hiányzik, és egy használt módszer forrás nélkül szerepel

**Hol:** A:58, 88–90, 627; H:161, 187–189, 731; IRO:155, 160–178.

**Mi a gond:**
- **A motiváció és a mérés között nincs híd.**
  - A motiváció a Nemkin–Alghazali–Cinkler–Friedl–Kabódi-cikk, ahol a D-Wave hibái 50–250 változónál jelentkeztek.
  - A munka 12–18 qubiten mér, más példánymodellen, ahol a klasszikus módszerek mindent azonnal megoldanak. A cikk saját alapvonala (tabukeresés) nem fut.
  - Arra, hogy a kényszermegőrző felírás segítene-e a cikk problémáján, az anyag nem válaszol. A „Következő lépések” ezt nyíltan jelzi (A:627).
- **Hiányzó irodalom** (grep-pel ellenőriztem: Zhou, Farhi és Wallman egyik dokumentumban sem szerepel; Streif csak a tervben; Bärtschi és Hen csak más cikkek társszerzőjeként):
  - **Az INTERP forrása:** Zhou, Wang, Choi, Pichler, Lukin, PRX 2020. A módszert névvel használod (A:132), hivatkozás nélkül.
  - **Az eredeti QAOA:** Farhi és mtsai, 2014.
  - **Streif és mtsai (arXiv:2011.06873):** csak a tervben szerepel (IRO:155), pedig éppen az érvényes altérben maradásról szól zaj mellett.
  - **Kisebb súlyú hiányok:** Bärtschi–Eidenbenz (Grover-keverő), Hen–Spedalieri, Wallman–Emerson (twirling), Bonet-Monroig és mtsai (az utószűrés mint szimmetria-ellenőrzés).

**Javítás:**
- Az összefoglalóba egy mondat: „a kiinduló cikk kérdésére (50+ változó) ez a munka nem ad választ”.
- Az INTERP és Streif hivatkozása az „Irodalmi elhelyezésbe”.
- Ha marad időd, a cikk kvantált kis példányain KM, büntetőtagos és tabu egy táblázatban.

### F-11. Elavult állapotmondatok a vizsgáztató által olvasott oldalakon

**Hol:**
- **H:514.** Ezt írja: „4. futás, előre rögzített jóslattal (kész, nincs beküldve; egy job, kb. 34 s) … futtatnánk”. Közben a H:525–558 ugyanennek a lefutott futásnak az eredményét közli.
- **IRO:127.** „A második csomag kész… Nincs beküldve.”
- **IRO:300.** „Skálázásról nincs állítás”, holott az IRO:103 36 qubitig skáláz.
- **IRO:67.** „frissítve november 19.”, az 5. futás és az IonQ hiányzik.
- **`qaoa_magyarazo.html:363`.** Csak az első futást ismeri; a `:343–363` „új módszer”-ről beszél.
- **A:330.** „Harmadik félnél még nincs rögzítve; a futás előtt érdemes elküldeni a hash-t.” A futások azóta lementek.

**Javítás:** egy átolvasás múlt időre; az irodalomoldal fejlécébe a tényleges dátum; a magyarázóban „kényszermegőrző / büntetőtagos” az „új / régi” helyett.

---

## Kisebb

**Számok és megfogalmazás (mind ellenőrizve):**
- **„Minden mélységen 9–11 ponttal javult” (A:23, A:434, H:486).** r = 6-on csak 8,1 pont (18,3 − 10,3), helyesen „8–11”. Ugyanitt ×1,78 helyett ×1,79.
- **A:484 „kb. kétszer olyan hosszan (43 µs)”.** A 2× változat 30 µs, a 43 µs a 3×-osé (az A:511–512 táblázat helyes).
- **„15 példányból csak egyen lépi át” (A:39, A:566, H:143, H:591).**
  - Számszerűen az 1013 is fölötte van: 129/2048 = 6,30%. Az 1020 pontosan 6,25%.
  - Szignifikánsan csak az 1031 (z = +2,3); 15 próbára korrigálva (Bonferroni) ez is p ≈ 0,1.
- **„Ugyanannyi az érvényes aránya (19,5% a 17,4% mellett)” (A:520, H:542).** A különbség 2,1 pont, ~3,9 SD. Helyesen: „nem kisebb, sőt nagyobb”.
- **„Az eddigi legjobb 18,8% (r = 6)”, „r = 6 körül tetőzik” (A:36, A:526, H:547).**
  - Ugyanannak az áramkörnek két mérése közül a nagyobb; a másik 16,2%.
  - Az r6 − r3 különbség a 4. futásban +5,3 [−1,6; +12,2].
- **„Twirling nélkül r = 4/6-on +3,5 pont → nem lehet csak kiszivárgás” (A:436).** Példányonként r = 6-on [−1,5; +8,5]. Hipotézisként kell jelölni.
- **„Saját méreten újraválasztva 0,3–2,0 ponttal” (A:125, H:234).** A tényleges tartomány −0,04 … +1,97.
- **„Az elszámolt idő jellemzően a becslés 1,5–3-szorosa” (A:229, H:602).** Mérve 1,29× (42 s / 32,6 s).
- **„W + 16 µs” két jelentésben szerepel.**
  - A:440, H:414: 12,4 µs várakozás, teljes hossz 16 µs → 56,9%.
  - A:522: 16 µs várakozás → 46,4%.
- **„Kb. kétszer gyorsabb, mint a kapuk közti időben” (A:474).** Csak twirling nélkül igaz.
- **Az M2 a küszöbön bukott (A:356, H:408).** 3/11, a harmadik pár 0,43 ponttal lóg ki, és az S-próba nem a rögzített kóddal futott. Érdemes kiírni.
- **A 15 qubites összevetés (A:406, H:458) a négy jóslat közül a legalacsonyabbat idézi.** A jóslatok sávja 25,7–35,8%, illetve 14,6–23,6% volt.
- **A P1-oszlop (A:423–429) drift-korrekciót tartalmaz.** A futás előtt leírt értékek: 55,5 / 46,0 / 38,0 / 28,4 / 21,3%. Az oszlopfejbe kell a jelzés.
- **A büntetőtagos „ideális 1,17%” (A:561, H:584)** nyers érték, az utószűrt 2,04% mellett. Az ideális utószűrt 2,16%; lábjegyzet kell, mint az A:282-nél.
- **ALT apró számolási hibák.**
  - ALT:109: 233,95, nem 233,75.
  - ALT:131: „4 ponton belül” → 4,25.
  - ALT:80–81 / H:704: a „≈ 29 900 HQC” a dokumentum saját kapuszámaival 28 478.
  - A küszöb hol 0,73%, hol 0,75%, hol 0,7%.

**Források és nyomon követhetőség:**
- **Az 5. futás „23 s”-ának és a „290 s maradt”-nak nincs fájlforrása.** Az eredményfájlban `job_usage_s: 0`, `finished: null`; a fetch-napló szerint „elszámolt gépidő: 0 s”. Az utólagos lekérdezést mentsd a futás mappájába.
- **A 2., 3. és 4. csomag ugyanazt a kalibrációs pillanatképet menti** (`last_update_date` 11-19 01:06:23). Ezért:
  - a 4. futás „ezen a kalibráción 2/17” állítása (A:499) előző napi adatra vonatkozik;
  - az ALT „16:30-as kalibrációja” valójában 01:06-os;
  - az A:366 „éjszakai kalibráció” kétértelmű.
- **Hiányzó kimenet:** a „90% / 83%” gyors próba (A:88, H:187) kimenete nincs elmentve (`ideas_review/scaling_probe.py`). Az első két futás „2/17”-es helyezéséhez (A:254) nincs napló.
- **Az `eval_hw5.py` nincs a rögzített hash-ek között.** A jóslat 14:33:51-kor, a fájl 14:43:20-kor, a job 15:05:27-kor készült. Kicsi a kockázat, mert a szabály paraméterei a hash-elt JSON-ban vannak.
- **Az előre rögzítés önigazolt.** Minden jóslatfájl hash-e egyezik, és az IBM szerver oldali job-létrehozási ideje mindig későbbi a jóslatfájl mentési idejénél. A jóslat időpontját viszont csak a helyi fájlidő mutatja; harmadik félnél vagy job-tagben nincs rögzítve. Az A:623 ezt közli, a H Korlátok része nem.

**Módszer és kód:**
- **A 6,25%-os alapvonal 12 qubiten pontos, de előzetes tudást használ.**
  - Mind a 15 hardveres példány optimuma egyedi, és nem utasít el; ezt magam ellenőriztem a `package_meta.json`-ból.
  - Az alapvonal azonban azt a tudást használja, hogy az optimum nem utasít el, és konstansként van beégetve (`eval_hw5.py:23`).
  - 15 qubiten a hardveres nyers 0,76%-ot nem veted össze a saját 1,67%-os alapvonalával.
  - A „triviális” két dolgot jelöl: az 1-optot (35,8%) és a véletlen tippet (6,25%).
- **A szimulált hűtés költségvetése nincs kiírva.** Újraindításonként 3001 kiértékelés 81 / 243 / 729 állapotra, ez a teljes leszámolás 37 / 12 / 4-szerese; a „~100%” így semmit nem mond a nehézségről. Az 1-opt változatát is meg kell nevezni: a legjobb-javításos 35,8%-ot ad, az első-javításos 28,4%-ot.
- **A hangolás nem teljesen szimmetrikus.**
  - A büntetőtagos durvább rácsot kapott (0,1 × 0,05 vs 0,05 × 0,025).
  - 15 és 18 qubiten csak lokális keresést kapott.
  - Az INTERP csak a KM-re futott.
- **IonQ-bitsorrend.** Csak az Open Quantum szimulátorán ellenőrizted. Az érvényes arány a megfordításra invariáns, és a fordított sorrend 0 találatot ad, ami a helyes sorrendet támogatja. A regiszterenkénti diagnózis viszont sorrendfüggő. A következő futásba aszimmetrikus próbaáramkör kell.
- **A `metrics_from_counts` hat példányban él.** Jelenleg mind egyezik, legfeljebb 7·10⁻¹⁸ eltéréssel. A `(c − opt) / opt` opt = 0-nál nullával oszt; a mostani példányokon ez nem fordul elő.
- **Az utolérési mélység összefoglalója (A:16) a gyengébb 1-opt-változathoz mér.** Elutasítás nélküli indítással m = 2-n 19 → 40 réteg. Helyesen: „legalább 13, illetve 37”.

**Hivatkozások és megjelenés:**
- **„Az előjel szerepe pontosan ez: He és mtsai” (A:605, H:616).** He és mtsai portfólió-optimalizáláson mondják ki. A W mint a gyűrűkeverő alapállapota már Wang és mtsai cikkében szerepel, ezért a „pontosan” túlzó.
- **Sachdeva és mtsai (IRO:409).** Az összegzés szelektív: a cikk fő állítása a bíráló szerint ellenkező irányú. Ezt a bíráló az arXiv-absztraktból állapította meg, én nem ellenőriztem.
- **Lei és mtsai:** az arXiv szerint 2027, az oldalon 2026.
- **Privát linkek (H:809–817):** „Kapcsolódó beszélgetések” privát claude.ai-linkekkel és „Ewiser-fiók” megjelöléssel. A vizsgáztatónak nem nyílnak meg, és nem tartoznak rá. Bemutatás előtt vedd ki.
- **Kétértelmű futásszámozás.**
  - A „2. futás” (a 11-19 00:45-ös ismétlés) és a „Második hardveres futás” (16:18-as csomag) két különböző futás.
  - Az „ötödik futás” valójában a hatodik kingstoni futás.
  - Egy táblázat (dátum, csomag, név) és egyetlen számozás megoldaná.
- **Kisebb következetlenségek:** a „CP” és a „KM” elnevezés keveredik. A 4. futás „6% téves riasztás” értéke 100 szimulációból jön (±2,4).

---

## Várható védési kérdések

1. Ha nem új módszer, és nincs előny, mi a hozzájárulás? (F-8)
2. Megbukhatott volna az 5. futás szabálya? Miért egy nyersen véletlenszintű büntetőtagos ellen mértél? (K-1)
3. Miért a λ-rács alsó széle a „legjobb”, és mi történik alatta? (F-1)
4. Mit ér a 13,7% utószűrve, ha lövésenként 5,2%, egy érme pedig 6,25%? (F-3)
5. Mit mond ez a kiinduló cikk D-Wave-es problémájáról 50–250 változónál? (F-10)
6. Miért one-hot, 12 qubittel? A 3 opció 2 qubiten is elfér (8 qubit), és van domain-wall és Grover-keverő is. (nincs mérés)
7. Az LR-QAOA-cikk skálázási előnyt állít, itt gyorsabban romlik, mint az 1-opt. Miért? (F-8)
8. Ki mit csinált: mi a saját munka, és mi az AI-agenteké? (F-8)
9. Mi bizonyítja, hogy a jóslatok a futás előtt készültek? (csak helyi hash és időbélyeg)

---

## Mi bírja ki a kritikát

- **A számok reprodukálhatók.**
  - Az adat-, a statisztikai és a módszertani bíráló a nyers countsból és a JSON-okból számolt újra, 0 eltéréssel.
  - Ez lefedi a v3 hardveres táblákat, a 2–5. csomag minden fő számát, az M3-at, az IonQ-t, az ideális és zajos szimulációt, a CZ-számokat és a skálázást (r* ±1 rétegen belül).
- **A módszer helyes.**
  - A QUBO → Ising átírás 40 példány × 8 λ mellett ≤ 8·10⁻¹⁴ pontossággal egyezik.
  - A fázisoperátor és a keverők előjele és szögfaktora ≤ 2,5·10⁻¹⁴ pontossággal egyezik a referenciával.
  - A gépre küldött 90 logikai QPY megfelel a referenciának.
  - Az XY-keverő regiszterenként megőrzi a Hamming-súlyt (‖[U, N]‖ = 0).
  - A W-állapot a −Σ(XX+YY) one-hot blokkjának alapállapota.
  - A nem kommutáló gyűrűélek kezelése következetes a szimulátor és az áramkör között.
- **A „QAOA nem jobb a klasszikusnál” állítás.**
  - Minden dokumentumban következetes; az 1-opt 35,8% az r = 12-es KM 33,9%-ával szemben.
  - Minden hiányzó klasszikus alapvonal csak erősítené.
- **A KM > büntetőtagos irány nyers P(opt)-ban.**
  - Szimulációban a bővített λ-ráccsal is legalább ~2,3-szoros.
  - Hardveren azonos mélységnél és közel azonos CZ-számnál (393 vs 338) 10/10 új példányon.
  - Az utószűrt különbség párosított t-intervalluma (n = 10) [9,35; 13,71], az előjelpróba p = 0,001.
  - A büntetőtagos mért utószűrt értéke (1,89%) maga is a véletlen fölött van, tehát nem halott áramkörhöz mértél.
- **Az előjel-kontroll.** Fordított előjellel 0,01%, hardveren 0,00–0,03%.
- **A twirling-hatás valós.**
  - +11,25 pont [9,41; 13,09], 5/5 példányon.
  - Az A/A-kontroll −0,19 pont.
  - Egy órán belül megismételve +10,7.
  - A twirling nélküli KM r = 3 érvényes aránya négy jobon át stabil: 37,6 / 37,9 / 38,6 / 38,6% (χ² p = 0,35).
- **Az előre rögzítés formailag rendben van.**
  - Minden hash egyezik: hw2 `d2ef109b…`, hw3 `983941e4…`, hw4 `244efb90…` (+5 fájl), hw5 `ced83dae…`, oq1 `2ffc4154…`.
  - Az IBM szerinti job-létrehozás mindig későbbi a jóslatfájl mentési idejénél.
  - Az új példányok kiválasztása nem szelektív: a fájlsorrend következő 10 eleme, kihagyás nélkül.
- **A negatív eredmények őszinte közlése.**
  - A 16 számszerű modellítéletből 11 bukott, és mindet bukásként közlöd.
  - Közlöd a szűrő torzítását és az r = 4 teszthalmazból választását is.
  - A szimulációs próbákra Bonferroni-korrekciót alkalmaztál (116 próba).
- **Tanító–teszt szétválasztás és determinizmus.** A kiválasztó és a teszt magok diszjunktak, a rámpa célfüggvénye nem használja az optimumot, és minden véletlenforrás rögzített magú.
- **A hivatkozások léteznek.** 21 tételt ellenőriztünk az arXivon, kitalált hivatkozás nincs. A három alapforrás (Montañez-Barrera–Michielsen, Wang és mtsai, He és mtsai) azt állítja, amit a dokumentumok mondanak róla.

---

*A bírálók jelentései és a saját ellenőrző szkriptem (`sajat_h1_risk.py`) a munkamenet jegyzetmappájában vannak:*
- *`a3_modszer_findings.md`: teljes;*
- *`a1_allitasok_findings.md`, `a2_stat_findings.md`, `a4_keretezes_findings.md`: tömörítve, minden számmal.*

*A bírálók számoló szkriptjei a munkamenet ideiglenes mappájában voltak; ezek nem tartósak.*

---

## Utóirat (2026-11-25)

- **Javítások:** a szövegbeli találatok nagy részét 2026-11-24 15:51–16:20 között egy másik munkamenet már beírta a dokumentumokba. Ugyanez a munkamenet futtatta az ideális λ-bővítést (`results_lambda/lambda_sens.md`, `lambda_penfair.md`) és a példányszintű CI-t (`results_hw5/utolagos_hw5.md`). A dokumentumok mentése a javítások előtt: a munkamenet jegyzetmappájában, `backup_20261125/`.
- **K-1 / F-1 kísérleti válasz:** a 7. kingstoni futás (`results_hw6/`, job `dc3hbr2nj2vs73dibgh0`) erősebb büntetőtagos ellen, előre rögzített, kockázatos szabályokkal mért. Utószűrve a KM r = 3 előnye:
  - **az azonos mélységű, λ = 0,5γmax-os büntetőtagos ellen:** +3,0 pont [0,8; 5,2] (R1 teljesült, de kisebb a jósoltnál);
  - **az r = 6-os ellen:** +1,1 pont [−1,1; 3,3] (R2 döntetlen).
  - Nyersen a KM 15/15 példányon jobb.
  - A K-1 olvasata tehát megerősítést kapott: a 6. futás +11,5 pontja nagyrészt a gyenge ellenfélből jött.
- **Előre rögzítés:** a jóslat hash-e a job tagjeiben szerepel, de a tag a tulajdonos által módosítható (`update_tags`). Ez önigazolt rögzítés, plusz egy szerveroldali, de átírható jel.
