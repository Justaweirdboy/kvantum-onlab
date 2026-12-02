# Önlab részeredmény: kényszermegőrző QAOA D2D csatornakiosztásra

2026-11-18 (v3, javított keverő-előjellel újramérve; 2026-11-19: a megismételt, a második és a harmadik hardveres futással kiegészítve; 2026-11-20: M3 zajmodell és a negyedik futás; 2026-11-20/24: IonQ Forte-1 próba és az ötödik futás 10 új példányon; 2026-11-25: a hetedik kingstoni futás erősebb büntetőtagos ellen, 15 új példányon; 2026-11-26/29: az 1–2. kutatási hullám (újraelemzések és szimulációk, gépidő nélkül); 2026-11-29: a 8. kingstoni futás (Q1, kontrasztjóslattal); 2026-11-29: a 9. (Q2) és a 10. kingstoni futás (8 qubites kódolás) és a 11. (8q2, 86 új példány) és a 12. (8q3, KM vs büntetőtagos a bináris kódban) és a 13. (8q4, a büntetőtagos mélységskálája); 2026-11-30: a 14. kingstoni futás (a cikk teljes modellje, KM vs büntetőtagos)) · Barátfalvi László Imre · konzulens: Dr. Cinkler Tibor

Korábbi változatok: 2026-11-03, 2026-11-06, 2026-11-09. Azokat a végén, az „Előzmények” részben foglalom össze.

## Hozzájárulás

Amit a munka mutat (nem új módszer, nem klasszikus előny):

- **Mennyiségi negatív eredmény.** Ideális szimulációban a QAOA-nak 12 qubiten legalább kb. 13 réteg (kb. 1800 CZ-kapu) kell ahhoz, hogy egy lokális keresési újraindítást utolérjen. A mai hardveren viszont már 400–550 CZ-nél a zaj dönt.
- **Hardveres vizsgálat kontrollokkal és cáfolható jóslatokkal.** Kontrollok: csak W, γ = 0, fordított előjel, A/A ismétlés. A zajmodellek előre rögzített, számszerű jóslatai közül több megbukott, és a bukásokat közlöm.
- **A gerjesztésszám-megőrző áramkör sajátos zajérzékenysége.** A twirling 11,3 ponttal rontja az érvényes arányt (5/5 példányon), és az áramkör közepére tett várakozás többe kerül, mint a kapuk (a kétszer hosszabb KM r = 3: 38,6% helyett 17,4%).
- **Az előjel- és alapállapot-kontroll.** Fordított előjellel a rámpa ≈ 0%-ot ad szimulációban (0,01%), hardveren 0,00–0,03%-ot.
- **Kihasználatlan feszültség az irodalommal.** A Linear-Ramp QAOA cikk címe skálázási előnyt említ; ugyanez a protokoll itt, ezen a példánymodellen rögzített mélységnél gyorsabban romlik a mérettel, mint az 1-opt. Az ok nagyrészt entrópikus; az előre rögzített fix-T_eff jóslat megbukott (`hullam1/OSSZEFOGLALO.md` 4. szakasz, `hullam1/termikus/`).

**Ki mit csinált.** **Vázlat, László ellenőrzi és kiegészíti:** A dokumentumok szerint Claude AI-agentek végezték a kód- és adatellenőrző review-kat (2026-11-10, 2026-11-18, 2026-11-24), az irodalomkutatást, az M3 zajmodell illesztését és a 4. és 5. hardveres csomag összeállítását, a λ-érzékenységi szimulációkat (`results_lambda/`), az IonQ-futtató eszközöket, valamint a 2026-11-24-i dokumentumjavításokat. Az önellenőrzést és a hash-eket László ellenőrizte (M3 és 4. csomag). [A saját tervezés, kód és ellenőrzés leírása: László tölti ki.]

## Röviden

- **A QAOA nem jobb a klasszikus heurisztikánál, mintánként sem.** Ezeken a kis példányokon egy triviális klasszikus heurisztika (véletlen kezdés + 1-opt lokális keresés) az újraindítások 35,8 / 33,7 / 32,9%-ában eléri az optimumot (12 / 15 / 18 qubit). Ez ugyanannyi vagy több, mint az ideális, zajmentes kényszermegőrző QAOA legmélyebb mért változata (r = 12: 33,9 / 26,7 / 22,9%). A szimulált hűtés gyakorlatilag minden újraindításból megoldja a példányokat.
- **Amit az eredmények mutatnak:**
  1. A kényszermegőrző (KM) QAOA nyers P(opt)-ban sokkal jobb a büntetőtagosnál, azonos vagy kisebb mélységgel. A büntetőtagosnak legkedvezőbb λ- és rámpaválasztással, lefelé bővített λ-ráccsal 12 qubiten r = 4–12-n is 2,3–5,6-szoros. Utószűrve viszont a különbség kicsi: r ≥ 6-on, utószűrt mérőszámra választott λ-val, ideálisan el is tűnik (`results_lambda/`). A valódi gépen (7. kingstoni futás, 15 új példány) ugyanilyen erősebb büntetőtagos ellen az utószűrt KM-előny azonos mélységnél +3,0 pont [0,8; 5,2], a kétszer annyi CZ-t használó r = 6 ellen +1,1 pont [−1,1; 3,3], vagyis nem kimutatható. Nyersen a KM mindhárom büntetőtagos változatnál 15/15 példányon jobb. [2026-11-30, utólag: hatókör: a KM gépi előnyét a lecsupaszított (csak párokból álló) modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A modell, a méret és a mélység hatása nem választható szét. Lásd „Tizennegyedik kingstoni futás”.]
  2. A keverő és a kezdőállapot illesztése, vagyis a keverő előjele döntő: fordított előjellel ugyanaz a rámpa ≈ 0%-ot ad.
  3. Egy lineáris rámpa, amelynek két paraméterét egyszer, 12 qubiten választottam, példányonkénti tanítás nélkül 15 és 18 qubiten is működik. Rögzített mélységnél viszont a mérettel gyorsabban romlik, mint a lokális keresés.
  4. Zajos szimulációban és a valódi ibm_kingston gépen is a KM jobb a büntetőtagosnál és a kontrolloknál. A hardveren a gyenge büntetőtagos r = 3-nál (λ = 2γmax) ez 15 példányon igaz (ebből 10 új, megerősítő ismétlés). Erősebb büntetőtagos ellen (7. futás, 15 újabb példány) nyersen igaz, utószűrve csak kis különbséggel (lásd fent). A γ = 0 és fordított előjelű kontrolloknál csak a régi 5 példányon mértem. Minden hardveres eredmény egy gyűrűn, egy gépen készült. Az érvényes mintákon belül az eloszlás az optimum felé tolódik (13,7% az egyenletes 1,23% helyett), de lövésenként az optimum hozama utószűréssel együtt is a triviális mintavevő 6,25%-a alatt van (KM r = 3, nyersen: 5,20%). [2026-11-30, utólag: a KM gépi előnyét a lecsupaszított modellen, legfeljebb 282 CZ-s KM-karral mértük; a cikk teljes modelljén (14. futás, kb. 850 CZ) a hangolt büntetőtagos volt a jobb, lásd „Tizennegyedik kingstoni futás”.]
- **Ez nem új módszer.** Az ismert Linear-Ramp QAOA protokoll alkalmazása egy one-hot, XY-keverős felírásra. Az előjel szerepe is ismert az irodalomból (lásd „Irodalmi elhelyezés”). A kiinduló cikk kérdésére (50+ változó, D-Wave) ez a munka nem ad választ.
- **Skálázás (ideális szimuláció, 36 qubitig):** rögzített mélységnél a QAOA gyorsabban romlik a mérettel, mint a lokális keresés. Ahhoz, hogy utolérje egy lokális keresési újraindítás P(opt)-ját, 12 qubiten legalább 13, 36 qubiten legalább 37 réteg kell (az egyenletes indítású 1-opt-hoz mérve; az erősebb, elutasítás nélküli indítású 1-opttal 19, illetve 40). Ez 12 qubiten kb. 1800 CZ-kapu, a mai hardveren viszont már 400–550 CZ-nél a zaj dönt.
- **Futásszámozás:** az IBM-en tizennégy kingstoni futás volt (1–14.), az összes futás táblázata: „Az összes hardveres futás”. A szakaszcímek megtartják a régi nevet, és zárójelben adják a sorszámot.
- **Valós gépen kétszer lefutott** (1. és 2. kingstoni futás, ibm_kingston, 2026-11-18 és 2026-11-19, ugyanaz az 5 példány, futásonként 42 s gépidő). A sorrend mindkétszer ugyanaz, mint a szimulációban, az értékek kicsit rosszabbak. A KM r = 3 utószűrve 10,5–12,8%, nyersen 2,5–4,0%. A DD mindkét futásban csökkentette az érvényes minták arányát.
- **Második hardveres futás (3. kingstoni futás, 2026-11-19, 131 s): előre rögzített jóslatok és mélység-sorozat.**
  - **Jóslatok:** az előre leírt szabály szerint mindkét zajmodell megbukott. Az utószűrt P(opt)-ot minden mélységen eltalálták, de az érvényes arány nem exponenciálisan csökken a CZ-számmal, és az idő is viszi.
  - **Twirling:** twirling nélkül a KM r = 3 érvényes aránya 26%-ról 38%-ra, nyers P(opt)-ja 3,2%-ról 5,2%-ra nőtt. Így a valódi gép a zajos szimulációnál is jobb lett, de a 6,25%-os triviális alapvonal alatt maradt.
  - **DD:** az eddig használt XpXm DD rontott, az XY4 semleges volt.
- **Harmadik futás (4. kingstoni futás, 2026-11-19, 42 s): a teljes mélység-sorozat twirling nélkül.**
  - **Érvényes arány:** minden mélységen 8–11 ponttal javult (r = 6-on 8,1 pont).
  - **Utószűrt P(opt):** r = 4–6-on 3,5 ponttal nagyobb lett, r = 6-on 16,2%.
  - **Nyers P(opt):** r = 3-on a legjobb, 4,8%.
  - **Ítélet:** az előre rögzített jóslatok közül mindkettő megbukott, mert a javulás nem követte az egyszerű CZ-arányos alakot, és az utószűrt P(opt) is változott.
  - **Összevetés:** a 6,25%-os alapvonalat és a lokális keresést ez sem éri el.
- **Javított zajmodell (M3, 2026-11-20).** Regiszterenkénti súlyeloszlást modellez: bitfordítás, T1-lecsengés, mért kiolvasási hiba.
  - **Pontosság:** csak három utólagos bővítéssel lett jobb az M1/M2-nél, így sem pontos, és mintán kívül elbukik.
  - **Megfigyelések (nem teljesen szilárdak):**
    - a várakozás a T1-nél gyorsabban viszi el a gerjesztést, 1/100–1/170 µs közötti rátával, nem egyetlen exponenciális szerint (az M3 illesztett 1/140 µs-ja mintán kívül nem tartott);
    - twirlinggel kevesebb a 0-s és több a 2-es súly (az ok értelmezés, nem mérés);
    - a hibák mintánként halmozódnak.
- **Negyedik futás (5. kingstoni futás, 2026-11-20, 30 s):** az M3 előre rögzített jóslata megbukott (18 párból 15 kint).
  - **Széthúzott áramkör:** ha ugyanazt a KM r = 3-at kétszer olyan hosszan futtatjuk, az érvényes arány 38,6%-ról 17,4%-ra esik. Ez minden előre leírt feltevésnél rosszabb, és a többlethiba szimmetrikus bitfordítás, nem T1-lecsengés.
  - **Legjobb értékek a hardveren:** utószűrve 18,8% (r = 6; ugyanannak az áramkörnek két mérése közül a nagyobb, a másik 16,2%; az r6 − r3 különbség +5,3 [−1,6; +12,2], tehát az „r = 6 körül tetőzik” nem biztos), nyersen 5,2% (r = 3, az alapvonal alatt).
- **Ötödik futás (6. kingstoni futás, 2026-11-24, 23 s): megerősítő ismétlés 10 új példányon.** A KM r = 3 utószűrt P(opt)-ja **mind a 10 új példányon** nagyobb a büntetőtagosénál. Az átlagos különbség +11,5 pont, 95%-os intervallum [10,7; 12,4] (csak mintavételi zaj, rögzített példányok); a példányok közti szórással [9,4; 13,7]. A szabályok (H1–H3) teljesültek, de a szimuláció és a jóslatfájl alapján ez gyakorlatilag biztos volt (a jóslatfájl 10/10-et várt, a beküldés előtti FakeKingston-futás 10/10-et adott), ezért ez nem kockázatos próba volt. A H3 valójában driftellenőrzés.
  - **Az ellenfél gyenge:** a büntetőtagos r = 3 ideálisan is nyersen véletlenszintű (az új 10 példányon 1,19%, az egyenletes érvényes tipp 1/81 = 1,23%), ideális utószűrt értéke is csak kb. 2,1–2,2%. Ennek λ-ját r = 3-ra a kiválasztó példányok nyers P(opt)-ja alapján választottam, nem az utószűrt mérőszám szerint. Ha a λ-t a bővített rácson az utószűrt mérőszámra választom (0,5 · γmax), ideálisan a KM utószűrt előnye r = 3-on csak 1,4-szeres (16,1 vs 11,6%, a büntetőtagos érvényes aránya 8,7%; `results_lambda/lambda_penfair.md`). Ezt a változatot a 7. kingstoni futás mérte: a gépen az utószűrt különbség +3,0 pont lett. A +11,5 pont nagyságát ezért nem szabad a büntetőtagos QAOA-val szembeni előnyként olvasni.
  - **A számszerű jóslatok:** a 30 utószűrt jóslatból 5 (a jósolt SE-vel 8) esett a ±1,96 SE-n kívül, mind pozitív irányban (várható kb. 1,5). Az előre rögzített döntés nem függött ezektől.
  - **Érvényes arány:** a KM-en 37,4% (új) és 38,6% (horgonyok), a napi drift kicsi.
  - **Nyers P(opt):** a 6,25%-os alapvonalhoz képest az 1031-es példány van szignifikánsan fölötte (7,57%, z = +2,3; 15 próbára korrigálva, Bonferroni, p ≈ 0,1). Az 1013 (6,30%) számszerűen fölötte van, az 1020 (6,25%) pontosan rajta, a többi alatta.
- **Hetedik kingstoni futás (2026-11-25, 40 s): a KM r = 3 erősebb büntetőtagos ellen, 15 új példányon, kockázatos, előre rögzített szabályokkal.** Az ellenfelek: λ = 0,5γmax, utószűrt mérőszámra választott rámpával, r = 3-on és r = 6-on, és λ = γmax+1, r = 3-on.
  - **R1 (elsődleges), azonos mélység:** KM − pen r = 3 (0,5γmax) utószűrve +3,0 pont [0,8; 5,2], 12/15. Teljesült, de kisebb lett a jósolt +5,7 pontnál.
  - **R2, pen r = 6 (682 CZ):** +1,1 pont [−1,1; 3,3], 10/15, döntetlen. Ideálisan ez a büntetőtagos utószűrve 10 ponttal jobb a KM-nél, a zaj fordítja meg.
  - **Nyersen (R3):** a KM 3,98%-a mindhárom büntetőtagos változatnál (0,68–1,26%) jobb, 15/15. A 6,25%-os alapvonal alatt marad.
  - **A zajos szimuláció jóslata (R4)** 8 párból 7-ben a sávban volt. Kívül esett a pen r = 3 (0,5γmax) utószűrt értéke: 7,9% a [5,2; 7,8] helyett. A horgony (R5) a 6. futás értékénél 1,8 ponttal kisebb.
  - Részletek lent, a „Hetedik kingstoni futás” részben.
- **Nyolcadik kingstoni futás (2026-11-29 17:06, 30 s): Q1, előre rögzített kontrasztjóslattal.** A 4 előre rögzített döntés a modell oldalára esett.
  - Jobon belül az összevont kliensoldali twirl −2,9, az explicit −10,1 pont érvényes arányt veszít; hogy az ok az impulzus vagy az időtartam, nem dőlt el.
  - A forgatott bázisú várakozás bázisfüggése megerősítve; a DD ront; az út-keverőt a hardver nem igazolja. Részletek lent, a „Nyolcadik kingstoni futás” szakaszban.
- **Kilencedik kingstoni futás (2026-11-29 19:51, 25 s): Q2, a twirl szétválasztása és a Runtime-twirl.**
  - Az explicit twirl összevonthoz képesti többletveszteségének kb. ¾-e időtartam (−5,5 pont), kb. ¼-e a külön impulzusok (−2,0 pont). Az IBM Runtime-twirl ezen az előre ütemezett, kliensoldali várakozásokat tartalmazó áramkörön −16 pontot veszít a twirl nélkülihez képest, az explicit kliensoldali twirlnél (−12) is többet; ez a három példányra és erre a napra szól, a korábbi futásokra nem vihető át; az okot (stratégia vagy időtartam) a futás nem döntötte el.
  - A modell az impulzusok kárát kb. ötszörösen túlbecsüli (−11,0 jósolt, −2,0 mért). Részletek lent, a „Kilencedik kingstoni futás” szakaszban.
- **Tizedik kingstoni futás (2026-11-29 20:14, 18 s): 8 qubites kódolás.** A 8 qubites (logikai qubitszám; a gépen 12 aktív fizikai qubit fut: 8 adat- és 4 útválasztó qubit, a megtakarítás CZ-ben és időben van) KM nyers P(opt)-ja 7,25% [7,05; 7,44], vagyis az első példányátlag a 6,25%-os alapvonal fölött. Ez 3 rögzített példány, egy nap, csak lövészajos CI, és az 1019 (4,87%) az alapvonal alatt van; az átlagot az 1013 viszi (10,1%, ott a 12 qubites kar is 6,05%). [2026-11-29, utólag: 86 új példányon (11. futás) a c8 átlaga 6,06% [5,75; 6,37], NEM DÖNTHETŐ; a 7,25% nem általánosít, a 8 qubites előnye a 12 qubiteshez képest viszont megmaradt: +2,0 pont, 79/86.]
  - A 12 qubites KM ugyanazon a napon, ugyanazon a gépen 4,90%; utószűrve a 12 qubites a jobb (13,70 ± 0,85% vs 10,42 ± 0,17%, leíró összevetés).
  - Kvantumelőnyt ez nem jelent: a kimerítő keresés, az 1-opt és az SA is minden példányon megtalálja az optimumot. Részletek lent, a „Tizedik kingstoni futás” szakaszban.
- **Tizenegyedik kingstoni futás (2026-11-29 21:10, 37 s): 8 qubites kódolás 86 új példányon (8q2).** A `c8_r3` nyers P(opt)-jának példányátlaga 6,06% [5,75; 6,37], vagyis a 6,25%-os alapvonaltól nem különböztethető meg: D1 NEM DÖNTHETŐ. A 10. futás 7,25%-a tehát nem általánosít, a 40/86 példány van az alapvonal fölött.
  - A 8 qubites előny a 12 qubiteshez képest megmaradt: D2 +1,99 pont [+1,73; +2,26], 79/86 példányon pozitív (a12: 4,07%, 4/86 példány az alapvonal fölött). Utószűrve a 12 qubites a jobb (12,6% vs 9,0%).
  - A modell (M1) a sűrűbb kódot túlbecsüli (hardver/jóslat 0,82 a c8-ra, 0,93 az a12-re). Kvantumelőnyt ez nem jelent. Részletek lent, a „Tizenegyedik kingstoni futás” szakaszban.
- **Tizenkettedik kingstoni futás (2026-11-29 22:21, 34 s): KM kontra büntetőtagos a 8 qubites bináris kódban (8q3).** Ugyanabban a kódban és dekódolással, a keverőt és vele a mélységet cserélve (c8_r3, KM, vs b8_r6, büntetőtagos, λ = γmax+1), 86 új példányon a KM nyersen jobb: Δ = +1,72 pont [+1,02; +2,42], 58/86 példányon pozitív (6,96% vs 5,24%).
  - Az ekvivalencia (TOST, δ = ±1 pont) nem mutatható ki. Az arány kb. 1,3×; a 12 qubites one-hot kódon a 7. futásban 3,2–5,9× volt (más példányok, más nap).
  - A b8 nyertese a rács szélén van (r = 6), ezért az ítélet a legfeljebb 6 rétegű b8-ra érvényes. Kvantumelőnyt ez nem jelent. Részletek lent, a „Tizenkettedik kingstoni futás” szakaszban. [2026-11-29, utólag: lezárva a 13. futással, a b8 r = 6, 8 és 10 mélységén] [utólag: a 13. futás r = 6/8/10-en is a KM-et találta jobbnak (Holm); a b8 profilja lapos, r = 8-on 5,43%]
- **Tizenharmadik kingstoni futás (2026-11-29 23:39, 26 s): a büntetőtagos mélységskálája a KM ellen (8q4).** Ugyanazon a 12 fizikai qubiten c8_r3 (KM) kontra b8 r = 6/8/10, 43 új példányon, 480 lövés/kar. A KM mindhárom mélységen nyersen jobb (Holm, családi α = 5%): Δ = +1,66 / +1,50 / +1,80 pont (Holm-p 0,0098 / 0,0117 / 0,0046). A b8 profilja lapos (5,28 / 5,43 / 5,13%), a KM 6,93% (leíró). Kvantumelőnyt ez nem jelent. Részletek lent, a „Tizenharmadik kingstoni futás” szakaszban.
- **Tizennegyedik kingstoni futás (2026-11-30 14:38, 34 s): a cikk teljes modellje, KM kontra büntetőtagos (tm1).** [14. futás, 2026-11-30: 12 bináris qubiten, T(4,4)-en, 86 új példányon, a cikk célfüggvényével és kényszereivel (a projekt generátorával), mindkét karon r = 4-gyel (KM 840, büntetőtagos 854 CZ) az előre rögzített ítélet: a hangolt büntetőtagos jobb, Δ = KM − büntetőtagos = −0,43 pont [−0,61; −0,25], p = 7,6·10⁻⁶ (nyers P(opt): KM 0,74%, büntetőtagos 1,17%, 0,63×).]
  - [14. futás, 2026-11-30: a zajmodell (−0,17 pont) és a CZ-túlélési görbe (+0,08 pont) is tévedett, a mért különbség mindkettőnél negatívabb; a KM-kar hardver/M1 aránya 0,68, a büntetőtagosé 0,93 (korábban 0,82–0,93). Éjjel a beküldés NO-GO volt (kis várható erő miatt), reggel a felhasználó a beküldés mellett döntött; a NO-GO kimenetében tévedtünk, mert mindkét jóslat a valódinál kisebb különbséget várt]
  - [14. futás, 2026-11-30: hatókör: a KM gépi előnyét a lecsupaszított (csak párokból álló) modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A modell, a méret és a mélység hatása nem választható szét. Kvantumelőnyt ez nem jelent. Részletek lent, a „Tizennegyedik kingstoni futás” szakaszban]
  - [2026-11-30, utólag, 0 s-os utóelemzések: a hibaminta-elemzés (`hibaminta_tm1/hibaminta_tm1.md`) szerint a KM többletvesztesége két pár-regiszteren koncentrálódik (a hardver–M1 marginális eltérés átlaga KM 0,076, büntetőtagos 0,052; a felhasználói qubiteken nincs különbség), az optimum közeli tömeg fogy el jobban (P(távolság ≤ 1) hardver/M1: 0,71 és 0,88); az érvényes arány és az érvénytelen kód mindkét karon egyformán romlik; a kiolvasási korrekció a viszonyon nem változtat (−0,43 → −0,48 pont); a cikk saját generátorával (állandó γ = 15, egyenletes 1..5 kvantálás, páronként egy fading; `cikkhu_es_melyseg.md` A) az ideális D1 ugyanaz: KISEBB mindhárom páron (0,85 / 0,79 / 0,81), kombinatorikusan normálva mindhárom NAGYOBB; a cikkhű példányok könnyebbek és degeneráltak, ezért csak az irány vihető át; gépi korrekcióval becsülve (`cikkhu_es_melyseg.md` B, 30 tesztpéldány) egy sekélyebb KM (r = 2: 393 CZ, r = 3: 606 CZ) sem érte volna utol a d_r4-et (középső forgatókönyv −0,17 és −0,16 pont; a pontbecslés egyik forgatókönyvben sem pozitív); becslés, nem mérés.]
  - [2026-12-01, utólag, 0 s: olcsóbb KM-keverő (`../olcso_kevero/olcso_kevero.md`, terv `e9919589…`): nem kerül a d_r4 elé. A c_r4 840 CZ-jéből a keverő csak 48 (5,7%), a fázisszeparátor 352, az útvonalazás kb. 436; ez utóbbi kettő a két karon közös. Az `alt1` (809 CZ) ideálisan összeomlik, korrigálva −0,61 pont; a `star2` (825 CZ, utólagos M1) −0,26 pont; egy CZ nélküli keverő is becslés szerint −0,11…−0,15 pont. A drága rész a sűrű kölcsönhatási gráf útvonalazása a gyűrűn; 8 qubites gépi kísérlet terve (`tm2_kapu.md`, terv `b7a5d6ff…`): NO-GO, csomag nem épült. A jóslat szerint a felhasználók hozzáadása 8 qubiten kb. 2 ponttal csökkenti a KM-előnyt (L(4) +1,4, T(2,3) −0,7 pont), de a gépi szórással kalibrált erő 63% (70% kellett); tiszta M1-szórással 94% lenne.]
  - [15. futás, 2026-12-01: 8 qubiten, két jobban (tm2b, 4 × 86 példány, új IBM-fiókon, 40 s) a felhasználók hozzáadásának hatása a KM-előnyre nem volt kimutatható: I = +0,89 pont [−0,16; +1,94], p = 0,096 (jósolt kb. +2,0). Csak párok, L(4): KM +1,29 pont [+0,52; +2,05]; teljes, T(2,3): KM +0,39 pont [−0,34; +1,12], nem rosszabb. A 14. futás 12 qubites fordulása 8 qubiten nem ismétlődött meg; ez összefér azzal, hogy ott a méret vagy a hossz dominált, de nem bizonyítja (`teljes_modell/HARDVER_EREDMENY_tm2b.md`).]
  - [18. futás, 2026-12-02 02:30 (tm4, 6 job, 186 s): 12 qubiten, ugyanazon a napon 2 felhasználóval (T(2,5), 336 friss példány) a KM a jóslatához képest kevesebbet veszít, mint a büntetőtagos: Z̄_T25 = +0,10 [+0,04; +0,17], p = 0,002 (utólagos jobszintű próbával p = 0,10, a pozitív előjel nem szilárd, a többletveszteség hiánya igen); 4 felhasználóval (T(4,4), 180 példány) a tm3-hatás ismétlődött: Z̄_T44 = −0,19 [−0,28; −0,10]. A nevesített hipotézisek (T(4,4)-hez kötött, lineáris, jelenlét) közül egyik sem illik. A modellek karjai mélységben (r3 kontra r4) és CZ-számban (kb. 600 kontra kb. 850) is különböznek, ezért a fordulat nem tulajdonítható egyedül a felhasználószámnak. Az első kapu 448 lövéssel NO-GO volt; a felhasználó döntése után hash-elt kiegészítés emelte a lövésszámot 576-ra, csak az M1-jóslatból (`teljes_modell/HARDVER_EREDMENY_tm4.md`). Kvantumelőnyt ez nem jelent.]
  - [19. futás, 2026-12-02 03:56 (m3, 5 job, 120 s): m = 3 csatornával a tiltott kódszó a felhasználókra kerül, a párokon nincs. Ideálisan azonos (n, p)-n a KM kombinatorikán felüli előnye m = 3-on nagyobb (E1 NAGYOBB), nyersen változatlan. Gépen, 10 qubiten (T(2,3), r = 1, 390 friss példány, CZ-ben azonos karok) a KM nyersen jobb (1,14% vs 0,88%), de M1-en felül többet veszít: Z̄ = −0,11 [−0,18; −0,05], p = 0,001 („van M1-en felüli KM-többletveszteség az m = 3-as áramkörön”; a tm4 2 felhasználós T(2,5)-je ugyanakkor +0,10-et adott). Részletek: `tovabb/teljes_modell/m3/m3_eredmeny.md`, `tovabb/teljes_modell/HARDVER_EREDMENY_m3.md`. Az `uj` fiókon 72 s maradt.]
- **IonQ Forte-1 próba (2026-11-20, Open Quantum, 25 ingyenes kredit): nem jobb a kingstonnál.** KM r = 3: érvényes 24,7% a kingstoni 38,7% helyett; csak W: 54,5% a 78,2% helyett. Az előre rögzített P1 szerint rosszabb, a modell (P2) elbukott.
  - **Utólagos elemzés (a 0. regisztert az adat láttán hagytam ki):** a KM lemaradása egyetlen regiszterben van, abban egy hibás qubittel. Ennek kihagyásával a különbség −0,3 pont [−6,2; +6,0] (46,3% vs 46,6%); ekkora mintán ennél kisebb eltérés nem zárható ki. A csak W ugyanitt szignifikánsan rosszabb az IonQ-n (73,0% vs 82,0%).
  - **Ebben a futásban a SWAP-ok hiánya nem hozott mérhető előnyt;** a „nem jobb” szilárd, a „rosszabb” nem.
- **1–2. kutatási hullám, TTS₉₉ és idő** (`hullam1/merokeret/`): a KM r = 3 hardveres TTS₉₉-e 99 lövés [91; 109], darabszámban kevesebb, mint az 1-opt újraindításaié (134–245) és a hangolt SA-é (250). A leszámolás (81), az elutasítás nélküli tipp (71) és a tabu (84) viszont jobb, időben pedig a klasszikus nyer (≈30 ms QPU vs < 1 ms CPU).
- **A kidobott lövésekben van információ, de a triviális klasszikus társ megelőzi** (`hullam1/javitas/`): az egyetlen hibás regiszter legjobb válaszos javítása (R2) 5,2 → 10,1%-ra emeli a lövésenkénti hozamot (független kóddal újraszámolva, egyezik). Ugyanezzel a javítással egy triviális klasszikus eljárás 12,5%-ot ad (3 pár elutasítás nélkül, véletlen csatornán, a 4. pár legjobb válasszal), 1-opt folytatással a QAOA-többlet ≈ 0.
- **Twirl-mechanizmus** (`hullam1/twirl_streif/`, `hullam2/aer_ablacio/`): a koherens XY-hiba nem fő ok. A kliensoldali, összevont Pauli-twirl csak a T1-szimmetrizálást adja (a ΔP2-nek kb. 36%-át); a maradék 0 → 1 többlet csak akkor jön ki, ha a twirl Paulijai külön fizikai impulzusok. Egyik változat sem adja egyszerre mindhárom mért számot. A Q1 (8. futás) jobon belül: összevont kliensoldali twirl −2,9, explicit −10,1 pont érvényes arány; az ok nem dőlt el.
- **Nehézségi crossover, és a p = 4 alkalmatlansága** (`hullam2/nehezseg/`): nincs fázisátmenet-szerű nehézségi csúcs p ≤ 8-ig, de az új, kalibrált közös γ-jú család p ≥ 6-on nehéz. A 12 qubites p = 4 nem az: az SA 99,5%-ot ér el. Első hardveres méretnek p = 6 (18 qubit) javasolt.
- **A KM–büntetőtagos minta nagyrészt felírási és hangolási hatás** (`hullam2/potts_sb/`): a nyers hányados klasszikus SA-val is megjelenik (1,2–3,1×, a QAOA-nál 2,8–12,6×). Az utószűrt QAOA-hányados közös (Δγ, Δβ, λ)-választással 0,9–1,4×, ami a klasszikus SA sávjába esik (0,4–1,3×). [2026-11-29, utólag: a 12. futás szerint az előny a 8 qubites bináris kódban is megvan, kisebb aránnyal (kb. 1,3×)]
- **Az IWS-QAOA és az MCMC-javaslat előnye klasszikusan is elérhető** (`hullam2/iws_qaoa/`, `hullam2/mcmc/`): az IWS p = 12, r = 12-n 2,0 → 69,8%, de az r = 0 + 1-opt 74,7%. MCMC-javaslatként nincs kimutatható kvantumelőny (a γ = 0 klasszikus szorzatjavaslat is ad hasonlót).

## Mi történt: előjelhiba és javítás

1. **A korábbi szakaszok (v1, v2, tanítás, hardveres előkészítés) rossz előjelű keverőt használtak.** A kódban `rxx(2β)·ryy(2β)`, illetve `rx(2β)` állt, vagyis H_M = +Σ(XX+YY), illetve +ΣX. Ennek a W-állapot, illetve a |+⟩ a *legfelső* sajátállapota. Pozitív szögekkel a rámpa így a legrosszabb költség felé visz.
2. **Egy külön AI-agenttel végzett ellenőrzés (független kóddal) 2026-11-10-én találta meg.** Ezeket az ellenőrzéseket Claude AI-agentek végezték, a kód és az adatok alapján; nem független bírálók a szó szoros értelmében. Két másik hibát is jelzett: a CVaR 0,1 célfüggvény 10%-nál plafonba ütközik, és a „pontos” keverő CZ-többlete az általános unitér-szintézisből jött.
3. **Mi érvénytelen a régiekből:** a rámpáról, a paraméter-átvitelről és az INTERP-ről levont következtetések. A többi régi szám történeti adat, a rossz előjelű konvencióval mérve.
4. **A v3 (`d2d_v3.py`, 2026-11-18) javítja:**
   - KM: H_M = −Σ_gyűrű(XX+YY), ennek a W-állapot az alapállapota. Büntetőtagos: H_M = −ΣX.
   - A pontos keverő számmegőrző kétqubites kapukból épül, egy vonalon. Pontos az egy-gerjesztéses (one-hot) szektorban, ez az ideális futásokhoz elég. A két-gerjesztéses szektorban eltér a gyűrű-XY exponenciálistól, és zaj mellett oda is kerül súly.
   - Minden újramérve, friss példányokon, külön kiválasztó és teszthalmazzal.
   - `d2d_v3.py --selftest`: 9 ellenőrzés.
5. **A v3-at is átnézte egy külön AI-agenttel végzett ellenőrzés (2026-11-18, független kóddal), szintén egy Claude AI-agent.** 49 fő értéket független kóddal 1e-14 pontossággal reprodukált, hibás számot nem talált. A keretezést viszont túl erősnek találta, ezt a dokumentumot már az ő megállapításai szerint írtam.

## A v3 mérés

- **Feladat:** a Nemkin–Alghazali–Cinkler–Friedl–Kabódi-cikk egyszerűsített D2D csatornakiosztása. p pár, m = 2 csatorna, és egy pár el is utasítható. Páronként egy one-hot regiszter (3 qubit).
- **Méretek:** p = 4, 5, 6 pár, azaz 12 / 15 / 18 qubit.
- **Példányok:** a v2 generátora, magok 1000-től. Méretenként 10 kiválasztó és 30 tesztpéldány.
- **Szűrő:** csak az marad, ahol a mohó algoritmus nem optimális, és az egyenletes véletlen érvényes tipp legfeljebb 2%-ban találja el az optimumot.
- **Változatok:**
  - KM, szekvenciális gyűrű-keverő (élenként egymás után);
  - KM, pontos keverő (vonalon, számmegőrző kapukból);
  - büntetőtagos QAOA, hangolt λ-val;
  - kontrollok: csak W-állapot, γ = 0 (csak keverő), fordított előjelű rámpa.

A kódban és a fájlnevekben a KM jelölése `cp` (constraint-preserving), pl. `cp_seq_r3`.
- **Mérőszám:** P(opt), az optimális minták aránya. Az ideális értékek pontosak (állapotvektorból), a zajos szimulációé 4096 mintából becsült. Minden szám tesztpéldányok átlaga.
- **Mit választottam a kiválasztó példányokon:** a rámpa paramétereit és a büntetőtagos λ-t. Három kivétel van:
  - az INTERP-et szándékosan példányonként tanítom;
  - a γ = 0 kontroll β-ját példányonként a legjobbra állítom, ez a kontrollnak kedvez;
  - a második hardveres mélységet (r = 4) a 12 qubites tesztpéldányok ideális értékei alapján választottam. Csak kiválasztó adatokkal a szabály r = 2-t adott volna. A fő mélység (r = 3) mindkét esetben ugyanaz.

### A példánymodell a kiinduló cikkhez képest

| | Cikk (Nemkin és mtsai) | Ez a munka (v2/v3 generátor) |
|---|---|---|
| Elhelyezés, adóteljesítmény | 500 m × 500 m, P ~ U[1, 10] W | ugyanaz |
| Fading | páronként egy Rayleigh-együttható; a β nem függ a csatornától | független Rayleigh-együttható rendezett páronként és csatornánként |
| Útvesztés | α = 3,5 | ugyanaz |
| Kvantálás | a kvantált kísérletben β lineárisan 1–5 egészekre | log10 (dB) skálán 1–8 egészekre |
| Elutasítási költség (γ) | állandó: kvantálva 15, kvantálás nélkül a β felső korlátjának kétszerese | páronként véletlen egész 10 és 30 között |
| Büntetősúly | λ = 16, rögzített | a büntetőtagos QAOA-nál hangolt λ ∈ {γmax + 1, …, 3γmax} |
| Méretek | p, m = 1…19, kombinációnként egy példány | p = 4, 5, 6, m = 2; méretenként 10 kiválasztó és 30 tesztpéldány |
| Szűrés | nincs | csak ahol a mohó nem optimális, és az egyenletes tipp ≤ 2% |
| Mérőszám | a talált legjobb célfüggvény-érték, sértett kényszerek, futásidő | P(opt), az optimális minták aránya |

**Miért tértem el:**
- **A cikk kvantált modellje kis méretben könnyű és erősen degenerált.** A csatornafüggetlen költség miatt minden megoldásnak sok átcímkézett párja van. Egy gyors próba szerint 12 qubiten a lokális keresés az újraindítások kb. 90%-ában, a QAOA kb. 83%-ban megtalálja az optimumot, így ott a módszerek nem különböztethetők meg (a próba kimenete nincs elmentve: `ideas_review/scaling_probe.py`).
- **A szűrés viszont kiválasztási torzítás.** A „mohó 0%” ebből következik.
- **A méretek nem érik el a cikkét.** A cikk D-Wave-es hibái nagyjából 50–250 változónál jelentkeztek, ez a mai kapualapú hardveren nem érhető el.

## Eredmények: rögzített lineáris rámpa, példányonkénti tanítás nélkül

Mélységenként egyetlen (Δγ, Δβ) pár, a 12 qubites kiválasztó példányokon a várható költség alapján választva. Ugyanez megy változtatás nélkül mindhárom méretre. Optimalizálási hurok nincs.

P(opt) %-ban, 30 tesztpéldány átlaga, ideális szimuláció:

| Változat | r | 12 qubit | 15 qubit | 18 qubit |
|---|---|---|---|---|
| KM, szekvenciális gyűrű | 4 | 17,4 | 9,6 | 5,6 |
| KM, szekvenciális gyűrű | 8 | 26,3 | 19,3 | 15,3 |
| KM, szekvenciális gyűrű | 12 | 33,9 | 26,7 | 22,9 |
| Büntetőtagos (választott λ) | 12 | 10,5 | 4,5 | 1,9 |
| KM, fordított előjelű rámpa | 12 | 0,01 | 0,00 | 0,00 |

Alapvonalak ugyanezeken a példányokon:

| Alapvonal | 12 qubit | 15 qubit | 18 qubit |
|---|---|---|---|
| Érvényes kiosztások száma | 81 | 243 | 729 |
| Egyenletes véletlen érvényes tipp, P(opt) | 1,23% | 0,52% | 0,22% |
| Elutasítás nélküli véletlen tipp, P(opt) | 6,25% | 1,67% | 0,16% |
| Legjobb közös páronkénti marginális (orákulum), P(opt) | 6,25% | 2,11% | 0,41% |
| Mohó algoritmus optimális | 0% | 0% | 0% |
| **Véletlen kezdés + 1-opt lokális keresés, optimum újraindításonként** | **35,8%** | **33,7%** | **32,9%** |
| Szimulált hűtés, optimum újraindításonként | ~100% | ~100% | ~100% |

A szimulált hűtés újraindításonként 3001 költségkiértékelést használ, ez az érvényes tér 81 / 243 / 729 állapotának 37 / 12 / 4-szerese, ezért a „~100%” keveset mond a nehézségről. Az „1-opt” a legjobb-javításos változat (`d2d_v2.local_search`, 35,8% 12 qubiten); egy gyengébb, első-javításos változat ennél kevesebbet adna.

Az elutasítás nélküli véletlen tipp azért esik 18 qubiten 0,16%-ra, mert ott az optimum többnyire elutasít egy párt (a vizsgált magok közül 3/65, 23/54, illetve 37/42 esetben, 12 / 15 / 18 qubiten).

![P(opt) a rögzített rámpával](results_v3/p_opt_rampa.png)

**Mit mutat:**
- **A KM minden mélységnél messze a büntetőtagos fölött van.** A KM már r = 4-nél többet ad (17,4%), mint a büntetőtagos r = 12-nél (10,5%). Ha a büntetőtagosnak kedvező szabállyal választok (a λ, Δγ, Δβ mind a kiválasztó példányok P(opt)-ja szerint), a KM nyers előnye 12 qubiten a régi λ-rácson 6,8 / 3,5 / 3,1-szoros volt (r = 4 / 8 / 12, `review_v3/r5_penfair.out`). A lefelé bővített rácson (1,0 / 0,75 / 0,5 · γmax) ugyanez 5,6 / 2,5 / 2,3-szoros (`results_lambda/lambda_penfair.md`).
  - **Utószűrve ugyanezzel a szabállyal:** 2,2 / 1,3 / 1,3-szoros.
  - **Ha a λ-t is az utószűrt mérőszámra választom (0,5 · γmax):** r ≥ 6-on a büntetőtagos utoléri a KM-et (r = 6: 25,5 vs 24,0%; r = 8: 29,0 vs 28,4%). Ehhez viszont csak 21–34%-os érvényes arány tartozik, és 0,5 · γmax-nál a büntetett minimum 40-ből 5 példányon érvénytelen.
  - **r = 3-on ezzel a választással a KM utószűrt előnye 1,4-szeres** (16,1 vs 11,6%, a büntetőtagos érvényes aránya 8,7%).
- **Az előjel dönt.** Ugyanaz a rámpa fordított előjelű keverővel ≈ 0% (0,01 / 0,00 / 0,00), ami az egyenletes véletlen tipp alatt van.
- **A 12 qubiten választott rámpa 15 és 18 qubiten is működik.** Saját méreten újraválasztva a nyereség −0,04 … +1,97 százalékpont. Rögzített mélységnél viszont a QAOA a mérettel gyorsabban romlik, mint a lokális keresés: r = 12-nél 33,9 → 22,9%, az 1-opt 35,8 → 32,9%.
- **A két KM-keverő gyakorlatilag egyenértékű.** 12 qubiten a pontos keverő néhány mélységnél 1,3–1,9 százalékponttal jobb, és ez a Bonferroni-korrekciót is túléli. 15 és 18 qubiten nincs kimutatható különbség, és az irány is változik.
- **A lokális keresés ugyanott van, vagy följebb.** A véletlen kezdés + 1-opt az r = 12-es ideális KM-rámpánál a példányok 50 / 70 / 90%-án jobb. Ez egy nagyon egyszerű klasszikus eljárás, tehát a fenti számok az eloszlás minőségéről szólnak, nem előnyről.
- **A mohó 0%-a a szűrőből következik,** nem a példányok nehézségéből.

A teljes táblázatok minden r-rel és konfidenciaintervallummal: `results_v3/eredmenyek_v3.md`.

## Példányonkénti tanítás (INTERP, javított előjellel)

KM, szekvenciális keverő, r = 6, COBYLA a rámpából és az előző mélység INTERP-kiterjesztéséből indítva. P(opt) %-ban:

| Paraméterek | 12 qubit | 15 qubit | 18 qubit |
|---|---|---|---|
| Rögzített rámpa, r = 6 | 22,0 | 14,5 | 10,2 |
| Tanított, energia-célfüggvény, r = 6 | 29,6 | 20,2 | 16,1 |
| Tanított, CVaR 0,25, r = 6 | 26,3 | 21,8 | 18,9 |
| Rögzített rámpa, r = 12 | 33,9 | 26,7 | 22,9 |

- **A tanítás javít a rámpán,** azonos mélységnél.
- **A konvergenciáig folytatott tanítás alig változtat:** 12 qubiten 29,6 → 29,9%.
- **A CVaR 0,25 is telítődik 12 qubiten.** A CVaR 0,1-et már nem használom.
- **A rögzített rámpa r = 12-nél eléri vagy meghaladja a tanított r = 6-ot,** de csak ideális szimulációban, és kétszer annyi CZ-kapuval. Hardveren ennek nincs jelentősége.

![P(opt) tanítással](results_v3/p_opt_interp.png)

## Skálázás: ideális szimuláció 36 qubitig (2026-11-18)

**A beállítás:**
- **Szimuláció:** a kényszermegőrző áramkört csak az érvényes altérben szimulálom ((m+1)^p amplitúdó), így 36 qubit is gyors.
- **Példányok:** friss, szűretlen példányok (magok 2000-től), méretenként 30. m = 2 mellett p = 4–12 (12–36 qubit), m = 3 mellett p = 4–9 (16–36 qubit).
- **Rámpa:** mélységenként egyszer, p = 4-en választottam, 10 külön kiválasztó példányon, és változatlanul alkalmaztam minden méretre.
- **Kód és eredmények:** `d2d_scale.py`, `results_scale/`.
- **Ellenőrzés:** 7 önteszt, köztük a v3-as szimulátorral való egyezés. Én is újraszámoltam 12 példányt független kóddal; a véletlen tipp, a lokális keresés és a QAOA (4 és 12 réteg) értékei pontosan egyeznek.

P(opt) %-ban, 30 példány átlaga:

| m | p (qubit) | QAOA r = 12 | QAOA r = 64 | 1-opt, egy újraindítás | Szimulált hűtés, egy újraindítás | Utolérési mélység r* |
|---|---|---|---|---|---|---|
| 2 | 4 (12) | 40,8 | 83,9 | 43,6 | 100 | 13,4 |
| 2 | 6 (18) | 22,4 | 71,2 | 27,8 | 100 | 15,3 |
| 2 | 9 (27) | 8,4 | 50,7 | 21,3 | 86,3 | 25,0 |
| 2 | 12 (36) | 2,0 | 24,6 | 13,0 | 66,0 | 36,5 |
| 3 | 4 (16) | 30,8 | 70,0 | 47,4 | 100 | 25,9 |
| 3 | 9 (36) | 1,1 | 16,1 | 7,0 | 46,0 | 34,0 |

Utolérési mélység (r*): a legkisebb rétegszám, amelynél a QAOA átlagos P(opt)-ja eléri az egyenletes véletlen indítású 1-opt lokális keresés egy újraindításáét.

![P(opt) a méret függvényében](results_scale/p_opt_meret.png)

**Mit mutat:**
- **Rögzített mélységnél a QAOA gyorsabban romlik a mérettel, mint a lokális keresés.** Ennyi bittel csökken a P(opt) minden újabb párral (m = 2 / m = 3):
  - QAOA r = 4: −1,04 / −1,54;
  - QAOA r = 12: −0,53 / −0,93;
  - 1-opt: −0,20 / −0,55;
  - szimulált hűtés: −0,07 / −0,26.
- **Az utolérési mélység a mérettel nő.** m = 2-nél 13,4 rétegről (12 qubit) 36,5 rétegre (36 qubit), m = 3-nál 36 qubiten 34,0 réteg. Saját méreten újraválasztott rámpával lassabban nő, de nő: m = 2-nél kb. 15 / 19 / 21 réteg p = 6 / 9 / 12-nél. A fő értékek tehát felső becslések.
- **Ez hardveren messze van.** 12 qubiten az utolérési mélység becslés szerint kb. 1800 CZ-kapu. A valódi gépen és a zajos szimulációban viszont már 3–4 rétegnél (400–550 CZ) a zaj dönt.
- **Nagyon mély ideális áramkör mintánként jobb lehet** (r = 64, 36 qubit: 24,6% vs 13,0%). Egy ilyen minta azonban több ezer kétqubites kapuba kerül. Egy lokális keresési újraindítás viszont csak 23–163 költségkiértékelés, és a szimulált hűtés egy újraindítása (3001 kiértékelés) minden méreten jobb a legmélyebb rámpa egy mintájánál.
- **A szűrés nem változtat a képen.** Az utolérési mélység legfeljebb 0,7 réteggel, a meredekség legfeljebb 0,05 bittel mozdul.
- **Elutasítás nélküli indítással a lokális keresés kicsit erősebb,** az utolérési mélység 2–6 réteggel nagyobb.

![Utolérési mélység](results_scale/r_csillag.png)

## Hardverköltség és zajos szimuláció (12 qubit, FakeKingston)

Minden változat ugyanarra a 12 fizikai qubitre kerül: egy rögzített heavy-hex gyűrűre, rögzített elrendezéssel.

**CZ-kapuk száma** (10 fordítómag mediánja; a zajos szimuláció és a valódi futás áramkörei a 10 mag közül a legjobbak, 393 / 522 / 682 CZ):

| Változat | r | CZ |
|---|---|---|
| KM, szekvenciális gyűrű | 3 | 408 |
| KM, szekvenciális gyűrű | 4 | 540 |
| Büntetőtagos | 6 | 700 |

A pontos (vonalas) keverő szabad útválasztással olcsóbb a szekvenciálisnál (r = 3: 312, illetve 342 CZ, egy példányon). A rögzített gyűrűn viszont kicsit drágább (403, illetve 393 CZ a legjobb fordítómaggal).

**Ütemezett zajos szimuláció.** FakeKingston zajmodell, a várakozó qubitek T1/T2-relaxációjával és kiolvasási hibával. 10 tesztpéldány, 4096 minta, rögzített gyűrű, rögzített rámpa, dinamikus szétcsatolással (DD).

| Változat | r | Érvényes minták | P(opt) nyers | P(opt) utószűrve |
|---|---|---|---|---|
| KM, szekvenciális gyűrű | 3 | 33,9% | 4,45% | 13,1% |
| KM, szekvenciális gyűrű | 4 | 25,5% | 3,6% | 14,2% |
| Büntetőtagos | 6 | 24,4% | 1,04% | 4,24% |
| Kontrollok (csak W, γ = 0, fordított előjel) | – | – | ≤ 1,2% | ≤ 1,8% |

„Utószűrve”: az optimális minták aránya csak az érvényes minták között.

![Zajos szimuláció](results_v3/hardver_zajos.png)

**Mit mutat:**
- **A KM mind a 10 példányon jobb a büntetőtagosnál és minden kontrollnál,** nyersen és utószűrve is. A büntetőtagos viszont csak utószűrve jobb a kontrolloknál. Nyersen nem különböztethető meg a „csak W” és a γ = 0 kontrolltól (1,04%, illetve 0,88% és 1,20%).
- **Nyersen a KM a triviális alapvonal alatt van.** A nyers 4,45% mind a 10 példányon kisebb, mint az elutasítás nélküli véletlen tipp 6,25%-a. Csak az utószűrés (13,1%) viszi fölé, ennek az ára, hogy a minták kb. kétharmada elvész.
- **Az r = 3 és r = 4 között nem lehet dönteni,** a különbség nem szignifikáns.
- **A régió megválasztása többet számít, mint az r = 3 vagy r = 4.** Ugyanaz az áramkör két másik gyűrűn nyersen 2,6%-ot és 2,2%-ot ad.
- **A DD-nek nem volt hatása.** Ez markovi zajmodellben várható, a valódi gépről semmit nem mond. A `hullam2/` új, ütemezett sűrűségmátrix-modelljében viszont mindkét DD 2,6–2,9 ponttal rontja az érvényes arányt. Ez két különböző modell (`hullam2/OSSZEFOGLALO.md` 5. szakasz). A Q1-ben hardveren is ront: −3,0 … −4,1 pont.
- **Ez a 10 példány valamivel könnyebb a teljes teszthalmaznál** (ideális r = 3: 16,2%, a teljes halmazon 14,5%).

## Az összes hardveres futás

Egy számozás: **1–19. kingstoni futás** (IBM Open Plan, ibm_kingston; a 15–19. futás egy második, új fiókon, a 12 qubites jobok mind ugyanazon a gyűrűn: 51–55, 59, 75–71, 58), mellette két IonQ-job. Idők helyiek.

| # | Időpont | Csomag mappa (`d2d_qaoa/`) | Job(ok) | Mi futott | Elszámolt |
|---|---|---|---|---|---|
| 1 | 2026-11-18 16:27 | `results_v3/hw/runs/submit_20261118_162738` | 2 (`dbus7qff…`, `dbus7qlar…`) | 5 példány × 6 változat, DD-vel / nélkül, twirlinggel | 42 s |
| 2 | 2026-11-19 00:45 | `results_v3/hw/runs/submit_20261119_004507` | 2 (`dbv3h0nf…`, `dbv3h178…`) | ugyanaz a csomag megismételve | 42 s |
| 3 | 2026-11-19 16:18 | `results_hw2/hw/runs/submit_20261119_161757` | 7 (`dbvh694i…` stb.) | mélység-sorozat, DD- és twirling-teszt, W + várakozás, 15 qubit | 131 s |
| 4 | 2026-11-19 16:30 | `results_hw3/hw/runs/submit_20261119_163012` | 2 (`dbvhc0hc…`, `dbvhc14i…`) | mélység-sorozat twirling nélkül + twirlinges referencia | 42 s |
| 5 | 2026-11-20 14:04 | `results_hw4/hw/runs/submit_20261120_140428` | 1 (`dc04amlh…`) | M3 próbája: széthúzott KM r = 3, W + várakozás, r = 6, r = 8 | 30 s |
| 6 | 2026-11-24 15:05 | `results_hw5/hw/runs/submit_20261124_150528` | 1 (`dc2pj9ts…`) | 10 új példány + 5 horgony, KM és büntetőtagos r = 3 | 23 s |
| 7 | 2026-11-25 18:07 | `results_hw6/hw/runs/submit_20261125_180758` | 1 (`dc3hbr2n…`) | 15 új példány: KM r = 3 és három erősebb büntetőtagos változat, 2 horgony | 40 s |
| 8 | 2026-11-29 17:06 | `hullam2/aer_ablacio/q1/runs/submit_20261129_170657` (letöltés: `hullam2/aer_ablacio/q1/runs/fetch_dc64r82nj2vs73dma05g`) | 1 (`dc64r82n…`) | Q1, kontrasztjóslattal: 14 kar (twirl-, várakozási, DD- és út-karok), 3 példány (1013, 1016, 1019), 175 pub, 99 328 lövés | 30 s |
| 9 | 2026-11-29 19:51 | `hullam2/aer_ablacio/q2/runs/submit_20261129_195146` | 3 (`dc678i2n…`, `dc678ieq…`, `dc678iqn…`) | Q2: twirl-szétválasztás és Runtime-twirl; A job 88 pub (twirl nélkül és kliensoldali twirl-karok), B job Runtime-twirl, C job twirl nélkül; 3 példány (1013, 1016, 1019), összesen 56 320 + 4608 + 4608 lövés | 25 s |
| 10 | 2026-11-29 20:14 | `tovabb/kodolas_8q/csomag/runs/submit_20261129_201442` | 1 (`dc67j95s…`) | 8 qubites kódolás: `c8_r3` (8 qubit, KM), `a12_r3` (12 qubit, KM) és `d8_r4` (8 qubit, domain-wall, büntetőtag), 3 példány, 11 pub, 56 320 lövés | 18 s |
| 11 | 2026-11-29 21:10 | `tovabb/kodolas_8q/csomag2/runs/submit_20261129_211018` | 1 (`dc68dbqn…`) | 8q2: c8 és a12, 86 új példány × 720 lövés, horgony 1013 | 37 s |
| 12 | 2026-11-29 22:21 | `tovabb/kodolas_8q/csomag3/runs/submit_20261129_222117` | 1 (`dc69eklh…`) | 8q3: c8_r3 vs b8_r6 (λ = γmax+1), 86 új példány × 656 lövés, horgony 1013 | 34 s |
| 13 | 2026-11-29 23:39 | `tovabb/kodolas_8q/csomag4/runs/submit_20261129_233917` | 1 (`dc6aj6mq…`) | 8q4: c8_r3 vs b8 r = 6/8/10, 43 új példány × 480 lövés, latin négyzet, horgony 1013 | 26 s |
| 14 | 2026-11-30 14:38 | `tovabb/teljes_modell/csomag_tm1/runs/submit_20261130_143837` | 1 (`dc6nopeq…`) | tm1: a cikk teljes modellje, c_r4 (KM, 840 CZ) vs d_r4 (büntetőtagos, 854 CZ), 86 új példány × 624 lövés, 175 pub, 108 864 lövés, horgony 1013 c8 | 34 s |
| 15 | 2026-12-01 01:51 | `tovabb/teljes_modell/csomag_tm2b/runs/submit_A_20261201_015128`, `…submit_B_20261201_015140` | 2 (`dc71k5an…`, `dc71k86q…`) | tm2b: T(2,3) és L(4), KM és büntetőtagos, 4 × 86 példány × 352 lövés, jobonként 175 pub; **új fiókon** | 20 + 20 s (új fiók) |
| 16 | 2026-12-01 05:13 | `tovabb/teljes_modell/csomag_tm3/runs/submit_A_20261201_051243` … `submit_D_20261201_051323` | 4 (`dc74igeq…`, `dc74ijqn…`, `dc74imuq…`, `dc74iqdh…`) | tm3: T(4,4) (c r4 vs d 0,25γmax r4, plusz sekély c r2) és L(6) (c r5 vs d 0,75γmax r6), csoportonként 136 friss példány × 480 lövés, jobonként 173 pub, 83 136 lövés, horgony 1013 c8 | 4 × 26 s (új fiók) |
| 17 | 2026-12-01 06:18 | `tovabb/teljes_modell/csomag_tm3b/runs/submit_A_20261201_061812` … `submit_C_20261201_061838` | 3 (`dc75h6ls…`, `dc75h9uq…`, `dc75hd2n…`) | tm3b: L(6), c r5 vs d 0,75γmax r8 (CZ-ben illesztve), plusz sekély c r3 (időben illesztve), 3 × 57 friss példány × 480 lövés, jobonként 174 pub, 83 616 lövés | 3 × 26 s (új fiók) |
| 18 | 2026-12-02 02:30 | `tovabb/teljes_modell/csomag_tm4/runs/submit_A_20261202_023006` … `submit_F_20261202_023129` | 6 (`dc7n99kq…`, `dc7n9dvm…`, `dc7n9idp…`, `dc7n9m9h…`, `dc7n9qfm…`, `dc7n9ucq…`) | tm4: T(2,5) (c r3 vs d 0,5γmax r3) és T(4,4) (c r4 vs d 0,25γmax r4), 6 × (56 + 30) friss példány × 576 lövés, jobonként 175 pub, 100 608 lövés, horgony 1013 c8 | 6 × 31 s (új fiók) |
| 19 | 2026-12-02 03:56 | `tovabb/teljes_modell/m3/csomag_m3/runs/submit_A_20261202_035620` … `submit_E_20261202_035714` | 5 (`dc7ohmnm…`, `dc7ohrlp…`, `dc7ohudp…`, `dc7oi15p…`, `dc7oi3ph…`) | m3: m = 3 csatorna, T(2,3), 10 qubit, c3 vs d3 (λ = 0,75γmax), r = 1, 5 × 78 friss példány × 480 lövés, jobonként 159 pub, 76 416 lövés, horgony 1013 c8 | 5 × 24 s (új fiók) |
| IonQ-1 | 2026-11-20 18:08 | `results_oq1/runs/submit_20261120_180859` | 1 (`f78d84b9…`) | KM r = 3, 1013-as példány, 300 minta | 15 kredit |
| IonQ-2 | 2026-11-20 19:12 | `results_oq1/runs/submit_20261120_191255` | 1 (`f8c0f532…`) | csak W, 1013-as példány, 200 minta | 10 kredit |

Az IBM-en, a régi fiókon (1–14. futás) összesen 554 s (42 + 42 + 131 + 42 + 30 + 23 + 40 + 30 + 25 + 18 + 37 + 34 + 26 + 34). A 6. futás forrása a `usage_query.json`, a 7. futásé a letöltési napló (`results_hw6/hw/fetch_20261125.log`), a 8. futásé a `job_meta.json` (`hullam2/aer_ablacio/q1/runs/fetch_dc64r82nj2vs73dma05g/`). A 7. futás előtt a lekérdezés 290 s-ot mutatott, utána kb. 250 s maradt, a 8. futás után 220 s maradt. A 9. futás forrása a `Q2_EREDMENY.md` (`hullam2/aer_ablacio/q2/`), a 10.-é a `HARDVER_EREDMENY.md` (`tovabb/kodolas_8q/`), a 11.-é a `HARDVER_EREDMENY_8q2.md` és a `csomag2/runs/fetch_dc68dbqnj2vs73dmemlg/job_meta.json` (`tovabb/kodolas_8q/`), a 12.-é a `HARDVER_EREDMENY_8q3.md` és a `csomag3/runs/fetch_dc69eklhdvas73bs4npg/job_meta.json` (`tovabb/kodolas_8q/`), a 13.-é a `HARDVER_EREDMENY_8q4.md` és a `csomag4/runs/fetch_dc6aj6mq4uuc73abamk0/job_meta.json` (`tovabb/kodolas_8q/`), a 14.-é a `HARDVER_EREDMENY_tm1.md` és a `csomag_tm1/runs/fetch_dc6nopeq4uuc73abt9b0/eredmeny_tm1.json` (`tovabb/teljes_modell/`); a 9. futás után 195 s, a 10. után 177 s maradt, a tizedik (8 qubites kódolás, 18 s) után 177 s, a tizenegyedik (8q2, 37 s) után 140 s, a tizenkettedik (8q3, 34 s) után 106 s, a tizenharmadik (8q4, 26 s) után 80 s, a tizennegyedik (tm1, 34 s) után 46 s. A keret 28 napos gördülő ablak, nem havi nullázás. A 3., 4. és 5. futás csomagja ugyanazt a 2026-11-19 01:06:23-as kalibrációs pillanatképet mentette. [15. futás, 2026-12-01: a 15. futás egy új fiókon ment (20 + 20 s); a régi fiókon a 46 s maradt, az újon 560 s.] [2026-12-02: az új (`uj`) fiókon a 15–19. futás összesen 528 s (40 + 104 + 78 + 186 + 120); utána 72 s maradt (a `--usage` lekérdezések szerint 378 s a tm4 előtt, 192 s az m3 előtt). A két fiókon együtt 1082 s.]

## Hardveres csomag (IBM)

A csomag: `results_v3/hw/run_ibm_v3.py`.

- **Tartalom:** 5 tesztpéldány × {KM r = 3, KM r = 4, büntetőtagos r = 6, csak W, γ = 0, fordított előjel}.
- **Két job:** DD-vel és DD nélkül, áramkörönként 2048 minta.
- **Becsült tiszta QPU-idő:** kb. 33 s a két jobra. Az elszámolt idő az első csomagnál a becslés 1,29-szerese volt (2 × 21 s = 42 s a 32,6 s-hoz), a későbbi csomagoknál 0,86–0,95-szerese. Belefér az IBM Open Plan keretébe (10 perc / 28 nap).
- **Kétszer lefutott** az ibm_kingston gépen, a saját IBM-fiókommal (Open Plan): 2026-11-18-án és 2026-11-19-én. Elszámolt gépidő futásonként 2 × 21 s, összesen 84 s. Ezután 516 s maradt; a második csomag (131 s) után 385 s, a harmadik (42 s) után 343 s, a negyedik (30 s) után 313 s, az ötödik (23 s, 2026-11-24) után 290 s maradt (forrás: `results_hw5/hw/runs/submit_20261124_150528/usage_query.json`: job 23 s, a 600 s-os keretből 310 s fogyott, 290 s maradt); a hetedik kingstoni futás (hw6, 40 s, 2026-11-25) után kb. 250 s, a nyolcadik (Q1, 30 s, 2026-11-29) után kb. 220 s, a kilencedik (Q2, 25 s) után 195 s, a tizedik (8 qubites kódolás, 18 s) után 177 s. Az eredmény a következő részben van, a második csomagé lent, külön részben.

Futtatás (bármelyik mappából):

```
C:\Users\Laszlo\kvantum-onlab\.venv\Scripts\python.exe C:\Users\Laszlo\kvantum-onlab\d2d_qaoa\results_v3\hw\run_ibm_v3.py
```

- Kapcsoló nélkül: helyi száraz futás, fiók nem kell.
- `--real-dryrun`: fordítás a valódi gépre, beküldés nélkül.
- `--submit`: beküldés, megerősítést kér.
- `--fetch JOB_DD1 JOB_DD0`: az eredmények letöltése, a nyers mintaszámok mentése.

**Ajánlott kísérlet:** 12 qubit, KM szekvenciális keverő, r = 3 (második pontnak r = 4), rögzített régió, a kontrollokkal együtt. Az utószűrt értékek mellett mindig ott vannak a nyers számok is.

**A régi `results_hw/` csomagot nem szabad beküldeni.** Az a rossz előjelű keverővel és CVaR 0,1 paraméterekkel készült. A v3 csomag váltja.

A valódi géptől nem várható jobb eredmény a szimulációnál. A futás megvalósíthatósági és zajjellemzési kísérlet, nem az előny bizonyítéka.

## Valódi gép: ibm_kingston (2026-11-18 és 2026-11-19; 1. és 2. kingstoni futás)

**A két futás:**
- **Ugyanaz a csomag kétszer.** Az 1. futás 2026-11-18-án 16:27-kor indult (kalibráció: 15:00), a 2. futás 2026-11-19-én 00:45-kor (kalibráció: 00:17). A 2. futás a csomag változatlan megismétlése kb. 8 órával később, új kalibráción. Nem azonos a később lefuttatott második csomaggal (3. kingstoni futás, lásd „Második hardveres futás”).
- **Példányok:** 5 tesztpéldány, a zajos szimuláció első öt példánya.
- **Qubitek:** a rögzített 12 qubites gyűrű. Mindkét futás kalibrációján a 17 használható gyűrűből a 2. legjobb volt; a FakeKingston-modellen 16 gyűrű volt használható.
- **Jobok:** futásonként kettő, DD-vel és DD nélkül, mindkettőben gate twirlinggel. Áramkörönként 2048 minta.
- **Gépidő:** futásonként 2 × 21 s, összesen 84 s.

Átlag az 5 példányon, %-ban. Minden cellában az első szám DD-vel, a második DD nélkül értendő. A szimulációs oszlop ugyanerre az 5 példányra és gyűrűre vonatkozik.

1. futás (2026-11-18):

| Változat | r | Érvényes | P(opt) nyers | P(opt) utószűrve | Szimuláció, utószűrve | Ideális |
|---|---|---|---|---|---|---|
| KM, szekvenciális | 3 | 23,8 / 26,4 | 2,5 / 2,9 | 10,5 / 11,1 | 12,9 / 12,5 | 16,1 |
| KM, szekvenciális | 4 | 15,9 / 19,3 | 1,7 / 2,3 | 10,9 / 11,7 | 14,1 / 15,2 | 19,5 |
| Büntetőtagos | 6 | 13,4 / 15,7 | 0,40 / 0,54 | 3,0 / 3,5 | 4,4 / 4,5 | 4,8 |
| Csak W | 0 | 70,6 / 71,8 | 0,92 / 1,00 | 1,3 / 1,4 | 1,2 / 1,3 | 1,2 |
| γ = 0 | 1 | 56,8 / 61,5 | 1,1 / 1,3 | 2,0 / 2,0 | 1,6 / 1,6 | 1,7 |
| Fordított előjel | 3 | 25,3 / 26,8 | 0,03 / 0,00 | 0,12 / 0,00 | 0,10 / 0,07 | 0,07 |

2. futás (2026-11-19):

| Változat | r | Érvényes | P(opt) nyers | P(opt) utószűrve | Szimuláció, utószűrve | Ideális |
|---|---|---|---|---|---|---|
| KM, szekvenciális | 3 | 27,2 / 31,3 | 3,2 / 4,0 | 11,8 / 12,8 | 12,9 / 12,5 | 16,1 |
| KM, szekvenciális | 4 | 19,4 / 22,4 | 2,2 / 3,4 | 11,4 / 15,2 | 14,1 / 15,2 | 19,5 |
| Büntetőtagos | 6 | 14,8 / 17,8 | 0,48 / 0,64 | 3,3 / 3,6 | 4,4 / 4,5 | 4,8 |
| Csak W | 0 | 75,1 / 76,2 | 1,07 / 0,99 | 1,4 / 1,3 | 1,2 / 1,3 | 1,2 |
| γ = 0 | 1 | 62,7 / 68,1 | 1,0 / 1,2 | 1,6 / 1,8 | 1,6 / 1,6 | 1,7 |
| Fordított előjel | 3 | 28,4 / 32,9 | 0,02 / 0,03 | 0,07 / 0,09 | 0,10 / 0,07 | 0,07 |

A büntetőtagos „Ideális” oszlopa a nyers P(opt), mert ott a minták egy része zajmentesen is érvénytelen. Egy-egy átlag mintavételi hibája kb. ±0,4 százalékpont az érvényes aránynál, ±0,2 a nyers és ±0,6–0,8 az utószűrt P(opt)-nál.

Különbségek az érvényes minták arányában, százalékpontban. Az átlag 10 páron értendő, de ez 5 példány × 2 futás, illetve 5 példány × 2 DD-beállítás, nem 10 független pár:

| Változat | r | DD-vel − DD nélkül | DD-vel kisebb | 2. futás − 1. futás | 2. futás nagyobb |
|---|---|---|---|---|---|
| KM, szekvenciális | 3 | −3,3 | 9/10 (egy azonos) | +4,1 | 10/10 |
| KM, szekvenciális | 4 | −3,2 | 10/10 | +3,3 | 10/10 |
| Büntetőtagos | 6 | −2,6 | 10/10 | +1,7 | 10/10 |

**Mit mutat:**
- **A sorrend mindkét futásban ugyanaz, mint a szimulációban.** A KM mind a 20 esetben (5 példány × 2 futás × 2 job; ugyanaz az 5 példány és gyűrű, nem 20 független eset) jobb a büntetőtagosnál, a „csak W” és a fordított előjelű kontrollnál, nyersen és utószűrve is. A γ = 0 kontrollnál utószűrve 20/20, nyersen 19/20.
- **A büntetőtagos nyersen a kontrollok alatt van.** A „csak W” és a γ = 0 kontrollt nyersen 20 esetből 1–1-ben veri meg, utószűrve 20, illetve 19 esetben.
- **A valódi gép rosszabb a szimulációnál, a 2. futás közelebb van hozzá.** KM r = 3-nál az érvényes minta 24–26% (1. futás), illetve 27–31% (2. futás) a szimulált 34–36% helyett, mind a 20 esetben kevesebb. A nyers P(opt) 2,5–2,9%, illetve 3,2–4,0% a 4,4–4,5% helyett (18/20 esetben kevesebb). Utószűrve 10,5–11,1%, illetve 11,8–12,8% a szimulált 12,5–12,9% mellett; a 2. futásban ez a különbség a mintavételi hibával összemérhető.
- **Nyersen itt is a triviális alapvonal (6,25%) alatt van a KM,** mind a 20 esetben. Utószűrve fölötte van, de messze a lokális keresés 35,8%-a alatt.
- **r = 3 vagy r = 4:** nyersen az r = 3 jobb (19/20, mert több minta érvényes), utószűrve nincs különbség (8/20). A 2. futás DD nélküli r = 4 értéke (15,2%) egyetlen job eredménye.
- **A DD mindkét futásban csökkentette az érvényes minták arányát,** mindhárom fő változatnál 2,6–3,3 százalékponttal. Az utószűrt P(opt)-ra nincs egyértelmű hatása (KM r = 3: 10 párból 5-ben kisebb, r = 4: 8-ban). A DD-s és a DD nélküli job futásonként egy-egy volt, nem váltogatva, és mindkétszer a DD-s jobot küldtem be előbb. A hatás ezért nem választható el teljesen a jobok közti drifttől.
- **A két futás közti eltérés akkora, mint a DD hatása.** A 2. futás érvényes aránya mindhárom fő változatnál minden példányon nagyobb volt, átlagosan 1,7–4,1 százalékponttal.

Nyers adatok és összevetés: `results_v3/hw/runs/submit_20261118_162738/` és `results_v3/hw/runs/submit_20261119_004507/` (mindkettőben `hw_vs_sim.txt`, a `compare_hw_sim.py` kimenete).

## Zajmodell előre rögzített jóslatokkal (2026-11-18/19)

**Mit csináltam:** az 1. futás két áramkörcsoportjára (csak W, KM r = 3) illesztettem egy egyszerű szivárgási modellt. Ebből előre leírtam a második csomag minden áramkörére, mit fog mérni a gép. A jóslatfájl 2026-11-18 18:22-kor készült, SHA-256 hash-sel, egy előre rögzített cáfolati szabállyal együtt.
- **M1, kétrátás modell:**
  - az érvényes arány A·exp(−e·N), ahol N a CZ-kapuk száma;
  - az érvényes altéren belül egyenletes szétkenés.
- **M2:**
  - a szivárgás külön rátával számol a W-előkészítés és a keverő CZ-ire, és külön a költségrétegére;
  - a belső hiba regiszterenkénti újrasorsolás.
  - Az M2-t az 1. futás adatainak ismeretében írtam fel, mert az M1 ott a γ = 0 és a fordított előjelű áramkörön már elbukott.
- **A szabály:** egy modell megbukik, ha a kihagyott (konfiguráció, mennyiség) párokból 2-nél több esik a 95%-os intervallumon kívülre. Két próba van:
  - **S (szerkezeti):** ugyanaz az illesztés a futás saját adatain;
  - **D (napok közti):** a rögzített számok közvetlenül.

**Első próba a november 19-i ismétlésen.** Ez nem a tervezett 2. futás: a hat kihagyott konfigurációból csak hármat tartalmaz (KM r = 4, fordított előjel, γ = 0). Viszont a jóslat után 6,5 órával, más kalibráción futott, és az áramkörei azonosak.

| Job | D: M1 | D: M2 | S: M1 | S: M2 |
|---|---|---|---|---|
| DD nélkül | 5/6 kint, bukik | 3/5 kint, bukik | 3/6 kint, bukik | 1/5 kint, átmegy |
| DD-vel | 3/6 kint, bukik | 2/5 kint, átmegy | 2/6 kint, átmegy | 0/5 kint, átmegy |

- **Az M2 alakja tartja magát, a paraméterei nem.** A rögzített szabály szerint ezt jelenti, ha a D-próba elbukik, de az S-próba átmegy. Az M1 ugyanazon a két kontrollon bukik el, mint az 1. futáson, tehát nála az alak a hibás.
- **A gép 19-én egészében jobb volt.** Az érvényes arány minden konfigurációnál 1,3–6,5 százalékponttal nagyobb volt, a 40 CZ-s „csak W” áramkörnél is. Az M1 kiolvasási-előkészítési szorzója 0,80-ról 0,84-re nőtt (az intervallumok nem fednek át), a CZ-nkénti szivárgás 0,283-ról 0,252%-ra csökkent. Ezt a napok közti drift okozza, és a jóslatok intervallumai nem tartalmazzák.
- **Következmény a második csomagra (3. kingstoni futás, lefutott):** a várakozás az volt, hogy a D-próba ott is valószínűleg elbukik, tehát az S-próba dönt. Az igazi próbát a mélység-sorozat adta (KM r = 1, 2, 6; 147–807 CZ), amelyet egyik illesztés sem látott. Az ítélet: mindkét modell megbukott (lásd „Második hardveres futás”, 1. pont).
- **Sértetlenség:**
  - A jóslatfájl hash-e változatlan.
  - A modellkód a jóslat után csak az Aer-futás kapcsolóival és egy prioritásjavítással bővült. A mostani kóddal újragenerálva a jóslatok bitre azonosak.
  - Harmadik félnél nincs rögzítve (a futások azóta lementek); az elsőbbséget csak a helyi hash és időbélyeg mutatja.

Fájlok:
- `results_hw2/predictions.md` (jóslatok, szabály)
- `results_hw2/proba_20261119.md` (a fenti próba részletesen)
- `results_hw2/integritas.md`
- `d2d_noise_model.py`

A második csomag: `results_hw2/hw/run_ibm_hw2.py`. 7 job, becsült elszámolt idő 138 s, legrosszabb esetben (minden job a saját időkorlátjáig fut) 418 s; önellenőrzés 10/10.

## Második hardveres futás: mélység-sorozat, DD- és twirling-teszt (2026-11-19 16:18; 3. kingstoni futás)

**A futás:**
- **Gép és régiók:** ibm_kingston, ugyanaz a rögzített 12 qubites gyűrű és 5 példány, mint eddig. Ezen a kalibráción a gyűrű a 17-ből a 2., a 15 qubites régió az 5-ből az 1. volt (az elmentett pillanatkép: 2026-11-19 01:06:23).
- **Jobok:** 7 job, 380 928 minta, összesen 131 s elszámolt gépidő (becslés: 138 s). A keretből 385 s maradt.
- **A jóslat elsőbbsége:** a beküldés előtt a jóslatfájl hash-e egyezett, és a jóslat a korábbi.
- **Futási sorrend:**
  - A DD/twirling blokk öt jobja kb. 40 s alatt futott le, ebben a sorrendben: twirling nélküli, A1, XY4, XpXm, A2.
  - Az A1 és az A2 beállítása azonos. A kettő eltérése legfeljebb 0,2 százalékpont, tehát a blokkon belül a gép nem mozdult.
- Nyers adatok: `results_hw2/hw/runs/submit_20261119_161757/`, összevetés a jóslatokkal: ugyanott `predicted_vs_measured.md`.

**1. A cáfolati szabály ítélete: mindkét modell megbukott.**

| Modell | S-próba (újraillesztve): kint / összes | D-próba (rögzített számok): kint / összes | Ítélet |
|---|---|---|---|
| M1 | 4 / 12 | 4 / 12 | megbukott |
| M2 | 3 / 11 | 2 / 11 | megbukott (az S-próbán; a D-próbán átment) |

- **Az M2 a küszöbön bukott:** az S-próbán 3/11 volt kint, a küszöb 2. A KM r = 2 pár csak 0,43 ponttal lóg ki (36,10% a [36,53; 39,49] intervallum alsó határa alatt), és az S-próba nem a rögzített kóddal futott (a `d2d_noise_model.py` megváltozott a jóslat óta).
- **Mi a hiba:** az érvényes arány nem exponenciálisan csökken a CZ-számmal.
  - Az r = 1 (147 CZ) a jósoltnál kevesebb: 48,6% az 54,0% helyett.
  - Az r = 6 (807 CZ) a jósoltnál több: 10,3% a 8,1% helyett.
  - Az r = 2 kissé kevesebb, az r = 4 eltalálva.
- **A W + várakozás áramkör ugyanerre utal.** Ha a W-állapot után csak várunk az r = 3 áramkör hosszáig (16 µs), az érvényes arány 73,7%-ról 54,0%-ra esik. A modellek erre változatlan 71,8%-ot jósoltak, a kalibráció T1-értékeiből számolt becslés 60,0%-ot.
  - Az érvényes arányt tehát a CZ-szám mellett az idő is viszi, és erősebben, mint a T1 egymagában magyarázná.
- **Az utószűrt P(opt)-ot viszont mindkét modell minden mélységen eltalálta.** Az S-próbán ez minden kihagyott konfigurációra igaz, egyetlen kivétellel: az M1 fordított előjelű jóslata.
  - A belső hiba leírása tehát működik, a kiszivárgásé nem.
- **A napok közti drift ezen a kalibráción kicsi volt.** Az M2 a 18-i számokkal (D-próba) átment, és az illesztett paraméterek közel kerültek a 18-iakhoz (M1: A 0,828, szivárgás 0,289%/CZ). A november 19-i éjszakai kalibráció volt a kilógó.
- **A szétválasztó áramkörök:**
  - A kiolvasási szorzatállapotok érvényes aránya (85,1–85,7%) az M2 jóslatával egyezik (85,2%), az M1-ével (80,4%) nem.
  - A γ = 0 érvényes arányát (65,4%) az M1 találta el, az M2 nem.

**2. A twirling sokat ront a kényszermegőrző áramkörön.**

| Áramkör | Mennyiség | Twirlinggel (A1) | Twirling nélkül | Különbség | Jobb twirling nélkül, ennyi példányon |
|---|---|---|---|---|---|
| KM r = 3 | érvényes | 26,4% | 37,6% | +11,3 pont | 5/5 |
| KM r = 3 | P(opt) nyers | 3,20% | 5,18% | +2,0 pont | 5/5 |
| KM r = 3 | P(opt) utószűrve | 12,1% | 13,8% | +1,7 pont | 3/5 |
| γ = 0 r = 1 | érvényes | 65,1% | 72,3% | +7,2 pont | 5/5 |
| csak W (40 CZ) | érvényes | 74,5% | 77,2% | +2,7 pont | 5/5 |

- **Mekkora:** a különbség a binomiális hiba 17-szerese, és a CZ-számmal nő. Twirling nélkül a valódi gép a KM r = 3-on jobb volt a zajos szimulációnál: érvényes 37,6% a szimulált 34–36% helyett, nyersen 5,18% a 4,4–4,5% helyett, utószűrve 13,8% a 12,5–12,9% helyett.
- **A korábbi hardveres számok ezért alábecslések.** Mindhárom eddigi futás (2026-11-18, a 19-i ismétlés és ennek a futásnak a többi jobja) twirlinggel ment.
- **A nyers P(opt) twirling nélkül is a triviális alapvonal (6,25%) alatt van,** mind az 5 példányon (4,3–6,1%).
- **Lehetséges ok (hipotézis, nem mért):** a twirling a koherens hibákat Pauli-hibákká alakítja. A gerjesztésszámot megőrző koherens hibák az egy-forró altérben maradnak; a belőlük lett X/Y-típusú Pauli-hibák viszont bitet fordítanak, és kivisznek belőle. A másik lehetőség a twirling miatti többlet egyqubites kapu és idő. Egyetlen jobból a kettő nem választható szét. **Az 1–2. hullám eredménye:** a koherens, számmegőrző XY-hiba nem fő ok (`hullam1/OSSZEFOGLALO.md` 1. szakasz); a modellben az összevont twirl csak a T1-szimmetrizálást adja, a maradék ΔP2 az explicit, külön fizikai impulzusokból jön, a CZ-hibás hipotézis pedig nem működik (`hullam2/OSSZEFOGLALO.md` 5. szakasz). A Q1-ben (8. futás) jobon belül −2,9 (összevont) vs −10,1 pont (explicit); az ok nem dőlt el.

**3. A DD-teszt: az XpXm ront, az XY4 semleges.** A twirlinges, DD nélküli A1-hez képest KM r = 3-on:
- **XpXm:** az érvényes arány 3,3 ponttal kisebb, 5/5 példányon kisebb; a γ = 0-n 6,6 ponttal kisebb.
- **XY4:** +0,8 pont, a hibán belül.
- **Az A/A különbség +0,2 pont.** Az első két futás DD-hatása tehát valós volt, nem drift: az ott használt XpXm sorozat rontott.

**4. Mélység-sorozat (12 qubit, twirlinggel, DD nélkül, 5 példány átlaga):**

| r | CZ | Érvényes | P(opt) nyers | P(opt) utószűrve | Ideális P(opt) | Utószűrt / ideális |
|---|---|---|---|---|---|---|
| 1 | 147 | 48,6% | 3,68% | 7,6% | 8,5% | 0,89 |
| 2 | 269 | 36,1% | 3,42% | 9,5% | 11,6% | 0,82 |
| 3 | 393 | 26,6% | 3,07% | 11,5% | 16,1% | 0,72 |
| 4 | 522 | 17,7% | 2,08% | 11,8% | 19,5% | 0,61 |
| 6 | 807 | 10,3% | 1,30% | 12,8% | 24,8% | 0,51 |

- **A nyers P(opt) r = 1-nél a legnagyobb,** és a mélységgel csökken. Utószűrve r = 6-ig lassan nő, de egyre távolabb kerül az ideálistól.
- **Büntetőtagos r = 3 és r = 6:** utószűrve 1,7%, illetve 3,3%, nyersen 0,33%, illetve 0,51%. A KM minden mélységen jobb nála.

**5. 15 qubit (5 példány, 4096 minta, másik régió):**
- **A mért érték:** KM r = 2 érvényes 14,0%, nyersen 0,76%, utószűrve 5,4%; r = 3 érvényes 6,5%, utószűrve 5,1%.
- **Az összevetés:** a 12 qubitről átvitt négy jóslat (M1 és M2, kalibrációval és anélkül) sávja 25,7–35,8% (r = 2), illetve 14,6–23,6% (r = 3) volt. A mért érvényes arány (14,0%, illetve 6,5%) a legalacsonyabb jóslatnak is csak kb. 0,55-, illetve 0,44-szerese. A hatékony szivárgás ezen a régión kb. kétszeres.
- **Kontrollok:** a csak W érvényes aránya (69,5%) egyezik a jóslattal; utószűrve a KM így is messze a fordított előjel (0,3%) és a csak W (0,75%) fölött van.

## Harmadik hardveres futás: a mélység-sorozat twirling nélkül (2026-11-19 16:30; 4. kingstoni futás)

**A futás:**
- **Mi futott:** a második futás 12 qubites fő jobja (57 áramkör) változatlanul, de twirling nélkül, és mellette egy kis twirlinges referencia (KM r = 3 és csak W) a drift mérésére.
- **Gépidő:** két job, 42 s elszámolt idő (becslés: 49 s); a keretből 343 s maradt.
- **A jóslat elsőbbsége:** a jóslat a futás előtt, 16:29-kor rögzült (`results_hw3/predictions_hw3.md`, SHA-256 `983941e4…`). A kiértékeléskor a hash és a szkript is változatlan volt.
- **Drift:** a twirlinges referencia a 16:18-as értékek 2–3%-án belül maradt (KM r = 3: ×1,021, csak W: ×1,030).

**A jóslat és az ítélet:**
- **P1:** a twirling elhagyása CZ-nként állandó szorzóval javítja az érvényes arányt (0,090%/CZ, a 16:18-as KM r = 3 párból).
- **P2:** az utószűrt P(opt) nem változik.
- **Szabály:** egy jóslat megbukik, ha az öt KM-mélységből legalább kettő a 95%-os intervallumon kívül esik.
- **Ítélet:** mindkettő megbukott, P1 az r = 1-en és r = 6-on, P2 az r = 4-en és r = 6-on.

| r | CZ | Érvényes: twirlinggel / nélküle / P1 jóslat (drift-korrigált*) | P(opt) nyers: twirlinggel / nélküle | P(opt) utószűrve: twirlinggel / nélküle | Ideális | Utószűrt / ideális, nélküle |
|---|---|---|---|---|---|---|
| 1 | 147 | 48,6 / 59,2 / 57,0% (kint) | 3,68 / 4,35% | 7,6 / 7,4% | 8,5% | 0,86 |
| 2 | 269 | 36,1 / 45,5 / 47,1% | 3,42 / 4,61% | 9,5 / 10,1% | 11,6% | 0,87 |
| 3 | 393 | 26,6 / 37,9 / 38,7% | 3,07 / 4,83% | 11,5 / 12,7% | 16,1% | 0,79 |
| 4 | 522 | 17,7 / 27,3 / 28,8% | 2,08 / 4,17% | 11,8 / 15,3% (kint) | 19,5% | 0,79 |
| 6 | 807 | 10,3 / 18,3 / 21,5% (kint) | 1,30 / 2,97% | 12,8 / 16,2% (kint) | 24,8% | 0,65 |

A „twirlinggel” oszlopok a második futás 16:18-as J1 jobjából vannak. 5 példány átlaga, áramkörönként 2048 minta. *A P1 oszlop a futás utáni drift-korrekciót tartalmazza; a futás előtt leírt, drift nélküli értékek: 55,5 / 46,0 / 38,0 / 28,4 / 21,3%.

**Mit mutat:**
- **A twirling elhagyása minden mélységen javít,** az érvényes arányban 8–11 százalékponttal (r = 6-on 8,1). A javulás arányosan nő a mélységgel (×1,22 r = 1-en, ×1,79 r = 6-on), de lassabban, mint a CZ-nként állandó szorzó jósolta.
  - A KM r = 3 érvényes aránya (37,9%) megegyezik a 16:18-as twirling nélküli DD-teszt jobbal (37,6%), tehát a hatás egy órán belül megismétlődött.
- **A twirling az érvényes mintákon belül is ront** a mélyebb áramköröknél: r = 4-en és r = 6-on twirling nélkül az utószűrt P(opt) 3,5 ponttal nagyobb. Ez azt sugallja, hogy nem csak kiszivárgásról van szó, de ez hipotézis: példányonként r = 6-on a különbség [−1,5; +8,5] pont. Valószínűleg a többlet egyqubites kapuk és az idő is szerepet játszik, de ezt nem mértem külön.
- **A nyers P(opt) twirling nélkül r = 3-nál a legnagyobb (4,83%),** és minden mélységen a triviális alapvonal (6,25%) alatt marad.
- **Utószűrve r = 6-ig nő (16,2%-ig),** de az ideálistól egyre jobban lemarad. A lokális keresés egy újraindításának 35,8%-ától messze van.
- **A büntetőtagos változat is javul** (r = 6 nyersen 0,51-ről 1,09%-ra), de a KM-től messze elmarad.
- **Az idő továbbra is visz:** ha a W-állapot után az r = 3 áramkör teljes hosszáig (kb. 16 µs, ebből kb. 12,4 µs tiszta várakozás) várunk, az érvényes arány twirling nélkül is 77,9%-ról 56,9%-ra esik. (Ez más mennyiség, mint a 4. futás „W + 16 µs” pontja: ott 16 µs tiszta várakozás után 46,4% az érvényes arány.)
- **A futtatási tanulság:** ezen a gépen és erre az áramkörre a twirling nélküli, DD nélküli (vagy XY4-es) beállítás a jó. Ezt az első futás előtt nem tudtam, mert a zajos szimuláció twirlinget nem modellez.

Fájlok:
- `results_hw3/predictions_hw3.md` (a jóslat)
- `results_hw3/hw/runs/submit_20261119_163012/eval_hw3.md` (a kiértékelés)
- `results_hw3/predict_hw3.py`, `results_hw3/build_hw3_package.py`

## Javított zajmodell: M3 (2026-11-20)

**Mit csinál:** regiszterenként a mért 1-esek számát (súly: 0–3) modellezi, nem csak az érvényes arányt. Ez minden áramkörre mérve van. Az ideális áramkör minden regiszter súlyát megőrzi, a hibák változtatják:
- **Bitfordítás CZ-kapunként:** az 1-es súlyt 1/3 eséllyel 0-ba, 2/3 eséllyel 2-be viszi. Egy következő hiba vissza is hozhatja az érvényes altérbe.
- **T1-lecsengés az áramkör hosszával arányosan:** a súlyt mindig lefelé viszi.
- **Kiolvasási hiba:** ugyanannak a jobnak a kalibráló áramköreiből mérve, nem illesztve. Szabad A-szorzó nincs, a W-előkészítés is az áramkör része.

**Illesztés:**
- A 2. és a 3. futás 155 áramkörén, 317 440 mintán.
- Kód: `d2d_noise_m3.py`, `d2d_noise_m3_fit.py`; jelentés: `results_m3/fit_m3.md`.
- Az illesztést és a 4. futás csomagját Fable-agent készítette, az önellenőrzést és a hash-eket én ellenőriztem.

**Az eredmény őszintén:**
- **A tervezett, 5 paraméteres M3 rosszabb volt az M1/M2-nél** (AIC 397 508, az M1-é 393 009). Három utólagos bővítés kellett hozzá:
  1. külön lecsengési ráta a várakozásra és a kapuk közti időre;
  2. a regiszterek közti korreláció (a minták egy részére jut a kapuhibák nagy része);
  3. a költségréteg CZ-inek nagyobb hibasúlya.
- **A végső, 10 paraméteres M3 a legjobb összesítve** (AIC 391 297), de a nyereség főleg a W + várakozás áramkörökből jön. Csak a KM-áramkörökön kicsit rosszabb az M1/M2-nél.
- **Az illesztett adaton sem pontos:** 101 (csoport, mennyiség) párból 41 van a 95%-os intervallumon kívül.
- **Mintán kívül, rögzített paraméterekkel mindenhol elbukik:**
  - 1. futás: 6/15 pár kint;
  - a november 19-i ismétlés: 10/15;
  - 15 qubit: 9/12.
  - A 15 qubites régió a kalibráció szerint jobb CZ-hibájú, mégis kb. kétszer annyi szivárgást mértünk rajta. A kalibrációs adatok ezt a régiót nem jósolják meg.

**Ami ennek ellenére szilárdnak látszik:**
- **A várakozás sokba kerül:** az M3 illesztett lecsengési rátája várakozás közben kb. 1/140 µs, twirlinggel és nélküle ugyanannyi, és (twirling nélkül) kb. kétszer gyorsabb, mint a kapuk közti időben. Mintán kívül ez nem tartott: az 5. kingstoni futás W + 8 / 32 / 48 µs csoportjának érvényes aránya és 0-s súlya kint van, és a nyers adatból visszaszámolt ráta a várakozás hosszától függ (kb. 1/98 µs 8 µs-nál, 1/169 µs 48 µs-nál).
- **Twirlinggel a súlyeloszlás a szimmetrikus bitfordítás felé tolódik** (az ok értelmezés).
  - r = 6-on twirlinggel kevesebb a 0-s súly (12,9% a 15,4% helyett), és sokkal több a 2-es (27,7% a 19,8% helyett).
  - A bitfordítási ráta twirlinggel kb. kétszeres (0,37 a 0,19 %/CZ·qubit helyett).
  - Ez összhangban van azzal az ismert ténnyel, hogy a Pauli-twirling az amplitúdócsillapítást szimmetrikus Pauli-hibává alakítja, amely a regiszter minden qubitjét érinti, nem csak a gerjesztettet. Hogy itt valóban ez történik, az értelmezés, nem mérés. A hullam1/2 szerint ez csak részben áll: az összevont twirl a T1-szimmetrizálást adja, a maradék többlet az explicit impulzusokból jön (`hullam1/OSSZEFOGLALO.md` 1. szakasz, `hullam2/OSSZEFOGLALO.md` 5. szakasz). A Q1-ben (8. futás) jobon belül −2,9 (összevont) vs −10,1 pont (explicit); az ok nem dőlt el.
- **A regiszterek hibái nem függetlenek:** az érvényes arány r = 6-on 1,3-szorosa a regiszterenkénti arányok szorzatának. A hibák egyes mintákban halmozódnak.

**A 4. futás csomagja:**
- **A job:** egy job (`results_hw4/`), twirling és DD nélkül, a rögzített gyűrűn, 47 áramkörrel; becsült gépidő 34 s.
- **A jóslat:** 2026-11-20 13:48-kor rögzült, a `predictions_hw4.json` SHA-256-ja `244efb90…`.
- **A fő kérdés:** számít-e az áramkör közepére tett várakozás. A KM r = 3 ugyanazokkal a CZ-kapukkal fut, de kb. kétszer olyan hosszan (30 µs; a háromszoros változat 43 µs). Az érvényes arányra három jóslat van:

| Feltevés | Jósolt érvényes arány |
|---|---|
| M3 (a középső várakozás úgy cseng le, mint a végső) | 25,6% [24,8; 26,7] |
| A középső várakozás a kapuk közti rátával cseng le | 29,7% |
| A várakozás nem kerül semmibe (M1/M2) | 34,5% |

- **További áramkörök:** W + 8/32/48 µs várakozás, KM r = 6, és egy új mélység, r = 8 (1089 CZ).
- **A szabály:** az S-próba 18 kihagyott párból legfeljebb 3-at enged kívül; téves riasztási arány 6% (100 szimulációból, ±2,4 pont).
- **Várható kimenet:** az S-próba bukása valószínű, mert ugyanez az eljárás a 3. futáson 14-ből 6 párat hagyott kint. A bukás helye mondja meg, melyik összetevő hibás. A fő kérdést a fenti háromféle jóslat a modell ítéletétől függetlenül eldönti.

## Negyedik hardveres futás: az M3 próbája (2026-11-20 14:04; 5. kingstoni futás)

**A futás:**
- **Mi futott:** 1 job, 47 áramkör, twirling és DD nélkül, a rögzített gyűrűn (a mentett kalibráció az előző napi, 2026-11-19 01:06:23-as; azon a 17-ből a 2.).
- **Gépidő:** 30 s elszámolt idő (becslés: 34 s); a keretből 313 s maradt.
- **Sértetlenség:** beküldés előtt és a kiértékeléskor is mind a 6 rögzített hash egyezett.
- Adatok: `results_hw4/hw/runs/submit_20261120_140428/`, kiértékelés: ugyanott `eval_hw4.md`.

**Az ítélet: az M3 megbukott.** Az S-próbán 18 kihagyott párból 15, a D-próbán 14 volt kívül; a küszöb 3 volt.

**A fő kérdés: mennyibe kerül az áramkör közepére tett várakozás?** Sokkal többe, mint bármelyik előre leírt feltevés mondta.

| Áramkör | CZ | Hossz | Érvényes | 0-s súly | 2-es súly | P(opt) nyers | P(opt) utószűrve |
|---|---|---|---|---|---|---|---|
| KM r = 3 | 393 | 16 µs | 38,6% | 11,4% | 11,6% | 5,21% | 13,5% |
| ugyanez, kb. 2× hosszan | 393 | 30 µs | **17,4%** | 15,4% | 19,6% | 1,49% | 8,8% |
| ugyanez, kb. 3× hosszan | 393 | 43 µs | **7,7%** | 17,4% | 26,0% | 0,23% | 3,4% |
| KM r = 6 (azonos hossz, kétszer annyi CZ) | 807 | 29 µs | 19,5% | 15,6% | 19,0% | 3,66% | 18,8% |

- **Mit jósoltunk:** a kétszeres hosszra 25,6% (M3), 29,7% (kapuközi ráta) és 34,5% (a várakozás nem számít) volt az előre leírt érték. A mért 17,4% mindháromnál jóval kevesebb.
- **Mit árul el a súlyeloszlás:**
  - A végére tett várakozás (W + 8–48 µs) szinte csak a 0-s súlyt növeli (T1-lecsengés), a 2-es súly végig 2–3%.
  - Az áramkör közepén a várakozás a 2-es súlyt növeli jobban, vagyis szimmetrikus bitfordítást okoz.
  - Az utószűrt P(opt) is összeomlik (3×-os hossznál 3,4%, az egyenletes tipp 1,2%). A várakozás tehát az érvényes mintákon belül is rombol.
- **A kapukért a hossz arányában kevesebbet fizetünk, mint a várakozásért.** Az r = 6 kb. ugyanolyan hosszú, mint a kétszeresre széthúzott r = 3, kétszer annyi CZ-vel. Az érvényes aránya mégsem kisebb, sőt nagyobb (19,5% a 17,4% mellett, a különbség 2,1 pont, kb. 3,9 SD), és az utószűrt P(opt)-ja sokkal jobb (18,8% a 8,8% helyett).
- **Lehetséges ok (hipotézis, nem mért):** az áramkör belsejében a qubitek gyakran nem a számítási bázisban vannak, például egy szétbontott kapu közepén. Ott a fázishiba (T2) és a szomszédok közti állandó ZZ-áthallás bitfordításként hat, és kiviszi az állapotot az egy-forró altérből. A várakozások a lefordított áramkör rétegei közé kerültek, így könnyen ilyen helyre eshettek. Ezért ez a próba a „középső várakozást” és a „kapun belüli várakozást” nem választja szét.
- **A végére tett várakozás sem tisztán exponenciális.** Az érvényes arány 0, 8, 16, 32 és 48 µs tiszta várakozás (a W-előkészítésen felül) után 77,4, 55,9, 46,4, 33,6 és 24,9%. A rövid várakozásnál gyorsabb a romlás, a hosszúnál lassabb. Ez összhangban van azzal, hogy a qubitek T1-értékei eltérnek, és a regiszter lecsengése több exponenciális keveréke.

**Mélység:**
- **r = 8 (új mélység, 1089 CZ):** érvényes 12,0% (a D-próba 12,3%-ot jósolt, ez rendben), utószűrt P(opt) 12,2% az ideális 29,3% mellett.
- **r = 6:** utószűrve 18,8%, ez az eddigi legjobb hardveres érték; az ideális 24,8%, példányonként 11,8–28,5%. Ugyanennek az áramkörnek a 4. futásbeli mérése 16,2% volt, az r6 − r3 különbség +5,3 [−1,6; +12,2]; a hardveren az utószűrt P(opt) tehát r = 6 körül lehet a legnagyobb, de ez nem biztos.
- **r = 3, nyersen:** 5,21% (példányonként 4,9–6,0%), ez az eddigi legjobb nyers érték, de mind az 5 példányon a 6,25%-os alapvonal alatt van.

**Mit jelent a modellezésre:** az egyszerű, darabszám-alapú hibamodellek ennél az áramkörnél nem elegendők. Hogy a hiba hol és milyen bázisban éri a qubitet, legalább annyit számít, mint hogy hány kapu van. Kapuszintű zajszimuláció már van a projektben: a `d2d_noise_model.py --aer` 12 qubiten, sűrűségmátrixszal szimulál, a kalibrációból (T1, T2, kapuhibák, kiolvasás), ütemezett várakozással.
- **Első lépés (becslés: fél nap, gépidő nélkül):** ezt a szimulációt lefuttatni a 4. futás ténylegesen végrehajtott áramkörein, a 4. futás saját kalibrációjával. Ez diagnosztika:
  - ha visszaadja a széthúzott áramkör összeomlását és a 2-es súly növekedését, a forgatott bázisbeli fázisvesztés elég magyarázat;
  - ha nem, koherens hiba vagy áthallás a fő ok.
- **Ami ebből jön, az utólagos magyarázat, nem jóslat.**
- **A hiányzó fizika hozzáadása (becslés: néhány nap):** a ZZ-áthallás, a mért várakozási lecsengés és a twirling. **Elkészült** a `hullam2/aer_ablacio/` modelljében: a működő áramkörben a várakozás azért drágább, mert a koherens ZZ (kb. 9 kHz) forgatott bázisban populációhibát okoz. Ez illesztett magyarázat, nem jóslat (`hullam2/OSSZEFOGLALO.md` 5. szakasz).
- **Nem fér bele a félévbe** egy olyan modell, amely a mintavételi zajon belül jósol.

## Ötödik hardveres futás: új példányok (2026-11-24 15:05; 6. kingstoni futás)

**A futás:**
- **Mi futott:** 1 job, 37 áramkör × 2048 minta, twirling és DD nélkül, a rögzített gyűrűn (ezen a kalibráción a 17-ből a 3.).
  - Új példányok: a tesztpéldányok rögzített fájlsorrendjében a következő 10 (1022, 1026, 1029, 1031, 1032, 1033, 1035, 1036, 1037, 1038), mindegyiken KM r = 3 és büntetőtagos r = 3.
  - Horgonyok: a régi 5 példány ugyanezen két áramköre.
  - Kiegészítők: 2 csak W (csak a 1013-as és 1016-os horgonyon) és 5 kiolvasás-kalibráló áramkör.
  - **Kontroll nem futott:** γ = 0 és fordított előjelű áramkör, valamint büntetőtagos r = 6 nincs a csomagban. A kontrolloknál és a büntetőtagos r = 6-nál a fölény továbbra is csak a régi 5 példányon mért.
- **Gépidő:** 23 s elszámolt idő (becslés: 25,7 s). A 600 s-os keretből 310 s fogyott el, 290 s maradt (forrás: `usage_query.json`, a job `qpu_charge_time_seconds` = 23, a keret `usage_consumed_seconds` = 310, `usage_remaining_seconds` = 290).
- **Jóslat:** a futás előtt rögzítve (`results_hw5/predictions_hw5.json`, SHA-256 `ced83dae…`); a kiértékeléskor a hash, a jóslatszkript és a csomag is változatlan volt.
- Adatok: `results_hw5/hw/runs/submit_20261124_150528/` (job `dc2pj9ts2omc738cdalg`), kiértékelés: ugyanott `eval_hw5.md`.

**Az előre rögzített szabályok** (a szimuláció és a jóslatfájl alapján mind gyakorlatilag biztosan teljesültek, ezért megerősítő ismétlésről van szó; az `eval_hw5.py` nincs a rögzített hash-ek között, de a szabály paraméterei a hash-elt JSON-ban vannak):

| Szabály | Eredmény |
|---|---|
| H1: KM > büntetőtagos utószűrt P(opt)-ban legalább 8/10 új példányon, és a párosított különbség 95%-os bootstrap-intervalluma 0 fölött | **10/10**, +11,53 pont, [10,71; 12,38] (csak mintavételi zaj, rögzített példányok) → teljesült. Példány + shot bootstrap: [9,41; 13,66], párosított t: [9,35; 13,71], kétoldali előjelpróba p = 0,002 (`utolagos_hw5.md`, nem előre rögzített) |
| H2: ugyanez nyers P(opt)-ban, legalább 8/10 | **10/10** → teljesült |
| H3 (driftellenőrzés): KM-érvényes arány 37,9% ± 5 pont az új példányokon és a horgonyokon | 37,4% és 38,6% → teljesült |

**Átlag a 15 példányon:**

| | érvényes | nyers P(opt) | utószűrt P(opt) | ideális P(opt) |
|---|---|---|---|---|
| KM r = 3 | 37,8% | 5,20% | 13,7% | 15,7% |
| büntetőtagos r = 3 | 32,8% | 0,66% | 2,04% | 1,17% |

A büntetőtagos „ideális” 1,17% nyers érték; az ideális utószűrt érték 2,16% (az új 10 példányon 2,12%, nyersen 1,19%). A KM utószűrt értékének példányok közti szórása a 15 példányon 2,9 pont (SE 0,75), a büntetőtagosé 0,7 pont.

- **Az új példányokon a KM utószűrt P(opt)-ja 7,8% és 18,9% között van** (ideálisan 10,5–20,3%). Az utószűrt/ideális arány 0,73–1,03, átlagosan 0,87. Az előre rögzített skálázás 0,79-et feltételezett, a gép ezen a napon kicsit jobb volt.
- **A legkisebb KM-előny is 6 pont** (1036: 7,8% vs 1,8%).
- **A számszerű jóslatok:** a 30 utószűrt jóslatból 5 (a jósolt SE-vel 8) esett a ±1,96 SE-n kívül, mind pozitív irányban (`utolagos_hw5.md`); a rögzített döntés nem függött ezektől.
- **A horgonyok a 3. futás értékei közelében vannak.** Az érvényes arány 2–3 ponton belül, az utószűrt P(opt) egyes példányokon néhány ponttal jobb.
- **Nyers P(opt) a 6,25%-os alapvonalhoz képest:** számszerűen az 1031 (7,57%) és az 1013 (6,30%) van fölötte, az 1020 pontosan rajta (6,25%), a többi alatta. Szignifikáns csak az 1031 (z = +2,3); 15 próbára korrigálva (Bonferroni) ez is p ≈ 0,1 (pontos binomiális egyoldali p = 0,009, ×15 ≈ 0,14).

## Hetedik kingstoni futás: erősebb büntetőtagos ellen (2026-11-25 18:07; csomag hw6)

**Kérdés:** megmarad-e a gépen a KM r = 3 utószűrt előnye egy tisztességesebben hangolt büntetőtagos ellen? A 6. futás ellenfele (λ = 2γmax) ideálisan is csak kb. 2,1%-ot adott utószűrve.

**A futás:**
- **Mi futott:** 1 job (`dc3hbr2nj2vs73dibgh0`), 67 áramkör × 2048 minta, twirling és DD nélkül, a rögzített gyűrűn (ezen a kalibráción a 17-ből a 3.).
- **Példányok:** a 15, eddig fel nem használt 12 qubites tesztpéldány, a fájlsorrendben a maradék: 1039–1064.
- **Karok:**
  - **A:** KM r = 3, a projekt rámpájával;
  - **B:** büntetőtagos r = 3, λ = 0,5γmax, utószűrt mérőszámra választott rámpával;
  - **C:** ugyanez r = 6-on (682 CZ);
  - **D:** büntetőtagos r = 3, λ = γmax+1.
- **Kiegészítők:** 2 horgony (1013, KM r = 3 és pen r = 3 2γmax) és 5 SPAM.
- **Gépidő:** 40 s elszámolt (becslés: 47 s).
- **Fájlok:** `results_hw6/` (terv, jóslat, csomag, kiértékelés: `hw/runs/submit_20261125_180758/eval_hw6.md`).

**Előre rögzítés:**
- **A terv** (`terv_hw6.md`, SHA-256 `7b1e66d8…`) a zajos szimuláció összesítése előtt készült. Akkor a szimuláció csak két példánynál tartott.
- **A számszerű jóslat** (`predictions_hw6.json`, SHA-256 `2a2825c7…`, 17:17) a FakeKingston zajos szimulációból (`results_lambda/lambda_noisy.md`) és egy, a 6. futás adataiból vett korrekciós szorzóból (`calib_hw5_noisy.md`) jön. A jóslatfájl a kiértékelő, a futtató és a csomag hash-ét is rögzíti.
- **A beküldés:** a futtató a beküldés előtt ellenőrizte a hash-eket. A jóslat hash-e a job tagjeiben is szerepel (`psha_a_…`, `psha_b_…`); a job 18:07:56-kor jött létre, a tagek a szerveren egyeznek. A tageket azonban a tulajdonos utólag módosíthatja (`update_tags`), így ez nem szigorú harmadik feles bizonyíték. A terv szövege ebben túl erős.
- **A kockázat a beküldés előtt** (`kockazat_hw6.md`): a saját jóslat szerint az R1 szinte biztosan teljesül, ez tehát megerősítő szabály. Az R2 a modellhibától függően 30–100% eséllyel teljesül, ez a kockázatos szabály.

**Az ítélet:**

| Szabály | Eredmény | Ítélet |
|---|---|---|
| R1 (elsődleges): A − B utószűrt, páros t 95% CI | +3,01 pont [0,77; 5,24], 12/15 (jóslat: +5,7 [4,4; 7,0]) | teljesült (KM jobb) |
| R2: A − C utószűrt | +1,12 pont [−1,08; 3,32], 10/15 (jóslat: +3,6 [2,8; 4,4]) | döntetlen |
| R3: nyers P(opt), A > B, C, D, mindegyik ≥ 12/15 | 15/15, 15/15, 15/15 | teljesült |
| R4: 8 (kar, mennyiség) pár a jósolt sávban, legfeljebb 2 kívül | 1 kívül (B utószűrt: 7,89% a [5,18; 7,77] helyett) | teljesült |
| R5: KM-horgony érvényes aránya 39,7% ± 5 | 37,89% | teljesült |

**Átlag a 15 példányon** (százalék; ± a példányok közti SE):

| Kar | CZ | érvényes | nyers P(opt) | utószűrt P(opt) | ideális utószűrt |
|---|---|---|---|---|---|
| A: KM r = 3 | 393 | 36,4 ± 0,4 | 3,98 ± 0,27 | 10,9 ± 0,7 | 13,4 |
| B: pen r = 3, 0,5γmax | 338 | 9,8 ± 0,6 | 0,81 ± 0,12 | 7,9 ± 1,0 | 10,4 |
| C: pen r = 6, 0,5γmax | 682 | 12,8 ± 0,6 | 1,26 ± 0,13 | 9,8 ± 0,9 | 23,7 |
| D: pen r = 3, γmax+1 | 338 | 21,4 ± 0,5 | 0,68 ± 0,07 | 3,2 ± 0,3 | 3,9 |

**Mit mutat:**
- **Erősebb büntetőtagos ellen az utószűrt KM-előny a gépen kicsi.** Azonos mélységnél +3,0 pont, a 6. futás +11,5 pontja helyett. A kétszer annyi CZ-vel futó r = 6-os büntetőtagos ellen nem kimutatható. Az utószűrt mérőszámon a 6. futás eredménye tehát nagyrészt a gyenge ellenfélből jött.
- **A büntetőtagos „erőssége” itt az alacsony érvényes arányból jön.** A B és a C a minták 90%-át eldobja (érvényes 9,8%, illetve 12,8%), a KM a 64%-át. Lövésenként a KM optimum-hozama 3–6-szoros: 3,98% a 0,68–1,26% mellett.
- **A zaj a büntetőtagost jobban sújtja, de nem annyira, amennyire a jóslat várta.** A pen r = 6 (0,5γmax) ideálisan 23,7%-ot ad utószűrve a KM 13,4%-a mellett, a gépen 9,8%-ot a KM 10,9%-a mellett. A pen r = 3 (0,5γmax) utószűrt értéke a gépen a jósolt sáv fölött volt (7,9% vs 6,5%).
- **Egy példányon (1041) a 0,5γmax-os büntetett QUBO minimuma nem az igazi optimum.** A P(opt) itt is az igazi optimumot méri, ezért a mérőszám ott is helyes. Ezt a példánylistát a λ-érvényességi ellenőrzés jelzi (`results_lambda/lambda_sens.md`).
- **Az R4 sávja a KM érvényes arányánál laza** (±7 pont). Az R4 teljesülése ezért főleg az utószűrt sorokra mond valamit.
- **A nyers KM 3,98% a 6,25%-os alapvonal alatt van.** Ezek a példányok ideálisan is nehezebbek (KM ideális 13,4% a 6. futás 15,7%-a helyett).

## Első és második kutatási hullám (2026-11-26–29)

Gépidő nélküli elemzések, hardverre semmi nem ment. Az 1. hullám a meglévő hardveres countsokat és ideális szimulációt használ, a 2. ideális vagy zajos szimulációt. Összefoglalók: `hullam1/OSSZEFOGLALO.md`, `hullam2/OSSZEFOGLALO.md`.

**1. hullám** (`hullam1/`):
- **Twirl és Streif-illesztés** (`twirl_streif/`): a koherens, számmegőrző XY-hiba nem fő ok; a T1-szimmetrizálás a ΔP2-t 3–7-szer alábecsüli. Maradék: kb. 1,3·10⁻³ 0 → 1 többlet qubit-CZ-nként. A twirling a CZ-nkénti rátát kb. 1,65-szörösére emeli (utólagos illesztés).
- **CZ- és időköltségvetés** (`cz_ido/`): a 393 CZ-ből 233 útválasztás, az elrendezés gyakorlatilag optimális. Az út-keverő 349 CZ-vel fut, de ideálisan gyengébb. A nyers P(opt) egyik változattal sem megy 6,25% fölé.
- **Regiszterszintű javítás** (`javitas/`): R2 5,2 → 10,1% (6. futás, újraszámolva). Egy triviális klasszikus társ 12,5%, 1-opt folytatással a QAOA-többlet ≈ 0. KM − büntetőtagos, mindkettő R2-vel javítva: +3,9 [3,1; 4,7], 15/15 (7. futás).
- **Pszeudo-Boltzmann** (`termikus/`): a méretromlás nagyrészt entrópikus, de a T_eff nem állandó (r ≥ 4-nél a mérettel hűl). A fix-T_eff jóslat megbukott: r ≥ 6-on 2,4–3,1-szer alábecsül.
- **Közös mérőszámkeret** (`merokeret/`): TTS₉₉ 99 lövés [91; 109] (KM r = 3, hardver, ≈30 ms QPU), a leszámolás 81, az elutasítás nélküli tipp 71, a tabu 84, az 1-opt 134 / 245, az SA 250. Lövésenként a KM 3,7-szer annyi optimumot ad, mint az egyenletes érvényes tipp. Időben a klasszikus nyer, klasszikus előny nem állítható.

**2. hullám** (`hullam2/`):
- **Nehézség** (`nehezseg/`): nincs fázisátmenet-szerű csúcs p ≤ 8-ig (a leképezés pontos). A kalibrált család (150 példány) p ≥ 6-on nehéz, p = 4-en az SA 99,5%. Javasolt első méret: p = 6 (18 qubit), a CZ-számot nem számolta ki.
- **IWS-QAOA** (`iws_qaoa/`): egyenletes indítással p = 12, r = 12-n 2,0 → 69,8% (r = 0: 0,0 → 0,6%), de az r = 0 + 1-opt 74,7%. A klasszikus kontroll nagy w-nél nyer (w* ≈ 3–5 r = 3-on, ≈ 14–35 r = 12-n, saját számolás). A CZ-szám 396 (4 fordítómag a 10 helyett), a projekt 393-a helyett.
- **Potts- és SB-kontroll** (`potts_sb/`): a KM–büntetőtagos minta nagyrészt felírási és hangolási hatás. Nyers hányados: SA 1,2–3,1×, QAOA 2,8–12,6×. Utószűrve a QAOA 0,9–1,4× (közös választással), az SA 0,4–1,3×. A büntetőtagos bSB nyersen 87–94%.
- **MCMC-javaslat** (`mcmc/`): nincs kimutatható kvantumelőny (rés-kitevő 0,54 hangolva, 0,78–1,32 rögzítve, γ = 0 klasszikus 0,61). A soros keverő élsorrendjét tükrözni kell, különben a javaslat nem szimmetrikus.
- **Aer-abláció** (`aer_ablacio/`): az összevont twirl csak a T1-et adja; a ZZ (kb. 9 kHz) a működő áramkörben a várakozást drágítja (illesztett magyarázat). A DD 2,6–2,9 pontot ront, az út-keverő +2,1 pont érvényes arányt ad, nyersen −0,4 pontot; a Q1-ben −2,8 pont a jósolt +2,2 helyett, a hardver nem igazolja.

**Q1-állapot:** lefutott 2026-11-29-én (8. kingstoni futás, kontrasztjóslattal, 30 s). Az eredmény a lenti „Nyolcadik kingstoni futás: Q1, kontrasztjóslattal” szakaszban van.

**A 3. hullám jobjai** (feltételek, `hullam2/OSSZEFOGLALO.md`):

| Job | Feltétel | Teljesül? |
|---|---|---|
| Q1 | Az Aer-jóslatok rögzítve | Lefutott 2026-11-29 (8. kingstoni futás), kontrasztjóslattal; lásd a „Nyolcadik kingstoni futás” szakaszt |
| Q2 | Q1 után | Opcionális: azonos napi Runtime-twirl be/ki pár és időtartam-kiegyenlített explicit kar, lehetőleg másik gyűrűn (kb. 12–15 s); lásd „Következő lépések” [2026-11-29, utólag: a Q2 lefutott, lásd a „Kilencedik kingstoni futás” szakaszt] |
| Q3 | Legalább kb. 15%-kal rövidebb ütemezés | Nem: az út-keverő −44 CZ, de csak kb. −5% idő |
| Q4 | Rés-előny a szimulációban | Nem |
| Q5 | Nyereség rossz melegindítással is | Érdemben nem: klasszikusan is elérhető |

## Nyolcadik kingstoni futás: Q1, kontrasztjóslattal (2026-11-29 17:06)

A `hullam2/OSSZEFOGLALO.md` „Q1 eredménye” szakaszának tartalma. Részletek, minden szám és ítélet: `hullam2/aer_ablacio/q1/Q1_EREDMENY.md`.

**A futás:**
- Job `dc64r82nj2vs73dma05g`, ibm_kingston, egyetlen job: 14 kar (twirl-, várakozási, DD- és út-karok), 3 példány (1013, 1016, 1019), 175 pub, 99 328 lövés.
  - Mappák (`d2d_qaoa/`): `hullam2/aer_ablacio/q1/runs/submit_20261129_170657` és `hullam2/aer_ablacio/q1/runs/fetch_dc64r82nj2vs73dma05g`.
- **QPU-idő 30 s** (a becslés 35 s volt; forrás: `job_meta.json`). Az IBM-en összesen 380 s, **220 s maradt** (28 napos gördülő ablak).
- A kontrasztjóslat (`q1/contrasts_q1.json`, `9c884e72…`) és a 3. terv a futás előtt hash-elve volt, a job tagjeiben a hash szerepel. Egy független reviewer előtte „beküldhető” ítéletet adott.

| Hipotézis | Mért ± SD (pont) | Ítélet (előre rögzített küszöb) |
|---|---|---|
| H1 zajpadló (csak-Z − twirl nélkül) | Δw2 +0,49 ± 0,26, Δérv. −0,56 ± 0,71 | teljesül, a küszöb közelében |
| H2 Δw2(összevont twirl − nélkül) | +3,51 ± 0,31 (modell +2,68, versengő +6,1) | a modell oldala; a küszöbig (+4,31) 0,8 pont tartalék |
| H3 Δw2(forgatott − végén várakozás) | +8,15 ± 0,32 (modell +8,81) | bázisfüggés áll |
| H4 Δérv.(XpXm − XY4) | +0,20 ± 0,88 (modell +0,35, versengő −4,0) | nincs különbség |

Mind a négy döntés mind a 3 példányon ugyanígy dől el, kivéve a H1 Δw2-jét: ez két példányon a 0,5 fölött van.

**Leíró eredmények** (százalékpont):
- **Twirl:** jobon belül az összevont kliensoldali twirl −2,9, az explicit −10,1 pont érvényes arányt veszít.
  - Hogy a különbség az impulzusokból vagy a kb. 5 µs-mal hosszabb áramkörből jön, nem dőlt el.
  - Hogy a korábbi Runtime-twirl (−11,25, más nap, más példányok) ugyanígy viselkedik, hipotézis. [2026-11-29, utólag: a Q2 lefutott, lásd a „Kilencedik kingstoni futás” szakaszt: az előre ütemezett, kliensoldali várakozásokat tartalmazó áramkörön a Runtime-twirl −16,3 pontot veszít; a kliensoldali explicit twirl többletének kb. ¾-e időtartam.]
- **Várakozás:** a forgatott bázisú várakozás bázisfüggése megerősítve. A számítási bázisú várakozás költségét a modell kb. 40%-kal túlbecsüli (−4,9 a −8,2 helyett).
  - A forgatott bázisú többletet a kalibrált ZZ (átlag 5,8 kHz) egyedül nem adja ki. Hogy kb. 8–9,5 kHz-es ZZ-szerű tag vagy más defázis okozza, nem választható szét.
- **DD:** XpXm −3,0, XY4 −3,2, eltolt XY4 −4,1 pont érvényes arány (modell −2,9 / −3,2 / −3,2). Ezen az áramkörön a DD ront.
- **Út-keverő (349 CZ):** −2,8 pont érvényes arány a jósolt +2,2 helyett, mindkét sávon kívül. A hardver nem igazolja.
- **Szivárgás:** −0,12 ± 0,31 pont. Torzított, gyenge becslő, csak nagy szivárgást zár ki.
- **Nyers P(opt):** twirl nélkül 4,54%. Egyik kar sem éri el a 6,25%-os triviális alapvonalat.
- **Sávlefedés** (érvényes arány és w2, 36 érték): a statisztikai sáv 21-et, a modellsáv 31-et fed le.
- **A modell gyenge pontjai:** a számítási bázisú várakozás költsége, az explicit twirl, az út-keverő.
- **Korlátok:** egy nap, egy gyűrű, 3 példány; a H1 Δw2-je a küszöb közelében van; a ZZ-konvenció nincs ellenőrizve; a 3. futással való összevetés más napra és más példányokra vonatkozik. A twirl-kérdést egy azonos napi Runtime-twirl be/ki pár és egy időtartam-kiegyenlített explicit kar zárná le. [2026-11-29, utólag: a Q2 lefutott, lásd a „Kilencedik kingstoni futás” szakaszt.]

## Kilencedik kingstoni futás: Q2, a twirl szétválasztása és a Runtime-twirl (2026-11-29 19:51)

A `hullam2/aer_ablacio/q2/Q2_EREDMENY.md` tartalma. Részletek, minden szám és ítélet ott.

**A futás:**
- 3 job egyetlen `--submit` hívással, ibm_kingston, a Q1 gyűrűjén és layoutján, az 1013/1016/1019 példányokon. Mappa (`d2d_qaoa/`): `hullam2/aer_ablacio/q2/runs/submit_20261129_195146`.
  - A `dc678i2n…`: 88 pub, 56 320 lövés, twirl és DD ki (18 s). A `dc678ieq…`: 12 pub, 4608 lövés, Runtime-twirl (kapu-twirl) be (4 s). A `dc678iqn…`: 12 pub, 4608 lövés, twirl és DD ki (3 s).
- **QPU-idő 25 s** (a becslés 30,2 s volt). Az IBM-en összesen 405 s fogyott, **195 s maradt**; a 10. futás után 177 s.
- Előregisztráció: terv v1 és v2 (a v1-re két review „javítandó” ítéletet adott, a v2 „beküldhető”), kontrasztjóslat `8defd799…`, a hash-elt fájlok és a job-tagek a beküldés és a kiértékelés előtt is egyeztek.

| Döntés | Mért [95% CI] | Ítélet |
|---|---|---|
| H1a impulzushatás (explicit − explicit_delay) | −2,0 [−3,6; −0,4] pont | kimutatva |
| H1b időhatás (explicit_delay − merged) | −5,5 [−6,7; −4,3] pont | kimutatva |
| H1c D = explicit + merged − 2·explicit_delay | +3,5 [+2,2; +4,8] | főleg idő |
| H2 Runtime-twirl (M) | −7,9 [−10,2; −5,6]; Δ_rt = −16,1, λ = 1,55 [1,22; 2,11] | explicit-szerű (alsó becslés) |
| H3 szivárgás | +0,28 ± 0,36 | nincs kimutatható |
| H4 sodródás | C − A −0,3; A/A −0,7 | teljesül (< 2 pont) |

**Karonként** (érvényes arány / nyers P(opt)): twirl nélkül 36,9% / 4,99%; összevont twirl 32,4% / 3,83%; explicit_delay 26,9% / 3,26%; explicit 24,9% / 2,64%; **Runtime-twirl 20,6% / 1,97%**. Egyik kar sem éri el a 6,25%-os alapvonalat.

**Mit jelent:**
- Az explicit twirl összevonthoz képesti −7,5 pontjának kb. háromnegyede a hosszabb áramkör (−5,5), kb. negyede az átlagosan kb. 750 külön impulzus (−2,0). A Q1-ben nyitva maradt szétválasztást ez ezen a három példányon, ezen a napon dönti el.
- A Runtime-twirl ezen az előre ütemezett, kliensoldali várakozásokat tartalmazó áramkörön −16,3 pontot veszít a twirl nélkülihez képest (az explicit −11,9-et, az összevont −4,4-et). A Q1 hipotézise (hogy a Runtime-twirl is ugyanígy viselkedik) tesztelve: a hatás nagyobb, mint az explicit twirlé.
- **Hogy miért, nem dőlt el:** a Runtime alapértelmezett stratégiája (tétlen qubitek twirlelése, több impulzus) vagy az áramkör hosszabbodása; egyik sincs tesztelve.
- A modell (M1) a twirl nélküli kart és az áramkör közepére tett várakozás költségét jól adja (ez egyetlen kontraszt), az impulzusok kárát kb. ötszörösen túlbecsüli (−11,0 jósolt, −2,0 mért), az összevont twirlét alulbecsüli (−1,4 jósolt, −4,4 mért).
- Runtime-twirllel futott: az 1–2. futás, a 3. futás fő karjai és a 4. futás twirlinges referenciája. Nélküle: az 5–7. futás (a 15/15-ös fő eredmény a 7. futásé), a Q1 és a Q2.
- A korábbi futások twirl-büntetésének forrása a 3. futás saját be/ki párja (érvényes arány 26 → 38%, nyers P(opt) 3,2 → 5,2%), nem a Q2. A Q2 λ > 1 értéke rájuk nem vihető át, mert nem ellenőriztem, hogy azok az áramkörök tartalmaztak-e explicit várakozást. Hogy a twirl a KM-et és a büntetőtagost egyformán sújtja-e, nem mértük.

**Korlátok:** egy nap, egy gyűrű, 3 példány; a CI erre a három példányra érvényes, nem a példányok sokaságára; a Runtime-twirl többletének oka nincs szétválasztva; a szivárgáspróba r₂ ≈ ½ esetén vak.

## Tizedik kingstoni futás: 8 qubites kódolás (2026-11-29 20:14)

A `tovabb/kodolas_8q/HARDVER_EREDMENY.md` tartalma. Részletek, minden szám és ítélet ott.

**A futás:**
- A „8 qubites” a logikai qubitek száma: a `c8` a gépen 12 aktív fizikai qubitet használ (8 adat-, 4 útválasztó qubit), a megtakarítás CZ-ben és időben van (282 vs 393 CZ, 13,4 vs 16,0 µs).
- Job `dc67j95s2omc738hknvg`, ibm_kingston, egyetlen job: 11 pub, 56 320 lövés, twirl és DD ki, az 1013/1016/1019 példányokon. Mappa (`d2d_qaoa/`): `tovabb/kodolas_8q/csomag/runs/submit_20261129_201442`.
- Karok: `c8_r3` (8 qubit, bináris kód, KM r = 3, ideálisan azonos eloszlás a 12 qubites KM-mel, 282 CZ a 393 helyett), `a12_r3` (a Q1 12 qubites KM-je), `d8_r4` (8 qubit, domain-wall, büntetőtag, r = 4; leíró kar).
- **QPU-idő 18 s** (a becslés 19,5 s volt). Az IBM-en összesen 423 s fogyott, **177 s maradt**.
- Előregisztráció: terv v1 és v2 (a v1-re két review „javítandó” ítéletet adott), jóslat `bb68f1d2…`; a hash-elt fájlok egyeztek.

| Döntés | Mért | Egyoldali 95%-os határok | Ítélet |
|---|---|---|---|
| D1: `c8_r3` nyers P(opt) > 6,25% (3 példány átlaga) | 7,25% | [7,05%; 7,44%] | teljesül |
| D2: `c8_r3` − `a12_r3`, párosítva, > 0 | +2,34 pont | [+1,78; +2,90] | teljesül, mindhárom példányon pozitív |
| D3 (leíró sávok) | c8 érvényes arány és d8 sávon kívül, c8 nyers P(opt) és a12 sávban | | a modell túlbecsüli a c8 érvényes arányát és a d8-at |

**Karonként** (érvényes arány / nyers P(opt) / utószűrt P(opt)): `c8_r3` 69,4% / **7,25% ± 0,12** / 10,4% (példányonként 10,12 / 6,75 / 4,87%); `a12_r3` 35,7% / 4,90% ± 0,32 / 13,7% (6,05 / 4,36 / 4,30%); `d8_r4` 69,5% / 3,93% ± 0,29 / 5,6% (4,95 / 3,84 / 2,99%).

**Mit jelent:**
- **Az első példányátlag a 6,25% fölött:** 7,25% [7,05; 7,44]. Ez 3 rögzített példány, egy nap, csak lövészajos CI, és az 1019 (4,87%) az alapvonal alatt van; a 1016-on 6,75%, az 1013-on 10,1%; az átlagot az 1013 viszi (ott a 12 qubites kar is 6,05%). A CI a példányok közti szórást nem tartalmazza, így új példányra ebből nem következik, hogy átlépi az alapvonalat. [2026-11-29, utólag: 86 új példányon (11. futás) a c8 átlaga 6,06% [5,75; 6,37], NEM DÖNTHETŐ; a 7,25% nem általánosít, a 8 qubites előnye a 12 qubiteshez képest viszont megmaradt: +2,0 pont, 79/86.]
- A D2 a kódolás és a hozzá választott elrendezés együttes hatása (kevesebb CZ, rövidebb áramkör). A 12 qubites KM ugyanazon a napon 4,90% (Q1: 4,54%, Q2: 4,99%).
- A c8 érvényes aránya kétszerese a 12 qubitesének (69% vs 36%), utószűrve viszont a 12 qubites a jobb (13,70 ± 0,85% vs 10,42 ± 0,17%; leíró összevetés, lövészaj, 3 példány). Értelmezés, nem mért mechanizmus: a sűrűbb kód a one-hot hibadetektálás egy részét elveszíti.
- A `d8_r4` a sávja alatt marad (3,93%); a c8 − d8 különbség nem tiszta keverő-összevetés.
- Kvantumelőnyt ez nem jelent: 81 hozzárendelésen a kimerítő keresés, az 1-opt és az SA minden példányon megtalálja az optimumot.

**Korlátok:** egy nap, egy gép, 3 rögzített példány; az 1019 az alapvonal alatt van; a modell a c8 érvényes arányát és a d8-at túlbecsülte, ezért a 30 példányos szimulációs extrapoláció (26 a 30-ból az alapvonal fölött) óvatosan kezelendő.

## Tizenegyedik kingstoni futás: 8 qubites kódolás 86 új példányon (2026-11-29 21:10)

A `tovabb/kodolas_8q/HARDVER_EREDMENY_8q2.md` tartalma. Részletek, minden szám és ítélet ott.

**A futás:**
- Job `dc68dbqnj2vs73dmemlg`, ibm_kingston, egyetlen job: 175 pub, 126 912 lövés, Runtime-twirl, mérés-twirl és DD ki. Mappa (`d2d_qaoa/`): `tovabb/kodolas_8q/csomag2/runs/submit_20261129_211018`.
- 86 új példány (1065-től ID-sorrendben, a kiválasztás nem használta a jóslatot), egyik sem futott korábban hardveren; az optimum egyedi és nem utasít el, így az alapvonal mindenhol 6,25%.
- Karok: `c8_r3` és `a12_r3`, 720-720 lövés/példány, ugyanazon a 12 fizikai qubiten, mint a 10. futásban; horgony: 1013 c8, 2048 lövés (10,25%, a 10. futásban 10,12%).
- **QPU-idő 37 s** (a becslés 43,3 s volt). Az IBM-en összesen 460 s fogyott, **140 s maradt**.
- Előregisztráció: jóslat `predictions_8q2.json`, `4c14c19f…`; a hash-elt fájlok a beküldés és a kiértékelés előtt egyeztek. Kiértékelés: az előre rögzített `eval8q2.py`, változtatás nélkül.

| Döntés (df = 85, egyoldali 95%) | Mért | Határok | Ítélet |
|---|---|---|---|
| D1: `c8_r3` nyers P(opt) > 6,25% | 6,06% (szórás 1,75 pont) | [5,75%; 6,37%] | **NEM DÖNTHETŐ** |
| D2: `c8_r3` − `a12_r3`, párosítva, > 0 | +1,99 pont (szórás 1,48 pont) | [+1,73; +2,26] | teljesül, 79/86 példányon pozitív |

**Leíró:** nyers P(opt) c8 6,06% vs a12 4,07%; az alapvonal fölötti példányok 40/86 vs 4/86; érvényes arány 67,2% vs 32,3%; utószűrt P(opt) 9,0% vs 12,6%. Az M1-jóslat c8-ra 7,41% (hardver/jóslat 0,82), a12-re 4,37% (0,93).

**Mit jelent:**
- A 10. futás 7,25%-a nem általánosít. A felső határ 6,37%, a 10. futás átlagát az 1013 vitte (most is 10,25%; a 86 új példány közül egyik sem ennyi, max. 9,7%).
- A 8 qubites előny a 12 qubiteshez képest robusztus (+2,0 pont, kb. 1,5×); ideálisan a két áramkör azonos, ez a kevesebb CZ és a rövidebb áramkör hardveres haszna. Utószűrve a 12 qubites a jobb, ez a 10. futás leíró megfigyelését megismétli.
- A modell a sűrűbb kódot túlbecsüli, ezért a 30 példányos szimulációs extrapoláció (26/30 az alapvonal fölött) túl optimista volt.
- Kvantumelőnyt ez nem jelent: ezen a méreten a klasszikus módszerek minden példányon megtalálják az optimumot.

**Korlátok:** egy nap, egy gép, egy elrendezés; egy generátor egy családja (109-ből 9 példány esett ki a szűrőn); 720 lövés/példány, a példányonkénti értékek zajosak, az átlag és a párosított különbség nem. A D1-et nem az erő hiánya hagyta eldöntetlenül (a határok kb. ±0,3 pont szélesek).

## Tizenkettedik kingstoni futás: KM kontra büntetőtagos a bináris kódban (2026-11-29 22:21)

A `tovabb/kodolas_8q/HARDVER_EREDMENY_8q3.md` tartalma. Részletek, minden szám és ítélet ott.

**A futás:**
- Job `dc69eklhdvas73bs4npg`, ibm_kingston, egyetlen job: 175 pub, 114 880 lövés, Runtime-twirl, mérés-twirl és DD ki. Mappa (`d2d_qaoa/`): `tovabb/kodolas_8q/csomag3/runs/submit_20261129_222117`.
- Kérdés: a KM előnye a büntetőtagossal szemben a bináris kódban is megvan-e. Karok (ugyanazon a 12 fizikai qubiten, példányonként váltakozva, 656 lövés/kar): `c8_r3` (KM, 282 CZ) és `b8_r6` (X-keverő büntetőtaggal, λ = γmax+1, 444 CZ, ugyanaz a kód és dekódolás); horgony: 1013 c8, 1024 lövés (11,33%).
- A b8-at előre rögzített szabály választotta (zajos M1, 10 kiválasztó példány, r ∈ {3, 4, 5, 6} × λ-rács), a hardveradat előtt. 86 új példány, egyik sem futott korábban hardveren.
- **QPU-idő 34 s** (a becslés 39,4 s volt). Az IBM-en összesen 494 s fogyott, **106 s maradt**, és 12-16 előtt nem szabadul fel több. Kiértékelés: az előre rögzített `eval8q3.py`, változtatás nélkül.

| Döntés (N = 86, df = 85) | Δ = c8 − b8, nyers P(opt) | Határok | Ítélet |
|---|---|---|---|
| D1a, kétoldali 95% | +1,72 pont (szórás 3,27) | [+1,02; +2,42] | a KM jobb, 58/86 példányon Δ > 0 |
| D1b, TOST, 90%, δ = ±1 pont | | [+1,13; +2,30] | az ekvivalencia nem mutatható ki |

**Leíró:** nyers P(opt) 6,96% (c8) vs 5,24% (b8); az alapvonal fölötti példányok 49/86 vs 28/86; érvényes arány 69,5% vs 70,0%; utószűrt P(opt) 10,0% vs 7,5%. Hardver/M1: 0,91 vs 0,83.
- **A c8 alapvonalhoz viszonyított értéke itt nem döntés,** és a 8q2-vel nem vonjuk össze. A 6,96% csak leíró (a 8q2 más példányain 6,06% volt; a két futás nem választja szét a példány- és a napi gépingadozást).

**Mit jelent:** a KM előnye nem csak a one-hot kód tulajdonsága, de a bináris kódban kisebb: kb. 1,3×, a 12 qubites one-hot kódon (7. futás) 3,2–5,9× volt, más példányokon és más napon. Értelmezés, nem mért szétválasztás: a 12 qubites nagy arány egy része a one-hot kódolás és a büntetőtag együttes költsége lehetett. A KM ezt r = 3-mal és kevesebb CZ-vel éri el. Kvantumelőnyt ez nem jelent: ezen a méreten a klasszikus módszerek minden példányon megtalálják az optimumot.

**Korlátok:** a b8 nyertese a rács szélén van (r = 6; az M1 szerint r-rel még nőne), ezért az ítélet a legfeljebb 6 rétegű b8-ra érvényes; mélyebb büntetőtagosat nem mértünk. [2026-11-29, utólag: lezárva a 13. futással, a b8 r = 6, 8 és 10 mélységén] A két kar más logikai elrendezéssel fut; egy nap, egy gép, egy generátor egy családja; a sorrendet helyi hash-ek igazolják, külső időbélyeg nincs.

## Tizenharmadik kingstoni futás: a büntetőtagos mélységskálája (2026-11-29 23:39)

A `tovabb/kodolas_8q/HARDVER_EREDMENY_8q4.md` tartalma. Részletek, minden szám és ítélet ott.

**A futás:**
- Job `dc6aj6mq4uuc73abamk0`, ibm_kingston, egyetlen job: 175 pub, 84 096 lövés, Runtime-twirl, mérés-twirl és DD ki. Mappa (`d2d_qaoa/`): `tovabb/kodolas_8q/csomag4/runs/submit_20261129_233917`.
- Kérdés: a 8q3 korlátja volt, hogy a b8 kiválasztott mélysége a rács szélén volt (r = 6); utoléri-e a KM-et mélyebben? Karok (ugyanazon a 12 fizikai qubiten, latin négyzet sorrendben, 480 lövés/kar): `c8_r3` (KM, 282 CZ), `b8_r6` (444 CZ), `b8_r8` (604 CZ), `b8_r10` (764 CZ); horgony: 1013 c8, 512 lövés. Az r = 8 és r = 10 rámpáját ideális szimuláció választotta, hardveradat nélkül.
- 43 új példány (egyik sem futott korábban hardveren), előre rögzített terv és jóslat, az előre rögzített `eval8q4.py` változtatás nélkül.
- **QPU-idő 26 s** (a becslés 29,4 s volt). Az IBM-en összesen 520 s fogyott, **80 s maradt**, és 12-16 előtt nem szabadul fel több.

| Δ_r = c8_r3 − b8_r, nyers P(opt) (N = 43, df = 42) | átlag | 95% (korrigálatlan) | p | Holm-p | ítélet |
|---|---|---|---|---|---|
| r = 6 | +1,66 pont | [+0,53; +2,78] | 0,0049 | 0,0098 | a KM jobb (24/43) |
| r = 8 | +1,50 pont | [+0,35; +2,65] | 0,0117 | 0,0117 | a KM jobb (25/43) |
| r = 10 | +1,80 pont | [+0,73; +2,88] | 0,0015 | 0,0046 | a KM jobb (28/43) |

**A 95%-os intervallumok korrigálatlanok; a döntés a Holm-p-ken alapul** (három próba, családi α = 5%).

**Leíró:** nyers P(opt): c8_r3 6,93%, b8_r6 5,28%, b8_r8 5,43%, b8_r10 5,13%. A b8 hardveres profilja lapos; a pontbecslés maximuma r = 8-on van, ahogy az M1 jósolta, de a b8-karok közti különbségek nem kimutathatók, a maximum helye zajon belül van; a 6 és a 10 közti változás kb. 0,3 pont. **A c8 6,93%-a leíró, nem alapvonal-döntés** (a c8 csak páros referencia). A horgony 11,91% (korábban 10,12 / 10,25 / 11,33%).

**Mit jelent:** a 8q3 „rács széle” korlátja lezárva a b8 r = 6, 8 és 10 mélységén (egy λ-val): a büntetőtagos a gépen egyiken sem éri utol a KM-et (különbség kb. 1,5–1,8 pont), a KM kevesebb CZ-vel (282 vs 444–764). Az arány kb. 1,3× marad. Kvantumelőnyt ez nem jelent: ezen a méreten a klasszikus módszerek minden példányon megtalálják az optimumot.

**Korlátok:** egy nap, egy gép, egy generátor egy családja; 43 példány, 480 lövés/kar, az erő Δ = 1,0 pontnál csak kb. 36%, ezért kisebb különbséget ez a futás nem mutatna ki; az r = 8 és r = 10 rámpáját ideális szimuláció választotta (zajra hangolt rámpa a b8-nak kicsit kedvezhetne, ezt nem vizsgáltuk); a reviewer nem blokkoló megjegyzései: a rámpa-előállító kód nincs a repóban, a `pkg8q4.py` a manifest után módosult (a `model_files` rögzíti), a végponttól végpontig tartó Holm-önteszt hiányzik, az erőtábla minden mélységre azonos Δ-t feltételez.

## Tizennegyedik kingstoni futás: a cikk teljes modellje, KM kontra büntetőtagos (2026-11-30 14:38)

A `tovabb/teljes_modell/HARDVER_EREDMENY_tm1.md` tartalma. Részletek, minden szám és ítélet ott.

**A futás:**
- [14. futás, 2026-11-30: job `dc6nopeq4uuc73abt9b0`, ibm_kingston, egyetlen job: 175 pub, 108 864 lövés, Runtime-twirl, mérés-twirl és DD ki. Mappa (`d2d_qaoa/tovabb/teljes_modell/`): `csomag_tm1/runs/submit_20261130_143837`]
- [14. futás, 2026-11-30: kérdés: a cikk teljes cellás modelljén (4 hagyományos felhasználó, 4 D2D-pár, m = 2; bináris kódolás, 12 qubit; a cikk célfüggvénye és kényszerei, a projekt példánygenerátorával) a gépen jobb-e a KM nyers P(opt)-ja a hangolt büntetőtagosénál. A teljes modell ezelőtt sosem futott gépen. Karok (ugyanazon a 12 fizikai qubiten, 624 lövés/kar): `c_r4` (KM, 840 CZ, 34,1 µs) és `d_r4` (büntetőtagos, λ = 0,25·γmax, 854 CZ, 31,8 µs); horgony: 1013 c8, 512 lövés]
- [14. futás, 2026-11-30: 86 új példány (seed 5000–5085), előre rögzített terv és jóslat, az előre rögzített `eval_tm1.py` változtatás nélkül. A karokat zajos (M1) hangolás választotta 10 kiválasztó példányon; a büntetőtagos λ-ja a kiterjesztett rács alsó szélén maradt]
- [14. futás, 2026-11-30: éjjel a beküldés NO-GO volt (kis várható erő miatt), reggel a felhasználó a beküldés mellett döntött. QPU-idő 34 s (a becslés 39,7 s volt). Az IBM-en összesen 554 s fogyott, **46 s maradt** (28 napos gördülő ablak)]

| Δ = P_KM − P_büntetőtagos, nyers P(opt) (N = 86, df = 85) | átlag | 95% | p | ítélet |
|---|---|---|---|---|
| páros kétoldali t-próba, α = 5% | −0,43 pont | [−0,61; −0,25] | 7,6·10⁻⁶ | a büntetőtagos jobb (20 példányon Δ > 0, 58-on Δ < 0, 8-on egyenlő) |

**Leíró:** [14. futás, 2026-11-30: nyers P(opt): KM 0,74%, büntetőtagos 1,17% (0,63×). Hardver/M1: 0,68 (KM) és 0,93 (büntetőtagos); hardver/ideális: 0,10 és 0,17. Jóslatok: M1 −0,17 pont, CZ-túlélési görbe +0,08 pont; a mért különbség mindkettőnél negatívabb (az M1-hez képest z = −2,9). A kalibráció változása a KM-kar rosszabb túlélését nem magyarázza; az okot nem mértük]

**Mit jelent:** [14. futás, 2026-11-30: T(4,4)-en, 12 bináris qubiten, r = 4-gyel, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A KM gépi előnyét a lecsupaszított (csak párokból álló) modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A modell, a méret és a mélység hatása nem választható szét. Az ítélet a hangolt r = 4-es KM-re szól, nem a KM-re általában. Kvantumelőnyt ez nem jelent: ezen a méreten a lokális keresés és az SA lényegesen jobb]

**Korlátok:** [14. futás, 2026-11-30: egy nap, egy gép, egy méret (T(4,4)), mindkét karon egy mélység (r = 4); a KM mélységét az M1 választotta, és az M1 éppen a KM gépi veszteségét becsülte alá, ezért egy sekélyebb KM a gépen jobban szerepelhetne (nem mértük); a büntetőtagos λ-ja a rács szélén van; a jóslatokkal való összevetés és a családhatás értelmezése utólagos, leíró]

## IonQ Forte-1 próba: Open Quantum, 2026-11-20

**Kérdés:** egy all-to-all ioncsapdás gép SWAP nélkül jobb-e a kingstonnál ugyanerre az áramkörre? Az előzetes felmérés: `hw_alternativak.md`.

**A futás:**
- Open Quantum Public (a job kalibrációs fájlja szerint az Amazon Braketen át), az ingyenes 25 kreditből.
- Két job az 1013-as példányon, a kingstoni 3. futás áramköreivel:
  - KM r = 3: 160 CX (CX-úton, mert a natív ZZ-kapuk szögértelmezése nem volt igazolható), 300 minta, 15 kredit;
  - csak W: 16 CX, 200 minta, 10 kredit.
- Debiasing nélkül (500 minta alatt), előre rögzített jóslattal (`results_oq1/predictions_oq1.md`).
- **Két jóslatfájl készült, mindkettő a beküldés előtt:** `results_ionq/predictions_ionq.md` (2026-11-20 16:00:38; egyoldalú H1, 499 minta) és `results_oq1/predictions_oq1.md` (fájlidő 17:44; kétoldalú P1, P2, 300 + 200 minta). A beküldés (18:08 és 19:12) az utóbbi szerint történt; az átírás ténye eddig nem szerepelt a dokumentumban.
- Szkript és adatok: `results_oq1/` (futtató: `run_openquantum_ionq.py`), közös kiértékelés: `results_oq1/runs/eval_20261124_134525/` (`eval_oq1.md`, `diag_oq1.md`).

**Eredmény:**

| | IonQ Forte-1 | jóslat (termékoldal: 2q 0,4%, SPAM 0,5%) | kingston |
|---|---|---|---|
| csak W, érvényes | 54,5% ± 3,5 | 88,3% | 78,2% |
| KM r = 3, érvényes | 24,7% ± 2,5 | 49,6% | 38,7% |
| KM r = 3, utószűrt P(opt) | 9,5% [4,7; 18,3] (7/74) | – | 15,9% |

- **Előre rögzített ítélet:** P1 szerint rosszabb (d = −14,0 pont, 2s = 5,4), a modell (P2) mindkét áramkörön elbukott.
- **Utólagos elemzés** (két, külön AI-agenttel végzett elemzés; nem előre rögzített szelekció, a 0. regiszter kihagyását az adat láttán választottuk):
  - A KM r = 3 lemaradása teljes egészében a 0. regiszterben van. Ebben a 2. programqubit mindkét jobban hibás volt (P(1) 0,53–0,54; nem csak a kiolvasása, a mechanizmus ismeretlen).
  - Az 1–3. regiszteren a KM r = 3 különbsége a kingstonhoz képest −0,3 pont [−6,2; +6,0] (46,3% vs 46,6%); ekkora mintán ennél kisebb eltérés nem zárható ki. A csak W ugyanitt szignifikánsan rosszabb az IonQ-n (73,0% vs 82,0%, −9,0 pont [−15,6; −2,7], p = 0,003).
  - Sem a termékoldal számai, sem a job kalibrációja (2q 98,99%, kiolvasás 99,6%) nem írja le jól. Az adatokhoz egy kb. 3%-os, egyenetlen előkészítés/kiolvasás jellegű hiba és CX-enként 0,4–0,85% szivárgás illik.
- **Ami ebből állítható:**
  - P1 szerint rosszabb, de csak a „nem jobb” szilárd.
  - Ebben a futásban a SWAP-ok hiánya nem hozott mérhető nettó előnyt.
  - Egy példány, egy nap, 500 minta: a platformokat nem rangsorolja.
- **Új ingyenes keret:** a szolgáltató feltételei (Quantum Rings Terms of Use 2.5 és 4.1, 2026-11-17) szerint egy személy csak egy fiókot tarthat. Újabb ingyenes keretet csak a 90 naponkénti megújulás ad.

## Irodalmi elhelyezés

Ez ismert elemek alkalmazása, nem új módszer.

- **A protokoll** a Linear-Ramp QAOA: Montañez-Barrera, Michielsen, npj Quantum Inf. 11, 131 (2025), arXiv:2405.09169.
- **A felírás** (one-hot regiszterek, XY-keverő, W-kezdés): Wang, Rubin, Dominy, Rieffel, Phys. Rev. A 101, 012320 (2020), arXiv:1904.09314.
- **Az előjel szerepe** (a kezdőállapot és a keverő illesztése) ismert: He és mtsai (portfólió-optimalizáláson), „Alignment between Initial State and Mixer Improves QAOA Performance for Constrained Optimization”, npj Quantum Inf. 9, 121 (2023), arXiv:2305.03857.
- **Az INTERP forrása:** Zhou, Wang, Choi, Pichler, Lukin, „Quantum Approximate Optimization Algorithm: Performance, Mechanism, and Implementation on Near-Term Devices”, Phys. Rev. X 10, 021067 (2020), arXiv:1812.01041.
- **Az eredeti QAOA:** Farhi, Goldstone, Gutmann, „A Quantum Approximate Optimization Algorithm”, arXiv:1411.4028 (2014).
- **Zaj az érvényes altérben maradó QAOA-ban:** Streif, Leib, Wudarski, Rieffel, Wang, „Quantum algorithms with local particle number conservation: noise effects and error correction”, Phys. Rev. A 103, 042412 (2021), arXiv:2011.06873.
- **Rokon munkák:**
  - Bucher és mtsai, arXiv:2506.03115 (IEEE QCE 2025): one-hot kényszerek XY-keverővel.
  - Bucher és mtsai, „Constrained Quantum Optimization via Iterative Warm-Start XY-Mixers”, New J. Phys. 28, 084501 (2026), arXiv:2604.02083: warm-start XY-keverők.

A hivatkozások részletesen: `onlab_irodalom.html`.

## Korlátok

- **Kicsik a példányok.** 81 / 243 / 729 érvényes kiosztás. A lokális keresés és a szimulált hűtés könnyen megoldja őket. A szimulált hűtés újraindításonként 3001 kiértékelést használ (a teljes leszámolás 37 / 12 / 4-szerese), az 1-opt a legjobb-javításos változat.
- **A v3 fő mérése csak három méret** (p = 4, 5, 6, m = 2). A 36 qubitig terjedő skálázás csak ideális szimuláció. Ott a rámpát p = 4-en választottam; saját méreten újraválasztva az utolérési mélység kisebb, tehát a fő értékek felső becslések.
- **A mohó 0%-a a szűrő következménye.**
- **A büntetőtagos λ-ját eredetileg a {γmax + 1; 1,5; 2; 3 · γmax} rácson választottam, a kiválasztó példányok nyers P(opt)-ja alapján.** A választott λ = γmax + 1 r ≥ 4-nél a rács alsó szélén van. Ez azonban nem valódi határ, csak a legrosszabb esetre szóló korlát: a büntetett QUBO minimuma 1,0 és 0,75 · γmax-nál mind a 40 példányon, 0,5 · γmax-nál 35-ön az érvényes optimum (`results_lambda/lambda_sens.md`).
  - **A bővített rácson** a KM nyers előnye kisebb (r = 12: 3,2× → 2,8× a projekt szabályával, 2,3× a büntetőtagosnak kedvező szabállyal), utószűrve pedig nagyrészt eltűnik (lásd az „Eredmények” részt).
  - **Az 1–6. kingstoni futás a régi λ-val készült.** Az 5. csomagban az r = 3-hoz 2 · γmax tartozik, amelyet a nyers mérőszámra választottam, nem az utószűrtre. Erősebb büntetőtagos változattal csak a 7. futás mért (15 példány, egy job, egy kalibráció). Ott az utószűrt KM-előny +3,0 pont, illetve r = 6 ellen nem kimutatható.
- **A hangolás nem teljesen szimmetrikus.** A büntetőtagos durvább rácsot kapott (0,1 × 0,05, a KM-é 0,05 × 0,025), 15 és 18 qubiten csak lokális keresést, és INTERP-et (példányonkénti tanítást) csak a KM kapott.
- **A 6,25%-os alapvonal** (elutasítás nélküli véletlen tipp) 12 qubiten pontos, de azt a tudást használja, hogy az optimum nem utasít el (mind a 15 hardveres példányon így van), és konstansként van beírva (`eval_hw5.py`). 15 qubiten a hardveres nyers 0,76% a saját 1,67%-os alapvonala alatt van. A „triviális” két dolgot jelöl: az 1-optot (35,8%) és a véletlen tippet (6,25%).
- **A tanított értékek alsó becslések,** mert a COBYLA sokszor elérte az iterációs korlátot. A konvergenciáig folytatás viszont keveset változtat.
- **A zajos eredmény szimuláció,** 10 példányon, egyetlen kalibrációs pillanatképpel. Áthallás és koherens hibák nincsenek benne.
- **Az ibm_kingstonon tizenkét futás volt.** [2026-11-29, utólag: a 13. futással tizenhárom.] [2026-11-30, utólag: a 14. futással tizennégy.] Két v3-futás, a második, a harmadik és a negyedik csomag ugyanazon az 5 példányon, az ötödik csomag 10 új, a hatodik csomag (hw6, 7. kingstoni futás) 15 újabb példányon. A nyolcadik (Q1, 8. kingstoni futás) egyetlen job: 14 kar, 3 példány (1013, 1016, 1019), egy nap, egy gyűrű. A kilencedik (Q2, 3 job) és a tizedik (8 qubites kódolás, 1 job) ugyanezen a 3 példányon, ugyanazon a napon futott. A 12 qubites részben mindig ugyanazon a gyűrűn, egyetlen gépen. Az 5 régi példány esetei ezért nem független mérések: 5 példányon az előjelpróba legkisebb kétoldali p-je 0,0625, és a példányok közti SE az utószűrt P(opt)-nál a binomiális 1–3-szorosa (az 5. kingstoni futás r = 6 pontján 2,83 vs 0,87 pont). Job szinten a binomiális hiba alábecsül: ugyanaz az r = 6 áramkör azonos beállítással 16,24% és 18,81% két nap között (binomiális z = 2,1). Az új példányos futás egyetlen job, egyetlen kalibráción.
- **Az IonQ-próba két job, 500 minta, egy példány, egy nap.** Egy hibás qubit és ismeretlen ion-kiosztás mellett futott, így a platformokat nem rangsorolja.
- **A twirling-hatás két jobban jelent meg, egy órán belül,** egyetlen napon és egyetlen gyűrűn. A DD-hatás egy-egy jobból jön. Más napra és más gyűrűre egyik sem igazolt. A Q1 (8. futás, más nap, kliensoldali twirl) jobon belül mérte az összevont és az explicit twirl különbségét (−2,9 vs −10,1 pont érvényes arány).
  - [2026-11-29, utólag] A Q2 (9. futás) ezt szétválasztotta (impulzus −2,0, időtartam −5,5 pont). A Runtime-twirl többletének oka (stratégia vagy időtartam) nyitott; egy nap, egy gyűrű, 3 példány.
- **A 8 qubites 7,25% három rögzített példányon, egy napon, egy gépen készült** (10. futás). A CI csak lövészajt tartalmaz, az 1019 (4,87%) az alapvonal alatt van, a modell a c8 érvényes arányát és a d8-at túlbecsülte. [2026-11-29, utólag: 86 új példányon (11. futás) a c8 átlaga 6,06% [5,75; 6,37], NEM DÖNTHETŐ; a 7,25% nem általánosít, a 8 qubites előnye a 12 qubiteshez képest viszont megmaradt: +2,0 pont, 79/86.] A populáción a c8 az alapvonalnál van, nem fölötte; a 8 vs 12 qubites előny robusztus; a modell a sűrűbb kódot túlbecsüli.
- **A KM előnye a büntetőtagossal szemben a bináris kódban (12. futás)** egy napon, egy gépen, 86 példányon mért; a b8 nyertese a rács szélén van (r = 6), az ítélet a legfeljebb 6 rétegű b8-ra érvényes. A kb. 1,3×-os arányt a 12 qubites one-hot adattól (3,2–5,9×) más példányok és más nap választják el. [2026-11-29, utólag: lezárva a 13. futással, r ≤ 10-ig]
- **A cikk teljes modellje a gépen (14. futás)** egy napon, egy gépen, egy méreten (T(4,4)), mindkét karon egy mélységgel (r = 4) mért. [14. futás, 2026-11-30: a modell, a méret és a mélység hatása nem választható szét; az ítélet a hangolt r = 4-es KM-re szól, nem a KM-re általában]
- **A jóslatfájlokat harmadik félnél nem rögzítettem** a futások előtt. Az elsőbbséget csak a helyi hash és időbélyeg mutatja. A 6. futásnál az `eval_hw5.py` nincs a hash-elt fájlok között (jóslat 14:33:51, kiértékelő 14:43:20, job 15:05:27). A 7. futásnál a kiértékelő hash-e is rögzített, és a jóslat hash-e az IBM job tagjeiben is ott van. A tageket a tulajdonos utólag módosíthatja, ezért ez sem szigorú harmadik feles rögzítés.
- **Hiányzó naplók:** az első két futás „2/17”-es gyűrű-helyezéséhez nincs mentett napló, és a „90% / 83%” gyors próba kimenete sincs elmentve.
- **Az 1–2. hullám eredményei ügynöki elemzések, és nagyrészt szimulációk.** Az 1. hullám egy része a meglévő hardveres countsokon, a többi, és a 2. hullám egésze ideális vagy zajos szimuláción fut, egy-egy elemzésből. Független kóddal csak az R2-érték lett újraszámolva (egyezik), a többi fő számítást nem futtattam újra (`hullam2/OSSZEFOGLALO.md`, „Ellenőrzés”).

## Következő lépések

1. **Híd a kiinduló cikkhez.** Mennyi pontatlanságot bír ki az egyes felírás (one-hot büntetőtaggal, domain-wall, csak költség)? Mellé a cikk saját beállításai és a tabukeresés. Folyamatban a `d2d_qaoa/hid_cikk/` mappában. A tabu és a domain-wall a saját példányokon már mért (`hullam1/merokeret/`, `hullam2/potts_sb/`).
2. **Beszámoló:** a vázlat a `beszamolo/` mappában készül, TMIT-sablonnal, nyilvános kódtárral.
3. **EuroHPC Quantum Access Pilot pályázat** (Piast-Q, Euro-Q-Exa, VLQ, Lucy), csak ha a szakdolgozathoz kell, a konzulenssel mint pályázóval. A következő határidő 2026-12-01, 10:00 CET, utána havonta.
4. **Q2 (opcionális):** azonos napi Runtime-twirl be/ki pár és időtartam-kiegyenlített explicit kar, lehetőleg másik gyűrűn, kb. 12–15 s. [2026-11-29, utólag: a Q2 lefutott (9. kingstoni futás, 25 s), lásd a „Kilencedik kingstoni futás” szakaszt.]
5. **Nyitott kérdés: miért árt a Runtime-twirl többet, mint az explicit twirl** (az alapértelmezett stratégia vagy az áramkör időtartama). A Q2 nem döntötte el, egyik ok sincs tesztelve.
6. **A 8 qubites eredmény megismétlése új példányokon, új előregisztrált tervvel.** A 7,25% három rögzített példányra szól, az 1019 az alapvonal alatt van. [2026-11-29, utólag: az „új példányokon” javaslat kész: a 11. futás (8q2, 86 új példány) a c8 átlagát 6,06%-nak mérte [5,75; 6,37], NEM DÖNTHETŐ. A rögzített olvasat: az eredmény sem azt nem igazolja, hogy a populáció átlaga az alapvonal fölött van, sem azt, hogy alatta (leíróan a 12. és 13. futás más új példányain a c8 6,96%, illetve 6,93% volt); a 8 vs 12 qubites előny robusztus. [javítva 2026-11-30, a független átnézés után]]
   - [2026-11-29, utólag: a „KM vs büntetőtagos a bináris kódban” kész (12. futás, 8q3).]
   - [2026-11-29, utólag: a büntetőtagos mélységskálája kész (13. futás, 8q4, b8 r = 6, 8, 10): a KM mindhárom mélységen jobb (Holm).]
7. **További hardveres összevetés csak benchmarkként:**
   - IonQ-kutatói kredit (legfeljebb 10 000 $, MSc-hallgató is pályázhat), vagy az Open Quantum 90 napos megújulása.
   - Érdemes először megismételni a csak W-t (tartós-e a hibás qubit), aztán a KM r = 3-at.
   - Az IBM-keretből 140 s maradt (28 napos gördülő ablak; a 10. futás után 177 s). [2026-11-29, utólag: a 12. futás után 106 s maradt, és 12-16-ig nem szabadul fel több.] [2026-11-29, utólag: a 13. futás (8q4, 26 s) után 80 s maradt, és 12-16-ig nem szabadul fel több.] [2026-11-30, utólag: a 14. futás (tm1, 34 s) után 46 s maradt (28 napos gördülő ablak).]

## Előzmények (történeti, a rossz előjelű keverővel)

Az alábbi szakaszok a hibás előjelű keverővel készültek. A számok történeti adatok. A rámpára, a paraméter-átvitelre és az INTERP-re vonatkozó következtetéseik érvénytelenek.

- **v1 (`d2d_qaoa.py`, 2026-11-03).** 9–16 qubit, méretenként 5 példány, r = 1–3, COBYLA. A példányok túl könnyűek voltak: a mohó algoritmus 20-ból 19-en optimális volt. Zajos szimuláció csak ütemezés nélkül, 9 és 12 qubiten. Részletek: `results/eredmenyek.md`.
- **v2 (`d2d_v2.py`, 2026-11-06).** Nehezebb példánygenerátor (csatornafüggő interferencia, decibelskálás kvantálás, páronként eltérő elutasítási költség), λ-sweep, szimulált hűtés és mohó + 1-opt alapvonal. A v3 ezt a generátort és szűrőt használja. Részletek: `results_v2/eredmenyek_v2.md`.
- **Tanítás (`d2d_train.py`, 2026-11-06).** CVaR 0,1 és INTERP. A következtetései érvénytelenek: a „zajos” rámpa és a „nem működő” paraméter-átvitel az előjelhibából jött, a CVaR 0,1 pedig 10%-nál plafonba ütközött. Részletek: `results_train/eredmenyek_train.md`.
- **Hardveres előkészítés (`d2d_hw.py`, 2026-11-09).** Ütemezett zajszimuláció és a `results_hw/` csomag. A csomagot nem szabad beküldeni. Egy megállapítása ma is áll: az ütemezés (a várakozó qubitek dekoherenciája) számít, az ütemezés nélküli zajmodell túl optimista.
