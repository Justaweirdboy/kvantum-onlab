# CZ- és időköltségvetés: 12 qubites KM QAOA (cp_seq, r = 3), ring12 / ibm_kingston

Minden szám helyi fordításból és ALAP-ütemezésből jön (FakeKingston kapuidők: cz 68 ns, sx/x 32 ns, rz 0, mérés 2,28 µs). Gépidő, IBM Runtime és hitelesítő adat nem kellett. Részletes adat: `cz_ido.json`; szkriptek: lásd a végén.
A hosszok **méréssel együtt** értendők (az alap 15,96 µs, ez a „kb. 16 µs”), ha nem írom mást. A részletes elemzés a 1013-as példányon fut; a 10 példányon (1013…1032) a CZ-szám minden változatnál ugyanaz (a szerkezet számít, nem a szögek).

## 1. Felbontás (alap: 393 CZ, 15,96 µs, fordítómag 6)

Reprodukció: a 10 mag CZ-száma 393–422, a legjobb 393, az ütemezett idő 15,96 µs. Az alap szektor-egyezése a logikai áramkörrel: 6·10⁻¹⁴.

| Rész | Tiszta CZ (teljes összekötöttség) | Útválasztás többlete (izolált) | Izolált CZ a gyűrűn | Marginális CZ a teljes áramkörben | Marginális idő µs |
|---|---|---|---|---|---|
| W-előkészítés | 16 | 24 | 40 | 40 | 1,33 |
| Költségréteg (3×) | 72 | 171 | 243 | 124 (38+44+42) | 3,85 |
| Keverő (3×) | 72 | 70 | 142 | 229 (69+78+82) | 8,50 |
| Összesen | 160 | 265 | 425 | 393 | 13,68 + 2,28 mérés = 15,96 |

- **A keverő tiszta CZ-száma 72** r = 3-on, ahogy a becslés mondta (3 él × 2 CZ × 4 regiszter × 3 réteg).
- **Útválasztás (SWAP): 393 − 160 = 233 CZ, a teljes 59%-a**, kb. 78 SWAP-egyenértékű. A fennmaradó 160 CZ a „tiszta” számítás.
- A marginális és az izolált szám eltér, mert az útválasztás átviszi az elrendezést a rétegek között (az izolált részek összege 425, a teljes 393). A marginális a prefix-különbség (W, W+C1, W+C1+M1, …, mindegyik a legjobb 10 magból), a keverő rétegei azért drágák, mert a költségréteg után szétszórt qubitekre kell háromszög-keverőt tenni.
- **Egyqubites kapuk:** 882 sx/x és 540 rz (az rz virtuális, 0 ns). A tiszta (teljes összekötöttségű) fordításban 455 sx/x van, tehát az útválasztás az egyqubites kapukat is kb. megduplázza.
- **Qubit-idő költségvetés** (12 × 15,96 = 191,5 qubit-µs):

| Tétel | qubit-µs | Arány |
|---|---|---|
| CZ | 53,4 | 27,9% |
| sx/x | 28,2 | 14,7% |
| mérés | 27,4 | 14,3% |
| üresjárat az első kapu után | 78,0 | 40,7% |
| üresjárat az első kapu előtt (|0⟩-ban, ártalmatlan) | 4,5 | 2,3% |

- **Üresjárat qubitenként** (az első kapu utáni, µs): 51: **7,79** (a legtöbb; a teljes, vezető várakozással együtt 8,58), 58: 7,68, 71: 7,36, 52: 7,13, 74: 6,22, 72/73: 6,11, 53/54: 6,08, 59: 5,98, 55: 5,90, 75: 5,56. Átlag 6,50 µs, azaz a futási idő 41%-a. A gyűrű két végén (51–52, 58–71) a legnagyobb, mert a regiszterhatárokon a SWAP-ok vársorba állítják a qubiteket.

## 2. Változatok

„2q” = CZ (illetve rzz) szám, a projekt protokollja szerint: 10 fordítómag, legkevesebb 2q-kapu, döntetlennél kisebb mélység. Üresjárat = az első kapu utáni, átlag / maximum (qubit). Ideális P(opt): 30 tesztpéldány, (p, m) = (4, 2), r = 3; az alap (és a (b)(c)(d)(e), ugyanaz az unitér): **14,53%**. A 6,25% a véletlen tipp alapvonala.

| Változat | 2q | Hossz µs | Üresjárat µs (átl / max) | Ideális P(opt) fix rámpa | Ideális P(opt) újrahangolt rámpa |
|---|---|---|---|---|---|
| alap | 393 | 15,96 | 6,50 / 7,79 (51) | 14,53% | – |
| (a) út 01-12, projekt elrendezés | 374 | 15,02 | 5,83 / 7,46 (52) | 10,05% | 13,49% |
| (a)+(c) út 01-12, keresett elrendezés | **349** | 15,16 | 6,41 / 7,88 (58) | 10,05% | 13,49% |
| (a)+(c) út 01-20, keresett elrendezés | 349 | 15,75 | 7,14 / 8,61 (52) | 9,81% | 13,22% |
| (b) tört rzz, gyűrű, projekt elr. | 363 rzz | 16,35* | 7,11 / 9,11 (58) | 14,53% | – |
| (a)+(b)+(c) rzz + út 01-12 | **322 rzz** | 15,16* | 6,82 / 7,80 (58) | 10,05% | 13,49% |
| (a)+(b)+(c) rzz + út 01-20 | 321 rzz | 15,40* | 7,04 / 8,47 (52) | 9,81% | 13,22% |
| (c) gyűrű-keverő, keresett elrendezés | 393 | 17,23 | 7,62 / 9,21 (51) | 14,53% | – |
| (d) élszínezéses sorrend | 465 | 20,14 | 9,15 / 11,09 (53) | 14,53% | – |
| (e) opt_level=2 | 393 | 15,96 | 6,49 / 7,76 (51) | 14,53% | – |

\* az rzz időtartama **ismeretlen**; a számítás feltevése 68 ns (= CZ). Ez az egész rzz-sor hosszára és üresjáratára érvényes.
Az újrahangolt rámpa: az út-keverőre a projekt eljárásával (10 válogatási példány, rács, r = 3) újraválasztva (dg, db) = (1,55; 0,365) (01-12), (1,61; 0,365) (01-20); a gyűrűé marad (2,01; 0,235). A teljes, qubitenkénti üresjárat és a Pareto-adatok a JSON-ban vannak.

**(a) Nyitott út-XY keverő.** Regiszterenként 2 él. Más unitér az egy-gerjesztéses szektorban, ezért az ideális P(opt) is más.
- 6 lehetséges út-változatot néztem (élpár és sorrend). Csak az, amelyik az (0,1) élt teszi először, versenyképes: 01-12 és 01-20. A másik négy 5,6–6,8% fix rámpával.
- **Fix rámpával a P(opt) 14,53%-ról 10,05%-ra (01-12), ill. 9,81%-ra (01-20) esik** (példányonként 6,9–13,1%). Újrahangolt rámpával 13,49%, ill. 13,22%.
- **A fordítási nyereség:** 393 → 374 CZ a projekt elrendezésén, 349 CZ keresett elrendezéssel (−44, −11%). Az ideális P(opt) viszont lefelé megy, ezért a nyereség nem ingyen van.

**(b) Tört szögű RZZ.**
- **A FakeKingston targetjében nincs `rzz`** (művelethalmaz: cz, delay, id, measure, rz, sx, x, reset, if_else). A natív frakcionális kapu csak kézzel módosított targettel megy.
- A Qiskit 2.6.1 engedi: `Target.add_instruction(RZZGate(Parameter), angle_bounds=[(0, π/2)])`. A fordító ezzel a 12 qubites ring-targeten minden kétqubites kaput rzz-ként ad ki, a szögek a [0, π/2] sávban vannak, és a szektor-egyezés 3·10⁻¹⁴ (a 10 példányon CZ→rzz azonos).
- **Hány rzz marad:** 393 CZ → 363 rzz (−30, −7,6%). Csak a költségréteg tiszta ára feleződik (72 → 36), az útválasztás ára (SWAP = 3 kétqubites kapu) változatlan, ezért ilyen kicsi a nyereség. Úttal és keresett elrendezéssel 322, ill. 321.
- **Idő és hiba ismeretlen.** A FakeKingston adatában nincs rzz-időtartam és -hiba, és a valódi Kingston-nal sem kérdeztem le. A feltevéses 68 ns-mal az idő nem javul (16,35 µs a 15,96 helyett), az ok nem vizsgált (valószínűleg az rzz-alapú bázisváltások egyqubites kapui). Az időnyereség tehát **ismeretlen**, a darabszám-nyereség ismert. Az rzz hibája: ismeretlen.

**(c) Elrendezés.**
- **A `choose_layout` választása a gyűrű-keverőhöz gyakorlatilag optimális.** 700 lépéses lehűtés 10 független indításból (3 magos átlag): legjobb 400,7 CZ, a projekt elrendezése 404,7; a 10 magos legjobb mind a kettőre 393. A kézi szerkezetek rosszabbak (regiszter-blokkok 401–423, csatorna-blokkok 439–447). **Megtakarítható SWAP a gyűrű-keverőnél: 0 (a különbség ≤ 1%, a magzaj mérete).**
- **Az erős (azonos csatornán interferáló) qubitek szomszédosság-igénye** a K4+K4 költséggráf miatt nem teljesíthető egy 12-gyűrűn; a K4×K3 „rook-gráf” szerkezet (4 regiszter × 3 csatorna) nem ágyazható kevés SWAP-pal. Ezért marad az útválasztás 59%-os részesedése.
- **Az út-keverő nyer az elrendezésből:** 374 → 349 (−25 CZ, kb. 8 SWAP), az elrendezés ott regiszterenként háromtagú gyűrűszeleteket ad.
- **Más gyűrű:** mind a 16 használható gyűrű azonos topológiájú, a CZ-szám mind 393, az idő 15,96–16,70 µs. A projekt gyűrűje a kalibrációs kapuhiba-szorzat szerint a **16-ból az 1.** (0,3655; a 2. 0,3641). Nincs ok a gyűrű cseréjére. Nem rácsgyűrű 12 qubites tartományt (elágazásos) nem vizsgáltam.

**(d) Költségréteg kapusorrendje.**
- Élszínezéses sorrend (K4 három párosítása, párhuzamos kapuk): **393 → 465 CZ, 15,96 → 20,14 µs, tehát rosszabb.** Hardver-távolság szerinti és rétegezett sorrendek: 427–444 CZ. 48 véletlen sorrend: 397–459 CZ, 16,4–22,5 µs. Az alap (a rendezett éllista) a legjobb.
- A Qiskit SABRE-routere a kommutáló kapuk sorrendjére érzékeny, de a rendezett éllista kedvez neki; a „kisebb mélység” logikai szinten nem hoz időt a fordítás után. **Időnyereség: nincs (≤ 0).** Hardver-tudatos ütemezés (SWAP-hálózat, `Commuting2qGateRouter`) kézi munka, itt nem készült el.

**(e) Fordítási szintek.**
- `optimization_level` 0 / 1 / 2 / 3: 567 / 522 / 393 / 393 CZ (a 2-es és a 3-as itt azonos); az alap már a 3-as.
- 100 fordítómag a 10 helyett: 393 → 387 CZ (az idő 15,76 µs), út-keverővel és keresett elrendezéssel 349 → 346.
- **`approximation_degree` < 1 elutasítva:** 0,9999: 359 CZ; 0,999: 331; 0,99: 195; 0,95: 72, de a szektor-eltérés 0,18 / 0,26 / 0,73 / 1,5, tehát messze a 10⁻⁶ fölött. A 0,99999…0,9999999 is 369 CZ és 0,18 eltérés. Elfogadott: csak az 1,0 (alap), eltérés 6·10⁻¹⁴.
- Extra: a projekt `cp_exact` vonalas keverője itt nem segít (403–439 CZ, 19–21 µs), és más unitér.

**A hossz magfüggése.** 50 fordítómagon az alap ideje 15,3–19,3 µs, 387–431 CZ. A legkevesebb CZ-ú és a legrövidebb mag nem ugyanaz (alap: 387 CZ / 15,76 µs vs 402 CZ / 15,30 µs). A legrövidebb magok: út 01-12 keresett elrendezéssel 354 / 14,58 µs, rzz + út 01-20 323 / 14,13 µs.

## 3. Becsült hatás (BECSLÉS, nem jóslat)

**Horgony:** 4. futás, 393 CZ, 16 µs: érvényes 38,6%, utószűrt P(opt) 13,5%, nyers 5,21%; a padló (összekevert sztring) 1,98%.
`érvényes = padló + (38,6% − padló)·exp(−ΔL)`, három modell a ΔL-re (a CZ és az idő hatása a mért adatokból nem választható szét, ezért tartomány):
- **M1, csak CZ:** ΔL = b·ΔCZ, b = 0,285% (0,25–0,29%).
- **M2, időarányos:** ΔL = L₀·ΔT/T₀, L₀ = 0,72 (a W-ról a teljes áramkörre), T₀ = 15,96 µs.
- **M3, erős időtag:** ΔL = k·ΔT, k = 0,062/µs (0,076-ig), a 4. futás széthúzott áramköreiből (38,6 → 17,4 → 7,7%). Felső becslés: a hozzáadott idő ott minden qubiten üresjárat.
- A nyers P(opt) = érvényes × ρ × ideális P(opt), ρ = 0,93 (13,5/14,53 az alapnál; felső korlát ρ = 1). Az út-változat romlását az ideális P(opt) arányával visszük át, ez durva feltevés.
- Az rzz-nél a kapuhiba ismeretlen: a számolás az rzz-t CZ-egyenértékű kapunak veszi (csak a darabszámot követi), az időt a feltevéses 68 ns-mal.

Ahhoz, hogy az érvényes arány elérje a **46%-ot**, ΔL = −0,18 kell: M1 szerint kb. **−65 CZ** (63–74), M2 szerint **−4,1 µs**, M3 szerint **−3,0 µs** (−2,4).

| Változat | Érvényes M1 / M2 / M3 (%) | Nyers P(opt) M1 / M2 / M3 (%) fix rámpa | Nyers újrahangolt rámpa | Kell érvényes, hogy a nyers > 6,25% |
|---|---|---|---|---|
| alap (mért: 38,6 / – / 5,21) | 38,6 | 5,21 | – | 46% |
| (a) út 01-12, projekt elr. | 40,6 / 40,2 / 40,8 | 3,79 / 3,75 / 3,81 | 5,09 / 5,04 / 5,11 | 67% (újrahangolt: 50%) |
| (a)+(c) út 01-12, keresett | 43,5 / 39,9 / 40,5 | 4,06 / 3,73 / 3,78 | 5,45 / 5,01 / 5,07 | 67% (50%) |
| (a)+(c) út 01-20, keresett | 43,5 / 38,9 / 39,1 | 3,97 / 3,55 / 3,56 | 5,34 / 4,78 / 4,80 | 69% (51%) |
| (b) rzz, gyűrű | 41,9 / 38,0 / 37,7 | 5,65 / 5,12 / 5,09 | – | 46% |
| (a)+(b)+(c) rzz + út 01-12 | **46,8** / 40,0 / 40,5 | 4,37 / 3,73 / 3,78 | **5,87** / 5,01 / 5,07 | 67% (50%) |
| (a)+(b)+(c) rzz + út 01-20 | **46,9** / 39,5 / 39,9 | 4,28 / 3,60 / 3,64 | 5,76 / 4,85 / 4,90 | 69% (51%) |
| (c) gyűrű, keresett | 38,6 / 36,6 / 35,8 | 5,21 / 4,93 / 4,83 | – | 46% |
| (d) élszínezés | 31,8 / 32,3 / 30,2 | 4,29 / 4,36 / 4,08 | – | 46% |
| (e) opt_level=2 | 38,6 | 5,21 | – | 46% |

**Értékelés.**
- **A 46%-os érvényes arányt csak az (a)+(b)+(c) kombináció éri el, és csak az M1 (csak CZ) szerint, az rzz CZ-egyenértékű hibájának feltevésével** (46,8–46,9%; a teljes tartomány 39,5–47,1%). Az időarányos modelleknél (M2, M3) egyik változat sem közelíti meg: az idő a legjobb esetben is csak 15,96 → 14,8–15,4 µs.
- **A nyers P(opt) egyik modellben sem megy a 6,25% fölé.** A legjobb becslés 5,87% (rzz + út 01-12, újrahangolt rámpa, M1), a mért alap 5,21%. Az út-változat 4–5 pontot veszít az ideális P(opt)-on, ami ellensúlyozza a CZ-nyereséget.
- **A gyűrű-keverős fordítás kimerült:** az elrendezés, a kapusorrend és az optimalizációs szint nem javít (a (c), (d), (e) sorok az alappal azonosak vagy rosszabbak); a maradék nyereség 387 CZ a több magtól.

**Ajánlás a következő QPU-futáshoz.**
1. **Az (a)+(c) út 01-12 keresett elrendezéssel és újrahangolt rámpával (349 CZ, 15,16 µs)**, ha futtatunk valamit. Nem a P(opt)-ért (becsült nyers 5,0–5,5%, az alappal azonos zajon belül), hanem mert tiszta próba a CZ-szám és az idő szétválasztására: −44 CZ, de csak −0,8 µs. M1 43,5%-ot, M2 és M3 kb. 40%-ot jósol, a különbség (kb. 3,5 pont) 10 példányon × 2048 mintával kimutatható (a mintavételi szórás kb. 0,4 pont).
2. **A rzz-változatot (322 rzz) csak akkor**, ha előbb ismert az rzz hibája és időtartama a tényleges Kingstonon. A becslés ennek hiányában feltevésekre épül, és a 46%-ot is csak M1-gyel éri el.
3. **A gyűrű-keverős alapot nem érdemes újra futtatni** más fordítással; az nem javul.

## Korlátok
- A részletes elemzés egy példányon (1013), egy kalibráción (FakeKingston) készült; 10 példányon a CZ-szám azonos, a futásidő 15,93–15,99 µs.
- Az ALAP-idő a FakeKingston kapuidői szerinti ütemezés mérés nélkül és méréssel, DD nélkül; nem a tényleges gépi idő (például a futtatási késleltetést és a gép nem-ideális ütemezését nem tartalmazza).
- Az rzz: a FakeKingstonban nincs; a valódi Kingston `use_fractional_gates` támogatását nem ellenőriztem (hálózati hívás tilos). Az rzz hibája és időtartama ismeretlen.
- A hatásbecslés három, nem azonosítható modell burkolója egyetlen hardveres horgonyon (4. futás); a 4. futás egyszerű modelljei kapuszám-alapon már egyszer megbuktak (M3-ítélet), ezért a becslés bizonytalansága nagyobb, mint a megadott sávok. A ρ-skálázás az út-változatra durva.
- A keresett elrendezések az 1013-as példányon, 3 magos átlagra lettek optimalizálva; a 10 példányon azonos CZ-számot adtak, de a magválasztás zaja (±1–2%) benne van.
- Az (a) pontban az újrahangolt rámpa a válogatási példányokon lett választva, a P(opt) a 30 tesztpéldányon van.
- Nem vizsgáltam: 12 qubites, nem gyűrű alakú tartományt, SWAP-hálózatos kézi költségréteg-fordítást, dinamikus szétválasztást.

## Szkriptek (ebben a mappában)
`common.py` (közös beállítás, a projektfájlokat csak olvassa), `cz_lib.py` (áramkörök, fordítás, ütemezés, szektor-ellenőrzés), `decomp.py` (1. felbontás), `a_popt.py` ((a) ideális P(opt)), `layout_search.py` ((c) keresés), `variants.py`, `variants2.py`, `variants3.py` (2. változatok), `rings.py` (más gyűrűk), `estimate.py` (3. modell), `assemble.py` (összefésülés a `cz_ido.json`-ba). Nyers kimenetek: `decomp.json`, `a_popt.json`, `layout_search_raw.json`, `variants*.json`, `rings_alap.json`.
