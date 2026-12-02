# Önlab-készültség (Fable-ügynök, 2026-11-29; csak olvasás)

Ez egy ügynök jelentése, nem ellenőrzött végeredmény. A szülő session menti ide.

**Fő megállapítás:** a kutatási anyag bőven elég, a leadandó viszont nem létezik. A projektben nincs `.tex`, `.bib`, `.pptx`, README és git-tár. A három HTML-oldal és az `ALLAPOT.md` 11-25-én állt meg, a két hullám eredményei egyikben sincsenek benne.

## 1. Hiánylista

| # | Prio | Mi hiányzik | Hol látszik | Munka | Ki kell hozzá |
|---|---|---|---|---|---|
| 1 | Kötelező | A beszámoló TMIT-sablonnal. A sablon fő fájlja (`template.tex`) nincs a Downloadsban, csak az `onlabmacros.tex`. | `ALLAPOT.md:737`; `onlabmacros.tex:71` | 2–3 nap | A vázlat megírható nélküle. A terjedelem és a hangsúly az ő és a konzulens döntése. |
| 2 | Kötelező | Fejlécadatok: idei témacím, feladatszöveg, tanév/félév, szakirány. | `onlabmacros.tex:15–55`; a tavalyi feladatszöveg: `bli_onlab.txt:12–21` | 10 perc | Hallgató, konzulens |
| 3 | Kötelező | „Ki mit csinált”: a saját munka leírása még helykitöltő. Az AI-használat közlésének módja is nyitott. | `ALLAPOT.md:17`; `onlab_oldal.html:159` | 1 óra | Csak a hallgató; a közlés módjáról a konzulens |
| 4 | Kötelező | 1.3 fejezet: állapot a félév elején (a tavalyi gráfszínezés → D2D). A projektben nincs róla szöveg. | minta: `bli_onlab.txt:282–290` | 1 óra | Hallgató |
| 5 | Kötelező | Csatlakozó dokumentumok: nyilvános kódtár vagy link. A `privat_beszelgetesek.md`-nek ki kell maradnia. | tavaly 3 nyilvános link: `bli_onlab.txt:511–522`; `ALLAPOT.md:737` | 0,5 nap | Fiók és nyilvánosság: hallgató |
| 6 | Kötelező (feltevés) | Prezentáció. Tavaly 17 dia volt. | `BLI_MSC1_Onlab.pptx` | 1 nap | A vázlat megírható; előad a hallgató |
| 7 | Erősen ajánlott | Az 1–2. hullám beemelése az ALLAPOT-ba és az oldalakba, vagy legalább a beszámolóba. | `hullam1/OSSZEFOGLALO.md`, `hullam2/OSSZEFOGLALO.md` | 0,5–1 nap | Megírható; a válogatás az övé |
| 8 | Erősen ajánlott | Híd a kiinduló cikkhez: a cikk kvantált kis példányain KM, büntetőtagos és tabu egy táblázatban. Ha nem készül el, a korlát kimondása elég. | `ALLAPOT.md:736`; review F-10 | 1 nap szimuláció | Futtatható nélküle; a szükségességről a konzulens dönt |
| 9 | Erősen ajánlott | Az elavult mondatok javítása (4. szakasz) és a magyarázó oldal „új/régi módszer” szóhasználata. | `qaoa_magyarazo.html:306–308, 319, 363, 430` | 1–2 óra | Megoldható nélküle |
| 10 | Erősen ajánlott | Válaszvázlat a 9 várható védési kérdésre. A one-hot kontra 2 qubites kódolás kérdésére nincs mérés. | `kritikai_review_20261124.md:357–367` | 2 óra | Hallgató |
| 11 | Opcionális | Q1 QPU-job. A beszámolóhoz nem kell, és a maradék kb. 250 s-ból fogyaszt. | `hullam2/aer_ablacio/q1/terv_q1.md`; `ALLAPOT.md:742` | – | Hallgató |
| 12 | Opcionális, dátumos | EuroHPC-pályázat: a határidő 2026-12-01, 10:00 CET, utána havonta. | `ALLAPOT.md:738` | – | Konzulens |
| 13 | Opcionális | Hiányzó hivatkozások: Wallman–Emerson, Bonet-Monroig, Hen–Spedalieri. Lei évszáma, a Sachdeva-összegzés. | `onlab_irodalom.html:379, 413` | 1 óra | Megoldható nélküle |

**Feltevések, nem ellenőrizhetők:**
- **Határidő:** ismeretlen.
- **Terjedelem:** a tavalyi 12 oldal, kb. 5000 szó.
- **Prezentáció:** hogy kötelező-e, és mennyi idő jut rá.
- **Feladatszöveg:** hogy az idei azonos-e a tavalyival.
- **Tanév:** 2026/27. I. félév.

## 2. Review-tételek

| Tétel | Állapot | Bizonyíték |
|---|---|---|
| K-1 | javítva | `ALLAPOT.md:50–51`; 7. futás `:619–666`; `onlab_oldal.html:143` |
| F-1 | javítva | `ALLAPOT.md:148–151, 721–723`; `onlab_oldal.html:134` |
| F-2 | javítva | `ALLAPOT.md:50, 600` |
| F-3 | javítva | `ALLAPOT.md:26`; `qaoa_magyarazo.html:362` |
| F-4 | részben | Példányok közti SE csak a 6–7. futásnál van (`:611, 655`); az 1–2. futás táblái binomiális hibát adnak (`:328`). |
| F-5 | javítva | `ALLAPOT.md:61–63, 678, 692–696`; `onlab_oldal.html:721, 816` |
| F-6 | javítva | `ALLAPOT.md:26` |
| F-7 | javítva | `ALLAPOT.md:43–46, 521` |
| F-8 | részben | A „[László tölti ki]” helykitöltő maradt (`ALLAPOT.md:17`, `onlab_oldal.html:159`). |
| F-9 | javítva | Az „első hardveres adat” mondat törölve. |
| F-10 | részben | Zhou, Farhi és Streif bekerült. **A híd nyitott** (`ALLAPOT.md:736`). |
| F-11 | részben | Nyitott: a magyarázó „új/régi módszer” szóhasználata (`:306–308, 319, 430`); „azóta még öt futás” hat helyett (`:363`); `onlab_irodalom.html:301` „Hátravan: warm-start XY-keverő”. |
| Kisebb | nagyrészt javítva | Nyitott: Lei 2026 (`onlab_irodalom.html:379`), Sachdeva (`:413`), küszöb 0,73% kontra 0,7% (`hw_alternativak.md:154`). |

## 3. Fejezetterv (a tavalyi szerkezet szerint)

- **Fejléc:** cím, feladat, tanév, konzulens.
- **1.1 Bevezető:** a D2D csatornakiosztás és a Nemkin és mtsai-cikk D-Wave-es problémája. Ide kerül, hogy erre a kérdésre a munka nem ad választ (`ALLAPOT.md:27, 96–113`).
- **1.2 Elmélet:** QUBO és one-hot felírás, büntetőtagos és kényszermegőrző QAOA (XY-keverő, W-kezdés), a lineáris rámpa és az INTERP, a Heron és az ibm_kingston.
- **1.3 Állapot a félév elején:** a tavalyi gráfszínezési munka. Új szöveg kell.
- **2. Módszertan:** példánygenerátor, szűrő, kiválasztó és teszthalmaz; az előjelhiba és a v3; alapvonalak, zajos szimuláció, előre rögzített jóslatok; AI-agentek használata.
- **3. Eredmények:** ideális táblák és skálázás; zajos szimuláció; a hét kingstoni futás egy táblában; IonQ röviden; a hullámokból a TTS-tábla, a regiszterjavítás a 12,5%-os klasszikus társával és a felírási hatás; korlátok.
- **3.1 Összefoglalás:** a Hozzájárulás öt pontja és a következő lépések.
- **4.1 Irodalom:** az `onlab_irodalom.html` szűkítve.
- **4.2 Csatlakozó dokumentumok:** kódtár, nyers adatok, jóslat-hash-ek.

## 4. Ellentmondások, elavult állítások

1. `ALLAPOT.md:15` szerint a méretromlás okát nem vizsgálta. A `hullam1/OSSZEFOGLALO.md:78–94` megvizsgálta: nagyrészt entrópikus.
2. Twirling: `ALLAPOT.md:431` és `:525` hipotézisei; a hullam1 elveti a koherens XY-t; a hullam2 szerint a maradék az explicit impulzusokból jön.
3. `hullam1:34` (a maradék nem függ a T1-től) kontra `hullam2:157` (a T1 az egyik fő tag); a hullam2 jelzi.
4. Út-keverő: a hullam1 szerint kb. 3,5 pont; a hullam2 szerint 2,1 pont, és a Q3 feltétele nem teljesül.
5. Q1: a hullam2 összefoglaló szerint nem beküldhető; utána létrejött a `q1/terv_q1.md`.
6. `ALLAPOT.md:581`: a „hiányzó fizika” terv; a hullam2 5. szakasza elkészítette.
7. `ALLAPOT.md:736`: a tabu és a domain-wall teendőként szerepel, de a hullam1/2 már mérte, csak nem a cikk példányain.
8. CZ-szám: 393 kontra 396 (`hullam2`, IWS: 4 fordítómag a 10 helyett).
9. `ALLAPOT.md:298` és `:372`: elavult kereszthivatkozás, illetve jövő idő egy lefutott futásra.
10. DD: `ALLAPOT.md:248` szerint a régi zajos szimulációban nincs hatása, az új modellben 2,6–2,9 pontot ront. Két különböző modell.

**Megjegyzés:** a gyökérbeli `runB.log` egy elgépelt parancs hibaüzenete.
