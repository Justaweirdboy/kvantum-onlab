# Önlab: teendők és továbblépési irányok (2026-11-29)

Négy független Fable-elemzés és egy leltár szintézise. A nyers jelentések az `iranyok_20261129/` mappában vannak. Ezek ügynöki elemzések: a saját számolásaikat nem ellenőriztem, jelölve vannak.

## Sürgős

- **EuroHPC Quantum Access Pilot: határidő 2026-12-01, 10:00 CET.** Csak a konzulenssel mint pályázóval adható be, és csak akkor érdemes, ha a szakdolgozathoz gépidő kell. Utána havonta van újabb határidő.

## A munkaterv szerint (`Downloads/Önálló labor munkaterv – QUBO QAOA gráfszínezés (2).pdf`)

**Ütemezés:**
- **12–13. oktatási hét:** írásbeli beszámoló a konzulensnek, a visszajelzés után javítás, majd a végleges változat. Mellé a szóbeli prezentáció vázlata.
- **14. hét:** gyakorló előadás a konzulensnek, és szóbeli beszámoló a tárgyfelelősnek.
- **[Becslés, nem ellenőrzött]** Ha a szorgalmi időszak 2026-09-07-én kezdődött, a 13. hét 11-30 és 12-04 közé, a 14. hét 12-07 és 12-11 közé esik. Az első változatnak tehát ezen a héten kellene a konzulenshez jutnia.

**A munkaterv fázisai és teljesülésük:**

| Fázis | Állapot |
|---|---|
| Irodalom: a Nemkin és mtsai-cikk, XY-keverő, QAOA-ansatz | kész (`onlab_irodalom.html`) |
| A modell interferenciagráf-színezésként; a cikk tesztpéldányainak reprodukálása | a modell kész. A cikk példányai részben megvannak (`ideas_science/exp5_precision`). A teljes reprodukció a híd-sessionben fut. |
| Klasszikus referencia: mohó/DSatur, ILP | **kész.** A mohó, az 1-opt, az SA és a tabu mellett az ILP (HiGHS) és a súlyozott DSatur is: `d2d_qaoa/tovabb/nehezseg_koltseg/`. |
| A büntetőtagos QUBO/QAOA referenciaváltozat | kész |
| KM QAOA: W-kezdés, XY-keverő, validálás Aeren | kész |
| Szimulátor: hangolás, qubit-, mélység- és CZ-összevetés | kész (36 qubitig ideálisan) |
| Valódi IBM-hardver; összevetés a szimulátorral, a büntetőtagossal és **a cikk D-Wave-es eredményeivel** | **kész.** 15 kingstoni futás (a 8–15.: Q1, Q2, a négy 8 qubites futás, a teljes modell és a 8 qubites teljes–lecsupaszított összevetés). A D-Wave-összevető tábla: `d2d_qaoa/hid_cikk/hid_cikk.md`, 9. rész. |
| Írásbeli beszámoló, prezentáció | a vázlat készül (`beszamolo/`) |

## Mi kell még az önlabhoz

| Prio | Tétel | Állapot | Ki kell hozzá |
|---|---|---|---|
| kötelező | Beszámoló, TMIT-sablonnal (`onlabmacros.tex`), **legfeljebb 10 oldal** | **Az első teljes változat kész** (`beszamolo/beszamolo.tex`, kb. 22 oldal), **10 oldalra kell vágni**. A rövidítési terv (fejezetenkénti keret, összesen 9,8 oldal) a `beszamolo/TODO.md` elején van; a vágás szünetel, amíg a kísérletek tartanak. Helyőrző már csak a híd és az ILP helyén van. Fordítatlan, mert a gépen nincs LaTeX. | László: fordítás (Overleaf vagy helyi LaTeX), és elküldés a konzulensnek |
| kötelező | Fejléc: feladatszöveg, témacím, félév, tantárgykód | **megvan a munkatervben**, továbbítva a beszámoló-sessionnek | – |
| kötelező | Szóbeli prezentáció és gyakorló előadás (14. hét) | a diavázlatot kértem a beszámoló-sessiontől | Előad László |
| kötelező | Összevetés a cikk D-Wave-es eredményeivel (a munkaterv 11. hete) | **kész** (`d2d_qaoa/hid_cikk/hid_cikk.md`, 9. rész, 13 sor oldalszámmal) | – |
| kötelező | „Ki mit csinált”, és az AI-használat közlése | helykitöltő (`d2d_qaoa/ALLAPOT.md` 17. sor) | László, a módjáról a konzulens |
| kötelező | 1.3 fejezet: állapot a félév elején | nincs szöveg | László |
| kötelező | Csatlakozó dokumentumok: nyilvános kódtár | a leltár kész (`iranyok_20261129/20261129_repo_leltar.md`); git és publikálás nincs | László dönt |
| erősen ajánlott | Az 1–2. hullám az ALLAPOT-ban és az oldalakon | **kész, 11-29** | – |
| erősen ajánlott | Elavult mondatok, a magyarázó szóhasználata | **kész, 11-29** | A „Régi/Új” szakaszcímkék László döntése |
| erősen ajánlott | Híd a kiinduló cikkhez (review F-10) | fut: `d2d_qaoa/hid_cikk/`, külön session | – |
| erősen ajánlott | Válaszvázlat a 9 várható védési kérdésre (`kritikai_review_20261124.md` 357–367) | nincs | Megírható, László átnézi |
| opcionális | Q1 QPU-job | **lefutott 2026-11-29-én** (8. futás, 30 s, maradt 220 s): `d2d_qaoa/hullam2/aer_ablacio/q1/Q1_EREDMENY.md` | – |
| opcionális | Q2 QPU-jobok (twirl: impulzus vagy idő, Runtime-twirl, szivárgás) | **lefutott 2026-11-29-én** (9. futás, 3 job, 25 s, maradt 195 s): `d2d_qaoa/hullam2/aer_ablacio/q2/Q2_EREDMENY.md`. Az explicit twirl többletének kb. ¾-e időtartam; a Runtime-twirl −16 pontot veszít, többet minden kliensoldali változatnál. | – |
| opcionális | 8 qubites kódolás a hardveren (6,25% fölé?) | **lefutott 2026-11-29-én** (10. futás, 18 s, maradt 177 s): `d2d_qaoa/tovabb/kodolas_8q/HARDVER_EREDMENY.md`. A 3 példány átlagában a nyers P(opt) 7,25% [7,05; 7,44], ez az első átlag a 6,25% fölött. A 12 qubites KM ugyanott 4,90%. Az 1019-es példány 4,87%-kal az alapvonal alatt maradt. **[Utólag, a 11. futás, 37 s, maradt 140 s: 86 új példányon 6,06% [5,75; 6,37], NEM DÖNTHETŐ, tehát a 7,25% nem általánosít. A 8 vs. 12 qubites előny (+2,0 pont, 79/86 példányon) robusztus. Részletek: `HARDVER_EREDMENY_8q2.md`.]** | – |
| opcionális | KM vs büntetőtagos ugyanabban a 8 qubites bináris kódban (8q3) | **lefutott 2026-11-29-én** (12. futás, 34 s, **maradt 106 s, 12-16-ig ennyi**): `d2d_qaoa/tovabb/kodolas_8q/HARDVER_EREDMENY_8q3.md`. A KM a bináris kódban is jobb: +1,72 pont [1,02; 2,42], 58/86 példányon, kb. 1,3× (one-hot kódon 3,2–5,9× volt). A b8 r = 6 nyertese a rács szélén van. | – |
| opcionális | A büntetőtagos mélységskálája a KM ellen (8q4) | **lefutott 2026-11-29-én** (13. futás, 26 s, **maradt 80 s, 12-16-ig ennyi**): `d2d_qaoa/tovabb/kodolas_8q/HARDVER_EREDMENY_8q4.md`. A KM a b8 minden mélységénél jobb (r = 6/8/10: +1,66 / +1,50 / +1,80 pont, Holm). A b8 profilja lapos, r = 8-on 5,43%. A 8q3 „rács széle” korlátja lezárva. | – |
| opcionális | Zajmodell-diagnózis és vak holdout a 8q4-re (0 s) | **kész 11-30** (`d2d_qaoa/tovabb/zajmodell_8q/zajmodell_8q.md`). Az M1 a relatív állításokat (KM−büntetőtagos Δ, a mélységprofil alakja) a futás előtt rögzített jóslattal átlagosan 0,1 ponton belül adja (legfeljebb 0,18), a nyers szintet viszont a sűrű kódokon kb. 14%-kal túlbecsüli. Az M1+ (kalibrált T1, erősebb CZ) a szintet javítja (MAE 0,84 → 0,50), a mélységfüggést rontja. A kódonkénti empirikus szorzó működött a legjobban (MAE 0,19); ez a holdout csak eljárásilag vak, időben a 13. futás adatai után rögzült. | – |
| opcionális | Kiolvasási hiba korrekciója a meglévő adatokon (0 s) | **kész 11-30** (`d2d_qaoa/tovabb/mitigacio/mitigacio.md`). Egyetlen előre rögzített döntést sem változtat meg. A korrekció a 8 qubites karokat ×1,08–1,09-szel, a 12 qubitest ×1,16-tal emeli. A c8 (8q2) 6,06%-ról 6,61%-ra [6,26; 6,96] nő, de ez csak leíró és pengeélen van (a SPAM-replikációk 58%-ában). A KM–büntetőtagos különbségek változatlanok. | – |
| opcionális | CZ-gazdaságosság (utólagos, 0 s) | **kész 11-30** (`d2d_qaoa/tovabb/kodolas_8q/cz_gazdasagossag.md`): túlélés ≈ 0,64 · 0,9989^CZ a 8 qubites karokon. A KM hasonló ideális P(opt)-ot kb. kétharmadnyi CZ-vel ér el, ezért nyer; a módszer és a CZ-szám hatása itt nem választható szét. | – |
| — | Iránylista a 9–13. futás után | `reports/iranyok_20261130/iranyok.md` | – |
| opcionális | A cikk teljes modellje (hagyományos felhasználókkal): KM vs büntetőtagos (0 s) | **szimuláció kész 11-30** (`d2d_qaoa/tovabb/teljes_modell/teljes_modell.md`, előre rögzített). A KM előnye a teljes modellen **kisebb**: a mértani arányok aránya binárisan 0,66–0,74, one-hot kódolásban 0,88. Bináris kódolásban ez nagyrészt kombinatorikus (a felhasználói qubitnek nincs érvénytelen kódszava); one-hot kódolásban a hátrány megmarad. Zajjal (M1) a 12 qubites teljes modellen, kb. 850 CZ-nél a 30 tesztpéldányon a két kar egyforma, kb. 1,1%. **A gépi futás lefutott** (14. kingstoni futás, 2026-11-30 14:38, job `dc6nopeq4uuc73abt9b0`, 34 s, maradt 46 s; a beküldés a felhasználó döntésére történt, a NO-GO kimenetében tévedtünk). [14. futás, 2026-11-30: az előre rögzített ítélet: a büntetőtagos jobb, Δ = KM − büntetőtagos = −0,43 pont [−0,61; −0,25], p = 7,6·10⁻⁶ (nyers P(opt): KM 0,74%, büntetőtagos 1,17%, 0,63×). Hatókör: A KM gépi előnyét a lecsupaszított (csak párokból álló) modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A modell, a méret és a mélység hatása nem választható szét. Részletek: `d2d_qaoa/tovabb/teljes_modell/HARDVER_EREDMENY_tm1.md`] [2026-11-30, utólag, 0 s-os utóelemzések: hibaminta: a KM a pár-regisztereken veszít többet; a cikk generátorával az ideális kép ugyanaz; egy sekélyebb KM becslés szerint sem érte volna utol. Fájlok: `teljes_modell/hibaminta_tm1/`, `teljes_modell/cikkhu_es_melyseg.md`.] [2026-12-01, 0 s: olcsóbb keverő nem segít (a keverő a 840 CZ-ből csak 48, a drága rész az útvonalazás); a 8 qubites gépi kísérlet kapuja NO-GO (erő 63%). Fájlok: `olcso_kevero/`, `teljes_modell/tm2_kapu.md`.] [15. futás, 2026-12-01: a 8 qubites gépi kísérlet két jobbal lefutott (új fiókon, 40 s): a felhasználók hatása a KM-előnyre nem kimutatható (I = +0,89 pont [−0,16; +1,94]); L(4)-en KM +1,29, T(2,3)-on KM +0,39 pont. `teljes_modell/HARDVER_EREDMENY_tm2b.md`] | – |
| erősen ajánlott | Híd: D-Wave-összevető tábla, párosított CI | **kész** (`d2d_qaoa/hid_cikk/hid_cikk.md`, 3. és 9. rész) | – |
| erősen ajánlott | ILP, mohó, DSatur mérce | **kész** (`d2d_qaoa/tovabb/nehezseg_koltseg/`): a mohó és a DSatur p ≥ 10-től sehol sem optimális, a mérce a tabu/SA és az ILP | – |
| opcionális | Átlagtér-QAOA, korrelációs rend | **kész** (`d2d_qaoa/tovabb/atlagter_korrelacio/`) | – |
| opcionális | Hiányzó hivatkozások: Wallman–Emerson, Bonet-Monroig, Hen–Spedalieri; Lei évszáma, Sachdeva | nyitott | Megoldható, forrásellenőrzéssel |

**Ami még nem ellenőrizhető:**
- a pontos dátumok (lásd a becslést fent);
- a terjedelem (tavaly kb. 12 oldal).

## A legerősebb védhető állítás

- Egy 12 qubites D2D-családon a rögzített rámpájú KM QAOA nyers P(opt)-ban ideálisan 2,3–5,6-szor jobb a neki kedvezően hangolt büntetőtagos QAOA-nál.
- Az ibm_kingstonon r = 3-on 15/15 új példányon jobb.
- Ez a QAOA-n belüli felírási és hangolási különbség, nem kvantumelőny. Utószűrve közös hangolással 0,9–1,4×.

A tisztességes negatív eredmény javasolt megfogalmazása (algoritmus-elemzés, a w* saját számolás):

> „Ezen a D2D-családon (3 állapot, 12–36 qubit) a kényszermegőrző lineáris rámpás QAOA a büntetőtagos QAOA-nál nyersen jobb, de:
> - semmilyen vizsgált egységben (lövés, kiértékelés, idő) nem előzi meg az 1-optot és az SA-t;
> - az aránya a mérettel romlik;
> - a három megvizsgált mentési kísérlet (IWS, MCMC-javaslat, javítás) előnye klasszikusan is elérhető;
> - lövésenkénti előny csak kb. 35 kiértékelésnél olcsóbb lövéssel volna, a valódi ár legalább tízszer ennyi.”

## Merre tovább

### Az önlab-határidő előtt (napok, 0 s QPU, ha nincs jelölve)

1. **Híd: együttható-pontosság.** Fut.
   - A korábbi kis kísérlet (`d2d_qaoa/ideas_science/exp5_precision.log`) szerint σ = 0,05-nél a csak-költség felírás 86,5%, a one-hot 39,0%, a domain-wall 53,8% a v2-n.
   - Ez az egyetlen nagy pozitív hatás. Ez felírási, nem kvantumelőny.
2. **Átlagtér-QAOA és korrelációs rend:** miért nincs előny?
   - A szorzatállapotú (átlagtér) QAOA újrahangolva és mélyebben eléri, sőt meghaladja a pontosat. Saját próba, kis minta: p = 10, r = 32-n 23% a pontos r = 12 0,8%-ával szemben.
   - A QAOA-kimenet P(opt)-jának csak kb. 7%-át adja vissza a szorzatmodell, kb. harmadát egy Chow–Liu-fa.
   - Döntő kérdés: a k szorzó, amellyel az átlagtér utoléri a pontosat, nő-e a mérettel.
   - Mellé a fa-EDA mint az IWS hiányzó klasszikus kontrollja.
3. **A valódi nehézség és a költségegység-keret:**
   - ILP (HiGHS) csomópontszám a mérettel. Saját próba: 72 qubiten 10–15 ezer csomópont, és az 1-opt még ott is megtalálja az optimumot.
   - Mellé:
     - a w* lezárása;
     - a Grover-mérce (12 qubit, r = 3: Grover 49%, KM 16%; saját számolás);
     - egy 1 ms-os ütemezési ablak becslése.
   - Ez adja a dolgozat keretmondatát: a feladat a belátható gépméretekig klasszikusan könnyű.
4. **Hardver:** [2026-11-30: elavult; a Q1 és a Q2 lefutott (8. és 9. futás), utána még négy futás; 80 s maradt.]
   - **Q1** (kb. 30–36 s), a H3b ZZ-leolvasással és a 0 s-os szivárgás-olvasattal.
   - Utána a **Q2**: másik gyűrű, más nap, az M1 újraillesztés nélkül, kb. 12 s.
   - Ha a Q1 H2 szerint a többlet csak a Runtime-twirlben van, két kis szivárgás-job (kb. 12 s).

### Szakdolgozat-léptékű

- MPS/χ-skálázás: meddig mintavételezhető klasszikusan az r = 3-as áramkör.
- Az első 18 qubites (p = 6) nehéz példány a hardveren. A várható nyers hozam a 0,27%-os triviális alapvonal alatt van, a haszna a zajmodell méretátvitelének próbája.
- Kényszermegőrző RQAOA (a várakozás alacsony).
- Platformösszevetés: IonQ Research Credits, EuroHPC. Előbb 0 s-ból a meglévő IonQ-lövések súlyszignatúrája.
- One-hot hibadetektálás a nehéz családon, ahol az optimum elutasít, ezért a 12,5%-os klasszikus társ nem áll.

### Nem javasolt

- Több csatorna vagy kisebb érvényes arány: az m = 3 már mért, nem jobb.
- p = 6 hardveren most: a triviális alapvonal alatt várható.
- A kényszermegőrzés mint hibaszűrés: lemérve, a triviális klasszikus alatt marad.
