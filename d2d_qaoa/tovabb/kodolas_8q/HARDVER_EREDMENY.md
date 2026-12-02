# 8 qubites kódolás a hardveren: 10. kingstoni futás (2026-11-29 20:14)

> **[2026-11-29, utólag]** A 7,25% nem általánosít. A 11. futás 86 új példányon (`HARDVER_EREDMENY_8q2.md`) a c8 példányátlagára 6,06%-ot mért, [5,75; 6,37], ez NEM DÖNTHETŐ. A 8 qubites előnye a 12 qubiteshez képest viszont megmaradt: +2,0 pont, 79/86 példányon pozitív. A horgony 1013 újra 10,25%. A 3 példányos átlagot ez a kedvező példány vitte.

## A futás

- **Job:** `dc67j95s2omc738hknvg`, ibm_kingston, egyetlen job.
  - 11 pub, 56 320 lövés.
  - Runtime-twirl, mérés-twirl és DD kikapcsolva; a ténylegesen beállított opciók naplózva.
  - Példányok: 1013/1016/1019, a Q1 és a Q2 példányai.
- **Karok:**
  - `c8_r3`: 8 qubit, bináris kód, 00 = elutasítás, kényszermegőrző 3 szintű keverő, r = 3; 15 360 lövés/példány. Ideálisan pontosan ugyanazt az eloszlást adja, mint a 12 qubites KM, csak 282 CZ-vel a 393 helyett.
  - `a12_r3`: a Q1 12 qubites KM-áramköre bitre azonosan; 1536 lövés/példány.
  - `d8_r4`: 8 qubit, domain-wall kód büntetőtaggal, r = 4; 1536 lövés/példány; leíró kar.
- **QPU-idő:** 18 s (a becslés 19,5 s). A keret 405 → 423 s, a 28 napos gördülő ablakból **177 s maradt**.
- **Előregisztráció:**
  - terv v1 `59423db4…`, v2 `98982002…`; jóslat: `predictions.json`, `bb68f1d2…`;
  - job-tagek: `d2d_8q`, `psha_a_bb68f1d2…`, `psha_b_…f3bd`;
  - a hash-elt fájlok a beküldés és a kiértékelés előtt is egyeztek, a 11 qpy bájtra azonos a v1-gyel.
- **Ellenőrzések a beküldés előtt:**
  - két független review: a v1 ítélete „javítandó” volt (dupla beküldés elleni védelem, jegyzőkönyv, a NEM DÖNTHETŐ értelmezése), a v2-é „beküldhető”;
  - valódi targetes dry-run;
  - keretlekérdezés;
  - szerveroldali tag-ellenőrzés.
- **Kiértékelés:** az előre rögzített `eval8.py`, változtatás nélkül.
  - Kimenet: `csomag/runs/fetch_dc67j95s2omc738hknvg/eredmeny.json`, mellette az `eval_stdout.txt`.
  - A lekérés `problems` listája üres. A pubonkénti lövésszámok a manifesttel egyeznek.

## Döntések (terv v2)

| Döntés | Mért | Egyoldali 95%-os határok | Ítélet |
|---|---|---|---|
| **D1:** a `c8_r3` nyers P(opt)-ja, 3 példány átlaga, > 6,25% | **7,25%** | [7,05%; 7,44%] | **TELJESÜL** |
| **D2:** `c8_r3` − `a12_r3`, párosítva, > 0 | **+2,34 pont** | [+1,78; +2,90] | **TELJESÜL**, mindhárom példányon pozitív |

A D3 leíró sávok, zárójelben a sáv:
- **c8 érvényes arány:** 69,4%, **sávon kívül** (72,4–79,8). A modell túlbecsüli.
- **c8 nyers P(opt):** sávban (7,18–8,38).
- **a12:** mindkét metrika sávban.
- **d8:** mindkét metrika sávon kívül. A nyers P(opt) 3,93%, a jóslat 5,64–7,19%.

## Karonként és példányonként

| kar | érvényes | nyers P(opt) | utószűrt P(opt) | nyers P(opt): 1013 / 1016 / 1019 |
|---|---|---|---|---|
| `c8_r3` (8 qubit, KM) | 69,4% | **7,25% ± 0,12** | 10,4% | **10,12 / 6,75 / 4,87%** |
| `a12_r3` (12 qubit, KM) | 35,7% | 4,90% ± 0,32 | 13,7% | 6,05 / 4,36 / 4,30% |
| `d8_r4` (8 qubit, domain-wall, büntetőtag) | 69,5% | 3,93% ± 0,29 | 5,6% | 4,95 / 3,84 / 2,99% |

- **Viszonyítás:** a triviális alapvonal (elutasítás nélküli véletlen tipp) mindhárom példányon 6,25%. A c8 ideális P(opt)-ja 18,35 / 13,10 / 14,27%.

## Mit jelent

1. **Ez az első hardveres eredmény a projektben, amelyben a példányátlag előre rögzített próbán meghaladja a 6,25%-os triviális alapvonalat.**
   - Korábban csak egyes példányok voltak fölötte: a 6. futásban az 1031-es 7,57%-kal (15 próbára korrigálva nem szignifikáns), az 1013-as 6,30%-kal. Átlagban egyik futás sem lépte át.
   - **Az átlagot az 1013-as példány viszi** (10,1%). Ezen a példányon a 12 qubites kar is 6,05%-ot ad.
   - A 8 qubites KM nyers P(opt)-ja a három példány átlagában 7,25%.
   - Az alapvonal felhasználja, hogy az optimum egyik párt sem utasítja el. Ez mindhárom példányon így van (`ALLAPOT.md`, „A 6,25%-os alapvonal”).
   - A 12 qubites KM ugyanezen a napon, ugyanazon a gépen 4,90%-ot ad (Q1: 4,54%, Q2: 4,99%).
   - A nyereség a kevesebb CZ-ből és rövidebb áramkörből jön, mert ideálisan a két áramkör eloszlása azonos. Az elrendezés is eltér, ezért a D2 a kódolás és a hozzá választott elrendezés együttes hatása.
   - **A „8 qubites” a logikai qubitek száma.** A `c8` a gépen 12 aktív fizikai qubitet használ: 8 adatqubitet és 4 útválasztót. A megtakarítás tehát CZ-ben és időben van (282 vs 393 CZ, 13,4 vs 16,0 µs), nem fizikai qubitben.
2. **A többlet kicsi és példányfüggő.**
   - A 1013-on 10,1%, a 1016-on 6,75%, **a 1019-en 4,87%, az alapvonal alatt**.
   - A D1 a három rögzített példány átlagára és erre a napra szól, és a CI csak a lövészajt tartalmazza. Ezt a terv előre rögzítette („a 3 példány nem a teszthalmaz mintája”).
   - Hogy egy új példányon a 8 qubites KM várhatóan átlépi-e az alapvonalat, ebből nem következik. A zajos szimuláció 30 példányon 26-ot jósolt az alapvonal fölé, de a modell a c8 érvényes arányát itt túlbecsülte.
3. **Utószűrve a 12 qubites a jobb** (leíró, nem előre rögzített döntés).
   - Az utószűrt P(opt) 13,70 ± 0,85% (a12) vs 10,42 ± 0,17% (c8), a különbség 3,3 ± 0,9 pont. Lövészaj, 3 példány; az a12-nek csak 1536 lövése van példányonként.
   - A c8 érvényes aránya kétszerese a 12 qubitesének (69% vs 36%).
   - **Értelmezés, nem mért mechanizmus:** a sűrűbb kód a one-hot hibadetektálásának egy részét elveszíti. A 2 qubites regiszter 4 kódszavából 1 érvénytelen, a 3 qubites one-hot regiszter 8 kódszavából 5.
   - A nyers P(opt) tehát a 8 qubitesnél jobb, az utószűrt a 12 qubitesnél.
4. **A büntetőtagos domain-wall kar (`d8_r4`) a sávja alatt marad**, 3,93%. A modell ezt túlbecsülte. A c8 − d8 különbség nem tiszta keverő-összevetés, mert a kódolás, a keverő és a mélység is eltér.
5. **Kvantumelőnyt ez nem jelent.** Ezen a méreten (81 hozzárendelés) a kimerítő keresés, az 1-opt és az SA is minden példányon megtalálja az optimumot. A 6,25% átlépése csak annyit jelent, hogy a gépen mért eloszlás jobb a legegyszerűbb véletlen tippnél.

## Korlátok

- Egy nap, egy gép, 3 rögzített példány. A CI csak a lövészajt tartalmazza, a példányok közti szórást nem.
- Egy példány (1019) az alapvonal alatt van.
- A D3 szerint a modell a c8 érvényes arányát és a d8-at túlbecsüli. A 30 példányos szimulációs extrapoláció ezért óvatosan kezelendő.
- A delta-review nem blokkoló megjegyzései:
  - a terv szövegében „kb. 6,45%”, a táblában 6,44% áll;
  - az `eval8.py` nem olvassa a `problems` mezőt, ezért kézzel ellenőriztem, üres volt;
  - a NEM DÖNTHETŐ értelmezést a kiértékelő nem írja ki, de erre nem került sor.
- **Előregisztrációs hiányosságok** [javítva 2026-11-30, a független átnézés után]:
  - A `terv.md` az áramkörök és az M1-jóslat után készült (qpy 19:20, `noisy8.json` 19:08, terv 19:25), és maga tartalmazza a jóslattáblát. A terv csak azt állítja, hogy a hardveradat előtt készült; ez igaz.
  - A v1-fájlok egy része helyben íródott felül: a `hashes_v1.sha256` négy tételen (`predictions.json`, `circuits_manifest.json`, `eval8.py`, `run_ibm_8q.py`) már nem egyezik. A jóslat és a manifest v1-e `_v1` néven megvan, a v1 `eval8.py` és `run_ibm_8q.py` nem. Ezért a `terv_v2.md` „a kiértékelő számolási logikája változatlan” állítása utólag nem ellenőrizhető. A v2-fájlok hash-ei (`hashes_v2`) egyeznek, és a döntések a v2 szerint futottak.
