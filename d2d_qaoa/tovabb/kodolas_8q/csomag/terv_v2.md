# kodolas_8q: előre rögzített hardverterv, 2. változat (ibm_kingston)

**A v2 a független review („javítandó”) után, minden hardveradat előtt készült.** A v1 megmarad: `terv.md` (SHA-256 `59423db40a01e0b6b536e16cb9e21f52f3113d16b6c3dca0f62d8f6f655b42b4`), `predictions_v1.json` (`9d87302563380c2dab1bba130affbc876cf7310e2b55d28b259f5a35f4b7d73a`), `circuits_manifest_v1.json` (`d039e24d38a6cafaa75a028b8f056d5dadccbde52bc39a6851aeaad461b13718`). A beküldés a v2 szerint történik; a v2 hash-eit a `predictions.json` (`hashes`), a `terv_v2.sha256`, a `predictions.sha256` és a `hashes.sha256` rögzíti.

## Mi változott a v1-hez képest

- **Áramkörök, qpy-k, dekódolás, a kiértékelő számolási logikája, a jóslatok:** változatlanok (a qpy-k bájtra azonosak, `hashes_v1.sha256`). Új szimuláció nem készült.
- **A `c8_r3` lövésszáma** 4096 → **15360** példányonként (a D1 ereje, lásd lent). A többi kar 1536 lövésen marad.
- **A NEM DÖNTHETŐ kimenet** előre rögzített értelmezése (lent, szó szerint).
- **Futtató (`run_ibm_8q.py`):** szerveroldali dupla beküldés elleni védelem (`d2d_8q` tag, `service.jobs(job_tags=…)`, tartalékként limit nélküli pásztázás; ha a lekérdezés nem sikerül, nincs beküldés), az ismétlő kapcsoló törölve; a `submission.json` a `sampler.run` előtt íródik; a beállított `sampler.options` naplózva; ellenőrzött `--fetch`; kölcsönösen kizáró módok; a `--dry-run` is hash-ellenőriz; keret 20 s.
- **Kiértékelő (`eval8.py`):** azonos nevű pub → hiba; hash-ellenőrzés a kiértékelés előtt; a D3 sávdefiníciója a lenti szöveggel azonos.
- **Szövegjavítások:** a D2 a kódolás *és a hozzá választott elrendezés* költsége; a 4 útválasztó qubit csak a c8-ra igaz; a d8-ról szóló állítás szűkítve.

## Kérdés

Meghaladja-e a regiszterenként 2 qubites (8 qubites) kódolás kényszermegőrző 3 szintű keverővel a valódi gépen a 6,25%-os triviális alapvonalat (elutasítás nélküli véletlen tipp) **nyers** P(opt)-ban, és jobb-e azonos mélységen a projekt 12 qubites one-hot KM-jénél? A 8 qubites (c) változat ideális eloszlása **pontosan azonos** a 12 qubites KM-ével (cp_seq, ugyanaz a rámpa; `selftest8.json`, 1,8·10⁻¹⁶), így a D2 különbség a kódolás **és a hozzá választott elrendezés** hardverköltsége.

## Mi fut

- **1 job**, ibm_kingston, SamplerV2; Runtime-twirl, mérés-twirl és DD **kikapcsolva**.
- **Példányok:** 1013, 1016, 1019 (a Q1 példányai; a 8 qubites eredmények előtt rögzültek). Ideálisan kicsit könnyebbek a 30 tesztpéldány átlagánál (KM r = 3: 15,2% vs 14,5%).
- **Gyűrű:** a projekt rögzített 12 qubites gyűrűje, [51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58]. A `c8_r3` mind a 12 gyűrűqubitet használja (8 logikai + 4 útválasztó), a `d8_r4` csak 8-at, a horgony 12-t.
- **Karok:**

| kar | szerep | leírás | CZ | időtartam (µs) | lövés / példány |
|---|---|---|---|---|---|
| `c8_r3` | jelölt (D1) | 8 qubit, bináris kód (00 = elutasítás), kényszermegőrző 3 szintű keverő, r = 3 | 282 | 13,4 | 15360 |
| `a12_r3` | horgony (D2) | 12 qubit one-hot KM r = 3, a Q1 twirl_none ISA-áramköre változatlanul | 393 | 16,0 | 1536 |
| `d8_r4` | leíró (8 qubites büntetőtagos) | 8 qubit domain-wall + büntetőtag (λ = 0,75 γmax), X-keverő, r = 4; a kiválasztó adatos mélységszabály legjobb büntetőtagos 8 qubites változata | 401 | 22,3 | 1536 |

- **SPAM:** `spam12_zeros`, `spam12_ones` (a Q1 áramkörei), 2 × 512 lövés, a job elején.
- **Pub-sorrend:** SPAM, majd példányonként a karok váltogatva.
- **Összesen** 11 pub, 56320 lövés; modellidő 14,88 s, becsült elszámolt idő **19,53 s** (keret 20 s; a Q1-futtató becslője, a Q1-nél a becslés 35 s, az elszámolt 30 s volt).
- **Időzítés:** explicit, 16 dt-re kerekített ALAP-várakozások (a Q1 `build_q1.render` módszere; a horgony a Q1 fájlja).
- **Kiértékelés:** `eval8.py` (nyers counts, korrekció nélkül; a dekódolást a manifest `decoder` és `opt_clbit_index` mezője adja).

## A mélység és a karok választása (változatlan)

- **A jelölt mélysége:** a projekt mélységszabálya csak kiválasztó adatokkal, becslés = F·P_kiv + (1 − F)·2⁻⁸; r = 1…6: 5,49 / 6,26 / 7,00 / 7,00 / 6,77 / 6,55%, a legjobb r = 3 (az r = 4 0,005 ponttal marad le; az M1 szerint a 3 példányon kicsit jobb, 8,3 vs 7,7% — ezt nem használtam). Ugyanezen a mélységen van az ideálisan azonos 12 qubites horgony.
- **A harmadik kar (`d8_r4`)** a szabály szerinti legjobb büntetőtagos 8 qubites változat (becslés: domain-wall r = 4 4,66%, bináris r = 6 4,54%; az M1 a bináris r = 6-ot a 3 példányon fölé teszi, 7,16 vs 6,57% — a kart ettől nem cseréltem). **Leíró kar.** A `d8_r4` a jelölttől kódolásban (domain-wall vs bináris), keverőben (X + büntetőtag vs 3 szintű KM) és mélységben (4 vs 3) is különbözik, ezért a c8 − d8 különbség **nem tiszta keverő-összevetés**; azt mutatja, hogyan áll a szabály szerinti legjobb 8 qubites büntetőtagos változat a jelölthöz képest, és méri a domain-wall kódolást.
- **A büntetett minimum** λ = 0,75 γmax-nál mindhárom példányon érvényes.
- **A horgony** a Q1 `twirl|none` ISA-áramköre bitre azonosan; a Q1-ben mérve nyers 4,54%, érvényes 37,4%.

## Döntési szabályok (előre rögzítve)

- **D1 (fő):** a `c8_r3` kar 3 példányra átlagolt nyers P(opt)-ja; SE = a binomiális lövészaj (rögzített példányok), SE = √(Σᵢ p̂ᵢ(1 − p̂ᵢ)/nᵢ) / 3. Ha az egyoldali 95%-os alsó határ (átlag − 1,645·SE) > 6,25%: **TELJESÜL**; ha a felső határ (átlag + 1,645·SE) < 6,25%: **MEGBUKIK**; különben **NEM DÖNTHETŐ**.
- **A NEM DÖNTHETŐ kimenet értelmezése (szó szerint):**
  > „A mért nyers P(opt) X%, az egyoldali 95%-os határok [lo; hi] tartalmazzák a 6,25%-ot. Az eredmény sem a küszöb átlépését, sem a küszöb alatti értéket nem igazolja. Ugyanezen D1 alatt nincs ismétlés és nincs összevonás. Egy esetleges új mérés új, előre rögzített terv.”
- **D2:** `c8_r3` − `a12_r3` nyers P(opt), példányonként párosítva, átlag; ugyanez a háromállású szabály 0-hoz. A különbség a kódolás és a hozzá választott elrendezés költsége (ideálisan azonos eloszlás).
- **D3 (leíró, modellellenőrzés):** karonként az átlagos érvényes arány és nyers P(opt) **SÁVBAN**, ha a mért érték a [sáv alja − 1,96·SE; sáv teteje + 1,96·SE] intervallumban van, SE = a mért kar lövészaja; különben **SÁVON KÍVÜL**. A sáv a `predictions.json` `bands` mezője (az `eval8.py` pontosan így számol).
- **Amit a D1 nem mond:** a 3 példány nem a teszthalmaz mintája. A teszthalmazra szóló szám a zajos szimuláció 30 példányos átlaga (M1: 7,71%, 26/30 a 6,25% fölött; `kodolas_8q.md`).

## Lövésszám és a D1 ereje

Erő = P(D1 = TELJESÜL), ha a 3 példány valódi átlagos nyers P(opt)-ja μ (a példányok aránya az M1 szerinti, binomiális SE, normális közelítés). A MEGBUKIK esélye μ ≥ 6,5%-nál legfeljebb 0,28% (a v2 sorában 0,007%); a maradék NEM DÖNTHETŐ.

| lövés / példány (c8_r3) | becsült elszámolt idő (s) | SE μ = 6,5%-nál (pont) | küszöb (mért átlag) | erő: μ = 6,5% | 6,8% | 7,3% | 7,7% |
|---|---|---|---|---|---|---|---|
| 4096 (v1) | 10,2 | 0,222 | 6,62% | 30% | 78% | > 99% | > 99% |
| 8192 | 13,6 | 0,157 | 6,51% | 48% | 96% | > 99% | > 99% |
| 15360 (**v2**) | 19,5 | 0,115 | 6,44% | 70% | > 99% | > 99% | > 99% |
| 15920 (a 20 s alatti maximum) | 20,0 | 0,113 | 6,44% | 72% | > 99% | > 99% | > 99% |

**Döntés: 15360 lövés / példány.** A becsült elszámolt idő 19,53 s, 0,5 s tartalékkal a 20 s-os keret alatt (a becslő a Q1-nél felülbecsült, de egyetlen futásra nincs garancia). A 20 s alatti maximum (15 920) μ = 6,5%-nál csak kb. 1,5 ponttal nagyobb erőt adna, tartalék nélkül.

## Jóslatok (a v1-ből változatlanul; csak a tervezett SE új)

M1 = a projekt M1 zajmodellje a 8. futás kalibrációjával és SPAM-jával, a csomag pontos áramkörein; FK = a FakeKingston ütemezett zajmodellje. A sáv: M1-paraméterváltozatok (ZZ 6/12 kHz, T1 ×0,75/×1,67, CZ-hiba ×0,8/×1,25, SX ×2; a 8 qubites karokon az 1013-as példányon számolt eltolással), az FK, a horgonynál a Q1 mért értéke is.

| kar | ideális P(opt) | M1: érvényes | M1: **nyers P(opt)** | M1: utószűrt | FK: nyers | sáv: érvényes | sáv: nyers P(opt) | tervezett SE (nyers) |
|---|---|---|---|---|---|---|---|---|
| `c8_r3` | 15,2 | 78,3 | **7,70** | 9,8 | 8,19 | 72,4–79,8 | 7,18–8,38 | 0,12 |
| `a12_r3` | 15,2 | 38,3 | **4,79** | 12,5 | – | 32,5–43,1 | 3,86–5,57 | 0,31 |
| `d8_r4` | 12,1 | 77,0 | **6,57** | 8,5 | 5,65 | 75,5–78,8 | 5,64–7,19 | 0,36 |

Példányonként (M1 nyers P(opt), %):

| kar | 1013 | 1016 | 1019 |
|---|---|---|---|
| `c8_r3` | 9,36 | 6,47 | 7,28 |
| `a12_r3` | 5,41 | 4,55 | 4,42 |
| `d8_r4` | 7,87 | 4,72 | 7,12 |

**Mit jósol ez a D1-re:** M1 szerint 7,70%, a tervezett SE 0,12 pont; a TELJESÜL-höz kb. 6,45% mért átlag kell, a modell igaza esetén az alsó határ kb. 7,50%. A sáv (7,18–8,38%) csak a paraméterek szórása.

**Ha a gép úgy tér el az M1-től, mint eddig** (a jelölt M1-jóslata a Q1 két karjának példányonkénti mért / jósolt arányával skálázva):

| eddigi eltérés | a jelölt skálázva | erő ennél a valódi értéknél |
|---|---|---|
| horgony (12q KM r = 3, Q1-kalibrációs M1; arányok 1,19 / 0,92 / 0,68) | 7,33% | > 99% |
| út-keverő (Q1 path349, 7. futás kalibrációs M1; arányok 1,16 / 0,86 / 0,44) | 6,54% | 81% |

Az út-keverő az egyetlen eddigi, kevesebb CZ-s, új szerkezetű áramkör, amelyen az M1-et a gépen ellenőrizték; ott az érvényes arány kontrasztjának előjelét is eltévesztette (+2,2 jósolt, −2,8 mért). A v2 lövésszámával egy ekkora hiba mellett is inkább TELJESÜL, mint nem; egy ennél nagyobb hiba (valódi érték ≲ 6,4%) esetén a D1 jellemzően NEM DÖNTHETŐ.

## Korlátok

- Az M1-et 12 qubites one-hot KM-áramkörökre illesztették; a 8 qubites áramkörökön nincs gépi ellenőrzése. A kalibrált skálák átvitele feltevés.
- A 8 qubites érvényes arány és utószűrt P(opt) nem vethető össze a 12 qubitessel (zajpadló 81/256 = 31,6% vs 2,0% érvényes); kódolások között csak a nyers P(opt) hasonlítható.
- Egy nap, egy gyűrű, 3 példány; az SE csak lövészaj. Az erőtábla normális közelítés, az M1 példányarányaival.
- A 6,25% fölötti nyers P(opt) sem klasszikus előny: az 1-opt lokális keresés egy újraindítása 35,8%-ot ad.
