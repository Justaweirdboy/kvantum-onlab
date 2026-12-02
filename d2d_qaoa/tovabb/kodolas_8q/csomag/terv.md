# kodolas_8q: előre rögzített hardverterv (ibm_kingston)

Készült a hardveres adat előtt. A hash-ek: `predictions.json` (ez rögzíti ennek a fájlnak, a manifestnek, a qpy-knak és a két szkriptnek a SHA-256-ját), `terv.sha256`, `predictions.sha256`, `hashes.sha256`. Ha bármi változik: új fájlnév, új hash.

## Kérdés

Meghaladja-e a regiszterenként 2 qubites (8 qubites) kódolás kényszermegőrző 3 szintű keverővel a valódi gépen a 6,25%-os triviális alapvonalat (elutasítás nélküli véletlen tipp) **nyers** P(opt)-ban, és jobb-e azonos mélységen a projekt 12 qubites one-hot KM-jénél? A 8 qubites (c) változat ideális eloszlása **pontosan azonos** a 12 qubites KM-ével (cp_seq, ugyanaz a rámpa; `selftest8.json`, 1,8·10⁻¹⁶), így a D2 különbség tisztán a kódolás hardverköltsége.

## Mi fut

- **1 job**, ibm_kingston, SamplerV2; Runtime-twirl, mérés-twirl és DD **kikapcsolva** (a Q1 szerint twirl és DD nélkül a legjobb).
- **Példányok:** 1013, 1016, 1019 (a Q1 példányai; a 8 qubites eredmények előtt rögzültek). Ideálisan kicsit könnyebbek a 30 tesztpéldány átlagánál (KM r = 3: 15,2% vs 14,5%).
- **Gyűrű:** a projekt rögzített 12 qubites gyűrűje, [51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58]; a 8 qubites karok a gyűrű 8 qubitjén, a maradék 4 útválasztásra.
- **Karok:**

| kar | szerep | leírás | CZ | időtartam (µs) | lövés / példány |
|---|---|---|---|---|---|
| `c8_r3` | jelölt (D1) | 8 qubit, bináris kód (00 = elutasítás), kényszermegőrző 3 szintű keverő, r = 3 | 282 | 13,4 | 4096 |
| `a12_r3` | horgony (D2) | 12 qubit one-hot KM r = 3, a Q1 twirl_none ISA-áramköre változatlanul | 393 | 16,0 | 1536 |
| `d8_r4` | leíró (8 qubites büntetőtagos) | 8 qubit domain-wall + büntetőtag (λ = 0,75 γmax), X-keverő, r = 4; a kiválasztó adatos mélységszabály legjobb büntetőtagos 8 qubites változata | 401 | 22,3 | 1536 |

- **SPAM:** `spam12_zeros`, `spam12_ones` (a Q1 áramkörei), 512–512 lövés, a job elején.
- **Pub-sorrend:** SPAM, majd példányonként a karok váltogatva (a drift ne a karok között essen).
- **Összesen** 11 pub, 22528 lövés; modellidő 6,0 s, becsült elszámolt idő **10,2 s** (a Q1-futtató becslője; a Q1-nél a becslés 35 s, az elszámolt 30 s volt).
- **Időzítés:** minden kar explicit várakozásokkal kitöltött ISA-áramkör (ALAP, 16 dt-re kerekítve, a Q1 `build_q1.render` módszerével; a horgony a Q1 fájlja). A gép így nem ütemez át, és az M1 ugyanazt az időzítést szimulálja.
- **Kiértékelés:** `eval8.py` (nyers counts, korrekció nélkül; a dekódolást a manifest `decoder` és `opt_clbit_index` mezője adja).

## A mélység és a karok választása

- **A jelölt mélysége.** A projekt mélységszabálya (`d2d_v3.choose_depths` alakja) csak kiválasztó adatokkal: becslés = F·P_kiv + (1 − F)·2⁻⁸, F = a gyűrűre fordított áramkör FakeKingston-kalibrációs sikerproxyja, P_kiv = a 10 kiválasztó példány ideális P(opt)-ja (cp_seq rámpa). r = 1…6: 5,49 / 6,26 / **7,00** / 7,00 / 6,77 / 6,55%, a legjobb r = 3. Ugyanezen a mélységen van a 12 qubites horgony, amelynek ideális eloszlása azonos.
- **Közzététel:** a tesztpéldányok zajos szimulációja (M1, r = 2, 3, 4) a választással párhuzamosan futott; a választás forrása a mélységszabály, nem a zajos teszteredmény. Az r = 4 a szabály szerint 0,005 ponttal marad le, az M1 szerint a 3 példányon kicsit jobb (8,3 vs 7,7%); ezt nem használtam.
- **A harmadik kar** a legjobb büntetőtagos 8 qubites változat ugyanezzel a szabállyal (a λ a kiválasztó halmaz nyers P(opt)-ja szerint, a projekt szabálya): b8 (bináris): r = 6 (becslés 4,54%); d8 (domain-wall): r = 4 (becslés 4,66%). A nagyobb becslésű a kar. Ez a KM kontra büntetőtagos kérdést teszi fel 8 qubiten, és a domain-wall kódolást (védési kérdés) méri.
- **Közzététel:** az M1 a 3 példányon a bináris r = 6-ot (7,16%) a domain-wall r = 4 fölé teszi; a kart ettől nem cseréltem.
- **A büntetett minimum** λ = 0,75 γmax-nál mindhárom példányon érvényes (a 40 kiválasztó és teszt példány közül egyen, az 1003-ason nem).
- **A horgony** a Q1 `twirl|none` ISA-áramköre bitre azonosan (sha256 a Q1 manifestjével ellenőrizve). A Q1-ben, 2026-11-29-én mérve: nyers 4,54%, érvényes 37,4%.

## Döntési szabályok (előre rögzítve)

- **D1 (fő):** a `c8_r3` kar 3 példányra átlagolt nyers P(opt)-ja, SE = a binomiális lövészaj (rögzített példányok). Ha az egyoldali 95%-os alsó határ (átlag − 1,645·SE) > 6,25%: **TELJESÜL**; ha a felső határ < 6,25%: **MEGBUKIK**; különben **NEM DÖNTHETŐ**.
- **D2:** `c8_r3` − `a12_r3` nyers P(opt), példányonként párosítva, átlag; ugyanez a háromállású szabály 0-hoz.
- **D3 (leíró, modellellenőrzés):** karonként az átlagos érvényes arány és nyers P(opt) a jósolt sávba esik-e (sáv ∪ ±1,96 SE). A sáv a `predictions.json` `bands` mezője.
- **Amit a D1 nem mond:** a 3 példány nem a teszthalmaz mintája, és ideálisan könnyebb az átlagnál. A teszthalmazra szóló állítás a zajos szimuláció 10 példányos átlagán áll (`kodolas_8q.md`).

## Jóslatok

M1 = a projekt M1 zajmodellje (`hullam2/aer_ablacio`, `fit_M1.json`) a 8. futás kalibrációjával és SPAM-jával, a csomag pontos áramkörein. FK = a FakeKingston ütemezett zajmodellje. A sáv: M1-paraméterváltozatok (ZZ 6/12 kHz, T1×0,75/×1,67, CZ-hiba ×0,8/×1,25, SX×2; a 8 qubites karokon az 1013-as példányon számolt eltolással), az FK, a horgonynál a Q1 mért értéke is.

| kar | ideális P(opt) | M1: érvényes | M1: **nyers P(opt)** | M1: utószűrt | FK: nyers | sáv: érvényes | sáv: nyers P(opt) | tervezett SE (nyers) |
|---|---|---|---|---|---|---|---|---|
| `c8_r3` | 15,2 | 78,3 | **7,70** | 9,8 | 8,19 | 72,4–79,8 | 7,18–8,38 | 0,24 |
| `a12_r3` | 15,2 | 38,3 | **4,79** | 12,5 | – | 32,5–43,1 | 3,86–5,57 | 0,31 |
| `d8_r4` | 12,1 | 77,0 | **6,57** | 8,5 | 5,65 | 75,5–78,8 | 5,64–7,19 | 0,36 |

Példányonként (M1 nyers P(opt), %):

| kar | 1013 | 1016 | 1019 |
|---|---|---|---|
| `c8_r3` | 9,36 | 6,47 | 7,28 |
| `a12_r3` | 5,41 | 4,55 | 4,42 |
| `d8_r4` | 7,87 | 4,72 | 7,12 |

**Mit jósol ez a D1-re:** M1 szerint 7,70%, a tervezett SE 0,24 pont, tehát a modell igaza esetén az alsó határ kb. 7,31% (TELJESÜL). A TELJESÜL-höz legalább kb. 6,65% mért átlag kell. A sáv (7,18–8,38%) csak a paraméterek szórása, a modell szerkezeti hibáját nem tartalmazza.

**Ha a gép úgy tér el az M1-től, mint eddig** (a jelölt kar M1-jóslata a Q1 két karjának mért / jósolt nyers P(opt)-jával skálázva):

| eddigi eltérés | mért / jósolt, példányonként | összevonva | a jelölt skálázva (példányonként) | összevont aránnyal |
|---|---|---|---|---|
| horgony (12q KM r=3, Q1-kalibrációs M1) | 1,19 / 0,92 / 0,68 | 0,946 | 7,33% | 7,29% |
| út-keverő (Q1 path path349, 7. futás kalibrációs M1) | 1,16 / 0,86 / 0,44 | 0,844 | 6,54% | 6,50% |

Az út-keverő az egyetlen eddigi, kevesebb CZ-s, új szerkezetű áramkör, amelyen az M1-et a gépen ellenőrizték; ott az érvényes arány kontrasztjának előjelét is eltévesztette (+2,2 jósolt, −2,8 mért). Ha a jelölt karon ugyanekkora a hiba, a mért átlag a küszöb körül lesz, és a D1 valószínűleg NEM DÖNTHETŐ. **A válasz tehát: a központi jóslat szerint igen, de egy már egyszer látott méretű modellhiba ellen nem robusztus.**

## Korlátok

- Az M1-et 12 qubites one-hot KM-áramkörökre illesztették. A 8 qubites áramkör más: általános kétqubites unitérek (KAK, 3 CZ), W helyett háromállapotú egyenletes kezdés, más útválasztás. A kalibrált skálák átvitele feltevés.
- A 8 qubites érvényes arány és utószűrt P(opt) nem vethető össze a 12 qubitessel: a teljesen zajos padló 81/256 = 31,6% érvényes, nyersen 1/256 = 0,39% (12 qubiten 2,0%, illetve 0,02%), és a bitfordítás egy regiszterben gyakran érvényes, de rossz állapotot ad. Kódolások között csak a nyers P(opt) hasonlítható.
- Egy nap, egy gyűrű, 3 példány; az SE csak lövészaj.
- A 6,25% fölötti nyers P(opt) sem klasszikus előny: az 1-opt lokális keresés egy újraindítása 35,8%-ot ad.
