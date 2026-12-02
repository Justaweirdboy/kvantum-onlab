# Híd a kiinduló cikkhez: mennyi pontatlanságot bír ki az egyes felírás (2026-11-29)

Ideális (klasszikus) szimuláció, hardver és kvantumplatform nélkül. A terv a futások előtt készült: [`terv.md`](terv.md). A kiinduló cikk: Nemkin, Alghazali, Cinkler, Friedl, Kabódi, *Experiments with QUBO on D-Wave* (2025). A teljes, generált táblák: [`tablak.md`](tablak.md).

## Röviden

- **Ugyanazon a példányon a csak-költség felírás (KO) bírja a legtöbb együttható-pontatlanságot; a nehéz családon a középső elutasítású domain-wall is ennyit.** A KO-ban a kényszert a keverő tartja. A tűrése σ₉₀ = 0,014–0,13, a legjobb λ-jú one-hot büntetőtagosé (OH) 0,008–0,064, D-Wave-normálásban. A KO a cikk és a projekt családjain 2,0–3,6-szoros, a nehéz családon 1,2–1,6-szoros. A domain-wall (DW) tűrése az értékek láncbeli sorrendjén is múlik. A jobbik sorrenddel minden családon 1,2–1,9-szer jobb az OH-nál, és a nehéz családon a KO-val egyenrangú. Ha a nehéz családon az elutasítás a lánc végére kerül, az OH-nál is rosszabb.
- **A cikk λ = 16-ja maga is rontja a tűrést.**
  - A kvantált kis példányokon σ₉₀ = 0,017–0,032, a γ-hoz igazított λ-val 0,029–0,064.
  - A kvantálatlan, m = 1-es példányokon négy nagyságrendet ront: σ₉₀ ≈ 2·10⁻⁵ a λ = γmax-szal elért 0,07–0,19 helyett. Itt a költség a programozott tartomány kb. 10⁻⁴-ébe szorul.
- **Kvantálatlanul m = 2-n egyik felírás sem menthető** (σ₉₀ ~10⁻⁶, a KO is). A célfüggvény-értékben is így van: σ = 0,01-nél az alapállapot költsége a KO-nál is átlagosan 8–290-szorosa az optimumnak (OH(16): 2–3·10⁴-szerese). A β-k közötti különbségek túl finomak, ezért a kvantálás a döntő lépés, nem a felírás.
- **A cikk D-Wave-tünetei közül kettő összeegyeztethető a modellel, egy nem.**
  - **m = 1, fölösleges elutasítás kényszersértés nélkül: összeegyeztethető.** A zajmodell és egy neal-szerű, bitszintű SA is ezt adja. Egy olvasásra mindkettőben páronként pénzfeldobás, P(opt) ≈ 2^−p, már p = 2-től.
    - A cikk p ≤ 6-os hibátlan futásai (p ≈ 7-es kezdettel) akkor jönnek ki, ha kb. 100 független olvasás legjobbját közli. Ez illesztés, nem jóslat.
    - A cikk a TabuSamplert 100-szor futtatta példányonként, a D-Wave-nél mintánkénti időt ad meg, a D-Wave-olvasások számát viszont nem.
    - Egy programozáson belül befagyasztott zaj egymagában ezt nem adja, mert minden olvasás ugyanazt a rossz alapállapotot kapja.
  - **m = 19, kényszersértés: összeegyeztethető, ha σ ≈ 0,015–0,02.** σ = 0,01-nél egyik mért esetben sincs sértés. A 380 változós kvantált példányon σ = 0,015-nél 13%, σ = 0,02-nél 94% a sértés (tabukeresés a zajos QUBO-n).
    - Ez a szövegben közölt δh ≈ 0,01 1,5–2-szerese.
    - A logikai szinten a one-hot h-mezői ((m − 1)λ/2) uralják a normálást, és a költséget meg a büntetési rést is összenyomják.
  - **m = 10, kényszersértés nagyobb p-n: nem jön ki.** m = 10, p = 10-en csak σ ≈ 0,05-nél jelenik meg; nagyobb p-t nem mértem.
- **A tabukeresés (saját megvalósítás) a cikk kis példányain 100 lépésből megoldja a feladatot.** A cikk méretein (≤ 380 változó) 1000 lépéssel is, két kivétellel:
  - a kvantálatlan m = 1, de csak ott, ahol az én generátoromban az optimum egy vagy két párt elutasít (a cikkben ilyen nincs; 10 példány, p = 5–19): itt 66–100%, és a keret növelésével sem javul;
  - a kvantálatlan m = 10, p > 10: itt a 10⁻¹⁰-es költségkülönbségek miatt a legjobb ismert megoldást újraindításonként csak 2–92%-ban találja el.
- **Az ideális QAOA a pontatlanságot jobban bírja, mint az alapállapot.** σ = 0,01-es (kapus normálású) fázisszög-hibánál legfeljebb 3,3%-ot veszít a P(opt)-jából. A relatív tűrése σ_rel90 = 0,018–0,057, felírástól alig függ, és a mélységgel csökken. A KM előnye a nyers P(opt)-ban van, nem a pontatlanság tűrésében. Ezen a méreten (12 qubit, r ≤ 12) tehát nem az együttható-pontosság a korlát, hanem a mélység és a zaj. Mélyebb áramkörnél a tűrés tovább fogy, az 1-opt utolérése pedig r ≥ 13-at kívánna.

## Mit mértem

- **Pontatlanság:** befagyasztott Gauss-zaj (σ) a programozott Ising-együtthatókon, D-Wave-normálással.
  - **Normálás:** s = max(max|h|/4, max|J|).
  - **A valós tartomány:** a D-Wave hibaoldalának szövege δh ≈ 0,01-et ír (a fluxuszaj Gauss-része a hűtés elején ≈ 0,009), a h-skála szórására kb. 1%-ot. Az ottani, D-Wave 2X-re reprezentatív ábrák ugyanezt a nagyságrendet mutatják (kb. 0,01–0,02, nem pontosan leolvasva). Az Advantage-ra nincs közölt szám. Forrás: https://docs.dwavequantum.com/en/latest/quantum_research/errors.html.
  - **Mellette:** b bites kvantálás, valamint λ és κ mint tengely.
- **Mérőszám:** a programozott (zajos) probléma alapállapota pontos leszámolással; a 8. részben a 100–380 változós eseteken heurisztikusan, tabukereséssel. Ez a „tökéletes megoldó”, amely felső korlát bármely megoldóra.
  - P(opt): az alapállapot a valódi optimum;
  - az érvényes arány;
  - a költségrés;
  - σ₉₀ és σ₅₀: ahol a teszt-átlag 90%, illetve 50% alá esik;
  - b₉₀: a legkisebb bitszám a 90%-hoz.
- **Választás:** a λ és a κ a γmax többszöröse, a kiválasztó példányok σ₉₀-e alapján (a büntetőtagosnak kedvez). Az orákulum (1,1 · λ_min) csak referencia.
- **Példánycsaládok** (kiválasztó / teszt):
  - F1: a cikk kvantált beállítása (β 1–5, γ = 15, λ = 16; rekonstrukció), 10 / 30;
  - F2: a cikk kvantálatlan beállítása (γ = 0,002127), 10 / 30;
  - F3: a projekt v3-példányai, 10 / 30;
  - F4: a nehéz család (`hullam2/nehezseg/`), 10 / 20.

## 1. One-hot büntetőtaggal (OH)

Teszt-átlag, m = 2, D-Wave-normálás. A „választott” λ a kiválasztó példányokon a legnagyobb σ₉₀-et adta.

| Család | p | λ | σ₉₀ | σ₅₀ | P(opt) σ = 0,01 | σ = 0,032 | σ = 0,1 | érvényes σ = 0,1 | b₉₀ | P(opt) 4 biten |
|---|---|---|---|---|---|---|---|---|---|---|
| F1 cikk | 4 | 16 (cikk) | 0,032 | 0,14 | 99,7% | 90,6% | 60,0% | 100% | 5 | 64% |
| F1 cikk | 4 | 0,5 γmax (választott) | 0,064 | 0,22 | 100% | 98,6% | 79,3% | 97% | 4 | 95% |
| F1 cikk | 5 | 16 (cikk) | 0,026 | 0,16 | 98,8% | 87,4% | 66,3% | 100% | 5 | 80% |
| F1 cikk | 6 | 16 (cikk) | 0,017 | 0,079 | 96,6% | 77,6% | 42,6% | 100% | 5 | 43% |
| F1 cikk | 6 | 0,5 γmax (választott) | 0,029 | 0,11 | 96,6% | 89,0% | 56,3% | 78% | 5 | 90% |
| F1 cikk | 7 | 16 (cikk) | 0,030 | 0,13 | 98,9% | 89,3% | 64,1% | 99% | 5 | 65% |
| F1 cikk | 7 | 0,75 γmax (választott) | 0,034 | 0,15 | 96,4% | 90,7% | 70,5% | 90% | 5 | 82% |
| F3 projekt | 4 | 0,75 γmax (választott) | 0,011 | 0,052 | 91,6% | 64,0% | 32,7% | 97% | 6 | 63% |
| F3 projekt | 6 | 0,75 γmax (választott) | 0,0083 | 0,028 | 86,8% | 45,0% | 9,8% | 83% | 7 | 38% |
| F3 projekt | 6 | γmax + 1 (projekt) | 0,0063 | 0,021 | 77,8% | 34,0% | 7,6% | 99% | 7 | 30% |
| F4 nehéz | 4 | γmax + 1 (választott) | 0,021 | 0,063 | 99,2% | 79,3% | 30,9% | 79% | 5 | 67% |
| F4 nehéz | 6 | γmax + 1 (választott) | 0,014 | 0,035 | 97,6% | 56,2% | 8,1% | 55% | 5 | 50% |
| F2 cikk, kvantálatlan, m = 1 | 6 | 16 (cikk) | 1,9·10⁻⁵ | 4,2·10⁻⁵ | 1,6% | – | – | 100% | – | – |
| F2 cikk, kvantálatlan, m = 1 | 6 | 1 · γmax | 0,11 | 0,26 | – | – | – | – | – | – |
| F2 cikk, kvantálatlan, m = 2 | 5 | 16 (cikk) | < 10⁻⁹ | 2,3·10⁻⁹ | – | – | – | – | – | – |
| F2 cikk, kvantálatlan, m = 2 | 5 | 0,5 γmax (választott) | 1,6·10⁻⁶ | 3,3·10⁻⁵ | – | – | – | – | – | – |

- **A λ mint tengely:** λ_min fölött a σ₉₀ a λ-val monoton csökken, nagyjából 1/λ szerint. Az F1-en p = 4-en 0,5 γmax-nál 0,064, 3 γmax-nál 0,011.
- **Ha a λ túl szoros, a zaj érvénytelenné teszi az alapállapotot.** Az orákulumos 1,1 · λ_min-nél σ = 0,1-nél csak 15–56% érvényes.
- **λ_min alatt** már a zajmentes alapállapot is érvénytelen.
- **A választott λ-k** (0,5–0,75 γmax) a γmax + 1-nél kisebbek. Az F1, p = 6–7-en a választott λ (és p = 7-en a DW κ-ja) a tesztpéldányok 3–7%-án már zajmentesen sem érvényes optimumot ad. Ezért ott a P(opt) σ = 0,001-nél is csak 93–97%.
- **Költségrés:** σ = 0,032-nél érvényes alapállapotnál átlagosan 0–7,5%.

## 2. Domain-wall (DW)

| Család | p | κ (választott) | σ₉₀ | σ₅₀ | P(opt) σ = 0,01 | σ = 0,032 | σ = 0,1 | érvényes σ = 0,1 | b₉₀ | P(opt) 4 biten |
|---|---|---|---|---|---|---|---|---|---|---|
| F1 cikk | 4 | 0,25 γmax | 0,081 | 0,31 | 100% | 99,2% | 86,2% | 100% | 4 | 100% |
| F1 cikk | 6 | 0,25 γmax | 0,041 | 0,18 | 100% | 94,0% | 71,1% | 99% | 4 | 98% |
| F1 cikk | 7 | 0,25 γmax | 0,057 | 0,22 | 94,2% | 93,2% | 83,5% | 96% | 4 | 92% |
| F3 projekt | 4 | 0,5 γmax | 0,015 | 0,072 | 97,2% | 73,0% | 40,8% | 100% | 5 | 69% |
| F3 projekt | 6 | 0,5 γmax | 0,011 | 0,036 | 91,9% | 54,6% | 16,5% | 100% | 6 | 54% |
| F4 nehéz | 4 | 2 γmax | 0,0089 | 0,037 | 89,1% | 55,5% | 19,8% | 97% | 7 | 56% |
| F4 nehéz | 6 | 1,5 γmax | 0,0085 | 0,025 | 87,0% | 39,0% | 7,2% | 100% | 7 | 39% |
| F4 nehéz | 8 | 0,75 γmax | 0,0064 | 0,018 | 75,7% | 24,1% | 1,9% | 99% | 6 | 31% |

A fenti tábla az értékek (csatorna 0, csatorna 1, elutasítás) sorrendjével készült a láncban.

**Az értéksorrend számít.** Ha az elutasítás a lánc közepére kerül (csatorna 0, elutasítás, csatorna 1), a σ₉₀ (a κ mindkét sorrendnél a kiválasztó példányokon választva):

| Család | p | elutasítás a lánc végén | elutasítás középen |
|---|---|---|---|
| F1 cikk | 4 / 6 | 0,078 / 0,041 | 0,068 / 0,037 |
| F3 projekt | 4 / 6 | 0,015 / 0,011 | 0,021 / 0,014 |
| F4 nehéz | 4 / 6 / 8 | 0,0091 / 0,0081 / 0,0065 | 0,025 / 0,024 / 0,018 |

- **Ott számít, ahol az optimumban van elutasítás.** A nehéz család optimuma kalibráltan T(p) párt utasít el, és ott a középső elutasítás 2,7–2,9-szer jobb. Ekkor a κ is kisebb lehet (0,25–0,5 γmax a 0,75–2 γmax helyett), ezért a költség kevésbé nyomódik össze.
- **A jobbik sorrenddel a DW minden családon jobban tűr a legjobb OH-nál** (1,2–1,9-szer). A nehéz családon egyenrangú a KO-val, p = 8-on jobb is (0,025 vs 0,026; 0,024 vs 0,023; 0,018 vs 0,014).
- **A sorrendet nem választottam kiválasztó példányokon;** ez érzékenységvizsgálat.
- **Kevesebb qubit:** a DW páronként m qubitet használ az m + 1 helyett.
- **m = 1-en a DW bináris kódolás,** büntetőtag nélkül, és ugyanúgy tűr, mint a KO.

## 3. Csak a költség (KO, az érvényes térben)

| Család | p | σ₉₀ | σ₅₀ | P(opt) σ = 0,01 | σ = 0,032 | σ = 0,1 | b₉₀ | P(opt) 4 biten |
|---|---|---|---|---|---|---|---|---|
| F1 cikk | 4 | 0,13 | 0,60 | 100% | 100% | 95,0% | 3 | 100% |
| F1 cikk | 5 | 0,12 | 0,76 | 100% | 99,7% | 91,7% | 3 | 98% |
| F1 cikk | 6 | 0,076 | 0,35 | 100% | 98,9% | 86,1% | 3 | 100% |
| F1 cikk | 7 | 0,12 | 0,58 | 100% | 99,5% | 92,6% | 3 | 99% |
| F3 projekt | 4 | 0,036 | 0,18 | 100% | 92,7% | 65,8% | 5 | 89% |
| F3 projekt | 6 | 0,026 | 0,088 | 99,8% | 86,3% | 45,0% | 5 | 68% |
| F4 nehéz | 4 | 0,026 | 0,094 | 99,8% | 86,4% | 47,9% | 5 | 74% |
| F4 nehéz | 6 | 0,023 | 0,069 | 99,7% | 82,7% | 34,4% | 5 | 74% |
| F4 nehéz | 8 | 0,014 | 0,042 | 97,2% | 62,6% | 15,8% | 5 | 55% |
| F2 kvantálatlan, m = 1 | 6 | 0,57 | > 1 | 95,4% | – | 95,3% | – | – |
| F2 kvantálatlan, m = 2 | 5 | 3,5·10⁻⁶ | 7,3·10⁻⁵ | – | – | – | – | – |

- **Az érvényes arány definíció szerint 100%:** a zaj csak a költséget torzítja. A költségrés σ = 0,032-nél 0,0–1,3%.
- **A KO/OH(választott) σ₉₀-arány:**
  - F1: 2,0 / 3,1 / 2,6 / 3,6 (p = 4 / 5 / 6 / 7);
  - F1, a cikk λ = 16-jához mérve: 4,1 / 4,4 / 4,5 / 4,1;
  - F3: 3,3 / 3,6 / 3,1;
  - F4: 1,2 / 1,6.
- **A KO > OH sorrend minden σ-n ugyanez** (a DW-ről lásd a 2. részt). A tűrés az F3-on és az F4-en minden felírásnál csökken a mérettel. Az F1-en nem monoton: p = 7-en nagyobb, mint p = 6-on. Méretenként 30 példány mellett itt a példányok szórása dominál.
- **A cikk 4 bites állítása:** 4 biten a KO a cikk kvantált családján 98–100%-ban optimális, az OH(16) 43–80%-ban.

**Párosított összevetés** (ugyanazokon a tesztpéldányokon, a felírások különbsége; 95%-os bootstrap-CI a példányokon, 10 000 újramintavétel; `paired_ci.py`). Az oszlopok:
- ΔP: a KO és a másik felírás P(opt)-jának különbsége σ = 0,032-nél, százalékpontban;
- σ₅₀-arány: a példányonkénti σ₅₀ hányadosa, geometriai átlag;
- az utolsó oszlop: hány példányon nagyobb vagy egyenlő a KO σ₅₀-je, mint az OH(választott)-é.

| Család | p | n | KO − OH(választott): ΔP | σ₅₀-arány | KO − OH(λ = 16): ΔP | σ₅₀-arány | KO − DW(választott): ΔP | σ₅₀-arány | KO ≥ OH |
|---|---|---|---|---|---|---|---|---|---|
| F1 cikk | 4 | 30 | +1,4 [0,3; 2,7] | 2,7 [2,5; 3,0] | +9,3 [6,1; 12,8] | 4,3 [4,1; 4,6] | +0,7 [0,1; 1,5] | 1,9 [1,8; 2,1] | 30/30 |
| F1 cikk | 5 | 30 | +7,7 [4,4; 11,4] | 3,5 [3,3; 3,7] | +12,3 [7,6; 17,4] | 4,5 [4,3; 4,8] | +1,6 [0,8; 2,7] | 2,1 [2,0; 2,3] | 30/30 |
| F1 cikk | 6 | 30 | +9,9 [4,6; 17,0] | 3,8 [2,9; 5,9] | +21,3 [15,2; 27,7] | 4,6 [4,4; 4,9] | +5,0 [2,5; 7,9] | 2,0 [1,9; 2,2] | 30/30 |
| F1 cikk | 7 | 30 | +8,8 [3,3; 16,1] | 4,7 [3,7; 7,1] | +10,2 [5,2; 15,8] | 4,5 [4,2; 4,8] | +6,2 [1,0; 14,0] | 3,9 [2,5; 7,7] | 30/30 |
| F3 projekt | 4 | 30 | +28,7 [23,7; 33,4] | 3,4 [3,2; 3,7] | – | – | +19,7 [15,5; 23,8] | 2,5 [2,3; 2,6] | 30/30 |
| F3 projekt | 5 | 30 | +36,0 [31,9; 40,3] | 3,6 [2,9; 5,2] | – | – | +26,5 [22,7; 30,2] | 2,4 [2,3; 2,5] | 30/30 |
| F3 projekt | 6 | 30 | +41,3 [37,8; 44,7] | 3,1 [2,9; 3,3] | – | – | +31,7 [28,6; 34,8] | 2,5 [2,4; 2,6] | 30/30 |
| F4 nehéz | 4 | 20 | +7,0 [4,5; 9,6] | 1,5 [1,4; 1,7] | – | – | +30,9 [25,6; 37,3] | 3,4 [2,4; 6,1] | 19/20 |
| F4 nehéz | 6 | 20 | +26,5 [22,5; 30,6] | 2,0 [1,8; 2,2] | – | – | +43,7 [40,7; 46,7] | 2,8 [2,6; 3,0] | 20/20 |
| F4 nehéz | 8 | 20 | – (OH nincs) | – | – | – | +38,4 [35,2; 41,6] | 2,4 [2,2; 2,5] | – |

- **A KO előnye minden családon és méreten kimutatható.** A CI-k nem érik el a nullát, és a KO σ₅₀-je 250 példányból 249-en legalább akkora, mint a választott OH-é. A kivétel egy F4, p = 4-es példány.
- **A DW-oszlop a lánc végén elutasító sorrenddel készült.** A középső elutasítással a DW az F4-en a KO szintjére jön fel (2. rész). Ezt párosítva nem mértem.
- **A CI csak a példányok szórását fedi;** példányonként 200 (p = 7-en 100) zajhúzás van mögötte.

**Két ellenőrzés:**
- **Követi-e a tűrés a normált rést?** Példányonként σ₅₀ ≈ 0,3 · rés/s (medián; 10–90%: 0,13–0,69). Ez mindhárom felírásra áll; a rés az optimum és a legközelebbi versenytárs távolsága. Ezen alapul a lenti extrapoláció.
- **A normálás nem dönt.** Kapus normálással (|h| ≤ 1) minden σ₉₀ 2,4–3,7-szer kisebb (F3, p = 4–5), a sorrend és a KO/OH arány változatlan.

## 4. A cikk m = 1-es tünete (kvantálatlan példányok, OH λ = 16 vs KO)

A cikk szerint m = 1-en a D-Wave p ≤ 6-ig optimális, utána fölöslegesen elutasít párokat, kényszersértés nélkül. Ott minden pár elfogadása az optimum. Az alábbi számok ezért csak azokra a példányokra vonatkoznak, ahol az optimumban nincs elutasítás.
- A statikus oszlopok: p ≤ 10-en 27–30 példány a 30-ból, p = 19-en 6 a 10-ből.
- Az SA-oszlopok: az 5 magos tabu/SA-futás 3–5 ilyen példánya, példányonként 50 olvasással.

| p (változó) | OH(16): σ₅₀ | OH(16): P(opt) σ = 10⁻⁴ | OH(16): σ = 0,01 | KO: σ₅₀ | KO: P(opt) σ = 0,01 | neal-szerű SA, OH(16), olvasásonként | elutasított párok (SA) |
|---|---|---|---|---|---|---|---|
| 2 (4) | 1,5·10⁻⁴ | 61% | 24% | > 1 | 100% | 24% | 1,0 |
| 4 (8) | 6,3·10⁻⁵ | 30% | 6,7% | > 1 | 100% | 6% | 2,1 |
| 6 (12) | 4,3·10⁻⁵ | 14% | 1,5% | > 1 | 100% | 1,6% | 3,1 |
| 7 (14) | 3,7·10⁻⁵ | 8,5% | 0,7% | > 1 | 100% | 0,4% | 3,6 |
| 10 (20) | 2,6·10⁻⁵ | 1,9% | 0,2% | 0,79 | 100% | 0,4% | 5,1 |
| 19 (38) | 1,5·10⁻⁵ | 0% | 0% | 0,46 | 100% | 0% | 9,6 |

**Ha a közölt érték N olvasás legjobbja** (páronként független, véletlen elutasítással, P(opt) = 2^−p olvasásonként):

| p | 1 olvasás | 10 | 100 | 1000 |
|---|---|---|---|---|
| 4 | 6% | 48% | 100% | 100% |
| 6 | 1,6% | 15% | 79% | 100% |
| 7 | 0,8% | 8% | 54% | 100% |
| 8 | 0,4% | 4% | 32% | 98% |
| 10 | 0,1% | 1% | 9% | 62% |

- **A tünet típusa egyezik.** A zajos alapállapot és az SA vége is érvényes (a teljes térben σ = 0,01-nél 100%-ban), csak fölöslegesen elutasít.
- **Egy olvasással a tünet már p = 2-től jelentkezik.** σ ≈ 0,01-nél páronként pénzfeldobás, mert a döntő különbség (γ − Σβ) a normált tartomány kb. 3·10⁻⁴-e.
  - A neal-szerű SA zaj nélkül is ugyanezt adja. Oka a befagyás: a 16-os gát mellett a 10⁻³-as költségkülönbség a hőmérsékleti skálán láthatatlan.
- **A cikk kezdetéhez (p ≈ 7) kb. 100 olvasás legjobbja illik.** Ezt csak az olvasásonként független véletlen döntés adja (befagyás, illetve hőmérséklet és zaj együtt).
  - Egy programozáson belül befagyasztott zaj egymagában nem, mert minden olvasás ugyanazt a rossz alapállapotot adja.
  - A D-Wave-olvasások számát a cikk nem közli. A TabuSamplert 100-szor futtatta, a D-Wave-időt pedig „mintánként” adja meg, így az N ≈ 100 elfogadható olvasat. A p ≈ 7-es egyezés ezért illesztés, nem jóslat.
  - Ha egyetlen olvasás volt, a cikk p ≤ 6-os sikereihez σ_eff ≲ 4·10⁻⁵ kellene, ez a dokumentált hiba kb. 1/250-e.
- **A KO-t ez a tünet nem érinti:** σ = 0,01-nél p = 19-ig 100%. A λ = γmax választás az OH-t is 0,07–0,19-es σ₉₀-ig viszi (1. rész).
- **A pontos szimuláció és a közelítés egyezik.** Az OH(16)-ot itt az érvényes állapotokra szorítottam, mert a 2^(2p) tér p > 10-en nem számolható végig. p ≤ 10-en a teljes leszámolással egyezik: az átlaggörbék σ ≤ 0,01-en legfeljebb 0,027-tel, p ≥ 3-on 0,012-vel térnek el.
- **A kvantált m = 1-es példányokon** (az optimum ott sok párt elutasít):
  - az OH(16) σ₅₀-je 0,046–0,075, a KO-é 0,18–0,25 (p = 16–19);
  - a bitszintű SA 90–99%-ban érvényes (p ≥ 7), tehát kényszert is sért. A cikk itt mindkét megoldónál kényszersértést látott.

## 5. Ideális QAOA zajos fázisszögekkel

- **Beállítás:** 12 qubit, p = 4, 30 tesztpéldány.
- **A zaj:** ugyanaz a befagyasztott Gauss-hiba a programozott h- és J-együtthatókon, de az áramkör saját, kapus normálásában (s = max(|h|, |J|)). Minden rétegben ugyanaz, 50 húzás.
- **Rámpák:** σ = 0-n választva, σ-nként nem hangolva.
  - F3: a `lambda_penfair` nyers szabálya;
  - az F1-en és a DW-nél ugyanaz a rács és szabály a kiválasztó példányokon.
- **σ_rel90:** ahol a P(opt) a zajmentes érték 90%-ára esik.

| Család | Felírás | r | P(opt) σ = 0 | σ = 0,01 | σ = 0,032 | σ = 0,1 | σ_rel90 | Érvényes σ = 0 |
|---|---|---|---|---|---|---|---|---|
| F3 projekt | KM | 3 | 16,1% | 16,0% | 15,4% | 11,6% | 0,050 | 100% |
| F3 projekt | KM | 12 | 37,4% | 37,0% | 33,4% | 20,6% | 0,030 | 100% |
| F3 projekt | büntetőtagos, λ = γmax | 3 | 1,65% | 1,64% | 1,55% | 0,92% | 0,038 | 36% |
| F3 projekt | büntetőtagos, λ = 0,5 γmax | 12 | 16,0% | 15,5% | 12,2% | 4,2% | 0,018 | 56% |
| F3 projekt | DW, κ = 0,25 γmax | 3 | 10,0% | 10,0% | 9,5% | 6,5% | 0,042 | 89% |
| F3 projekt | DW, κ = 0,5 γmax | 12 | 31,9% | 30,9% | 24,9% | 10,6% | 0,019 | 94% |
| F1 cikk | KM | 3 | 48,6% | 48,4% | 47,0% | 37,4% | 0,057 | 100% |
| F1 cikk | KM | 12 | 85,8% | 84,3% | 74,3% | 45,8% | 0,025 | 100% |
| F1 cikk | büntetőtagos, λ = 16 | 3 | 6,9% | 6,8% | 6,4% | 3,8% | 0,038 | 38% |
| F1 cikk | büntetőtagos, λ = 16 | 12 | 37,0% | 36,7% | 34,3% | 22,0% | 0,036 | 89% |
| F1 cikk | DW, κ = 0,25 γmax | 3 | 37,6% | 37,5% | 36,1% | 25,2% | 0,048 | 91% |
| F1 cikk | DW, κ = 0,25 γmax | 12 | 72,9% | 71,9% | 65,6% | 41,7% | 0,032 | 96% |

- **A QAOA a pontatlanságot jobban bírja, mint az alapállapot.** Ugyanebben a kapus normálásban a statikus alapállapot σ₉₀-e az F3, p = 4-en 0,005–0,01. A QAOA relatív tűrése ennek 2–10-szerese. Kis mélységnél a P(opt)-ot nem a finom energiakülönbségek döntik el.
- **Mélyebb áramkör, kisebb tűrés:** r = 12-n 0,018–0,036, r = 3-on 0,038–0,057.
- **A felírások relatív tűrése közel azonos:**
  - KM: 0,025–0,057;
  - büntetőtagos: 0,018–0,050;
  - DW: 0,019–0,048.

  A KM előnye tehát a nyers P(opt)-ban van, nem a pontatlanság tűrésében.
- **A kapus úton a szöghiba kalibrációs kérdés.** A projekt hardveres futásaiban a dekoherencia és a kapuhiba dominált: az érvényes arány r = 3-on 26–38% volt.

## 6. A cikk saját beállításai és a tabukeresés

**Az F1 kis példányain** (a cikk kvantált beállítása, m = 2, 30 tesztpéldány). A QAOA-nál mintánkénti, a klasszikus módszereknél újraindításonkénti P(opt):

| Módszer | p = 4 (12 qubit) | p = 5 | p = 6 | p = 7 |
|---|---|---|---|---|
| véletlen érvényes tipp | 3,7% | 3,3% | 1,0% | 1,2% |
| 1-opt (kiosztásszintű, véletlen kezdés) | 87,6% | 92,0% | 80,5% | 89,2% |
| SA (kiosztásszintű, 3000 lépés) | 100% | 100% | 100% | 100% |
| SA bitszintű, neal-szerű, 1000 söprés, OH(16) | 58,2% | 71,1% | 48,5% | 76,7% |
| tabu (saját), OH(16), 100 lépés | 100% | 100% | 99,5% | 99,7% |
| tabu, 1000 lépés | 100% | 100% | 100% | 100% |
| KM-QAOA, r = 3 / 12 | 48,6 / 85,8% | 60,4 / 83,8% | 38,6 / 74,5% | 59,1 / 84,3% |
| büntetőtagos QAOA λ = 16, r = 3 / 12 | 6,9 / 37,0% | 6,6 / 45,4% | 2,2 / 25,3% | – |
| … érvényes, r = 3 / 12 | 38 / 89% | 30 / 86% | 24 / 81% | – |
| DW-QAOA, r = 3 / 12 | 37,6 / 72,9% | 45,6 / 75,3% | 24,9 / 59,0% | 36,5 / 73,1% |
| … érvényes, r = 3 / 12 | 91 / 96% | 91 / 96% | 87 / 95% | 81 / 92% |

- **A cikk kvantált kis példányai könnyűek.** Az 1-opt 80–92%-ot ad, a tabu és a SA kb. 100%-ot. Ebben szerepe van a csatornafüggetlen β miatti m!-szoros degenerációnak is.
- **A QAOA-felírások sorrendje:**
  - a KM-QAOA r = 12-n mintánként 75–86%;
  - a cikk λ = 16-os büntetőtagos QAOA-ja ugyanott 1,8–2,9-szer kevesebb, r = 3-on 7–18-szor;
  - a DW-QAOA a kettő között van.
- **Mintavételi zaj (N₉₉, p = 4), hány minta kell legalább egy optimumhoz 99%-kal:**
  - KM r = 12: 3, KM r = 3: 7;
  - DW r = 12: 4;
  - büntetőtagos r = 12: 10, büntetőtagos r = 3: 65;
  - tabu: 1 újraindítás.
- **Az egybites, bitszintű SA az OH(16)-on 49–77%-on megreked,** pedig pontos együtthatókkal fut. A csatornaváltás a 16-os gáton át vezet; a tabu ezt kikerüli.
- **A kvantált m = 1-es példányokon a bitszintű SA már kényszert is sért** (érvényes 90–99%, p ≥ 7). A cikk erről az esetről azt írja, hogy mindkét megoldó sértett kényszert. A saját tabum itt nem sért.

**A cikk méretein (saját tabu, λ = 16, 5 példány × 50 újraindítás, újraindításonként):**

| Eset | Változók | 100 lépés | 1000 lépés | 10 000 lépés |
|---|---|---|---|---|
| m = 1, kvantált, p = 2–19 (optimum: 2^p leszámolás) | 4–38 | 100% | 100% | 100% |
| m = 1, kvantálatlan, az optimumban nincs elutasítás, p = 2–19 | 4–38 | 100% | 100% | 100% |
| m = 1, kvantálatlan, az optimum elutasít egy vagy két párt (10 példány, p = 5–19) | 10–38 | 66–100% | ugyanaz | ugyanaz |
| m = 19 (optimum 0), p = 2–9 | 40–180 | 100% | 100% | 100% |
| m = 19, p = 10 / 12 / ≥ 14 | 200–380 | 94–96 / 17–19 / 0% (érvénytelen) | 100% | 100% |
| m = 10, kvantált, p ≤ 19 (p > 10: legjobb ismert) | 22–209 | 96–100% | 100% | 100% |
| m = 10, kvantálatlan, p = 11 / 14 / 19 (legjobb ismert) | 121–209 | 73 / 13 / 0% | 92 / 59 / 2% | 92 / 86 / 13% |

- **Ahol hibázik:** a kvantálatlan m = 1-en csak ott (66–100%), ahol az én generátoromban az optimum elutasít egy párt. Ilyenkor rossz párt utasít el, és a nagyobb keret sem segít: két pár cseréje két, egyenként 16-os gáton át vezet.
  - Ahol minden pár elfogadása az optimum (mint a cikkben), ott p = 19-ig 100%.
  - A cikk TabuSamplerének p = 17–18-as hibáját ez tehát nem adja vissza.
- **A kvantálatlan m = 10, p > 10 eset** a 10⁻¹⁰ körüli költségkülönbségek miatt nehéz. Itt a „legjobb ismert” az összes saját futás minimuma, nem bizonyított optimum.

## 7. Extrapoláció a cikk méreteire (50–250 változó)

Ahol a rés zárt alakban vagy leszámolással pontos (m = 1: 2^p; m ≥ p: az optimum 0), ott a normált rés OH(16)-ra és KO-ra (medián, 5 példány):

| Eset | OH(16) rés/s | KO rés/s | OH(16) büntetési rés/s | becsült σ₅₀ ≈ 0,3 · rés/s (OH / KO) |
|---|---|---|---|---|
| kvantált, m = 1, p = 7–19 | 0,12 | 0,39–0,53 | – | 0,04 / 0,12–0,16 |
| kvantált, m = 19, p = 19 (380 változó) | 0,052 | 0,78 | 0,42 | 0,016 / 0,23 |
| kvantálatlan, m = 1, p = 7–19 | 1,5–2,7·10⁻⁴ | 4,5–8 | – | 4,5–8·10⁻⁵ / > 1 (mért, 4. rész: 1,3–3,6·10⁻⁵ / 0,34 – > 1) |
| kvantálatlan, m = 10–19, p ≥ 5 | 10⁻¹¹–10⁻¹⁰ | 10⁻⁶–10⁻⁵ | 0,44–0,89 | 10⁻¹¹–10⁻¹⁰ / ~10⁻⁶ |

- **Ez extrapoláció,** a 3. rész arányával; a 10–90%-os sáv kb. kétszeres mindkét irányban.
- **Ahol mérni is tudtam, az extrapoláció optimistának bizonyult,** ezért csak felső becslés:
  - m = 1, kvantálatlan: 2–4-szer;
  - m = p = 19, kvantált: a 8. részben a P(opt) σ = 0,005-nél már csak 3%, a becsült σ₅₀ 0,016.

  Sok, egyformán közeli versenytárs mellett a tűrés a résnél gyorsabban fogy.
- **Mit jelent a dokumentált σ ≈ 0,01–0,02 mellett:**
  - a kvantált esetben az OH(16) m = p = 19-en optimalitásban már σ = 0,005-nél elbukik (8. rész). A KO-t ezen a méreten nem mértem; a 0,23-as becslése felső becslés;
  - a kényszersértés küszöbét az arány-extrapoláció erősen túlbecsüli (0,3 · 0,42 ≈ 0,13). m = 19-en egy bitforgatás 38 zajos tagot érint, és kb. 380 egybites hibahely van. Közvetlenül mérve (tabu a zajos QUBO-n, 8. rész) a küszöb σ ≈ 0,015–0,02;
  - kvantálatlanul m ≥ 2-n semmilyen felírás nem bírja.

## 8. Kényszersértés a cikk méretein (zajos QUBO, tabukereséssel)

A kvantált és a kvantálatlan cikk-példányokon (λ = 16), ahol az optimum 0 (m ≥ p), a zajos OH-QUBO legmélyebb talált állapota. A keresés 20 véletlen kezdésből és az ismert optimumból indul, 2000 lépéssel, σ-nként 30 zajhúzással, 3 példányon. A cella formája: érvénytelen arány / P(opt).

| Eset (változók) | σ = 0,005 | 0,01 | 0,015 | 0,02 | 0,03 | 0,05 |
|---|---|---|---|---|---|---|
| kvantált, m = 19, p = 5 (100) | 0 / 100% | 0 / 93% | 1 / 86% | 18 / 66% | 92 / 6% | 100 / 0% |
| kvantált, m = 10, p = 10 (110) | 0 / 97% | 0 / 46% | 0 / 17% | 0 / 9% | 0 / 3% | 24 / 0% |
| kvantált, m = 19, p = 10 (200) | 0 / 93% | 0 / 51% | 1 / 29% | 38 / 14% | 100 / 0% | 100 / 0% |
| kvantált, m = 19, p = 19 (380) | 0 / 3% | 0 / 0% | 13 / 0% | 94 / 0% | 100 / 0% | 100 / 0% |
| kvantálatlan, m = 19, p = 10 (200) | 0 / 4% | 0 / 4% | 0 / 3% | 33 / 1% | 100 / 0% | 100 / 0% |
| kvantálatlan, m = 19, p = 19 (380) | 0 / 0% | 0 / 0% | 18 / 0% | 92 / 0% | 100 / 0% | 100 / 0% |

- **A kényszersértés a csatornaszámmal együtt jelenik meg.**
  - σ = 0,01-nél egyik esetben sincs;
  - m = 19-en σ ≈ 0,015–0,02-nél kezdődik, ez a szövegben közölt δh ≈ 0,01 1,5–2-szerese;
  - m = 10-en csak σ ≈ 0,05 körül. A cikk m = 10-es, nagyobb p-s sértéseit ez nem adja vissza; p > 10-et itt nem mértem.
- **A logikai szinten a normálás az oka.** A one-hot regiszter h-mezői kb. (m − 1)λ/2-vel nőnek, és a |h| ≤ 4-es normálás ezekhez igazodik. Így m = 19-en a büntetési rés a tartomány kb. 0,44-ére, a költségrés kb. 0,05-ére szorul.
  - A |h| ≤ 4 tartományt feltételeztem, a D-Wave oldala nem erősítette meg.
  - Beágyazás után a h a láncok mentén szétoszlik, és ez a képet megváltoztathatja.
- **Az optimalitás ennél jóval kisebb σ-nál elvész:** m = 19, p = 19-en σ ≥ 0,0075-nél sosem optimális (de érvényes).
- **Ha σ ≈ 0,015–0,02, ez összeegyeztethető a cikk megfigyelésével,** hogy m = 19-en a D-Wave sok kényszert sértett, a tabu viszont nem.
- **A KO-ban ilyen sértés nincs,** mert ott a kényszer nincs a programozott függvényben.

## 9. Összevetés a cikk közölt D-Wave-eredményeivel

- **Forrás:** Nemkin, Alghazali, Cinkler, Friedl, Kabódi, *Experiments with QUBO on D-Wave* (2025). Az oldalszámok a 8 oldalas PDF-re vonatkoznak; a szövegkivonat: `review_checks/nacfk.txt`.
- **Mit közöl a cikk?** A D-Wave- és a tabueredmények főleg ábrákon (log-skálás célfüggvény-érték a változószám függvényében) és szöveges leírásban jelennek meg. Táblázatos szám alig van.
  - Az ábrák pontértékei a szövegkivonatból nem olvashatók ki, ezért nem becsültem őket.
  - Az összevetés a szöveges állításokra épül.
- **A példányok:** a cikk tesztpéldányainak fájljai nem álltak rendelkezésre. A generátort rekonstruáltam (F1, F2), és beállításonként 3–30 példányt futtattam a cikk egyetlen példánya helyett.
- **A jelölés:**
  - ✔ összemérhető (ugyanaz a jelenség, ugyanaz vagy közeli beállítás);
  - ◐ részben összemérhető;
  - ✘ nem összemérhető, illetve nem reprodukálja.
- **Minden saját eredmény szimuláció,** nem hardveres futás.

| # | A cikk közlése (hely) | Saját eredmény, a legközelebbi beállításon | Összemérhető? |
|---|---|---|---|
| 1 | **Beállítás.** p, m = 1…19, kombinációnként egy példány; β ~10⁻⁹…10⁻⁵, γ ≈ 0,002127, λ₂ = 16 (3. o., 3. fejezet). | F2: ugyanaz a képlet, γ és λ, beállításonként 3–30 maggal. A β-eloszlás farka nehezebb: m = 1-en a példányok 0–40%-ában egy-két pár elutasítása optimális, a cikkben ilyen nincs; ezeket kiszűrtem. | ◐ a generátor rekonstrukció, a példányok nem azonosak |
| 2 | **Kvantált beállítás.** β → 1…5, γ = 15, λ₂ = 16; „a DWaveSampler legfeljebb 4 bites pontosságú” (7. o., 5. fejezet). | F1, m = 2, p = 4–7, OH(16): b₉₀ = 5 bit, 4 biten P(opt) 43–80%. KO: b₉₀ = 3 bit, 4 biten 98–100%. DW: 4 bit. | ◐ más méret (m = 2, p ≤ 7); a zajos alapállapotot mértem, nem D-Wave-mintát |
| 3 | **m = 1, kvantálatlan, D-Wave:** p ≤ 6-ig optimális, utána fölöslegesen elutasít párokat; kényszersértés nincs (5. o., 4.1, 4. ábra). | Statikus OH(16), σ = 0,01: P(opt) 24% (p = 2), 1,5% (p = 6), 0,2% (p = 10), az érvényes arány 100%. Neal-szerű SA: olvasásonként ≈ 2^−p. 100 olvasás legjobbja: 79% (p = 6), 54% (p = 7), 9% (p = 10). | ◐ a tünet típusa egyezik. A p ≈ 7-es kezdet csak N ≈ 100 olvasás feltevésével jön ki, ezt a cikk nem közli, tehát illesztés |
| 4 | **m = 1, kvantálatlan, TabuSampler:** p ≤ 16-ig optimális, p = 17–18-on pontosan egy fölösleges elutasítás, p = 19-en optimális (5. o., 4.1). | Saját tabu az elutasítás nélküli optimumú példányokon: p = 2–19-en 100%, 100 lépéstől. | ✘ nem reprodukálja; saját implementáció, lépésszám-keret a 20 ms helyett |
| 5 | **m = 19, kvantálatlan, D-Wave:** a nagyobb példányokon nem optimális, és kényszert sért: több csatorna egy párra, vagy se csatorna, se elutasítás (6. o., 4.2, 5. ábra). | Zajos OH(16), tabu a zajos QUBO-n, az érvénytelen arány σ = 0,01 / 0,02 / 0,03-nál: p = 10 (200 változó) 0 / 33 / 100%, p = 19 (380 változó) 0 / 92 / 100%. P(opt) ≤ 4% minden σ ≥ 0,005-nél. | ◐ összeegyeztethető, ha σ ≈ 0,015–0,02; a heurisztikus alapállapotot pontos eseteken ellenőriztem. Hogy hol kezdődik a „nagyobb”, az ábráról nem olvasható ki |
| 6 | **m = 19, kvantálatlan, TabuSampler:** mindig optimális (6. o., 4.2). | Saját tabu: p ≤ 9-en 100% már 100 lépéssel; p ≥ 10-en 100% 1000 lépéstől (100 lépéssel p ≥ 14-en 0%). | ✔ minőségileg; a keret eltér |
| 7 | **m = 10, kvantálatlan, TabuSampler:** p ≤ 17-ig egyenletes elosztás, p = 18–19-en egyenetlen (6. o., 4.3, 6. ábra). | Saját tabu, a legjobb ismert megoldáshoz mérve: p = 11 / 14 / 19-en 92 / 86 / 13% (10 000 lépés). | ✘ nincs bizonyított optimum; a cikk elosztást ír le, nem optimalitást |
| 8 | **m = 10, kvantálatlan, D-Wave:** a nagyobb eseteken kényszersértés, üres és túlterhelt csatornák (6–7. o., 4.3). | A kvantálatlan m = 10-et nem mértem. A kvantált m = 10, p = 10-en (110 változó) a sértés csak σ ≈ 0,05-től jelenik meg (σ = 0,05: 24%, σ ≤ 0,03: 0%). | ✘ a legközelebbi beállításon nem reprodukálja; nagyobb p-t nem mértem |
| 9 | **Kvantált m = 1:** a két megoldó hasonló eredményt ad, és mindkettő elutasít és kényszert sért (8. o., 5. fejezet). | Saját tabu: p ≤ 19-ig 100% optimális, sértés nélkül. Neal-szerű SA: 90–99% érvényes (p ≥ 7), P(opt) 86–92%. Statikus OH(16): σ₅₀ = 0,046–0,075 (p = 16–19). | ◐ az SA sértése egyezik, a tabué nem |
| 10 | **Kvantált m = 10:** kis eseteken D-Wave ≈ tabu; a nagyobbakon a D-Wave kényszert sért, a tabu nem (8. o.). | Saját tabu: 100% 1000 lépéstől (p > 10-en a legjobb ismerthez mérve). Zajos statikus, p = 10: sértés csak σ ≈ 0,05-től. | ◐ a tabu-rész egyezik, a D-Wave-rész csak σ ≈ 0,05 mellett |
| 11 | **Kvantált m = 19:** a tabu a triviális optimumot adja, a D-Wave sok kényszert sért (8. o.). | Saját tabu: 100% 1000 lépéstől. Zajos statikus, p = 19 (380 változó): az érvénytelen arány 13% (σ = 0,015) és 94% (σ = 0,02); p = 10-en 38% (σ = 0,02). | ◐ összeegyeztethető, ha σ ≈ 0,015–0,02 |
| 12 | **Futásidők:** a tabu kb. 2,1 s (100 futás × 20 ms); QPU-programozás 15,76 ms, mintánként 20 µs hűtés és 20,58 µs késleltetés; beágyazási idők (3–4. o., 1–2. ábra). | Nincs saját időmérés (szimuláció). | ✘ nem összemérhető |
| 13 | **Az 1., a 3. és a 4–8. ábra célfüggvény-értékei** (3–8. o.). | Nem olvasható ki pontosan; nem becsültem. | ✘ nincs számszerű összevetés |

**Összegezve:**
- **Az összemérhető vagy részben összemérhető sorok egy része összeegyeztethető, ha az effektív együtthatóhiba σ ≈ 0,015–0,02.** Ilyen az m = 1-es fölösleges elutasítás, ha 100 olvasás legjobbját közölték, és az m = 19-es kényszersértés.
- **Két megfigyelést nem reprodukál a modell:**
  - az m = 10-es D-Wave-sértéseket;
  - a TabuSampler m = 1-es, p = 17–18-as hibáját.
- **A cikk ábráinak számértékeivel közvetlen összevetés nem készült.**

## Korlátok

- **A „tökéletes megoldó” statikus modell.** Nincs benne hűtési dinamika, hőmérséklet, beágyazás és láncerősség.
  - Az auto_scale a láncerősséget is a tartományba szorítja, ez az OH és a DW képét megváltoztatná.
  - A cikk m = 1-es p ≤ 6-os sikereit egy olvasásra ez a modell nem adja vissza. Csak úgy jönnek ki, ha olvasásonként független döntést és kb. 100 olvasás legjobbját feltételezem; ezt a cikk nem közli.
- **A 380 változós alapállapot heurisztikus.** A 2^380-as teret nem lehet végigszámolni, ezért a zajos QUBO-n tabukeresés fut, az ismert optimumból is indítva. Ha talál az optimumnál mélyebb állapotot, az biztosan nem az optimum, de egy még mélyebb érvényes állapotot elvileg elvéthet.
- **A zajmodell egyszerű:** független, azonos σ a h-ra és a J-re, egy programozáson belül befagyasztva. A σ-skálát a D-Wave szövege adja (δh ≈ 0,01, a D-Wave 2X-re). Az Advantage-ra nincs közölt szám, és a kényszersértés küszöbe (≈ 0,015–0,02) éppen ebbe a sávba esik.
- **A KO nem annealer-felírás.** Azt feltételezi, hogy a keverő tökéletesen tartja a kényszert. D-Wave-en ilyen XY-keverés nincs.
  - A kapus úton a kingstonon r = 3-on az érvényes arány csak 26–38% volt.
  - A KO tűrése ezért nem azt jelenti, hogy a KM-QAOA megoldaná a cikk problémáját.
  - A 2. hullám szerint pontos együtthatókkal a büntetőtagos felírás klasszikusan jól megy (bSB nyersen 87–94%). A gond az analóg pontosság, nem maga a büntetőtag.
- **Méretek:**
  - pontos leszámolás legfeljebb 21 bitig (m = 2: F1-en p ≤ 7, F3-on p ≤ 6, F4-en p ≤ 6, a DW és a KO p = 8-ig);
  - m = 1-en p ≤ 19, az OH érvényesre szorítva;
  - az 50–250 változó extrapoláció.
- **A példánygenerátor rekonstrukció.**
  - A nyomtatott β-képlet nem egyértelmű.
  - A kvantálatlan β-eloszlásom farka nehezebb a cikkénél: az m = 1-es példányok 0–40%-ában (méretenként) egy vagy két pár elutasítása optimális, a cikkben egyik sem. A cikkel összevető számokat ezért ezekre szűrtem.
  - A csatornafüggetlen β miatt az F1-ben m! átcímkézett optimum van, ez a P(opt)-ot növeli.
  - Méretenként 30 tesztpéldány, a cikkben egy.
- **A tabukeresés saját megvalósítás,** egybites, tabuhossz min(20, n/4), lépésszám-keret a 20 ms helyett. Nem a D-Wave TabuSampler (MST2); az eltérések ebből is jöhetnek.
- **A λ- és κ-választás a büntetőtagosnak kedvez** (a kiválasztó példányok σ₉₀-e). A kapus normálásban minden tűrés 2,4–3,7-szer kisebb.
- **A DW fő táblája (2. rész) és a DW-QAOA (5–6. rész) a lánc végén elutasító sorrenddel készült.** A középső elutasítást csak a statikus ellenőrzés mérte.
- **A |h| ≤ 4-es D-Wave-tartományt feltételeztem.** A D-Wave hibaoldala ezt nem közli. Beágyazás után a h a láncok mentén szétoszlik.

## Önellenőrzés

- **`hc_selftest.py`** (a `hc_core.py` utolsó módosítása után újrafuttatva, OK):
  - mindhárom felírás energiatáblája az érvényes állapotokon egyezik a `d2d_v2.all_costs`-szal (6 példány, m = 1–3);
  - a darabolt, metszéses keresés megegyezik a nyers erővel;
  - a λ_min- és κ_min-bisekció helyes;
  - az `exp5` pilot visszajön: OH 85,9% (ott 85,9%), KO 100% (ott 99,9%).
- **`qaoa_hid.py --selftest`** (OK):
  - a KM r = 1 visszaadja a `fixed_ramp.json` 0,098953-ját;
  - az X-keverős szimulátor egyezik a `d2d_v3.Pen3`-mal (1,4·10⁻¹⁷);
  - a `lambda_penfair` r = 3-as teszt-átlagai 10⁻⁹-en belül visszajönnek.
- **`tabu_cikk.py --selftest`** (OK): QUBO-energia, tabu-könyvelés, kis példány.
- **`noisy_tabu_check.py`, `noisy_tabu_check2.py`** (a 8. rész zajos tabuja). Ugyanazokkal a zajhúzásokkal, leszámolható m ≥ p eseteken (20–21 bit), a tabu besorolása (érvénytelen / optimális / érvényes, de nem optimális) egyezik a pontos alapállapotéval:
  - p = 4, m = 4: 270 húzásból 270, itt sértés nincs;
  - p = 2, m = 9 és p = 3, m = 6: 160 húzásból 160, az érvénytelen arány 0–90%.

  A 380 változón 5-szörös lépés- és kezdésszámmal a 10 próbahúzás (σ = 0,015 és 0,02) besorolása változatlan; az energia néhol kissé mélyebb lett.
- **Az érvényesre szorított OH(16)** p ≤ 10-en egyezik a teljes leszámolással (4. rész).

## Eltérések a tervtől

- **F2, m = 2:** csak p = 4–5 (a terv p = 6-ig szólt), mert a σ-rács itt 37 pontos.
- **F2, m = 1:** a terv p = 2–10-et írt; a 4. rész p = 19-ig megy, p > 10-en érvényesre szorított OH-val.
- **F4, p = 8:** csak DW és KO (az OH 24 bit).
- **Utólag került be:**
  - a zajos QUBO-n futó tabu (8. rész), mert az arány-extrapoláció a kényszersértési küszöböt rosszul becsülte;
  - a DW értéksorrendjének ellenőrzése;
  - a „legjobb N olvasásból” számítás.
  - a párosított CI-tábla és a cikk közölt eredményeivel való összevető tábla (9. rész), a kritikai átnézés kérésére.

## A beszámolóba (5 sor)

1. A csak-költség felírás (a kényszert a keverő tartja) a cikk és a projekt példányain 2–3,6-szor nagyobb analóg együttható-hibát bír ki, mint a one-hot büntetőtagos (σ₉₀ ≈ 0,03–0,13 vs 0,01–0,06); a domain-wall értéksorrendtől függően a kettő között van.
2. A cikk λ = 16-ja a kvantált példányokon kb. felezi a tűrést, a kvantálatlan m = 1-eseken négy nagyságrenddel rontja; kvantálatlanul m = 2-n egyik felírás sem bírja a dokumentált ~1%-os hibát.
3. A cikk m = 1-es tünete (fölösleges elutasítás) és m = 19-es kényszersértései összeegyeztethetők ezzel a modellel (az utóbbi σ ≈ 0,015–0,02 mellett), az m = 10-es sértések nem.
4. Pontos együtthatókkal a saját tabukeresés a cikk méretein (≤ 380 változó) kevés lépésből optimális, néhány kvantálatlan esettől eltekintve.
5. Az ideális 12 qubites QAOA (r ≤ 12) 1%-os fázisszög-hibánál legfeljebb 3%-ot veszít, a csak-költség felírás előnye pedig feltételezi, hogy a keverő tartja a kényszert, ami a valódi gépen r = 3-on csak 26–38%-ban teljesült.

## Fájlok

- **Mag és önellenőrzés:** `hc_core.py`, `hc_selftest.py`.
- **Futtatók és kimeneteik:**
  - `static_sweep.py` → `static_results.json` (statikus elemzés);
  - `symptom.py` → `symptom.json` (m = 1-es tünet);
  - `paper_grid.py` → `paper_grid.json` (normált rés a cikk rácsán);
  - `qaoa_hid.py` → `qaoa_select.json`, `qaoa_noise.json`, `qaoa_paper.json` (a `--selftest` is itt);
  - `tabu_cikk.py` → `tabu_small.json`, `tabu_paper.json`;
  - `noisy_tabu.py` → `noisy_tabu.json` (kényszersértés a zajos QUBO-n a cikk méretein);
  - `dw_order_check.py` → `dw_order_check.json` (a DW értéksorrendje);
  - `noisy_tabu_check.py`, `noisy_tabu_check2.py` → `noisy_tabu_check.json`, `noisy_tabu_check2.json` (a zajos tabu ellenőrzése).
  - `paired_ci.py` → `paired_ci.json` (párosított összevetés, 3. rész).
- **Táblák és összefoglaló számok:** `report.py` → `tablak.md`, `summary.json`.
- **Naplók:** `*.log`.
