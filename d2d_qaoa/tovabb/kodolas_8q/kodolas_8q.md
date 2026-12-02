# Kompakt, 8 qubites kódolás kontra 12 qubites one-hot KM

2026-11-29 · szimuláció és előre rögzített hardverjóslat, hardverre nem ment semmi · a kritikai review 6. védési kérdése (`kritikai_review_20261124.md`, „Miért one-hot, 12 qubittel?”)

## Röviden

- **Van jelölt: a (c) 8 qubites KM, r = 3.** Bináris kód (00 = elutasítás), kényszermegőrző 3 szintű keverő.
  - **Jósolt nyers P(opt) a gépen:** 7,7% a három csomagpéldányon, és 7,7% mind a 30 tesztpéldányon is (26/30 a 6,25% fölött, a legkisebb 5,2%). A modell az M1, a 8. futás kalibrációjával. A FakeKingston-modell a 3 példányon 8,2%-ot ad.
  - **A 12 qubites KM r = 3 ugyanígy számolva:** 4,8% (3 példány) és 4,7% (30 példány, 2/30 a 6,25% fölött). A Q1 ugyanezen az áramkörön 4,54%-ot mért.
- **Honnan jön a többlet?** Csak a hardverköltségből, mert ideálisan a (c) eloszlása **pontosan azonos** a 12 qubites KM-ével (1,8·10⁻¹⁶).
  - 282 CZ a 393 helyett, 13,4 µs a 16,0 helyett, 8 mért qubit a 12 helyett.
  - Az érvényes arány 78% a 38% helyett. Részben azért, mert a 8 qubites zajpadló is magasabb (31,6% vs 2,0%).
- **A jóslat nem robusztus.** Ha a gép úgy tér el az M1-től, mint a Q1 út-keverőjénél (az egyetlen eddigi új szerkezetű, kevesebb CZ-s áramkörnél), a jelölt kb. 6,5%-ot ad. A D1 küszöbe a tervezett lövésszámmal 6,65%, így ez NEM DÖNTHETŐ lenne.
- **8 qubiten a büntetőtagos QAOA is felzárkózik.**
  - Ideálisan r = 6-on 14,1% (bináris) és 15,8% (domain-wall), a 12 qubites büntetőtagos 5,1%-a helyett.
  - Zajosan a bináris r = 6 7,2% (M1), illetve 6,7% (FK); 10 példányon 7,35%.
  - A KM-előny 8 qubiten kicsi: r = 3-on 7,7%, a legjobb büntetőtagos 7,2%.
- **(d) domain-wall = bináris kód más címkézéssel:** az egyik qubit X-tükrözésével pontosan azonos (1,7·10⁻¹⁶), de az elutasítás helyett egy csatorna kerül a tiltott állapottal szemközti sarokba.
  - Büntetőtagosként ideálisan jobb a (b)-nél.
  - Rétegenként viszont 24 ZZ kell 12 helyett, ezért drágább.
- **(c) CZ-költsége nem túl nagy, nem hagytam ki.** A 3 szintű keverő regiszterenként egy kétqubites unitér (≤ 3 CZ).
- **Alapvonalak:** mind a 30 tesztpéldányon egyedi, nem elutasító az optimum, így az elutasítás nélküli véletlen tipp pontosan 6,25%, az egyenletes érvényes tipp 1/81. A kiválasztó halmazon egy példány (1007) optimuma elutasít.
- **Csomag beküldésre kész, v2 (a független review után, hardveradat előtt):** `csomag/`, 3 kar, 3 példány, a c8_r3 15 360 lövés/példány, becsült elszámolt idő 19,5 s. A D1 ereje valódi 6,5%-nál 70%, 6,8%-tól > 99%.
  - `terv_v2.md` SHA-256: `98982002fe275a08ba1cdedd05baf3dc2ffc03f213e09f4529ceac11cf6d0c58`
  - `predictions.json` (v2) SHA-256: `bb68f1d226737845648094c471779a387368e898a9ff4681ff3220ed7f12f3bd`
  - v1 (megmarad): `terv.md` `59423db40a01e0b6b536e16cb9e21f52f3113d16b6c3dca0f62d8f6f655b42b4`, `predictions_v1.json` `9d87302563380c2dab1bba130affbc876cf7310e2b55d28b259f5a35f4b7d73a`
- **Klasszikus előnyt ez sem jelent.** Az 1-opt lokális keresés egy újraindítása 35,8%-ot ad.

## A kódolások

A k. pár két qubitje: a = 2k, b = 2k+1.

| | qubit | kód (ch0 / ch1 / elutasítás; tiltott) | költség-ZZ / réteg | büntető-ZZ | keverő | kezdés |
|---|---|---|---|---|---|---|
| (a) one-hot KM (projekt) | 12 | 100 / 010 / 001 | 12 | – | XY-gyűrű (sorozatos, 3 él) | W |
| (b) bináris + büntetőtag | 8 | 10 / 01 / 00; 11 | 12 | 4 (λ·x_a·x_b) | X | \|+⟩ |
| (c) bináris, KM | 8 | 10 / 01 / 00; 11 | 12 | – | 3×3 keverő a {00, 10, 01} altéren, regiszterenként 1 kétqubites unitér | (\|00⟩+\|10⟩+\|01⟩)/√3 |
| (d) domain-wall + büntetőtag | 8 | 00 / 10 / 11; 01 | 24 | 4 (λ·x_b·(1−x_a)) | X | \|+⟩ |

- **A költség kvadratikus marad.** A négyzet három csúcsán minden opció-indikátor affin a két bitben. 00 = elutasítással a 8 qubites QUBO pontosan a one-hot QUBO, amelyből a menekülő bitet kiküszöböltük (x_ref = 1 − x_0 − x_1): ugyanaz a 12 ZZ, csak a Z-tagok változnak.
  - Ha egy csatorna kerül a 00-ba, annak a csatornának páronként 4 ZZ-je lesz. Ez a domain-wall 24-e.
- **A tiltott állapot költsége az affin kiterjesztés:** C(11) = C(10) + C(01) − C(00), vagyis −γ_k plusz interferencia. A büntetésnek ezért a γ fölé kell mennie. λ = 0,5 γmax-nál a büntetett minimum 40 példányból 8 (bináris), illetve 5 (domain-wall) esetben érvénytelen, 0,75 γmax-nál 2, illetve 1 esetben, 1 γmax-tól egyben sem.
- **A (c) keverője** a one-hot KM 3×3 mátrixa (`CP3.mixer(β, 'seq')`), a |11⟩-en fázissal kiegészítve. A költséget a 12 qubites KM normálásával (`CP3.scale`) adom, így a projekt cp_seq rámpája változatlanul átvehető, új hangolás nem kell.
- **Ellenőrzések** (`selftest8.py` → `selftest8.json`):
  - a költség a 81 érvényes állapoton egyezik a `V.all_costs`-szal (0 eltérés, 40 példány × 3 kód);
  - az Ising-alak egyezik a QUBO-val;
  - a (c) áramkör statevectora egyezik a CP3-mal (1,8·10⁻¹⁶, szivárgás 1,3·10⁻¹⁵);
  - a Pen8 egyezik az áramkörrel (2,8·10⁻¹⁶);
  - dw ≡ binB X-tükrözéssel (1,7·10⁻¹⁶).

## Ideális P(opt), r = 1–6 (30 tesztpéldány)

**Rámpák:**
- (a) és (c): a projekt cp_seq rámpája (`results_v3/ramp_selection.json`).
- (b) és (d): minden (r, λ)-ra a rámpa a 10 kiválasztó példányon, az energiaszabállyal (`V3.select_ramp_full`). Utána a λ:
  - a **nyers** szabály szerint (a projekté): a kiválasztó halmaz legjobb nyers P(opt)-ja;
  - az **utószűrt** szabály szerint (`results_lambda`): a legjobb P(opt | érvényes).
- **λ-rács:** 0,5 / 0,75 / 1 / γmax+1 / 1,25 / 1,5 / 2 / 2,5 / 3 / 4 · γmax. Lefelé a 0,5-ig bővítettem, mert a `results_lambda` szerint a rács alsó széle nyer.

| r | (a) = (c) KM | (c), pontos 3×3 keverővel | (b) nyers szabály: λ / P(opt) / érvényes | (b) utószűrt szabály: λ / P(opt) / utószűrt / érvényes | (d) nyers szabály: λ / P(opt) / érvényes | (d) utószűrt szabály: λ / P(opt) / utószűrt / érvényes |
|---|---|---|---|---|---|---|
| 1 | 8,0 | 7,5 | 0,5 / 3,2 / 40 | 0,5 / 3,2 / 8,3 / 40 | γmax+1 / 2,6 / 87 | 0,5 / 2,5 / 3,4 / 74 |
| 2 | 10,6 | 9,3 | 0,75 / 4,6 / 66 | 0,5 / 3,8 / 9,7 / 40 | 0,75 / 4,3 / 92 | 0,5 / 4,5 / 5,3 / 86 |
| 3 | 14,5 | 14,2 | 0,75 / 6,8 / 69 | 0,5 / 5,1 / 14,0 / 37 | 0,75 / 8,0 / 95 | 0,5 / 8,4 / 9,3 / 90 |
| 4 | 17,4 | 17,2 | 0,75 / 8,5 / 70 | 0,5 / 6,1 / 17,1 / 35 | 0,75 / 11,8 / 95 | 0,5 / 11,9 / 13,1 / 90 |
| 5 | 19,7 | 20,1 | 1 / 10,9 / 92 | 0,5 / 7,2 / 20,0 / 35 | 1 / 13,6 / 97 | 0,5 / 13,9 / 15,5 / 89 |
| 6 | 22,0 | 22,9 | 1 / 14,1 / 94 | 0,5 / 8,3 / 22,7 / 36 | 0,75 / 15,8 / 95 | 0,5 / 15,8 / 17,7 / 89 |

%, a λ γmax-egységben. Összevetésül a 12 qubites büntetőtagos legjobb nyers P(opt)-ja r = 6-on 5,1% (`results_lambda/lambda_sens.md`). A teljes λ-tábla a kiválasztó halmazon: `tables8.md`.

- **Ideálisan a 8 qubites kódolás a KM-nek nem segít,** mert ugyanaz a dinamika. A büntetőtagosnak viszont sokat segít: 256 állapotból 81 érvényes, a 4096-ból csak 81.
- **A domain-wall címkézés** büntetőtagosként jobb a binárisnál (r = 4: 11,8 vs 8,5%), és magasabb érvényes aránnyal (95 vs 70%).
- **A (c) pontos 3×3 keverője** (exp(iβH), ugyanannyi CZ) r ≤ 4-en kicsit rosszabb, r ≥ 5-ön kicsit jobb a sorozatosnál. A csomagban a sorozatos van, mert az azonos a 12 qubites referenciával.

## CZ-szám és időtartam (FakeKingston, preset level 3, 10 fordítómagból a legkevesebb CZ)

- **„Gyűrű”:** a projekt rögzített 12 qubites gyűrűje mint target (51–52–53–54–55–59–75–74–73–72–71–58). A 8 logikai qubit elrendezését a `V3.choose_layout` választja egy kiválasztó példány r = 2-es áramkörén; a maradék gyűrűqubitek útválasztásra használhatók.
- **„Szabad”:** szabad elrendezés a teljes eszközön (`H.transpile_best`).
- **Proxy:** a kapu- és kiolvasási hibákból számolt sikerproxy.

| változat | r | gyűrű: CZ | µs | proxy | szabad: CZ | µs | proxy |
|---|---|---|---|---|---|---|---|
| (a) 12q KM | 1 | 147 | 8,2 | 0,585 | 118 | 8,0 | 0,677 |
| (a) 12q KM | 2 | 269 | 11,8 | 0,463 | 228 | 14,1 | 0,550 |
| **(a) 12q KM** | **3** | **393** | **16,0** | 0,365 | 342 | 23,7 | 0,398 |
| (a) 12q KM | 4 | 522 | 21,0 | 0,282 | 486 | 29,5 | 0,300 |
| (a) 12q KM | 6 | 807 | 29,4 | 0,162 | 734 | 38,2 | 0,200 |
| (c) 8q KM | 1 | 106 | 7,3 | 0,747 | 74 | 7,3 | 0,776 |
| (c) 8q KM | 2 | 194 | 10,3 | 0,634 | 150 | 11,6 | 0,673 |
| **(c) 8q KM** | **3** | **282** | **13,4** | 0,539 | 229 | 16,8 | 0,584 |
| (c) 8q KM | 4 | 370 | 16,4 | 0,458 | 313 | 20,7 | 0,500 |
| (c) 8q KM | 6 | 546 | 22,4 | 0,330 | 474 | 33,5 | 0,377 |
| (b) 8q bináris | 3 | 204 | 10,2 | 0,595 | 185 | 12,4 | 0,652 |
| (b) 8q bináris | 6 | 444 | 18,5 | 0,381 | 387 | 22,9 | 0,469 |
| (d) 8q domain-wall | 3 | 299 | 16,2 | 0,515 | 296 | 20,7 | 0,542 |
| (d) 8q domain-wall | 4 | 401 | 22,3 | 0,434 | 425 | 27,2 | 0,436 |

Minden r: `tables8.md`. Ugyanezen a kódúton a 12 qubites referencia pontosan visszajön (393 CZ, 15,96 µs; a projektben 393 / 15,9).

- **(c): 18 + 88·r CZ.** Rétegenként a natív igény 24 (költség) + 12 (keverő) CZ, a többi útválasztás.
  - Az interakciós gráf K4 □ K2: két csatornánkénti K4 és a regiszteren belüli élek. Heavy-hexen ez nem fér el SWAP nélkül.
  - Egy kézi „blokkcsere” hálózat papíron számolt becslése rétegenként kb. 84 CZ, tehát nem jobb (nem implementáltam).
- **(b): 44 + 80·(r − 1).** Az X-keverőnek nincs CZ-je, a büntetés 4 ZZ-je ugyanazon a gráfon fut.
- **Szabad elrendezésnél** kevesebb a CZ, de hosszabb az áramkör, és a gyűrűn kívül nincs M1-kalibráció. A csomag ezért a gyűrűn marad.

## Zajos szimuláció

- **Modell:** M1 (`hullam2/aer_ablacio/core.py`, `fit_M1.json`), 12 helyi qubiten. A 8 qubites áramkör a gyűrű 8 qubitjén és útválasztó qubitjein fut, a kiolvasás után a mért 8 bitre marginalizálok.
- **Átvehető:**
  - a 7. futás kalibrációjával a Q1 `twirl_none` áramkörét az 1013-as példányon 5·10⁻⁹-re reprodukálja (`noisy8_check_1013.txt`; a másik két példány ellenőrzését a gép terhelése miatt leállítottam);
  - a 8. futás (Q1) kalibrációjával és SPAM-jával a 12 qubites horgonyt jól adja: 38,3% érvényes és 4,79% nyers, a mért 37,4% és 4,54% mellett.
- **Második modell:** a FakeKingston ütemezett zajmodellje (FK, régebbi kalibráció), mint a `d2d_v3.py`-ban. 32 768 lövés a pontos sűrűségmátrixból.
- **Twirl és DD nincs** (a Q1 szerint ez a legjobb).

**A horgony: 12 qubites KM r = 3, a Q1 ISA-ja, M1 a Q1-kalibrációval (1013/1016/1019 átlaga)**

| | érvényes | nyers P(opt) | utószűrt |
|---|---|---|---|
| M1 központi | 38,3 | 4,79 | 12,5 |
| M1, ZZ 6 / 12 kHz | 38,3 / 38,2 | 4,77 / 4,81 | 12,4 / 12,6 |
| M1, T1 ×0,75 / ×1,67 | 34,8 / 43,1 | 4,24 / 5,57 | 12,2 / 12,9 |
| M1, CZ-hiba ×0,8 / ×1,25 | 39,9 / 36,4 | 5,06 / 4,48 | 12,7 / 12,3 |
| M1, SX ×2 | 32,5 | 3,86 | 11,9 |
| **Q1 mért (8. futás)** | **37,4** | **4,54** | **12,1** |

A mért érték a központi és a T1 ×0,75 változat között van. Példányonként viszont az M1 5,41 / 4,55 / 4,42%-ot ad, a mért 6,45 / 4,17 / 2,99%: az 1019-en 32%-kal túl sokat.

**Zajos nyers P(opt)**

A „3 p.” a csomagpéldányok (1013, 1016, 1019) átlaga, az „összes” az összes szimulált tesztpéldányé (n zárójelben; az első 10 tesztpéldány ideálisan könnyebb a 30-nál: 16,2 vs 14,5%).

| változat | r | modell | CZ | ideális, 3 p. | érvényes, 3 p. | **nyers, 3 p.** | utószűrt, 3 p. | nyers, összes (n) | > 6,25% |
|---|---|---|---|---|---|---|---|---|---|
| (a) 12q KM | 3 | M1 | 393 | 15,2 | 38,6 | **4,81** | 12,5 | 4,67 (30) | 2/30 |
| (c) 8q KM | 1 | M1 / FK | 106 | 7,3 | 90,0 | **5,30 / 5,56** | 5,9 | – | 1/3 |
| (c) 8q KM | 2 | M1 / FK | 194 | 10,6 | 83,6 | **6,75 / 6,91** | 8,1 | – | 2/3 |
| **(c) 8q KM** | **3** | **M1 / FK** | **282** | 15,2 | 78,3 | **7,71 / 8,19** | 9,9 | **7,71 (30) / 8,74 (10)** | **26/30** |
| (c) 8q KM | 4 | M1 / FK | 370 | 19,0 | 73,4 | **8,31 / 8,80** | 11,3 | – | 3/3 |
| (c) 8q KM | 5 | M1 / FK | 458 | 22,1 | 68,7 | **8,00 / 8,47** | 11,7 | – | 3/3 |
| (c) 8q KM | 6 | M1 / FK | 546 | 24,8 | 64,4 | **7,51 / 8,05** | 11,7 | – | 3/3 |
| (b) 8q bináris | 3 | M1 / FK | 204 | 7,4 | 69,1 | **4,70 / 4,93** | 7,0 | – | 0/3 |
| (b) 8q bináris | 6 | M1 / FK | 444 | 15,5 | 73,3 | **7,16 / 6,72** | 9,8 | 7,35 / 7,17 (10) | 8/10 (M1) |
| (d) 8q domain-wall | 3 | M1 / FK | 299 | 7,5 | 79,1 | **4,81 / 4,65** | 6,1 | – | 1/3 |
| (d) 8q domain-wall | 4 | M1 / FK | 401 | 12,1 | 77,0 | **6,58 / 5,65** | 8,5 | – | 2/3 (M1) |

Az érvényes és az utószűrt oszlop M1. A > 6,25% oszlop az M1 példányainak száma, a 10 példányos soroknál a 10-ből. Az (a) sor a saját fordítású, a Q1-ével azonos CZ-számú ISA-n fut (3 példányon 4,81%, a Q1-ISA-n 4,79%).

**M1-paraméterváltozatok** az 1013-as példányon (nyers P(opt), %; a sávhoz):

| változat | r | központi | ZZ 6 | ZZ 12 | T1 ×0,75 | T1 ×1,67 | CZ ×0,8 | CZ ×1,25 | SX ×2 |
|---|---|---|---|---|---|---|---|---|---|
| (c) 8q KM | 3 | 9,35 | 9,56 | 9,15 | 8,83 | 10,03 | 9,70 | 8,94 | 8,87 |
| (c) 8q KM | 4 | 9,77 | 10,01 | 9,52 | 9,07 | 10,69 | 10,25 | 9,20 | 8,90 |
| (d) 8q domain-wall | 4 | 7,89 | 7,71 | 8,06 | 7,42 | 8,51 | 8,24 | 7,48 | 6,96 |

**Mit mutat:**
- **Kódolások között csak a nyers P(opt) hasonlítható.** A teljesen zajos padló 8 qubiten 31,6% érvényes és 0,39% nyers, 12 qubiten 2,0% és 0,02%. Egy bitfordítás a regiszterben 8 qubiten sokszor érvényes, de rossz állapotot ad, ezért az utószűrés itt kevésbé szűr: a (c) utószűrt értéke (9,9%) kisebb a 12 qubitesénél (12,5%).
- **A (c) nyers jóslata r = 3…6-on lapos (7,5–8,3%).** Mindkét modell r = 4-et teszi a csúcsra.
- **8 qubiten a KM-előny a büntetőtagossal szemben kicsi:** 7,7 vs 7,2% (M1, 3 példány, a büntetőtagos r = 6-on, kétszer annyi réteggel). 12 qubiten ez a hardveren 3,98 vs 0,68–1,26% volt (7. futás). A bináris büntetőtagos mélységszabály-becslése r = 6-on, a rács szélén még nő, így mélyebben a büntetőtagos még közelebb kerülhet.

## A döntő kérdés

**Van olyan kódolás és r, amelynek jósolt hardveres nyers P(opt)-ja a 6,25% fölött van.**
- **A (c) KM r = 2…6-on** mindkét modell központi értékével, a 3 példány átlagában. r = 2-n épp csak (6,75 / 6,91%). r = 3-on és r = 4-en a teljes M1-sávval együtt (r = 5–6-ra sávot nem számoltam). r = 3-on a 30 tesztpéldányból 26-on, átlagban 7,7%-kal.
- **A (b) bináris büntetőtagos r = 6-on** mindkét modellben.
- **A (d) domain-wall r = 4-en** csak az M1-ben; az FK szerint 5,65%.
- **Egyik sem a projekt eddigi hardveres beállítása.** A 12 qubites KM r = 3 (4,54% mért, 4,8% jósolt) alatta marad.

**A jelölt:** (c), r = 3.
- A mélységet csak kiválasztó adatokkal választottam, a projekt `choose_depths` alakjával: becslés = F·P_kiv + (1 − F)·2⁻⁸, ahol F a sikerproxy, P_kiv a kiválasztó halmaz ideális P(opt)-ja.
- Az eredmény r = 1…6-ra: 5,49 / 6,26 / **7,00** / 7,00 / 6,77 / 6,55%.
- Az r = 4 0,005 ponttal marad le, az M1 szerint kicsit jobb lenne. Ezt nem használtam.
- r = 3-on ráadásul a 12 qubites horgony ideálisan azonos.

**Mennyire szilárd?**
- **Az M1-sáv** (7,18–8,38%) csak a paraméterszórás.
- **A horgony példányonkénti eltérésével** skálázva 7,33%.
- **Az út-keverő eltérésével** skálázva 6,54%. Ez az egyetlen eddigi, kevesebb CZ-s, új szerkezetű áramkör, amelyen az M1-et a gépen mérték, és ott az érvényes arány kontrasztjának előjelét is eltévesztette.
- **Ítélet:** a központi jóslat szerint a jelölt a 6,25% fölött van, egy már látott méretű modellhiba esetén viszont a küszöb körül.

## A beküldési csomag (`csomag/`, v2)

A v2 a független review („javítandó”) után, minden hardveradat előtt készült (`terv_v2.md`, amely a v1 `terv.md` hash-ére hivatkozik; a v1 fájlok megmaradnak). Az áramkörök, a qpy-k (bájtra azonosak, `hashes_v1.sha256`), a dekódolás és a jóslatok nem változtak; új szimuláció nem készült (`pkg8_v2.py`).

**Futás:** 1 job, ibm_kingston, SamplerV2, Runtime-twirl, mérés-twirl és DD kikapcsolva.
- **Példányok:** 1013, 1016, 1019, a Q1-éi.
- **Gyűrű:** a rögzített gyűrű. Minden ISA-áramkör explicit ALAP-várakozásokkal van kitöltve, a Q1 `build_q1.render` módszerével.
- **Lövés:** 56 320, ebből a SPAM (`spam12_zeros` és `spam12_ones`) 2 × 512.
- **Idő:** modellidő 14,9 s, becsült elszámolt idő **19,5 s** (keret 20 s).

| kar | szerep | CZ | µs | lövés / példány | M1 nyers | FK nyers | sáv (nyers) |
|---|---|---|---|---|---|---|---|
| `c8_r3` | jelölt, D1 | 282 | 13,4 | 15360 | 7,70 | 8,19 | 7,18–8,38 |
| `a12_r3` | horgony, D2: a Q1 `twirl_none` ISA-ja bitre azonosan | 393 | 16,0 | 1536 | 4,79 (Q1 mért: 4,54) | – | 3,86–5,57 |
| `d8_r4` | leíró: a szabály szerinti legjobb büntetőtagos 8 qubites, domain-wall, λ = 0,75 γmax | 401 | 22,3 | 1536 | 6,57 | 5,65 | 5,64–7,19 |

**Döntési szabályok** (`terv.md`, a kiértékelő az `eval8.py`):
- **D1:** a `c8_r3` 3 példányra átlagolt nyers P(opt)-ja, egyoldali 95%, SE = lövészaj.
  - Alsó határ > 6,25%: TELJESÜL. Felső határ < 6,25%: MEGBUKIK. Különben NEM DÖNTHETŐ.
  - A TELJESÜL-höz kb. 6,45% mért átlag kell (SE 0,12 pont).
  - Erő (P(TELJESÜL)) valódi 6,5 / 6,8 / 7,3 / 7,7%-nál: 70 / > 99 / > 99 / > 99% (v1-ben 4096 lövéssel 30 / 78 / > 99 / > 99%). Az út-keverő méretű modellhibánál (6,54%) 81%.
  - A NEM DÖNTHETŐ kimenet szó szerinti, előre rögzített értelmezése a `terv_v2.md`-ben: ugyanezen D1 alatt nincs ismétlés és nincs összevonás.
- **D2:** `c8_r3` − `a12_r3`, példányonként párosítva, ugyanezzel a háromállású szabállyal 0-hoz.
- **D3 (leíró):** karonként a jósolt sáv ∪ ±1,96 SE.

**Ellenőrzések:**
- `pkg8.py --selftest`:
  - a manifest ISA-áramköreinek zajmentes Aer-mintái az `eval8.py`-on át az ideális P(opt)-ot adják (|z| ≤ 2,0), mindhárom dekódolóval;
  - az M1-ből mintavételezett counts a jósolt értékeket adja.
- A lekérési út: a csomag összes pubja helyben, Aer SamplerV2-vel lefuttatva, a futtató kinyerő soraival (a `c` regiszter a tartalék ágon jön) → `eval8.py` → az ideális értékek (`fetch_path_test_counts.json`).
- `run_ibm_8q.py --verify`: minden hash egyezik.
- `run_ibm_8q.py --dry-run`: a FakeKingston targetjén nincs probléma.
- `sha256sum -c hashes.sha256`: OK.

**Beküldés (a szülő session dönt):**

```
cd C:\Users\Laszlo\kvantum-onlab\d2d_qaoa\tovabb\kodolas_8q\csomag
C:\Users\Laszlo\kvantum-onlab\.venv\Scripts\python.exe run_ibm_8q.py --dry-run --real-backend
C:\Users\Laszlo\kvantum-onlab\.venv\Scripts\python.exe run_ibm_8q.py --submit
C:\Users\Laszlo\kvantum-onlab\.venv\Scripts\python.exe run_ibm_8q.py --fetch
C:\Users\Laszlo\kvantum-onlab\.venv\Scripts\python.exe eval8.py runs\fetch_<job>\counts_8q.json --out runs\fetch_<job>\eredmeny.json
```

A futtató (v2) a Q1- és a Q2-futtató mintájára:
- szerveroldali dupla beküldés elleni védelem (`d2d_8q` tag; ha a lekérdezés nem sikerül, nincs beküldés), ismétlő kapcsoló nincs;
- a `submission.json` a `sampler.run` előtt íródik, a beállított `sampler.options`-szel;
- a `--fetch` ellenőrzi a pubszámot, a lövésösszegeket, a tageket és a backendet, és azonnal ment;
- kizáró módok, a `--dry-run` is hash-ellenőriz.

Az `eval8.py` (v2) azonos nevű pubra hibát ad, és kiértékelés előtt hash-ellenőriz; helyben próbálva (Aer-counts, M1-mintavétel, duplikált pub, rossz hash) a várt módon viselkedik.

## Korlátok

- **Az M1 átvitele feltevés.** Az M1-et 12 qubites one-hot KM-áramkörökre illesztették, 8 qubites áramkörön még nem mérték. A 8 qubites áramkör szerkezete más: általános kétqubites unitérek (KAK), háromállapotú kezdés, más útválasztás.
- **Az FK más napot modellez.** Régebbi kalibráció, és a nem kitöltött áramkört a saját ALAP-ütemezésével futtatja.
- **Szűk minta.** Egy gyűrű, egy kalibráció, 3 csomagpéldány. A 3 példány M1-átlaga (7,7%) a 30 tesztpéldányéval egyezik; az első 10 könnyebb (8,4%). A `terv.md` még a 10 példányos átlagra hivatkozik, a teszthalmazra szóló szám a 30 példányos. A D1 SE-je csak lövészaj.
- **Az utószűrt P(opt) és az érvényes arány** a kódolások között nem összevethető; lásd a padlókat fent.
- **A tervezett r** a mélységszabály szerint gyakorlatilag döntetlen (r = 3 vs r = 4), a harmadik karé is (domain-wall r = 4: 4,66 vs bináris r = 6: 4,54). Mindkettő közzétéve a `terv.md`-ben.
- **A 6,25% gyenge alapvonal.** Fölötte lenni nem kvantumelőny, a lokális keresés 35,8%-ot ad.

## Fájlok

- **Kódolások és önteszt:** `enc8.py` (QUBO, szimulátorok, áramkörök), `selftest8.py` → `selftest8.json`.
- **Ideális futások:** `ramps8.py` → `ramps8_selection.json`, `ramps8_eval.json`.
- **Költség és ISA:** `hwcost8.py` → `hwcost8.json`; `isa8.py` → `isa8/` (gyűrűs ISA-k).
- **Zajos futások:** `noisy8.py` → `noisy8.json` (+ `noisy8_bd.json`, `noisy8_extra.json`), `noisy8_anchor.json`.
- **Csomag és táblák:** `pkg8.py`, `terv8.py` (a csomag építése és a terv sablonja); `report8.py` → `tables8.md` (minden tábla, a teljes λ-rács is).
- **Csomag:** `csomag/`: `terv.md`, `predictions.json`, `circuits_manifest.json`, `qpy/`, `eval8.py`, `run_ibm_8q.py`, `*.sha256`.
