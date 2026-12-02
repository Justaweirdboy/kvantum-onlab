# Klasszikus Ising- és Potts-gép kontroll a QAOA fő eredményéhez (12 qubit, p = 4, m = 2)

Kérdés: a „nagy nyers rés, kicsi utószűrt rés” (KM vs büntetőtagos QAOA) kvantumhatás, vagy a felírás következménye? Ideális klasszikus szimuláció, gépidő/hardver nincs. Minden szám a 30 tesztpéldány átlaga (a példányonkénti értékek a JSON-ban), a hangolás a 10 kiválasztó példányon történt.
Részletes táblák: `potts_sb_tables.md` (F1–F8), nyers adat: `out/*.json`, összegzés: `potts_sb.json`.

## Módszerek
| jel | mintavevő | felírás | kezdés |
|---|---|---|---|
| sa_bit | szimulált hűtés, bitfordító (szisztematikus söprés: 12 javaslat) | büntetőtagos QUBO, λ-rács | egyenletes a 4096 bitsztringen |
| bsb | ballisztikus szimulált bifurkáció (Goto-féle szerkezet), ancilla-spin a térhez | büntetőtagos QUBO, λ-rács | x,y ~ U(±0,1) |
| sa_reg | SA regiszterszintű lépéssel (1 regiszter → a másik 2 érték egyike; 1 söprés = 4 javaslat) | natív, csak érvényes, valódi költség | egyenletes a 81 érvényes állapoton |
| sa_reg3 | ugyanaz 3K söprésben (≈ azonos javaslatszám mint sa_bit K söprés: 12) | natív | – |
| potts | 3 állapotú fázisoszcillátor-gép: regiszterenként 1 fázis, 3. harmonikus rögzítés (SHIL), zaj, a lazított költség a valódi költség a rácsfázisokon | natív | véletlen fázis |
| dw_sa, dw_bsb | domain-wall (2 bit/pár, 8 qubit, egy érvénytelen minta/pár, büntetés λ·x2(1−x1)) | büntetőtagos | – |

- λ-rács: 0,25 / 0,5 / 0,75 / 1,0 γmax, γmax+1, 1,5 / 2 / 3 γmax (a 0,25γmax-ot magam számoltam, a QAOA-nál nincs).
- Költségkeret K: 1, 2, 3, 5, 10, 30, 100, 300 „lépés/mintavétel” (bSB: K időlépés; SA: K hőmérsékleti söprés; Potts: K Euler-lépés). A hangolás minden (módszer, λ, K)-ra külön fut.
- SA: a Markov-lánc eloszlása pontosan propagálva (zajmentes, mag nem kell); validálva 200 000 mintás, rögzített magú Monte Carlo-val (eltérés < 1 pont; `selftest.py`). bSB és Potts: 3000 minta/példány hangoláskor, 6000 teszten; a kiválasztó és a teszt magja különböző (crc32 a (módszer, szerep, példány, K, λ) kulcsból), hangoláskor a magok közösek a paraméterek között.
- Hangolás: SA (T0, T1) 5×5 rács (T0∈{0,2…4}, T1∈{0,02…0,5}·γmax, T1≤T0); bSB 144 pont (dt, c0-szorzó, pumpa végérték a_end∈{0,7;1;1,3}, pumpa-kitevő q∈{1,2}); Potts 64 pont (dt, rögzítés ks, zaj σ0). Kétszer választunk: nyers P(opt) szerint és P(opt|érvényes) szerint (utóbbinál a kiválasztó átlagos érvényes aránya ≥ 5%, mint a QAOA legkisebbje 6,3%). A büntetőtagosnál a λ is a kiválasztón választott, mint a QAOA „projekt-szabály/utószűrt szabály” sorokban.
- Önellenőrzések (`selftest.py`): az ancilla-Ising energia = a QUBO-diagonál mind a 4096 állapoton (hiba 0); a Potts lazított energia = valódi költség mind a 81 rácspontban (hiba 3e-14); a DW-QUBO = valódi költség az érvényes mintákon.

## Fő tábla: SA büntetőtagos vs natív, a QAOA mellett
Mindkét oldal hangolt (nyers-hangolt a „nyers” oszlopokban, utószűrt-hangolt az „utószűrt” oszlopokban). Hányados = natív / büntetőtagos.

| K (SA-söprés) | pen λ (nyers) | pen nyers | érv. arány | sa_reg nyers | **hányados nyers** (sa_reg3) | pen λ (utószűrt) | pen P(opt\|érv.) | **hányados utószűrt** (sa_reg3) |
|---|---|---|---|---|---|---|---|---|
| 1 | γmax+1 | 0,4% | 38,7% | 8,6% | **19,7×** (51,7×) | 0,75γmax | 4,5% | **1,9×** (5,0×) |
| 2 | 0,5γmax | 13,5% | 74,7% | 17,4% | **1,3×** (2,3×) | 0,25γmax | 46,1% | **0,4×** (0,7×) |
| 3 | 0,5γmax | 18,3% | 80,1% | 22,6% | **1,2×** (1,9×) | 0,25γmax | 34,6% | **0,7×** (1,0×) |
| 5 | 0,5γmax | 21,2% | 83,0% | 28,6% | **1,3×** (1,9×) | 0,25γmax | 34,9% | **0,8×** (1,1×) |
| 10 | 0,5γmax | 26,7% | 84,1% | 35,7% | **1,3×** (1,7×) | 0,5γmax | 35,7% | **1,0×** (1,3×) |
| 30 | 0,5γmax | 36,4% | 85,7% | 45,4% | **1,2×** (1,5×) | 0,5γmax | 44,4% | **1,0×** (1,2×) |
| 100 | 0,5γmax | 44,8% | 86,3% | 54,4% | **1,2×** (1,4×) | 0,25γmax | 82,4% | **0,7×** (0,7×) |
| 300 | 0,5γmax | 51,1% | 86,6% | 61,2% | **1,2×** (1,3×) | 0,25γmax | 84,7% | **0,7×** (0,8×) |

QAOA-referencia (`results_lambda/lambda_sens.json`, ugyanazok a tesztpéldányok, a rámpa és λ a kiválasztón választva):

| r | KM P(opt) | pen nyers (λ) | **KM/pen nyers** | pen utószűrt (λ) | **KM/pen utószűrt** |
|---|---|---|---|---|---|
| 3 | 14,5% | 1,2% (2γmax) | **12,6×** | 9,2% (0,5γmax) | **1,6×** |
| 4 | 17,4% | 2,3% (0,75γmax) | **7,5×** | 10,5% (0,5γmax) | **1,7×** |
| 6 | 22,0% | 5,1% (0,75γmax) | **4,3×** | 13,1% (0,5γmax) | **1,7×** |
| 12 | 33,9% | 12,2% (0,75γmax) | **2,8×** | 26,4% (0,5γmax) | **1,3×** |

(A `lambda_penfair.md` közös (Δγ, Δβ, λ) választással 2,3–16,4× nyers és 0,9–1,4× utószűrt hányadost ad; ugyanaz a kép.)

## Teljesítmény-illesztett összevetés (F5)
Az azonos P(opt)-szintű pontok összevetése az értelmes: ott, ahol a klasszikus natív mintavevő nyers P(opt)-ja eléri a QAOA-KM(r) értékét (K*, log-K interpoláció), a hányadosok:

| natív vs sa_bit | r | K* | **nyers hányados** klasszikus (QAOA) | **utószűrt hányados** klasszikus (QAOA) |
|---|---|---|---|---|
| sa_reg | 3 | 1,6 | 3,1× (12,6×) | 0,6× (1,6×) |
| sa_reg | 4 | 2,0 | 1,3× (7,5×) | 0,4× (1,7×) |
| sa_reg | 6 | 2,9 | 1,2× (4,3×) | 0,6× (1,7×) |
| sa_reg | 12 | 8,4 | 1,3× (2,8×) | 1,0× (1,3×) |
| sa_reg3 (azonos javaslatszám) | 12 | 2,8 | 2,0× (2,8×) | 0,9× (1,3×) |
| sa_reg3 | 3, 4, 6 | <1 | a natív már 1 keretnél is átlépi a KM-et, nincs illesztés | |

## bSB, Potts, domain-wall
- **bSB (büntetőtagos) nagyon erős**: K=30-nál 51,8% nyers (λ=0,75γmax), K=100-nál 86,8%, K=300-nál 94,4% (γmax+1, 100% érvényes). A natív sa_reg ugyanott 45,4% / 54,4% / 61,2%. Tehát K ≥ 30-nál a bSB-hányados natív/pen = 0,9× → 0,6×: a büntetőtagos bSB megelőzi a natív SA-t (a költségegység eltér, lásd Korlátok). Kis K-nál (1–5) a bSB büntetőtagosa használhatatlan (0,1–0,6% nyers, a natív/pen hányados 49–102×) – ez a „nulla keret” artefaktuma, nem felírási tulajdonság.
- **Potts-gép (a natív, fázisoszcillátoros) gyenge**: 1,6% (K=1) → 8,6% (K=30) → 18,4% (K=100) → 27,8% (K=300), mind érvényes, de a hangolt büntetőtagos SA és bSB is jóval jobb nyers P(opt)-ban (hányados 0,1–0,5× már K=10-től). Az oszcillátoros natív felírás itt nem előny. A rács durva (64 pont) – lehet, hogy jobb hangolással javul, ezért a Potts-sorokból nem vonok le erős következtetést.
- **Domain-wall (8 qubit, SA)**: K=2–100-on 18,8% / 24,0% / 28,7% / 37,5% / 48,0% / 56,8% nyers P(opt) szinte 100% érvényes aránnyal, vagyis a sa_reg (17,4…54,4%) szintjén; a 12 qubites egy-forró sa_bit (13,5…44,8%) mögött nem, hanem előtt jár. A redundancia (az 1-forró felesleges bitjei) tehát klasszikusan is a nyers rés fő forrása; a dw_bsb gyengébb, mint a 12 bites bsb (K=100: 83,0% vs 86,8%). Nincs QAOA-megfelelője, csak mellék-tábla (F7).

## Ítélet
Előre rögzített kritérium: a „minta” = nyers hányados ≥ 2× és utószűrt hányados ≲ 1,5× teljesítmény-illesztett költségen.

1. **Az utószűrt rés felírási hatás.** Az SA-párokban K ≥ 2-nél az utószűrt hányados 0,4–1,3× (K=1-nél 1,9–5,0×, triviális keret) (a kis-λ büntetőtagos utószűrve a natívot is eléri vagy megelőzi: 35–85% P(opt|érv.) 5–14% érvényes aránynál). A QAOA 1,3–1,7× utószűrt rése nem nagyobb, mint amit a klasszikus SA ad, sőt a klasszikus még kisebb.
2. **A nagy nyers rés iránya és nagy része is megjelenik klasszikusan, de a mértéke költségfüggő.** A büntetőtagos mintavevő nyersben mindig a natív mögött van (hányados >1) kis és közepes keretnél: SA-nál 1,2–1,3× (azonos söprésszám) és 1,3–2,3× (azonos javaslatszám), 1–3 söprésnél 20–50×. A QAOA 2,8–12,6× nyers hányadosa r=12-nél 2,8× – ezt az azonos javaslatszámú klasszikus pár 2,0×-ban megközelíti (K*=2,8), r=3–6-nál a klasszikus natív már <1 söprésből eléri a KM-szintet, így ott nem illeszthető. Ahol illeszthető, a klasszikus nyers hányados (1,2–3,1×) kisebb, mint a QAOA-é (2,8–12,6×).
3. **Összkép: „vegyes, de a felírási magyarázat dominál”.** A minta két fele (nagy nyers/kicsi utószűrt) klasszikusan is reprodukálható az SA-val: az utószűrt rés teljesen, a nyers rés iránya és kisebb mértékű változata. A QAOA nyers hányadosának fennmaradó többlete r=3–6-nál (4,3–12,6× vs klasszikus ≈1,2–3×) nem zárható ki kvantumkeverési hatásként, de ezt ez a kontroll nem dönti el: a klasszikus keret ott 1 söprés alá esik, az egységek nem összemérhetők. A „kvantumra jellemző” állítás ezért **nem támasztható alá**; a projekt fő eredményét „felírási/büntetési hatás + egy esetleges, nem szétválasztott kvantum-többlet” formában érdemes megfogalmazni.
4. Az erős bSB azt is mutatja, hogy a büntetőtagos felírás klasszikusan nem hátrány megfelelő mintavevővel és hangolással (nyers 87–94% K ≥ 100-nál), ami tovább gyengíti a „felírás hátránya = kvantumelőny” olvasatot.

## Korlátok / nem tisztességes részek
- **Költségegység**: a QAOA „r réteg + lövésenként egy minta”, a klasszikus K az egy mintához tartozó lépésszám; bSB-lépés (13×13 mátrix-vektor szorzat), 12 javaslatos SA-söprés, 4 javaslatos regiszter-söprés és Potts-Euler-lépés nem azonos munka. Csak a hányados-minta összevethető, a számok abszolút értékben nem. Az F5 az „azonos P(opt)” illesztést, a sa_reg3 az azonos javaslatszámot adja, ezek nem helyettesítik a valós idő/energia összevetést.
- **Hangolási erőfeszítés**: a klasszikus oldal K-nként külön hangolt (25 / 144 / 64 pont × 10 példány), a QAOA a lineáris rámpa (Δγ, Δβ) 2 paraméterén; a klasszikus hangolás szabadabb → a klasszikus hányadosok a büntetőtagosnak kedvezőbbek lehetnek mint a QAOA-é.
- A hangolt λ a nyers és az utószűrt szabálynál különbözik (0,25–0,5γmax az utóbbinál, 5–14% érvényes arány); ez ugyanaz a trükk, mint a QAOA-nál.
- Kiválasztás 10 példányon, 30 teszten; bSB/Potts mintavételi hiba ≈ 0,3 pont/példány-átlag alatt, az SA zajmentes.
- **bSB**: a frissítési szerkezet (y += [−(a0−a(t))x + c0 J x]dt, x += a0 y dt, fal |x|>1) és a c0 = 0,5√(N−1)/√ΣJ² képlet emlékezetből van; a cikket (Goto és mtsai 2019/2021) nem sikerült online elérni, nem ellenőriztem. A c0-szorzó és a pumpa hangolt, ezért a hatása részben kiegyenlítődik. Az ancilla-spin kezelése és az Ising-energia egyezése viszont tesztelt.
- **Potts-gép**: egyetlen alakot próbáltam (indikátor-lazítás + SHIL + csökkenő zaj, lineáris rámpák); más ütemezés (pl. lassabb rögzítés) jobb lehet. A Potts-ágon a negatív eredmény gyenge bizonyíték.
- K=1,2,3-nál a büntetőtagos SA/bSB mintavevő a kezdőeloszlás közelében van; a belőlük számolt nagy hányadosok triviálisak.
- Csak 12 qubit, ideális szimuláció, 30 példány; a QAOA-szám a `results_lambda/`-ból átvett (nem újrafuttatott).

## Fájlok
`core.py` (példányok, QUBO/Ising/DW, SA pontos lánc, bSB, Potts), `run.py` (hangolás + teszt), `selftest.py`, `report.py`, `out/*.json`, `out_a.log`, `out_b.log`, `potts_sb.json`, `potts_sb_tables.md`, `potts_sb.md`. Futtatás: `python -B run.py sa_bit sa_reg sa_reg3 bsb potts dw_sa dw_bsb`, majd `python -B report.py`. Összes futási idő ≈ 1 óra (2 folyamat, 1 szál, alacsony prioritás).
