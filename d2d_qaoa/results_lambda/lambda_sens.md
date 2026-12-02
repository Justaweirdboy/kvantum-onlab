# λ-érzékenység: büntetőtagos QAOA, 12 qubit, rögzített lineáris rámpa

Ideális szimuláció. Protokoll: a `d2d_v3.py: run_fixed_ramp` szerint; minden (r, λ) párra a rámpa (Δγ, Δβ) a 10 kiválasztó példányon az energiaszabállyal (`select_ramp_full`) választva, majd változtatás nélkül a 30 tesztpéldányon értékelve. λ = f·γmax (γmax a példány legnagyobb elutasítási költsége; „γmax+1” = a projekt eredeti, legkisebb rácspontja). Az 1gmax, 0.75gmax, 0.5gmax új rácspont.

A táblázatok a 30 tesztpéldány átlagát adják; vastag = a sor legjobb λ-ja a tesztadatokon (csak leíró, nem választási szabály). A KM oszlop a projekt energiaszabályos KM-rámpája (cp_seq), újraszámolva.

## Nyers P(opt)

| r | gmax+1 | 1.5gmax | 2gmax | 3gmax | 1gmax | 0.75gmax | 0.5gmax | KM |
|---|---|---|---|---|---|---|---|---|
| 3 | 1,1% | **1,2%** | 1,2% | 1,1% | 1,1% | 0,9% | 0,6% | 14,5% |
| 4 | 2,1% | 1,8% | 1,6% | 1,4% | 2,2% | **2,3%** | 1,3% | 17,4% |
| 6 | 4,4% | 3,4% | 2,8% | 2,2% | 4,5% | **5,1%** | 4,8% | 22,0% |
| 12 | 10,5% | 7,0% | 5,2% | 3,6% | 10,8% | **12,2%** | 11,6% | 33,9% |

## Utószűrt P(opt | érvényes)

| r | gmax+1 | 1.5gmax | 2gmax | 3gmax | 1gmax | 0.75gmax | 0.5gmax | KM |
|---|---|---|---|---|---|---|---|---|
| 3 | 4,1% | 2,7% | 2,1% | 1,7% | 4,3% | 6,4% | **9,2%** | 14,5% |
| 4 | 6,2% | 3,6% | 2,7% | 2,0% | 6,6% | 9,8% | **10,5%** | 17,4% |
| 6 | 5,9% | 4,0% | 3,1% | 2,4% | 6,1% | 8,5% | **13,1%** | 22,0% |
| 12 | 13,2% | 7,4% | 5,3% | 3,6% | 13,8% | 17,9% | **26,4%** | 33,9% |

## Érvényes minták aránya

| r | gmax+1 | 1.5gmax | 2gmax | 3gmax | 1gmax | 0.75gmax | 0.5gmax | KM |
|---|---|---|---|---|---|---|---|---|
| 3 | 26,9% | 43,7% | 54,7% | **65,4%** | 25,6% | 14,8% | 6,3% | 100,0% |
| 4 | 34,3% | 49,0% | 59,3% | **68,6%** | 33,3% | 24,3% | 12,5% | 100,0% |
| 6 | 75,1% | 86,1% | 90,1% | **92,0%** | 73,7% | 60,6% | 37,6% | 100,0% |
| 12 | 80,3% | 95,2% | 98,0% | **99,2%** | 78,5% | 68,9% | 44,6% | 100,0% |

A KM mintái mind érvényesek, ezért a KM utószűrt P(opt) megegyezik a nyersével, az érvényes arány 100%.

## Kiválasztó halmaz (10 példány), átlag nyers P(opt) és a választott rámpa

| r | gmax+1 | 1.5gmax | 2gmax | 3gmax | 1gmax | 0.75gmax | 0.5gmax |
|---|---|---|---|---|---|---|---|
| 3 | 1,0% (1.94; 0.58) | 1,1% (1.84; 0.55) | 1,1% (1.76; 0.54) | 1,1% (1.62; 0.53) | 1,0% (1.96; 0.58) | 0,8% (2.06; 0.62) | 0,4% (2.10; 0.69) |
| 4 | 1,9% (2.42; 0.57) | 1,6% (2.14; 0.55) | 1,5% (1.98; 0.54) | 1,3% (1.84; 0.53) | 1,9% (2.46; 0.58) | 1,9% (2.66; 0.59) | 1,0% (1.56; 0.83) |
| 6 | 3,8% (1.44; 0.67) | 3,1% (1.26; 0.68) | 2,6% (1.14; 0.69) | 2,0% (1.02; 0.69) | 3,9% (1.46; 0.67) | 4,4% (1.62; 0.67) | 4,0% (1.72; 0.74) |
| 12 | 9,4% (1.44; 0.54) | 6,2% (1.20; 0.63) | 4,7% (1.08; 0.64) | 3,3% (0.96; 0.65) | 9,6% (1.46; 0.53) | 11,0% (1.60; 0.48) | 9,8% (1.74; 0.48) |

Zárójelben (Δγ; Δβ).

## Mit választ a szabály, és mennyi a KM/büntetőtagos arány

- *eredeti*: a projekt választása (4 rácspont, `ramp_selection.json`), újraszámolva.
- *projekt-szabály, bővített rács*: max kiválasztó nyers P(opt).
- *utószűrt szabály*: max kiválasztó P(opt | érvényes).
- *legjobb teszt-λ*: a teszthalmazon legjobb nyers P(opt) (optimista, utólagos; csak felső korlát).

| r | szabály | λ | teszt nyers | teszt utószűrt | érvényes | KM/pen nyers | KM/pen utószűrt |
|---|---|---|---|---|---|---|---|
| 3 | eredeti | 2gmax | 1,16% | 2,11% | 54,7% | 12,6× | 6,9× |
| 3 | projekt-szabály, bővített | 2gmax | 1,16% | 2,11% | 54,7% | 12,6× | 6,9× |
| 3 | utószűrt szabály | 0.5gmax | 0,58% | 9,16% | 6,3% | 25,0× | 1,6× |
| 3 | legjobb teszt-λ | 1.5gmax | 1,16% | 2,67% | 43,7% | 12,5× | 5,4× |
| 4 | eredeti | gmax+1 | 2,09% | 6,19% | 34,3% | 8,3× | 2,8× |
| 4 | projekt-szabály, bővített | 0.75gmax | 2,32% | 9,76% | 24,3% | 7,5× | 1,8× |
| 4 | utószűrt szabály | 0.5gmax | 1,28% | 10,47% | 12,5% | 13,5× | 1,7× |
| 4 | legjobb teszt-λ | 0.75gmax | 2,32% | 9,76% | 24,3% | 7,5× | 1,8× |
| 6 | eredeti | gmax+1 | 4,39% | 5,86% | 75,1% | 5,0× | 3,8× |
| 6 | projekt-szabály, bővített | 0.75gmax | 5,13% | 8,55% | 60,6% | 4,3× | 2,6× |
| 6 | utószűrt szabály | 0.5gmax | 4,83% | 13,14% | 37,6% | 4,6× | 1,7× |
| 6 | legjobb teszt-λ | 0.75gmax | 5,13% | 8,55% | 60,6% | 4,3× | 2,6× |
| 12 | eredeti | gmax+1 | 10,53% | 13,16% | 80,3% | 3,2× | 2,6× |
| 12 | projekt-szabály, bővített | 0.75gmax | 12,23% | 17,90% | 68,9% | 2,8× | 1,9× |
| 12 | utószűrt szabály | 0.5gmax | 11,59% | 26,36% | 44,6% | 2,9× | 1,3× |
| 12 | legjobb teszt-λ | 0.75gmax | 12,23% | 17,90% | 68,9% | 2,8× | 1,9× |

## A büntetett QUBO globális minimuma

Mind a 40 példányra (10 kiválasztó + 30 teszt): a diagonál globális minimuma érvényes (egy-forró) és a költsége az igaz optimum. „Legjobb érvénytelen − legjobb érvényes” az átlagos rés (pozitív: az érvénytelen állapotok mind drágábbak).

| λ | érvényes optimum a minimum | érvénytelen állapot is minimális | átlagos rés (legjobb érvénytelen − legjobb érvényes) | legkisebb rés |
|---|---|---|---|---|
| gmax+1 | 40/40 | 0 | 18,12 | 7,00 |
| 1.5gmax | 40/40 | 0 | 30,30 | 16,00 |
| 2gmax | 40/40 | 0 | 43,48 | 26,00 |
| 3gmax | 40/40 | 0 | 69,83 | 46,00 |
| 1gmax | 40/40 | 0 | 17,12 | 6,00 |
| 0.75gmax | 40/40 | 0 | 10,54 | 1,00 |
| 0.5gmax | 35/40 | 5 | 3,95 | -4,00 |

## KM referencia és a pipeline ellenőrzése

| r | KM (újraszámolt) | KM (projekt fixed_ramp.json) | max eltérés | pen eredeti λ | pen itt | pen projekt |
|---|---|---|---|---|---|---|
| 3 | 14,53% | 14,53% | 0.0e+00 | 2gmax | 1,16% | 1,16% |
| 4 | 17,36% | 17,36% | 0.0e+00 | gmax+1 | 2,09% | 2,09% |
| 6 | 22,03% | 22,03% | 0.0e+00 | gmax+1 | 4,39% | 4,39% |
| 12 | 33,92% | 33,92% | 0.0e+00 | gmax+1 | 10,53% | 10,53% |

## Következtetés

- A projekt eredeti állítása (ALLAPOT.md, „Eredmények: rögzített lineáris rámpa”): „a KM 12 qubiten 3,1–6,8-szoros”. Itt a négy vizsgált mélységen a KM/pen nyers arány (r = 3, 4, 6, 12) az eredeti λ-rácson 3,2–12,6×, a projekt-szabállyal a bővített rácson 2,8–12,6×, a teszten utólag legjobb λ-val 2,8–12,5×.
- Utószűrt P(opt | érvényes) szerint a KM/pen arány az eredeti rácson 2,6–6,9×, a bővített rácson az utószűrt szabállyal 1,3–1,7×.
- A „γmax+1 a legkisebb λ, ahol az érvénytelen kiosztás biztosan drágább a legdrágább elutasításnál” csak elégséges feltétel, nem alsó korlát: a büntetett minimum érvényes optimum a következő számú példányon (40-ből): gmax+1: 40, 1.5gmax: 40, 2gmax: 40, 3gmax: 40, 1gmax: 40, 0.75gmax: 40, 0.5gmax: 35.
- A fenti számok csak ideális szimuláció, 12 qubit, 30 tesztpéldány; hardverre, zajra, 15/18 qubitre nem következtethetők belőlük. A projekt eredeti λ-rácsa tehát nem tartalmazza a büntetőtagos számára legkedvezőbb tartományt (≤ 1·γmax); a „3,1–6,8-szoros” állítást a bővített rács értékeivel kell pontosítani, és r = 12-nél a nyers arány 3,2×-ról 2,8×-ra csökken, az utószűrt arány a szabálytól függően 1,3–1,9×.

Futásidő: 375 s (ebből ramp-kiválasztás 374 s).
