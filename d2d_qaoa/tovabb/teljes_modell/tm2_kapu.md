# tm2: 8 qubites gépi kísérlet a felhasználók hatására. Kapu: NO-GO

> [15. futás, 2026-12-01: a kísérlet két jobbal (tm2b) GO kapuval lefutott; eredmény: `HARDVER_EREDMENY_tm2b.md`.]

2026-12-01. Terv: `csomag_tm2\terv_tm2.md` (`b7a5d6ff…`, hash-elve a példányok, áramkörök és jóslatok előtt). Gépidő nem kellett. Csomag a terv szerint nem épült.

## Eredmény

**NO-GO.** Az erő a kölcsönhatásra (I = Δ̄_L − Δ̄_T, Welch-próba, 43 + 43 példány, α = 5%):

| forgatókönyv | Δ_T | Δ_L | I | erő (elsődleges σ) | kapu | erő (tiszta M1-σ) |
|---|---|---|---|---|---|---|
| **M1** | −0,68 | +1,37 | **+2,06 pont** | **63%** | **≥ 70% kell: nem teljesül** | 94% |
| **alacsony** | −1,57 | +0,43 | +2,00 pont | **63%** | ≥ 50% kell: teljesül | 96% |
| magas | −0,47 | +1,63 | +2,10 pont | 69% | – | 98% |

**A jóslat** szerint a felhasználók hozzáadása 8 qubiten kb. 2 ponttal csökkenti a KM-előnyt: L(4)-en +1,4, T(2,3)-on −0,7 pont. A kölcsönhatás mindhárom forgatókönyvben kb. +2 pont. A két előre rögzített korrekció itt közel közös módusú. Családtípusú KM-veszteségnél (lapos 0,68) I csak +1,4 pont (lásd lent).

**A kapu a szórásmodellen bukik, nem a jelen.**
- Elsődleges σ: az M1 példányközi szórása + lövészaj + **σ_extra = 3,13 pont gépi többletszórás**. Ez utóbbi a 8q4-ből (13. futás) jön: ott a gépi Δ_i-szórás 3,5–3,7 pont volt, az M1 + lövészaj pedig csak kb. 1,8 pontot adott.
- Csoportonként σ_T = 4,5 pont, σ_L = 3,7 pont, így SE(I) = 0,89 pont.
- Az erő érzékenysége σ_extra-ra (M1-forgatókönyv):

  | σ_extra | 0 | 1 | 2 | 2,5 | 3,13 | 3,5 |
  |---|---|---|---|---|---|---|
  | erő | 94% | 91% | 80% | 73% | 63% | 57% |

- **GO-hoz σ_extra ≲ 2,7 pont kellene.** A 8q4 három kontrasztjából külön-külön 2,92 / 3,26 / 3,19 pont jön ki; ezekkel az erő 61–66%.

**Miért ilyen nagy a szórás.**
- A T(2,3) Δ_i-je az M1 szerint is erősen szór a példányok között (2,8 pont; az L(4)-é 0,9).
- A kontraszt két független példánykészletet hasonlít össze, ezért mindkét szórás teljes egészében belekerül.
- A 175-ös pubkorlát csoportonként 43 példányt enged. A lövésszám növelése alig segítene, mert a lövészaj (1,5–1,8 pont) a kisebbik tag.

## A kapu olvasata

**A σ_extra az én kiegészítésem.**
- A szülő kapuja nem nevezett meg szórásmodellt.
- **Szó szerinti olvasattal,** tiszta M1-szórással a kapu teljesülne: M1 94%, alacsony 96%.
- **A hash-elt tervben rögzített, gépi szórással kalibrált modellel** nem teljesül: 63% és 63%.
- A NO-GO tehát ezen a választáson múlik. Ha a szülő a szó szerinti olvasatot választja, a csomag a fenti méretekkel megépíthető: 416 lövés, 25,3 s, kb. 1–1,5 óra építés, jóslat és ellenőrzés. Ez felülírás; a terv_tm2 szabálya ettől nem változik.

**Mit láttam a szórásszabály rögzítésekor.**
- A szabályt minden tm2-jóslat előtt hash-eltem.
- Ismertem viszont a §8 tesztkészletének Δ-it (T: −0,24, L: +1,22) és a 8q4 gépi szórását. Ezekből a kapu valószínű iránya mindkét szórásmodellel előre látható volt.

**Második, független becslés.**
- A 8q3 (12. futás; 86 példány, 656 lövés, c8_r3 − b8_r6) adataiból σ_extra = 2,87 pont. A gépi és az M1-féle Δ_i korrelációja ott −0,13.
- Ezzel az erő kb. 67%, tehát szintén a 70%-os küszöb alatt, de közel hozzá.
- A határ kb. 2,65 pont; a négy becslés 2,87–3,26 pont.

**A korrekciós forgatókönyvek nem fedik a családtípusú KM-veszteséget.**
- A két előre rögzített forgatókönyv a kölcsönhatásra közel közös módusú, ezért ott I alig változik.
- Ha a KM-veszteség a családé, és nem a CZ-számé (lapos 0,68, mint a 14. futáson): I ≈ +1,43 pont. Az erő ekkor 38–39% (tiszta M1-szórással 78–82%).

**Korlátok**
- A σ_extra csak L(4)-típusú áramkörökből jön; a T(2,3)-ra nincs gépi szórásadat.
- A „korábban nem használt seed” állítást csak a 8q4- és a `teljes_modell`-készletekkel vetettem össze. Felülírás esetén ellenőrizni kell.

## Amit a csomag tartalmazott volna (nem épült meg)

**Karok:** a §8 M1-hangolás karjai. Kiválasztásukat a `cikkhu_es_melyseg.md` középső KM-korrekciója sem változtatja meg. A CZ-szám és az időtartam a kapu ISA-iból, a §8-elrendezésben:

| kar | CZ | időtartam | M1 nyers P(opt) | ideális |
|---|---|---|---|---|
| T(2,3) c r = 4 | 408 | 24,4 µs | 5,82% | 16,4% |
| T(2,3) d r = 4, 0,75γmax | 336 | 19,6 µs | 6,50% | 12,7% |
| L(4) c r = 3 (= c8_r3) | 282 | 13,4 µs | 7,72% | 14,6% |
| L(4) d r = 6, γmax | 444 | 18,6 µs | 6,35% | 13,8% |

**Méretezés:**
- 43 T(2,3) és 43 L(4) friss példány (seed 6000–6049, illetve 6000–6090; a projekt generátora és szűrője).
- **416 lövés** karonként és példányonként.
- 175 pub, modellidő 19,64 s, **becsült elszámolt idő 25,34 s** (≤ 26 s).

## Fájlok

- `csomag_tm2\terv_tm2.md` és `.sha256`.
- `csomag_tm2\gate_tm2.py`: `--instances`, `--pred`, `--part k`, `--power`.
- `csomag_tm2\instances.json`.
- `csomag_tm2\gate\pred_*.json`: 172 M1-sor, a §8 csővezetékével (`tm_noisy.one`, q1).
- `csomag_tm2\gate_tm2.json`.
- A `gate_tm2.py` a terv hash-elése után kapta meg a részekre bontott futtatást, amikor a keret 5 folyamatra nőtt. A sorok determinisztikusak, a kapu számítását ez nem érinti.

Nincs futtató, kiértékelő, befagyasztás vagy dry-run. Gép, `QiskitRuntimeService`, hitelesítő adat és commit nem volt.
