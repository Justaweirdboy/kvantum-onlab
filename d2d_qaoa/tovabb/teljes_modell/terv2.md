# terv2: bővítés — zajos (M1) hangolás és a hardvercsomag feltétele

2026-11-30, kb. 02:00, a szülő session bővítése után. A `terv.md` (`e3e703a5…`) és a `terv_kieg.md` (`6fa1624e…`) érvényes. Ez a terv a §8 „vázlat”-szabályát felváltja: a 20 s-os vázlat helyett feltételes, előregisztrált csomag készülhet (≤ 40 s becsült elszámolt idő, egy job, ≤ 175 pub, a 12 qubites gyűrűn). A §8 küszöbét ettől függetlenül közlöm. Beküldés, `QiskitRuntimeService`, `--submit` és `--real-backend` nincs; a valódi dry-run, a review és a beküldés a szülőé.

## 0. Amit e terv előtt láttam

- **Ideális D1, 8q-pár (T(2,3)↔L(4)):** ρ = 0,66 [0,58; 0,76], mélységenként 0,45 → 0,94. A mértani KM/pen-arány T(2,3)-on 1,17–1,52, L(4)-en 2,60–1,57.
- **M1-sorok (a §8 futásból és a füstpróbából):**

| modell | példány | kar | r | nyers P(opt) |
|---|---|---|---|---|
| T(2,3) | 1000 | c | 2 | 3,26% |
| T(2,3) | 1000 | d | 2 | 5,34% |
| T(2,3) | 1003 | d | 6 | 7,94% (ideális 22,3%) |
| T(2,3) | 1004 | c | 2 | 3,50% |
| L(4) | 1002 | c | 2 | 6,63% |
| L(4) | 1002 | d | 2 | 3,34% |

- **Mást nem néztem meg:** sem a `noisy_*.json`-t, sem a zajos log többi sorát.

## 1. Kódolás és méret

- Az M1-csővezeték (`core.py`, N = 12) csak 12 fizikai qubitig működik, ezért a one-hot teljes modell (T(2,3) = 13 qubit) nem szimulálható M1-gyel. **A kódolás tehát bináris**; ezt a korlát döntötte el, nem az M1.
- **A. lépés, költségtábla (csak fordítás, M1 nélkül):** c és d, r = 1..6, a T(2,3), T(2,4), T(4,4) első kiválasztó példányán, a 12 qubites gyűrűn, a §8 elrendezési és fordítási szabályával (d: az ideálisan választott λ). Közlöm a CZ-számot és az ALAP-időtartamot.
- **„Észszerű” méret:** mindkét családban CZ(r = 2) ≤ 600 (a 8q4 b8_r8 604 CZ-vel futott). Az M1-kiválasztás a legnagyobb észszerű T-méreten fut (T(4,4) > T(2,4) > T(2,3)): ez S*. Ha S* ≠ T(2,3), a T(2,3) §8-as M1-eredményei leírók maradnak.

## 2. Tisztességes M1-hangolás S*-on (csak a 10 kiválasztó példány)

- **c:** r ∈ {1, 2, 3, 4}, az ideálisan választott KM-rámpával. Ha r = 4 nyer, r = 5, majd r = 6 is fut, amíg a nyertes belső nem lesz.
- **d:** λ ∈ {0,5; 0,75; γmax+1; 1,5}·γmax × r ∈ {1, 2, 4, 6}, mindegyik az adott (λ, r) ideális energiaszabályos rámpájával (`sel_penbin.json` `per_lambda`).
  - Ha r = 6 nyer, r = 8 is fut ugyanazzal a szabállyal számolt rámpával, majd ha az is nyer, r = 10.
  - Ha a λ a rács szélén nyer, a szomszédos érték (0,25, illetve 2) is fut az összes r-rel.
- **Választás:** karonként a legnagyobb átlagos M1 nyers P(opt) a 10 kiválasztó példányon.
- **Értékelés:** a választott két konfiguráció M1-gyel a 30 tesztpéldányon. Ezen alapul a 3. pont.
- **M1:** `fit_M1.json`, a §8-cal azonos (Q1) kalibráció, twirl és DD nélkül.

## 3. Kell-e hardver? (szükségességi feltétel, előre rögzítve)

- **Kérdés:** a teljes modellen a gépen jobb-e a KM (c) a hangolt büntetőtagosnál (d) nyers P(opt)-ban. Ennek az előjelét a szimuláció csak a zajmodell pontosságán belül adja meg.
- **Sáv:** a dokumentált hardver/M1 arány karonként 0,82–0,93 (11–13. futás: c8 0,82 / 0,91 / 0,89; b8 0,83 / 0,85 / 0,86 / 0,88).
- **Képlet:** M_c és M_d a 30 tesztpéldány M1-átlaga. A gépre várható különbség sávja Δ_hw ∈ [0,82 M_c − 0,93 M_d; 0,93 M_c − 0,82 M_d].
- **Ha a sáv tartalmazza a 0-t:** a szimuláció nem dönti el → csomag (4. pont).
- **Ha a sáv teljesen 0 fölött vagy alatt van:** a szimuláció eldönti (e feltevés mellett) → nincs csomag. A jelentés kimondja, miért nem kell a gép.
- **Teljes kontra lecsupaszított a gépen:** nem csomagkérdés.
  - Az ideális S1 (kombinatorikusan normált ρ*) mutatja meg, mennyi marad a számoláson felül.
  - Ha a 8q-páron ρ* CI-je tartalmazza az 1-et, a teljes–lecsupaszított különbség ideálisan nagyrészt kombinatorikus, és ehhez a gép nem ad hozzá.
  - A lecsupaszított modell hardveres Δ-it (8q3: +1,72; 8q4: +1,66 / +1,50 / +1,80 pont) leíró összevetésre használom, összevonás nélkül.

## 4. A csomag (csak ha a 3. pont szerint kell)

- **Hely és minta:** `teljes_modell\csomag_tm1\`, a `kodolas_8q\csomag4` mintájára. Onnan csak másolok és átírok; a `kodolas_8q`-ban semmit nem futtatok, ami oda ír.
- **Sorrend:**
  1. hash-elt `terv_tm1.md` az áramkörök előtt (döntési szabály, erőtábla, példánylista);
  2. áramkörök;
  3. jóslat.
- **Példányok:** a T(S*) generátor és szűrő, friss seedekkel 5000-től (sem a kiválasztó, sem a teszthalmazban, sem korábban hardveren nincsenek; a teljes modell még sosem futott gépen).
- **Karok:** c és d a 2. pont választott konfigurációjával.
- **Méretezés:** a lövésszám a legnagyobb 16-tal osztható érték, amellyel a becsült elszámolt idő (a csomag4 képlete) ≤ 40 s. Mellé 1 horgony (`kodolas_8q\csomag\qpy\c8_r3__i1013.qpy` bájtra azonosan, 512 lövés) és SPAM 2 × 512.
- **Elrendezés:** ugyanaz a 12 fizikai qubit; explicit 16 dt-s ALAP-várakozások; twirl, mérés-twirl és DD ki; tag `d2d_tm1`; Williams-féle (2 karnál AB/BA) kiegyensúlyozott sorrend.
- **Terv-összevetés a hash előtt:**
  - 2 kar × kb. 86 példány (172 pub);
  - 4 kar × 43 (T és L, c és d, azonos napon).
  - Az elsődleges a 2 × 86, kivéve, ha az erőtábla szerint a 4 × 43 a teljes–lecsupaszított kontrasztra legalább 70% erőt ad a 8q-pár ideális effektusánál, és a T-kontrasztra sem esik 50% alá.
- **Döntés:** Δ_i = P_c,i − P_d,i párosított kétoldali t-próba, α = 5%. Kimenetek: „a KM jobb”, „a büntetőtagos jobb”, „nincs kimutatható különbség” (szó szerinti értelmezéssel, ekvivalencia nélkül). Teljesség: minden pub a manifest pontos lövésszámával; részleges job = nincs adat.
- **Jóslat:** M1 a 13. futás (`csomag4\runs\fetch_dc6aj6mq4uuc73abamk0`) `calibration_at_job_time` kalibrációjával és SPAM-jával, az ütemezett csomag-ISA-n (várakozásokkal).
- **Eszközök:**
  - futtató `run_ibm_tm1.py`: `--verify`, `--dry-run` (FakeKingston, 16 dt), `--submit`; fail-closed duplikációvédelem; a `submission.json` a beküldés előtt íródik;
  - kiértékelő `eval_tm1.py` önteszttel;
  - hash-lista.
- **Ebben a sessionben** csak `--verify`, az önteszt és a FakeKingston `--dry-run` fut.

## 5. Mérőszám-gát

Amikor a §8 L(4) `--test` lefut, a c r = 3 tesztátlagnak a korábbi 7,71%-ot kell adnia (ugyanaz a Q1-kalibráció és a 30 v3-tesztpéldány). Ha nem, a T-számok előtt megmagyarázom.

## 6. CPU

Ha a keret szűk, a terv §5 sorrendje szerint előbb a one-hot 20q, aztán a 16q marad el; ezt a kiegészítésben rögzítem.
