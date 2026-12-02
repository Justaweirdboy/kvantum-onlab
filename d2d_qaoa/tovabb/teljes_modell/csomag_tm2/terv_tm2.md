# tm2: a hagyományos felhasználók hatása a KM gépi előnyére, 8 bináris qubiten (kapu, és GO esetén csomag)

**Mikor készült:** 2026-11-30, a friss példányok, az áramkörök és minden tm2-jóslat előtt. Beküldés nincs; arról a felhasználó dönt. Hash: `terv_tm2.sha256`.

## Kérdés és döntés

**Kérdés:** azonos méreten (8 bináris qubit), ugyanabban a jobban elveszi-e a hagyományos felhasználók hozzáadása a KM előnyét?

**Karok:**
- T(2,3): KM és büntetőtagos;
- L(4): KM és büntetőtagos.

**Elsődleges kontraszt:** a kölcsönhatás.
- I = Δ̄_L − Δ̄_T, ahol Δ_i = P_KM,i − P_pen,i (nyers P(opt), korrekció nélkül).
- A T- és az L-példányok két független készlet, ezért Welch-féle kétmintás t-próba, kétoldali, α = 5%.

**Kimenetek:**
- I > 0, elutasítva: „a felhasználók hozzáadása csökkenti a KM előnyét”;
- I < 0, elutasítva: „növeli”;
- különben: „nincs kimutatható különbség”, ami nem ekvivalencia.

**Teljesség:** minden pub a manifest lövésszámával fut; különben nincs adat.

**Másodlagos (leíró, külön):** Δ_T és Δ_L párosított t-próbával, 95% CI.

## Karok

A §8 M1-hangolás karjai, változatlanul (`..\noisy_T2_3.json`, `..\noisy_L4.json`, rámpa és λ a `..\sel_km.json`/`..\sel_penbin.json`-ból):

| kar | r | λ | rámpa (Δγ; Δβ) | CZ (§8, gyűrű) |
|---|---|---|---|---|
| T(2,3) c | 4 | – | (2,14; 0,23) | 408 |
| T(2,3) d | 4 | 0,75γmax | (1,28; 0,65) | 336 |
| L(4) c | 3 | – | (2,01; 0,235) | 282 (= a 8q3/8q4 c8_r3) |
| L(4) d | 6 | γmax | (1,14; 0,77) | 444 (a 8q4 b8_r6 ugyanez, de λ = γmax+1-gyel) |

**A `cikkhu_es_melyseg.md` B részének tanulsága** (a hosszú KM-áramkört az M1 alulbecsülheti) nem változtat a karokon.
- A középső KM-korrekciót (0,88 → 0,68, log-lineáris a CZ-ben) a §8 kiválasztó M1-átlagokra alkalmazva ugyanazok a mélységek nyernek:
  - T(2,3) c: r = 2: 4,46%, r = 3: 4,42%, **r = 4: 4,59%**;
  - L(4) c: r = 2: 5,58%, **r = 3: 5,93%**, r = 4: 5,58%.
- A büntetőtagosra lapos korrekció jár, így ott sem változik semmi.

## Példányok

- **Generátor és szűrő:** a projekt generátora és szűrője (`tm_core.select_instances_full`; mohó nem optimális, p_rand ≤ 0,02), seed 6000-től sorban.
- **Méretenként 43 példány** (T(2,3) és L(4) külön, független készletek). Egyik sem szerepelt korábban: a korábbi seedek 1000–1500 és 5000–5085.

## Méretezés

- **Lövésszám:** a karonkénti és példányonkénti lövésszám a legnagyobb 16-tal osztható érték, amelyre a becsült elszámolt idő ≤ 26 s.
  - Képlet (csomag4/tm1): max(1,047·m + 3,95; 1,29·m); a modellidőben lövésenként 250 µs ismétlési késleltetés.
  - Az áramkörhosszak a kapu ISA-iból jönnek.
- **Pubok:** 4 · 43 = 172 karpub + horgony (1013 c8, 512 lövés) + 2 SPAM (2 × 512) = **175**.

## Kapu: erő a ténylegesen futó példányokon

**Jóslat.** A §8 M1-csővezetéke (`tm_noisy.one`, q1 kalibráció, §8-elrendezés) a 86 friss példányon, mind a 172 karra. Ha GO, a csomag a saját ISA-in a legutóbbi (14. futás) kalibrációjával újrajósol; a kapu nem ezen múlik.

**Forgatókönyvek** (szorzó a nyers M1 P(opt)-ra, a sor saját CZ-számával; terv3 B):

| forgatókönyv | KM | büntetőtagos |
|---|---|---|
| M1 | 1 | 1 |
| alacsony | ln h a CZ lineáris függvénye, 0,82 (282 CZ) → 0,62 (840 CZ) | 0,93 |
| magas | 0,91 → 0,74 | 0,85 |

**Szórásmodell (elsődleges).** Csoportonként (T, L):
- σ² = Var_i(Δ_i, jósolt) + átlagos binomiális lövészaj a két karon + σ_extra².
- **σ_extra = 3,13 pont.** A 8q4 (13. futás, 43 példány, 480 lövés) gépi Δ_i-szórásából (3,49–3,74 pont) levonva az M1 példányközi szórását (0,91–1,15) és a lövészajt (1,53–1,55). A három kontraszt (b8_r6, r8, r10): 3,19 / 3,26 / 2,92 pont, négyzetes átlaguk 3,13.
- A gépi Δ_i és az M1-féle Δ_i korrelációja ott 0,00–0,23 volt. A gépi példányszórás tehát nagyrészt nem az, amit az M1 jósol.
- Mellékesen közlöm σ_extra = 0-val is (tiszta M1); a kapu nem ezen múlik.

**Erő:** Welch-féle nemcentrális t-közelítés (Welch–Satterthwaite-szabadságfok), kétoldali α = 5%.

**GO-feltétel** (a szülő session előre rögzített kapuja, az elsődleges szórásmodellel):
- erő ≥ 70% az M1-jóslatnál, **és**
- erő ≥ 50% az alacsony forgatókönyvnél.

**Ha nem teljesül: NO-GO.**
- Csomag nem épül: nincs futtató, kiértékelő, befagyasztás és dry-run.
- A kapuhoz számolt áramkörök és jóslatok a `gate\`-ben maradnak.

**Ha teljesül:** csomag a `csomag_tm1` mintájára, tag `d2d_tm2`, a fenti döntési szabállyal. Előtte egy kiegészítés rögzíti a csomag saját jóslatát.

Gép, `QiskitRuntimeService`, `--submit`, `--real-backend`, hitelesítő adat és commit nincs.
