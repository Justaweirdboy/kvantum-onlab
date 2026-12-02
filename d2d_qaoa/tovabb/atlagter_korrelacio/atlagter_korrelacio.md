# Miért nincs előnye a KM-QAOA-nak? Átlagtér-QAOA és a kimenet korrelációs rendje (2026-11-29)

- **Mi fut:** csak ideális szimuláció, és a meglévő hardveres countsok újraelemzése. Hardverre semmi nem ment, kvantumplatformot nem hívtam.
- **Előre rögzített terv:** [`terv.md`](terv.md). A fő futások előtt írtam, azóta nem változott (SHA-256 `869ad01f…`, `terv.sha256`). A tervtől való eltérések a végén vannak.
- **Példányok:**
  - nehéz család (`hullam2/nehezseg/peldanykeszlet/`), p = 6–12; kiválasztó i00–i09, teszt i10–i29 (20 példány);
  - a fa-EDA az IWS saját v2-példányain fut (20 db);
  - a hardveres adat p = 4.
- **Rámpaválasztás:** minden módszer ugyanazzal a log-rács keresővel, a kiválasztó példányokon.
  - Elsődleges az E-szabály: ⟨C⟩/⟨C⟩_W minimuma, optimum nélkül.
  - Másodlagos a Q-szabály: a P(opt) maximuma.

## Összefoglaló a beszámolóba (5 sor)

1. Szorzatállapotú (átlagtér) dinamika az ideális KM-QAOA átlagos P(opt)-ját ugyanannyi réteggel visszaadja: k* = 0,7–1,7 minden cellában (p = 6–12, r = 12–64). A trend lapos, de 20 példánnyal az ítélet „eldöntetlen”; a Potts átlagtér-hőkezelés kevesebb söpréssel is eléri („nem nő”).
2. Az egyezés csak átlagos: az átlagtér determinisztikus, a példányok 45–80%-át oldja meg. Sok lövésnél r = 12-n az 1-opt- és SA-újraindítás nyer, ha egy lövés 15–45 kiértékelésnél drágább; r = 32–64-en az ideális QAOA lövésenként erős mintavevő (küszöb 110–1300, p-vel nő), de ez a hardveren futtatott r = 3 10–20-szorosa.
3. A QAOA kimenete erősen korrelált (r = 12-n P(opt) = 10–40 × a saját marginálisai szorzata), de a korreláció páros és hurkos: a páros max-ent a log-nyereség 99–103%-át adja, a Chow–Liu-fa 52–89%-át. Az átlagtér ugyanezt a P(opt)-ot korreláció nélkül, élesebb marginálisokkal éri el.
4. Fa-alapú klasszikus EDA nem pótolja az IWS-QAOA-t (p = 12, w = 1: TTS 23 083 vs 599); a fa TTS-ben a szorzatnál sem jobb, tehát ez nem modellrend-kérdés. Az IWS iterációja a sima KM r = 12 mintavételhez (447–670) képest keveset ad, és w ≳ 115 felett (1-opt-tal w ≳ 35) a kvantumréteg nélküli EDA nyer.
5. A hardveren (p = 4, r = 3, utószűrve) a zaj a korrelációs tényezőt megőrzi: ρ = 0,96 [0,90; 1,02]. A veszteség az érvényes arányban (~37%) és a marginálisokban van.

## 0. Ellenőrzések

- **Csatolás nélkül (β = 0) az átlagtér és a pontos eloszlás egyezik:** a legnagyobb eltérés 6,4·10⁻¹⁶ (p = 4 és 6; r = 3, 12, 32, 64; négy rámpa). A vektorizált keverő azonos a `Sim.mixer`-rel.
- **A korábbi próba számai pontosan visszajönnek** (`precheck.log`):
  - p = 8, projektrámpa: pontos 3,46%, átlagtér 0,88%;
  - korrelációs bontás: 3,34 / 0,24 / 1,18% és 0,82 / 0,06 / 0,26%.
- **A tárolt IWS-adatok visszajönnek.** Az r = 0 EDA tárolt pályáit a saját keretem 0 eltéréssel adja vissza; az IWS r = 12 TTS-e (599, illetve w = 100-nál 20 366) a tárolt pályákból újraszámolva is ennyi.
- **A hardveres dekódolás helyes:** a tárolt `p_opt_post` és `ideal.p_opt` mind a 31 KM-áramkörön ≤ 2·10⁻¹⁶ eltéréssel jön ki.

## 1. Átlagtér-QAOA és Potts-MFA a pontos QAOA-val szemben

### Pontos KM-QAOA, teszt-átlag P(opt) (%)

| p | 1-opt, egy újraindítás | r = 12 projektrámpa | r = 12 E | r = 32 E | r = 64 E | r = 12 Q | r = 32 Q | r = 64 Q |
|---|---|---|---|---|---|---|---|---|
| 6 | 10,3 | 10,58 | 11,16 | 31,08 | 50,23 | 13,55 | 36,57 | 58,85 |
| 8 | 5,4 | 3,23 | 4,52 | 17,94 | 35,25 | 6,85 | 23,41 | 42,84 |
| 10 | 11,5 | 0,65 | 1,94 | 14,74 | 35,90 | 3,90 | 22,32 | 47,64 |
| 12 | 1,9 | 0,19 | 0,81 | 6,97 | 20,12 | 1,43 | 10,77 | 26,84 |

- **Az újrahangolás számít:** p = 12, r = 12-n a projektrámpa 0,19%-ot ad, az E-szabályos 0,81%-ot. A választott dg p-vel nő (2,8 → 4,8).
- Minden E-optimum a rács belsejében van.

### MF és Potts-MFA, teszt-átlag P(opt) (%), E-szabály, mélységenként saját hangolással

| p | módszer | D = 3 | 6 | 12 | 24 | 32 | 64 | 128 | 256 | 1024 | 4096 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | MF | 0,4 | 2,2 | 10,5 | 26,3 | 32,8 | 47,3 | 61,6 | 64,5 | 77,6 | 78,2 |
| 6 | Potts | 5,0 | 25,0 | 35,0 | 44,9 | 35,0 | 65,0 | 60,0 | 55,0 | 50,0 | 50,0 |
| 8 | MF | 0,1 | 0,5 | 3,4 | 12,9 | 19,2 | 29,3 | 38,1 | 54,5 | 63,2 | 64,7 |
| 8 | Potts | 0,0 | 5,0 | 25,0 | 20,0 | 20,0 | 20,0 | 45,0 | 40,0 | 45,0 | 30,0 |
| 10 | MF | 0,0 | 0,3 | 2,6 | 15,6 | 21,3 | 40,6 | 62,6 | 76,1 | 78,0 | 79,1 |
| 10 | Potts | 10,0 | 26,5 | 43,0 | 59,5 | 60,0 | 64,2 | 69,9 | 70,0 | 70,0 | 70,0 |
| 12 | MF | 0,0 | 0,0 | 0,7 | 4,4 | 6,8 | 14,1 | 25,1 | 34,8 | 47,6 | 49,2 |
| 12 | Potts | 5,0 | 10,0 | 15,0 | 24,1 | 24,8 | 43,6 | 44,9 | 45,0 | 50,0 | 50,0 |

### A döntő mennyiség: k* = D*/r

- D* az a mélység, ahol az MF (illetve a Potts) teszt-átlaga eléri a pontos QAOA r-en mért teszt-átlagát.
- Szögletes zárójelben a 95%-os bootstrap-CI (tesztpéldányokon, 2000 ismétlés).
- Az MF-cellákban utána jön a k_i, a példányonkénti változat mediánja, és az a hányad, ahol D ≤ 64r-ig eléri.

| p | MF, r = 12 | MF, r = 32 | MF, r = 64 | Potts, r = 12 | Potts, r = 32 | Potts, r = 64 |
|---|---|---|---|---|---|---|
| 6 | 1,02 [0,80; 1,28] · 1,1; 85% | 0,93 [0,66; 1,74] · 0,87; 85% | 1,27 [0,77; 4,89] · 0,89; 85% | 0,31 [0,25; 0,54] | 0,27 [0,14; 1,10] | 0,61 [0,13; 5,09] |
| 8 | 1,11 [0,81; 1,82] · 11; 65% | 0,94 [0,69; 2,68] · 4,3; 65% | 1,73 [0,78; 3,31] · 2,3; 65% | 0,47 [0,31; 0,81] | 0,32 [0,27; 3,34] | 1,74 [0,17; 7,29] |
| 10 | 0,84 [0,71; 1,05] · 1,0; 85% | 0,72 [0,62; 1,03] · 0,81; 85% | 0,70 [0,60; 1,14] · 0,67; 85% | ≤ 0,25 | 0,11 [0,09; 0,19] | 0,12 [0,08; 0,30] |
| 12 | 1,04 [0,80; 2,74] · > 64; 45% | 1,02 [0,70; 2,24] · 76; 50% | 1,36 [0,88; 3,66] · 70; 50% | ≤ 0,25 [0,25; 1,02] | 0,12 [0,09; 0,46] | 0,22 [0,09; 0,87] |
| trend: 6b [CI] | −0,10 [−0,63; +1,13] | +0,01 [−1,03; +1,13] | −0,31 [−1,72; +1,21] | −0,55 [−1,40; +1,24] | −1,48 [−3,72; +0,79] | −2,49 [−5,99; +0,83] |
| ítélet | eldöntetlen | eldöntetlen | eldöntetlen | eldöntetlen | nem nő | nem nő |

A 6b a log₂ k* növekménye p = 6 → 12 között, OLS-ből. A terv szerint „nő”, ha a CI alsó határa > 0 és 6b ≥ 2; „nem nő”, ha 6b CI-jének felső határa ≤ 1.

- **Ítélet.**
  - **MF: összesítve eldöntetlen.** Mindhárom r-en a pontbecslés lapos (6b = −0,31…+0,01, vagyis p = 6 → 12 között 0,8–1,0-szeres változás). A CI felső határa (+1,1…+1,2) azonban épp a „nem nő” küszöb (1) fölött van.
  - **Potts-MFA: összesítve „nem nő”.** A balról cenzúrázott értékek (≤ 0,25) a meredekséget lefelé torzítják.
- **A Q-szabállyal** (másodlagos) az MF k*-ja 1,0–2,2, a trend szintén lapos és eldöntetlen.
- **A korábbi próbában nem látott i20–i29 rész** (10 példány) MF-k*-ja 0,7–1,6, ugyanabban a sávban.

### Átlagos egyezés, nem példányonkénti

Az alábbi tábla terven kívüli. Az N mintából legalább egy optimum valószínűségét mutatja, átlag_i [1 − (1 − q_i)^N] (%), E-szabállyal. Az MF és a Potts a végső szorzateloszlásból mintavételez. Az 1-opt-oszlop újraindításonként értendő.

| p | r | N = 1 / 10 / 100 / 1000: pontos QAOA(r) | MF D = r | MF D = 64r | Potts D = r | Potts D = 64r | 1-opt újraindítás |
|---|---|---|---|---|---|---|---|
| 6 | 12 | 11 / 67 / 100 / 100 | 11 / 48 / 69 / 87 | 77 / 80 / 80 / 80 | 35 / 35 / 35 / 35 | 50 / 50 / 50 / 50 | 10 / 64 / 99,9 / 100 |
| 8 | 12 | 4,5 / 36 / 98 / 100 | 3,4 / 17 / 38 / 60 | 63 / 65 / 65 / 65 | 25 / 25 / 25 / 25 | 55 / 55 / 55 / 55 | 5,4 / 40 / 98 / 100 |
| 10 | 12 | 1,9 / 18 / 81 / 100 | 2,6 / 20 / 60 / 74 | 77 / 80 / 80 / 80 | 43 / 50 / 50 / 50 | 70 / 70 / 70 / 70 | 12 / 65 / 99,6 / 100 |
| 12 | 12 | 0,8 / 7,8 / 53 / 99,5 | 0,7 / 5,1 / 15 / 28 | 42 / 45 / 45 / 45 | 15 / 15 / 15 / 15 | 50 / 50 / 50 / 50 | 1,9 / 16 / 65 / 98,5 |
| 12 | 64 | 20 / 79 / 99,9 / 100 | 14 / 25 / 26 / 31 | 49 / 50 / 50 / 50 | 44 / 45 / 45 / 45 | 50 / 50 / 50 / 50 | 1,9 / 16 / 65 / 98,5 |

- **Az MF és a Potts gyakorlatilag determinisztikus.** A megoldott példányok arányánál telítődik, ezért az átlagos P(opt) itt a megoldott példányok aránya.
  - D = 64-en az MF-példányok 35–75%-a 1% alatt, 15–60%-a 50% fölött van, és csak 0–15% esik a kettő közé.
  - A pontos QAOA r = 64-en egyetlen példányon sincs 1% alatt.
- **Sok lövésnél a pontos QAOA minden példányon eléri az optimumot, az MF nem.**
  - r = 12-n az 1-opt újraindítás mintánként hasonló: p = 8–12-n N = 1-nél jobb, p = 6-on és p = 12, N = 1000-nél kicsit rosszabb. Egy újraindítás átlagosan 33 / 56 / 102 / 109 kiértékelés p = 6 / 8 / 10 / 12-n.
  - Már r = 32-n a pontos QAOA lövésenként jobb egy újraindításnál (p = 12: 7,0% vs 1,9%; p = 8: 17,9% vs 5,4%), r = 64-en még inkább (p = 12: 20% vs 1,9%).

**Lövésár-küszöb, a terven kívül** (`ak_breakeven.py`). A tábla a w* lövésárat mutatja (kiértékelés/lövés). Eddig a pontos QAOA(r)-mintavétel TTS99-e jobb, mint a klasszikus újraindításoké. A TTS99 a példányonkénti 1 − (1 − q_i)^N átlagából jön, a legjobb N-nél.

- Egy lövés ára w + 1.
- Az 1-opt-újraindítás ára a példányfájlok átlaga.
- Az SA-futás ára 250 kiértékelés, a nehézségi elemzés hangolt beállításával és futásonkénti sikerével.

| p | r = 12: 1-opt / SA | r = 32: 1-opt / SA | r = 64: 1-opt / SA |
|---|---|---|---|
| 6 | 35 / 36 | 112 / 117 | 210 / 219 |
| 8 | 46 / 42 | 200 / 181 | 441 / 399 |
| 10 | 15 / 17 | 132 / 143 | 370 / 399 |
| 12 | 45 / 35 | 405 / 318 | 1 263 / 992 |

- **r = 12-n** a klasszikus újraindítás már 15–45 kiértékelés/lövés fölött nyer.
  - [Saját becslés, a 2. hullám alapján] Egy valódi r = 3-as lövés ~0,3 ms, ez kb. 300 darab µs-os kiértékelés ára.
- **r = 32–64-en** az ideális QAOA küszöbe 110–1300, és p-vel nő. Itt az ideális szimulációban van előnyre esély.
  - Ehhez azonban a hardveren futtatottnál 10–20-szor mélyebb áramkör kell.
  - Zajjal, illetve SA-nál erősebb klasszikus módszerrel nem vetettem össze.

### Mechanizmus (r = 12, példányonként, terven kívüli)

A pontos állapot regiszterenkénti marginálisai szélesek: a legnagyobb komponens átlaga ≈ 0,5. A szorzatuk P(opt)-ja csak 1/10–1/40-e a pontosnak. Az MF ugyanannyi réteggel élesebb marginálisokat ad (≈ 0,77), és nagyjából a pontos P(opt)-ot éri el:

| p | pontos | a pontos marginálisok szorzata | MF D = 12 | Spearman(szorzat, MF) | élesség pontos / MF | TV regiszterenként |
|---|---|---|---|---|---|---|
| 6 | 11,16 | 1,17 | 10,53 | 0,73 | 0,49 / 0,78 | 0,31 |
| 8 | 4,52 | 0,26 | 3,44 | 0,70 | 0,51 / 0,79 | 0,30 |
| 10 | 1,94 | 0,10 | 2,59 | 0,85 | 0,53 / 0,77 | 0,26 |
| 12 | 0,81 | 0,02 | 0,67 | 0,72 | 0,52 / 0,76 | 0,26 |

- **Két út, azonos eredmény.** A pontos QAOA a valószínűséget korrelációkba teszi, az MF éles marginálisokba. A két út átlagban ugyanannyi P(opt)-ot ad.
- **Ugyanazok a példányok könnyűek mindkettőnek** (Spearman 0,70–0,85).
- **Potts kontra MF azonos mélységen** (páros különbség):
  - kis D-n (12–64) a Potts-MFA többnyire jobb, legfeljebb 40 ponttal;
  - nagy D-n (≥ 256) p ≤ 10-en az MF jobb, 6–35 ponttal;
  - p = 12-n nagy D-n nincs különbség.

## 2. A pontos QAOA-kimenet korrelációs rendje

- Az adatok a tesztpéldányok pontos eloszlásai.
- A φ_m a log-nyereség megfogott hányada: φ_m = átl log(P_m/P_szorzat) / átl log(P_pontos/P_szorzat).
- A harmadrendű modell csak p = 6, 8 (minden rámpa) és p = 10 E r = 12 mellett készült. p = 12-n csak az E és a projektrámpa r = 12 szerepel (lásd: eltérések).

| p | rámpa | pontos | szorzat | Chow–Liu | páros max-ent | harmadrendű | φ_fa | φ_páros | φ_hármas |
|---|---|---|---|---|---|---|---|---|---|
| 6 | proj. r = 12 | 10,58 | 1,10 | 3,97 | 10,41 | 10,53 | 0,57 | 0,99 | 1,00 |
| 6 | E r = 12 | 11,16 | 1,17 | 4,31 | 11,29 | 11,17 | 0,58 | 1,01 | 1,00 |
| 6 | E r = 32 | 31,08 | 4,54 | 19,91 | 31,00 | 31,05 | 0,77 | 1,00 | 1,00 |
| 6 | E r = 64 | 50,23 | 11,85 | 41,22 | 50,10 | 50,22 | 0,87 | 1,00 | 1,00 |
| 8 | proj. r = 12 | 3,23 | 0,22 | 1,09 | 3,30 | 3,26 | 0,56 | 1,01 | 1,00 |
| 8 | E r = 12 | 4,52 | 0,26 | 1,64 | 4,86 | 4,59 | 0,59 | 1,02 | 1,01 |
| 8 | E r = 32 | 17,94 | 1,81 | 11,21 | 18,01 | 17,92 | 0,78 | 1,00 | 1,00 |
| 8 | E r = 64 | 35,25 | 7,22 | 28,36 | 35,09 | 35,22 | 0,89 | 1,00 | 1,00 |
| 10 | proj. r = 12 | 0,65 | 0,05 | 0,21 | 0,66 | – | 0,55 | 1,01 | – |
| 10 | E r = 12 | 1,94 | 0,10 | 0,56 | 1,87 | 1,93 | 0,56 | 0,99 | 1,00 |
| 10 | E r = 32 | 14,74 | 1,37 | 7,56 | 14,59 | – | 0,72 | 1,00 | – |
| 10 | E r = 64 | 35,90 | 8,22 | 27,76 | 35,69 | – | 0,83 | 1,00 | – |
| 12 | proj. r = 12 | 0,19 | 0,01 | 0,04 | 0,21 | – | 0,52 | 1,03 | – |
| 12 | E r = 12 | 0,81 | 0,02 | 0,17 | 0,89 | – | 0,56 | 1,02 | – |

- **Ítélet** (terv: φ_fa < 0,5 → „fánál magasabb rendű”; φ_páros ≥ 0,8 → „a páros modell elég”): **a páros (hurkos) modell elég, harmadrendű tag nem kell.**
  - A fa a log-nyereség 52–89%-át fogja meg, a „nagy része fánál magasabb rendű” küszöböt (φ_fa < 0,5) tehát nem lépi át.
  - A páros max-ent az egészet megfogja (0,99–1,03), a hármas sem ad hozzá.
  - A KL(pontos ‖ modell) a szorzatnál 1,7–3,0 nat, a fánál 0,7–1,7, a páros modellnél 0,03–0,33.
- **A fa a mélységgel egyre jobb** (φ_fa 0,58 → 0,88, r = 12 → 64): a mélyebb QAOA kimenete koncentráltabb és fához hasonlóbb.
- **A degenerált optimumú példányokon** (n_opt > 1: p = 6-on 9, 8-on 2, 10-en 6, 12-n 5 darab) ugyanez a kép: φ_fa 0,50–0,89, φ_páros 0,99–1,03 (`corr_tablak.md`).
- **Ez reprezentálhatóság, nem költség.** A páros marginálisokat a pontos állapotból vettem. Azt mutatja, hogy a hasznos korreláció páros, de hurkos, nem fa. Azt nem mutatja, hogy klasszikusan olcsón megkapható.
  - [Nem mértem] Ez a páros Potts-modell Gibbs-eloszlásához hasonló kimenetre utal. Hogy egy hangolt hőmérsékletű klasszikus mintavevő ugyanezt adja-e, külön kérdés.

## 2b. Fa-alapú EDA kvantumrétegek nélkül, az IWS-QAOA kontrolljaként

- **Beállítások:** ugyanazok a példányok (v2, 20 db), M, T = 8, ε, β_T = 15, 4 húzás, egyenletes kezdés és ugyanaz a Boltzmann-súlyozás.
- **Elszámolás:** TTS99, egy húzás = 1, plusz 1 kiértékelés és 1 frissítési súly, mintánként. Az IWS-nél egy lövés = w.
- **w\*:** az a lövésár, amely fölött a klasszikus EDA jobb.

| p = 12 | P(opt) 1. → 8. (→ 30.) iteráció | TTS99, w = 1 (T ≤ 8 / T ≤ 30) | w* |
|---|---|---|---|
| IWS-QAOA r = 12 (ε = 0,2) | 2,0 → 69,8% | 599 (w = 100: 20 366) | – |
| sima KM r = 12 mintavétel | 2,04% minden mintán | 447 | – |
| szorzat-EDA (= r = 0), ε = 0,2 | 0,0 → 0,6 (→ 1,4)% | 24 093 / 23 999 | 119 |
| Chow–Liu-EDA, ε = 0,2 | 0,0 → 0,9 (→ 3,0)% | 23 083 / 19 569 | 114 |
| MIMIC-EDA, ε = 0,2 | 0,0 → 0,7 (→ 2,9)% | 24 500 / 18 790 | 121 |
| szorzat / Chow–Liu / MIMIC + 1-opt, ε = 0,2 | 74,7 / 56,2 / 55,9% (medencetömeg) | 7 487 / 8 749 / 13 374 | 35 / 42 / 65 |
| szorzat / Chow–Liu / MIMIC, ε = 0,02 | 8,1 / 7,0 / 14,5% (→ 32 / 21 / 28%) | 13 568 / 45 006 / 27 175 | 66 / 223 / 134 |
| szorzat / Chow–Liu / MIMIC + 1-opt, ε = 0,02 | 99,3 / 98,4 / 97,5% | 6 540 / 6 928 / 9 320 | 31 / 33 / 45 |

- **A fa-EDA nem éri el az IWS r = 12-t** (TTS 23 083 vs 599 w = 1-en). A kvantumréteg nélküli EDA-k csak w ≳ 115 felett nyernek, 1-opt-javítással w ≳ 31–65 felett. Ez minden p-n így van (p = 4–10: Chow–Liu- és MIMIC-EDA w* 59–119, `eda_tablak.md`).
- **Ez nem modellrend-kérdés.**
  - ε = 0,2-vel bármely vágott klasszikus modell P(opt)-ja legfeljebb 0,8^12 ≈ 6,9% egy optimumra; a példányok optimumszámával legfeljebb 13,7% (`precheck.log`). A 69,8% tehát eleve elérhetetlen.
  - ε = 0,02-vel a vágás alig köt, mégis TTS-ben a Chow–Liu- és a MIMIC-EDA rosszabb a szorzat-EDA-nál (p = 4–12). A 8. iterációs P(opt)-ban a MIMIC p = 12-n jobb (14,5 vs 8,1%). A terv második feltétele így nem teljesül.
  - Hogy miért rosszabb (például kevés effektív minta a súlyozás után), azt nem mértem.
- **Az IWS iterációja a sima mintavételhez képest keveset ad.** A w = 1-es előny nagyrészt a QAOA r = 12 kezdő P(opt)-jából jön (2,0%).
  - Ugyanezekből a tárolt adatokból, a példányonkénti `q_plain`-ből a sima KM r = 12 mintavétel TTS-e 447 (mintánként lövés + kiértékelés), illetve 670 (az IWS-sel azonos, mintánként w + 2-es elszámolással). Az IWS-é 599.
  - w = 100-nál 22 570 vs 20 366, vagyis az IWS kb. 10%-kal jobb.
  - Ezek a v2-példányok, nem a nehéz család. A nehéz családon a pontos r = 12 P(opt)-ját az 1. rész szerint az MF átlagban azonos mélységgel hozza.

## 2c. Ugyanez a bontás a hardveres countsokon

- **Adat:** a 6. és a 7. kingstoni futás KM r = 3 áramkörei (p = 4).
  - 6. futás: `results_hw5/hw/runs/submit_20261124_150528`, job dc2pj9ts2omc738cdalg. Az eval-md „ötödik futás”-nak hívja.
  - 7. futás: `results_hw6/hw/runs/submit_20261125_180758`, job dc3hbr2nj2vs73dibgh0.
  - 15 + 16 = 31 áramkör, áramkörönként 2048 lövés, ebből átlagosan 760 érvényes.
- **Feldolgozás:** regiszterszintű utószűrés. A κ = P(opt)/P_szorzat a korrelációs tényező.
- **Null:** az ideális eloszlásból ugyanannyi érvényes lövéssel vett minta, 1000 ismétlés.
- **Összesítés:** mértani átlag, bootstrap az áramkörökön és a lövéseken.

| | P(opt) hw / ideális | P_szorzat hw / ideális | κ hw | κ null | κ ideális | ρ = log κ_hw / log κ_null | veszteség log(P_id/P_hw) = marginális + korreláció |
|---|---|---|---|---|---|---|---|
| mind a 31 | 12,4 / 14,7% | 5,04 / 5,68% | 2,47 [2,31; 2,61] | 2,56 | 2,56 | 0,96 [0,90; 1,02] | 0,18 = 0,14 + 0,04 [−0,00; 0,09] |
| 6. futás (15) | 13,7 / 15,7% | 5,60 / 6,04% | 2,45 | 2,58 | 2,58 | 0,95 [0,87; 1,03] | 0,14 = 0,09 + 0,05 |
| 7. futás (16) | 11,2 / 13,7% | 4,51 / 5,35% | 2,48 | 2,54 | 2,55 | 0,97 [0,89; 1,05] | 0,21 = 0,18 + 0,03 |

- **Ítélet** (terv: „törli”, ha ρ CI-felső határa < 0,25; „megőrzi”, ha az alsó > 0,75): **a zaj a hasznos korrelációt megőrzi.**
  - Az utószűrt P(opt) veszteségének kb. 80%-a a marginálisokban van, 20%-a a korrelációban (ez utóbbi CI-je a 0-t súrolja).
- **Korlátok:**
  - Ez az érvényes altérben, p = 4-en és r = 3-on igaz. Itt a fa szinte pontos: az ideális pontos/fa hányados mediánja 1,03.
  - Az ~37%-os érvényes arányból jövő nyers veszteség ezen a bontáson kívül esik. A nyers P(opt) 4–5%, az utószűrt 11–14%.
  - Az 1013-as horgonypéldány mindkét futásban szerepel.
- **Kontroll, a terven kívül:** a 6. futás két W-only (r = 0) áramköre, ahol ideálisan κ = 1.
  - A κ_hw értéke 1,01, illetve 1,33. Az utóbbi 27 optimum-találat a hw-marginálisok szorzatából várt 20,2 helyett, ez kb. 1,5σ.
  - Zaj által keltett korrelációra tehát nincs szilárd jel.

## Együtt: miért nincs előny?

- **Mintánként a kvantumrétegek P(opt)-ja klasszikusan pótolható.** Szorzatállapotú dinamika ugyanannyi réteggel átlagban ugyanannyit ad, ez O(D·p²) művelet a pontos O(r·3^p) helyett. A standard Potts átlagtér-hőkezelés még kevesebből is.
- **A QAOA-kimenet korrelációja valódi, de alacsony rendű és nem egyedi.**
  - Páros, hurkos szerkezet, amelyet a páros max-ent teljesen leír.
  - Ugyanaz a P(opt) korreláció nélkül, élesebb marginálisokkal is elérhető.
- **A pontos QAOA ott marad előnyben, ahol a determinisztikus átlagtér nem tud szórni:** sok lövésből minden példányon célba ér.
  - r = 12-n az 1-opt- és SA-újraindítás ezt már 15–45 kiértékelés/lövés ár fölött olcsóbban hozza. Ez egyezik az 1–2. hullámmal.
  - r = 32–64-en az ideális QAOA küszöbe 110–1300, p-vel nő: itt az ideális szimuláció előnyt enged.
  - Ehhez viszont a hardveren futtatottnál 10–20-szor mélyebb áramkör kell. Zajjal és SA-nál erősebb klasszikus módszerrel nem vetettem össze.
- **A fa-EDA-kontroll szerint a hiányzó klasszikus darab nem a modellrend.** Az IWS w = 1-es előnye nagyrészt a sima QAOA-mintavételé, és reális lövésárnál (w ≳ 35–120) eltűnik.
- **A hardver nem ezt a korrelációt veszti el, legalábbis p = 4, r = 3-on.** Ott a zaj a marginálisokat rontja és az érvényes arányt viszi el, a korrelációs tényező megmarad.
  - A hardverközeli mélységben (r ≤ 12) tehát már az ideális esetben sincs előny.
  - Hogy mélyebb áramkörön a zaj mit törölne, azt ez a mérés nem mondja meg.

## Eltérések a tervtől és terven kívüli elemzések

- **IPF-kör és tűrés.** A gép a futások alatt végig 100%-on volt: más sessionök kb. tíz folyamata futott, a pontos p = 12 tizedakkora sebességgel ment, mint a próbaidőzítésben.
  - A harmadrendű max-ent csak p = 6, 8 (minden rámpa) és p = 10 E r = 12 (tűrés 10⁻⁷) mellett készült.
  - p = 12-n csak a páros modell készült, E r = 12 és projektrámpa r = 12 mellett, tűrés 10⁻⁷.
  - A 10⁻⁶ és 10⁻⁹ tűrés a P(opt)-ot p = 8/10-en 4 tizedesig azonosan adta (időzítő próba).
  - A harmadrendű illesztések legnagyobb marginális-hibája 8·10⁻⁷; többnyire a 2000 söprésnél álltak meg.
  - r = 32/64-en a páros IPF 2000 söprés alatt nem érte el a 10⁻⁹-es tűrést. A legnagyobb marginális-hiba 1,4·10⁻⁵ (p = 8, r = 64), ez a P(opt)-hoz képest elhanyagolható. r = 12-n mindenhol konvergált.
- **Pontos p = 6–10 egy plusz folyamatban.** Ugyanazzal a kóddal és determinisztikusan futott, hogy a korrelációs rész hamarabb indulhasson.
- **Írási verseny p = 12-n.** A két párhuzamos pontos p = 12 folyamat (r = 64, illetve r = 12/32) ugyanabba a JSON-ba írt. Az `ak_merge_p12.py` figyelő egyesítette a mélységeket: az r = 64 mentése után visszaírta a 12-t és a 32-t (`run_merge_p12.log`).
- **A kiértékelő szkriptek a terv után készültek** (`ak_report1.py`, `ak_corr_an.py`, `ak_eda_an.py`). A hiányzó cellák kezelése utólagos javítás. A döntési szabályok a terv szerintiek.
- **Terven kívüli elemzések** (a tanácsadó javaslatára):
  - az N-mintás siker-tábla és a mechanizmus-tábla (`ak_extra.py`);
  - a W-only kontroll;
  - a sima KM-mintavétel TTS-e a tárolt `q_plain`-ből;
  - a lövésár-küszöb az 1-opt és az SA ellen (`ak_breakeven.py`, `breakeven.json`).

## Korlátok

- **Kevés adat:** 20 tesztpéldány és négy méret. A k*-CI-k szélesek, p = 12-n a felső határ 2–4, ezért az MF-trend eldöntetlen.
- **A bootstrap csak a tesztpéldányokat húzza újra,** a rámpaválasztás zaját nem. A választott MF/Potts-rámpák mélységről mélységre zajosak, ezért a görbe nem monoton (például Potts p = 8).
- **A Potts-keresés pereme:** nagy D-n a T1 optimuma a rács alsó szélén van (T1 → 0, ott a célfüggvény lapos).
- **A család T(p)-je méretenként változik** (2, 2, 3, 4 elutasítás). Az 1-opt medence nem monoton p-ben.
- **Csak az ideális dinamika:** az MF-rel való egyezés az ideális KM-QAOA-ra vonatkozik, zaj nélkül.
- **A hardveres bontás csak p = 4, r = 3,** ahol már az ideális kimenet is majdnem fa.

## Fájlok

- **Szkriptek:**
  - `ak_lib.py`: MF, Potts, közös kereső, korrelációs modellek;
  - `ak_precheck.py`, `ak_part1.py`, `ak_corr.py`, `ak_eda.py`, `ak_hw.py`, `ak_merge_p12.py`, `run_corr_chain.sh`;
  - kiértékelők: `ak_report1.py`, `ak_corr_an.py`, `ak_eda_an.py`, `ak_extra.py`, `ak_breakeven.py`.
- **Eredmények:**
  - `part1_{exact,mf,mfa}_p{p}.json`, `corr_p{p}_{rámpa}.json`, `eda_p{p}_eps{ε}.json`, `hw_bontas.json`, `extra.json`, `breakeven.json`, `precheck.json`;
  - kiértékelések: `part1_an.json`, `corr_an.json`, `eda_an.json`;
  - a táblák: `part1_tablak.md`, `corr_tablak.md`, `eda_tablak.md`, `extra_tablak.md`;
  - naplók: `run_*.log`, `precheck.log`, `hw_bontas.log`.
