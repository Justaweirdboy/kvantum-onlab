# Híd a kiinduló cikkhez: terv (2026-11-29, a futások előtt rögzítve)

**Kérdés.** Mennyi pontatlanságot bír ki ugyanannak a példánynak három felírása, és mit jelent ez a kiinduló cikk (Nemkin, Alghazali, Cinkler, Friedl, Kabódi: *Experiments with QUBO on D-Wave*) megfigyeléseire? Csak ideális (klasszikus) szimuláció, hardver és kvantumplatform nélkül.

## Felírások (ugyanaz a példány)

- **OH(λ): one-hot büntetőtaggal.** Páronként m + 1 bit, büntetőtag λ(Σx − 1)². Ez a cikk felírása (λ₂ = 16).
- **DW(κ): domain-wall.** Páronként m spin, a két végén rögzített virtuális spin (−1, +1), lánc-büntetőtag κ. Csak kéttest-tagok vannak benne (Chancellor 2019).
- **KO: csak a költség.** A one-hot bitek, büntetőtag nélkül, csak az érvényes állapotok között. A kényszert a dinamika tartja (KM-QAOA: XY-keverő, W-kezdés). Ez feltételezi, hogy a keverő tökéletesen tartja a kényszert; erről lásd a „Korlátok” részt.

A λ- és a κ-rács a γmax többszöröse: λ ∈ {0,5; 0,75; 1; γmax + 1; 1,5; 2; 3} · γmax, κ ∈ {0,25; 0,5; 0,75; 1; 1,5; 2; 3} · γmax. A cikk beállításain a λ = 16 is szerepel. Orákulumos referencia, nem választható: 1,1 · λ_min és 1,1 · κ_min. Ez az a legkisebb erősség, amelynél a zajmentes alapállapot az érvényes optimum, és kiszámításához ismerni kell az optimumot.

## Mit jelent a „pontatlanság”

1. **Elsődleges: befagyasztott Gauss-zaj a programozott együtthatókon** (az analóg vezérlési hiba, ICE modellje).
   - **Normálás:** az Ising-alakot (x = (1 − Z)/2) D-Wave-módon normálom, |h| ≤ 4, |J| ≤ 1-re: s = max(max|h|/4, max|J|).
   - **A zaj:** minden nem nulla h_i/s és J_ij/s független N(0, σ²) hibát kap, egy megoldáson belül állandót.
   - **A σ-rács:** 10^(−4 … 0), negyed dekádonként. A cikk kvantálatlan példányain 10^(−9 … 0).
   - **Ellenőrzés:** másodlagos normálásként s = max(|h|, |J|), ezt a kapus áramkör használja.
2. **Másodlagos: b bites kvantálás.** A normált együtthatókat 2^(1−b) lépésre kerekítem, b = 2…12. Ez determinisztikus. Holtversenynél az alapállapotok közül egyenletes véletlennel választok. A cikk 4 bites állítását ez méri.
3. **λ/κ mint tengely:** minden táblában λ, illetve κ szerint bontva.
4. **Mintavételi zaj:** analitikusan, a mintánkénti P(opt)-ból: N₉₉ = ⌈ln 0,01 / ln(1 − P)⌉ minta kell legalább egy optimumhoz 99%-kal.

## Mérőszámok

- **Statikus (tökéletes megoldó):** a programozott, zajos probléma alapállapota pontos leszámolással (OH, DW: mind a 2ⁿ állapot; KO: az (m + 1)^p érvényes állapot).
  - P(opt): az alapállapot érvényes és valódi optimum;
  - az érvényes arány: az alapállapot érvényes;
  - a költségrés: érvényes alapállapotnál (C − C*)/C*.

  Ez felső korlát arra, amit bármely megoldó a programozott problémából kihozhat.
- **Tűréshatár:**
  - σ₉₀ (σ₅₀): az a σ, ahol a tesztpéldányok átlagos P(opt)-ja 90% (50%) alá esik, log-lineáris interpolációval;
  - b₉₀: a legkisebb bitszám, amelynél az átlag legalább 90%.
- **Dinamikus (ideális QAOA, 12 qubit):**
  - a mért P(opt) nyersen és utószűrve, valamint az érvényes arány a σ függvényében, ugyanazzal a zajjal;
  - relatív tűrés: σ_rel90, ahol a P(opt) a zajmentes érték 90%-ára esik;
  - itt a normálás a kapus áramköré (s = max(|h|, |J|)), és a zaj az összes rétegben ugyanaz.

## Példánycsaládok, kiválasztó és teszthalmaz

| Család | Generátor | Méretek | Kiválasztó / teszt |
|---|---|---|---|
| F1 – a cikk kvantált beállítása | a cikk képlete (rekonstrukció): β = P_k f_k² / d^3,5, csatornafüggetlen, lineárisan 1–5-re kvantálva, γ = 15, λ = 16 | p = 4–7, m = 2; m = 1 kiegészítésként | magok 5000–5009 / 5100–5129 |
| F2 – a cikk kvantálatlan beállítása | ugyanaz kvantálás nélkül, γ = 0,002127 (a cikk állandója), λ = 16 | m = 1, p = 2–10 (a cikk tünetének próbája); m = 2, p = 4–6 | 5000–5009 / 5100–5129 |
| F3 – a projekt v3-példányai | `results_v3/instances.json` | p = 4, 5, 6, m = 2 | a meglévő 10 kiválasztó / 30 teszt |
| F4 – nehéz család | `hullam2/nehezseg/peldanykeszlet/` | p = 4, 6 (a DW és a KO p = 8-on is) | i00–i09 / i10–i29 |

- **λ és κ választása:** a kiválasztó példányok átlagos görbéjéből számolt σ₉₀ legyen maximális (holtversenynél a σ₅₀). Ez a büntetőtagosnak és a DW-nek kedvez. A teszt-σ₉₀-et ezzel a választással közlöm.
- **A QAOA-rámpák** a σ = 0-n választott, tárolt rámpák (`results_lambda/lambda_penfair.json`, nyers szabály: KM és büntetőtagos (Δγ, Δβ, λ)). A DW-QAOA ugyanazon a rácson, ugyanazzal a szabállyal kap (Δγ, Δβ, κ)-t a kiválasztó példányokon. σ-nként nem hangolok újra.

## A cikk saját beállításai és a tabukeresés

- **Az F1 kis példányain:** KM-QAOA, büntetőtagos QAOA (λ = 16), domain-wall QAOA, saját tabukeresés, szimulált hűtés, 1-opt és véletlen érvényes tipp egy táblában. Mintánkénti, illetve újraindításonkénti P(opt) és N₉₉.
- **Tabukeresés:** saját megvalósítás, nem a D-Wave TabuSampler. A `dwave-samplers` nincs a környezetben, és a közös `.venv`-be nem telepítek.
  - Egybites lépések a büntetőtagos, bitszintű QUBO-n, így a kényszersértés is megjelenhet. Tabuhossz min(20, n/4), aspiráció, véletlen kezdés, rögzített lépésszám-keret.
  - A cikk méretein (50–250 változó) ott futtatom, ahol az optimum ismert:
    - m = 1: 2^p leszámolás, p ≤ 19;
    - m ≥ p: az optimum 0.
- **A cikk m = 1-es tünete** (D-Wave p ≤ 6-ig optimális, utána fölöslegesen elutasít párokat, kényszersértés nélkül):
  - visszaadja-e a statikus modell az F2-n, és milyen σ mellett;
  - a nem leszámolható méretekre a normált rés (gap/s) a cikk (p, m)-rácsán. Előbb ellenőrzöm leszámolható méreten, hogy a σ* követi-e a gap/s-t; ami ezen túl van, az extrapoláció.

## Önellenőrzés (minden futás előtt)

- Mindhárom felírás energiatáblája az érvényes állapotokon egyezik a `d2d_v2.all_costs`-szal (± állandó).
- σ = 0-n, λ ≥ λ_min mellett P(opt) = 1.
- A KM-QAOA σ = 0-n visszaadja a `results_v3/fixed_ramp.json` egy sorát: 1013-as mag, cp_seq, r = 1, Δγ = 1,81, Δβ = 0,3, P(opt) = 0,098953.
- A büntetőtagos QAOA σ = 0-n egyezik a `d2d_v3.Pen3`-mal.
- Az `ideas_science/exp5_precision.py` pilotjának számai zajon belül visszajönnek: v2, p = 5, m = 2, OH(γmax + 1) σ = 0,01-nél kb. 86%, KO kb. 99,9%.

## Szabályok

Csak a `hid_cikk/` mappába írok, `PYTHONDONTWRITEBYTECODE=1` mellett, alacsony prioritással, legfeljebb 4 BLAS-szállal. A 2 percnél hosszabb futás a háttérben megy. Hardver, hálózat és hitelesítés nincs.
