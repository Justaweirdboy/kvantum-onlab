# Terv: olcsóbb kényszermegőrző keverő a teljes modellen, T(4,4)

2026-11-30. Ezt a fájlt a rámpahangolás és minden P(opt)-számítás előtt hash-elem (`terv_ok.sha256`). Gépidő nincs, IBM-hívás nincs.

## Ami a terv előtt már megvan (csak CZ-szám és egyezés, P(opt) nem)

`ok_bontas.py` → `bontas.json`. 5 tesztpéldány, minden példányon ugyanaz:

- **A c_r4 bontása.** A rögzített gyűrűn, a tm1 c-elrendezésével 840 CZ. Útvonalazás nélkül (minden-mindennel) 404 CZ:
  - fázisszeparátor: 44 ZZ-tag × 2 CZ × 4 réteg = 352;
  - keverő: 4 regiszter × 3 CZ × 4 réteg = 48;
  - kezdőállapot: 4.
  - Az útvonalazás így kb. 436 CZ (52%).
- **A keverő a 840-ből 48 (5,7%).** Mixer nélkül a gyűrűn 883 lett (transpilerzaj), a keverő útvonalazási többlete tehát nem mérhető.
- **A d_r4 ugyanazon a gráfon fut:** 44 tag, plusz a 4 λ-tag ugyanazokon a párokon, ahol a KM-keverő hat. 854 CZ, útvonalazás nélkül 384.
- **Változatok** (azonos rámpával, csak CZ-szám):
  - `star2`: Ta·Tb, két egyátmenetes kapu, 825 CZ;
  - `alt1`: rétegenként Ta / Tb felváltva, 809 CZ.
  - A 12 qubites áramkör ideális eloszlása a 3 szintű szimulátorral 10⁻¹⁵-en belül egyezik, mindhárom változatnál.
  - Ta = elutasítás ↔ 0. csatorna, Tb = elutasítás ↔ 1. csatorna. A |11⟩ fázisa π-re állítva egy kapu 1 CZ; a |11⟩ nem népesül, ez szabad.
- **Fázisszeparátor:** a „bin” kódban minimális. Minden csatornaindikátor egyváltozós, így minden α- és β-tag pontosan egy ZZ, a 44 tag mind nem nulla. A KM-ben ingyenes a_k·b_k = 0 azonosság a meglévő tagokat nem csökkenti.
- **Útvonalazás és elrendezés:** a két kar gráfja azonos. Az útvonalazás vagy az elrendezés javítása mindkét karnak egyformán jár, sorrendet nem fordít. A c-elrendezés a d-nél kb. 35 CZ-vel jobb a c-áramkörre, és a d is a sajátját használja.

## Mit futtatok (2–3. lépés)

1. **Rámpa.** A `V3.select_ramp_full(…, "cp_seq", r = 4)`, energiaszabály, a 10 kiválasztó T(4,4)-példányon, `alt1`-re és `star2`-re külön, a `KMSimK` szimulátorral. Csak r = 4.
2. **Ideális P(opt)** a 30 tesztpéldányon: `alt1`, `star2`, és ellenőrzésként `seq` a tm1-rámpával (meg kell egyeznie a `noisy2_T4_4.json` c_r4 ideális értékeivel).
3. **ISA:** a tm1 c-elrendezése, 10 transpile-seed, a legkisebb CZ.
4. **M1** csak az `alt1`-re, a 30 tesztpéldányon. Ugyanaz az út, mint a `tm_noisy2.one`: `fit_M1.json`, q1 kalibráció, nyers P(opt). Így közvetlenül összevethető a meglévő c_r4 (1,10%) és d_r4 (1,11%) sorokkal ugyanezen a 30 példányon. Indok: kb. 66 s/sor, a keret kb. 2 óra.
5. **A `star2` M1-helyettesítője:** P_id(star2) · [P_M1(alt1) / P_id(alt1)], példányonként. Ez a `star2`-nek kedvez, mert 16 CZ-vel több, mégis az `alt1` arányát kapja.

## Döntési szabály (a változatonként rögzített mérőszám alapján)

**Gépi korrekció** a `cikkhu_es_melyseg.md` B szerint (`tm_terv3_B.py` képletei):
- h_c(CZ): a KM-görbe log-lineárisan a CZ-ben. Változatai: alacsony 0,82 → 0,62; középső 0,88 → 0,68; magas 0,91 → 0,74 (282 és 840 CZ között); a középső ln CZ-ben lineárisan; lapos 0,68.
- h_d ∈ {0,85; 0,89; 0,93}. Ez 15 forgatókönyv.
- Példányonként Δ_i = h_c(CZ_v)·P_v,i − h_d·P_d,i. A P_d a d_r4 meglévő M1-sora, a CZ_v a változat átlagos ISA-CZ-je. Átlag és 95%-os t-CI (df = 29).

**Ítélet a középső forgatókönyvben (0,88 → 0,68, h_d = 0,89):**
- **„várhatóan a d_r4 előtt”**, ha a Δ 95%-os CI alsó határa > 0;
- **„nem dönthető”**, ha a Δ > 0, de a CI tartalmazza a 0-t;
- **„nem kerül elé”**, ha a Δ ≤ 0.

**Mellé közlöm:**
- hány forgatókönyvben pozitív a Δ (a 15-ből);
- a kiegyenlítő h_c* = h_d·P̄_d / P̄_v-t és a középső görbe értékét a változat CZ-jénél;
- leíró jelleggel a korrekció nélküli M1-különbséget (P_v − P_d, páros t-CI) és a c_r4-hez mért változást.

Az elsődleges ítélet az `alt1`-é. A `star2` csak a helyettesítővel kap ítéletet, „becslés” címkével.

## Előre kimondott korlát

A h_c-görbe a `seq`-keverős KM-ből jön (egy futás, 0,68).
- A hibaminta szerint a KM többletvesztesége a pár-regisztereken van, ahol a keverő hat. Egy másik keverő ezt bármelyik irányba megváltoztathatja.
- A korrekció ezt nem tudja modellezni. Ezért közlöm a kiegyenlítő h_c*-t, azaz mekkora gépi arány kellene.
