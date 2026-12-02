# m = 3 terv, kiegészítés (terv_m3_kieg.md)

2026-12-01, kb. 21:55. A `terv_m3.md` (`7a60124b…`, 21:53) érvényes; ez a fájl kiegészíti.

## 1. Időrend: mit láttam e fájl előtt

- **A Fable-tervkritika két jelentést adott.**
  - Az elsőt még a hash előtt beépítettem (a `terv_m3.md` fejléce).
  - A második, részletesebb jelentés a hash és az ideális futás indítása után érkezett. A kritikus ehhez a pilot-seedeken (900100–900899) szerkezeti statisztikát is futtatott (szűrő, opt > 0, a szükséges λ); P(opt)-ot nem számolt.
- **Mit láttam ekkor az m = 3-as adatból:**
  - a futásnaplóban a c3 (KM) kar kiválasztó átlagos P(opt)-ját (`selP`) a T(1,3), L(4) és L(5) rámpáin, valamint a példányszűrő naplóját;
  - semmilyen büntetőtagos (d3, O3-pen) értéket, KM/pen arányt, m = 2-es összevetést vagy zajos adatot nem.
- **Az alábbi pontok egyike sem függ a látott c3-értékektől.** Mind a kritikusé (2. jelentés), és csak hozzáadnak: a 3. pont az M1 elrendezését változtatja, de az M1 még nem futott. Az elsődleges E1-szabály és a kapu változatlan.

## 2. Új, előre rögzített másodlagos elemzések (leíró)

- **E3, kényszerregiszter-számban illesztett pár:** m3 T(3,3) ↔ m2 T(2,3).
  - Mindkettőben 3 tiltott kódszavas regiszter van (m = 3-on 3 felhasználó, m = 2-n 3 pár); a 2^q/n_feas mindkettőnél 2,37.
  - Nyersen és S1-gyel, a terv 5. pontjának címkéivel. Itt a nyers és az S1-arány azonos, mert a kombinatorikus eltolás egyezik.
- **λ-érzékenység (d3A):** a kritikus pilot-statisztikája szerint m = 3-on az érvényes minimumhoz szükséges λ a max_i Σ_k α_{i,k,·}-vel korrelál, nem a γmax-szal.
  - Ezért T(2,3)-on és T(2,4)-en a d3-at λ = f · A skálával is hangolom; A = max_{i,j} Σ_k α[i,k,j] (`tm_select.A_of`, a `terv.md` (b) karjának λ₁-egysége).
  - Ugyanaz az f-rács, ugyanaz a létra.
  - Kimenet: `eval_d3A_*`. A ρ_T,m3 mellett leíróként közlöm; az E1-et nem helyettesíti.
- **Olvasati szabály** (a terv 5. pontjához): ha a nyers E1 KISEBB, de az S1-es nem, a közlés: „a különbség a leszámlálásból (a tiltott kódszavas regiszterek számából) jön”. A Q3 nyers címkéje előre eldőlt (ln 16); csak az S1-változata informatív.

## 3. Változás az M1-ben (még nem futott)

- **T-modelleken (K1, K2) a c3 és a d3 közös elrendezést kap** (`m3_noisy.get_layout`; `V3.choose_layout` mindkét kar r = 2 áramkörével mint referenciával).
  - Ok: a tm3 korlátja („az elrendezés a családdal változik”).
  - Az L(4)-jelölteknél (K3, K4) a qubitszám eltér (8 vs 12), ott karonként marad.

## 4. A gépi rész olvasata (ha GO; a gépi terv ezt veszi át)

- **K1 és K2 állítása:** „van-e M1-en felüli KM-többletveszteség az m = 3-as áramkörön”.
  - „Nincs kimutatható többlet” csak akkor, ha a Z CI-a kizárja a −0,10-et; különben „nem informatív”.
  - A tm3 Z_T-jével csak leíróan vetem össze: más nap, más áramkör, és ott 16 KM-keverő volt (itt 2–6).
- **Új másodlagos (0 s többlet QPU):** a c3-karon a tiltott felhasználói 11 kód aránya, gép/M1. Sok beütésű mennyiség, és csak a felhasználói KM-blokkhoz köthető.
- **A σ_extra = 0,645** (a tm3 nyers within-job értéke a lövészaj levonásával) már tartalmazza a példányok közti M1-szórást. A kapu ezt külön is hozzáadja, így konzervatív (kétszer számolja); így marad.

## 5. Kiegészített korlátok

- **A pár-keverő gráfja m = 3-on 4-kör:** a 0. ↔ 1. csatorna és a 2. csatorna ↔ elutasítás nem szomszédos; m = 2-n a pár teljes 3-gyűrű.
- **A kódkiosztás és a felhasználó/pár β-arány szabad konvenció.**
- **Az affin kiterjesztés a 2. csatornát kitünteti;** más REF-választás más büntetőtagos eredményt adhat.
- **Az O3-KM CZ-száma** a Qiskit általános 3 qubites szintézisétől függ.
- **Az E1 kétmintás,** és a qubitszám is eltér (8 → 10, 10 → 12).

## 6. Selftest-bővítés

A `m3_selftest.py` mérete-listája: + T(3,3), T(2,4).

## 7. Követő ötlet (nem része ennek a vizsgálatnak)

- **KM-keverő mikrobenchmark:** 2–4 qubit, `init_uniform3` + r × `mix3`, költségréteg nélkül.
- Mérendő: a szivárgás a 11 kódba, az M1-hez mérve.
- Ez a blokk ül az m = 2-es párokon is, tehát a tm3 KM-többletveszteségének mechanizmusát közvetlenül tesztelné.
- Néhány tíz CZ, néhány másodperc QPU.

## Hash

A módosított kódfájlok (`m3_run.py`, `m3_noisy.py`, `m3_analyze.py`, `m3_selftest.py`) régi hashe a `terv_m3.sha256`-ban, az új a `terv_m3_kieg.sha256`-ban van.
