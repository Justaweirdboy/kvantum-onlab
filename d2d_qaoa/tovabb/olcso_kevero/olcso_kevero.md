# Olcsóbb kényszermegőrző keverő a teljes modellen, T(4,4)

2026-11-30. Csak szimuláció és transpile; gépidő, `QiskitRuntimeService` és hitelesítő adat nincs.
- **Terv:** `terv_ok.md`, SHA-256 `e9919589c98fd9dad96342f35ad73fb64022ea74dd2b8ab497a9a805b5bf869e`, minden P(opt)-számítás előtt.
- **Kiegészítés:** `terv_ok_kieg.md`, `ac0fd18cd84c4d0d932b881ff020d7187f4767f3ce6db39dc2ac0d694fe470b7`, az M1-számok előtt.
- **Utólagos kiegészítés:** `terv_ok_kieg2.md`, `bc727e81e1672527f881afd339f5485fec52afde1d2362a00b66a4a4eb18437a`, az alt1-eredmény után. Ennek oka: a `star2` valódi M1-futása és a hibás helyettesítő.

## Eredmény röviden

[15. futás, 2026-12-01: a gépi korrekciós görbe, amelyre a „korrigált” Δ-k épülnek, a 15. futás 8 qubites teljes modelljén (408 CZ) nem fogta közre a mért KM-arányt (0,95 a 0,83–0,87 helyett); a korrigált számok ezért kevésbé megbízhatók. A CZ-bontás (keverő 48 / 840) ettől független. `../teljes_modell/HARDVER_EREDMENY_tm2b.md`]

**Nem. Keverőcserével a KM nem kerül a d_r4 elé T(4,4)-en, mert a keverő a CZ-szám kis része.**

- **A c_r4 840 CZ-jének bontása:**
  - keverő 48 (5,7%);
  - fázisszeparátor 352 (42%);
  - útvonalazás kb. 436 (52%);
  - kezdőállapot 4.

  A fázisszeparátor és az útvonalazás a két karon közös: a gráf azonos, a d_r4 4 λ-tagja ugyanazokon a párokon ül, ahol a KM-keverő hat. Ezekhez keverőcsere nem nyúl.
- **A legolcsóbb kényszermegőrző keverő** a rétegenként felváltott egyátmenetes kapu (`alt1`). A |11⟩ fázisa szabad, π-re állítva egy átmenet 1 CZ.
  - 809 CZ-re viszi le a kart (−31). Ennyi mélységnél azonban rossz keverő: ideális P(opt) 2,4% a 7,0% helyett.
  - M1-ben 0,56%; gépi korrekcióval Δ = −0,61 pont [−0,74; −0,47] a d_r4-hez képest. A 15 forgatókönyvből egyikben sem pozitív: **„nem kerül elé”** (ez az előre rögzített elsődleges ítélet).
- **A 2 CZ-s `star2`** (825 CZ) ideálisan közel marad (6,5%).
  - M1-ben 1,07%; a c_r4 1,10%, a d_r4 1,11%.
  - Korrigálva Δ = −0,26 pont [−0,38; −0,13], 0/15 pozitív: **„nem kerül elé”**. Ez utólagos M1-futás, mert a terv helyettesítője hibásnak bizonyult (`terv_ok_kieg2.md`).
  - Kiegyenlítéshez a KM hardver/M1 aránya 825 CZ-n kb. 0,92 kellene, a középső görbe szerinti 0,69 helyett. Ez a büntetőtagos 0,89-énél is több.
- **Egy CZ nélküli keverő sem segítene.** Feltéve, hogy a `seq` ideális minőségét tartja, a c_r4 792 CZ-re menne le. A becslés a CZ-meredekséggel skálázott M1-ből és a gépi korrekcióból:
  - a középső forgatókönyvben −0,11 … −0,15 pont;
  - a 15-ből legfeljebb 1 forgatókönyvben pozitív (magas KM-görbe, h_d = 0,85).

  Ezért a „nem” ezen a korrekción belül a keverőre általában is áll, nemcsak a két kipróbált változatra. Ez becslés, nem mérés.
- **Útvonalazás:** 200 transpile-seeddel mindkét kar kb. 4–6%-ot nyer (c_r4: 807, `star2`: 791, d_r4: 801). A d_r4 valamivel többet nyer, így ha mindkét kar a legjobb talált CZ-n fut, a KM hátránya kicsit nő:
  - c_r4: −0,31 … −0,28 pont;
  - `star2`: −0,33 … −0,30 pont;
  - 0/15 pozitív.
- **Ami nyitva marad:** a hibaminta szerint a KM többletvesztesége a pár-regisztereken van, éppen ahol a 3 CZ-s keverő hat. A `star2` ezt két 1 CZ-s kapura cseréli, és 1,6 µs-mal rövidebb. Hogy ez a gépen javít-e a 0,68-as arányon, azt az M1 nem tudja megmondani (az M1 szerint a `star2` ≈ c_r4); csak gépi futás döntené el.

## 1. A c_r4 840 CZ-jének bontása

`ok_bontas.py` → `bontas.json`. Öt tesztpéldányon néztem, és a CZ-szám példányonként azonos: a tagok szerkezete mindenütt ugyanaz, a szögek általánosak.

| rész | CZ | a 840 hányada |
|---|---|---|
| fázisszeparátor: 44 ZZ-tag × 2 CZ × 4 réteg | 352 | 42% |
| keverő: 4 pár-regiszter × 3 CZ × 4 réteg | 48 | 5,7% |
| kezdőállapot (`init_uniform3`, 4 × 1) | 4 | 0,5% |
| útvonalazás a 12-es gyűrűn (840 − 404) | 436 | 52% |

- **Útvonalazás nélkül** (minden-mindennel csatolás) a c_r4 404 CZ, a d_r4 384 CZ (48 ZZ-tag × 2 × 4). A gyűrűn 840, illetve 854.
- **A keverő tehát kis rész.** Ha CZ nélkül lehetne megvalósítani, akkor is csak kb. 6%-kal csökkenne a CZ-szám.
  - A keverő útvonalazási többlete nem mérhető: keverő nélkül a gyűrűn 883 CZ jött ki, több, mint vele. Ez transpilerzaj; 10 seed között 840–949 a szórás.
- **A fázisszeparátor a „bin” kódban minimális.**
  - Minden csatornaindikátor egyváltozós (0. csatorna = a, 1. csatorna = b). Így minden pár–pár β-tag pontosan egy ZZ (a_k a_l vagy b_k b_l), és minden felhasználó–pár α-tag is egy ZZ (u a_k vagy u b_k).
  - A 4 · 8 + 2 · 6 = 44 tag mind nem nulla.
  - A KM-ben ingyenes a_k b_k = 0 azonosság egyik meglévő tagot sem ejti ki, mert a_k–b_k tag nincs a költségben.
- **A két kar gráfja ugyanaz.** A d_r4 4 λ-tagja (λ a_k b_k) pontosan azokon a párokon ül, ahol a KM-keverő hat. A fázisszeparátor és az útvonalazás így közös költség.

## 2. Keverőváltozatok és CZ-igényük

**CZ-igény 2 qubites szintézissel** (`ok_kak.py` → `kak.json`). Pontos KAK-szintézis CZ-bázisban, 10 β-értéken (0,05–1,2), a |11⟩ fázisa szerint. A |11⟩ a KM-ben nem népesül, ezért a fázisa szabadon választható.

| 3 szintű keverő a {00, 10, 01} altéren | CZ (fázis 0) | CZ (fázis π) |
|---|---|---|
| `seq` (tm1: a 3 élű XY-gyűrű szorzata) | 3 | 3 |
| pontos K3 (= pontos 3 szintű gyűrű) | 3 | 3 |
| pontos csillag (elutasítás- vagy 0. csatorna-középpontú) | 2 | 3 |
| Ta·Tb egy kapuba vonva | 2 | 2 |
| egyátmenetes Ta (elutasítás ↔ 0. csatorna) vagy Tb (elutasítás ↔ 1. csatorna) | 2 | **1** |
| egyátmenetes Tab (0. ↔ 1. csatorna) | 2 | 3 |

**Az 1 CZ-s kapu.** A Ta = P0(b) ⊗ RX(a) + P1(b) ⊗ I általában 2 CZ. Ha a |11⟩ fázisát π-re cseréljük (P1(b) ⊗ Z(a)), CZ-osztályú lesz, és 1 CZ elég. Az érvényes altéren ugyanazt teszi.

**A választott változatok** (`ok_core.py`):
- `star2`: rétegenként Ta·Tb, két 1 CZ-s kapu.
- `alt1`: rétegenként egy kapu, felváltva Ta (1. és 3. réteg) és Tb (2. és 4. réteg).

A 12 qubites áramkör ideális eloszlása a 3 szintű szimulátoréval (`KMSimK`) 4·10⁻¹⁶-on belül egyezik. A `seq` változat a tm1 `circ_c`-jével bitre azonos eloszlást ad.

| kar | CZ a gyűrűn (10 seed, tm1-elrendezés) | útvonalazás nélkül |
|---|---|---|
| c_r4 (`seq`) | 840 | 404 |
| `star2`, r = 4 | 825 | 388 |
| `alt1`, r = 4 | 809 | 372 |
| d_r4 | 854 | 384 |

## 3. Útvonalazás és elrendezés (K1, `ok_route.py` → `route.json`)

Egy példányon (1010) néztem, 200 transpile-seeddel, rögzített tm1-elrendezéssel és szabad elrendezéssel (SABRE a gyűrűn):

| kar | rögzített, 10 seed | rögzített, 200 seed: min / medián | szabad, 200 seed: min / medián |
|---|---|---|---|
| c_r4 | 840 | 807 / 904 | 810 / 860 |
| `alt1` | 809 | 775 / 872 | 778 / 828 |
| `star2` | 825 | 791 / 888 | 794 / 844 |
| d_r4 | 854 | 806 / 892 | 801 / 874 |

**Seedek száma:** a K1 300 seedet írt elő, 200 futott.

- **Több seeddel mindkét kar kb. 4–6%-ot nyer.** A c_r4 33 CZ-t, a d_r4 48–53 CZ-t; a legjobb talált érték a két karon gyakorlatilag egyforma (807 és 801).
- **A nyereség nem KM-specifikus,** mert a gráf közös.
- **Egy általános lineáris swap-hálózat** 12 qubiten 66 · 3 = 198 CZ rétegenként, ez r = 4-re 792 CZ plusz a keverő. A transpiler legjobb eredménye ennél már jobb.

**K1 feltételes számítás** (`ok_bound.py` → `bound.json`; leíró, nem elsődleges ítélet):
- Mindkét kart a legjobb talált CZ-re skáláztam: P_M1 · exp(−κ·ΔCZ), a h_c a CZ-n keresztül változik.
- A κ az M1/ideális arány CZ-szerinti log-meredeksége, két becsléssel:
  - (a) `star2` és c_r4: 0,164 és 0,157 15 CZ-n, κ = 0,0028/CZ;
  - (b) c r = 3 és c r = 4: 0,241 és 0,157, 606 és 840 CZ között, κ = 0,0018/CZ.
- Az `alt1` arányát nem használtam, mert nem zajmérő (`terv_ok_kieg2.md`).

| eset (középső forgatókönyv, h_d = 0,89) | κ (a) | κ (b) | pozitív / 15 |
|---|---|---|---|
| c_r4 807 CZ, d_r4 801 CZ | −0,31 [−0,54; −0,09] | −0,28 [−0,50; −0,07] | 0 |
| `star2` 791 CZ, d_r4 801 CZ | −0,33 [−0,47; −0,18] | −0,30 [−0,43; −0,16] | 0 |
| korlát: CZ nélküli keverő `seq`-minőséggel, 792 CZ, d_r4 854 CZ | −0,11 [−0,33; +0,10] | −0,15 [−0,36; +0,06] | 1 (κ (a), magas KM-görbe, h_d = 0,85) / 0 |
| korlát: CZ nélküli keverő, 759 CZ (legjobb útvonalazás), d_r4 801 CZ | −0,17 [−0,42; +0,07] | −0,19 [−0,42; +0,04] | 0 |

Azonos útvonalazási javulás a KM-nek elvben kedvezhet, mert a h_c a CZ-vel nő, a h_d pedig lapos. Itt azonban a d_r4 nyer többet, ezért a KM hátránya nem csökken, hanem kicsit nő.

## 4. Rámpa, ideális és M1 P(opt) a 30 tesztpéldányon (`ok_run.py` → `ramps.json`, `ideal.json`, `m1_*.json`, `eredmeny.json`)

**Rámpák.** Energiaszabály (`V3.select_ramp_full`, `cp_seq` rács), 10 kiválasztó példány, r = 4. Mindegyik belső optimum.

| keverő | dg | db | E/E_W (kiválasztó) |
|---|---|---|---|
| `seq` (tm1, `sel_km.json`) | 2,34 | 0,26 | 0,622 |
| `star2` | 2,86 | 0,34 | 0,625 |
| `alt1` | 1,80 | 0,32 | 0,706 |

**Az M1-út ellenőrzése (K2).** Az új `m1_row` a `seq` keverővel és a tm1-rámpával két tesztpéldányon (1010, 1011) bitre ugyanazt a nyers P(opt)-ot adja, mint a `noisy2_T4_4.json` c r = 4 sorai (Δ = 0). Az ISA–ideális eltérés minden új soron < 6·10⁻¹⁴.

**Eredmények.** 30 tesztpéldány; M1 = `fit_M1.json`, q1 kalibráció, nyers P(opt). A c_r4 és a d_r4 sorai a `noisy2_T4_4.json`-ból valók.

| kar | CZ | időtartam (µs) | ideális P(opt) | M1 P(opt) | M1/ideális |
|---|---|---|---|---|---|
| c_r4 (`seq`, tm1) | 840 | 34,1 | 7,01% | 1,10% | 0,157 |
| `star2` | 825 | 32,5 | 6,55% | 1,07% | 0,164 |
| `alt1` | 809 | 32,1 | 2,40% | 0,56% | 0,232 |
| d_r4 | 854 | 31,7 | 5,74% | 1,11% | 0,194 |

**Korrekció nélküli M1-különbségek** (páros t, 95%):
- `star2` − d_r4: −0,04 pont [−0,18; +0,10];
- `star2` − c_r4: −0,03 pont [−0,27; +0,21];
- `alt1` − d_r4: −0,56 pont [−0,70; −0,41].

Az M1 szerint tehát a `star2` 15 CZ-s megtakarítása nem hoz mérhető nyereséget a c_r4-hez képest.

**Gépi korrekció és ítélet** (`terv_ok.md` szabálya; Δ = h_c(CZ)·P_v − h_d·P_d, pontban, 95% t-CI, df = 29):

| kar | Δ, középső forgatókönyv (0,88 → 0,68; h_d = 0,89) | pozitív / 15 | kiegyenlítő h_c* (h_d = 0,85 / 0,89 / 0,93) | középső h_c a CZ-nél | ítélet |
|---|---|---|---|---|---|
| `alt1` (elsődleges, előre rögzített) | −0,61 [−0,74; −0,47] | 0 | 1,70 / 1,78 / 1,86 | 0,69 | **nem kerül elé** |
| `star2`, valódi M1 (utólagos) | −0,26 [−0,38; −0,13] | 0 | 0,88 / 0,92 / 0,96 | 0,685 | **nem kerül elé** |
| `star2`, előre rögzített helyettesítő (hibás, lásd lent) | +0,14 [−0,06; +0,33] | 14 | 0,58 / 0,60 / 0,63 | 0,685 | (nem dönthető) |
| `star2`, helyettesítő a c_r4 arányával (utólagos érzékenység) | −0,36 [−0,49; −0,24] | 0 | 1,03 / 1,08 / 1,13 | 0,685 | nem kerül elé |
| c_r4 (referencia) | −0,24 [−0,44; −0,04] | 0 | 0,86 / 0,90 / 0,94 | 0,68 | nem kerül elé |

A forgatókönyvek közti tartomány:
- `alt1`: −0,53 … −0,68 pont;
- `star2` (valódi M1): −0,15 … −0,36 pont.

**Az előre rögzített `star2`-helyettesítő hibás** (`terv_ok_kieg2.md`).
- Az `alt1` M1-ét vitte át a `star2`-re az M1/ideális arány révén, abból a feltevésből, hogy ez az arány a változattól nagyjából független.
- Az `alt1`-en ez az arány 0,232, a c_r4-en és a `star2`-n 0,16. A gyenge keverő alacsony ideális csúcsa közelebb van a zaj okozta háttérhez, ezért az arány itt nem a zajt méri.
- A helyettesítő így 1,64%-ot jósolt a valódi 1,07% helyett. A valódi M1-futás felülírja, ezért a táblázatban a terv szerinti sor is szerepel, de nem ez az ítélet.

**Ami a keverőn múlik.** Három tényező hat egyszerre:
- az áramkör egyszerűsödik (−15 vagy −31 CZ, ≤ 4%);
- a keverő gyengül: az egyetlen átmenet rétegenként a 4 rétegben nem keveri jól a 3 szintet, az `alt1` ideális P(opt)-ja 2,4% a `seq` 7,0%-a helyett;
- az idő kicsit rövidül (−1,6 és −2,0 µs).

**A `star2` a számokban:**
- az ideális P(opt)-ja 6,7%-kal kisebb a `seq`-énél;
- az M1/ideális aránya kb. 4%-kal nagyobb (0,164 és 0,157);
- így a nettó M1-változás −2,6%, ami nem szignifikáns.

A gépi korrekció a 15–31 CZ-t gyakorlatilag nem jutalmazza: a középső h_c 0,68-ról 0,685–0,69-re nő.

**A pontos (nem Trotter-) csillag** (`starx`, csak ideális, `bound.json`) szintén 825 CZ. A rámpája dg 2,96, db 0,345, E/E_W = 0,622, belső optimum; az ideális P(opt) 6,44% a 30 tesztpéldányon. Ez a `star2`-höz közeli eredmény; M1-ben nem futott.

## Korlátok

- **Egy méret, egy mélység.** Csak T(4,4), r = 4, csak M1-szimuláció. A sekélyebb KM-et (r = 2, 3) a `cikkhu_es_melyseg.md` B része már vizsgálta.
- **A gépi korrekció h_c-görbéje** egyetlen futás egyetlen elrendezésén mért 0,68-ból jön, a `seq` keverővel.
  - A hibaminta szerint a KM többletvesztesége a pár-regisztereken van, ahol a keverő hat. Egy 1 CZ-s keverő ezt bármelyik irányba változtathatja.
  - Ezért adom meg a kiegyenlítő h_c*-ot.
- **Az `alt1` aszimmetrikus:** a nagyobb β-jú rétegeket (1. és 3.) a 0. csatorna átmenete kapja. A tükrözött változat nem futott.
- **A `star2` valódi M1-futása utólagos.** Az alt1-eredmény ismeretében, a hibás helyettesítő pótlására futott, és ugyanazzal a döntési szabállyal értékeltem (`terv_ok_kieg2.md`, saját hash).
- **Nem próbáltam** sekélyebb (r = 2, 3) vagy mélyebb változatot az új keverőkkel.
- **A „CZ nélküli keverő” korlát és a K1 feltételes számítás** egy, két pontból becsült exp(−κ·CZ) skálázáson alapul; ez becslés.
- **Erratum a `terv_ok_kieg2.md`-hez** (a hash-elt fájlt nem módosítom).
  - A fájl 2026-11-30 23:58-kor készült (fájlidő), nem „2026-12-01, 0 óra után”.
  - Az erőforrás-engedély kb. 23:46-kor jött, nem 01:00 körül.
  - Az alt1-fésülés 23:57:49-kor, a `star2`-fésülés 00:10-kor van naplózva.
- **Az útvonalazás-szkennelés** egy példányon készült, mert a CZ-szám példányfüggetlen. A ZZ-tagok felcserélhetőségét kihasználó útvonalazót (pl. a Qiskit `Commuting2qGateRouter`) nem próbáltam. Mindkét kart egyformán érintené.
- **Párhuzamosság:**
  - A K1-szkennelés (csak transpile, kb. 1 perc, 1 szál) az M1-futással párhuzamosan ment.
  - Az M1-sorok az erőforrás-engedély után 3 egyszálas munkásra bontva futottak, külön részfájlokba, majd `--merge`.
  - Az alt1 első 5 sora még a soros futásból való; ugyanaz a kód.

## Fájlok és újrafuttatás (`OMP/OPENBLAS/MKL_NUM_THREADS=1`)

**Kód:**
- `ok_core.py`: keverők, áramkör, `KMSimK`, CZ-számlálás;
- `ok_bontas.py`: bontás;
- `ok_kak.py`: KAK-táblázat;
- `ok_route.py`: útvonalazás-szkennelés;
- `ok_run.py`: rámpa, ideális, M1, értékelés;
- `ok_repro.py`: K2 reprodukció;
- `ok_bound.py`: K1 feltételes számítás, CZ nélküli korlát, pontos csillag → `bound.json`.

A `teljes_modell` és a `kodolas_8q` moduljait csak importálják, azokat nem módosítják.

**Terv:** `terv_ok.md`, `terv_ok_kieg.md`, `terv_ok_kieg2.md`, mindegyik mellett a saját `.sha256`.

**Kimenet:**
- `bontas.json`, `kak.json`, `route.json`;
- `ramps.json`, `ideal.json`;
- `m1_alt1.json`, `m1_star2.json` (és a `*_part*.json` részfájlok);
- `repro.json`, `eredmeny.json`, `ok_run.log`.

```
python ok_bontas.py --n 5
python ok_kak.py
python ok_run.py --all                     # rámpa, ideális, alt1 M1 (sorosan), értékelés
python ok_run.py --m1-seeds 1010,1013,... --part 1 --kind star2   # párhuzamos munkás (3 db)
python ok_run.py --merge --kind star2      # fésülés + értékelés
python ok_route.py --n 200
python ok_repro.py
python ok_bound.py
```
