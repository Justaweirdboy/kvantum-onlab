# m = 3: KM kontra büntetőtagos QAOA három csatornával (szimuláció)

2026-12-01. Terv: `terv_m3.md` (`7a60124b…`, 21:53) és `terv_m3_kieg.md` (`8f809fce…`, 21:55); az adatok ezek után készültek. Számok: `eredmeny_m3_ideal.json` (`m3_analyze.py`), `noisy\cz_table.json`, `noisy\m1_*.json`, `gate_m3.json`.

## 1. Válasz röviden

- **m = 3-on a tiltott kódszó a párokról a felhasználókra kerül.** A párok 4 állapota 2 bitbe fér, így a csak párokból álló L(p)-n nincs kényszer: ott a KM és a büntetőtagos QAOA egybeesik (szerkezeti tény, selftesttel ellenőrizve).
- **A teljes modellen a KM ideálisan m = 3-on is jobb:** a P(opt)-arány mértani átlaga r = 1–6-on 1,23–1,83 a négy méreten. A véletlen tippből adódó „eleve” előnyét (1,33–2,37) azonban egyik méreten sem éri el.
- **Elsődleges ítélet (E1, kombinatorikusan normálva, azonos (n, p)):** NAGYOBB.
  - T(2,3): 1,30 [1,14; 1,47];
  - T(2,4): 1,75 [1,52; 2,03];
  - azonos (n, p) mellett a KM az eleve előnyéből m = 3-on többet tart meg, mint m = 2-n.
- **Nyersen (teljes hatás) a KM/büntetőtagos arány m = 3-on ugyanakkora, mint m = 2-n:** 0,97 [0,86; 1,10] és 0,99 [0,86; 1,14], NEM DÖNTHETŐ. A kisebb kombinatorikus előnyt (kevesebb tiltott kódszavas regiszter) a jobb dinamika éppen kiegyenlíti.
- **A hardverár nagy.** A negyedfokú költségréteg miatt m = 3-on a rétegenkénti CZ-szám kb. 2,5–5-szöröse az m = 2-esnek; 12 qubiten már r = 1 is 520–780 CZ.
- **Gépen (19. kingstoni futás, 5 job, 390 friss T(2,3) példány, r = 1, QPU 120 s; `..\HARDVER_EREDMENY_m3.md`):** a KM a nyers P(opt)-ban jobb (1,14% vs 0,88%), de az M1-jóslatához mérve kb. 12%-kal többet veszít (Z̄ = −0,11 [−0,18; −0,05], p = 0,001, ρ = 0,88). Az előre rögzített olvasat: „van M1-en felüli KM-többletveszteség az m = 3-as áramkörön”; az irány az m = 2-es T(4,4)-ével egyezik (tm3/tm4: Z ≈ −0,2), most CZ-ben azonos karokkal; a tm4 viszont ugyanazon az éjjelen a 2 felhasználós m = 2-es T(2,5)-ön ellentétes előjelet mért (+0,10), így a hatás nem általános „teljes modell” tulajdonság.
- **Kódolás (Q3, L(4)):** a tiltott kódszót kódolással megszüntető bináris kar ideálisan 3,3-szor jobb a 3 bites büntetőtagosnál. A gyűrűn viszont rétegenként 2,9-szer annyi CZ kell neki (371 vs 127). A „keverőbe építés” (3 bites KM) ideálisan azonos a binárissal, és rétegenként 269 CZ.

## 2. Mit futtattam

**Kódolás** (bináris, a qubitszám 2n + 2p):
- **felhasználó:** 2 bit, a 11 tiltott (ugyanaz a kód és 3 szintű KM-keverő, mint az m = 2-es páré);
- **pár:** 2 bit, mind a 4 kód érvényes;
- **költség:** a felhasználói indikátorok affin, a pár-indikátorok szorzatalakban; Walsh-transzformációval pontosan Pauli-Z-re bontva (pár–pár negyed-, felhasználó–pár harmadfokú tagok).

**Karok:**
- **c3 (KM):** felhasználó `init_uniform3` + 3 szintű soros gyűrűkeverő; pár |++⟩ + rx(−4β).
- **d3 (büntetőtagos):** |+⟩, rx(−2β), λ·Σ a_i b_i.
- **L(p):** egy kar.
- **O3 (L(4), 12q):** 3 bites, vákuumos one-hot pár. Az O3-pen büntetőtagos; az O3-KM a c3 pár-keverőjének 8 × 8-as beágyazása, ideálisan azonos a c3-mal.

**Méretek:**
- T(1,3) 8q, T(2,3) 10q, T(3,3) 12q, T(2,4) 12q;
- L(4), L(5), L(6);
- a p ≤ 2 méretek m = 3-on elfajulnak: az optimum mindig 0, mert a felhasználók egy pármentes csatornára mehetnek.

**Példányok:** méretenként 10 kiválasztó + 30 teszt, seed 1000-től, a projekt szűrőjével (a mohó nem optimális, n_opt/n_feas ≤ 0,02). Minden méret betelt 41–96 seeden belül.

**Hangolás:** az m = 2-es protokoll változatlanul.
- r = 1–6, lineáris rámpa, energiaszabály;
- λ = f·γmax a `tm_select` létrájával, a kiválasztó példányok átlagos P(opt)-ja szerint;
- minden rámpa belső, egyik λ sincs a létra szélén.

**Validáció:** `selftest_m3.json` (14 sor) ALL PASS:
- költség = `tm_core.all_costs_full` az érvényes bitsztringeken;
- áramkör = szimulátor mindkét karon;
- L(p)-n c3 = X-keverős kar;
- O3-KM áramkör = c3-szimulátor.

**m = 2-es megfelelők:** a meglévő `eval_km.json` / `eval_penbin.json` (hashük az eredményfájlban), újrafuttatás nélkül.

## 3. Elsődleges döntés (E1, azonos (n, p))

ρ* = exp(átl. L*_m3 − átl. L*_m2), ahol L* = (1/6) Σ_r [ln(P_KM/P_pen) − ln(2^q/n_feas)]; kétmintás bootstrap, 10 000 újramintavétel.

| (n, p) | m = 2 ρ_T (nyers) | m = 3 ρ_T (nyers) | **ρ* (S1, elsődleges)** | címke | ρ nyers (teljes hatás) | címke |
|---|---|---|---|---|---|---|
| T(2,3) | 1,40 [1,25; 1,58] | 1,36 [1,29; 1,44] | **1,30 [1,14; 1,47]** | NAGYOBB, lényeges | 0,97 [0,86; 1,10] | NEM DÖNTHETŐ |
| T(2,4) | 1,39 [1,23; 1,57] | 1,37 [1,27; 1,48] | **1,75 [1,52; 2,03]** | NAGYOBB, lényeges | 0,99 [0,86; 1,14] | NEM DÖNTHETŐ |

- **Együttes ítélet (S1): NAGYOBB.** Nyers együttes: NEM DÖNTHETŐ.
- **Előre rögzített olvasat:** azonos (n, p)-n a KM kombinatorikán felüli (dinamikus) helyzete m = 3-on jobb. A nyers arány változatlan, mert a véletlen-tipp előny kisebb:
  - T(2,3): 1,78 vs 2,37;
  - T(2,4): 1,78 vs 3,16;
  - m = 3-on csak 2 felhasználói regiszternek van tiltott kódszava, m = 2-n 3, illetve 4 párénak.

## 4. Másodlagos eredmények (leíró)

**m = 3, méretenként** (KM/büntetőtagos, mértani átlag r = 1–6-on, 95% CI):

| méret | qubit | 2^q/n_feas | ρ_T nyers | ρ_T S1 |
|---|---|---|---|---|
| T(1,3) | 8 | 1,33 | 1,23 [1,15; 1,30] NAGYOBB | 0,92 [0,86; 0,98] KISEBB |
| T(2,3) | 10 | 1,78 | 1,36 [1,29; 1,44] NAGYOBB, lényeges | 0,77 [0,73; 0,81] KISEBB, lényeges |
| T(3,3) | 12 | 2,37 | 1,83 [1,70; 1,98] NAGYOBB, lényeges | 0,77 [0,72; 0,83] KISEBB, lényeges |
| T(2,4) | 12 | 1,78 | 1,37 [1,27; 1,48] NAGYOBB, lényeges | 0,77 [0,71; 0,83] KISEBB, lényeges |

- A KM mindenhol jobb, de a véletlen-tipp előnyénél kevesebbel. A büntetőtagos kar a QAOA-dinamikából többet nyer, mint a KM; ugyanez volt m = 2-n is, ott erősebben.
- **Mélységfüggés:** a ℓ̄(r) (ln-arány) m = 3-on r = 1-en a legnagyobb, és a mélységgel csökken (pl. T(3,3): 0,93 → 0,40). m = 2-n r = 3–5 körül tetőzött.

**E2, azonos qubitszám** (m3 / m2):

| | nyers ρ | S1 ρ* |
|---|---|---|
| 8q: T(1,3) / T(2,3) | 0,87 [0,77; 1,00] KISEBB | 1,55 [1,36; 1,77] NAGYOBB, lényeges |
| 10q: T(2,3) / T(2,4) | 0,98 [0,86; 1,12] NEM DÖNTHETŐ | 1,74 [1,52; 2,00] NAGYOBB, lényeges |
| 12q: T(3,3) / T(4,4) | 1,52 [1,23; 1,84] NAGYOBB, lényeges | 2,03 [1,64; 2,46] NAGYOBB, lényeges |
| 12q: T(2,4) / T(4,4) | 1,14 [0,92; 1,39] NEM DÖNTHETŐ | 2,03 [1,64; 2,47] NAGYOBB, lényeges |

**E3, azonos számú tiltott kódszavas regiszter** (kiegészítés; m3 T(3,3): 3 felhasználó ↔ m2 T(2,3): 3 pár; a kombinatorikus előny mindkettőnél 2,37): ρ = 1,31 [1,14; 1,50], NAGYOBB, lényeges.
- Ugyanannyi kényszeres regiszter mellett a KM m = 3-on, ahol a kényszer a felhasználókon ül, jobban áll, mint m = 2-n, ahol a párokon.
- A qubitszám itt is eltér (12 vs 8).

**Q3, kódolás (L(4), ugyanazok a példányok):** bináris (kódolással megszüntetett tiltott kódszó, 8q) kontra O3-pen (3 bites, büntetőtag, 12q):
- nyers ρ_enc = 3,28 [2,96; 3,66];
- S1 (eltolás ln 16) 0,21 [0,18; 0,23], KISEBB, lényeges.

  A kiegészítés szerint csak az S1-változat informatív. A 3 bites büntetőtagos kar a 16-szoros véletlen-tipp hátrányából sokat behoz, de ideálisan a bináris marad jobb (r = 6-on 15,5% vs 5,7%).
- **λ-ellenőrzés:** az O3-pen választott λ-ja (1·γmax) mellett a büntetett minimum mindig érvényes és optimális.

**λ-ellenőrzés a d3-on** (a büntetett minimum érvényes és optimális a tesztpéldányok × mélységek arányában):

| méret | arány |
|---|---|
| T(1,3) | 98% |
| T(2,3) | 74% |
| T(2,4) | 83% |
| T(3,3) | 40% |

A választott λ (P(opt) szerint) gyakran kisebb annál, ami a felhasználói tiltott kódot biztosan kizárná. A λ = f·A érzékenységi futás (kiegészítés 2. pont): T(2,3) ρ_T = 1,37 [1,27; 1,47], T(2,4) 1,49 [1,38; 1,61] (γmax-szal 1,36 és 1,37), a büntetett minimum 91% és 98%-ban érvényes; a KM-előny iránya és nagysága tehát nem a λ-egységen múlik, T(2,4)-en a KM-előny f·A-val kissé nagyobb.

**L(p), m = 3** (egyetlen kar), átlagos P(opt) r = 6-on:

| | L(4) | L(5) | L(6) |
|---|---|---|---|
| m = 3 | 15,5% | 6,4% | 3,2% |
| m = 2 KM | 22,0% | 15,5% | 11,0% |
| m = 2 büntetőtagos | 14,1% | 8,4% | 6,7% |

Több csatornával a keresési tér nagyobb, és a kényszer nélküli X-keverős QAOA itt az m = 2-es büntetőtagos kar szintjén vagy alatta van.

## 5. Hardver: CZ-szám a 12 qubites kingstoni gyűrűn

`V3.choose_layout` és `transpile_pinned_all` (level 3, seed 0–9, minimum), 3 kiválasztó példány átlaga, létra-CX-szintézis. A T-modelleken a két kar közös elrendezést kap.

| kar | qubit | r = 1 | r = 2 | r = 3 |
|---|---|---|---|---|
| T(1,3) c3 / d3 | 8 | 283 / 286 | 604 / 605 | 935 / 942 |
| T(2,3) c3 / d3 | 10 | 427 / 426 | 832 / 828 | 1250 / 1245 |
| T(3,3) c3 / d3 | 12 | 526 / 517 | 1074 / 1063 | 1644 / 1633 |
| T(2,4) c3 / d3 | 12 | 660 / 642 | 1320 / 1302 | 1997 / 2000 |
| L(4) c3 (bináris) | 8 | 371 | 746 | 1151 |
| L(4) O3-KM | 12 | 269 | 514 | 759 |
| L(4) O3-pen | 12 | 127 | 245 | 363 |
| L(5) c3 | 10 | 585 | 1190 | 1787 |
| L(6) c3 | 12 | 784 | 1623 | 2511 |

- **A KM és a büntetőtagos kar m = 3-on CZ-ben gyakorlatilag azonos** (±3%). A KM többletkapui (felhasználónként egy `init_uniform3` és rétegenként egy `mix3`) eltörpülnek a negyedfokú költségréteg mellett. m = 2-n a KM-kar a teljes modellen drágább volt (pl. T(2,3): 408 vs 336 CZ r = 4-en).
- **Összevetés m = 2-vel** (rétegenként): T(4,4) KM r4 840 CZ, azaz kb. 210 CZ; L(6) KM r5 824 CZ, azaz kb. 165 CZ. m = 3-on a 12 qubites rétegköltség 520–780 CZ.
- **Az M1-et a gép eddig kb. 850 CZ-ig validálta;** m = 3-on ebbe 12 qubiten csak r = 1, 10 qubiten r ≤ 2, 8 qubiten r ≤ 2 fér.
- **Szintézis:** egy fázispolinomos (AAM) szintézis kevesebb logikai CX-et adott, de a gyűrűre fordítva 12 qubiten több CZ lett; útvonal-tudatos szintézist nem próbáltam. A „2,5–5-szörös” arány tehát ennek a szintézisnek a terméke, nem alsó korlát.

## 6. M1 és gépi kapu

M1: `noisy8.sim_m1` q1 + fit_M1, a fordított áramkör ideális ellenőrzésével (dev < 1e-6 minden soron). Jelöltválasztás a `terv_m3.md` 7. pontja szerint (`depth_m3.json`, `gate_m3.json`, 2026-12-02 02:32).

| jelölt | r | M1 nyers P(opt), A / B (30 teszt) | véletlen tipp | padló | erő Z = −0,20 / −0,10 (σ_extra 0,645) | eredmény |
|---|---|---|---|---|---|---|
| K1: T(2,3) c3 / d3 | 1 (r = 2-n a min-kar 0,98% < 1,08%) | 1,39% / 0,91% | 0,28% | teljesül (hajszálon: 0,91 ≥ 0,84) | 99,4% / 61% | **GO (szimulált feltételek)** |
| K2: T(3,3) c3 / d3 | 1 (csak ez ≤ 900 CZ) | 0,57% / 0,28% | 0,07% | nem teljesül (0,28% < 0,5%) | 90% / 37% | NO-GO |
| K3, K4 (L(4)) | – | nem futott | | | | a 7.4 pont szerint csak akkor számít, ha a K1 és a K2 is NO-GO |

- **Az M1 szerint a K1-en a gép a KM kar ideális P(opt)-jának kb. 41%-át, a büntetőtagosénak kb. 46%-át tartja meg** (ugyanazon a 30 tesztpéldányon ideálisan 3,40% / 1,97%; az érvényes arány M1-ben 0,88 / 0,75). A nyers KM-előny tehát a gépen is megmaradhat; a gépi kérdés viszont a Z (az M1-hez mért arány-kontraszt).
- **A választás: K1.** A K1 gépi terve: `csomag_m3\terv_m3_gep.md` (`b9f4ed35…`, 02:11) és `terv_m3_gep_kieg.md` (`aefd3979…`, kb. 02:40).
  - 5 job × 78 friss T(2,3) példány (seed 20000–20482, átfedés 0), karonként 480 lövés, jobonként 159 pub, becsült 27,1 s/job, `--max-exec 30`, ≤ 150 s.
  - A végső GO a futó példányok M1-jóslatán számolt kapun, a tm4 lezárása és a QPU-maradék ismeretében dől el.
- **Végső kapu a 390 futó példányon** (`csomag_m3\gate_m3.json`, 03:55): GO (M1 1,41% / 0,96%, padló 0,87%; erő 99,3% / 59,8%; QPU becsült 135,5 s ≤ 150 s; tm4 lezárva; Claude 39%; review: beküldhető). Beküldve 03:56–03:57, 5 × 24 s = 120 s. Eredmény: Z̄ = −0,111 [−0,176; −0,045], p = 0,0010, „van M1-en felüli KM-többletveszteség az m = 3-as áramkörön”. Részletek: `..\HARDVER_EREDMENY_m3.md`.

## 7. Korlátok

- **Konvenciók** (egy rögzített választás mindegyikből):
  - egy bináris kódkiosztás; a pár-keverő gráfja m = 3-on 4-kör (a 0. ↔ 1. csatorna és a 2. ↔ elutasítás nem szomszédos), m = 2-n teljes 3-gyűrű;
  - a KM felhasználói és pár-keverőjének β-aránya rögzített;
  - az affin kiterjesztés a 2. csatornát kitünteti.
- **Az m = 2 ↔ m = 3 összevetés kétmintás:** más példányok, a kvantálás miatt m-függő együttható-eloszlással. Az E1-ben a qubitszám is eltér (8 → 10, 10 → 12).
- **A λ egysége (γmax)** m = 3-on kevésbé illeszkedik a felhasználói tiltott kódhoz (lásd a λ-ellenőrzést és az érzékenységi futást).
- **Hatókör:** a p ≥ 3 megszorítás miatt a „sok felhasználó, kevés pár” tartomány m = 3-on nem vizsgálható.
- **A „kombinatorikusan normált” arány modellfeltevés:** a véletlen-tipp arányt vonja le, nem egy hangolt referenciát.
- Kvantumelőnyről nincs szó; ezeken a méreteken a kimerítő keresés minden példányt megold.
