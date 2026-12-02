# m = 3: KM kontra büntetőtagos QAOA három csatornával (terv_m3.md)

2026-12-01. Ez a terv a friss m = 3-as példányok, minden m = 3-as P(opt) (ideális vagy zajos) és minden gépi adat előtt készül. A hash-e a `terv_m3.sha256`-ban van. A tm3-kiegészítés 2. pontja (`csomag_tm3\terv_tm3_kieg.md`) indokolta, miért maradt ki az m = 3 a tm3-ból; ez a terv azt a követő vizsgálatot írja elő.

## 0. Mit láttam a hash előtt

- **Szerkezeti selftest** (`m3_selftest.py`, `selftest_m3.json`, pilot-seedek 900001–900002, a vizsgálat seedjeitől diszjunktak): ALL PASS. Ellenőrzi, hogy
  - a bináris polinom az érvényes bitsztringeken megegyezik a közös, m-általános `tm_core.all_costs_full`-lal;
  - a Walsh-felbontás pontos;
  - mindkét kar Qiskit-áramköre megegyezik a szimulátorával;
  - L(p)-n a KM kar megegyezik az X-keverős karral.
- **A p ≤ 2 eset elfajul:** a pilot-seedeken T(2,2) és T(4,2) mind a 20 példányán az optimum 0. Ez szerkezeti tény, nem véletlen: két pár legfeljebb két csatornát foglal, így minden felhasználó a harmadikra mehet. **A T(n,2) ezért kimarad; minden méret p ≥ 3.**
- **CZ-pilot** (`m3_pilot_cz.py`, `pilot_cz.json`):
  - beállítás: a 12 qubites kingstoni gyűrű, szabad SABRE-elrendezés, 6 transpile-seed, 1 pilot-példány, általános rámpa;
  - P(opt) nem készült.

  | méret | qubit | c3, r = 1 | c3, r = 2 | d3, r = 1 | d3, r = 2 |
  |---|---|---|---|---|---|
  | T(1,3) | 8 | 279 | 580 | 295 | 600 |
  | L(4) | 8 | 354 | 744 | – | – |
  | T(2,3) | 10 | 401 | 834 | 409 | 812 |
  | L(5) | 10 | 573 | 1165 | – | – |
  | T(3,3) | 12 | 530 | 1079 | 521 | 1073 |
  | T(2,4) | 12 | 647 | 1304 | 627 | 1275 |
  | L(6) | 12 | 780 | 1599 | – | – |

  - Az m = 2-es rétegenkénti CZ ennek kb. a harmada: T(4,4) KM r4 840 CZ, azaz kb. 210 CZ rétegenként.
  - Egy fázispolinomos szintézis (Amy–Azimzadeh–Mosca) kevesebb logikai CX-et ad, de a gyűrűre fordítva 12 qubiten több CZ lett (T(2,4): 820 vs 621; L(6): 1408 vs 780). Ezért a létra-CX-es szintézis marad; jobb, útvonalválasztást is figyelembe vevő szintézist nem próbáltam.

## 1. Kérdések

- **Q1 (elsődleges, ideális):** azonos (n, p)-n, ugyanazzal a hangolási protokollal nagyobb vagy kisebb-e a KM/büntetőtagos P(opt)-arány a teljes modellen m = 3-on, mint m = 2-n?
  - m = 2-n a tiltott kódszó a párokon van; m = 3-on a felhasználókon. A párok ott 4 állapotot kódolnak 2 biten, így nincs tiltott kódszavuk.
- **Q2 (másodlagos, ideális):** ugyanez azonos qubitszámon. Az m = 3-as ρ_T méretenként, a kombinatorikusan normált változat, és az L(p) mint egykarú referencia.
- **Q3 (másodlagos, ideális, kódolás):** L(4)-en jobb-e a tiltott kódszót kódolással megszüntetni, mint büntetőtaggal kezelni? Itt a „kódolással” a bináris 2 bites párkódot jelenti (8q, nincs tiltott kódszó, negyedfokú költség), a „büntetőtaggal” a 3 bites, vákuumos one-hot kódot (12q, 4 tiltott kódszó páronként, kvadratikus költség, λ).
  - A „keverőbe építés” (3 bites kód + KM-keverő) **ideálisan azonos** a bináris karral, ha a keverő az értékbázisban ugyanaz. Ezért itt csak a hardverköltség különbözik; ezt a Q4 méri, és a K3-jelölt gépen.
- **Q4 (hardver):** CZ-szám és időtartam a 12 qubites gyűrűn; M1-jóslat a gépi jelöltekre.

## 2. Modell, kódolás, karok

**Modell.** A teljes modell (n hagyományos felhasználó, p D2D-pár) m = 3 csatornával. A generátor a `tm_core.make_instance_full(n, p, 3, seed)`, a költség a `tm_core.all_costs_full`; mindkettő változatlanul m-általános.

**Bináris kód** (`m3_core.py`, little-endian):
- **felhasználó i:** qubitek (2i, 2i+1) = (a, b); 0. csatorna = 10, 1. = 01, 2. = 00, **11 tiltott**. Ez ugyanaz a kód és ugyanaz a 2 qubites 3 szintű KM-keverő, mint az m = 2-es páré.
- **pár k:** qubitek (2n+2k, 2n+2k+1); 0. csatorna = 10, 1. = 01, 2. = 11, elutasítás = 00. Mind a 4 kód érvényes.
- qubitszám 2n + 2p.

**Költségpolinom.**
- A felhasználói indikátorok affin alakban: [0] = a, [1] = b, [2] = 1 − a − b. A tiltott 11 kódon ez az affin kiterjesztés, ugyanúgy, mint m = 2-n a párok tiltott kódján.
- A pár-indikátorok szorzatalakban.
- Fokszám: pár–pár ≤ 4, felhasználó–pár ≤ 3.
- Pauli-Z alakra Walsh-transzformációval, pontosan.

**Karok:**
- **c3 (KM):**
  - felhasználónként `E.init_uniform3`, rétegenként `E.mixer4(_seq_mixer(3, β))`;
  - páronként |++⟩ és rx(−4β) mindkét qubiten (a 4 szintű, kényszer nélküli regiszter X-keverője, a KM β-konvenciójával, mint az m = 2-es felhasználók rx(−4β)-ja);
  - költség a one-hot KM-skálával (`tm_core.scale_a`), mint m = 2-n.
  - A szimulátor (`KM3Sim`) az érvényes altérben fut.
- **d3 (büntetőtagos):**
  - minden qubit |+⟩, rx(−2β);
  - költség + λ·Σ_i a_i·b_i (a tiltott felhasználói kód);
  - normálás a teljes Walsh-polinom legnagyobb |együtthatójával (az m = 2-es `_ising_scale` általánosítása).
  - Szimulátor: `tm_core.PenSim` a diagonálisból.
- **L(p) m = 3-on** nincs kényszer: a c3 és a d3 a β és γ átskálázásáig azonos (selftest). **Egy kar fut (c3),** és az L-en ℓ ≡ 0 definíció szerint.
- **O3 (csak L(4), 12q):** pár k → 3 qubit; elutasítás = 000, j. csatorna = e_j, a többi 4 kód tiltott. Indikátorok: [j] = x_j, [elut.] = 1 − Σx (kvadratikus költség).
  - **O3-pen:** |+⟩, rx(−2β), λ·Σ_{a<b} x_a x_b páronként, normálás a Walsh-maximummal.
  - **O3-KM:** a 4 érvényes kód egyenletes szuperpozíciója (állapot-előkészítés), keverő = a c3 pár-keverőjének értékbázisbeli 4 × 4 mátrixa, a 8 × 8-ba ágyazva (identitás a tiltott kódokon); költség `scale_a`-val. **Ideálisan azonos a c3-mal L(4)-en** (selftest ellenőrzi).

## 3. Méretek és példányok

- **T (két kar):**
  - T(1,3), 8q;
  - T(2,3), 10q;
  - T(3,3), 12q;
  - T(2,4), 12q.
- **L (egy kar):** L(4), 8q; L(5), 10q; L(6), 12q.
- **O3:** L(4), 12q, ugyanazokon a példányokon, mint a bináris L(4).
- **Példányok:**
  - a `tm_core.select_instances_full(n, p, 3, 10, 30)`: seed 1000-től (`V3.SEED_START`), megtartva, ha a mohó nem optimális és n_opt/n_feas ≤ 0,02;
  - méretenként az első 10 kiválasztó, a következő 30 teszt;
  - fájl: `m3\instances_m3.json`.
- **m = 2-es megfelelők:**
  - forrás a meglévő, hash-elt `eval_km.json` és `eval_penbin.json` (30 tesztpéldány, r = 0–6, ugyanez a protokoll);
  - a beolvasott fájlok hashét az eredményfájl rögzíti; m = 2-n nem futtatok újra semmit.

## 4. Hangolás (az m = 2-es protokoll, változatlanul)

- **r = 1–6;** lineáris rámpa (`ramp`), energiaszabály, a 10 kiválasztó példányon.
- **KM és L:** `V3.select_ramp_full(sims, "cp_seq", r)`.
- **Büntetőtagos (d3, O3-pen):**
  - λ = f · γmax, f az `E.LAM_FACTORS` rácson, a `tm_select` létrakiterjesztésével (le: 0,25 / 0,125 / 0,0625; fel: 6 / 8 / 12);
  - λ-nként `select_ramp_full(sims, "pen", r)`;
  - a választott λ a kiválasztó példányok átlagos nyers P(opt)-ját maximalizálja (mint m = 2-n).
- **Rögzítem minden választott λ-ra a 30 tesztpéldányon, hogy a büntetett minimum érvényes és optimális-e** (`lam_ok`). Az affin kiterjesztés miatt ez nem automatikus. Ha valahol nem az, leíró megjegyzés; a P(opt) definíciója ettől nem változik.
- Kimenet: `m3\sel_m3.json`, `m3\eval_m3.json` (sor: méret, seed, kar, r, p_opt, érvényes, utószűrt).

## 5. Mérőszámok és döntés

- **Jelölések:** P_X,i(r) az X kar nyers P(opt)-ja, ℓ_i(r) = ln(P_KM,i(r) / P_pen,i(r)), ℓ̄(r) a tesztpéldányok átlaga.
- **Bootstrap:** 95% percentilis, 10 000 újramintavétel, seed 12345; egy példány összes mélysége együtt, a két példányhalmaz függetlenül újramintavételezve.

**Q1, elsődleges (E1, azonos (n, p)):**
- T(2,3) és T(2,4): Δ_E1 = (1/6) Σ_{r=1..6} [ℓ̄_m3(r) − ℓ̄_m2(r)], ρ_E1 = e^Δ.
- **Címke összehasonlításonként** (mint a `terv.md` 6. pontjában):
  - NAGYOBB, ha a CI alsó határa > 1;
  - KISEBB, ha a felső < 1;
  - különben NEM DÖNTHETŐ;
  - „lényeges”, ha ρ ≥ 1,25 vagy ≤ 0,8.
- **Együttes ítélet:** NAGYOBB, ha mindkettő NAGYOBB; KISEBB, ha mindkettő KISEBB; VEGYES, ha az egyik NAGYOBB és a másik KISEBB; különben NEM DÖNTHETŐ.
- **Olvasat:** ρ_E1 > 1 azt jelenti, hogy azonos (n, p)-n a KM relatív helyzete m = 3-on jobb.

**Másodlagos (leíró, ugyanazokkal a címkékkel):**
- **E2 (azonos qubitszám):**
  - m3 T(1,3) ↔ m2 T(2,3) (8q);
  - m3 T(2,3) ↔ m2 T(2,4) (10q);
  - m3 T(3,3) ↔ m2 T(4,4) és m3 T(2,4) ↔ m2 T(4,4) (12q).
- **ρ_T,m3 = e^{(1/6)Σ_r ℓ̄_m3(r)}** méretenként: van-e egyáltalán KM-előny m = 3-on.
- **S1, kombinatorikusan normált:** ℓ* = ℓ − ln(2^q / n_feas), az E1-re és az E2-re is.
  - Ez a KM „eleve” előnye. Bináris kódban: m = 2 T(2,3) 2,37, m = 3 T(2,3) 1,78, T(3,3) 2,37, T(2,4) 1,78.
- **S2:** átlagos P(opt)-arány, mélységenkénti táblák, választott λ, rámpa, belső-e.
- **Q3 (kódolás, L(4)):**
  - ℓ_enc,i(r) = ln(P_c3,i(r) / P_O3pen,i(r)), Δ_enc és ρ_enc ugyanígy, párosítva ugyanazon a példányon, egymintás bootstrap;
  - címkék: NAGYOBB = a kódolással megszüntetés jobb;
  - az S1 megfelelője: ln(2^12/4^4) − ln(2^8/4^4) = ln 16.
- **L(p), m = 3:** az egyetlen kar P(opt)-ja és az m = 2-es L(p) KM- és büntetőtagos karja (leíró).

## 6. Hardver (Q4)

- **Elrendezés:** `V3.choose_layout` egy kiválasztó példány r = 2 áramkörén, karonként és modellenként (mint `tm_noisy2`).
- **Fordítás:** `V3.transpile_pinned_all`, level 3, seed 0–9, a legkevesebb CZ.
- **Időtartam:** `H.circuit_duration_s`.
- **Tábla:** CZ és µs r = 1, 2, 3-ra minden karon, 3 kiválasztó példány átlaga. Ide tartozik az O3-pen és az O3-KM is.
- **M1:**
  - modell: `noisy8.sim_m1`, q1, fit_M1 (mint `tm_noisy2.one`);
  - csak a gépi jelöltekre (7. pont), a 10 kiválasztó és a 30 tesztpéldányon;
  - a közös `noisy2\` mappába nem írok; minden az `m3\noisy\` alá kerül.

## 7. Gépi kapu (mechanikus, alapértelmezés: NO-GO)

**Jelöltek:**

| jelölt | modell | karok | elsődleges gépi kontraszt |
|---|---|---|---|
| K1 | m3 T(2,3), 10q | c3 vs d3 | Z = P_KM/M̄_KM − P_pen/M̄_pen |
| K2 | m3 T(3,3), 12q | c3 vs d3 | Z, mint fent |
| K3 | m3 L(4) | c3 (8q) vs O3-KM (12q), ideálisan azonos | Δ_enc = P_c3 − P_O3KM nyersen |

- A K1–K2 kérdése: a tm3-ban a KM M1-en felüli többletvesztesége (Z_T = −0,20) a teljes modell áramköréhez kötődött. Megjelenik-e akkor is, amikor a KM-keverő a felhasználókon ül?
- A K3 kérdése: az ideálisan azonos algoritmus melyik kódolásban veszít kevesebbet a gépen.
- **Mélység jelöltenként:**
  - r ∈ {1, 2, 3}, ahol mindkét kar CZ-száma ≤ 900 (a 6. pont táblája szerint);
  - közülük a karok átlagos M1 nyers P(opt)-jának minimumát maximalizáló r, a 10 kiválasztó példányon.

**GO-feltételek** (mind kell):
1. **M1-padló** (a 30 tesztpéldányon): mindkét kar átlagos M1 nyers P(opt)-ja ≥ 0,5%, és ≥ 3 × a véletlen tipp átlaga (n_opt / 2^q).
2. **Erő** (job-blokkolt Welch, kétoldali α = 5%, a tm3 gépezetével):
   - lövészaj: binomiális, 480 lövés karonként és példányonként;
   - a gépi többletszórás σ_extra a tm3 T(4,4) mért Z-szórásából, a lövészaj és az M1-szórás levonásával;
   - K1–K2: ≥ 80% Z = −0,20-nál és ≥ 50% Z = −0,10-nél;
   - K3: ≥ 80% az M1-jósolt Δ_enc-nél és ≥ 50% a felénél;
   - a példányszámot a QPU-keret adja (9. pont).
3. **Erőforrás:**
   - a `tm4_session.md` első sora „LEZÁRVA”;
   - a QPU-keret ≤ min(150 s, a tm4 utáni maradék − 30 s);
   - a heti Claude-használat a kapunál < 45%.
4. **Sorrend:** ha több jelölt GO, csak egy fut. A K1 és a K2 közül a nagyobb erejű (Z = −0,20-nál), ha egyik sem GO, akkor a K3.

Ha egyik sem GO, a gépi rész indokolt NO-GO-val zárul.

## 8. Ha GO: külön, hash-elt gépi terv

- A tm3/tm4 mintájára, `m3\csomag_m3\terv_m3_gep.md`, a futó friss példányok és a jóslataik előtt.
- **Futó példányok:** friss seedek (m3: 20000-től), a fenti szűrővel, a tervezési és minden korábbi listától diszjunktak.
- **Erőkapu a ténylegesen futó példányokon,** a jósolt hatás felénél is (a 15. futás tanulsága).
- **Befagyasztás,** selftest, `sha256sum -c`, valódi `--dry-run --real-backend`, független review „beküldhető”-ig, `--usage --account uj`, tag-ellenőrzés.
- **Beküldés:** jobonként pontosan egy, `--max-exec`-kel.
- **Kiértékelés:** a befagyasztott kiértékelő, változtatás nélkül; eredmény a `HARDVER_EREDMENY_m3.md`-ben.

## 9. Erőforrás és korlátok

- **CPU:**
  - 23:45-ig legfeljebb 1 nehéz folyamat; utána összesen ≤ 7–8 egyszálú, a tm4-ével együtt;
  - BLAS-szálak = 1;
  - ≥ 3 GB szabad RAM.
- **Közös fájlok:** nem módosítom őket; az új kód és a kimenetek az `m3\` alá kerülnek, monkeypatch csak modulváltozón. A végén `python ellenoriz_model_files.py` → rendben.
- **QPU:** jobonként ≤ 30 s becsült; lövésszám-képlet a tm3 szerint.
- **Claude:** 48%-nál leállok; a félkész munkát leírom.

## 10. Jelentés

`m3\m3_eredmeny.md`, magyarul:
- E1-ítélet, E2, ρ_T,m3, S1, Q3 és a CZ-tábla;
- az M1 és a kapu (GO / NO-GO) indoklással;
- hatókör:
  - egy kódolás (bináris), egy generátor, egy szintézis;
  - a CZ-szám a létra-CX szintézisé;
  - az m = 2 és az m = 3 példányai különbözők (kétmintás összevetés);
- „kvantumelőny” csak tagadásban.
