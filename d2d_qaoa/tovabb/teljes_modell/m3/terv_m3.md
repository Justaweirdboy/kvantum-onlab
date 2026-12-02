# m = 3: KM kontra büntetőtagos QAOA három csatornával (terv_m3.md)

2026-12-01, kb. 21:53. Ez a terv a friss m = 3-as példányok, minden m = 3-as P(opt) (ideális vagy zajos) és minden gépi adat előtt készül; a hash-e a `terv_m3.sha256`-ban van.

- A tm3-kiegészítés 2. pontja (`csomag_tm3\terv_tm3_kieg.md`) indokolta, miért maradt ki az m = 3 a tm3-ból; ez a terv az ott javasolt követő vizsgálat.
- **A Fable-tervkritika** a vázlatot kapta a következtetéseim nélkül; vázlat: `logs\terv_m3_vazlat_fable_elott.md`, `a38d6a29…`.
  - 3 blokkoló pontját elfogadtam, mindhárom be van építve:
    - az E1 ítélete a kombinatorikusan normált arányon áll;
    - a d3 rámpájának élhelyzetét jelölni kell;
    - a σ_extra rögzített.
  - A fontos pontokból: a K3 elsődleges kontrasztja Z lett; új jelölt a K4 (a kritikus ötlete); a korlátok bővültek.

## 0. Mit láttam a hash előtt

**Szerkezeti selftest** (`m3_selftest.py`, `selftest_m3.json`; pilot-seedek 900001–900002, a vizsgálatétól diszjunktak): ALL PASS. Ellenőrzi, hogy:
- a bináris polinom az érvényes bitsztringeken egyezik a közös, m-általános `tm_core.all_costs_full`-lal;
- a Walsh-felbontás pontos;
- mindkét kar Qiskit-áramköre egyezik a szimulátorral;
- L(p)-n a KM kar egyezik az X-keverős karral;
- az O3 (3 bites) költség kvadratikus, az O3-KM áramkör pontosan a c3 szimulátorát adja, az O3-pen áramkör a sajátját.

**A p ≤ 2 eset elfajul.** A pilot-seedeken T(2,2) és T(4,2) mind a 20 példányán az optimum 0. Ez szerkezeti tény: két pár legfeljebb két csatornát foglal, így minden felhasználó a harmadikra mehet. A T(n,2) ezért kimarad; minden méret p ≥ 3.

**CZ-pilot** (`m3_pilot_cz.py`, `pilot_cz.json`): a 12 qubites kingstoni gyűrűn, szabad SABRE-elrendezéssel, 6 transpile-seeddel, 1 pilot-példányon, általános rámpával. P(opt) nem készült.

| méret | qubit | c3, r = 1 | c3, r = 2 | d3, r = 1 | d3, r = 2 |
|---|---|---|---|---|---|
| T(1,3) | 8 | 279 | 580 | 295 | 600 |
| L(4) | 8 | 354 | 744 | – | – |
| T(2,3) | 10 | 401 | 834 | 409 | 812 |
| L(5) | 10 | 573 | 1165 | – | – |
| T(3,3) | 12 | 530 | 1079 | 521 | 1073 |
| T(2,4) | 12 | 647 | 1304 | 627 | 1275 |
| L(6) | 12 | 780 | 1599 | – | – |
| L(4) O3-KM | 12 | 261 | 509 | | |
| L(4) O3-pen | 12 | 132 | 247 | | |

- Az m = 2-es rétegenkénti CZ ennek kb. a harmada: T(4,4) KM r4 840 CZ, azaz kb. 210 CZ rétegenként.
- **Fázispolinomos szintézis** (Amy–Azimzadeh–Mosca): kevesebb logikai CX-et ad, de a gyűrűre fordítva 12 qubiten több CZ lett (T(2,4): 820 vs 621; L(6): 1408 vs 780). A létra-CX-es szintézis marad; útvonalat is figyelembe vevő szintézist nem próbáltam (korlát).

## 1. Kérdések

**Q1 (elsődleges, ideális).** Azonos (n, p)-n és azonos hangolási protokollal nagyobb vagy kisebb-e a teljes modellen a KM/büntetőtagos P(opt)-arány m = 3-on, mint m = 2-n?
- m = 2-n a tiltott kódszó a párokon van, m = 3-on a felhasználókon; a párok 4 állapota m = 3-on 2 bitbe fér, tiltott kódszó nélkül.
- **Az ítélet a kombinatorikusan normált arányon áll** (a KM „eleve” előnyét, ln(2^q/n_feas)-t levonva; ez m-enként más). A nyers arány a teljes hatás, ugyanazokkal a címkékkel közlöm.

**Q2 (másodlagos, ideális).** Ugyanez azonos qubitszámon; az m = 3-as ρ_T méretenként; az L(p) mint egykarú referencia.

**Q3 (másodlagos, ideális, kódolás).** L(4)-en jobb-e a tiltott kódszót kódolással megszüntetni, mint büntetőtaggal kezelni?
- A „kódolással”: bináris 2 bites párkód, 8q, nincs tiltott kódszó, negyedfokú költség.
- A „büntetőtaggal”: 3 bites, vákuumos one-hot kód (O3-pen), 12q, páronként 4 tiltott kódszó, kvadratikus költség, λ.
- A „keverőbe építés” (O3-KM) definíció szerint ideálisan azonos a bináris karral (a keverő az értékbázisban ugyanaz); csak a hardverköltségben különbözik (Q4, K3).

**Q4 (hardver).** CZ-szám és időtartam a 12 qubites gyűrűn; M1-jóslat a gépi jelöltekre.

## 2. Modell, kódolás, karok

**Modell.** Teljes modell (n hagyományos felhasználó, p D2D-pár), m = 3 csatorna. Generátor: `tm_core.make_instance_full(n, p, 3, seed)`; költség: `tm_core.all_costs_full`. Mindkettő változatlanul m-általános.

**Bináris kód** (`m3_core.py`, little-endian):
- **felhasználó i:** qubitek (2i, 2i+1) = (a, b); 0. csatorna = 10, 1. = 01, 2. = 00, **11 tiltott**. Ez ugyanaz a kód és ugyanaz a KM-keverő, mint az m = 2-es páré.
- **pár k:** qubitek (2n+2k, 2n+2k+1); 0. csatorna = 10, 1. = 01, 2. = 11, elutasítás = 00. Mind a 4 kód érvényes.
- Qubitszám: 2n + 2p.

**Költségpolinom.**
- Felhasználói indikátorok affin alakban: [0] = a, [1] = b, [2] = 1 − a − b. A tiltott 11 kódon ez az affin kiterjesztés, mint m = 2-n a párok tiltott kódján.
- Pár-indikátorok szorzatalakban.
- Fokszám: pár–pár ≤ 4, felhasználó–pár ≤ 3.
- Pauli-Z alakra Walsh-transzformációval (pontos).

**c3 (KM):**
- felhasználónként `E.init_uniform3`; rétegenként `E.mixer4(_seq_mixer(3, β))`;
- páronként |++⟩ és rx(−4β) mindkét qubiten, a KM β-konvenciójával, mint az m = 2-es felhasználók rx(−4β)-ja. Ez választás: rögzíti a felhasználói és a pár-keverő β-arányát (korlát);
- költség a one-hot KM-skálával (`tm_core.scale_a`), mint m = 2-n;
- szimulátor: `KM3Sim`, az érvényes altérben.

**d3 (büntetőtagos):**
- minden qubit |+⟩, rx(−2β);
- költség + λ·Σ_i a_i·b_i;
- normálás a büntetett Walsh-polinom legnagyobb |együtthatójával (az m = 2-es `_ising_scale` általánosítása; λ-függő, mint m = 2-n);
- szimulátor: `tm_core.PenSim`.

**L(p) m = 3-on** nincs kényszer. A c3 és a d3 csak β és γ átskálázásában tér el (selftest). Egy kar fut (c3), és L-en ℓ ≡ 0 definíció szerint.

**O3 (csak L(4), 12q).** Pár k → 3 qubit: elutasítás = 000, j. csatorna = e_j, a többi 4 kód tiltott.
- **O3-pen:** |+⟩, rx(−2β), λ·Σ_{a<b} x_a x_b páronként; Walsh-maximummal normálva.
- **O3-KM:** a 4 érvényes kód egyenletes szuperpozíciója (`StatePreparation`); keverő = a c3 pár-keverőjének 4 × 4-es értékbázis-mátrixa 8 × 8-ba ágyazva; költség `scale_a`-val, és ugyanaz a rámpa, mint a bináris L(4) c3-é.

## 3. Méretek és példányok

| család | méretek |
|---|---|
| T (két kar) | T(1,3) 8q, T(2,3) 10q, T(3,3) 12q, T(2,4) 12q |
| L (egy kar) | L(4) 8q, L(5) 10q, L(6) 12q |
| O3 | L(4) 12q, ugyanazokon a példányokon, mint a bináris L(4) |

**Példányok:** `tm_core.select_instances_full(n, p, 3, 10, 30)`.
- Seed 1000-től (`V3.SEED_START`).
- Megtartva, ha a mohó nem optimális és n_opt/n_feas ≤ 0,02.
- Méretenként az első 10 kiválasztó, a következő 30 teszt; fájl: `m3\instances_m3.json`.
- A szűrő naplóját (`filter_log`) közlöm.
- Ha egy méret 20 000 seeden belül nem telik be, a méret kimarad, és ezt jelentem.

**m = 2-es megfelelők:**
- forrás: a meglévő `eval_km.json` és `eval_penbin.json` (30 tesztpéldány, r = 0–6, ugyanez a protokoll); csak olvasom őket;
- a hashüket az eredményfájl rögzíti;
- m = 2-n semmit nem futtatok újra.

## 4. Hangolás (az m = 2-es protokoll)

- r = 1–6, lineáris rámpa, energiaszabály, a 10 kiválasztó példányon.
- **KM és L:** `V3.select_ramp_full(sims, "cp_seq", r)`.
- **Büntetőtagos (d3, O3-pen):**
  - λ = f · γmax, f az `E.LAM_FACTORS` rácson;
  - a `tm_select` létrakiterjesztésével (le: 0,25 / 0,125 / 0,0625; fel: 6 / 8 / 12);
  - λ-nként `select_ramp_full(sims, "pen", r)`;
  - a választott λ a kiválasztó példányok átlagos nyers P(opt)-ját maximalizálja.
- **Élhelyzetek, csak jelölöm** (az ítéletet nem változtatják):
  - a választott rámpa nem belső (`interior` = hamis), vagy a dg a kiterjesztett rács tetején van (12);
  - a λ a létra szélén van.
- **λ-ellenőrzés:** minden választott λ-ra a 30 tesztpéldányon rögzítem, hogy a büntetett minimum érvényes és optimális-e. Ha nem, leíró megjegyzés; a P(opt) definíciója nem változik.
- **Kimenet:** `m3\sel_{kar}_{méret}.json`, `m3\eval_{kar}_{méret}.json`.

## 5. Mérőszámok és döntés

**Jelölések:**
- P_X,i(r) az X kar nyers P(opt)-ja;
- ℓ_i(r) = ln(P_KM,i(r) / P_pen,i(r));
- ℓ*_i(r) = ℓ_i(r) − ln(2^q/n_feas) (S1, kombinatorikusan normált);
- L_i = (1/6) Σ_{r=1..6} ℓ_i(r).

A 2^q/n_feas a KM véletlen-tipp előnye: m = 2 T(2,3) 2,37, T(2,4) 3,16, T(4,4) 3,16; m = 3 T(1,3) 1,33, T(2,3) 1,78, T(3,3) 2,37, T(2,4) 1,78.

**Bootstrap:** 95% percentilis, 10 000 újramintavétel, seed 12345. Egy példány összes mélysége együtt mozog; két példányhalmaz esetén a kettőt függetlenül mintavételezem újra (`m3_analyze.py`).

**Címkék** (mint a `terv.md` 6. pontjában):
- NAGYOBB, ha a CI alsó határa > 1;
- KISEBB, ha a felső határa < 1;
- különben NEM DÖNTHETŐ;
- „lényeges”, ha ρ ≥ 1,25 vagy ρ ≤ 0,8.

**Q1, elsődleges (E1, azonos (n, p): T(2,3) és T(2,4)):**
- ρ*_E1 = exp(mean L*_m3 − mean L*_m2), kétmintás bootstrap.
- **Együttes ítélet:**
  - NAGYOBB, ha mindkettő NAGYOBB;
  - KISEBB, ha mindkettő KISEBB;
  - VEGYES, ha egyik NAGYOBB, a másik KISEBB;
  - különben NEM DÖNTHETŐ.
- **Olvasat:** ρ* > 1 esetén a KM kombinatorikán felüli (dinamikus) előnye m = 3-on nagyobb, mint m = 2-n, ugyanazon (n, p)-n.
- **Teljes hatás:** a nyers ρ_E1-et ugyanígy címkézem, és együttes ítéletet is adok rá; ez a „gyakorlati” olvasat, de nem az elsődleges.

**Másodlagos (leíró, ugyanazokkal a címkékkel):**
- **E2, azonos qubitszám** (nyers és S1):
  - 8q: m3 T(1,3) ↔ m2 T(2,3);
  - 10q: m3 T(2,3) ↔ m2 T(2,4);
  - 12q: m3 T(3,3) ↔ m2 T(4,4) és m3 T(2,4) ↔ m2 T(4,4).
- **ρ_T,m3** méretenként, nyersen és S1-gyel.
- **S2:** az átlagos P(opt) aránya, mélységenkénti táblák, a választott λ és rámpa, belső-e.
- **Q3 (L(4), párosítva ugyanazon a példányon, egymintás):**
  - ℓ_enc = ln(P_c3/P_O3pen); ρ_enc, nyersen és S1-gyel (eltolás ln 16);
  - NAGYOBB = a kódolással való megszüntetés jobb.
- **L(p), m = 3:** az egyetlen kar P(opt)-ja az m = 2-es L(p) KM- és büntetőtagos karja mellett.

## 6. Hardver (Q4)

- **Elrendezés:** `V3.choose_layout` egy kiválasztó példány r = 2 áramkörén, karonként és modellenként.
- **Fordítás:** `V3.transpile_pinned_all`, level 3, seed 0–9, a legkevesebb CZ.
- **Időtartam:** `H.circuit_duration_s`.
- **Tábla:** CZ és µs, r = 1, 2, 3, 3 kiválasztó példány átlaga, minden karon (O3-pen, O3-KM is). Kód: `m3_noisy.py --cz`.
- **M1:** `noisy8.sim_m1`, q1, fit_M1, mint `tm_noisy2.one`.
  - A fordított áramkör ideális eloszlását minden soron ellenőrzöm a logikai áramköréhez képest: dev < 1e-6, ez fedi a `StatePreparation` és a 3 qubites unitér fordítását.
  - Csak a gépi jelöltekre fut; minden az `m3\noisy\` alá kerül.

## 7. Gépi kapu (mechanikus, alapértelmezés: NO-GO; `m3_gate.py`)

**Jelöltek** (mindnek az elsődleges kontrasztja Z_i = P_A,i/M̄_A − P_B,i/M̄_B, ahol M̄ a kar befagyasztott M1-átlaga):

| jelölt | modell | A kar | B kar | kérdés |
|---|---|---|---|---|
| K1 | m3 T(2,3), 10q | c3 | d3 | megjelenik-e a KM M1-en felüli többletvesztesége (tm3: Z_T = −0,20), ha a KM-keverő a felhasználókon ül |
| K2 | m3 T(3,3), 12q | c3 | d3 | mint K1 |
| K3 | m3 L(4) | c3 (bináris, 8q) | O3-KM (12q) | az ideálisan azonos algoritmus két kódolását az M1 egyformán jól jósolja-e |
| K4 | m3 L(4) | c3 (bináris, 8q) | O3-pen (12q) | kódolással megszüntetés vs büntetőtag, az M1-hez mérve |

A nyers Δ minden jelöltnél leíró (az M1 előre jósolja).

**Mélység:**
- jelöltenként közös r ∈ {1, 2, 3} (szándékosan közös), ahol mindkét kar átlagos CZ-száma ≤ 900 (6. pont);
- közülük az, amelyik a két kar átlagos M1 nyers P(opt)-jának minimumát maximalizálja a 10 kiválasztó példányon.

**GO-feltételek** (mind kell):
1. **M1-padló** a 30 tesztpéldányon: mindkét kar átlagos M1 nyers P(opt)-ja ≥ 0,5%, és ≥ 3 × a saját véletlen tippje (n_opt/2^q).
2. **Erő:**
   - modell (a tm4 `gate_compute`-jának szerkezete): Var(Z_i) = Var_i(Z_i^M1) + binomiális lövészaj (480 lövés karonként és példányonként, /M̄²) + σ_extra²;
   - **σ_extra = 0,645:** a tm3 T(4,4) nyers értéke, `csomag_tm4\logs\z_szoras_kalibracio.out`; érzékenység 0,34 (tm4) és 0;
   - SE = √(Var/N), df = N − J, nemcentrális t, kétoldali α = 5%;
   - követelmény: ≥ 80% |Z| = 0,20-nál és ≥ 50% |Z| = 0,10-nél;
   - N = a QPU-keretbe férő példányszám a tm4 számlázási képletével (jobonként ≤ 28,5 s, ≤ 175 pub, SPAM és horgony).
3. **Erőforrás:**
   - a `tm4_session.md` első sora „LEZÁRVA”;
   - QPU-keret = min(150 s, a tm4 utáni maradék − 30 s);
   - a heti Claude-használat a kapunál < 45%.
4. **Választás:** csak egy jelölt fut.
   - Ha a K1 vagy a K2 GO, közülük a nagyobb erejű (Z = −0,20-nál).
   - Különben a K3 és a K4 közül a nagyobb erejű, ha GO.
   - Ha egyik sem GO: indokolt NO-GO.

## 8. Ha GO: külön, hash-elt gépi terv

- A tm3/tm4 mintájára, `m3\csomag_m3\terv_m3_gep.md`; a futó friss példányok és a jóslataik előtt készül.
- **Futó példányok:** friss seedek 20000-től, a fenti szűrővel, a tervezési és minden korábbi listától diszjunktak.
- **Erőkapu a ténylegesen futó példányokon,** a jósolt hatás felénél is (a 15. futás tanulsága).
- **Befagyasztás, ellenőrzés:** selftest, `sha256sum -c`, valódi `--dry-run --real-backend`, független review „beküldhető”-ig, `--usage --account uj`, tag-ellenőrzés.
- **Beküldés:** jobonként pontosan egy, `--max-exec`-kel.
- **Kiértékelés:** a befagyasztott kiértékelő, változtatás nélkül; eredmény a `HARDVER_EREDMENY_m3.md`-ben.

## 9. Erőforrás és korlátok

- **CPU:** 23:45-ig legfeljebb 1 nehéz folyamat; utána összesen ≤ 7–8 egyszálú, a tm4-ével együtt. BLAS-szál 1, szabad RAM ≥ 3 GB.
- **Közös fájlok:** nem módosítom őket; új kód és kimenet csak az `m3\` alá kerül. A végén `python ellenoriz_model_files.py` → rendben.
- **QPU:** jobonként ≤ 30 s becsült.
- **Claude:** 48%-nál leállok, és a félkész munkát leírom.

## 10. Jelentés

`m3\m3_eredmeny.md`, magyarul:
- E1-ítélet (S1) és a teljes hatás;
- E2, ρ_T,m3, Q3;
- CZ-tábla, M1, kapu (GO / NO-GO) indoklással;
- korlátok, előre rögzítve:
  - egy bináris kódkiosztás a 4 szintű párokon (más kiosztás más X-keverő-gráfot ad);
  - a KM β-aránya a felhasználói és a pár-keverő között rögzített;
  - a CZ-szám a létra-CX szintézisé;
  - az m = 2 és az m = 3 példányai különbözők, a kvantálás miatt eltérő együttható-eloszlással (a kétmintás összevetés ezt nem választja le);
  - p ≥ 3: a „sok felhasználó, kevés pár” tartomány m = 3-on elfajul;
  - az M1 kb. 850 CZ fölött géppel nem validált;
- „kvantumelőny” csak tagadásban.
