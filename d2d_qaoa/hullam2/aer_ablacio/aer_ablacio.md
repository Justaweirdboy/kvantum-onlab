# Aer-zajabláció a 12 qubites KM QAOA-n: twirl, várakozás, DD, út-keverő, és hash-elt jóslatok a 3. hullámú Q1-jobhoz

2. hullám, 1. lépés. Csak helyi szimuláció: nincs hardveres beküldés, Runtime-hívás, hitelesítő adat vagy commit; meglévő projektfájlt nem módosítottam, minden kimenet a `hullam2/aer_ablacio/` mappában van. Szkriptek: `core.py` (modell), `variants.py` (twirl, DD), `build_circuits.py` (új ISA-áramkörök), `harness.py`/`ablib.py` (futtatás, gyorsítótár), `fit_A.py`, `fit_M1.py`, `fit_B.py`, `fit_C.py` (illesztések), `run_abl.py`, `run_wait.py`, `run_hw4.py`, `run_dd_path.py`, `run_oos.py`, `run_zzsweep.py`, `run_gauge.py`, `run_pred.py`, `build_predictions.py` (jóslatfájl és hash), `final_md.py` (ez a dokumentum). Az eredmény-JSON-ok neve a fázist jelzi, a `cache/` a szimulációk gyorsítótára, a `run_log.txt` a napló.

## 0. Röviden

* **Modell.** 12 qubites, ütemezett sűrűségmátrix az adott futás `calibration_at_job_time`-jával és mért SPAM-jával; a csatornák külön kapcsolhatók: T1, T2/Tφ, koherens ZZ (várakozás alatt is), CZ-depolarizáció, 1q-kapuhiba, SX-túlforgatás, kiolvasás. A 6 skálaparamétert a **3–4. futás twirl nélküli adataira** illesztettem (M0). A twirl-eltolódásra, a DD-re és a várakozás helyére nincs illesztve semmi, kivéve a lent külön jelölt interpretációs paramétert (a twirl-Paulik külön impulzus-hányada).
* **Mintán kívüli ellenőrzés (M0, 5–7. futás).** Sima KM r = 3-on az érvényes arány hibája (szim − mért): -4,8 / 0,1 / -0,6 pont az 5./6./7. futáson; a 0-s és 2-es súly hibája ≤ 1,6 pont; a tiszta W + várakozás (8–48 µs) érvényes arányáé ≤ 7,5 pont. **Elrontotta:** a mély áramköröket (r = 6, 8: 4–6 ponttal alulbecsüli az érvényes arányt, a hibakorreláció hiányzik) és az 5. futás **stretch** áramköreit (M0: stretch2 érvényes 2,9% a mért 18,8% helyett), mert a 3–4. futás a ZZ-t nem köti meg (M0: 33 kHz).
* **M1** = M0, csak a ZZ-erősség újrabecsülve az 5. futás stretch-pontjain: **9 kHz** (a rács minimuma; 6 és 12 kHz-en a χ² ×3–4). A stretch-pontokra ez már nem mintán kívüli; a 6–7. futás KM r = 3-ra és a W + várakozásra M1 mintán kívüli maradt. Az ablációk és a jóslatok M1-gyel készültek (az M0-s táblák az `abl_results.json`-ban, `hw4_results.json`-ban stb.).
* **Twirl (KM r = 3; mért ΔP0 −1,24, ΔP2 +6,13, Δérvényes −11,25 pont).** A twirl-eltolódást az összevont (kliensoldali) Pauli-twirlben **egyedül a T1** adja: a mind-modell ΔP0 = −1,58, ΔP2 = +2,19, Δérv. = −1,53; csak T1-gyel −1,42 / +2,48; T1 nélkül ΔP2 = +0,07. **A ΔP0-t a T1 megadja, a ΔP2-nek viszont csak 36%-át, az érvényes arány esésének 14%-át.** A T2/Tφ és a CZ-depolarizáció Pauli-kovariáns: a Pauli-twirl rajtuk pontosan 0-t ad; az 1q-depolarizáció ≈ 0 (+0,08 a ΔP2), a koherens SX-túlforgatást a twirl átlagolja (Δérv. +1,38); a ZZ-t is alig érinti 9 kHz-nél (+0,10). A **csak-Z twirl minden csatornakészletre pontosan 0**: a Z felcserélhető az összes modellezett csatornával és a CZ-vel.
* **A 0 → 1 többlet** (a T1 után maradó ΔP2 ≈ +3,9 pont) a modellben **csak akkor** jön ki, ha a twirl Paulijai **külön fizikai x-impulzusok** és nem olvadnak az szomszédos 1q-kapukba. Explicit-impulzusos twirlre ΔP0 = +2,40, ΔP2 = +6,71, Δérv. = −15,19: a mért ΔP2-t és Δérv.-t mind a 4 áramkörön (csak W, γ = 0, KM r = 1, r = 3) ≤ 35%-on belül adja (összevonttal 3–7-szer kevesebb). A többletet ekkor egyenként a **koherens SX/x-túlforgatás** (egyedül ΔP2 +3,86), a **T1 az impulzusokkal megnyúlt áramkörben** (+3,91) és az **1q-depolarizáció** (+1,81) adja, nem a CZ-szám-arányos CZ-hiba és nem a ZZ (+0,30); csatornánként nem additív. **Ami nem jön ki:** az explicit twirl ΔP0-ja pozitív (+2,40), a mért negatív (−1,24); a valóság az összevont és az explicit között van (a beszúrások 50%-ánál ΔP0 = +0,15, ΔP2 = +4,34, Δérv. = −8,42); a három mért számot egyetlen megvalósítás sem adja egyszerre. A feladat „|11⟩ → egyszeres gerjesztés” (CZ-leszivárgás a twirl keretében) külön, a hét csatornán kívüli csatornája sem segít: M0 mellett q = 1,6% CZ-nként ΔP2 csak +4,90, ΔP0 viszont −3,06 (rossz irány).
* **Működő vs tiszta várakozás.** A p_reg-meredekség (µs-onként) a stretch2 → stretch3 aktív áramkörben 6,32·10⁻³, a tiszta W-várakozásban 2,06·10⁻³ (mért arány 3,1); M1: 7,42·10⁻³ és 2,27·10⁻³ (arány 3,3). **A különbséget a koherens ZZ adja (≈ 9 kHz), másodsorban a T2/Tφ**: ZZ nélkül az arány 1,1, T2 nélkül 3,2, csak T1+T2-vel 1,2. A mechanizmus bázisfüggő: számítási bázisban (a végén, rétegek között) a ZZ és a defázis a súlyokat nem érinti, a várakozás költsége a T1-é és ugyanannyi, mint tiszta várakozásban; **forgatott bázisban** populációhibává alakul. A jelölt KM r = 3 áramkörön (azonos kapuk) a várakozás Δp_reg/µs-a: a végén 1,7·10⁻³, rétegek között 1,9·10⁻³, forgatott bázisban **5,3·10⁻³**; csak a forgatott bázis ad 2-es súlyú többletet (P2 13,0 → 19,7%).
## 1. Modell

**Szimulátor.** Saját, 12 qubites, ütemezett sűrűségmátrixos modell az Aer `density_matrix` módszerén (`core.py`), egyszeres pontossággal, `max_parallel_threads=4`, `OMP_NUM_THREADS=4`, alacsony prioritással (`set_low_priority`, a `d2d_v3`-éval azonos Windows-hívás). Nem `NoiseModel`: a zaj kapunként összevont szuperoperátorként explicit az áramkörben van, így a csatornák külön ki-be kapcsolhatók, és a kapuhiba-bontás (depolarizáló rész = kalibrált hiba − relaxációs hiba) a kapcsolóktól független marad. A kimenet a 4096 elemű valószínűségvektor (`save_probabilities`), a kiolvasás utólag, qubitenkénti hibamátrixszal. Nincs hálózati hívás, Runtime-import és hitelesítő adat; a `qiskit_aer`-en és a `qiskit.qpy`-n kívül csak JSON-t olvas.

**Áramkörök.** A mért csomagok `isa_circuits.qpy`-jai (a ténylegesen beküldött ISA-áramkörök: `rz`, `sx`, `x`, `cz`, `delay`), a 12 qubites gyűrűre leszűkítve. A helyi qubitindex a gyűrűpozíció (a `submission.json` `regions.ring12.pinned_qubits` sorrendje: 51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58); az áramkörönként eltérő mérési permutációt a végén visszaforgatom a klasszikus bitsorrendre. Ellenőrzés: a csak-W és a KM r=3 ISA-áramkör zajmentes eloszlása reprodukálja a csomag `ideal.p_opt` értékét (1e-12-n belül), minden szimulált twirl-keretnél a zajmentes eloszlás azonos az alapéval (`assert` 1e-9-en belül, a gyakorlatban ~1e-16), és a mértéktrükkös és út-keverős ISA-áramkörökre is ellenőriztem a zajmentes P(opt)-ot.

**Ütemezés.** ALAP, a kalibráció kapuidőivel (`cz` 68 ns, `sx`/`x` 32 ns, `rz` 0, `delay` a csomagból, 4 ns/dt), a mérés mindenhol a végén. Az üresjárat az első valódi kapu után számít (előtte a qubit |0⟩-ban van).

**Kalibráció.** Az adott futás eredményfájljának `calibration_at_job_time` mezője (T1, T2, kapuhibák, kapuhosszak; T2 ≤ 2·T1-re vágva) és a futás mért `spam_rates`-e (p01, p10 qubitenként); a gyűrű a `submission.json`-ból. A 3. futásra a J1_main12 job, a többire a futás egyetlen/első jobja.

| csatorna | megvalósítás | kapcsoló |
|---|---|---|
| **T1** | amplitúdócsillapítás, 1 − e^(−t/T1·s_T1) minden üresjáratra és kapuidőre | `T1` |
| **T2/Tφ** | tiszta defázis, 1/Tφ = 1/T2 − 1/(2T1), a ráta s_φ-szeres | `T2` |
| **koherens ZZ** | a gyűrű szomszédai között, amikor mindkét qubit üresjáratban van (várakozás alatt is): a \|11⟩ feltételes fázisa 2π·ν·t, ν = `zz_khz`; a sx/x kapuk előtt összegyűjtve alkalmazva (a ZZ felcserélhető az rz-szel és a CZ-vel) | `ZZ` |
| **CZ-depolarizáció** | kétqubites depolarizáló csatorna a kalibrált hibából: p = (4/3)·k_cz·(hiba − relaxációs hiba) | `CZ` |
| **egyqubites kapuhiba** | depolarizáló rész sx/x-en: p = 2·k_1q·(hiba − relaxációs hiba) | `G1` |
| **SX-túlforgatás** | az sx/x amplitúdója (1 + ε)-szoros (koherens), ε = `sx_over`; az X-X DD és az explicit twirl-x impulzusok is megkapják | `SX` |
| **kiolvasás** | a mért SPAM mátrixa utólag (nem igényel szimulációt) | `RO` |

**Twirl-fordítás.** `variants.twirl`: véletlen Pauli a CZ előtt, a kompenzáló Pauli utána (CZ-n átvitt: X_a → X_a Z_b stb.). Három megvalósítás: **összevont** (`pauli`: a Paulik az szomszédos 1q-szegmensekbe olvadnak, ZSXX Euler-szintézis; a fizikai sx-szám nem változik, az x-szám 11 → ~45), **explicit** (`pauli_x`: külön x/rz kapuk, ~+800 x impulzus), és ezek keveréke (`pauli_mix50`: a beszúrások fele külön impulzus). **Csak-Z** (`z`): véletlen rz(π) a CZ-k körül, virtuális. A mértéktrükk (`run_gauge.py`): regiszterenként közös véletlen Rz(φ) mind a 3 qubitre a rétegek határán (logikai szinten beszúrva, újrafordítva).

**DD.** `variants.add_dd`: az üresjárati résekbe (az első kapu után, a mérés előtti rést is beleértve) legalább 2·(impulzusok össz. ideje) hosszú résbe, egyenlő közökkel, középre szimmetrikusan. XpXm: X, majd X negatív amplitúdóval (a koherens túlforgatást kioltja); XY4: X Y X Y; **eltolt XY4** (`XY4s`): a gyűrű 2-színezése szerint a páratlan pozíciójú qubiteken a sorozat fél közzel eltolva, hogy a szomszédok impulzusai ne essenek egybe.

**Futásszámozás.** A `hullam1/twirl_streif/common.py` számozása: 3 = `results_hw2` (J1–J3: twirlinges mélységsor, A1/A2/notwirl, XpXm, XY4), 4 = `results_hw3` (J4: twirl nélküli mélységsor, W+várakozás), 5 = `results_hw4` (`stretch2/3`, `widle`, r = 6, 8), 6 = `results_hw5`, 7 = `results_hw6`. A feladat „4. futás (`results_hw4`)” kifejezése a mappa számát jelenti; a futásszám szerint a `stretch`/`widle` az **5.** futás, ezt kezelem mintán kívüli adatként.

### 1.1 Illesztés (M0, M1) és horgony

Illesztett skálaparaméterek (k = a kalibrált depolarizáló hibarész szorzója, s_φ a tiszta defázis ráta-szorzója, s_T1 a T1 szorzója): Nelder–Mead, 50 kiértékelés, a 4. futás twirl nélküli adatain: csak W, γ = 0 r = 1, KM r = 1, r = 3 (1013-as példány szimulálva, az 5 példány mért átlagához) és a két W + várakozás pont; célok: érvényes arány, P0, P2, P3.

| modell | k_CZ | k_1q | s_φ | s_T1 | ZZ (kHz) | SX-túlf. | χ² |
|---|---|---|---|---|---|---|---|
| M0 (3–4. futás, twirl nélkül) | 0.54 | 1.22 | 0.41 | 0.53 | 33 | 0.90% | 81 |
| M1 (M0 + ZZ újrabecslés az 5. futás stretch-adatán) | 0.54 | 1.22 | 0.41 | 0.53 | 9 | 0.90% | 14 |

Az s_T1 = 0.53 azt jelenti, hogy a tényleges üresjárati bomlás kb. kétszer gyorsabb a (egy hetes) kalibrált T1-nél. A k_CZ = 0.54: a kalibrált CZ-hiba fele a modellben koherens (ZZ, SX) és relaxációs részre megy. A rács az M1-hez: ZZ ∈ {0, 6, 9, 12, 18, 24} kHz, s_φ ∈ {0,41; 0,8; 1,3} (`fit_M1_scan.json`).

**Horgony (M0, a 4. futás twirl nélküli mélységsora; „illesztett” = benne volt az illesztésben, a többi mintán belüli ellenőrzés; % )**

| áramkör | illesztett? | érvényes sim / mért | P0 sim / mért | P2 sim / mért | P3 sim / mért |
|---|---|---|---|---|---|
| csak W | igen | 80.1 / 77.9 | 2.8 / 3.5 | 2.6 / 3.0 | 0.1 / 0.4 |
| γ=0 r=1 | igen | 73.6 / 72.3 | 3.2 / 3.6 | 3.7 / 4.1 | 0.5 / 0.9 |
| KM r=1 | igen | 58.0 / 59.2 | 6.1 / 7.0 | 7.0 / 7.0 | 0.4 / 0.9 |
| KM r=2 | nem | 43.1 / 45.5 | 9.0 / 9.5 | 10.4 / 10.1 | 0.7 / 1.4 |
| KM r=3 | igen | 34.4 / 37.9 | 10.9 / 11.4 | 12.9 / 12.0 | 1.1 / 1.8 |
| KM r=4 | nem | 23.3 / 27.3 | 13.5 / 12.9 | 16.7 / 16.5 | 1.7 / 2.5 |
| KM r=6 | nem | 14.4 / 18.3 | 16.0 / 15.4 | 21.0 / 19.8 | 2.5 / 3.5 |
| W+16 µs | igen | 58.0 / 56.9 | 10.4 / 10.9 | 2.3 / 2.6 | 0.1 / 0.3 |
| W+21 µs | igen | 50.7 / 50.3 | 13.4 / 13.5 | 2.2 / 2.6 | 0.1 / 0.2 |

**Ugyanez M1-gyel** (ZZ = 9 kHz):

| áramkör | illesztett? | érvényes sim / mért | P0 sim / mért | P2 sim / mért | P3 sim / mért |
|---|---|---|---|---|---|
| csak W | igen | 80.2 / 77.9 | 2.8 / 3.5 | 2.6 / 3.0 | 0.1 / 0.4 |
| γ=0 r=1 | igen | 73.7 / 72.3 | 3.2 / 3.6 | 3.7 / 4.1 | 0.5 / 0.9 |
| KM r=1 | igen | 61.2 / 59.2 | 5.7 / 7.0 | 6.3 / 7.0 | 0.3 / 0.9 |
| KM r=2 | nem | 47.2 / 45.5 | 8.3 / 9.5 | 9.4 / 10.1 | 0.6 / 1.4 |
| KM r=3 | igen | 36.5 / 37.9 | 10.3 / 11.4 | 12.4 / 12.0 | 1.0 / 1.8 |
| KM r=4 | nem | 27.7 / 27.3 | 12.3 / 12.9 | 15.3 / 16.5 | 1.4 / 2.5 |
| KM r=6 | nem | 17.8 / 18.3 | 15.0 / 15.4 | 19.4 / 19.8 | 2.2 / 3.5 |
| W+16 µs | igen | 58.1 / 56.9 | 10.4 / 10.9 | 2.3 / 2.6 | 0.1 / 0.3 |
| W+21 µs | igen | 50.8 / 50.3 | 13.4 / 13.5 | 2.2 / 2.6 | 0.1 / 0.2 |

## 2. Twirl-abláció csatornánként

A twirl-fordítás részletei az 1. szakaszban vannak. Mérési referencia: a 3. futás twirlinges (A1) mínusz twirl nélküli (notwirl) párja azonos job-blokkban, KM r = 1-re a J1 − J4 pár. Szimulált cellák: KM r = 3 két példányon (1013, 1016), a többi áramkör az 1013-ason; 2 randomizáció/cella (egy randomizációban az egész áramkör külön véletlen Pauli-készletet kap; a 2 × 2 realizáció átlagolva); **a 16–32 randomizációt nem futtattam** (idő), a randomizációk közti szórás a `_sd` mezőkben van. A „csak X” sorok a többi csatornát kikapcsolják (a kiolvasás mindig bent van), a „mind − X” sorok X-et kapcsolják ki.

**Mért és szimulált twirl-eltolódás áramkörönként (csak a „mind” csatornakészlet; pont, twirl − nincs)**

| áramkör | mért ΔP0 | mért ΔP2 | mért Δérv. | pauli: ΔP0 / ΔP2 / Δérv. | pauli_mix50: ΔP0 / ΔP2 / Δérv. | pauli_x: ΔP0 / ΔP2 / Δérv. |
|---|---|---|---|---|---|---|
| csak W (40 CZ) | +0.13 | +0.62 | -2.70 | -0.05 / +0.18 / -0.44 | +0.15 / +0.36 / -1.61 | +0.36 / +0.62 / -3.16 |
| γ=0 r=1 (76 CZ) | +0.19 | +1.82 | -7.23 | -0.18 / +0.21 / -0.07 | +0.08 / +0.83 / -3.18 | +0.38 / +1.50 / -6.48 |
| KM r=1 (147 CZ) | -0.35 | +4.23 | -10.61 | -0.73 / +1.33 / -1.78 | +0.17 / +2.63 / -7.35 | +1.00 / +4.08 / -12.61 |
| KM r=3 (393 CZ) | -1.24 | +6.13 | -11.25 | -1.58 / +2.19 / -1.53 | +0.15 / +4.34 / -8.42 | +2.40 / +6.71 / -15.19 |

(A γ = 0 mért ΔP0, ΔP2: 3. futás J2_A1 − J2_notwirl; KM r = 1: J1 − J4.)

**Összevont Pauli-twirl, KM r = 3 (M1)**

| csatornakészlet | twirl nélkül: P0 / P2 / érvényes (%) | ΔP0 | ΔP2 | ΔP3 | Δérvényes |
|---|---|---|---|---|---|
| mind (T1,T2,ZZ,CZ,G1,SX) | 10.3 / 12.6 / 35.9 | -1.58 | +2.19 | +0.24 | -1.53 |
| csak T1 | 6.4 / 5.4 / 61.6 | -1.42 | +2.48 | +0.12 | -3.15 |
| csak ZZ | 1.7 / 2.3 / 84.9 | -0.01 | +0.10 | +0.00 | -0.35 |
| csak 1q-kapuhiba | 2.9 / 4.5 / 73.2 | +0.05 | +0.08 | +0.00 | -0.31 |
| csak SX-túlforgatás | 2.4 / 3.1 / 80.5 | -0.32 | -0.13 | -0.00 | +1.38 |
| mind − T1 | 6.7 / 10.7 / 47.9 | -0.26 | +0.07 | +0.01 | +0.45 |
| mind − ZZ | 10.3 / 12.6 / 36.0 | -1.52 | +2.09 | +0.23 | -1.46 |
| mind − SX-túlf. | 9.9 / 12.1 / 37.7 | -1.33 | +2.28 | +0.23 | -2.19 |

**Pauli-twirl, a beszúrások 50%-a külön impulzus, KM r = 3 (M1)**

| csatornakészlet | twirl nélkül: P0 / P2 / érvényes (%) | ΔP0 | ΔP2 | ΔP3 | Δérvényes |
|---|---|---|---|---|---|
| mind (T1,T2,ZZ,CZ,G1,SX) | 10.3 / 12.6 / 35.9 | +0.15 | +4.34 | +0.59 | -8.42 |
| csak T1 | 6.4 / 5.4 / 61.6 | -0.75 | +3.28 | +0.19 | -6.94 |
| csak 1q-kapuhiba | 2.9 / 4.5 / 73.2 | +0.58 | +0.99 | +0.09 | -4.72 |
| csak SX-túlforgatás | 2.4 / 3.1 / 80.5 | +1.05 | +1.28 | +0.05 | -6.51 |
| mind − T1 | 6.7 / 10.7 / 47.9 | +1.36 | +2.15 | +0.25 | -7.61 |

**Pauli-twirl, explicit külön impulzusok (~+800 x), KM r = 3 (M1)**

| csatornakészlet | twirl nélkül: P0 / P2 / érvényes (%) | ΔP0 | ΔP2 | ΔP3 | Δérvényes |
|---|---|---|---|---|---|
| mind (T1,T2,ZZ,CZ,G1,SX) | 10.3 / 12.6 / 35.9 | +2.40 | +6.71 | +1.00 | -15.19 |
| csak T1 | 6.4 / 5.4 / 61.6 | -0.26 | +3.91 | +0.26 | -9.77 |
| csak ZZ | 1.7 / 2.3 / 84.9 | +0.11 | +0.30 | +0.00 | -1.43 |
| csak 1q-kapuhiba | 2.9 / 4.5 / 73.2 | +1.07 | +1.81 | +0.17 | -8.60 |
| csak SX-túlforgatás | 2.4 / 3.1 / 80.5 | +4.28 | +3.86 | +0.20 | -21.02 |
| mind − T1 | 6.7 / 10.7 / 47.9 | +3.98 | +4.76 | +0.56 | -17.15 |
| mind − SX-túlf. | 9.9 / 12.1 / 37.7 | +0.32 | +4.84 | +0.66 | -10.08 |

**Csak-Z twirl, KM r = 3 (M1)**

| csatornakészlet | twirl nélkül: P0 / P2 / érvényes (%) | ΔP0 | ΔP2 | ΔP3 | Δérvényes |
|---|---|---|---|---|---|
| mind (T1,T2,ZZ,CZ,G1,SX) | 10.3 / 12.6 / 35.9 | +0.00 | +0.00 | +0.00 | +0.00 |

**Összevont Pauli-twirl, M0 (ZZ = 33 kHz), KM r = 3**: a Pauli-kovariáns csatornák (T2, CZ-depol.) itt is pontosan 0-t adnak; a ZZ-sor mutatja, mekkora szerepe lenne a ZZ-nek, ha 33 kHz lenne (ΔP2 +1,37, Δérv. −4,41).

| csatornakészlet | twirl nélkül: P0 / P2 / érvényes (%) | ΔP0 | ΔP2 | ΔP3 | Δérvényes |
|---|---|---|---|---|---|
| mind (T1,T2,ZZ,CZ,G1,SX) | 10.9 / 13.1 / 33.9 | -1.78 | +3.05 | +0.35 | -2.88 |
| csak T1 | 6.4 / 5.4 / 61.6 | -1.42 | +2.48 | +0.12 | -3.15 |
| csak T2/Tφ | 2.6 / 4.1 / 75.6 | +0.00 | -0.00 | +0.00 | -0.00 |
| csak ZZ | 2.7 / 3.4 / 78.0 | -0.07 | +1.37 | +0.03 | -4.41 |
| csak CZ-depol. | 4.3 / 6.5 / 65.9 | -0.00 | +0.00 | +0.00 | -0.00 |
| csak 1q-kapuhiba | 2.9 / 4.5 / 73.2 | +0.05 | +0.08 | +0.00 | -0.31 |
| csak SX-túlforgatás | 2.4 / 3.1 / 80.5 | -0.32 | -0.13 | -0.00 | +1.38 |
| mind − T1 | 7.3 / 11.3 / 44.9 | -0.45 | +1.11 | +0.09 | -1.73 |
| mind − ZZ | 10.3 / 12.6 / 36.0 | -1.52 | +2.09 | +0.23 | -1.46 |
| mind − SX-túlf. | 10.5 / 12.8 / 35.2 | -1.43 | +3.06 | +0.32 | -3.53 |
| mind − 1q-hiba | 10.2 / 11.6 / 38.6 | -1.86 | +3.16 | +0.31 | -3.18 |

**A külön impulzus-hányad (f) pásztázása** (1013-as példány, 3 randomizáció; pont) — az egyetlen, a twirl-adatra illesztett interpretációs paraméter. Mért: W +0,13 / +0,62 / −2,70; γ = 0 +0,19 / +1,82 / −7,23; KM r = 1 −0,35 / +4,23 / −10,61; KM r = 3 −1,24 / +6,13 / −11,25.

| modell | a külön impulzus-hányad f | W ΔP0/ΔP2/Δérv. | γ=0 | KM r=1 | KM r=3 |
|---|---|---|---|---|---|
| M0 (ZZ 33 kHz) | 10% | −0,06 / +0,30 / −0,80 | −0,18 / +0,48 / −1,02 | −0,37 / +2,21 / −5,03 | −1,38 / +3,64 / −4,54 |
| M0 (ZZ 33 kHz) | 25% | +0,00 / +0,34 / −1,10 | −0,09 / +0,60 / −1,78 | +0,16 / +3,03 / −8,46 | −0,87 / +4,59 / −7,01 |
| M0 (ZZ 33 kHz) | 40% | +0,10 / +0,43 / −1,72 | +0,03 / +0,83 / −3,01 | +0,36 / +3,38 / −9,73 | −0,26 / +5,41 / −9,30 |
| M0 (ZZ 33 kHz) | 60% | +0,18 / +0,55 / −2,31 | +0,13 / +1,01 / −3,92 | +0,65 / +4,26 / −12,46 | +0,67 / +6,48 / −12,23 |
| M1 (ZZ 9 kHz) | 25% | −0,02 / +0,31 / −0,94 | −0,15 / +0,59 / −1,58 | −0,26 / +2,11 / −5,04 | −0,93 / +3,37 / −4,90 |
| M1 (ZZ 9 kHz) | 50% | +0,13 / +0,45 / −1,84 | +0,01 / +0,88 / −3,12 | +0,11 / +2,72 / −7,47 | +0,23 / +4,51 / −8,79 |
| M1 (ZZ 9 kHz) | 75% | +0,23 / +0,58 / −2,58 | +0,14 / +1,15 / −4,47 | +0,44 / +3,40 / −9,98 | +1,51 / +6,00 / −13,02 |

**ZZ-söprés (összevont Pauli-twirl, KM r = 3, 3. futás kalibrációja, M1 többi paramétere).** Ellenőrzés: a ZZ növelésével a twirl-ΔP2 felfelé húzható-e a twirl nélküli adat romlása nélkül? Nem: a ΔP2 csak kb. 80 kHz-nél érné el a mért +6,1-et, de akkor a twirl nélküli érvényes arány ≈ 25% (a mért 37,6% helyett), tehát a ZZ-növelés a twirl nélküli adatot rontaná; a fejezet elején a 33 kHz-es M0 ugyanezért bukott az 5. futáson.

| ZZ (kHz) | twirl nélkül érvényes % | P0 % | P2 % | ΔP0 | ΔP2 | Δérv. |
|---|---|---|---|---|---|---|
| 0 | 35,5 | 10,4 | 12,8 | −1,67 | +2,00 | −0,99 |
| 33 | 33,6 | 10,9 | 13,2 | −2,08 | +3,11 | −2,39 |
| 66 | 27,9 | 12,1 | 15,1 | −2,51 | +5,20 | −5,24 |
| 100 | 21,1 | 13,3 | 18,0 | −2,46 | +6,95 | −6,93 |
| 150 | 13,1 | 13,7 | 22,9 | −1,28 | +7,02 | −5,53 |

**Mértéktrükk** (regiszterenként, rétegenként közös véletlen Rz(φ) mind a 3 qubitre; jelölt KM r = 3, 432 CZ, 1013-as példány, M1 + a megnövelt koherens hibák). Az Rz^{⊗3} az egy-gerjesztéses szektoron globális fázis, ezért csak a koherens hibák (ZZ, SX) átlagolódnak.

| beállítás | referencia: érvényes % / P2 % | mértéktrükk (3 randomizáció): érvényes % / P2 % |
|---|---|---|
| fitted | 28,7 / 13,0 | 28,0 / 13,3 |
| ZZ100+SX3% | 6,4 / 25,3 | 7,1 / 27,1 |
| ZZ100 only | 9,5 / 19,5 | 19,9 / 21,2 |

### 2.1 Ítélet a mechanizmusokról

1. **T1-szimmetrizálás: a ΔP0 fő oka, a ΔP2 kb. harmada–fele.** Összevont twirlben a T1 egyedül ΔP0 = −1,42, ΔP2 = +2,48, és T1 nélkül a twirl-eltolódás eltűnik (ΔP2 +0,07). Az 1. hullám becslése (≤ +1,4 … +4,1) azért maradt alatta, mert a Paulik összevont fordításban a **teljes üresjáratot** a megfordított keretben töltik (a keret az következő 1q-kapuig él), nem csak a CZ-ablakot (28%), és a hatékony T1 a modellben kb. fele a kalibráltnak (s_T1 = 0.53).
2. **A maradék (ΔP2 ≈ +3,9, Δérv. ≈ −9,7) a modellben a twirl saját 1q-impulzusaitól jön**, nem CZ-hibától: az explicit megvalósításban a hét csatorna közül az SX-túlforgatás, az 1q-hiba és a T1 (az impulzusokkal 15,9 → 20,9 µs-ra nőtt áramkörben) adja, a CZ-depolarizáció (Pauli-kovariáns) és a ZZ nem. Ez az 1. hullám (c) hipotézisét (a twirl 1q-kapuinak hibája) támogatja, a (d) |11⟩-hipotézist nem.
3. **Nem tisztázott:** a ΔP0 előjele. A mért −1,24 az összevont modell felé mutat (−1,58), a ΔP2/Δérv. az explicit felé. Egy valódi Runtime-twirl valószínűleg részben olvaszt (az M1 keverék-pásztázásban f = 25/50/75%-nál KM r = 3-on ΔP2 = +3,4/+4,5/+6,0, Δérv. = −4,9/−8,8/−13,0, ΔP0 = −0,9/+0,2/+1,5; a mért ΔP2-höz f ≳ 75–100% kell, ami a ΔP0-t pozitívba viszi). **Jóslat a 3. hullámra** (ellenőrizhető): a kliensoldali összevont twirl kb. a ΔP2 = +2,2 pontot adja (nem a mért 6,1-et), az explicit-impulzusos kb. +6,7-et; ha a hardver az összevonttal is +6 körül mér, a modell a 0 → 1 többlet forrására nem fedett mechanizmust jelez.
4. **A csak-Z twirl a modellben azonos a twirl nélkülivel** (minden csatornakészletre pontosan). Ha a hardveren a Z-twirl eltér a twirl nélkülitől, akkor a hatás nem Z-kovariáns (pl. koherens XY-hiba, TLS, nem Pauli-kovariáns zaj), vagyis a hét csatornán kívüli.
5. **A mértéktrükk:** nem javít: az illesztett ZZ/SX mellett a különbség (érvényes -0,6 pont) a zajszinten belül van, még ZZ = 100 kHz + SX 3% mellett is csak 0,7 pont (3 randomizáció, 1 példány); a koherens hibák tehát az illesztett nagyságnál nem dominálnak.

## 3. A várakozás helye (KM r = 3) és az 5. futás újraszimulálása

**Jelölt áramkör.** A logikai KM r = 3 áramkör a keverő első élpárja után kettéosztva, jelölőkkel (placeholder `delay`-ek) a W | C1, M1 | C2, M2 | C3 határokon, a keverők közepén H-szendviccsel (az összes qubit X-bázisban vár) és a végén; helyi fordítás a project gyűrű-targetjén, 40 mag közül a legkevesebb CZ-jű (432 CZ, ref. időtartam 22,3 µs; a jelölők/barrierek +39 CZ-t és +6 µs-ot adnak az 393 CZ-s alaphoz képest). **A három változatban a kapuk azonosak**, csak a placeholder-hosszok különböznek (összes várakozás mindenütt 13,63 µs = a stretch2-é: a végén 1 × 13,63; rétegek között 3 × 4,54; forgatott bázisban 3 × 4,54 a keverők közepén). Az adatok: 1013-as példány, twirl nélkül (a „twirllel” sor lent).

**Érvényes arány % (zárójelben a Δp_reg/µs·10⁻³ a várakozás nélküli referenciához):**

| csatornakészlet | ref (nincs várakozás) | végén | rétegek között (számítási bázis) | forgatott bázisban |
|---|---|---|---|---|
| mind (T1,T2,ZZ,CZ,G1,SX) | 28.7 | 22.3 (1.7) | 21.6 (1.9) | 13.4 (5.3) |
| csak T1 | 52.3 | 37.7 (2.1) | 36.9 (2.2) | 41.6 (1.5) |
| csak T2/Tφ | 74.7 | 74.7 (0.0) | 74.7 (-0.0) | 60.6 (1.3) |
| csak ZZ | 82.4 | 82.4 (0.0) | 82.2 (0.0) | 30.3 (6.3) |
| mind − ZZ | 28.3 | 21.9 (1.7) | 21.4 (1.9) | 20.1 (2.3) |

Teljes tábla (érvényes, P0, P2, utószűrt P(opt), p_reg):

| csatornakészlet | változat | érvényes % | P0 % | P2 % | utószűrt P(opt) % | p_reg | Δp_reg/µs (a ref-hez) |
|---|---|---|---|---|---|---|---|
| mind (T1,T2,ZZ,CZ,G1,SX) | ref | 28.7 | 14.2 | 13.0 | 13.0 | 0.107 |  |
| mind (T1,T2,ZZ,CZ,G1,SX) | end | 22.3 | 20.4 | 11.1 | 12.4 | 0.131 | 0.0017 |
| mind (T1,T2,ZZ,CZ,G1,SX) | layer | 21.6 | 20.2 | 11.7 | 10.0 | 0.133 | 0.0019 |
| mind (T1,T2,ZZ,CZ,G1,SX) | rot | 13.4 | 19.1 | 19.7 | 9.7 | 0.180 | 0.0053 |
| csak T1 | ref | 52.3 | 10.6 | 4.7 | 17.0 | 0.055 |  |
| csak T1 | end | 37.7 | 17.8 | 4.1 | 16.8 | 0.083 | 0.0021 |
| csak T1 | layer | 36.9 | 18.0 | 4.3 | 16.4 | 0.085 | 0.0022 |
| csak T1 | rot | 41.6 | 11.8 | 8.0 | 15.3 | 0.074 | 0.0015 |
| csak T2/Tφ | ref | 74.7 | 3.5 | 3.5 | 16.9 | 0.024 |  |
| csak T2/Tφ | end | 74.7 | 3.5 | 3.5 | 16.9 | 0.024 | 0.0000 |
| csak T2/Tφ | layer | 74.7 | 3.5 | 3.5 | 15.6 | 0.024 | -0.0000 |
| csak T2/Tφ | rot | 60.6 | 4.9 | 6.7 | 16.8 | 0.042 | 0.0013 |
| csak ZZ | ref | 82.4 | 2.7 | 2.0 | 17.4 | 0.016 |  |
| csak ZZ | end | 82.4 | 2.7 | 2.0 | 17.4 | 0.016 | 0.0000 |
| csak ZZ | layer | 82.2 | 2.6 | 2.2 | 15.3 | 0.016 | 0.0000 |
| csak ZZ | rot | 30.3 | 16.7 | 11.5 | 15.3 | 0.102 | 0.0063 |
| mind − ZZ | ref | 28.3 | 14.5 | 12.9 | 13.8 | 0.109 |  |
| mind − ZZ | end | 21.9 | 20.7 | 11.1 | 13.1 | 0.132 | 0.0017 |
| mind − ZZ | layer | 21.4 | 20.4 | 11.7 | 11.9 | 0.134 | 0.0019 |
| mind − ZZ | rot | 20.1 | 15.5 | 17.0 | 11.7 | 0.140 | 0.0023 |

* **Igen, a 2,5–3-szoros „működő > tiszta” arányt és a 2-es súlyú többletet egyetlen kombináció adja ki: a forgatott bázisú várakozás a ZZ + T2/Tφ csatornákkal.** 5,3·10⁻³/µs a számítási bázisú 1,7–1,9·10⁻³-hoz képest (3,1×; ZZ nélkül csak 1,4×). A tiszta W-várakozás meredeksége 2,3·10⁻³: **számítási bázisban a működő áramkör várakozása nem rosszabb a tisztánál**, a hiba a forgatott bázis (és a mért stretch véletlen bázisai) miatt van.
* Csatornánként (forgatott bázis): csak ZZ **6,3·10⁻³**, csak T2/Tφ 1,3·10⁻³, csak T1 1,5·10⁻³ (a T1 forgatott bázisban kevésbé árt, mint a végén); ZZ nélkül a forgatott bázis a többi változathoz közelít (érvényes 20,1% vs 21,9% a végén). A 2-es súlyú többlet (P2 13,0 → 19,7%) szintén forgatott bázisú és ZZ-eredetű (csak ZZ: 2,0 → 11,5%); a számítási bázisú várakozás a 0-s súlyt növeli (P0 14,2 → 20,4%), a 2-es súlyt nem.
* Twirllel a sorrend ugyanez (pl. mind: ref 26,5, vég 21,3, réteg 20,6, forgatott 10,4%).

**Az 5. futás (`results_hw4`, a feladat „4. futás”) `stretch` és `widle` áramköreinek újraszimulálása, a mérttel összevetve** (érvényes arány %; a meredekségek p_reg/µs-ban; „arány” = aktív / tiszta)

M1 (a ZZ itt illesztett, a többi mintán kívüli):


| csatornakészlet | W | W+8 µs | W+16 µs | W+32 µs | W+48 µs | KM r=3 | stretch2 | stretch3 | p_reg-meredekség: tiszta (W→W+48) | aktív (S2→S3) | arány |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **mért** | 77.4 | 55.9 | 46.4 | 33.6 | 24.9 | 38.6 | 17.4 | 7.7 | 0.00206 | 0.00632 | 3.1 |
| mind (T1,T2,ZZ,CZ,G1,SX) | 78.2 | 63.4 | 51.4 | 33.9 | 22.5 | 35.6 | 17.4 | 6.8 | 0.00227 | 0.00742 | 3.3 |
| mind − T1 | 80.4 | 80.4 | 80.4 | 80.4 | 80.4 | 47.4 | 28.2 | 9.4 | 0.00000 | 0.00790 | – |
| mind − T2 | 78.9 | 64.0 | 51.9 | 34.2 | 22.6 | 39.5 | 21.0 | 7.9 | 0.00228 | 0.00740 | 3.2 |
| mind − ZZ | 78.2 | 63.4 | 51.4 | 33.9 | 22.5 | 35.7 | 23.6 | 16.6 | 0.00227 | 0.00246 | 1.1 |
| T1+T2 | 81.8 | 66.2 | 53.6 | 35.2 | 23.2 | 54.3 | 34.4 | 23.1 | 0.00229 | 0.00264 | 1.2 |

M0 (mintán kívüli; a ZZ = 33 kHz túlbecsüli a károsodást):


| csatornakészlet | W | W+8 µs | W+16 µs | W+32 µs | W+48 µs | KM r=3 | stretch2 | stretch3 | p_reg-meredekség: tiszta (W→W+48) | aktív (S2→S3) | arány |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **mért** | 77.4 | 55.9 | 46.4 | 33.6 | 24.9 | 38.6 | 17.4 | 7.7 | 0.00206 | 0.00632 | 3.1 |
| mind (T1,T2,ZZ,CZ,G1,SX) | 78.1 | 63.3 | 51.4 | 33.9 | 22.4 | 33.6 | 2.9 | 2.6 | 0.00227 | 0.00228 | 1.0 |
| mind − T1 | 80.2 | 80.2 | 80.2 | 80.2 | 80.2 | 44.4 | 2.7 | 2.3 | 0.00000 | 0.00321 | – |
| mind − ZZ | 78.2 | 63.4 | 51.4 | 33.9 | 22.5 | 35.7 | 23.6 | 16.6 | 0.00227 | 0.00246 | 1.1 |
| T1+T2 | 81.8 | 66.2 | 53.6 | 35.2 | 23.2 | 54.3 | 34.4 | 23.1 | 0.00229 | 0.00264 | 1.2 |

A stretch w0/w2-ben is egyezik M1-gyel (stretch2 P0/P2 15,4/19,1% a mért 15,4/19,6%-kal szemben), azaz a mért P2 > P0 jelleg is a ZZ-ből jön; a W + várakozás P2-t alig növel (mért 2,4%, szim 2,2%).

## 4. DD-változatok

**Mért (3. futás, twirllel, Runtime-DD, KM r = 3):**

| 3. futás (twirlinges) | KM r=3 érvényes | P0 | P2 | γ=0 r=1 érvényes | csak W érvényes |
|---|---|---|---|---|---|
| DD nélkül (A1) | 26.4 | 9.9 | 18.8 | 65.1 | 74.5 |
| XpXm | 23.1 | 10.7 | 19.8 | 58.5 | 74.0 |
| XY4 | 27.1 | 9.9 | 18.4 | 64.7 | 74.0 |

**Szimulált (M1, a 3. futás J1-jének kalibrációja és SPAM-ja, mert a mért DD-karok ott futottak; KM r = 3; 393 CZ; 1013, 1016 példány; „pauli” = összevont twirl 2 randomizációval)**

| DD | csatornakészlet / ZZ | twirl | érvényes % | P0 % | P2 % | utószűrt P(opt) % | impulzusszám (r=3) |
|---|---|---|---|---|---|---|---|
| noDD | all | none | 35.9 | 10.3 | 12.6 | 12.7 | 0 |
| noDD | all | pauli | 34.4 | 8.8 | 14.8 | 12.0 | 0 |
| noDD | all-ZZ | none | 36.0 | 10.3 | 12.6 | 12.6 | 0 |
| noDD | all@zz25 | none | 34.9 | 10.6 | 12.9 | 12.6 | 0 |
| noDD | all@zz50 | none | 31.2 | 11.5 | 13.9 | 11.8 | 0 |
| XpXm | all | none | 33.3 | 9.4 | 14.7 | 12.4 | 252 |
| XpXm | all | pauli | 33.2 | 8.9 | 15.3 | 12.5 | 247 |
| XpXm | all-ZZ | none | 33.4 | 9.4 | 14.7 | 12.5 | 252 |
| XpXm | all@zz25 | none | 33.1 | 9.5 | 14.8 | 12.3 | 252 |
| XpXm | all@zz50 | none | 32.2 | 9.7 | 15.0 | 12.0 | 252 |
| XY4 | all | none | 33.0 | 9.6 | 14.8 | 12.4 | 404 |
| XY4 | all | pauli | 32.7 | 9.0 | 15.4 | 12.4 | 406 |
| XY4 | all@zz25 | none | 32.8 | 9.6 | 14.8 | 12.2 | 404 |
| XY4 | all@zz50 | none | 32.3 | 9.7 | 14.9 | 12.0 | 404 |
| XY4s | all | none | 32.9 | 9.6 | 14.8 | 12.5 | 404 |
| XY4s | all | pauli | 32.7 | 9.0 | 15.4 | 12.5 | 406 |
| XY4s | all@zz25 | none | 32.8 | 9.6 | 14.8 | 12.6 | 404 |
| XY4s | all@zz50 | none | 32.2 | 9.7 | 15.0 | 12.6 | 404 |

* A modellben **mindkét DD ront** (2,6 pont XpXm, 3,0 pont XY4 érvényes arányban a DD nélküli 35,9%-hoz képest): az extra x-impulzusok hibája (1q-depolarizáció, SX-túlforgatás, T1 a 32 ns alatt; 252/404 impulzus) meghaladja azt, amit a ZZ-/defázis-kioltás nyer, mert a ZZ csak 9 kHz (0,057 rad/µs), a T2/Tφ pedig számítási bázisban ártalmatlan. **XpXm és XY4 között a modell nem tesz különbséget** (33,3 vs 33,0%): a mért „XpXm rontott (−3,3 pont), XY4 semleges (+0,7)” különbséget nem adja ki, az XpXm-es ront jellegét viszont igen. A mért XpXm-ront okát tehát nem a hét csatorna adja (a Runtime-DD tényleges beszúrási szabálya, minimális rése és impulzusalakja ismeretlen).
* **A ZZ-csatorna szerepe és az eltolt XY4.** A ZZ-érzékenység: DD nélkül az érvényes arány ZZ = 9 / 25 / 50 kHz-nél 35,9 / 34,9 / 31,2%, XY4-gyel 33,0 / 32,8 / 32,3%: az XY4 a ZZ-kárt (DD nélkül 9 → 50 kHz-en −4,7 pont) −0,6 pontra csökkenti, a megtérülési ZZ kb. 40 kHz (efölött a DD nyer). A **szinkron és az eltolt (staggered) XY4 között a modell nem lát különbséget** (33,0 vs 32,9%; 25 kHz-en 32,8 vs 32,8%; 50 kHz-en 32,3 vs 32,2%; a különbség ≤ 0,1 pont, a mintavételi zaj alatt): az eltolás a ZZ-nek csak a kétqubites (ZZ) részét oltaná ki, a másodrendű hatás a rövid (≲ 2 µs) résekben ≲ 0,1 rad. **Ítélet:** a ZZ-csatornával az eltolt XY4 nem várható jobbnak a szinkronnál (és a mért ZZ ≈ 9 kHz mellett a DD nélküli kar a legjobb); az eltolt XY4 előnye csak jóval 50 kHz fölötti ZZ-nél (vagy hosszabb rések mellett) jelentkezhetne, amit a futások nem vizsgáltak.
* Twirllel (összevont) ugyanaz a sorrend: noDD 34,4, XpXm 33,2, XY4 32,7, XY4s 32,7%.

## 5. Az út-keverő (349 CZ) a 393 CZ-s alap ellen

Az út-keverő a `hullam1/cz_ido/` (a) + (c) változata: út 01-12, a keresett elrendezés (`layout_search_raw.json`, `ut_01_12|default`), az újrahangolt rámpa (dg = 1,55, db = 0,365), 10 mag közül a legkevesebb CZ-jű: **349 CZ, 15,06 µs** (az alap 393 CZ, 15,86 µs a 7. futás ISA-jában). Az ideális P(opt) nem azonos (más unitér): a két szimulált példányon 14,4% az útra, 15,7% az alapra. Kalibráció és SPAM: a 7. futásé, példányok 1013, 1016, twirl nélkül.

| csatornakészlet | változat | CZ | idő µs | érvényes % | P(opt) nyers % | utószűrt P(opt) % | ideális P(opt) % |
|---|---|---|---|---|---|---|---|
| mind (T1,T2,ZZ,CZ,G1,SX) | alap, 393 CZ | 393 | 15.86 | 38.2 | 4.98 | 13.1 | 15.7 |
| mind (T1,T2,ZZ,CZ,G1,SX) | út-keverő, 349 CZ | 349 | 15.06 | 40.3 | 4.57 | 11.3 | 14.4 |
| mind − ZZ | alap, 393 CZ | 393 | 15.86 | 38.3 | 4.95 | 13.0 | 15.7 |
| mind − ZZ | út-keverő, 349 CZ | 349 | 15.06 | 41.0 | 4.74 | 11.6 | 14.4 |
| mind − T1 | alap, 393 CZ | 393 | 15.86 | 51.6 | 7.28 | 14.1 | 15.7 |
| mind − T1 | út-keverő, 349 CZ | 349 | 15.06 | 53.7 | 6.53 | 12.2 | 14.4 |
| mind − T2 | alap, 393 CZ | 393 | 15.86 | 42.2 | 5.74 | 13.6 | 15.7 |
| mind − T2 | út-keverő, 349 CZ | 349 | 15.06 | 44.1 | 5.21 | 11.8 | 14.4 |

**Jóslat a modell legjobb csatornakészletével (M1, mind):** alap: érvényes **38,2%**, utószűrt P(opt) **13,1%**, nyers P(opt) **4,98%**; út-keverő: érvényes **40,3%**, utószűrt **11,3%**, nyers **4,57%**. Az út-keverő tehát +2,1 pont érvényes arányt nyer (−44 CZ, −0,8 µs), de az ideális P(opt) esése miatt a nyers P(opt) -0,41 pontot **veszít**: a 6,25%-os alapvonalhoz egyik sem ér fel. Az 1. hullám becslései (csak-CZ M1: +4,9 pont; időarányos M2/M3: +1,3…+1,9) közül a modell az időarányosak tetején van: a nyereség a csatornakészlettől alig függ (T1 nélkül +2,0, ZZ nélkül +2,7, T2 nélkül +1,9 pont). A CZ-szám és az idő hatását ez a modell nem tudja szétválasztani (mindkettő a csatornák közös szorzata), az út-keverős kar QPU-n 10 példányon × 2048 lövésen a két kar különbségét kb. ±0,5 pont (1σ) mintavételi zajjal méri (a várt nyereség ≈ 2 pont).

## 6. Mintán kívüli ellenőrzés

Az M0 (3–4. futás) az 5–7. futás kalibrációjával/SPAM-jával, ugyanazokra a példányokra, mint a mért (nyers counts, readout-korrekció nélkül; P(opt) = az utószűrt, a mért is). Nincs hangolva rajta semmi.

**M0 (mintán kívüli):**

| csoport | példány | érvényes sim / mért | P0 sim / mért | P2 sim / mért | utószűrt P(opt) sim / mért |
|---|---|---|---|---|---|
| run5|W | 1 | 78.1 / 77.0 | 3.5 / 3.9 | 2.6 / 2.7 | 1.2 / 1.1 |
| run5|R3 | 3 | 33.7 / 38.5 | 11.4 / 11.4 | 12.7 / 11.4 | 12.3 / 13.2 |
| run5|R6 | 1 | 14.2 / 20.6 | 16.5 / 15.7 | 20.7 / 18.0 | 12.1 / 20.7 |
| run5|R8 | 1 | 8.2 / 12.1 | 18.3 / 18.6 | 25.0 / 21.9 | 10.3 / 16.2 |
| run5|S2 | 2 | 2.9 / 18.8 | 17.3 / 15.0 | 33.7 / 19.2 | 1.6 / 8.3 |
| run5|S3 | 2 | 2.6 / 8.5 | 14.4 / 16.9 | 35.2 / 25.6 | 1.1 / 2.4 |
| run5|WD8 | 1 | 63.3 / 55.8 | 8.4 / 10.9 | 2.4 / 2.7 | – |
| run5|WD16 | 1 | 51.4 / 45.5 | 13.1 / 15.3 | 2.2 / 2.6 | – |
| run5|WD32 | 1 | 33.9 / 32.9 | 21.8 / 21.7 | 1.9 / 2.4 | – |
| run5|WD48 | 1 | 22.4 / 23.8 | 29.5 / 27.5 | 1.7 / 2.5 | – |
| run6|R3 | 4 | 38.3 / 38.1 | 10.9 / 10.9 | 11.0 / 12.6 | 10.9 / 14.5 |
| run6|W | 1 | 81.8 / 75.9 | 2.7 / 4.1 | 2.2 / 3.1 | 1.2 / 1.5 |
| run7|R3 | 4 | 34.5 / 35.1 | 10.7 / 11.4 | 13.0 / 13.5 | 12.0 / 9.4 |

**M1 (az 5. futás stretch/R3-ra illesztett ZZ; a 6–7. futás R3 mintán kívüli):**

| csoport | példány | érvényes sim / mért | P0 sim / mért | P2 sim / mért | utószűrt P(opt) sim / mért |
|---|---|---|---|---|---|
| run5|W | 1 | 78.2 / 77.0 | 3.5 / 3.9 | 2.5 / 2.7 | 1.2 / 1.1 |
| run5|R3 | 3 | 35.5 / 38.5 | 10.9 / 11.4 | 12.3 / 11.4 | 12.0 / 13.2 |
| run5|S2 | 2 | 17.4 / 18.8 | 15.4 / 15.0 | 19.1 / 19.2 | 10.9 / 8.3 |
| run5|S3 | 2 | 6.8 / 8.5 | 18.6 / 16.9 | 26.6 / 25.6 | 5.7 / 2.4 |
| run5|WD16 | 1 | 51.4 / 45.5 | 13.1 / 15.3 | 2.2 / 2.6 | – |
| run6|R3 | 4 | 39.7 / 38.1 | 10.7 / 10.9 | 10.5 / 12.6 | 12.9 / 14.5 |
| run7|R3 | 4 | 38.0 / 35.1 | 10.1 / 11.4 | 11.9 / 13.5 | 10.3 / 9.4 |

**Pontosság (szim − mért, M0, KM r = 3 csoportok az 5., 6., 7. futáson):** érvényes arány: átlag −1,8, RMS 2,8 pont; P0: RMS 0,4; P2: RMS 1,2; utószűrt P(opt): RMS 2,6 pont (csoportonként 3–4 példány, ezért a mért P(opt) maga is ±1,5–2 pont). Minden csoport (W, R3, R6, R8, W + várakozás, mindhárom futás): érvényes RMS 4,0 pont (R6/R8: −6,4/−3,9, a hibakorreláció hiánya). Az M0 stretch-hibája (stretch2: 2,9 vs 18,8%) a ZZ-skálán múlik. M1-re, az 5. futás stretch-ére nincs mintán kívüli adat; a 6–7. futás R3: érvényes 1,5 / 2,9 pont.

## 7. Jóslattábla a 3. hullám Q1-típusú jobjára (`predictions_q1.json`)

Modell: M1, a 7. futás kalibrációja és SPAM-ja; példányok 1013, 1016, 1019 (a várakozási karokon 1013, 1016); 3 × 2048 lövés/kar feltételezve. A sáv 95%-os: jóslat ± 1,96·√(modell² + ZZ-burkoló² + twirl-megvalósítás² + randomizáció² + lövészaj²); a modell-tag az M0 5–7. futásra vonatkozó mintán kívüli RMS-e (KM r = 3: érvényes 2,8, P0 0,4, P2 1,2, P(opt) 2,6 pont), a twirl/DD/út karokon 1,5×, a „rot” karon 1,5× az M1 stretch-maradékából; a ZZ-burkoló a 6/12 kHz-es újraszimulálás. **A hash a fájl végső bájtjaira számolt; ha a terv változik, új hash kell.**

| kar | CZ | idő µs | érvényes arány % [sáv] | 0-s súly % [sáv] | 2-es súly % [sáv] | utószűrt P(opt) % [sáv] | nyers P(opt) % |
|---|---|---|---|---|---|---|---|
| twirl|none | 393 | 15.9 | 38.0 [32.3; 43.6] | 10.3 [9.3; 11.2] | 11.7 [9.2; 14.2] | 12.5 [6.9; 18.1] | 4.7 |
| twirl|pauli_merged | 393 | 15.9 | 36.1 [27.7; 44.4] | 8.5 [7.3; 9.8] | 14.2 [10.6; 17.9] | 11.9 [4.0; 19.7] | 4.3 |
| twirl|pauli_explicit | 393 | 20.9 | 21.2 [12.7; 29.7] | 12.8 [11.2; 14.3] | 19.0 [15.3; 22.8] | 9.9 [1.8; 18.1] | 2.1 |
| twirl|pauli_runtimelike50 | 393 | 18.6 | 28.6 [17.5; 39.7] | 10.3 [7.9; 12.8] | 16.6 [12.2; 20.9] | 10.8 [2.9; 18.7] | 3.1 |
| twirl|pauli_merged+meas | 393 | 15.9 | 35.7 [27.3; 44.0] | 8.0 [6.8; 9.3] | 14.9 [11.2; 18.5] | 11.9 [4.0; 19.7] | 4.2 |
| twirl|z_only | 393 | 15.9 | 38.0 [32.3; 43.6] | 10.3 [9.3; 11.2] | 11.7 [9.3; 14.2] | 12.5 [7.1; 17.9] | 4.7 |
| wait|ref | 432 | 22.3 | 31.3 [25.7; 37.0] | 13.4 [12.4; 14.4] | 12.2 [9.7; 14.7] | 12.3 [6.4; 18.2] | 3.9 |
| wait|end | 432 | 35.9 | 23.2 [16.0; 30.4] | 20.5 [17.3; 23.7] | 10.4 [9.0; 11.7] | 12.0 [5.3; 18.8] | 2.8 |
| wait|layer | 432 | 35.9 | 23.2 [15.9; 30.4] | 19.8 [16.6; 23.0] | 11.0 [9.6; 12.4] | 9.7 [3.6; 15.9] | 2.3 |
| wait|rot | 432 | 35.9 | 14.8 [3.1; 26.5] | 18.1 [12.7; 23.6] | 19.2 [16.3; 22.2] | 9.0 [0.0; 18.3] | 1.3 |
| dd|XpXm | 393 | 15.9 | 35.1 [26.8; 43.5] | 9.3 [8.0; 10.6] | 13.9 [10.3; 17.6] | 11.9 [3.6; 20.2] | 4.2 |
| dd|XY4 | 393 | 15.9 | 34.8 [26.4; 43.1] | 9.4 [8.2; 10.7] | 14.0 [10.3; 17.6] | 11.9 [3.7; 20.1] | 4.1 |
| dd|XY4s | 393 | 15.9 | 34.8 [26.4; 43.1] | 9.4 [8.1; 10.7] | 14.0 [10.3; 17.6] | 12.0 [3.9; 20.2] | 4.2 |
| path|path349 | 349 | 15.1 | 40.1 [31.8; 48.5] | 9.2 [7.9; 10.5] | 11.8 [8.2; 15.5] | 11.1 [3.2; 18.9] | 4.4 |

SHA-256 (`predictions_q1.sha256`): `94462efeab5916c06f8ee83c1f06d7c7428c914366f72a20bf926c08238514ba  predictions_q1.json`

Karok közti, a modellből várt **kontrasztok** (ellenőrizendők a QPU-n): összevont Pauli-twirl − nincs: ΔP2 = +2,5, Δérv. = −1,9; explicit: ΔP2 = +7,3, Δérv. = −16,7; csak-Z − nincs: 0 (pontosan, a modellben); várakozás a végén / rétegek között / forgatott bázisban a referenciához képest: érvényes −8,1 / −8,2 / −16,5 pont, P2 +7,0 a forgatott bázisban; DD: XpXm / XY4 / eltolt XY4 − DD nélkül: −2,8 / −3,2 / −3,2 pont (a DD-karok érvényes-arány sávja ±8,4 pont, tehát a DD-karok közti különbségek a sávon belül vannak).

## 8. Korlátok és mit hagytam el

* **Randomizációk és példányok.** A twirl-ablációban 2 randomizáció/cella (és 2 példány KM r = 3-on, egy példány a többi áramkörön) szerepel a kért 16–32 helyett; az idő (≈ 3 óra gépidő) miatt. A randomizációk közti szórás kicsi (a `_sd` mezők), de a kis cellák (W, γ = 0) 1 példányon vannak. A csatornakészlet-mátrixot szűkítettem: az M1-ablációban csak a „mind”, a csak T1/ZZ/SX/1q és a mind − T1/ZZ/SX sorok vannak; a teljes 14 soros mátrix az M0-n (ZZ = 33 kHz) futott. Az 5. futás stretch-ének M1-újraszimulálása 5 csatornakészletre, 2 példányra.
* **Az M1 részben az 5. futáson illesztett.** Az „M0 mintán kívüli” állítások az 5–7. futásra változatlanok és a táblázatban szerepelnek; az M1 ZZ-értéke az 5. futás stretch-éből jött, ezért arra nincs mintán kívüli ellenőrzés. A jóslat sávjában a ZZ-bizonytalanság külön szerepel (6/12 kHz).
* **Hiányzó fizika.** Nincs szivárgás |2⟩-be, TLS, drift (a kalibráció a futás ideje), nem szomszéd kapcsolat, rep. delay, kiolvasási áthallás; a ZZ csak üresjárati–üresjárati szomszédok között és egységes erősségű; a kapuhiba-bontás (relaxáció + depolarizáció) közelítés; a mély áramkörök hibakorrelációja (r ≥ 4) hiányzik (érvényes arány −4…−6 pont).
* **A Runtime-twirl/-DD pontos fordítása ismeretlen.** A twirl összevonási arányát (f) és a DD beszúrási szabályát (min. rés, impulzusalak) nem ismerem; ezért szerepelnek a változatok külön karként. A mérés-twirl kar a kiolvasási aszimmetria szimmetrizálásaként (p01 = p10) modellezett, az X impulzus hibája nélkül.
* **A jelölt áramkör (432 CZ, 22,3 µs a 393 CZ / 15,9 µs-hoz képest).** A várakozási kar kontrollja a saját (várakozás nélküli) jelölt változata; abszolút értékeit nem az 5. futás áramkörével kell összevetni.
* **Gauge:** csak 1013-as példányon, 3 randomizáció; az mértéktrükk logikai szinten beszúrt Rz-kkel, újrafordítva (azonos mag, azonos CZ-szám), az ISA-n belüli regiszter-hozzárendelést a fordító követi.
* **A DD a modellben nem közelíti a mért XpXm–XY4 különbséget**; a DD-ítélet a modell szerinti, a hardveres eredmény felülírja.
* A `cache/` mappa (~20 MB) törölhető; az eredmény-JSON-ok önállóak.
