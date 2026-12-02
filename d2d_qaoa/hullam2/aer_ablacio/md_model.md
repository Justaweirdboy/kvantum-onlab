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
