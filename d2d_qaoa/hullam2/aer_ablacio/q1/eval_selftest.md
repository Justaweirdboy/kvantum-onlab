# eval_q1.py önteszt (modellből mintavételezett countsokon)

Pubok: 175, összes lövés 99328; mintavétel: multinomiális a szimulált (mért-bit) eloszlásból, rögzített seed.

## A) a jóslatot adó countsok
* H1: {"name": "zajpadló-kontroll (csak-Z ~ A/A)", "dw2_pt": -0.03255208333333241, "dvalid_pt": 0.3255208333333315, "rule": "|Δw2|<0,5 pont ÉS |Δérv.|<2,0 pont", "holds": true, "sd_pt": {"w2": 0.2588493843787045, "valid": 0.7144854225804211}}
* H2: {"name": "twirl-mechanizmus: Δw2(merged−none)", "measured_pt": 2.7804904513888897, "sd_pt": 0.3119274570232413, "threshold_pt": 4.307054411955572, "verdict": "modell (impulzus+T1) áll"}
* H3: {"name": "forgatott bázisú várakozás: Δw2(rot−end)", "measured_pt": 8.915201822916668, "sd_pt": 0.31702445598064327, "threshold_pt": 4.435894519475117, "verdict": "bázisfüggő ZZ/T2 mechanizmus áll"}
* H4: {"name": "DD (ismert modellhiba újramérése): Δérv.(XpXm−XY4)", "measured_pt": 0.5208333333333333, "sd_pt": 0.8750623569893959, "threshold_pt": -1.8085135778448773, "verdict": "a mért különbség a Runtime-DD megvalósításából jött"}
* a mért (mintavételezett) kontrasztok a jóslat (a) sávján belül: 98% (88/90), (b) sávon belül: 99%; ez egyetlen mintavétel, a várható ≈ 95%.
* **elvárt kimenet (H1 áll, H2 modell, H3 áll, H4 a Runtime-DD-ből): TELJESÜL**

## B) mindegyik hipotézist megbuktató countsok
(z_only ← explicit-twirl eloszlás; merged ← explicit; rot ← end; XpXm ← XY4 + 12% egyenletes keverék)
* H1: {"name": "zajpadló-kontroll (csak-Z ~ A/A)", "dw2_pt": 7.435438368055554, "dvalid_pt": -17.513020833333336, "rule": "|Δw2|<0,5 pont ÉS |Δérv.|<2,0 pont", "holds": false, "sd_pt": {"w2": 0.2588493843787045, "valid": 0.7144854225804211}}
* H2: {"name": "twirl-mechanizmus: Δw2(merged−none)", "measured_pt": 7.443576388888889, "sd_pt": 0.3119274570232413, "threshold_pt": 4.307054411955572, "verdict": "twirlre jellemző többlet (kliensoldali összevonással is)"}
* H3: {"name": "forgatott bázisú várakozás: Δw2(rot−end)", "measured_pt": 0.1953125, "sd_pt": 0.31702445598064327, "threshold_pt": 4.435894519475117, "verdict": "a bázisfüggő mechanizmus nem áll"}
* H4: {"name": "DD (ismert modellhiba újramérése): Δérv.(XpXm−XY4)", "measured_pt": -3.6946614583333335, "sd_pt": 0.8750623569893959, "threshold_pt": -1.8085135778448773, "verdict": "XpXm-ront jelenség kliensoldali DD-vel is megvan (modell hibás)"}
* **elvárt kimenet (mind a 4 hipotézis megbukik): TELJESÜL**

## C) mérés-twirl maszk
* a manifestben 12 különböző maszk a +meas karon (példa: [975, 1625, 1701]); a szimulált mért bitek a maszkkal fordított (X a mérés előtt) eloszlások.
* twirl|pauli_merged+meas - twirl|pauli_merged, Δw2: maszk visszafordítással +0.48 pont (jóslat +0.82); a maszk figyelmen kívül hagyásával +30.96 pont.
* **TELJESÜL**: a visszafordítás a jóslat közelébe hoz, a nélküle számolt érték nagyon eltér.

## D) szivárgás-elemzés (B)
* szivárgás nélküli countsok: E_cross = -0.09 ± 0.31 pont (modell nulla-szint: -0.07)
* 2%-os, r2 = 1 szivárgással: E_cross = +1.53 ± 0.31 pont; a különbség +1.62 pont (várt +2,00)
* **TELJESÜL**: a becslő a beültetett L·(2r2−1) = 2 pontot SE-n belül visszaadja; a kar-belüli becslés: +1.34 ± 0.37 pont.

## E) H3b-leolvasás és ZZ-modell összevetés (a jóslatot adó countsokon)
* H3b: Δérv. → effektív ZZ 9.2 ± 1.0 kHz, Δw2 → 9.1 ± 0.8 kHz (a szimuláció 9 kHz-cel készült)
* ZZ-modell összevetés: SSE egységes 9 kHz = 2.93e-05, kalibrált = 2.04e-03 -> egységes 9 kHz (M1) (a countsok a 9 kHz-es modellből jönnek, ezért ennek kell nyernie: TELJESÜL)
