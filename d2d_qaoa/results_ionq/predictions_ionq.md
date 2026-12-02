# Jóslat az IonQ Forte-1 próbára (Open Quantum)

- **Készült:** 2026-11-20 16:00:38 +0100, a futás **előtt**.
- **`predictions_ionq.json` SHA-256:** `9ae131725db2d4cbef8e852ad13bdcf38a05e30f97e1c9e5252d24cb35c6ff41`
- **`export_ionq.py` SHA-256:** `d838496100a6ce0c4dda06adb71676e5062e04ad4501a0e7b9908d9f058de1db`
- **Mintaszám:** 499 áramkörönként. Az IonQ saját felhőjén 500 minta alatt nem kapcsol be az alapértelmezett hibacsökkentés (debiasing); hogy az Open Quantumon keresztül is így van-e, nem igazolt. Ha a beküldő felület kínál ilyen kapcsolót, ki kell kapcsolni, különben a szám a kingstoni nyers értékekkel nem vethető össze. (A szöveg ezen sora 2026-11-20-án, a futás előtt pontosítva; a `predictions_ionq.json` és a hash nem változott.)

## A jóslat

Egyszerű modell: érvényes ≈ (1 − 0,005)^12 · (1 − 0,004)^N_CX. Az IonQ Forte gyártói számaival számolok (kétqubites hiba 0,4%, SPAM 0,5%), N_CX az all-to-all fordítás CX-száma. A nyers P(opt)-ra felső becslés: érvényes × ideális; az alsó érték ennek 0,7-szerese (a kingstonon ennyi volt a mért és a becsült arány).

| Áramkör | CX (all-to-all) | Jósolt érvényes [± mintavételi SE] | Jósolt nyers P(opt) | Ideális P(opt) | Kingston, 3. futás: CZ / érvényes / nyers P(opt) |
|---|---|---|---|---|---|
| w_only_r0_seed1013 | 16 | 88,3% [± 1,4] | 0,76–1,09% | 1,23% | 40 / 78,2% / 1,22% |
| cp_seq_r3_seed1013 | 160 | 49,6% [± 2,2] | 6,37–9,10% | 18,35% | 393 / 38,7% / 6,15% |

## A próba

- **H1 (a fő kérdés):** az IonQ-n a KM r = 3 érvényes aránya nagyobb, mint ugyanennek a példánynak a kingstoni értéke (38,7%, twirling nélkül), legalább 2 együttes mintavételi szórással. Ha igen, a SWAP nélküli, ioncsapdás gép ennél az áramkörnél jobb.
- **A modell pontjóslata:** r = 3-ra 49,6%, csak W-re 88,3%. Az eltérést kiírom, de ítéletet nem mondok rá: a modell egyszerű, a kingstonon 4 ponton belül volt.
- **A 6,25%-os alapvonal:** 499 mintánál a nyers P(opt) mintavételi hibája kb. 1,1 pont, ebből az átlépés csak akkor dönthető el, ha a mért érték kb. 8,5% fölött vagy 4% alatt van.
- **Bitsorrend:** az Open Quantum eredményformátuma gépenként eltér. A sorrendet az ingyenes szimulátoron (ibm:qiskit) futtatott ugyanilyen fájlból döntöm el (`eval_ionq.py --sim`), ott az ideális P(opt) ismert.
