# Hardver és zajfizika: irányok (Fable-ügynök, 2026-11-29)

Ez egy ügynök jelentése, a szülő session menti ide. Saját becsléseket és [nem ellenőrzött] forrásokat tartalmaz.

**Keret:** kb. 250 s − Q1 (30–36 s, `q1/terv_q1_v2.md`) ≈ 210 s. A gördülő ablak csak 12-16…18 körül frissül.

## Irányok

1. **A Q1 bírálata. Beküldés előtt, 0 s.**
   - A H3 a bázisfüggést teszteli, nem a ZZ-t. ZZ nélkül is Δw2(rot−end) ≈ +5,9 pont, ami a +4,4-es küszöb fölött van.
   - A ZZ-re a Δérvényes(rot−end) érzékeny: −1,8 / −4,0 / −8,4 / −12,3 pont 0 / 6 / 9 / 12 kHz-en.
   - A kalibrált ZZ a gyűrű élein 4,0–7,2 kHz (átlag 5,8), az M1 illesztett 9 kHz-e ennél nagyobb.
   - Javaslat: előre rögzített Δérv → effektív ZZ leolvasási tábla, és egy jóslat élenkénti kalibrált ZZ-vel.
   - **Továbbítva az ablációs ügynöknek (H3b).**
2. **|2⟩-szivárgás mint a Runtime-twirl 0 → 1 többletének oka.** [spekuláció]
   - A ΔP0 < 0 és a ΔP2 > 0 előjelét is adhatja.
   - 0 s-os próba a `merged+meas` maszkos karból: P(1|maszk nélkül) + P(1|maszkkal) − (1 + p01 − p10) ≈ L·(2r₂−1). Vak, ha r₂ ≈ ½.
   - Ha a H2 szerint a többlet csak a Runtime-twirlben van: két kis job, Runtime-twirl be/ki, záró X-réteggel és anélkül (kb. 12 s).
   - **Továbbítva (B elemzés).**
3. **Q2:** másik gyűrű (előre rögzített szabállyal közepes rangú a 16-ból), másik nap, M1 újraillesztés nélkül, a saját kalibrációval.
   - Karok: twirl nélkül, összevont twirl, várakozás a végén és forgatott bázisban. Opcionálisan forgatott várakozás + eltolt XY4: a ZZ-t kioltja, a defázist nem.
   - Kb. 10–15 s.
4. **18 qubites nehéz példány.** Szakdolgozat-léptékű.
   - A várható nyers kb. 0,03–0,15%, a 0,27%-os triviális alapvonal alatt. Utószűrve 10 × 4096 lövésen kb. 10–30 találat a kb. 4 ellen.
   - Haszna a zajmodell méretátvitelének próbája.
5. **A one-hot mint hibadetektáló kód: számszerű „nem”.**
   - 2 távolságú kód, jelez, de nem javít. Az R2 a 12,5% alatt.
   - A nehéz családon (T(p) ≥ 1, az optimum elutasít) a javítás-kontroll párt újra kell számolni p = 6-on.
6. **Platformok összevetése:** az IonQ Research Credits. Előbb a meglévő 500 IonQ-lövés w0/w2 súlyszignatúrája a kingstonéval összevetve (0 s).

**Javasolt sorrend:** 1. irány → Q1 → 2. irány 0 s-os olvasata (ha indokolt, kb. 12 s) → Q2 (kb. 12 s) → opcionálisan 18 qubit (kb. 15 s).

**Források** (csak keresési kivonat): arXiv:2108.10927, 1904.09314, 2604.02083, 1704.03081, 2604.14296.
