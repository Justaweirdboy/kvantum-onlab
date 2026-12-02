# Cikkhű generátor (A) és mélységválasztás gépi korrekcióval (B)

2026-11-30, a 14. futás után. **Terv:** `terv3.md` (`ac94fdfa…`, 16:37, minden A-futás és új M1-sor előtt; `terv3.sha256`). Gépidő nem kellett.

## Eredmények röviden

**B. Egy sekélyebb KM valószínűleg nem érte volna utol a d_r4-et.**
- **A mért értékhez kötve** (d_r4 a gépen 1,17%; a csomag M1-je c_r4-re 1,086%; a tesztkészlet M1-aránya r3/r4 = 1,00, r2/r4 = 0,89): a KM hardver/M1 arányának r = 3-on **1,08**, r = 2-n **1,21** kellene lennie. Eddig minden kar 0,68–0,93 között volt.
- **A tesztkészletes korrekcióban** (15 forgatókönyv) a pontbecslés mindenütt negatív.
- **A középső forgatókönyv** (KM 0,88→0,68 log-lineárisan, büntetőtagos 0,89):

  | KM-kar | Δ a d_r4-hez képest | 95% CI |
  |---|---|---|
  | c r = 2 | −0,17 pont | [−0,36; +0,02] |
  | c r = 3 | −0,16 pont | [−0,36; +0,04] |
  | c r = 4 | −0,24 pont | |

  A sekélyebb KM a különbség kb. harmadát hozná vissza.
- **A legkedvezőbb forgatókönyv** (KM magas, büntetőtagos 0,85): c r = 3, −0,06 pont [−0,26; +0,15].
- **Kiegyenlítéshez a tesztkészleten** a KM hardver/M1 aránya r = 3-on (606 CZ) 0,86–0,94, r = 2-n (393 CZ) 0,96–1,06 kellene legyen.
  - Az r = 2-es érték a 282 CZ-s c8-on mért 0,82–0,91-nél is magasabb.
  - Az r = 3-as átfed vele, de 606 CZ-nél.
  - A gépen mért −0,43 ponthoz kötve még több kellene (lásd fent).
- **Ha a KM többletvesztesége nem a hosszé** (lapos 0,68), a sekélyebb KM még rosszabb: r = 2-n −0,32 pont.
- **Mennyire biztos:** a pontbecslés előjele egyik forgatókönyvben sem fordul meg, a különbség nagysága viszont a feltevéstől függ. A középső és a magas KM-forgatókönyvben az r = 2-es és r = 3-as CI tartalmazza a 0-t.

**A. A cikk generátorával ugyanaz jön ki, és a kombinatorikus magyarázat még erősebb.**
- **D1 elsődleges** (hangolt λ): mindhárom pár KISEBB.

  | pár | ρ | 95% CI | címke |
  |---|---|---|---|
  | 8q | 0,85 | [0,81; 0,90] | nem lényeges |
  | 10q | 0,79 | [0,77; 0,82] | lényeges |
  | 12q | 0,81 | [0,76; 0,86] | nem lényeges |

  A projekt generátorával 0,66 / 0,70 / 0,74 volt.
- **Kombinatorikusan normálva (S1)** mind a három NAGYOBB: 1,14 [1,08; 1,19], 1,06 [1,02; 1,10], 1,44 [1,35; 1,52]. A projekt generátorával 0,88 n. d., 0,94 n. d. és 1,31 volt.
- **λ = 16-tal** (a cikk λ₂-je, leíró) ugyanez: D1 0,87 / 0,78 / 0,89, mind KISEBB; S1 1,16 / 1,03 / 1,59, mind NAGYOBB.
- **Megszorítások:**
  - a cikkhű példányok erősen degeneráltak (az együtthatók 73–90%-a 1);
  - a szűrő az L-ből csak a 0,8–5%-os nehéz farkat hagyja meg, a T(4,4)-ből semmit nem dob el;
  - a D2 (one-hot) elmaradt.

## A. A cikk paramétereivel újra az ideális D1

### Generátor

`tm_cikk.py`; a cikk 3. és 5. része szerint. A részletek a `terv3.md`-ben.
- **β:** P_k·f_k²/d^3,5, páronként egy fading, **csatornafüggetlen**.
- **Kvantálás:** egyenletes (lineáris) min–max leképezés 1..5-re. **γ = 15**, λ₂ = 16.
- **Felhasználók:** a projekt α-feltevése (a két irány összege), ugyanezzel a fizikával.

**A szűrő.** Mohó nem optimális, és p_rand ≤ 0,02·m! = 0,04. A csatornafüggetlen együtthatók miatt minden optimumnak van csatornacserés párja; a 0,02-es küszöbbel az L(4) üres maradna.

| méret | próbált | megtartott | elutasítva | ebből mohó-optimum |
|---|---|---|---|---|
| T(2,3) | 456 | 40 | 91,2% | 416 |
| T(2,4) | 93 | 40 | 57,0% | 53 |
| T(4,4) | 40 | 40 | 0% | 0 |
| L(4) | 4907 | 40 | 99,2% | 4866 |
| L(5) | 1186 | 40 | 96,6% | 1146 |
| L(6) | 844 | 40 | 95,3% | 804 |

**A cikkhű példányok szerkezete** (leíró):
- **Az együtthatók 73–90%-a 1.** A lineáris kvantálás a nehéz farkú d^−3,5 értékeket szinte mind a legalsó szintre teszi.
- **Az optimum** a tesztpéldányokon 2 vagy 4 hozzárendelés: a csatornacsere-párokat egynek számolva egyedi vagy kettős.
- **A 240 megtartott példány egyikében sem utasít el párt az optimum.** γ = 15 mellett a z („elutasítva”) állapot ezeken a méreteken gyakorlatilag soha nem optimális.
- **A szint jóval magasabb, mint a projekt generátorával.** T(4,4)-en r = 6-on a KM 37,6%, a büntetőtagos 19,9% (a projekt generátorával kb. 12%).

### D1 (terv §6, változatlan szabály; 30/30 tesztpéldány, r = 1–6)

| pár | ρ (hangolt λ) | 95% CI | címke | ρ (λ = 16) | projekt-generátor |
|---|---|---|---|---|---|
| T(2,3) ↔ L(4), 8q | 0,85 | [0,81; 0,90] | KISEBB, nem lényeges | 0,87 [0,83; 0,91] | 0,66 [0,58; 0,76] |
| T(2,4) ↔ L(5), 10q | 0,79 | [0,77; 0,82] | KISEBB, lényeges | 0,78 [0,75; 0,80] | 0,70 [0,60; 0,83] |
| T(4,4) ↔ L(6), 12q | 0,81 | [0,76; 0,86] | KISEBB, nem lényeges | 0,89 [0,84; 0,95] | 0,74 [0,59; 0,94] |

**Kódolási ítélet:** KISEBB (λ = 16-tal is).

**S1, kombinatorikusan normált** (ℓ* = ℓ − ln(2^q/n_feas); az eltolás ugyanaz, mint korábban):

| pár | ρ* (hangolt λ) | ρ* (λ = 16) | projekt-generátor |
|---|---|---|---|
| 8q | 1,14 [1,08; 1,19] NAGYOBB | 1,16 [1,10; 1,22] | 0,88 [0,77; 1,02] n. d. |
| 10q | 1,06 [1,02; 1,10] NAGYOBB | 1,03 [1,00; 1,07] | 0,94 [0,80; 1,10] n. d. |
| 12q | 1,44 [1,35; 1,52] NAGYOBB, lényeges | 1,59 [1,49; 1,69] | 1,31 [1,04; 1,67] NAGYOBB |

**S4, mélység** (Δ_r = ℓ̄_T − ℓ̄_L):
- **8q:** −0,43-ról (r = 1) 0,00-ra (r = 5–6).
- **12q:** −0,59-ről −0,06…−0,09-re (r ≥ 4).
- **10q:** −0,15…−0,28 marad, nem fogy. Ugyanez a minta, mint a projekt generátorával.

**A hangolt λ** 0,75–1,25·γmax (11–19). Ez a cikk λ₂ = 16-ja körül van, és élhelyzet sehol nincs. Ezért adja a λ = 16 ugyanazt.

### Válasz az A kérdésre

**Igen, ugyanaz jön ki.** Részletek:
- A KM-előny a teljes modellen kisebb (D1 KISEBB mindhárom páron).
- Binárisan ez a különbség kombinatorikus. Normálva a cikk generátorával egyik pár sem kisebb, mind a három NAGYOBB. A projekt generátorával két pár nem volt dönthető, egy volt NAGYOBB.
- A cikkhű példányok könnyebbek és erősen degeneráltak (egységnyi együtthatók, a z állapot soha nem optimális). A számok ezért nem vihetők át a projekt generátorára, csak az irány.
- **A szűrő aszimmetrikusan hat.**
  - A T(4,4)-ből semmit nem utasít el, a T(2,4)-ből 57%-ot.
  - Az L(4–6)-ből csak a 0,8–5%-os nehéz farok marad.
  - A D1 tehát a T-sokaság egészét veti össze az L nehéz farkával. Ez a projekt generátorával is így volt (T(4,4)-en ott sem utasított el semmit), itt erősebb.
  - Szűretlen érzékenységi D1 nem futott: a terv3 nem tartalmazza, és utólagos lenne.
- **A D2 (one-hot) elmaradt** (terv3, költség).

## B. Mélységválasztás gépi korrekcióval, T(4,4)

[15. futás, 2026-12-01: a KM-korrekciós görbe (282 CZ: 0,88 → 840 CZ: 0,68) 408 CZ-n 0,83 (közép) és 0,87 (magas) értéket ad; a 15. futásban a teljes modell 8 qubites KM-karján mért hardver/M1 0,95 [0,90; 1,02]. A forgatókönyv-rács tehát ezt a pontot nem fogja közre, és a B rész következtetése gyengül (más méret: 8 vs 12 qubit). `HARDVER_EREDMENY_tm2b.md`]

**Adat**
- A 30 T(4,4)-tesztpéldány, a `tm_noisy2` M1-hangolómodelljével.
- Új sorok: c r = 2 és 3, d 0,5γmax r = 2 (`noisy2\part_T4_4_terv3_c.json`, `…_terv3_d.json`).
- Meglévő sorok: c r = 4 és d 0,25γmax r = 4.
- Elemzés: `tm_terv3_B.py`, kimenet `terv3_B.json`.

**M1, nyers P(opt), 30 tesztpéldány:**

| kar | CZ | M1 |
|---|---|---|
| c r = 2 | 393 | 0,98% |
| c r = 3 | 606 | 1,10% |
| c r = 4 | 840 | 1,10% |
| d r = 2 (0,5γmax) | 377 | 0,91% |
| d r = 4 (0,25γmax) | 854 | 1,11% |

Az M1 szerint r = 3 és r = 4 a KM-en gyakorlatilag egyforma. A büntetőtagosnál r = 4 a jobb.

**Gépi korrekció** (terv3 B; h_c a CZ-szám log-lineáris függvénye, h_d lapos). A Δ = h_c·P_c(r) − h_d·P_d(r4), pontban, 95% t-CI a példányokon:

| KM-forgatókönyv (h₂₈₂ → h₈₄₀) | h_d | c r = 2 | c r = 3 | c r = 4 |
|---|---|---|---|---|
| alacsony (0,82 → 0,62) | 0,89 | −0,23 [−0,41; −0,05] | −0,22 [−0,42; −0,03] | −0,31 |
| **középső (0,88 → 0,68)** | 0,85 | −0,13 [−0,31; +0,06] | −0,11 [−0,31; +0,09] | −0,20 |
| **középső** | **0,89** | **−0,17 [−0,36; +0,02]** | **−0,16 [−0,36; +0,04]** | **−0,24** |
| középső | 0,93 | −0,22 [−0,41; −0,02] | −0,20 [−0,41; 0,00] | −0,28 |
| magas (0,91 → 0,74) | 0,85 | −0,09 [−0,28; +0,10] | −0,06 [−0,26; +0,15] | −0,13 |
| magas | 0,89 | −0,13 [−0,33; +0,06] | −0,10 [−0,31; +0,11] | −0,17 |
| ln CZ-ben lineáris (középső végpontok) | 0,89 | −0,19 [−0,37; 0,00] | −0,18 [−0,38; +0,02] | −0,24 |
| lapos 0,68 | 0,89 | −0,32 [−0,50; −0,15] | −0,24 [−0,43; −0,05] | −0,24 |

A teljes 15-ös rács a `terv3_B.json`-ban van; egyikben sem pozitív a Δ.

**Kiegyenlítő KM-arány** (h_c* = h_d·P̄_d(r4)/P̄_c(r), h_d = 0,85–0,93):

| KM-kar | h_c* | a középső görbe értéke |
|---|---|---|
| r = 2 (393 CZ) | 0,96–1,06 | 0,84 |
| r = 3 (606 CZ) | 0,86–0,94 | 0,76 |
| r = 4 (840 CZ) | 0,86–0,94 | mért: 0,68 |

**Olvasat**
- **A terv3 szabálya szerint „nem érte volna utol”.** A középső forgatókönyvben Δ < 0 minden sekélyebb KM-re.
- **Mennyire függ a feltevéstől:** a pontbecslés előjele egyik forgatókönyvben sem fordul meg; a különbség −0,06 és −0,32 pont között mozog. A középső és a magas KM-forgatókönyvben az r = 2-es és r = 3-as CI tartalmazza a 0-t.
- **A gépi méréshez kötve:** a csomagpéldányokon az M1 már a büntetőtagost tette előre, és a gépen −0,43 pontot mértünk. Így a kiegyenlítéshez r = 3-on 1,08-as, r = 2-n 1,21-es KM-arány kellene (a tesztkészletes 0,86–1,06 helyett).
- **Mi kellene a kiegyenlítéshez:** a KM-nek r = 3-on (606 CZ) legalább akkora hardver/M1 arányt kellene tartania, mint a büntetőtagosnak 854 CZ-n. Ez ellentétes a 14. futással, ahol azonos CZ-nél a KM vesztett többet.
- **A sekélyebb KM a hátrány kb. harmadát hozná vissza** (−0,24 → −0,16 pont, középső forgatókönyv). Az M1 szerint ugyanis a KM P(opt)-ja r = 4-ről r = 3-ra nem esik, r = 2-re csak kb. 11%-kal.
- **A „hangolt r = 4-es KM-re szól, nem a KM-re általában” megszorítás így szűkíthető.** Ezen a méreten a sekélyebb KM sem várható jobbnak; ez becslés, nem mérés.

**Megszorítások (B)**
- **Más példánykészlet:** a korrekciót a 30 tesztpéldány M1-értékeire alkalmaztam, nem a 86 gépi csomagpéldányra.
  - A 86 elmaradt (CPU-keret, és a csomag M1-je más kalibrációval futott).
  - A tesztkészleten a d_r4 korrigálva 0,99%; a 86 csomagpéldányon 1,17%-ot mértünk.
- **A korrekció két pontból extrapolált,** két különböző áramkörcsaládon. A 0,68 egyetlen futás egyetlen elrendezésén mért érték.

## Korlátok

- **A cikk két ponton nem egyértelmű; értelmezésem:**
  - „egyenletesen 1 és 5 közé”: lineáris min–max;
  - a felhasználói α-t a cikk nem adja meg: a projekt feltevése maradt.
- **A szűrő p_rand-küszöbét a csatornaszimmetria miatt 0,04-re igazítottam** (előre, a terv3-ban).
- **A szűrőpróbát a terv előtt futtattam** (QAOA nélkül), a terv ezt közli.
- **A D2 elmaradt.** A λ = 16 ezért csak a bináris kód „11”-büntetésére átvitt cikkbeli érték; a cikk saját one-hot büntetőfüggvénye nem futott.
- **A szűrő aszimmetrikus** (lásd fent).
- **A B-ben a 0,68 és a 0,93** a 13. futás kalibrációjával számolt csomag-M1-hez viszonyított arány. A B sorai a hangolómodell M1-jével készültek.
- **Független ellenőrzés:** a három D1 ρ-t (0,852 / 0,794 / 0,808) külön szkripttel újraszámoltam, egyeznek.
- **A `tm_cikk.py`** a terv hash-elése után kapta meg a `--lam16` és `--out` kapcsolót, még minden futás előtt. A `terv3.sha256` az újabb hasht (`591a90a6…`) tartalmazza.

## Újrafuttatás (`OMP/OPENBLAS/MKL_NUM_THREADS=1`)

```
python tm_cikk.py --scan
python tm_cikk.py "--select-args=--instances"
python tm_cikk.py "--select-args=--km"
python tm_cikk.py "--select-args=--pen-bin"
python tm_cikk.py --lam16
python tm_analysis.py --dir cikkhu
python tm_analysis.py --dir cikkhu\lam16    # az eval_penbin16 sorai d karként
python tm_noisy2.py --model T4_4 --role test --prefill "c:-:2,3" --part terv3_c
python tm_noisy2.py --model T4_4 --role test --prefill "d:0.5gmax:2" --part terv3_d
python tm_terv3_B.py
```

**Figyelem:** a `noisy2\part_T4_4_terv3_c.json` és a `noisy2\part_T4_4_terv3_d.json` tesztsorait egy későbbi `tm_noisy2.py --merge` a `noisy2_T4_4.json`-ba fésülné. Csak tesztsorok, a kiválasztást nem érintik.

## Utólagos kiegészítések (2026-12-01; nem előre rögzítettek, leíróak)

A felhasználó kérésére, gépidő nélkül futottak, ugyanazzal a kóddal és döntési szabállyal (`tm_analysis.py`).

### A1. A D2 (one-hot) a cikk generátorával (`cikkhu_d2\`)

**Eredmény:**

| | ρ | 95% CI | címke |
|---|---|---|---|
| D2 | **0,82** | [0,77; 0,88] | **KISEBB**, nem lényeges |
| D2, normálva (S1) | 0,76 | [0,71; 0,82] | KISEBB, lényeges |

A projekt generátorával 0,88 és 0,81 volt.

**Olvasat:** one-hot kódolásban a hátrány a kombinatorikus normálás után is megmarad. Ugyanez volt a projekt generátorával is.

**Élhelyzet:** a (b) λ r ≤ 2-n a rács tetején (f = 4) nyer, mint korábban.

### A2. Szűretlen D1 a cikk generátorával (`cikkhu_szuretlen\`)

Az első 40 seed méretenként, mohó- és p_rand-szűrő nélkül. A példányok nagy része így mohó-optimális (L(4): 39/40, T(2,3): 39/40).

| pár | ρ | 95% CI | címke | S1 ρ* |
|---|---|---|---|---|
| 8q | 0,73 | [0,71; 0,76] | KISEBB | 0,98, n. d. |
| 10q | 0,83 | [0,78; 0,88] | KISEBB | 1,11, NAGYOBB |
| 12q | 0,95 | [0,89; 1,01] | **NEM DÖNTHETŐ** | 1,69, NAGYOBB |

**Olvasat:** a szűrő nem fordítja meg a képet.
- Szűrő nélkül is kisebb vagy nem dönthető a KM-előny.
- Normálva sehol sem kisebb.
- A 12q pár a szűrővel KISEBB, nélküle NEM DÖNTHETŐ. A szűrő aszimmetriája tehát a 12q párt valamelyest a KISEBB felé tolta.

### B'. Sekélyebb KM a 86 tm1-csomagpéldányon, a gépi méréshez kötve (`tm_terv3_B86.py`, `terv3_B86.json`)

**Módszer:**
- M1 a 13. futás kalibrációjával, a tm1-csomag fordítóútján. Ellenőrzés: a c r = 4 újraszámolva a csomag jóslatával 10⁻⁵-en belül egyezik.
- A KM hardver/M1 arányát 840 CZ-nél a mért értékhez kötöttem (0,681). A d_r4 a 14. futásban mért érték, példányonként párosítva.

**M1, c karok:**

| kar | CZ | M1 |
|---|---|---|
| r = 2 | 393 | 0,94% |
| r = 3 | 606 | 1,11% |
| r = 4 | 840 | 1,09% |

**A gépen mért értékek:** c_r4 0,74%, d_r4 1,17%.

**Kiegyenlítéshez szükséges KM hardver/M1 arány:**
- r = 2: **1,25**;
- r = 3: **1,06**.

Mindkettő 1 fölött van.

| KM-korrekció (h₂₈₂ → mért h₈₄₀) | c r = 2 − d_r4 (mért) | c r = 3 − d_r4 (mért) |
|---|---|---|
| alacsony (0,82) | −0,43 [−0,57; −0,29] | −0,36 [−0,48; −0,23] |
| középső (0,88) | −0,39 [−0,53; −0,25] | −0,33 [−0,46; −0,21] |
| magas (0,91) | −0,37 [−0,51; −0,23] | −0,32 [−0,45; −0,20] |
| ln CZ-ben lineáris | −0,40 [−0,55; −0,26] | −0,35 [−0,48; −0,23] |
| lapos 0,68 | −0,53 [−0,68; −0,39] | −0,42 [−0,55; −0,29] |

**Olvasat:**
- A ténylegesen futó példányokon, a mért d_r4-hez képest a sekélyebb KM egyik forgatókönyvben sem érte volna utol a büntetőtagost. A CI mindenütt 0 alatt van.
- A „hangolt r = 4-es KM-re szól” megszorítás így erősen szűkíthető. Ez becslés, nem mérés; egy 12 qubites gépi kísérlet (tm3, külön session) ezt is mérheti.
