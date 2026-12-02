# tm2b: 8 qubites felhasználóhatás-kísérlet két jobban. Kapu: GO, csomag

2026-12-01. Terv: `csomag_tm2b\terv_tm2b.md` (`9845764b…`). A tervet a friss példányok generálása, minden friss jóslat és minden csomagáramkör előtt hash-eltem. Beküldés nem történt; a valódi dry-run, a review és a beküldés a szülő sessioné.

## Kapu (`csomag_tm2b\gate_tm2b.json`)

**A számítás.**
- A kölcsönhatásra (I = Δ̄_L − Δ̄_T) számolt erő.
- Job-blokkolt Welch-próba, csoportonként 86 példány (43 + 43 jobonként).
- Szórásmodell a tm2-ből, σ_extra = 3,13 pont.
- Jóslat: a §8 M1-csővezetéke mind a 172 ténylegesen futó példányon.

| forgatókönyv | I | SE | erő | kapu | tiszta M1-σ |
|---|---|---|---|---|---|
| **M1** | +2,13 pont | 0,64 | **91%** | ≥ 70%: teljesül | 100% |
| **alacsony** | +2,06 pont | 0,61 | **92%** | ≥ 50%: teljesül | 100% |
| magas | +2,17 pont | 0,61 | 94% | – | 100% |
| családtípusú KM-veszteség (KM lapos 0,68, pen 0,89; leíró) | +1,49 pont | 0,60 | 69% | – | 98% |

**Jobonkénti Δ (M1, pont):**

| | A | B |
|---|---|---|
| T(2,3) | −1,04 | −0,41 |
| L(4) | +1,48 | +1,34 |

**Lövésszám (a kapu ISA-iból):** 352. A becsült elszámolt idő jobonként 21,52 s, összesen 43,04 s.

**Példányok** (`csomag_tm2b\instances.json`):
- a tm2 86 példánya, valamint 86 friss: T(2,3) seed 6050–6103-ból 43, L(4) seed 6091–6179-ből 43;
- csoportonként seed szerint rendezve, páros index az A, páratlan a B jobba;
- jobonként 21–22 régi és 21–22 friss példány.

## Csomag (`csomag_tm2b\`, befagyasztva, nincs beküldve)

**Hashek**

| fájl | SHA-256 |
|---|---|
| **`hashes_tm2b.sha256`** (705 fájl) | **`902fa2643a15e555f4e3b329da35f4b013a921aa3d4a60ae0867eaf095e71b05`** |
| `predictions_tm2b.json` | `b77c26c3f1bb303c7d39a8302fe47b0c10800a4f824e243a1a42802e82dfbe63` |
| `circuits_manifest_tm2b.json` | `539379cc…` |
| `pkg_tm2b.py` | `f13be431…` |
| `run_ibm_tm2b.py` | `0ed6bf97…` |
| `eval_tm2b.py` | `6c33e266…` |
| `terv_tm2b.md` | `9845764b…` |

**Méret**
- 352 lövés karonként és példányonként.
- Jobonként 175 pub és 62 080 lövés, modellidő 16,68 s, **becsült elszámolt idő 21,52 s** (A és B egyforma).
- Összesen 43,04 s.

**Áramkörök** (a 12 qubites gyűrűn, minden várakozás a 16 dt-s rácson):

| kar | CZ | időtartam |
|---|---|---|
| T(2,3) c r = 4 | 408 | 24,4–24,5 µs |
| T(2,3) d r = 4 | 336 | 19,6–19,7 µs |
| L(4) c r = 3 | 282 | 13,4 µs |
| L(4) d r = 6 | 444 | 18,5–18,8 µs |

**Jóslat** (M1 a 14. futás kalibrációjával, a csomag ISA-in):

| kar | nyers P(opt) |
|---|---|
| T(2,3) c | 6,57% |
| T(2,3) d | 7,02% |
| L(4) c | 8,10% |
| L(4) d | 6,57% |

- Δ_T = −0,45 pont, Δ_L = +1,53 pont.
- **I = +1,98 pont** [1,08; 2,88], csak M1- és lövészajjal. I_A = +2,40, I_B = +1,56.
- σ_extra = 3,13 ponttal SE(I) = 0,66, az erő 85%.
- Horgony: 9,67%.

**Ellenőrzés**
- `run_ibm_tm2b.py --verify`: OK, ez futott utolsóként.
- FakeKingston `--dry-run A` (`--account test_name`-mel) és `--dry-run B`: nincs probléma. A B-t magam is újrafuttattam.
  - jobonként 175 pub;
  - kb. 27 560 várakozás, egyik sem esik a 16 dt-s rácson kívül;
  - 21,52 s a 22 s-os kereten belül.
- `eval_tm2b.py --selftest`: OK.
  - A jóslat eloszlásaiból „csökkenti”.
  - Befecskendezett +2 pont: 10/10 helyes ítélet.
  - Null: 0/40 téves elutasítás.
  - Az egy-job leíró ág és a „nincs adat” működik.
  - 11 elutasítási eset helyes: rossz tag, rossz hash, felcserélt job, hiányzó, dupla vagy idegen pub, `problems`, backend.
- Független ellenőrzéseim:
  - mind a 705 hash egyezik;
  - a pubsorrend mindkét jobban pontosan a terv szerinti;
  - a 344 csomagáramkör ideális P(opt)-ja 6·10⁻¹⁴-en belül egyezik a kapu §8-soraiéval, tehát ugyanazok a karok és ugyanaz az optimumleképezés;
  - az értékelő P(opt)-ja a jóslat eloszlásain 2·10⁻⁷-en belül egyezik a jóslattal.

**`--account NÉV`**
- Minden `QiskitRuntimeService` a `_service(account)` segédfüggvényen megy át, `name=NÉV`-vel; kapcsoló nélkül változatlan.
- Ezt használja a valódi dry-run, a submit (a duplikációs tagellenőrzés ugyanazzal a service-szel) és a fetch.
- A `submission.json` csak a fiók nevét rögzíti.

**Futtató, jobonként külön**
- Tagek: `d2d_tm2b`, `d2d_tm2b_A` vagy `_B`, és a jóslat hashe két tagban.
- Fail-closed duplikációvédelem jobonként, helyben és a szerveren.
- A `submission.json` a run előtt íródik.

**Eltérések**
- A `--freeze` első próbája egy kulcshibán leállt, még írás előtt; javítva, újrafuttatva.
- Az önteszt utáni `--rehash` miatt a `selftest_tm2b.json` és a `gate_tm2b.json` is a hash-listában van.
- A `pkg_tm2b.py` a statisztikát az `eval_tm2b.py`-ból importálja, így a jóslat és a döntés ugyanazt a kódot használja.

**A szülő session parancsai** (`csomag_tm2b\`)

```
python run_ibm_tm2b.py --verify
python run_ibm_tm2b.py --dry-run A --real-backend --account NÉV
python run_ibm_tm2b.py --submit A --account NÉV
python run_ibm_tm2b.py --submit B --account NÉV
python run_ibm_tm2b.py --fetch JOBID --account NÉV
python eval_tm2b.py --a runs\fetch_A_…\counts_tm2b.json --b runs\fetch_B_…\counts_tm2b.json
```

A `--submit` beküldés előtt „igen” megerősítést kér (vagy `--yes`).

**`max_execution_time`**
- **Alapértéke jobonként 64 s** (⌈2 · 21,52 + 20⌉), ez több, mint a fiókon maradt 46 s.
- Az új `--max-exec MÁSODPERC` kapcsolóval állítható (például `--submit A --max-exec 30`). Legalább ⌈becsült idő⌉ + 2 = 24 s kell.
- A `submission.json` rögzíti az értéket és a forrását.
- **Ezért újra befagyasztottam,** gépi adat előtt. A régi hashek (`ae3522a2…`, predictions `47383017…`) érvénytelenek.
- Változatlan maradt a manifest, a jóslat összefoglalója és az npz; csak a futtató hashe változott.
- A 24 s alatti elutasítás és a `submission.json`-rögzítés a submit ágban van, ezért nem teszteltem.

**Seedek:** a 6000–6179-es seedek a 20 korábbi manifestben és példánylistában (`kodolas_8q\csomag*`, `teljes_modell`) nem szerepelnek.

Ebben a sessionben gép, `QiskitRuntimeService`, `--submit`, `--real-backend`, hitelesítő adat és commit nem volt.
