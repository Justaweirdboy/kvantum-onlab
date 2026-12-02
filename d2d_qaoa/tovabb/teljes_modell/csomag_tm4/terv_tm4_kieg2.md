# tm4 második kiegészítés (terv_tm4_kieg2.md): több lövés a NO-GO kapu után

**Mikor készült:** 2026-12-02 02:21, a `terv_tm4.md` (`1ba4d019…`, 2026-12-01 18:00) és a `terv_tm4_kieg.md` (`fd10d0e4…`, 21:32) után. Gépi adat ekkor nem volt: semmi nem lett befagyasztva vagy beküldve, a `predictions_tm4.json` és a `runs\` nem létezett. Hash: `terv_tm4_kieg2.sha256`. Ez a fájl, a `terv_tm4_kieg2.json`, a lövésszám-számítás (`logs/lovesszam_kieg2.py` és `.out`) és az első kapu bizonyítékai együtt kerültek bele. A befagyasztott `predictions_tm4.json` majd a md és a json hash-ét is rögzíti.

## 1. Előzmény: az első kapu NO-GO volt

- 2026-12-02 02:04-kor elkészült az M1-jóslat. Az első kapu 448 lövéssel (karonként és példányonként) a következőt adta:
  - a Z̄_T25-próba ereje Z = −0,20-nál 0,962 (legalább 0,80 kell), ez teljesül;
  - Z = −0,10-nél 0,462 (legalább 0,50 kell), ez **nem teljesül**.
  - Az ítélet ezért **NO-GO** volt.
- Bizonyítékok, változatlan másolatban:
  - `logs/gate_tm4_nogo_0204.json` (`0b41c6b1…`);
  - `logs/gate_tm4_nogo_0204.log`;
  - az akkori manifest: `logs/circuits_manifest_tm4_448_nogo_0204.json` (`16dcec5f…`).
- Ok: a T(2,5) kis P(opt)-ja (M̄ 0,92% és 0,81%) miatt nagyobb a lövésvariancia, mint a tervezéskor feltételeztem.
- A NO-GO-t eredetileg leírtam (`HARDVER_EREDMENY_tm4.md`, 02:10), és a session lezárult.

## 2. A döntés

- A szülő session (local_9c6ad630…) 02:15 körül továbbította a felhasználó szavait: „Van gépidőm mehet a Go szerintem!!”.
- A szülő utasítása:
  - a tm4 több lövéssel menjen újra;
  - csak a lövésszám és a QPU-keret változhat, az új QPU-keret legfeljebb 240 s;
  - a lövésszám a legkisebb olyan érték legyen, amellyel a kapu mindkét erőfeltétele teljesül, egy kis ráhagyással.

## 3. Mi változik

- **Lövésszám:** karonként és példányonként **576** a 448 helyett. A SPAM és a horgony lövésszáma változatlan (512).
- **A lövésszám szabálya** (`logs/lovesszam_kieg2.py`, kimenete `logs/lovesszam_kieg2.out`):
  - a legkisebb 16-tal osztható érték, amellyel a változatlan kapumodell (9. pont, σ_extra,Z = 0,34) szerint az erő −0,20-nál legalább 0,80 és −0,10-nél legalább 0,50: ez **560** (0,976 és 0,505);
  - erre jön egy 16-os lépés ráhagyás, így **576** (0,978 és 0,510).
  - A számítás kizárólag a már elkészült M1-jóslatból (`pred_raw_tm4.json`, `72601f54…`) és a megépített áramkörök időtartamából készült, gépi adat nélkül.
- **Gépidő:**
  - a becsült elszámolt idő jobonként legfeljebb 36,08 s, a hat jobra összesen kb. 216,5 s; a jobonkénti keret (`budget_job_s`) 36,5 s;
  - **`--max-exec` jobonként 40 s** (legalább ceil(36,08) + 2 = 39 kell);
  - **Σ = 240 s**: ez az új QPU-keret a 200 s helyett.
- A gépi értékek a `terv_tm4_kieg2.json`-ban vannak. A `pkg_tm4.py` és a `run_ibm_tm4.py` innen olvassa őket, hash-ellenőrzéssel. Ha a fájl hiányzik vagy a hash-e eltér, a program hibával áll le, és nem esik vissza a config értékeire.

## 4. Mi nem változik

- A kérdés, az elsődleges próba és a döntési szabály (3. pont).
- A másodlagos próbák és az olvasat (4. és 10. pont).
- A karok (`arms_t25.json`, `b66134e6…`), a példányok (`instances.json`, `c2e8151a…`) és a jobkiosztás.
- Az áramkörök (a qpy-fájlok bájtra azonosak) és az M1-jóslat.
- A kapu szórásmodellje és erőfeltételei.
- A Claude-küszöb (kieg: < 47% a kapunál, megállás 48%-nál).
- A review-feltétel és a beküldés rendje (11. pont).

## 5. Őszinteségi megjegyzés

- A kapu most konstrukció szerint teljesül: a lövésszámot ugyanazzal a kapumodellel választottam ki, amelyik az első kaput NO-GO-ra döntötte, és ennek az eredményét látva.
- Az erő −0,10-nél csak kevéssel van a küszöb fölött (0,510). A σ_extra = 0,45-ös érzékenységnél továbbra is 0,50 alatt marad (0,472). Ez leíró adat, nem ítélet.
- A NO-GO utáni lövésszám-emelést az eredményfájl is leírja.
