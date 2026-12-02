# tm4 kiegészítés (terv_tm4_kieg.md): a Claude-használati küszöb emelése

**Mikor készült:** 2026-12-01 21:32, a `terv_tm4.md` (`1ba4d019…`, 18:00) után. Ekkor az M1-jóslat futott, a kapu még nem volt kiszámolva, befagyasztás és gépi adat nem volt (`gate_tm4.json`, `predictions_tm4.json` és `runs\` nem létezett). Hash: `terv_tm4_kieg.sha256` (ez a fájl és a `terv_tm4_kieg.json` együtt). A befagyasztott `predictions_tm4.json` mindkettő hashét rögzíti.

## 1. Mi változik

- **A 9. pont 2. GO-feltétele:** a heti Claude-használat a kapunál **< 47%** (a korábbi < 37% helyett).
- **A session megállási küszöbe 48%** (a korábbi 38% helyett). Minden fázis előtt `get_usage`.
- A gépi érték a `terv_tm4_kieg.json`-ban van, a `pkg_tm4.py --gate` innen olvassa, ha a hash egyezik.

## 2. Miért

A szülő session (local_9c6ad630…) 21:30 körül továbbította a felhasználó szavait: „mehet már akár 50%-ig a claude”. Kérte, hogy a módosítás ne a hash-elt tervbe, hanem egy dátumozott, hash-elt kiegészítésbe kerüljön, a kapu kiszámítása és minden gépi adat előtt.

## 3. Mi nem változik

A döntési szabály, a másodlagos próbák, az olvasat, a kapu erőfeltétele, a karok, a példányok, a lövésszám, a QPU-keret (≤ 200 s; `--max-exec` 33 s jobonként) és a review-feltétel változatlan.
