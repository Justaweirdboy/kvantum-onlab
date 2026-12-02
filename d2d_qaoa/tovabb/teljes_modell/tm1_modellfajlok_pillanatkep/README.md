# A tm1 jóslatában rögzített két közös fájl pillanatképe (2026-12-01)

A `csomag_tm1\predictions_tm1.json` `model_files` mezője két közös fájl hash-ét is rögzíti. A tm3 (2026-12-01) mindkettőt bővítette; ezt a `csomag_tm3\terv_tm3.md` hash-elt terve közli. Ezért ez a két bejegyzés már nem egyezik az élő fájlokkal. Itt a tm1-kori, bájtra azonos változatuk van.

| fájl itt | eredeti útvonal | SHA-256 (= tm1-ben rögzített) | élő (tm3/tm3b-ben rögzített) |
|---|---|---|---|
| `tm_noisy2.py.tm1kori` | `teljes_modell\tm_noisy2.py` | `70b16a71…` | `eb61f1db…` |
| `layouts.json.tm1kori` | `teljes_modell\noisy2\layouts.json` | `8aa75dbb…` | `c0ade9dd…` |

A teljes hash-ek a `pillanatkep.sha256`-ban vannak (`sha256sum -c pillanatkep.sha256`). A kiterjesztés szándékos: így a fájlt semmi sem importálja véletlenül.

**Honnan vannak.**
- A `layouts.json.tm1kori` a tm3 session mentésének (`csomag_tm3\logs\noisy2_layouts_pre_tm3.json`) bájtra azonos másolata.
- A `tm_noisy2.py`-ról nem volt mentés. A tm3 egyetlen szerkesztését (a session átiratából) visszafordítva készült, és a hash-e egyezik a tm1-ben rögzítettel. Ez a fájl utolsó, rögzített szerkesztése volt.

**Miért nem érinti a tm1-et.**
- **`tm_noisy2.py`:** az egész eltérés a 34. sor, `MODELS += "L6"`. A `MODELS` csak a `cost()` alapértelmezésében és a `--model` parancssori választékában szerepel; a `pkg_tm1` egyiket sem használja.
- **`layouts.json`:** csak új `L6|c` és `L6|d` kulcs került bele. A hat régi kulcs (köztük a tm1 által olvasott `T4_4|c` és `T4_4|d`) változatlan.

**Miért nem állítottam vissza az élő fájlokat.** A tm3 és a tm3b jóslata az új változatokat rögzíti, ugyanazon az útvonalon. Visszaállítással ezt a két, gépi adattal bíró csomagot törném el. A `csomag_tm1`-hez nem nyúltam: a `predictions_tm1.sha256`-hoz a 14. futás kötődik.

**Ellenőrzés:** `python ..\ellenoriz_model_files.py`. Minden csomag `model_files`-át összeveti az élő fájlokkal. A tm1 két eltérését itt keresi meg, és ellenőrzi, hogy a változás tiszta bővítés. Kilépési kód 0, ha minden rendben.
