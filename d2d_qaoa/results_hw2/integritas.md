# A jóslatfájl sértetlensége

Ellenőrizve: 2026-11-19.

- **`predictions.json`:** a SHA-256 ma is `d2ef109b…3a33`. Ez egyezik a `predictions.md`-ben rögzítettel, a fájl 2026-11-18 18:22:54 óta nem változott.
- **`d2d_noise_model.py`:** a hash eltér a rögzítettől (`d5d4402c…` helyett `89373b06…`). Az agent 18:45-kor bővítette a 15 qubites Aer-futás parancssori kapcsolóival (`--aer-only`, `--aer-shots15`), és kijavította a prioritást beállító függvényt.
  - A mostani kóddal újragenerálva a jóslatok bitre megegyeznek a rögzítettekkel: a konfigurációs és áramkörönkénti M1/M2/büntetőtagos sorok, az illesztett paraméterek és az első futás kihagyott adatainak táblázata is. Feltétel, hogy ugyanazzal a bootstrap-mérettel fusson (300 húzás, ahogy a `fit_run1.json` és a `predictions.json` készült).
  - Az alapértelmezett 4000 húzással a pontbecslések azonosak, az intervallumhatárok legfeljebb 0,4 százalékponttal mozdulnak.
  - Emiatt a `compare_hw2.py` „noise_model_match” sora hamisat fog mutatni. Ez várt eltérés, nem a jóslat megváltozása.
- **`hw/run_ibm_hw2.py`:** a `d2d_hw2_template.py` mai másolata (2026-11-19). A jóslatkor rögzített változattól (`fbfa0872…`) csak a `set_low_priority` függvényben tér el, amely most már ténylegesen BelowNormal prioritást állít. Az áramkörökhöz, a fordításhoz és a metrikákhoz nem nyúltam.
- **`hw/package_meta.json`:** a hash változatlan (`9756b976…`).
- **Aer-jóslat:** a 12 qubites rész 18:20 és 18:39 között, a 15 qubites rész 18:45 és 19:05 között, illetve 2026-11-19-én készült el (`aer_realcal.json`), így részben a `predictions.json` után. A szerepe ezért csak tájékoztató, a cáfolati szabály nem használja.
- **Rögzítés harmadik félnél:** nem történt (se commit, se elküldés). A futás előtt érdemes a `predictions.json` hash-ét elküldeni a konzulensnek, vagy commitolni egy nyilvános repóba.
