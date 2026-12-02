# Nyilvános kódtár: leltár és privát adatok (Explore-ügynök, 2026-11-29; csak olvasás)

Ez egy ügynök jelentése, a szülő session menti ide.

A fájlméreteket az ügynök nem mérte, ezt külön kell lefuttatni.

## Nem kerülhet nyilvános tárba

- **`d2d_qaoa/privat_beszelgetesek.md`:** claude.ai-linkek, Ewiser-fiók, harmadik személy említése.
- **`d2d_qaoa/review_checks/bli_onlab.txt`:**
  - teljes név, e-mail, Neptun-kód (többször ismétlődik);
  - oktatói e-mail (11. sor);
  - Colab-linkek (515–521. sor).
- **`d2d_qaoa/review_checks/nacfk.txt:9–33`:** több oktatói e-mail.
- **`qaoa_magyarazo.html:363`:** claude.ai-link.
- **Ellenőrizendő** (Ewiser, claude.ai vagy Neptun jellegű grep-találat): `d2d_qaoa/kritikai_review_20261124.md`, `d2d_qaoa/ALLAPOT.md`, `d2d_qaoa/review_v3/r3_data.py`.
- **IBM job ID-k:**
  - `hullam1/merokeret/adatok/hw_cells.json`;
  - `results_hw6/hw/runs/.../*.json`;
  - `results_hw*/hw/submit*.log`, `fetch*.log`, `hw_h*.log`, `full_run.log`, `noisy_run.log`; összesen kb. 33 log;
  - `d2d_qaoa/results_oq1/runs/`.
- **Tokent, CRN-t vagy API-kulcsot nem talált.**

## Javasolt beosztás

- **Bekerülhet:**
  - a kód: `d2d_qaoa/*.py`, `hullam1/**/*.py`, `hullam2/**/*.py`, és ellenőrzés után a `review_v3/*.py`;
  - a `requirements.txt`;
  - az összefoglaló md-k (eredmények, eval, predictions);
  - a kulcs JSON-ok, job_id nélkül.
- **Kimarad:**
  - a privát fájlok és a `review_checks/`;
  - az 5 MB fölötti fájlok és a `raw/`;
  - a `*.log`, `*.out`, `cache/`, `__pycache__/`;
  - a `submit_*/` mappák és a `submission.json`;
  - a `*_bak.json`, `*_old.json`;
  - a `.venv/`.

## Hiányzik

- README (a gyökérben és a `d2d_qaoa/`-ban);
- LICENSE;
- `.gitignore`;
- egyértelmű belépési pont, reprodukálható parancsokkal;
- `.env.example`.

A gyökérbeli `runB.log` egy hibás parancs kimenete.
