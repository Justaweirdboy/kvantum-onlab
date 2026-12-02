# Folytatás: 3. pont (zajmodell + 2. hardveres futás)

Állapot: **kész**, 2026-11-19. A második futás lement.

## A második futás

- **Mikor, mennyi:** 2026-11-19 16:18, ibm_kingston, 7 job. Gépidő: 131 s elszámolt idő, a becslés 138 s volt. A keretből 385 s maradt.
- **Adatok:** `hw/runs/submit_20261119_161757/`. Az összevetés a jóslatokkal ugyanott, a `predicted_vs_measured.md` fájlban van; a karok összevetése az `analysis.json`-ban.
- **Ítélet a rögzített szabály szerint:**
  - Mindkét modell megbukott az S-próbán (M1: 4/12, M2: 3/11). A D-próbán az M2 átment (2/11).
  - Az utószűrt P(opt)-ot mindkét modell eltalálta. Az érvényes arány viszont nem exponenciálisan csökken a CZ-számmal (r = 1 alatta, r = 6 fölötte), és az idő is viszi: a W + várakozás 73,7%-ról 54,0%-ra esett.
- **Twirling:** twirling nélkül a KM r = 3 érvényes aránya 26,4%-ról 37,6%-ra, a nyers P(opt) 3,2%-ról 5,2%-ra nőtt, 5/5 példányon. Az A/A eltérés 0,2 pont volt.
  - Ezzel a gép a zajos szimulációnál is jobb lett, de a 6,25%-os alapvonal alatt maradt.
- **DD:** az XpXm rontott (−3,3 pont), az XY4 semleges volt.
- **15 qubit:** az érvényes arány kb. fele lett a jósoltnak.

## A harmadik futás (twirling nélkül), 2026-11-19 16:30

- **Csomag:** `../results_hw3/`, két job: a J1 twirling nélkül és egy twirlinges referencia. 42 s elszámolt idő; 343 s maradt.
- **Jóslat:** `../results_hw3/predictions_hw3.md` (SHA `983941e4…`). Kiértékelés: `../results_hw3/hw/runs/submit_20261119_163012/eval_hw3.md`.
- **Ítélet:**
  - P1 (CZ-arányos javulás az érvényes arányban) megbukott az r = 1-en és r = 6-on.
  - P2 (az utószűrt P(opt) változatlan) megbukott az r = 4-en és r = 6-on.
- **Mért értékek:** a twirling elhagyása minden mélységen javított; a nyers P(opt) legjobbja 4,83% (r = 3), az utószűrté 16,2% (r = 6).

## Lehetséges folytatás

Ez a felhasználó döntésére vár.

- **A zajmodell javítása:** időfüggő szivárgás, visszaszivárgás és a twirling hatása. Új jóslatot kell írni, és egy újabb futáson próbálni.
