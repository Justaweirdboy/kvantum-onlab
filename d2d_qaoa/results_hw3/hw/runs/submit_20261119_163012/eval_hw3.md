# A harmadik futás kiértékelése (twirling nélküli mélység-sorozat)

- **Futás:** `submit_20261119_163012`.
- **Jóslatfájl SHA-256:** `983941e401efe9f2ee18d5ca90ee2d6408d3c9d467ca8b92e2915df41fff3ccc`, a md-ben rögzítettel egyezik; a szkript változatlan a jóslat óta.
- **Drift a twirlinges referencián** (új / 16:18): KM r = 3 1,021, csak W 1,030,
- **P1 (érvényes arány):** kint lévő mélységek: [1, 6] → **MEGBUKOTT**.
- **P2 (utószűrt P(opt) változatlan):** kint lévő mélységek: [4, 6] → **MEGBUKOTT**.

| Konfiguráció | r | CZ | Érvényes: twirlinggel 16:18 / mért twirling nélkül / jóslat | P(opt) utószűrve: twirlinggel 16:18 / mért twirling nélkül | P(opt) nyers: twirlinggel 16:18 / twirling nélkül | Számít |
|---|---|---|---|---|---|---|
| cp_seq | 1 | 147 | 48,6% / 59,2% / 57,0% **KINT** | 7,59% / 7,35% | 3,68% / 4,35% | igen |
| cp_seq | 2 | 269 | 36,1% / 45,5% / 47,1% | 9,51% / 10,14% | 3,42% / 4,61% | igen |
| cp_seq | 3 | 393 | 26,6% / 37,9% / 38,7% | 11,51% / 12,74% | 3,07% / 4,83% | igen |
| cp_seq | 4 | 522 | 17,7% / 27,3% / 28,8% | 11,80% / 15,34% **KINT** | 2,08% / 4,17% | igen |
| cp_seq | 6 | 807 | 10,3% / 18,3% / 21,5% **KINT** | 12,76% / 16,24% **KINT** | 1,30% / 2,97% | igen |
| gamma0_cp_seq | 1 | 76 | 65,4% / 72,3% / 72,1% | 1,81% / 1,73% | 1,18% / 1,25% | nem |
| pen | 3 | 338 | 19,5% / 31,4% / 27,0% **KINT** | 1,68% / 1,75% | 0,33% / 0,55% | nem |
| pen | 6 | 682 | 15,2% / 24,8% / 28,5% **KINT** | 3,34% / 4,38% | 0,51% / 1,09% | nem |
| w_only | 0 | 40 | 73,7% / 77,9% / 78,7% | 1,09% / 1,39% | 0,80% / 1,08% | nem |
| wrong_cp_seq | 3 | 393 | 26,3% / 39,8% / 38,3% | 0,07% / 0,12% | 0,02% / 0,05% | nem |
