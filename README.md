# Kényszermegőrző QAOA D2D-csatornakiosztásra

BME MSc önálló laboratórium, 2026 ősz. A projekt egy D2D (eszköz–eszköz) csatornakiosztási feladat QUBO-alakján hasonlít össze két QAOA-felírást:

- **KM-QAOA (kényszermegőrző):** a kényszert a kezdőállapot (W-állapot) és a keverő (XY / háromszintű keverő) tartja; a párregiszterek 00 = elutasít, 10/01 = csatorna, 11 = tiltott.
- **Büntetőtagos QAOA:** X-keverő, a kényszer λ-súlyú büntetőtagként a költségben.

Ideális és zajos (M1 zajmodell) szimulációk mellett 19 futás ment az IBM `ibm_kingston` gépén (IBM Open Plan), és két job IonQ-n. A 14. futástól a gépi kísérletek előre rögzítettek: hash-elt terv, kapu, független review, befagyasztott kiértékelő.

A teljes, futásonkénti állapot és a hardveres futások táblája: [`d2d_qaoa/ALLAPOT.md`](d2d_qaoa/ALLAPOT.md). A 12 qubites teljes modell gépi eredményei: `d2d_qaoa/tovabb/teljes_modell/HARDVER_EREDMENY_*.md`.

**Kvantumelőnyt a munka nem mutat:** ezen a méreten egy egyszerű klasszikus heurisztika (véletlen kezdés + 1-opt) és a kimerítő keresés is megoldja a példányokat. A kérdés a két QAOA-felírás összevetése ideálisan és a mai zajos gépen.

## Szerkezet

| mappa | tartalom |
|---|---|
| `d2d_qaoa/*.py` | alapmodell, példánygenerátor, szimuláció, zajmodellek, korai hardveres futtatók |
| `d2d_qaoa/results*` | korai ideális és hardveres eredmények (1–7. futás) |
| `d2d_qaoa/hullam1/`, `hullam2/` | zajmodell-, twirl-, DD- és nehézség-vizsgálatok (8–9. futás) |
| `d2d_qaoa/tovabb/kodolas_8q/` | 8 qubites kódolás vs one-hot KM (10–13. futás) |
| `d2d_qaoa/tovabb/teljes_modell/` | a cikk teljes modellje T(n, p): tm1–tm4 és m = 3 (14–19. futás) |
| `d2d_qaoa/tovabb/teljes_modell/utolagos_bontas/` | utólagos, leíró bontás: érvényes arány × érvényes altéren belüli P(opt) |
| `d2d_qaoa/tovabb/*` (többi) | mitigáció, olcsó keverő, nehézség–költség, átlagtér-korreláció, 8q zajmodell |
| `research_notes/`, `reports/` | irodalmi jegyzetek, részjelentések |

## Előregisztrációs munkafolyamat (14. futástól)

1. Terv (`terv_*.md`) és config, SHA-256 hash-sel rögzítve minden gépi adat előtt; minden későbbi változás dátumozott, hash-elt kiegészítésben (`terv_*_kieg*.md`).
2. Friss példányok, zajos hangolás, karválasztás előre rögzített szabállyal; M1-jóslat példányonként (`predictions_*.json`).
3. Kapu (`gate_*.json`): erő a ténylegesen futó példányokon, a jósolt hatás felénél is; QPU-keret.
4. Befagyasztás: `hashes_*.sha256`, selftest, `sha256sum -c`, valódi backendes dry-run, független review.
5. Beküldés jobonként pontosan egyszer; a job-tagek (`psha_a_` / `psha_b_`) a jóslatfájl hash-éből jönnek.
6. Kiértékelés a befagyasztott `eval_*.py`-jal, változtatás nélkül; az eltérések a `HARDVER_EREDMENY_*.md` „Eltérések” részében.

## Futtatás

- Python-környezet: `requirements.txt` (`python -m venv .venv`, majd `pip install -r requirements.txt`).
- A szimulációk BLAS-szálak nélkül futnak párhuzamosan: `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`.
- Gépi futtatáshoz saját IBM Quantum-fiók kell (`QiskitRuntimeService` mentett fiókkal). Hitelesítő adat a repóban nincs.
- Hash-ellenőrzés egy csomagban: `sha256sum -c hashes_*.sha256`. A kimaradt nagy fájlok (`.qpy`, `.npz`, egyes JSON-ok) „hiányzó”-ként jelennek meg; ezek listája és újraelőállítása: [`KIHAGYOTT_FAJLOK.md`](KIHAGYOTT_FAJLOK.md).

## Szerzőség

A projektet én vezettem: én adtam meg a kutatási irányt, a kereteket és a kulcsdöntéseket. A kód és a dokumentáció egy része Claude Code-dal (Anthropic) készült, az én irányításommal.

## Licenc

Nincs megadva (minden jog fenntartva).
