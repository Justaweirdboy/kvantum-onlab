# tm2b: a felhasználók hatása a KM gépi előnyére, 8 bináris qubiten, két jobban (előre rögzített terv)

**Mikor készült:** 2026-12-01, a friss példányok generálása, minden friss jóslat és minden csomagáramkör előtt. Hash: `terv_tm2b.sha256`. Alap: `..\csomag_tm2\terv_tm2.md` (`b7a5d6ff…`).

**Ismert volt:**
- a tm2 86 példányának §8 M1-jóslata (`..\csomag_tm2\gate\`);
- a tm2 kapuszámítása (`..\tm2_kapu.md`).

Gépi adat a tm2/tm2b példányokról nincs. Beküldés, valódi dry-run és review a szülő sessioné.

## Kérdés és döntési szabály

**Kérdés:** azonos méreten (8 bináris qubit), ugyanazon a napon elveszi-e a gépen a hagyományos felhasználók hozzáadása a KM előnyét?

**Mérendő mennyiségek:**
- Δ_i = P_KM,i − P_pen,i (nyers P(opt), korrekció nélkül), példányonként.
- I = Δ̄_L − Δ̄_T.

**A job blokk.** Jobonként (j = A, B) 43 T(2,3)- és 43 L(4)-példány fut.
- I_j = Δ̄_L,j − Δ̄_T,j.
- **I = (I_A + I_B)/2.** A kiegyensúlyozott elrendezés miatt ez megegyezik a 86 + 86 példány nyers átlagkülönbségével, de a jobok közti eltolás kiesik belőle.
- SE² = ¼·Σ_j (s²_L,j/43 + s²_T,j/43).
- A szabadságfok Welch–Satterthwaite a négy varianciakomponensre.
- Kétoldali t-próba, α = 5%.

**Kimenetek:**
- I > 0, elutasítva: „a felhasználók hozzáadása csökkenti a KM előnyét”;
- I < 0, elutasítva: „növeli”;
- különben: „nincs kimutatható különbség”, ami nem ekvivalencia.

**Teljesség:**
- **Ítélet csak akkor születik, ha mindkét job teljes:** minden pub a manifest lövésszámával, üres `problems` és helyes tagek.
- **Ha csak az egyik job teljes:** leíró ág. Az a job I_j-je a saját 95% CI-jével (Welch), „egy job, leíró, nincs ítélet” címkével.
- **Ha egyik sem teljes:** nincs adat.
- Ismétlés és összevonás más futásokkal nincs.

**Másodlagos (leíró):**
- Δ_T és Δ_L külön (job-blokkolt átlag, 95% CI);
- I_A − I_B (jobhatás);
- érvényes arány, P(opt ∣ érv.), hardver/M1 karonként;
- horgony, SPAM.

## Karok (a terv_tm2 szerint, változatlanul)

| kar | r | λ | rámpa (Δγ; Δβ) | §8-elrendezés (gyűrűpozíciók) |
|---|---|---|---|---|
| T(2,3) c | 4 | – | (2,14; 0,23) | [2, 1, 4, 3, 5, 6, 7, 8] |
| T(2,3) d | 4 | 0,75γmax | (1,28; 0,65) | [6, 8, 7, 5, 4, 3, 2, 1] |
| L(4) c | 3 | – | (2,01; 0,235) | [3, 4, 5, 6, 1, 2, 7, 8] |
| L(4) d | 6 | γmax | (1,14; 0,77) | [3, 4, 2, 5, 1, 6, 0, 7] |

**Közös beállítások:**
- 12 qubites gyűrű: 51–52–53–54–55–59–75–74–73–72–71–58;
- `V3.transpile_pinned_all` (10 mag, a legkevesebb CZ);
- ALAP-ütemezés explicit 16 dt-s várakozásokkal (`pkg8.render8`);
- twirl, mérés-twirl és DD ki.

## Példányok és jobkiosztás

**Készletek:**
- **Régi:** a tm2 43 T(2,3)-példánya (seed 6000–6049 közül a megtartottak) és 43 L(4)-példánya (6000–6090).
- **Friss:** a projekt generátora és szűrője (`tm_core.select_instances_full`), ott folytatva, ahol a tm2 abbahagyta.
  - T(2,3): seed 6050-től az első 43 megtartott;
  - L(4): seed 6091-től az első 43 megtartott.

**Kiosztás** csoportonként (T és L külön):
- a 86 példányt seed szerint növekvő sorba rendezem;
- a k. példány (0-tól) páros k esetén az A, páratlan k esetén a B jobba kerül.

Így a régi és a friss példányok közel fele-fele oszlanak meg.

## Job-felépítés és méretezés

**Pubok jobonként:** SPAM csupa 0 és csupa 1 (2 × 512 lövés), a horgony, majd a karpubok. A horgony a `kodolas_8q\csomag\qpy\c8_r3__i1013.qpy`, bájtazonosan, 512 lövéssel.

**Karpubok sorrendje:**
- a példányok váltakozva követik egymást: T₀, L₀, T₁, L₁, …;
- a csoporton belüli k. példány két karja Williams-sorrendben fut: páros k-ra c, d; páratlanra d, c.

Ez jobonként 172 + 3 = **175 pub**.

**Lövésszám:** a legnagyobb 16-tal osztható érték, amellyel **mindkét job** becsült elszámolt ideje ≤ 22 s.
- Képlet: max(1,047·m + 3,95; 1,29·m); lövésenként 250 µs ismétlési késleltetés.
- A kapuhoz az áramkörhossz a §8-ISA-kból jön, a csomaghoz a megépített ISA-kból.
- Ha a csomag áramkörei hosszabbak, a lövésszám 16-os lépésekben csökken.

**Összesen:** ≤ 44 s.

## Kapu (a tm2 szabálya, változatlanul)

- **Jóslat:** a §8 M1-csővezetéke (`tm_noisy.one`, q1) mind a 172 példányon (a régi 86-ra a meglévő sorok).
- **Forgatókönyvek:** M1; alacsony (KM 0,82 → 0,62 log-lineárisan a CZ-ben, büntetőtagos 0,93); magas (0,91 → 0,74, 0,85).
- **Szórásmodell:** csoportonként σ² = Var_i(Δ_i, jósolt) + binomiális lövészaj + σ_extra², ahol **σ_extra = 3,13 pont** (terv_tm2).
- **Erő:** a fenti blokkolt SE-vel, a Welch-féle nemcentrális t-közelítéssel.
- **GO:** erő ≥ 70% az M1-nél **és** ≥ 50% az alacsonynál.
- **Leíró:** családtípusú KM-veszteség (KM lapos 0,68, büntetőtagos 0,89), és a tiszta M1-szórás.
- **NO-GO esetén** csomag nem épül.

## Csomag (GO esetén; `csomag_tm2b\`, a `csomag_tm1` mintájára)

**Jóslat:** M1 a 14. futás kalibrációjával a megépített ISA-kon.
- `..\csomag_tm1\runs\fetch_dc6nopeq4uuc73abt9b0\job_meta.json` `calibration_at_job_time`;
- SPAM a `counts_tm1.json`-ból.

A `predictions_tm2b.json` és a hashe a beküldés előtt készül. A jóslat leíró; a döntés a mért Δ_i-n alapul.

**Futtató:** `run_ibm_tm2b.py`.
- Módok: `--verify`, `--dry-run A|B` (FakeKingston), `--submit A|B`, `--fetch`.
- Fail-closed duplikációvédelem jobonként: helyi `runs\submit_{A|B}_*\submission.json` és szerveroldali tag.
- Tagek: `d2d_tm2b`, `d2d_tm2b_A` vagy `d2d_tm2b_B`, a jóslat hashe két tagban.
- A `submission.json` a `sampler.run` előtt íródik.
- `QiskitRuntimeService` csak a submit/fetch ágban importálódik.

**Kiértékelő:** `eval_tm2b.py`, önteszttel.
- Ítélet csak két teljes jobbal.
- Az egy-job leíró ág külön.
- Az öntesztben ellenőrzött esetek: rossz tag, rossz pubszám, rossz hash és rossz backend elutasítása, valamint befecskendezett ±I helyes ítélete.

**Hash-lista:** `hashes_tm2b.sha256`.

**Ebben a sessionben** csak a `--verify` és a FakeKingston `--dry-run` fut, mindkét jobra.

Gép, `QiskitRuntimeService`, `--submit`, `--real-backend`, hitelesítő adat és commit nincs.
