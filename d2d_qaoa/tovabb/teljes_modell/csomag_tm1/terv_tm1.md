# tm1: a teljes modell KM- és büntetőtagos karja a gépen (előre rögzített terv)

2026-11-30. A csomag áramköreinek építése, a jóslat és minden tm1-hardveradat előtt készült. A hash a `terv_tm1.sha256`-ban van. Alap: `..\terv2.md` (`77ecda67…`), `..\terv_kieg2.md` (`edecdc83…`). A beküldés, a valódi dry-run és a review a szülő sessioné; ez a session nem küld be semmit.

## Kérdés és miért kell hozzá a gép

- **Kérdés:** a teljes cellás modellen (T(4,4): 4 hagyományos felhasználó, 4 D2D-pár, m = 2; bináris kódolás, 12 qubit) a gépen jobb-e a kényszermegőrző (KM) QAOA nyers P(opt)-ja a hangolt büntetőtagosénál?
- **Az M1 szerint** a 30 tesztpéldányon:

  | kar | nyers P(opt) |
  |---|---|
  | KM | 1,10% |
  | büntetőtagos | 1,11% |

  Δ = −0,01 pont [−0,27; +0,26].
- **A terv2 3. pontjának sávja** (hardver/M1 arány karonként 0,82–0,93): Δ_hw ∈ [−0,13; +0,11] pont.
- **A sáv tartalmazza a 0-t,** a szimuláció tehát nem dönti el az előjelet.
- **A sáv extrapolált:** a 0,82–0,93-at ≤ ~600 CZ-s áramkörökön mérték, a két kar itt 840 és 854 CZ.

## Karok

**`c_r4` (KM)**
- Felhasználói qubit: |+⟩, rx(−4β).
- Pár: `enc8.init_uniform3`, 3 szintű KM-keverő.
- Lineáris rámpa r = 4, (Δγ, Δβ) = (2,34; 0,26). Ez a T(4,4) ideális energiaszabályos rámpája (`..\sel_km.json`, belső).

**`d_r4` (büntetőtagos)**
- Ugyanaz a kód és dekódolás.
- λ = 0,25·γmax; |+⟩-kezdés, rx(−2β).
- Rámpa r = 4, (Δγ, Δβ) = (1,70; 0,76): az adott λ ideális energiaszabályos rámpája (`..\sel_penbin.json`, `per_lambda`, belső).

**Választás (`..\noisy2_T4_4.json`)**
- A konfigurációt a terv2 2. pontja szerinti M1-hangolás választotta a 10 kiválasztó példányon.
- A d λ-ja a kiterjesztett rács alsó szélén (0,25γmax) maradt; a terv ott megáll.

**Fordítás**
- Családonként rögzített logikai elrendezés (`..\noisy2\layouts.json`, `T4_4|c`, `T4_4|d`), ugyanazon a 12 fizikai qubiten: 51–52–53–54–55–59–75–74–73–72–71–58.
- `V3.transpile_pinned_all`: level 3, 10 mag, a legkevesebb CZ.
- Ütemezés ALAP, explicit 16 dt-s várakozásokkal (`pkg8.render8`).
- Twirl, mérés-twirl és DD ki.

**Költség** (az 1000-es kiválasztó példányon, `costs_tm1.json`):

| kar | CZ | időtartam |
|---|---|---|
| `c_r4` | 840 | 34,1 µs |
| `d_r4` | 854 | 31,8 µs |

## Példányok

- A teljes modell generátora és szűrője (mohó nem optimális, p_rand ≤ 0,02), (n, p, m) = (4, 4, 2), seed 5000-től sorban.
- **Megtartva az első 86: a 5000–5085 seedek mind** (86 próbált, 0 elutasított).
- Egyik sem szerepel a kiválasztó vagy a tesztkészletben (1000–1064). A teljes modell még sosem futott gépen.
- 22 példánynak több optimuma van. A P(opt) az összes optimális hozzárendelés valószínűségének összege.
- A lista: `instances_tm1.json`, teljes példányadatokkal és pontos statisztikával (független újragenerálással ellenőrizve).

## Méretezés és sorrend

- **Lövésszám:** 624 lövés karonként és példányonként. Ez a legnagyobb 16-tal osztható érték, amellyel a becsült elszámolt idő ≤ 40 s.
  - Képlet: max(1,047·modellidő + 3,95 s; 1,29·modellidő); a modellidőben lövésenként 250 µs ismétlési késleltetés.
- **Pubok:** 172 karpub + 1 horgony + 2 SPAM = **175 pub**, egy job.
- **Idő:** modellidő 30,76 s, **becsült elszámolt idő 39,7 s**. A végleges lövésszámot a manifest rögzíti a megépített áramkörökből; ha hosszabbak, legfeljebb 16-tal kevesebb.
- **Horgony:** a `kodolas_8q\csomag\qpy\c8_r3__i1013.qpy` bájtra azonosan, 512 lövés, leíró. Korábbi értékei a 10–13. futásban: 10,12 / 10,25 / 11,33 / 11,91%.
- **SPAM:** csupa 0 és csupa 1 a 12 qubiten, 2 × 512 lövés.
- **Sorrend:** Williams-féle kiegyensúlyozás 2 karra. A k. példány (0-tól) páros k-ra c, d sorrendben fut, páratlanra d, c.
- **Tag:** `d2d_tm1`.

## Döntési szabály (elsődleges)

- **Teszt:** Δ_i = P_c,i − P_d,i (nyers P(opt), korrekció nélkül), párosított kétoldali t-próba a 86 példányon (df = 85), α = 5%.
- **Kimenetek:**
  - „a KM jobb”: elutasítás, pozitív átlag;
  - „a büntetőtagos jobb”: elutasítás, negatív átlag;
  - „nincs kimutatható különbség”: nincs elutasítás. Ez nem ekvivalencia; a próba azt nem vizsgálja.
- **Teljesség:** minden pub a manifest pontos lövésszámával. Részleges vagy hiányos job: **nincs adat**.
- **Nincs** ismétlés, és nincs összevonás más futásokkal. Egy esetleges új mérés új, előre rögzített terv.
- **Leíró, ítélet nélkül:**
  - érvényes arány és P(opt ∣ érv.) karonként;
  - az átlagok aránya;
  - a hardver/M1 arány karonként a jóslathoz képest;
  - horgony, SPAM;
  - összevetés a lecsupaszított modell korábbi hardveres Δ-ival (8q3: +1,72; 8q4: +1,66 / +1,50 / +1,80 pont), összevonás nélkül.

## Terv-összevetés (terv2 4. pont): 2 × 86 kontra 4 × 43

A 4 × 43 elrendezés (T és L, c és d) csak akkor lenne elsődleges, ha a T-kontrasztra legalább 50% erőt adna. A sáv szélén (|Δ| = 0,13 pont) N = 43-mal ez 15–17%, tehát a feltétel nem teljesül, a teljes–lecsupaszított kontraszt erejétől függetlenül. **Elsődleges: 2 × 86.**

## Erőtábla (`power_tm1.json`)

**Feltevések**
- σ_Δ² = σ_b² + σ_shot².
- σ_b a Δ_i példányközi szórása az M1 tesztsorokban: 0,708 pont, illetve hardverre skálázva 0,875 × 0,708 pont.
- σ_shot = 0,553 pont, binomiális, 624 lövéssel, p = 0,875 × 1,10%.
- Párosított kétoldali t-próba, α = 5%.

| σ_b | N | Δ = 0 | 0,05 | 0,10 | 0,13 | 0,20 | 0,30 | 0,50 pont | MDE (80%) |
|---|---|---|---|---|---|---|---|---|---|
| 0,708 | 86 | 5% | 8% | 18% | 26% | 53% | 87% | ~100% | 0,27 pont |
| 0,620 | 86 | 5% | 9% | 20% | 30% | 60% | 91% | 100% | 0,25 pont |
| 0,708 | 43 | 5% | 7% | 11% | 15% | 30% | 57% | 95% | 0,39 pont |
| 0,620 | 43 | 5% | 7% | 12% | 17% | 34% | 64% | 97% | 0,36 pont |

**A csomag fő korlátja: kis erő.**
- 80% erővel csak a |Δ| ≥ 0,25–0,27 pontos különbséget mutatja ki. Ez a várható kb. 0,95%-os szint mellett kb. 25–30%-os relatív eltérés a két kar között.
- A sávon belüli |Δ| ≤ 0,13 pontnál az erő legfeljebb 30%.
- Az M1 által várt Δ ≈ 0-nál a legvalószínűbb kimenet „nincs kimutatható különbség”. Ez összhangban lenne az M1-gyel, de egyenlőséget nem bizonyít.
- A futás akkor ad új információt, ha a gép a két áramkörcsaládot az M1-hez képest legalább kb. 25%-kal eltérően rontja. Ezt a 11–13. futás nem mutatta: c8 0,82–0,91, b8 0,83–0,88.
- Hogy ez megér-e 40 s-ot, azt a szülő session dönti el.

## Jóslat

- **Modell:** M1, a 13. futás (`kodolas_8q\csomag4\runs\fetch_dc6aj6mq4uuc73abamk0`) `calibration_at_job_time` kalibrációjával és SPAM-jával (`counts_8q4.json`).
- **Mire:** a csomag ütemezett ISA-ján, a várakozásokkal, pubonként: nyers P(opt), érvényes arány, ideális P(opt), teljes eloszlás.
- **Rögzítés:** a `predictions_tm1.json` és a hash-e a beküldés előtt készül; a job-tagek tartalmazzák a hasht.
- **A jóslatot nem vonom össze a döntéssel:** a döntés a mért Δ_i-n alapul.

## Eszközök és ebben a sessionben futó lépések

**A csomag fájljai**
- `pkg_tm1.py`: `--costs`, `--instances`, `--power`, `--build`, `--predict`, `--freeze`.
- `run_ibm_tm1.py`:
  - módok: `--verify`, `--dry-run` (FakeKingston; 16 dt-s igazítás és target-ellenőrzés), `--submit`, `--fetch`;
  - fail-closed duplikációvédelem: helyi `runs/submit_*/submission.json` és szerveroldali `d2d_tm1` tag;
  - a `submission.json` a beküldés előtt íródik.
- `eval_tm1.py`: önteszttel.
- `hashes_tm1.sha256`.

**Ebben a sessionben** csak a `--verify`, a FakeKingston `--dry-run` (valódi backend nélkül) és az önteszt fut. `QiskitRuntimeService` nem hívódik.
