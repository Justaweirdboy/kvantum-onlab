# Terv: nehézség és költségkeret (rögzítve 2026-11-29 17:15, a fő futások előtt)

## 0. Amit a terv írásakor már láttam

Nem minden pre-regisztrált. Ezeket a terv előtt futtattam vagy olvastam:
- **Pilot ILP** (`pilot_ilp.log`, 6 példány, 60 s korlát, terhelt gépen):
  - Az alap linearizáció p = 24-től nem igazol: v2 p = 24, 30, 40, és az incumbens sem optimális.
  - Ugyanez + globális klikkvágások (`glob`): p = 40-ig igazol, legfeljebb 279 csomóponttal.
  - A háromszögvágás a modellben p ≥ 24-en lassabb. Ezért az erősített modell a `glob`, a háromszög csak az LP-korlátba kerül.
- **`qaoa_hard.json` kész:** r = 3, 4, 12, a 150 példányos nehéz családon. A q4, q12 és az 1-opt medence egyezik a tárolttal (0 eltérés). A w*-t még nem számoltam.
- **A hardx-kalibráció kész** (`hardx_instances.json`): p = 14–40, méretenként 10 példány, 98 próbából 8 elvetett mag („T nem burokcsúcs”). A hull-séta a kimerítő γ-t 15/15 példányon visszaadja (p = 8, 10, 12; `hardx_validate.json`).
- **NR-forrás:** Garcia és mtsai, IEEE COMST 2021 (arXiv:2102.04538), a helyi PDF-ből kinyert szöveg (lásd 3. rész).
- **Gépterhelés:** a testvérsessionök Python-folyamatai a terv írásakor kb. 100% CPU-t használnak (`Get-Counter`). A falióra-időket ezért nem értelmezem, csak a csomópontszámot és a kiértékelésszámot. Egy ILP-próbán a `process_time`/falióra arány 0,45 volt: a folyamat egyszálú, a többi a versengés.
- **A `cvxpy` telepítését a jogosultság-ellenőrzés megtagadta.** SDP helyett vágásos LP-korlát készül (a feladat ezt megengedi).

## 1. Példányok

| család | p | példány | forrás |
|---|---|---|---|
| v2 (szűretlen, **elsődleges bizonyíték**) | 6, 8, 10, 12, 15, 18, 21, 24, 30, 36, 40 | 10/méret, mag 2000–2009 | `d2d_v2.make_instance_v2(p, 2, mag)` |
| hard | 6, 8, 10, 12 | 30/méret | `hullam2/nehezseg/peldanykeszlet/` |
| hardx (**címkézett kiterjesztés**) | 14, 16, 18, 20, 24, 28, 32, 36, 40 | 10/méret | `nk_gen_hardx.py` |

- **A hardx a családhoz képest két ponton tér el:**
  - a γ a T(p) körüli burokdarab heurisztikus (tabus) megtalálásából jön, nem kimerítő felsorolásból;
  - az F1–F3 szűrő kimarad.
- **A hardx kiválasztása heurisztikafüggő:** a tabu által „nem burokcsúcsnak” talált magok kiesnek. Ezért a „heurisztika = igazolt optimum” állításhoz a v2 az elsődleges.
- A hardx-nál jelentem az elvetések számát, és azt, hogy az ILP-optimum hány példányon utasít el pontosan T(p) párt.
- A heurisztikák RNG-magja eltér a kalibrációétól.

## 2. Első rész: ILP mint nehézségi mérce (`nk_ilp.py` → `ilp_results.json`)

- **A modell:** x_kj ∈ {0,1} one-hot (j = 2 elutasítás), y_klj ≥ x_kj + x_lj − 1, 0 ≤ y ≤ 1.
  - **Alap (A):** ez önmagában.
  - **Erősített (B):** A + 2(p−1) globális klikkvágás: Σ_{k<l} y_klj ≥ q·Σ_k x_kj − q(q+1)/2, q = 1..p−1.
- **Megoldó:** `scipy.optimize.milp` (HiGHS, scipy 1.18.1), mip_rel_gap = 0, presolve be, BLAS 1 szál.
- **Elsődleges költségkeret: csomópontkorlát.** A-nál 5000, B-nél 10 000. Az időplafon (A 600 s, B 1800 s) csak biztonsági, de terhelt gépen kötni is fog. Rögzítem, melyik kötött.
- **Az A leállási szabálya:** az első olyan méret után, ahol a példányok legalább fele nem igazolt, még egy méret 3 példánnyal, utána az A leáll. A B minden példányon fut.
- **Rögzítem:**
  - státusz, csomópontszám, falióra- és CPU-idő, incumbens, duális korlát, rés;
  - LP-korlátok: naiv (= 0), glob, háromszög + glob;
  - a hard/hardx családon az optimum elutasításszáma.
  - A terhelést a futás elején és végén a `psutil` adja.
- **Az ILP a heurisztikáktól függetlenül, egy folyamatban, sorosan fut.** A heurisztikák (kiértékelésszámot mérnek, nem időt) párhuzamosan futhatnak.

## 3. Heurisztikák azonos kiértékelés-keretben (`nk_heur.py` → `heur_results.json`)

Kiértékelés = egy szomszéd költsége (a projekt konvenciója).

| módszer | beállítás | keret/példány |
|---|---|---|
| **1-opt újraindítás** | egyenletes véletlen kezdés, legjobb javítás (a `d2d_v2.local_search` lépés- és döntetlenszabálya; az önteszt 240/240 végállapot-egyezést ad) | ≥ 2·10⁶ kiértékelés vagy ≥ 200 találat (min. 4096 indítás) |
| **SA** | egylépéses, Metropolis, T geometrikusan f0·S0 → f1·S0 (S0 = átlagos \|Δ\|), L ∈ {10³, 10⁴, 10⁵} | 256 / 64 / 16 futás |
| **tabu** | teljes szomszédság, tabu-idő U[⌊p/8⌋, ⌊p/4⌋], aspiráció, véletlen döntetlen | 32 futás × min(2·10⁶/(2p), 20 000) iteráció |

- **Hangolás:** az SA (f0, f1)-ét a 3×3-as {0,3; 1; 3} × {0,01; 0,03; 0,1} rácson hangolom, L = 10⁴-en, külön v2-magokon (2100–2102, p = 24), a legkisebb átlagos legjobb költségre. A tabu-idő nincs hangolva.
- **Utólagos kiértékelés:** a futások a célérték nélkül mentik el a legjobb költséget (1-opt: a 20 legkisebb érték darabszámmal; SA: futásonként; tabu: logaritmikus kiértékelés-ellenőrzőpontokon). A találatot utólag az ILP-optimumhoz mérem.
- **TTS₉₉ kiértékelésben:**
  - 1-opt: E[kiértékelés/indítás] · n99(q);
  - SA: min_L (L+1) · n99(P_L);
  - tabu: min az ellenőrzőpontokon (1 + 2p·L) · n99(P(talált ≤ L)).
  - Mellette: P(találat ≤ 10⁶ kiértékelés).
- **Referencia:**
  - igazolt optimum (A vagy B), ha van;
  - különben a legjobb ismert érték (ILP-incumbensek és heurisztikák minimuma), külön jelölve.

## 4. Döntési kritériumok (1. rész)

- **K1, az egzakt megoldó elfogy:** p_X = a legkisebb p, ahol a példányok legalább 50%-a nem igazolt a keretben, X ∈ {A, B}.
- **K2, a heurisztika igazolhatóan optimális egy p-n:** minden igazolt optimumú példányon legalább egy heurisztika 10⁶ kiértékelésen belül eléri az optimumot. Mellette módszerenként a P(találat ≤ 10⁶) mediánja.
- **A döntő mennyiség:**
  - **p_d = p_A, ha ott K2 teljesül.** Az A ott elfogy, a heurisztika optimalitását a B igazolja.
  - **Ha a B-nek van p_B ≤ 40-e:** fölötte nincs igazolás. Ott csak a heurisztika legjobbja és a legjobb alsó korlát (háromszög + glob LP vagy a végső duális) közti rést jelentem.
  - **Ha a B p ≤ 40-ig nem fogy el:** „az erősített egzakt megoldó p ≤ 40-ig (≤ 120 qubit) nem fogy el”. Ez a távoli jelentés mércéje szerint (> 100 qubit) klasszikusan könnyű feladatot jelent a belátható gépméretekig.
  - Nagyobb p (50, 60) legfeljebb feltáró, a feladat tartományán kívül, és csak akkor, ha belefér.
- A v2 az elsődleges, a hardx kiterjesztés. A kettő eltérését külön megnevezem.

## 5. Második rész: költségegység-keret (`nk_wstar.py`)

Bemenet: a `qaoa_hard.json` (nehéz család, p = 4–12, 30 példány/méret, r = 3, 4, 12, ideális, a projekt rögzített rámpája).

- **KM QAOA:**
  - **elsődleges (a feladat szerinti képlet):** TTS = n99(q_r)·(w + 2);
  - **érzékenység:** (w + 1), az `iws_qaoa.md` 61. sora szerint, a sima KM-re. A két változat w*-ja pontosan 1-gyel tér el.
- **Hibrid (QAOA-minta + 1-opt):** TTS = n99(h_r)·(w + E_r), ahol h_r a medencetömeg, E_r a mintából indított 1-opt várható kiértékelésszáma, a kezdő kiértékeléssel.
- **1-opt újraindítás:** TTS = Eu·n99(basin), egzakt.
- **w\*:** az a w, amelynél a QAOA-TTS egyenlő az 1-optéval. Másodlagos referencia a legjobb heurisztika TTS-e (1-opt, SA, tabu), a 3. rész futásaiból.
- **Aggregálás:** példányonkénti medián [IQR], és a P-k átlagával összevont érték. Az összevonást a könnyű példányok uralják, ezt jelzem.
- **Ellenőrzés:** az `iranyok_algoritmus.md` 2(a) táblája (r = 12: 16 / 31 / 35 / 5 / 11; r = 4: 4,7 / 5,2 / 3,2 / < 0 / < 0). Megnézem, melyik konvenció adja vissza.
- **Valódi w:** t_lövés / t_kiért.
  - t_lövés = 0,29–0,34 ms (`merokeret.md`: elszámolt QPU-idő, sor- és fordítási idő nélkül, tehát alsó becslés).
  - A t_kiért-et a 6. rész méri, a projekt Python-kódjával és vektorizáltan.
- **Döntés:** a KM (vagy a hibrid) egy (p, r) pontban akkor versenyképes, ha a medián w* > w_valódi. A vektorizált t_kiért-tel számolok (ez a szigorúbb klasszikus mérce), a projekt kódjával is megadom.
- **Grover-mérce:** P = sin²((2r+1)·asin(√(n_opt/3^p))), a valódi n_opt-tal (1 vagy 2). Mellette a max_{r' ≤ r} (a kis p-n a rögzített r túllő) és az n_opt = 1 változat, az előző jelentéssel való összevetéshez.

## 6. Harmadik rész [spekulatív]: ütemezési ablak (`nk_ablak.py`)

- **Időmérés:** 1-opt-indításonként és kiértékelésenként, p ∈ {4, 6, 8, 12, 16, 24, 32, 40}, egy szálon.
  - Két kód: a projekt `d2d_v2.local_search` (+ `d2d_qaoa.assign_cost`), és a vektorizált `nk_common.one_opt`, 1-es és 1024-es köteggel.
  - Az 5 ismétlés minimumát veszem (versengéssel szemben robusztus), és naplózom a terhelést.
- **Mi fér 1 ms-ba:**
  - az indítások száma, és a 99%-os sikerhez kellő indítás (a 3. rész q-jából);
  - QPU-ból legfeljebb kb. 3 lövés (1 ms / 0,3 ms). Ez felső korlát: elszámolt idő, sor, fordítás és jobköltség nélkül.
  - A siker 1 ms alatt: 1 − (1 − q_r)³.
- **NR sidelink, ami ellenőrzött** (Garcia és mtsai, COMST 2021, a TS 38.214 §8.1.4-re hivatkozva):
  - a slot a legkisebb SL-ütemezési egység, mini-slot nincs;
  - a slot hossza 1 ms a 15 kHz-es SCS-nél, és az SCS-sel arányosan rövidül;
  - Mode 2 választási ablak: [n+T1, n+T2], ahol T1 ≤ T_proc,1 = 3/5/9/17 slot (15/30/60/120 kHz), T2min ∈ {1, 5, 10, 20} ms és T2 ≤ PDB;
  - a PQI 91 PDB-je 3 ms.
- **[nem ellenőrzött]:**
  - a Mode 1 (gNB-ütemezett, központi kiosztás) időzítése;
  - maga az „1 ms-os döntési ablak”;
  - a 2^−μ képlet, amely a kinyert szövegből kiesett. Csak a „1 ms alkeret, nagyobb SCS → rövidebb slot” mondat maradt meg.
