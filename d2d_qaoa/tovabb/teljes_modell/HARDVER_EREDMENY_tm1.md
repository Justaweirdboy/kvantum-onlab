# A cikk teljes modellje a gépen: KM kontra büntetőtagos (tm1), 14. kingstoni futás (2026-11-30 14:38)

A „teljes modell” itt a cikk célfüggvénye és kényszerei, a projekt saját példánygenerátorával (az eltérések: `teljes_modell.md` 8. rész).

## A futás

- **Job:** `dc6nopeq4uuc73abt9b0`, ibm_kingston, egyetlen job.
  - 175 pub, 108 864 lövés.
  - Runtime-twirl, mérés-twirl és DD kikapcsolva; a ténylegesen beállított opciók naplózva (`csomag_tm1\runs\submit_20261130_143837\submission.json`).
- **Kérdés:** a cikk teljes cellás modelljén (4 hagyományos felhasználó, 4 D2D-pár, m = 2; bináris kódolás, 12 qubit) a gépen jobb-e a kényszermegőrző (KM) QAOA nyers P(opt)-ja a hangolt büntetőtagosénál? A teljes modell ezelőtt sosem futott gépen.
- **Karok,** ugyanazon a 12 fizikai qubiten, példányonként váltakozó sorrendben, karonként 624 lövéssel:

  | kar | felépítés | CZ | időtartam |
  |---|---|---|---|
  | `c_r4` (KM) | 3 szintű KM-keverő a párokon, rx a felhasználókon, r = 4 | 840 | 34,1 µs |
  | `d_r4` (büntetőtagos) | X-keverő, λ = 0,25·γmax, r = 4 | 854 | 31,8 µs |

  - Horgony: 1013 c8, 512 lövés; SPAM 2 × 512.
- **A karok kiválasztása:** zajos (M1) hangolással, 10 kiválasztó példányon (`..\teljes_modell.md` 7. rész). A büntetőtagos λ-ja a kiterjesztett rács alsó szélén maradt.
- **Példányok:** 86 új (seed 5000–5085). Mind a 86 átment a szűrőn; 22 példánynak több optimuma van, ezeknél a P(opt) az optimumok összege.
- **QPU-idő:** 34 s (a becslés 39,7 s volt). A keret 520 → 554 s, a 28 napos gördülő ablakból **46 s maradt**.
- **Előregisztráció:**
  - terv `026fe921…` (az áramkörök előtt), kiegészítések `5a145646…` és `fae2c756…` (az utóbbi a befagyasztás után, minden gépi adat előtt);
  - jóslat: `predictions_tm1.json`, `bf6fd218…`;
  - tagek: `d2d_tm1`, `psha_a_bf6fd218…`, `psha_b_…e9e7`;
  - a 363 hash-elt fájl a beküldés és a lekérés előtt is egyezett.
- **Hogyan ment be:** éjjel a szülő session a kis várható erő miatt nem küldte be (NO-GO). Reggel a felhasználó a beküldés mellett döntött. Előtte: független review („beküldhető”), valódi targetes dry-run (175 pub, a 16 dt-s rácson kívüli várakozás 0, becslés 39,68 s), keretlekérdezés (80 s), tag-ellenőrzés (0 korábbi `d2d_tm1` job). A beküldés után a szerveren pontosan egy `d2d_tm1` job volt.
- **Kiértékelés:** az előre rögzített `eval_tm1.py`, változtatás nélkül. Kimenet: `csomag_tm1\runs\fetch_dc6nopeq4uuc73abt9b0\eredmeny_tm1.json`. A lekérés `problems` listája üres.

## Döntés (párosított kétoldali t-próba a példányokon, N = 86, df = 85, α = 5%)

| Δ = P_KM − P_büntetőtagos, nyers P(opt) | átlag | szórás | 95% | t | p | ítélet |
|---|---|---|---|---|---|---|
| | **−0,43 pont** | 0,84 | [−0,61; −0,25] | −4,77 | 7,6·10⁻⁶ | **a büntetőtagos jobb** |

- 20 példányon Δ > 0, 58-on Δ < 0, 8-on egyenlő.
- A t-próbát a példányonkénti értékekből scipy-val is újraszámoltam, egyezik.
- **A karhozzárendelés ellenőrizve:** mind a 86 példányon a mért eloszlások a helyes karhoz rendelve valószínűbbek a jóslat eloszlásai alatt, mint felcserélve (log-likelihood-különbség mediánja 106). Az előjel tehát nem pubcsere.

## Összevetés az előre rögzített jóslatokkal (leíró, a döntésen kívül)

A csomagpéldányokra vonatkozó jóslatok a `terv_tm1_kieg2.md`-ben vannak, minden gépi adat előtt rögzítve. Az `eval_tm1.py` kiírásában szereplő +0,24 / +0,35 pont és a [−0,13; +0,11] sáv a 30 tesztpéldányra vonatkozik; ezek is a CI-n kívül esnek.

| jóslat | Δ | a mért CI tartalmazza? |
|---|---|---|
| M1 (a 13. futás kalibrációjával, a csomag ISA-ján) | −0,17 pont | nem (a mért z = −2,9 a jóslathoz képest) |
| CZ-túlélési görbe | +0,075 pont | nem |
| görbe × 0,7 | +0,053 pont | nem |
| a terv2 szükségességi sávja a csomagpéldányokon | [−0,28; −0,02] | a mért átlag a sáv alatt van |

- **A mért különbség az M1-nél is nagyobb, ugyanabban az irányban.** A CZ-túlélési görbe (azonos CZ-nél azonos túlélés a két családnak) ezen a futáson nem áll meg: a szintet is túlbecsülte (1,85% és 1,78% jósolt, 0,74% és 1,17% mért), nem csak a különbséget.
- **Az éjszakai NO-GO erőszámítása utólag félrevezetőnek bizonyult:** mindkét jóslat a valódinál sokkal kisebb különbséget várt, így a futás ereje a ténylegesnél kisebbnek látszott.

## Leíró eredmények

| | c_r4 (KM) | d_r4 (büntetőtagos) |
|---|---|---|
| nyers P(opt), példányátlag (szórás) | **0,74%** (0,65) | **1,17%** (0,82) |
| min. / max. példány | 0 / 3,4% | 0 / 3,7% |
| érvényes arány | 57,0% | 60,1% |
| utószűrt P(opt) | 1,29% | 1,95% |
| M1-jóslat, nyers | 1,09% | 1,26% |
| **hardver / M1** | **0,68** | 0,93 |
| ideális P(opt) | 7,29% | 7,10% |
| hardver / ideális | 0,10 | 0,17 |

- **Az átlagok aránya** KM / büntetőtagos = 0,63.
- **Triviális alapvonalak:** egy véletlen megengedett hozzárendelés átlagosan 0,11%, egy egyenletes véletlen bitsztring 0,03% eséllyel optimális. Mindkét kar ezek fölött van.
- **Az érvényes arány** mindkét karon kb. 9–10 ponttal a jóslat alatt van (66,6 → 57,0% és 69,2 → 60,1%); az egyenletes véletlen bitsztringé 31,6% (1296/4096).
- **A horgony** (1013 c8, 282 CZ) 14,26%, 512 lövéssel (SE kb. 1,5 pont). Korábban 10,12 / 10,25 / 11,33 / 11,91% volt, az M1-jóslat 9,47%. A gép a rövid áramkörön tehát nem volt rosszabb állapotban, mint a 10–13. futásban.
- **SPAM:** átlagos átfordulás 0,8% (csupa 0) és 1,9% (csupa 1).
- **Példányszinten,** utólag számolva, a mért Δ_i és az M1-féle Δ_i korrelációja 0,32, az ideális Δ_i-é 0,37.

## Mit jelent

1. **T(4,4)-en, 12 bináris qubiten, r = 4-gyel, kb. 850 CZ-nél a gépen a hangolt büntetőtagos kar jobb volt a hangolt KM-karnál** (0,63×). Ez a projekt első gépi mérése a cikk teljes modelljén.
   - A csak párokból álló modellen a KM a gépen jobb volt: one-hot kódban (7. futás, 3,2–5,9×), és 8 qubites bináris kódban is (12–13. futás, kb. 1,3×; a KM-kar 282 CZ).
   - **A modell, a méret és a mélység hatása itt nem választható szét.** A lecsupaszított modell 12 bináris qubiten, kb. 850 CZ-nél nem futott a gépen, a teljes modell pedig kisebb méreten nem; a tm1 csomag kérdése nem a teljes kontra lecsupaszított volt (terv2 3. pont).
   - Az ideális szimuláció szerint a KM előnye a teljes modellen kisebb; ezzel a gépi eredmény összefér, de a fordulást a gépen önmagában nem tulajdoníthatjuk a modellnek.
2. **A KM-áramkör a gépen sokkal többet vesztett, mint amit az M1 vár.** A hardver/M1 arány 0,68, míg a büntetőtagosé 0,93; a 10–13. futásban mindkét családnál 0,82–0,93 volt (≤ 764 CZ).
   - Azonos CZ-szám mellett (840 és 854) a KM túlélése (hardver/ideális) 0,10, a büntetőtagosé 0,17. A CZ-szám tehát önmagában nem magyarázza a gépi veszteséget; a különbség a családtól és/vagy a logikai elrendezéstől (a két kar más éleken más CZ-számmal fut) jöhet.
   - **A kalibráció változása nem magyarázza** (utólagos, 0 s-os ellenőrzés): a kalibráció szerinti élenkénti CZ-hibákkal súlyozva a KM-kar várható túlélése a 13. futás óta ×1,03-mal javult, a büntetőtagosé ×0,97-tel romlott. A kalibrációban nem szereplő hibákat (koherens hiba, áthallás) ez nem fedi.
   - [2026-11-30, utólag, 0 s-os utóelemzések: a hibaminta-elemzés (`hibaminta_tm1/hibaminta_tm1.md`) szerint a KM többletvesztesége két pár-regiszteren koncentrálódik (a hardver–M1 marginális eltérés átlaga KM 0,076, büntetőtagos 0,052; a felhasználói qubiteken nincs különbség), az optimum közeli tömeg fogy el jobban (P(távolság ≤ 1) hardver/M1: 0,71 és 0,88); az érvényes arány és az érvénytelen kód mindkét karon egyformán romlik; a kiolvasási korrekció a viszonyon nem változtat (−0,43 → −0,48 pont).]
   - **Az okot nem mértük.** Jelöltek: a KM-kar 2,3 µs-mal hosszabb; a 3 szintű keverő más kapuszerkezetet ad, amelynek koherens hibái másként halmozódhatnak; az elrendezés más éleket terhel. Ezek feltevések.
3. **Az M1 relatív jóslata itt először tévedett jelentősen** (−0,17 pont jósolt, −0,43 pont mért, z = −2,9). A ≤ 764 CZ-s 8 qubites karokon a KM–büntetőtagos különbséget átlagosan 0,1 ponton belül adta. Ezen a futáson, kb. 850 CZ-nél, az M1 a KM-kar gépi veszteségét alulbecsülte; hogy ez a családnak, az elrendezésnek vagy a hossznak szól, nem tudjuk.
4. **A beszámoló fő állítása így pontosodik:** a KM a lecsupaszított (csak párokból álló) modellen a gépen is jobb volt (≤ 282 CZ-s KM-karral); a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. Hogy ebből mennyi a modell és mennyi a méret vagy a mélység hatása, ez a futás nem dönti el. [15. futás, 2026-12-01: 8 qubiten a teljes modellen a KM nem volt rosszabb (+0,39 pont [−0,34; +1,12]), a felhasználók hatása nem volt kimutatható (`HARDVER_EREDMENY_tm2b.md`).]
5. **Kvantumelőnyt ez nem jelent.** Ezen a méreten a lokális keresés és az SA lényegesen jobb, mint bármelyik QAOA-kar (`..\teljes_modell.md` 5. rész).

## Korlátok

- [2026-11-30, utólag, 0 s-os utóelemzések: a cikk saját generátorával (állandó γ = 15, egyenletes 1..5 kvantálás, páronként egy fading; `cikkhu_es_melyseg.md` A) az ideális D1 ugyanaz: KISEBB mindhárom páron (0,85 / 0,79 / 0,81), kombinatorikusan normálva mindhárom NAGYOBB; a cikkhű példányok könnyebbek és degeneráltak, ezért csak az irány vihető át.]
- **Egy nap, egy gép, egy méret** (T(4,4)), mindkét karon egy mélység (r = 4). Egy generátor egy családja; a generátor a cikkétől eltér (`..\teljes_modell.md` 8. rész).
- **A KM mélységét az M1 választotta, és az M1 éppen a KM gépi veszteségét becsülte alá.** Egy sekélyebb KM (pl. r = 2, 393 CZ) a gépen jobban szerepelhetne, mint az r = 4; ezt nem mértük. Az ítélet tehát a hangolt r = 4-es KM-re szól, nem a KM-re általában. [2026-11-30, utólag, 0 s-os utóelemzések: gépi korrekcióval becsülve (`cikkhu_es_melyseg.md` B, 30 tesztpéldány) egy sekélyebb KM (r = 2: 393 CZ, r = 3: 606 CZ) sem érte volna utol a d_r4-et (középső forgatókönyv −0,17 és −0,16 pont; a pontbecslés egyik forgatókönyvben sem pozitív); becslés, nem mérés.] [15. futás, 2026-12-01: a korrekciós görbe gyengült: a 15. futásban a teljes modell KM-karja 408 CZ-n hardver/M1 = 0,95 [0,90; 1,02] volt, a görbe szerinti 0,83–0,87 fölött; a becslés ezért kevésbé megbízható (8 vs 12 qubit).]
- **A büntetőtagos λ-ja a rács szélén van;** a büntetőtagos a gépen még jobb is lehetne.
- **Utólagos összevetések:** a jóslatokkal való összevetés és a családhatás értelmezése leíró, nem előre rögzített döntés.
- **A sorrend** (terv → jóslat → beküldés) helyi fájlidőkön és hasheken alapul, külső időbélyeg nincs. A `terv_tm1_kieg2.md`-t sem a tagek, sem a `hashes_tm1.sha256` nem köti; saját hash-e van.
- **A review nem blokkoló megjegyzései:**
  - a „nincs adat” ág a fetch → eval úton nem érhető el (hiányos jobnál a lekérés leáll; itt nem fordult elő);
  - a `max_execution_time` 100 s volt, a megmaradt keret 80 s; a tényleges idő 34 s lett;
  - az `eredmeny_tm1.json` `test.verdict` mezőjében a magyar ékezetek kódolása hibás, a felső szintű `verdict` mező helyes.

## A beszámolóba

A cikk teljes cellás modelljét (a cikk célfüggvényével és kényszereivel, a projekt példánygenerátorával) egyszer a gépen is lefuttattuk, 12 bináris qubiten, 86 új példányon, mindkét karon r = 4 réteggel, kb. 850 CZ-vel (14. kingstoni futás). Az előregisztrált párosított próba szerint itt a hangolt büntetőtagos QAOA nyersen jobb volt a kényszermegőrzőnél: 1,17% és 0,74%, Δ = −0,43 pont [−0,61; −0,25]. Ez erősebb, mint amit a zajmodell (−0,17 pont) vagy a CZ-túlélési görbe (+0,08 pont) jósolt. A KM-áramkör a gépen a zajmodellhez képest sokkal többet vesztett (0,68 vs 0,93), azonos CZ-szám mellett is; a kalibráció változása ezt nem magyarázza. A KM gépi előnyét így a lecsupaszított modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, ezen a méreten és mélységen nem állt meg, de hogy ebből mennyi a modell és mennyi a méret hatása, ez a futás nem választja szét. Egy nap, egy méret, a zajmodell által választott mélységgel; kvantumelőnyről nincs szó.
