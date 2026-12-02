# terv3: cikkhű generátor (A) és mélységválasztás gépi korrekcióval (B)

2026-11-30. Hash: `terv3.sha256`.

**Mi volt ismert a terv előtt**
- A 14. futás eredménye (`HARDVER_EREDMENY_tm1.md`): Δ = −0,43 pont; a hardver/M1 arány a KM-karon 0,68, a büntetőtagoson 0,93.
- Az A-hoz egy szűrőpróba a cikkhű generátorral (1000–3000 seed, QAOA nélkül). Ezen kívül A-eredmény nem volt.
- B-hez új M1-sor nem volt. A meglévő M1-kiválasztó sorok (`noisy2_T4_4.json`) ismertek.

Gép, `QiskitRuntimeService` és commit nincs. Egyszerre legfeljebb 2 nehéz folyamat fut, mindegyik 1 szállal.

## A. A cikk paramétereivel újra az ideális D1

### Generátor

`tm_cikk.make_instance_paper`, a `nacfk.txt` 3. és 5. része szerint.
- **Párok:** 500 × 500 m, P ~ U(1; 10) W, **egy Rayleigh-fading páronként** (skála 1, [0; 1000]-ra vágva), α = 3,5.
- **β:** β_{k,ℓ,j} = P_k·f_k²/d_{kℓ}^3,5, **minden csatornán ugyanaz**.
- **Kvantálás:** **egyenletes (lineáris) min–max leképezés 1..5 egészekre**. **γ = 15** minden párra; λ₂ = 16.
- **Felhasználók** (a cikk nem adja meg):
  - a projekt α-feltevése marad: a két irány összege, mindkét irány külön kvantálva;
  - felhasználónként egy fading, csatornafüggetlen;
  - közös min–max a β és az α nyers értékein.
- **Seedfolyam:** `[seed, n, p, m, 11]`, seed a `SEED_START`-tól.

### Szűrő

Marad: a mohó nem optimális, és a p_rand kicsi.
- **A p_rand-küszöb 0,02·m! = 0,04.**
  - Csatornafüggetlen együtthatók mellett minden optimumnak van csatornacserés párja.
  - A 0,02-es küszöbbel az L(4) üres lenne: a legkisebb p_rand 2/81 = 0,025; a próbán 0/1000 maradt meg.
- **Elutasítási arány a próbán** (megtartva / próbált):

  | méret | 0,02-es küszöbbel | 0,04-es küszöbbel |
  |---|---|---|
  | T(2,3) | 5,9% | 10,5% |
  | T(2,4) | 47% | 47% |
  | T(4,4) | 97,5% | 97,5% |
  | L(4) | 0% | 0,8% |
  | L(5) | 3,3% | 4,1% |
  | L(6) | 4,8% | 5,3% |

  Az elutasítások zöme mohó-optimum: az együtthatók 73–90%-a 1.
- **A jelentés a tényleges szűrőnaplót közli.** Ha egy méret 20 000 seeden belül nem éri el a 40-et, a megtartottakkal fut, és jelzem. 30-nál kevesebb tesztpéldánnyal az a pár nem számolható.

### Futás

- **Méretek:** T(2,3), T(2,4), T(4,4), L(4), L(5), L(6); m = 2; 10 kiválasztó és 30 tesztpéldány.
- **Kód:** a változatlan `tm_select.py` (`--instances`, `--km`, `--pen-bin`) a cikkhű generátorral; kimenet `cikkhu\`.
- **Karok:**
  - KM (c), energiaszabályos rámpa, r = 1–6;
  - bináris büntetőtagos (d), λ-létra a kiválasztó példányokon (elsődleges).
- **Másodlagos, leíró:** d λ = 16-tal. Mivel γ = 15, ez a rács „gmax+1” pontja; a rámpa ehhez a λ-hoz tartozó saját energiaszabályos rámpa.
- **Döntés:** változatlanul a terv §6: D1 a három bináris párra, ρ, bootstrap-CI, címkék (`tm_analysis.py --dir cikkhu`).
- **Mellette:** S1 (kombinatorikus normálás), S2, S4, leíróként.
- **A D2 (one-hot) elmarad.**
  - A T(2,3) 13 qubites 2D λ-rácsa 4 szálon kb. 40 perc volt, az L(4)/L(5) one-hot 12–15 qubit.
  - 1 szálon, 2 folyamattal ez a 2–3 órás keretbe nem fér.

### Válasz

Páronként: ugyanaz-e az irány (KISEBB) és a normált S1-kép, mint a projekt generátorával. Ez összevetés, új döntési szabály nincs.

## B. Mélységválasztás gépi korrekcióval, T(4,4)

### Adat

- **Példányok:** a 30 T(4,4)-tesztpéldány.
- **Modell:** M1 = a `tm_noisy2` hangolómodellje, ugyanaz a kalibráció és elrendezés, mint a hangolásnál.
- **Új sorok:**
  - c r = 2 és r = 3;
  - d r = 2, λ = 0,5γmax (az M1-kiválasztás r = 2-n ezt adta: 1,46%).
- **Meglévő sorok:** c r = 4 és d r = 4 (0,25γmax).
- **A 86 csomagpéldány elmarad.** A CPU-keret nem engedi, és a csomag jóslata más csővezeték volt (13. futás kalibrációja, csomag-ISA).

### Korrekció

Szorzó a nyers M1 P(opt)-ra, példányonként, a sor saját CZ-számával.

**KM:** ln h_c a CZ lineáris függvénye, két ponton át: (282, h₂₈₂) és (840, h₈₄₀).

| forgatókönyv | h₂₈₂ | h₈₄₀ |
|---|---|---|
| alacsony | 0,82 | 0,62 |
| középső | 0,88 | 0,68 |
| magas | 0,91 | 0,74 |

- A 0,62–0,74 a mért 0,68 ± kb. 1 SE.
- **Más alak (érzékenység):** h_c lineáris ln CZ-ben, középső végpontokkal.
- **Szélső eset:** h_c = 0,68 laposan. Ez az, ha a többletveszteség a családé vagy az elrendezésé, nem a hosszé.

**Büntetőtagos:** h_d lapos, 0,85 / 0,89 / 0,93.

### Kimenet (leíró)

- Korrigált átlagok karonként.
- Párosított Δ a d_r4-hez képest, t-CI a példányokon. Az M1 determinisztikus, ezért a CI csak a példányszórást tükrözi.
- **Kiegyenlítő arány:** h_c* = h_d·P̄_d(r4)/P̄_c(r) minden r-re, a sávval összevetve.

### Olvasat

- **„Valószínűleg utolérte volna”:** ha a középső forgatókönyvben Δ ≥ 0.
- **„Megverte volna”:** ha ott a CI alsó határa is > 0.
- **Érzékenység:** felsorolom, mely forgatókönyvek fordítják meg az előjelet.

## Korlátok (előre)

- A KM-korrekció két pontból extrapolált: két különböző modell és méret (c8 282 CZ, T(4,4) 840 CZ).
- A 0,68 egyetlen futás egyetlen elrendezésén mért érték.
