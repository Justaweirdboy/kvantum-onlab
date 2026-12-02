# Előre rögzített terv: átlagtér-QAOA és a QAOA-kimenet korrelációs rendje (2026-11-29)

A fő futások előtt írtam. Az eddig lefutott ellenőrzések (`ak_precheck.py` → `precheck.json`, `precheck.log`) a fő kérdésekhez nem adnak számot.

**Kérdés:** miért nincs előnye a KM-QAOA-nak ezen a D2D-feladaton? Mennyi korrelációt hordoz a kimenete, és mennyibe kerül ezt klasszikusan pótolni?

## 0. Amit a terv előtt ellenőriztem

- **Csatolás nélkül az átlagtér pontos.** β = 0, p = 4 és 6, r = 3/12/32/64, négy rámpa: a teljes eloszlás legnagyobb eltérése 6,4·10⁻¹⁶. A vektorizált keverő azonos a `Sim.mixer`-rel.
- **A korábbi próba számai pontosan visszajönnek** ugyanazzal a beállítással (projektrámpa r = 12):
  - p = 8, i00–i19: pontos 3,46%, átlagtér 0,88%;
  - p = 8, i10–i19: pontos 3,34%, szorzat 0,24%, Chow–Liu 1,18%;
  - p = 10, i10–i17: 0,82 / 0,06 / 0,26%.
- **A hardveres dekódolás helyes.** 31 KM r = 3 áramkör: a tárolt `p_opt_post` és `ideal.p_opt` 2·10⁻¹⁶-on belül visszajön, a v3-rámpával (dg = 2,01, db = 0,235).
- **Az ideális pontos/szorzat hányados p = 4, r = 3-on:** medián 2,67 (1,95–3,30). A hardveres kérdésnek tehát van ereje. A pontos/fa hányados medián 1,03, vagyis p = 4-en a fa szinte mindent megfog.
- **Az IWS-clamp plafonja.** ε = 0,2-vel vágott regiszterenkénti (vagy feltételes) eloszlás egy kiosztásra legfeljebb (1−ε)^p-t tehet:
  - p = 12-n ez 6,9%;
  - az IWS-példányok optimumszámával átlagban legfeljebb 13,7%.

## 1. Átlagtér-QAOA

### Példányok

- A nehéz család (`hullam2/nehezseg/peldanykeszlet/`) p = 6, 8, 10, 12-n, méretenként 30 példány.
- **Kiválasztó:** i00–i09 (10 példány). **Teszt:** i10–i29 (20 példány).
- Az i20–i29 részt a korábbi próba nem látta (az i00–i19-et használta p = 8, 10-en). Ezt külön is közlöm.

### Módszerek

- **Pontos KM-QAOA:** `d2d_scale.Sim`, lineáris rámpa, r = 12, 32, 64.
  - Referenciasor: a projekt rögzített rámpája (`results_scale/scale_m2.json`), hangolás nélkül.
- **Átlagtér-QAOA:** szorzatállapot, regiszterenként egy 3 komponensű komplex vektor.
  - A költségréteg fázisa exp(−i g h_kc/scale), ahol h_kc = Σ_l W_klc n_lc + γ_k[c = m]. Ez ⟨C⟩ gradiense, vagyis a szorzatállapotú TDVP effektív tere.
  - Utána ugyanaz a 3×3-as soros gyűrűkeverő jön, mint a pontosban.
  - Mélységek: D ∈ {k·r : k ∈ {¼, ½, 1, 2, 4, 8, 16, 32, 64}, r ∈ {12, 32, 64}}, ez 20 mélység 3 és 4096 között. Mindegyik saját hangolást kap.
- **Kontroll: Potts átlagtér-hőkezelés** (Peterson–Söderberg).
  - v_k = softmax(−h_k/(T·scale)), soros (Gauss–Seidel) frissítéssel; egy söprés p regiszterfrissítés.
  - T geometrikusan megy T0 → T1, egyenletes indulással.
  - A söprésszám ugyanaz a D halmaz, mint az átlagtér mélysége.
- **Kimenet:** az átlagtér és a Potts-MFA eloszlása a végső marginálisok szorzata. A P(opt)-ot az optimum-kiosztásokból számolom.

### Rámpaválasztás (egy szabály, egy kereső mindhárom módszerre, mélységenként külön)

- **Elsődleges szabály (E):** az átlagos ⟨C⟩/⟨C⟩_W minimuma a 10 kiválasztó példányon. Ez a projekt v3-szabálya, és optimumot nem használ.
- **Másodlagos szabály (Q):** az átlagos P(opt) maximuma a kiválasztó példányokon. Csak érzékenységi elemzésre használom.
- **Kereső** (`ak_lib.log_search`):
  - 11 × 11-es log-rács:
    - QAOA: dg = 0,25·√2^i (0,25–8), db = 0,02·√2^j (0,02–0,64);
    - Potts: T0 = 0,02·2^i (0,02–20), T1 = 0,001·2^j (0,001–1).
  - Ha a legjobb pont a rács szélén van, az ablak oda tolódik, legfeljebb 4-szer. A végső peremhelyzetet naplózom.
  - Utána két 5 × 5-ös finomítás jön, a lépés négyzetgyökével, majd negyedik gyökével.

### Döntő mennyiség: k*

- **Definíció.** k*(p, r) a legkisebb D/r, amelynél az átlagtér teszt-átlagos P(opt)-ja eléri a pontos QAOA teszt-átlagos P(opt)-ját r-en. Mindkettő az elsődleges szabállyal van hangolva.
  - Az első átlépésnél a két szomszédos mélység között log D-ben lineárisan interpolálok.
  - Ha D = 64·r-ig sem éri el: jobbról cenzúrázott (k* > 64).
  - Ha már D = 3-on eléri: balról cenzúrázott (k* ≤ 3/r).
- **Bizonytalanság:** bootstrap a tesztpéldányokon, 2000 ismétlés, p-nként függetlenül.
  - A pontos és az átlagtér görbéje együtt mozog, mert ugyanazokat a példányokat húzom.
  - A cenzúrázott ismétlés értéke log₂k = log₂64 + 1.
- **Példányonkénti változat:** k_i a legkisebb D/r, amelynél q_MF,i(D) ≥ q_pontos,i(r). Ennek mediánját és az elért példányok arányát közlöm.
- **Trend:** log₂k* OLS-meredeksége p-ben (b), bootstrap 95%-os CI-vel.
  - **„nő”:** a CI alsó határa > 0, és a pontbecslés szerint k* p = 6 → 12 között legalább 4-szeresére nő (6b ≥ 2).
  - **„nem nő”:** a CI felső határára 6b ≤ 1, vagyis p = 6 → 12 között legfeljebb kétszeres növekedés.
  - **Egyébként „eldöntetlen”.**
  - Az ítélet r-enként külön születik.
    - Összesítve „nem nő”, ha legalább két r-en „nem nő”, és egyiken sem „nő”.
    - Összesítve „nő”, ha legalább két r-en „nő”, és egyiken sem „nem nő”.
    - Különben eldöntetlen.
- **Értelmezés.**
  - „Nem nő”: ezen a családon az ideális KM-QAOA P(opt)-ja konstans mélységszorzóval pótolható szorzatállapotú dinamikával. Ennek költsége O(D·p²) a pontos O(r·3^p)-vel szemben.
  - „Nő”: a pontos QAOA a p-vel növekvő előnyt hordoz a szorzatállapottal szemben.
- **Ugyanígy a Potts-MFA-ra (k*_MFA).** Mellé jön egy páros összevetés azonos mélységen: átlagtér-QAOA − Potts-MFA P(opt), a tesztpéldányokon.
- **Kontextus:** az 1-opt medence a példányfájlokból (`basin_opt_uniform_start`).
- **Előre ismert korlátok:**
  - 20 tesztpéldány és 4 méret kevés erőt ad.
  - A család T(p)-je p-vel változik (2, 2, 3, 4 elutasított pár).
  - Az átlagtér várhatóan „mindent vagy semmit” ad, így az átlagos P(opt)-ja lényegében a megoldott példányok aránya.

## 2. A QAOA-kimenet korrelációs rendje

- **Adat:** a tesztpéldányokon (i10–i29) a pontos QAOA-eloszlás r = 12, 32, 64-en, az elsődleges szabállyal hangolt rámpán. Mellé a projektrámpa r = 12-n, a korábbi próba összevetéséhez.
- **Modellek:**
  - szorzat (a saját marginálisokból);
  - Chow–Liu-fa (páronkénti kölcsönös információ, maximális feszítőfa);
  - páros max-entrópia (minden pár marginálisa, IPF a teljes 3^p táblán);
  - harmadrendű max-entrópia (minden hármas; p ≤ 10, p = 12-n csak ha időben belefér);
  - pontos.
- **IPF-megállás:** a legnagyobb marginális-hiba < 10⁻⁹, vagy 2000 söprés. Az elért hibát közlöm.
- **Mérőszám:** P(opt) modellenként, és φ_m = átl_i log(P_m/P_szorzat) / átl_i log(P_pontos/P_szorzat). Ez azt mutatja, a log-nyereség mekkora részét fogja meg a modell.
  - A degenerált optimumú (n_opt > 1) példányokat külön is közlöm, mert ott a szorzatmodellt a multimodalitás magában is bünteti.
- **Döntés:**
  - φ_fa < 0,5: „a nyereség nagy része fánál magasabb rendű”;
  - φ_páros ≥ 0,8: „a páros (hurkos) modell elég”;
  - φ_páros < 0,8 és φ_hármas ≥ 0,8: „harmadrendű kell”;
  - egyébként: „ennél is magasabb rendű”.

## 2b. Fa-alapú EDA: az IWS-QAOA klasszikus kontrollja

- **Példányok és beállítások:** az IWS sajátjai (`iws_run.instances_for`):
  - p = 4-en a v3 tesztpéldányok, p ≥ 6-on a v2 magok 2000–2019 (20 példány);
  - M = `M_OF_P[p]`, T = 8, ε = 0,2, β_T = 15, 4 húzás, egyenletes kezdés.
  - A célpálya ugyanezeken a példányokon készült, nem a nehéz családon.
- **Frissítés:** ugyanaz a Boltzmann-súlyozás, exp(−β_T(C − C_min)/Δ) a mintákon.
  - **Chow–Liu-fa:** a súlyozott páros táblák MI-jéből, gyökér a 0. regiszter.
  - **MIMIC-lánc:** az első csúcs a legkisebb entrópiájú, utána mindig a legkisebb feltételes entrópiájú.
  - A feltételes sorokat és a gyökér marginálisát [ε/2, 1−ε]-ra vágom, majd normálom. Ez az IWS `clamp_norm`-jának megfelelője.
  - Ha egy szülőérték súlya 0, a gyerek saját (vágott) marginálisát használom.
- **Modellek:**
  - szorzat: ez az r = 0 EDA visszaadása ugyanazzal a mintavevővel és RNG-vel; a tárolt pályákat pontosan vissza kell adnia;
  - Chow–Liu;
  - MIMIC;
  - mindhárom 1-opt-javítással is, mint az r = 0 + 1-opt.
- **Elszámolás** (mint az `iws_eda_analyze.tts_eda`; átmásolva, nem importálva):
  - TTS99 = költség · ln 0,01 / ln(1−s), ahol s_T = 1 − Π_{t<T}(1−P_t)^M;
  - iterációnkénti költség M·(w_d + 2), w_d = 1 (klasszikus húzás);
  - javítással c0 + T·M·(w_d + 1) + a javítás kiértékelései;
  - T* ∈ 1..8.
- **Elsődleges kritérium: TTS99.**
  - A fa-EDA és az IWS r = 12 összevetése (p = 12-n az IWS TTS-e 599, w = 1).
  - A w* küszöb, amely fölött a fa-EDA jobb. Az IWS TTS-ét a tárolt pályáiból számolom w függvényében.
  - Másodlagos: a P(opt)-pálya.
- **Előre ismert korlát:** a 0. pont szerint ε = 0,2-vel a 69,8%-os pálya klasszikus modellel elérhetetlen. Ez a clamp következménye, nem a modellrendé.
- **Érzékenység:**
  - ε = 0,02 a szorzat- és a famodellre is (plafon 0,98^12 = 78%);
  - T = 30 iteráció.
- **Döntés:**
  - „A fa-EDA eléri az IWS r = 12-t”, ha ε = 0,2-vel TTS99(w = 1) ≤ az IWS-é.
  - „Modellrend-kérdés”, ha ε = 0,02-vel a fa-EDA T ≤ 8-ig eléri a ≥ 69,8%-os P(opt)-t vagy az IWS TTS-ét, a szorzat-EDA pedig nem.

## 2c. Ugyanez a bontás a hardveres countsokon

- **Futások:**
  - 6. kingstoni futás: `results_hw5/hw/runs/submit_20261124_150528` (job dc2pj9ts2omc738cdalg). Az ottani eval-md „ötödik futás”-nak hívja.
  - 7. kingstoni futás: `results_hw6/hw/runs/submit_20261125_180758` (job dc3hbr2nj2vs73dibgh0). Az eval-md szerint „hatodik futás”.
  - A `local_*` mappák szimulációk, ezeket kihagyom.
- **Áramkörök:** a cp_seq r = 3-asok (15 + 16 = 31), p = 4. Regiszterszintű utószűrés: minden regiszterben pontosan egy 1-es.
- **Mennyiségek** három eloszláson (a hardveres utószűrt, az ideális, és az ideálisból vett mintás null):
  - P(opt) pontosan (empirikusan), szorzatból és Chow–Liu-fából;
  - κ = P/P_szorzat, a korrelációs tényező.
- **Null:** az ideális eloszlásból az áramkör érvényes lövésszámával vett minta, 1000 ismétlés. Ez adja a plug-in becslők torzítását és szórását.
- **Felbontás:** log(P_id/P_hw) = log(Π_id/Π_hw) + log(κ_id/κ_hw), vagyis marginális- és korrelációveszteség.
- **Összesítés:** mértani átlag az áramkörökön. Bootstrap: áramkörök és lövések (multinomiális) együtt, 2000 ismétlés.
- **Döntés** a megmaradó korrelációs hányadra, ρ = log κ_hw / log κ_null (összesítve):
  - **„a zaj a hasznos korrelációt törli”:** ρ 95%-os CI-jének felső határa < 0,25;
  - **„megőrzi”:** az alsó határ > 0,75;
  - **egyébként „részben”.**
- **Korlát:** a büntetőtagos karokat nem bontom, mert ehhez külön büntetőtagos ideális szimuláció kellene. A bitszintű (utószűrés nélküli) bontás sem része a tervnek.

## Erőforrás

- Háttérfolyamatok, alacsony prioritás, folyamatonként 2 BLAS-szál, ellenőrzőpontos JSON-ok.
- Hardverre semmi nem megy, kvantumplatformot nem hívok, a projekt meglévő fájljait nem módosítom.
