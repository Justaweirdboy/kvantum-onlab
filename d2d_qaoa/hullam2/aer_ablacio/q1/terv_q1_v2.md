# Q1 QPU-job: előregisztrált terv, 2. változat (kontrasztjóslatok előtt rögzítve)

**Ez a fájl felváltja a `terv_q1.md`-t** (SHA-256 `e14050005ff65ccf954148247785aec2f0e346a7cc4315c43d86dff89fc5951f`), amelyet még egyetlen kontraszt vagy szimulált áramköri eredmény kiszámítása előtt rögzítettem; a változás oka a koordinátor kiegészítése (H1 átnevezése, ütemezési kockázatok, kiértékelő/futtató/mérés-twirl maszk a tervben). Tartalmi változás a karokban, példányokban, lövésszámban, küszöbökben nincs.

Státusz: terv. A jóslat a 7. futás kalibrációjával készül (M1 modell, `predictions_q1.json`, SHA-256 `94462efeab5916c06f8ee83c1f06d7c7428c914366f72a20bf926c08238514ba`). A beküldés napi kalibrációt rögzítünk, de a jóslatot utólag nem igazítjuk. Ez a fájl a kontrasztok kiszámítása előtt kapott hash-t (`terv_q1_v2.sha256`). Ha a terv változik, új fájlnév és új hash kell.

## 1. Eszköz, gyűrű, elrendezés
* ibm_kingston, fix ring12 `[51,52,53,54,55,59,75,74,73,72,71,58]`, logikai → fizikai elrendezés `[52,53,55,71,72,74,58,73,75,51,54,59]` (a mért csomagok elrendezése).
* A 393 CZ-s alap (twirl- és DD-karok) a 5. futás csomagjának ISA-áramköre (cp_seq_r3, ugyanaz az elrendezés). A **jelölt (432 CZ-s) várakozási áramkör** ugyanezt az elrendezést használja (pinned `choose_layout` kimenet), a routing miatt más a végső mérési permutáció. Az **út-keverő** (349 CZ) a keresett `ut_01_12` elrendezést használja (ring-pozíciók: `[6,5,3,8,7,4,11,10,2,9,0,1]`), tehát ez az egyetlen kar, amelynek a kezdeti elrendezése eltér. A pontos fizikai elrendezés és a mérési permutáció áramkörönként a `circuits_manifest.json`-ban lesz.

## 2. Karok (14) és példányok
Mindegyik kar ugyanazon 3 példányon: **1013, 1016, 1019** (a várakozási karokon is mind a 3). Egyik kar sincs elhagyva.

| kar | leírás | lövés / példány | keret × lövés/keret |
|---|---|---|---|
| twirl|none | KM r=3, 393 CZ, twirl nélkül | 3072 | 1 áramkör, 4 ismétlés × 768 |
| twirl|z_only | véletlen rz(π) a CZ-k körül | 3072 | 4 keret × 768 |
| twirl|pauli_merged | Pauli-twirl, a Paulik az 1q-kapukba összevonva | 2048 | 4 × 512 |
| twirl|pauli_explicit | Pauli-twirl, külön x/rz kapukkal | 2048 | 4 × 512 |
| twirl|pauli_runtimelike50 | a beszúrások 50%-a külön impulzus (keretenként véletlen) | 2048 | 4 × 512 |
| twirl|pauli_merged+meas | összevont Pauli-twirl + mérés-twirl (véletlen X a mérés előtt, utólagos bitfordítás) | 2048 | 4 × 512 |
| wait|ref, wait|end, wait|layer, wait|rot | jelölt KM r=3 (432 CZ), várakozás: nincs / a végén 13,63 µs / rétegek között 3×4,54 µs / keverők közepén H-szendvicsben 3×4,54 µs | 2048 | 1 áramkör, 4 ismétlés × 512 |
| dd|XpXm, dd|XY4, dd|XY4s | KM r=3 (393 CZ) kliensoldali DD (XpXm; szinkron XY4; a gyűrű 2-színezése szerint eltolt XY4), twirl nélkül | 2048 | 1 áramkör, 4 × 512 |
| path|path349 | út-keverő, 349 CZ, twirl nélkül | 2048 | 1 áramkör, 4 × 512 |

* **Keret-seedek (rögzítve):** a keret `f` (0..3) seedje `910000 + 10000·k + 100·i + f`, ahol k a kar sorszáma a fenti táblában (0-tól), i a példány sorszáma (0,1,2); `numpy.random.default_rng(seed)`; a 'pauli_runtimelike50' beszúrás-döntései és a mérés-twirl X-maszkja ugyanebből az rng-ből jönnek (a `variants.twirl` kódja szerint).
* A twirl-karokon **4 randomizáció/példány**, 512 (illetve a z-nél 768) lövés/randomizáció.
* **SPAM:** spam12_zeros, spam12_ones, spam12_onehot0/1/2 az elején, spam12_zeros/ones még egyszer a végén, 1024 lövés/áramkör (7 db).
* A mért mennyiségek: regiszterenkénti w0/w2 (4 regiszter átlaga), érvényes arány, utószűrt és nyers P(opt), nyers counts, kiolvasás-korrekció nélkül.

## 3. Egyetlen job, összefésült sorrend, opciók
* **Egy** SamplerV2 job (`mode=backend`, nincs Session/Batch), a pubok (áramkör, lövés) az alábbi sorrendben: 5 SPAM; majd 4 kör (r = 0..3); egy körön belül minden kar × példány pontosan egyszer (a z_only/twirl karok az r. keretet, a többi az ismétlést), a körön belüli sorrend `numpy.random.default_rng(20261201 + r).permutation` a (kar, példány) lista fölött; végül 2 SPAM (zeros, ones). Így minden kar minden körben szerepel (drift-érzéketlenség).
* Twirl és DD **csak kliensoldalon** (előre generált keretek, saját DD-pass, explicit delay-ek). A Runtime-opciók: `twirling.enable_gates=False`, `twirling.enable_measure=False`, `dynamical_decoupling.enable=False`, nincs resilience, az áramkörök már ISA-ban vannak (156 qubit, rz/sx/x/cz/delay/measure), további átfordítás nélkül.
* Az áramkörök teljes ütemezése explicit: minden üresjárat explicit delay (16 dt-re kerekítve), így a hardveres ütemezés nem változtathatja a szimulált időzítést.

## 4. Becsült lövésszám és QPU-idő
Összes lövés: 99328 (92160 áramkör-lövés + 7168 SPAM). Időbecslés a korábbi futások elszámolásából: ≈ 0,28–0,34 ms/lövés + ≈ 2 s/job → **30–36 s** (≤ 40 s). A kb. 175 pub miatt a sok rövid áramkör inkább a felső értéket valószínűsíti.

## 5. Kontrasztok és kiértékelés
Minden kontraszt a **példányonként párosított** karkülönbség (azonos példány mindkét karon), a 3 példányra átlagolva; a lövésenként számolt metrikák: érvényes arány, w0, w2, utószűrt P(opt), nyers P(opt).
* **Kötelező kontrasztok:** minden kar mínusz a saját referenciája (twirl/DD/út → twirl|none; várakozás → wait|ref); wait|rot − wait|end; wait|layer − wait|end; pauli_explicit − pauli_merged; pauli_merged+meas − pauli_merged; dd|XpXm − dd|XY4; dd|XY4s − dd|XY4.
* **(a) statisztikai sáv:** a két kar lövészaja a tervezett lövésszámmal (mért counts bootstrapjából: a lövészórás ≈ c/√N, c érvényesre 0.485, w0-ra 0.155, w2-re 0.176, N = 3·lövés/példány), négyzetesen összegezve a keret-randomizáció szórásával a tervezett 4 keret × 3 példánnyal (keretenkénti szórás szimulációból, összevont/explicit/50%: w2 0.32/0.57/0.30 pont, érvényes 0.37/1.33/0.41 pont). 95%: ±1,96·SD.
* **(b) modell sáv:** (a) + a kontraszton számolt paraméterburkoló: ZZ 6 és 12 kHz (alap 9), T1 ×0,75 és ×1,25, SX-túlforgatás 0× és 2× (alap 0,9%), és ahol számít, a twirl-megvalósítás (a pauli_runtimelike50-es kontrasztoknál az összevont és explicit megvalósítás kontrasztja). A burkoló = a kontraszt legnagyobb abszolút eltérése az alaptól a felsorolt változatok között (nem RSS); az (a)-sávhoz négyzetesen adódik. A burkoló az 1013-as példányon számolt, 1 kerettel; ez a terv korlátja.
* Ahol van mintán kívüli mért kontraszt (WD8/16/32/48 − W az 5. futásban), a modell kontraszthibája ebből becsült és külön jelölt; a stretch-kontrasztok M1-re mintán belüliek, a DD- és twirl-kontrasztokra nincs mintán kívüli adat.

## 6. Elsődleges hipotézisek (4 döntés; minden más leíró)
Hatás- és küszöbértékek a rögzített `predictions_q1.json`-ból. "Erő" = a helyes döntés valószínűsége a tervezett lövésszámmal (csak statisztikai zaj; normális közelítés), ha a megfelelő hipotézis igaz.

**H1 – zajpadló-kontroll (nem a modell megerősítése).** A csak-Z kar a virtuális rz miatt fizikailag nagyjából egy A/A-ismétlés: a fizikai impulzusok ugyanazok, csak a későbbi sx-impulzusok fázisa (előjele) változik. A kontraszt tehát a drift/zajpadlót (és az impulzusfázis-függő koherens hibák esetleges hatását) méri; a modellben pontosan 0. Döntés: a hipotézis **áll**, ha |Δw2| < 0,5 pont **és** |Δérvényes| < 2,0 pont. Versengő (nem Z-kovariáns zaj): Δw2 ≥ 1,0 vagy Δérvényes ≥ 4,0 pont. Következmény, ha nem áll: a lövésszórást meghaladó eltérés van két fizikailag szinte azonos kar között: vagy drift/zajpadló (az összefésült sorrend ellenére), vagy impulzusfázis-függő (nem Z-kovariáns) hiba a hardveren; ekkor az összes többi kontraszt sávját a mért padlóval kell bővíteni, és H2–H4 értelmezése óvatosabb. SD(Δw2) = 0.26 pont, SD(Δérv.) = 0.71 pont → erő (w2): 97.3% (null-nál), 97.3% (alternatívánál); (érvényes): 99.7% / 99.7%.

**H2 – twirl-mechanizmus.** Δw2(pauli_merged − none): modell (a twirl hatása a T1-szimmetrizálás + az 1q-impulzusok; összevontnál kicsi) +2.5 pont; versengő (a twirlre magára jellemző többlet, mint a Runtime-twirlnél) +6,1. Küszöb: **+4.3**. Ha Δw2 < küszöb: a modell magyarázata (impulzus + T1) áll, a Runtime-twirl többlete a Runtime fordításából jön; ha ≥ küszöb: a twirl-többlet a twirlre magára jellemző, kliensoldali összevonással is jelen van.

**H3 – forgatott bázisú várakozás.** Δw2(wait|rot − wait|end): modell (ZZ + T2 a forgatott bázisban) +8.9 pont; versengő (nincs bázisfüggés) 0. Küszöb: **+4.4**. Ha Δw2 < küszöb: a bázisfüggő ZZ/T2-mechanizmus nem áll (a "működő > tiszta" 2,5–3× okát máshol kell keresni).

**H4 – DD (ismert modellhiba újramérése).** Δérvényes(dd|XpXm − dd|XY4): modell +0.4 pont (≈ 0); a 3. futás mért (Runtime-DD) adata −4,0 (XY4 jobb). Küszöb: **-1.8**. Ha Δérv. < küszöb: az XpXm-ront jelenség kliensoldali DD-vel is megvan (a modell hibás); ha ≥ küszöb: a mért különbség a Runtime-DD megvalósításából jött.

| hipotézis | A: hatás (modell) | B: hatás (versengő) | küszöb | SD (pont) | erő A | erő B |
|---|---|---|---|---|---|---|
| H2 Δw2(merged−none) | +2.5 | +6.1 | +4.3 | 0.30 | 100.0% | 100.0% |
| H3 Δw2(rot−end) | +8.9 | +0.0 | +4.4 | 0.32 | 100.0% | 100.0% |
| H4 Δérv.(XpXm−XY4) | +0.4 | -4.0 | -1.8 | 0.88 | 99.4% | 99.4% |
| H1 Δw2(z_only−none) | 0 | ≥1,0 | 0,5 | 0.26 | 97.3% | 97.3% |
| H1 Δérv.(z_only−none) | 0 | ≥4,0 | 2,0 | 0.71 | 99.7% | 99.7% |

(Az erő oszlopok: P(helyes döntés | A), ill. P(helyes döntés | B).) A tervezett lövésszám úgy lett választva, hogy a 4 döntés minden oszlopa ≥ 90% legyen.

**Leíró (nem döntési):** az összes többi kontraszt, köztük az út-keverő − twirl|none, pauli_explicit − pauli_merged, pauli_merged+meas − pauli_merged, wait|layer − wait|end, dd|XY4s − dd|XY4 és minden kar − a saját referenciája.

## 7. Eszközök (a manifestbe és a kontrasztfájlba hash-elve)
* `q1/eval_q1.py`: a hardveres countsokból kiszámolja az összes kontrasztot, a 4 döntést és az (a)/(b) sávokat a fenti szabályok szerint. Önteszt (`eval_selftest.md`): a modellből mintavételezett countsokon, egyszer a jóslatot adó, egyszer mindegyik hipotézist megbuktató eloszlásokkal.
* `q1/run_ibm_q1.py`: a `run_ibm_hw6.py` másolata; tagek `d2d_q1`, `psha_a_…`, `psha_b_…` (a kontrasztjóslat hash-e két részben); beküldéskor újraellenőrzi a manifest qpy-hash-eit és a jóslatfájl hash-ét (eltérésnél leáll); a Runtime twirling és DD opciókat kifejezetten kikapcsolja és naplózza; `--dry-run` a backend targetjén validál, beküldés nélkül.
* **Mérés-twirl (`pauli_merged+meas`):** áramkörönként rögzített X-maszk (a manifest `meas_flip_clbit_mask` mezője, klasszikus bit-sorrendben); a kiértékelő a countsokat a maszkkal XOR-olja vissza, mielőtt bármit számol; az önteszt ezt is lefedi.

## 8. Ütemezési kockázatok (kliensoldali DD és explicit delay-ek)
Ellenőrzés a FakeKingston targetjén (`schedule_validation.json`): mind a 87 áramkör minden művelete támogatott a targeten, minden delay a `granularity`-hoz igazított és ≥ `min_length`, a Qiskit becsült időtartama és a saját ütemezés eltérése ≤ 0,1 µs. A **valódi gépen** félremehet:
* a backend a delay-eket átütemezheti vagy újraigazíthatja (acquire/pulse alignment), vagy a valódi dt eltér a targetben szereplő 4 ns-tól (a korábbi futások stretch-/widle-adata szerint a 4 ns/dt hordozható, de ez nem garantált); az időzítés-eltolódás a várakozási és DD-karokat érinti;
* a DD-impulzusok közti rések 16 dt-re kerekítve (±32 ns) pontatlanok lehetnek, és a hardver a közel egyidejű impulzusokat összevonhatja vagy eltolhatja (az eltolt XY4 elve sérülhet);
* a backend az `x`/`sx` közötti `rz`-ket virtuálisan kezeli, de a delay-ek közbeni frame-követés a mi modellünkben ideális;
* a sok (kb. 175) pub és a hosszú (36 µs-os) várakozási áramkörök a QPU-időt a becslés fölé vihetik; a rep. delay nem modellezett;
* ha a job a beküldéskor más kalibrációs napra esik, a jóslatot nem igazítjuk (a kontrasztok a közös modellhibát nagyrészt kiejtik, az abszolút értékek nem).

## 9. Szabályok az előregisztráció védelmében
* A tervet, a szkripteket és a manifestet a hash-ek rögzítik; a hash rögzítése után a szkripteket nem módosítjuk (ha mégis, új fájlnévvel és új hash-sel).
* A kiértékelés a tervezett lövésszámmal és a fenti küszöbökkel történik; utólagos küszöb- vagy karváltoztatás nincs.
