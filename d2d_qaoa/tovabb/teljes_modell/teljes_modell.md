# Teljes (cellás) modell: KM kontra büntetőtagos QAOA

2026-11-30. Előregisztráció:

| fájl | SHA-256 | tartalom |
|---|---|---|
| `terv.md` | `e3e703a5…` | fő terv |
| `terv_kieg.md` | `6fa1624e…` | pontosítások a review után |
| `terv2.md` | `77ecda67…` | zajos hangolás és a hardver feltétele |
| `terv_kieg2.md` | `edecdc83…` | elhagyások, S*, párhuzamos végrehajtás |
| `csomag_tm1\terv_tm1.md` | `026fe921…` | hardvercsomag |
| `csomag_tm1\terv_tm1_kieg.md` | `5a145646…` | pontosság, második pontjóslat, eredményolvasat |
| `csomag_tm1\terv_tm1_kieg2.md` | `fae2c756…` | a csomag saját M1-jóslata, a sáv és a görbe a csomagpéldányokon (befagyasztás után, gépi adat előtt) |

Minden szám a `tablak.md`-ből és az `eredmenyek.json`-ból való (`tm_analysis.py`). A négy döntési számot (D1 × 3, D2) független szkripttel újraszámoltam, egyeznek. Gép, `QiskitRuntimeService` és hitelesítő adat nem kellett.

## 1. Válasz

**Nem nagyobb, hanem kisebb.**
- A teljes modellen a KM nyers P(opt)-előnye a büntetőtagossal szemben azonos qubitszám és mélység mellett mindhárom bináris párban és a one-hot párban is kisebb, mint a lecsupaszított modellen (D1: KISEBB, D2: KISEBB).
- **Bináris kódolásban ennek nagy része kombinatorikus.** A teljes modellben a felhasználói qubitnek nincs érvénytelen kódszava, így a büntetőtagos kar eleve nagyobb érvényes hányadból indul (2^q/n_feas = 2,37 a 3,16 helyett).
- **Ezt levonva (S1)** a 8q és 10q pár nem dönthető; a 12q pár NAGYOBB; a one-hot továbbra is KISEBB. A kódolási ítélet így VEGYES.
- **A mélység is számít:** a 8q-pár különbsége r = 6-ra eltűnik, a one-hot pár r = 6-on megfordul.

## 2. Mit futtattam

- **Méretek.** T(2,3), T(2,4), T(4,4) és a lecsupaszított L(4), L(5), L(6), m = 2, ideális statevector.
  - **Példányok.** 10 kiválasztó és 30 tesztpéldány méretenként, a p_rand ≤ 0,02 szűrővel. α a terv 3. pontjának feltevése (a kölcsönös interferencia két iránya).
- **Karok.**
  - **KM.** (a) one-hot ≡ (c) bináris, ideálisan azonos (validálva).
  - **Büntetőtagos.** (b) one-hot λ₁, λ₂ 2D-rácson; (d) bináris λ-rácson. A rámpa az energiaszabályból, r = 1–6.
- **Validáció.** 27/27 PASS (`validacio.json`, `selftest.log`); n = 0-n a v3, CP3, Pen3, Pen8 és a ramps8 számai visszajönnek.
- **Elmaradt (terv §5, `terv_kieg2.md` 1.):**
  - a one-hot (b) 16q és 20q: 1 szálon 3–13 óra lett volna;
  - az L(6) one-hot: a terv szerint sem fut.

  Az S6 ezért csak a referenciasorokat tartalmazza.
- **Jelzett élhelyzet.** A (b) λ r ≤ 2-n mindkét oldalon a kiterjesztett rács tetején (f = 4) nyer (`terv_kieg.md` 3.).

## 3. Elsődleges döntés (terv §6)

ρ a mértani átlagos KM/pen-arányok aránya (teljes / lecsupaszított), r = 1–6-on átlagolva; 95% bootstrap CI, n = 30/30.

| összehasonlítás | qubit | ρ | 95% CI | ítélet |
|---|---|---|---|---|
| D1 T(2,3) ↔ L(4) | 8 | 0,66 | [0,58; 0,76] | KISEBB, lényeges |
| D1 T(2,4) ↔ L(5) | 10 | 0,70 | [0,60; 0,83] | KISEBB, lényeges |
| D1 T(4,4) ↔ L(6) | 12 | 0,74 | [0,59; 0,94] | KISEBB, lényeges |
| D2 T(2,3) ↔ L(4)/L(5) interp. | 13 | 0,88 | [0,82; 0,95] | KISEBB, nem lényeges |

**Kódolási ítélet:** D1 KISEBB, D2 KISEBB.

## 4. Másodlagos (leíró)

**S1, kombinatorikusan normált.** ℓ* = ℓ − ln(2^q/n_feas).

| | ρ* | 95% CI | címke |
|---|---|---|---|
| D1 8q | 0,88 | [0,77; 1,02] | NEM DÖNTHETŐ |
| D1 10q | 0,94 | [0,80; 1,10] | NEM DÖNTHETŐ |
| D1 12q | 1,31 | [1,04; 1,67] | NAGYOBB |
| D2 | 0,81 | [0,75; 0,88] | KISEBB |

A normált D1 VEGYES. Bináris kódolásban a teljes–lecsupaszított különbség tehát nagyrészt kombinatorikus.

**S4, mélység.** Δ_r = ℓ̄_T(r) − ℓ̄_L(r).

| r | D1 8q | D1 12q | D2 |
|---|---|---|---|
| 1 | −0,80 | −0,65 | −0,72 |
| 2 | −0,58 | −0,12 | −0,20 |
| 3 | −0,44 | −0,09 | −0,18 |
| 4 | −0,39 | −0,24 | +0,02 |
| 5 | −0,19 | −0,33 | +0,01 |
| 6 | −0,07 [−0,17; 0,04] | −0,39 | +0,30 [0,19; 0,42] |

**S2, az átlagok aránya.** R(6) = átl. P_KM / átl. P_pen:

| | T(2,3) | L(4) | T(2,4) | L(5) | T(4,4) | L(6) |
|---|---|---|---|---|---|---|
| R(6) | 1,43 | 1,56 | 1,36 | 1,86 | 1,09 | 1,63 |

ρ_átl = 0,66; 0,69; 0,78 (D1), 0,88 (D2), mind KISEBB.

**S3, utószűrés.** A bináris büntetőtagos kar érvényes aránya r = 6-on 74–94% (minden mélységen 40–94%).
- A T(4,4)-en r = 5–6-on az utószűrt büntetőtagos P(opt | érv.) a KM fölé megy: 12,0% / 16,1% a 9,6% / 12,4% ellen.
- A nyers arány ott is a KM javára szól (R 1,13 / 1,09).

**S5, ugyanazok a párok felhasználók nélkül.** e^(ℓ_T − ℓ_D) a T(2,4) teszt­példányain 0,66 [0,58; 0,75], a T(4,4)-én 0,58 [0,48; 0,70]. A felhasználók hozzáadása ugyanazon a pár­konfiguráción csökkenti a KM-előnyt.

**V6.** A (b) c2f-ext rámpa a teljes rácsot 0,04 pontig visszaadja (L(4), r = 1–6).

## 5. Klasszikus mérce (tesztátlag)

| méret | KM r = 6 | bin. pen r = 6 | mohó + 1-opt | 1-opt véletlen kezdésből | SA (újraindításonként) |
|---|---|---|---|---|---|
| T(2,3) | 21,8% | 15,3% | 13,3% | 44,3% | 100% |
| T(2,4) | 14,3% | 10,5% | 40,0% | 34,6% | 99,8% |
| T(4,4) | 12,4% | 11,3% | 53,3% | 47,7% | 96,8% |
| L(4) | 22,0% | 14,1% | 3,3% | 35,8% | 100% |

A QAOA egyik karja sem éri el a lokális keresést vagy az SA-t; kvantumelőnyről nincs szó.

## 6. Zajos M1 (terv §8; bináris 8q, 12 qubites gyűrű)

| modell | választott mélység | P_c | P_d | Δ_zaj (pont) | 95% CI | arány |
|---|---|---|---|---|---|---|
| T(2,3) | c r = 4, d r = 4 | 5,36% | 5,59% | −0,24 | [−1,05; 0,55] | 0,96 |
| L(4) | c r = 3, d r = 6 | 7,71% | 6,48% | +1,22 | [0,91; 1,53] | 1,19 |

- ρ_zaj = 0,81 [0,68; 0,97], KISEBB.
- **A „érdemi KM-előny” küszöbe nem teljesül.** A Δ, a CI és az arány közül egyik feltétel sem igaz.
- **Megszorítás:** a T(2,3) c a {2, 3, 4} rács tetején (r = 4) nyert, és a §8 nem bővít. Nagyobb r-en a c javulhatna, de a zaj is nő.
- **Az L(4) d is a rács tetején nyert** (r = 6 a {2, 4, 6} rácson, 5,28%). A ρ_zaj = 0,81 felső határa 0,97, így a KISEBB címke erre érzékeny. [javítva 2026-11-30, a független átnézés után]
- **A terv2 5. pontjának gátja teljesül:** L(4) c r = 3 = 7,706%.

## 7. terv2: zajos hangolás a legnagyobb méreten és a hardver szükségessége

**Méret (A. lépés, `noisy2/cost.json`).** CZ(r = 2), a 12 qubites gyűrűn fordítva:

| modell | c | d |
|---|---|---|
| T(2,3) | 187 | 158 |
| T(2,4) | 314 | 268 |
| T(4,4) | 393 | 377 |

Mind a három ≤ 600, tehát **S* = T(4,4)**: 12 bináris qubit, a teljes gyűrű. A one-hot (13–20 qubit) az M1-csővezetékbe nem fér, ezért a kódolás bináris.

**M1-hangolás a 10 kiválasztó példányon** (nyers P(opt), %; `noisy2_T4_4.json`):

| c, r | 1 | 2 | 3 | **4** | 5 |
|---|---|---|---|---|---|
| | 0,84 | 1,05 | 1,24 | **1,28** | 1,03 |

| d, λ \ r | 1 | 2 | **4** | 6 |
|---|---|---|---|---|
| **0,25γmax** (kiterjesztés) | 1,00 | 1,23 | **1,60** | 1,19 |
| 0,5γmax | 0,93 | 1,46 | 1,56 | 1,08 |
| 0,75γmax | 0,77 | 1,38 | 1,45 | 1,01 |
| γmax+1 | 0,67 | 1,12 | 1,25 | 0,90 |
| 1,5γmax | 0,47 | 0,86 | 0,88 | 0,69 |

- **Kiterjesztések a terv2 2. pontja szerint:**
  - a c r = 4 a rács tetején nyert, ezért r = 5 is futott; az vesztett, így a c nyertese belső;
  - a d nyertese a λ-rács alsó szélén volt, ezért a 0,25γmax is futott minden r-rel. Az nyert, és **a rács szélén maradt; a terv itt megáll** (jelzem).
- **Választás:** c r = 4 (840 CZ), d 0,25γmax r = 4 (854 CZ).

**Teszt, 30 példány, M1.**

| kar | nyers P(opt) | érvényes arány | P(opt ∣ érv.) | ideális P(opt) |
|---|---|---|---|---|
| c (KM) r = 4 | 1,10% | 67,2% | 1,64% | 7,01% |
| d 0,25γmax r = 4 | 1,11% | 66,3% | 1,68% | 5,74% |

- Δ = −0,01 pont, páros t-CI [−0,27; +0,26], p = 0,94; a példányok 40%-án c > d. A példányközi szórás 0,71 pont.
- Ideálisan a KM 1,22×-es előnyben van (7,01% és 5,74%).
- **A CZ-túlélési görbe** (`kodolas_8q\cz_gazdasagossag.md`: 0,64·0,9989^CZ) azonos CZ-szám (840 és 854) mellett ezt az arányt megtartaná: c 1,78%, d 1,43%, Δ ≈ +0,35 pont; a 12 qubites 0,7-es diszkonttal +0,24 pont.
- **Az M1 viszont 0,99×-et ad.** A két zajmodell itt ellentmond egymásnak, és a gép éppen ezt tudja tesztelni.
- Ezek a számok a 30 tesztpéldányra vonatkoznak; a csomag 86 friss példányán mindkét jóslat más (alább).

**Szükségességi sáv (terv2 3. pont).** Δ_hw ∈ [0,82·M_c − 0,93·M_d; 0,93·M_c − 0,82·M_d] = **[−0,13; +0,11] pont**. A sáv tartalmazza a 0-t, ezért **a szimuláció nem dönti el, mi lenne a gépen; a terv szerint csomag készül** (`csomag_tm1\`, alább).

**Miért kell a gép, és mit nem dönt el a szimuláció?**
- Az M1 szerint a két kar a teljes modellen T(4,4)-en, kb. 850 CZ-nél a tesztpéldányokon gyakorlatilag egyforma (arány 0,99). A 8 qubites karokra illesztett CZ-túlélési görbe szerint viszont ott +0,24…+0,35 pontos KM-előny maradna.
- **A csomag példányain** az M1 −0,17 pontot jósol (a büntetőtagos javára), a görbe +0,05…+0,08 pontot. A csomag számaival a sáv [−0,28; −0,02], a 0-t éppen nem tartalmazza. A terv2 3. pontja a tesztkészletre volt rögzítve, és ott teljesült, ezért utólag nem alkalmazom újra. Az előjelet tehát a két zajmodell eltérően jósolja, de a különbség kicsi a próba pontosságához képest.
- Hogy a gépen melyik jobb, azon múlik, hogyan aránylik a valódi zaj az M1-hez a két áramkörcsaládon. Ezt az arányt (0,82–0,93) eddig csak ≤ ~600 CZ-s áramkörökön mérték, itt tehát extrapolált.
- A szimuláció ezért nem tudja megmondani a különbség előjelét a gépen.
- **Amit a gép sem tud eldönteni:** a teljes kontra lecsupaszított kérdést. Az ideális S1 a 8q-páron nem dönthető, és ehhez a gép nem ad hozzá (terv2 3. pont).

### A gépi csomag (`csomag_tm1\`, befagyasztva; 2026-11-30 14:38-kor beküldve, 14. futás)

**Állapot: kész és ellenőrzött, de nincs beküldve (NO-GO).**
- **Ki és mi alapján döntött:** a szülő session, gépi adat nélkül. Az előre rögzített erőkapu szövegszerűen teljesült volna, de a tesztkészletből becsült alternatívára épült; a szülő a csomagpéldányok jóslata alapján felülbírálta. [javítva 2026-11-30, a független átnézés után] A kapu és a döntés: `tm1_bekuldesi_kapu_20261130_0543.md`, `tm1_kapu_dontes_20261130_0710.md`.
- **Az ok:**
  - a csomag 86 példányán a túlélési görbe alternatívája csak +0,05…+0,08 pont, erre a futás ereje legfeljebb 15%;
  - az M1 −0,17 pontjára is csak 40–52%.
- **Ha később mégis lesz beküldés,** előtte cserélni kell az `eval_tm1.py` beégetett +0,24 és +0,35 pontos állandóit. Ez új predictions-hasht és új job-tageket jelent.

**Állapot 2026-11-30 14:38 után: beküldve, lefutott (14. kingstoni futás).**
- [14. futás, 2026-11-30: a fenti NO-GO után a csomag 2026-11-30 14:38-kor be lett küldve, a felhasználó döntésére (éjjel a beküldés a kis várható erő miatt NO-GO volt, reggel a felhasználó a beküldés mellett döntött). Job `dc6nopeq4uuc73abt9b0`, QPU 34 s (a becslés 39,7 s volt); a keret 520 → 554 s, a 28 napos ablakból 46 s maradt]
- [14. futás, 2026-11-30: az előre rögzített ítélet „a büntetőtagos jobb”: Δ = KM − büntetőtagos = −0,43 pont [−0,61; −0,25], p = 7,6·10⁻⁶ (nyers P(opt): KM 0,74%, büntetőtagos 1,17%, 0,63×), N = 86, párosított kétoldali t-próba. Mindkét kar r = 4 (840 és 854 CZ), 12 bináris qubit, T(4,4); az ítélet a hangolt r = 4-es KM-re szól, nem a KM-re általában]
- [14. futás, 2026-11-30: a jóslatok tévedtek: az M1 −0,17 pontot, a CZ-túlélési görbe +0,08 pontot jósolt, a mért különbség mindkettőnél negatívabb. A NO-GO kimenetében tévedtünk: mindkét jóslat a valódinál sokkal kisebb különbséget várt, így a futás ereje a ténylegesnél kisebbnek látszott]
- [14. futás, 2026-11-30: hatókör: a KM gépi előnyét a lecsupaszított (csak párokból álló) modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A modell, a méret és a mélység hatása nem választható szét.]
- [14. futás, 2026-11-30: az `eval_tm1.py` állandóit nem cseréltük; a leíró összevetés a `terv_tm1_kieg2.md` számaival készült. Részletek, minden szám: [HARDVER_EREDMENY_tm1.md](HARDVER_EREDMENY_tm1.md)]

**Felépítés**
- 86 friss példány, seed 5000–5085. Mindet megtartottam, mind új.
- 2 kar × 624 lövés, 175 pub, egy job, Williams-sorrend, tag `d2d_tm1`.
- Modellidő 30,76 s, **becsült elszámolt idő 39,68 s** (≤ 40 s).
- Áramkörök:
  - c: 840 CZ, 34,0–34,2 µs;
  - d: 854 CZ, 31,7–31,9 µs.
- Horgony: `c8_r3__i1013`, bájtazonos (`d435c01a…`). SPAM: 2 × 512 lövés.

**Ellenőrzés**
- `run_ibm_tm1.py --verify`: OK. Az építő és én is lefuttattam.
- FakeKingston `--dry-run` (magam is újrafuttattam): nincs probléma.
  - 175 pub (a határ 300);
  - 56 254 várakozás, egyik sem esik a 16 dt-s rácson kívül;
  - minden művelet támogatott;
  - az időtartamok a manifesttől legfeljebb 0,5 µs-mal térnek el (az építő jelentése szerint).
- `eval_tm1.py --selftest`: az építő futtatta, a `selftest_tm1.json`-t átolvastam.
  - Befecskendezett ±0,5 pont: 10/10 helyes ítélet.
  - Null: 40/40 „nincs kimutatható különbség”.
  - 16 lövéssel rövidebb pub: „nincs adat”.
  - Rossz tag, pubszám, backend vagy hash: elutasítás.
  - A sávmondat Δ̂ ≈ 0-nál megjelenik, Δ̂ ≈ +0,45-nél nem.
- Független ellenőrzéseim:
  - minden hash egyezik;
  - a 86 példány újragenerálva azonos;
  - a csomag c és d karja bitre azonos a hangolt karokkal (6 kiválasztó és tesztpéldányon az ideális P(opt) eltérése 0);
  - az értékelő P(opt)-ja a jóslat eloszlásain pubonként 5·10⁻⁸-on belül egyezik a jóslattal;
  - a dekódolás (klasszikus bit j = a számláló kulcs j. karaktere jobbról) az ISA mérési permutációjával egyezik;
  - a pubsorrend követi a Williams-táblát.
- **Eltérések az építésben:**
  - A `terv_tm1_kieg.md` hash-elésekor az építés már futott. Az építő ezért `--patch-kieg`-gel írta be a hasht a még nem befagyasztott manifestbe.
  - A selftest a befagyasztás után futott; kimenetét csak a `hashes_tm1.sha256` későbbi `--rehash`-e fedi.
- `QiskitRuntimeService` csak a beküldő és lekérő ágban importálódik. Ebben a sessionben nem hívódott meg.

**A csomag M1-jóslata** (13. futás kalibrációja, a megépített ISA-kon; `predictions_tm1.json`, `bf6fd218…`):

| kar | nyers P(opt) | érvényes arány | P(opt ∣ érv.) | ideális P(opt) |
|---|---|---|---|---|
| c (KM) | 1,086% | 66,6% | 1,63% | 7,29% |
| d (büntetőtagos) | 1,257% | 69,2% | 1,86% | 7,10% |

- Δ = **−0,171 pont**; a példányok 35/86-án c > d.
- σ_Δ = 0,78 pont a lövészajjal, így SE = 0,084 pont.
- Horgony: 9,47%.
- **A CZ-túlélési görbe ugyanezeken a példányokon** +0,075 pontot ad, 0,7-es diszkonttal +0,053 pontot (`terv_tm1_kieg2.md` 3.). A tesztkészleten ez +0,24…+0,35 pont volt: ott a d ideális P(opt)-ja alacsonyabb volt (5,74% a 7,10% helyett).
- **Figyelem:** az `eval_tm1.py`-ba írt +0,24 és +0,35 pontos állandók a tesztkészletre vonatkoznak. Az összevetés a csomagpéldányok jóslataival kézzel történik a `terv_tm1_kieg2.md` alapján. Hogy az állandók cserélődjenek-e (ez új predictions-hash és új job-tagek), arról a szülő session dönt. [2026-11-30, utólag: az állandók nem cserélődtek; az `eval_tm1.py` változtatás nélkül futott, a leíró összevetés a `terv_tm1_kieg2.md` számaival készült.]

**Erő** (párosított kétoldali t-próba, α = 5%):

| valódi Δ | N = 86, σ_Δ 0,78 | N = 86, σ_Δ 0,92 | N = 43, σ_Δ 0,92 |
|---|---|---|---|
| −0,171 pont (M1, csomag) | 52% | 40% | 22% |
| +0,075 pont (görbe, csomag) | 14% | 12% | 8% |
| +0,053 pont (görbe × 0,7, csomag) | 10% | 8% | 7% |
| MDE (80%) | kb. 0,24 pont | 0,28 pont | 0,40 pont |

- **A két csomagjóslat megkülönböztetése** (leíró): ha az egyik igaz, a CI a másikat 59–84% eséllyel zárja ki.
- **A sáv előjele:** ha a valódi Δ = −0,171 pont, a CI 8–19% eséllyel fedi le a teljes [−0,13; +0,11] sávot. Ilyenkor a jelentés kimondja: „a sáv előjelét ez a futás nem tudja eldönteni”.

**Fájlok és hashek** (`hashes_tm1.sha256`, 363 fájl):

| fájl | SHA-256 |
|---|---|
| `predictions_tm1.json` | `bf6fd218…` |
| `circuits_manifest_tm1.json` | `abfe9b12…` |
| `eval_tm1.py` | `657ee8e5…` |
| `run_ibm_tm1.py` | `33a866ee…` |
| `pkg_tm1.py` | `f8652b5b…` |

A `terv_tm1_kieg2.md` (`fae2c756…`) a befagyasztás után készült, a lista nem tartalmazza. Gépi adat előtt kétszer újrahash-eltem: egy időbélyeg-javítás és egy erő-megjegyzés miatt. A régi hashek (`50b22c67…`, `560e2834…`) érvénytelenek.

### Utóelemzések a 14. futás után (2026-11-30, 0 s)

- **Hibaminta** (`hibaminta_tm1/hibaminta_tm1.md`): a hibaminta-elemzés (`hibaminta_tm1/hibaminta_tm1.md`) szerint a KM többletvesztesége két pár-regiszteren koncentrálódik (a hardver–M1 marginális eltérés átlaga KM 0,076, büntetőtagos 0,052; a felhasználói qubiteken nincs különbség), az optimum közeli tömeg fogy el jobban (P(távolság ≤ 1) hardver/M1: 0,71 és 0,88); az érvényes arány és az érvénytelen kód mindkét karon egyformán romlik; a kiolvasási korrekció a viszonyon nem változtat (−0,43 → −0,48 pont).
- **Cikkhű generátor** (`cikkhu_es_melyseg.md` A, terv `terv3.md`): a cikk saját generátorával (állandó γ = 15, egyenletes 1..5 kvantálás, páronként egy fading; `cikkhu_es_melyseg.md` A) az ideális D1 ugyanaz: KISEBB mindhárom páron (0,85 / 0,79 / 0,81), kombinatorikusan normálva mindhárom NAGYOBB; a cikkhű példányok könnyebbek és degeneráltak, ezért csak az irány vihető át.
- **Mélység gépi korrekcióval** (`cikkhu_es_melyseg.md` B): gépi korrekcióval becsülve (`cikkhu_es_melyseg.md` B, 30 tesztpéldány) egy sekélyebb KM (r = 2: 393 CZ, r = 3: 606 CZ) sem érte volna utol a d_r4-et (középső forgatókönyv −0,17 és −0,16 pont; a pontbecslés egyik forgatókönyvben sem pozitív); becslés, nem mérés.

- **Olcsóbb keverő** (2026-11-30/12-01, 0 s): olcsóbb KM-keverő (`../olcso_kevero/olcso_kevero.md`, terv `e9919589…`): nem kerül a d_r4 elé. A c_r4 840 CZ-jéből a keverő csak 48 (5,7%), a fázisszeparátor 352, az útvonalazás kb. 436; ez utóbbi kettő a két karon közös. Az `alt1` (809 CZ) ideálisan összeomlik, korrigálva −0,61 pont; a `star2` (825 CZ, utólagos M1) −0,26 pont; egy CZ nélküli keverő is becslés szerint −0,11…−0,15 pont. A drága rész a sűrű kölcsönhatási gráf útvonalazása a gyűrűn.
- **8 qubites gépi terv** (2026-12-01, 0 s): 8 qubites gépi kísérlet terve (`tm2_kapu.md`, terv `b7a5d6ff…`): NO-GO, csomag nem épült. A jóslat szerint a felhasználók hozzáadása 8 qubiten kb. 2 ponttal csökkenti a KM-előnyt (L(4) +1,4, T(2,3) −0,7 pont), de a gépi szórással kalibrált erő 63% (70% kellett); tiszta M1-szórással 94% lenne.

- **8 qubites gépi kísérlet, 15. futás** (2026-12-01): 8 qubiten, két jobban (tm2b, 4 × 86 példány, új IBM-fiókon, 40 s) a felhasználók hozzáadásának hatása a KM-előnyre nem volt kimutatható: I = +0,89 pont [−0,16; +1,94], p = 0,096 (jósolt kb. +2,0). Csak párok, L(4): KM +1,29 pont [+0,52; +2,05]; teljes, T(2,3): KM +0,39 pont [−0,34; +1,12], nem rosszabb. A 14. futás 12 qubites fordulása 8 qubiten nem ismétlődött meg; ez összefér azzal, hogy ott a méret vagy a hossz dominált, de nem bizonyítja (`teljes_modell/HARDVER_EREDMENY_tm2b.md`). [A fenti „8 qubites gépi terv: NO-GO” sor a 26 s-os, egy jobos változatra szólt; két jobbal a kapu GO lett.]

## 8. Korlátok

- **α feltevés.** A cikk nem adja meg; a két irány összege (terv §3). Más α-skála más kombinatorikát és más λ₁-et adna.
- **A cikk célfüggvénye és kényszerei, a projekt v2-generátorával** [javítva 2026-11-30, a független átnézés után]. Eltérések a cikktől (`d2d_v2.py`):
  - γ páronként véletlen 10–30, a cikkben állandó (kvantálva 15);
  - a fading rendezett páronként és csatornánként független, a cikkben páronként egy;
  - log-kvantálás 1..8-ra, közös min–maxszal a β-n és az α-n; a cikkben egyenletes 1..5;
  - példányszűrő (p_rand ≤ 0,02; T(4,4)-en nem utasított el semmit);
  - hangolt λ a cikk λ₂ = 16-ja helyett.
- **A hardverszabály menet közben cserélődött** [javítva 2026-11-30, a független átnézés után]. A `terv.md` §8 csak érdemi KM-előny (Δ ≥ +1,0 pont) esetén engedett ≤ 20 s-os vázlatot; a `terv2.md` (02:01) ezt sávszabályra és ≤ 40 s-os csomagra cserélte, amikor a T(2,3) M1-sorainak egy része (a büntetőtagos javára) már ismert volt (a terv2 0. pontja hatot közöl). A §8-küszöb nem teljesült (T(2,3): −0,24 pont). A sávszabály T(4,4)-en szűkebb volt a futás kimutatható különbségénél, így olyan csomag épült, amely a saját erőtáblája szerint a sáv előjelét nem tudja eldönteni. Beküldés nem történt.
- **Csak m = 2, legfeljebb 12 bináris / 15 one-hot qubit.** A one-hot 16q/20q büntetőtagos kar elmaradt.
- **A λ-szabály a büntetőtagosnak kedvez** (az optimumot használja). A (b) r ≤ 2-n a rács szélén van.
- **Az M1 modell.** A hardver/M1 arány a korábbi futásokból 0,82–0,93; ezt ≤ ~600 CZ-s áramkörökön mérték.
- **A gépi csomag kis erejű,** és a két pontjóslata a csomagpéldányokon csak 0,22–0,25 pontra van egymástól. A sáv a 0,82–0,93-as arány extrapolációja 840–854 CZ-re. A csomagjóslat és a tesztkészlet eltérését (−0,17 és −0,01) nem bontottam szét példánykészlet- és kalibrációs hatásra. A karok azonosak, a d ideális P(opt)-ja pedig 5,74%-ról 7,10%-ra nő; ez főleg a példánykészletre utal.
- **Láttam a T(4,4) M1-hangolás előtt (a `terv_kieg2.md` nem sorolja fel):** a terv2-füstpróba három sorát (T(2,4) c r = 1: 4,18%; T(2,4) d 0,75γmax r = 1: 5,23%; T(4,4) c r = 1: 0,78%). A szabályt nem befolyásolták.

## 9. Bekezdés a beszámolóba

A cikk teljes cellás modelljén (hagyományos felhasználókkal és α-taggal; 8–12 bináris, 13 one-hot qubit) a KM-QAOA nyers P(opt)-előnye a hangolt büntetőtagossal szemben kisebb, mint a csak párokból álló modellen: a mértani arányok aránya binárisan 0,66–0,74, one-hot kódolásban 0,88 (előregisztrált, 30 tesztpéldány, a CI mindenhol 1 alatt). Bináris kódolásban a különbség nagyrészt kombinatorikus, mert a felhasználói qubitnek nincs érvénytelen kódszava: ezt levonva a 8 és 10 qubites pár nem dönthető, a 12 qubites a KM felé billen; one-hot kódolásban a hátrány a levonás után is megmarad (0,81). A 8 qubites és a one-hot párban a hátrány a mélységgel fogy, a 10 és 12 qubitesben nem. Zajos M1-modellel a 12 qubites teljes modellen (kb. 850 CZ) a 30 tesztpéldányon a két kar egyforma (1,10% és 1,11%), a gépi csomag 86 friss példányára az M1 −0,17 pontos büntetőtagos-előnyt, a CZ-túlélési görbe +0,08 pontos KM-előnyt jósolt. [14. futás, 2026-11-30: a cikk teljes cellás modelljét egyszer a gépen is lefuttattuk (14. kingstoni futás, 12 bináris qubit, 86 új példány, mindkét karon r = 4, kb. 850 CZ). Az előregisztrált párosított próba szerint itt a hangolt büntetőtagos QAOA nyersen jobb volt a kényszermegőrzőnél: 1,17% és 0,74%, Δ = −0,43 pont [−0,61; −0,25]; ez erősebb, mint amit a zajmodell (−0,17 pont) vagy a CZ-túlélési görbe (+0,08 pont) jósolt. A KM-áramkör a gépen a zajmodellhez képest sokkal többet vesztett (0,68 vs 0,93), azonos CZ-szám mellett is, és a kalibráció változása ezt nem magyarázza. A KM gépi előnyét a lecsupaszított (csak párokból álló) modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A modell, a méret és a mélység hatása nem választható szét. Egy nap, egy méret, a zajmodell által választott mélységgel.] [14. futás, 2026-11-30: az éjszakai NO-GO erőszámítása utólag félrevezetőnek bizonyult, mert mindkét jóslat a valódinál sokkal kisebb különbséget várt.] Egyik kar sem közelíti a lokális keresést vagy az SA-t; kvantumelőnyről nincs szó.

## 10. Újrafuttatás

Az ideális rész parancsai:

```
python tm_selftest.py
python tm_select.py --instances
python tm_classical.py --run
python tm_select.py --km
python tm_select.py --pen-bin
python tm_select.py --pen-oh --sizes T2_3
python tm_select.py --pen-oh --sizes L4,L5 --out runs_ohL
python tm_select.py --derived
python tm_select.py --v6
python tm_analysis.py
```

A `--derived` és a `--v6` a `runs_ohL\`-ben futott, a kimenetük a fő mappába másolva; lásd `terv_kieg.md` 4.

A zajos rész parancsai:

```
python tm_noisy.py --model T2_3|L4 --select|--test
python tm_noisy2.py --cost
python tm_noisy2.py --model T4_4 --prefill … --part A|B|C
python tm_noisy2.py --model T4_4 --merge
python tm_noisy2.py --model T4_4 --select
python tm_noisy2.py --model T4_4 --test
```

A gépi csomag parancsai (`csomag_tm1\`, a projekt `.venv`-jével):

```
python pkg_tm1.py --costs
python pkg_tm1.py --instances
python pkg_tm1.py --power
python pkg_tm1.py --build
python pkg_tm1.py --predict
python pkg_tm1.py --freeze
python run_ibm_tm1.py --verify
python run_ibm_tm1.py --dry-run
python eval_tm1.py --selftest
```

A `--build`, `--predict` és `--freeze` újrafuttatása új hasheket ad. A beküldés (`--submit`) és a lekérés (`--fetch`) a szülő sessioné.

A `predictions_tm1.json` `model_files` mezőjének két bejegyzése (`tm_noisy2.py`, `noisy2\layouts.json`) a tm3 óta nem egyezik az élő fájlokkal: a tm3 mindkettőt bővítette (L6), és a tm3/tm3b az új változatot rögzíti. A tm1-kori, bájtra azonos változatok a `tm1_modellfajlok_pillanatkep\` mappában vannak; a változás tiszta bővítés, a tm1 kódútját nem érinti. Ellenőrzés minden csomagra: `python ellenoriz_model_files.py` (0 = rendben). A `csomag_tm1` hash-listái (`hashes_tm1.sha256`, `predictions_tm1.sha256`, tervek) változatlanul rendben vannak. [2026-12-01]

02:05 után minden futás `OMP/OPENBLAS/MKL_NUM_THREADS=1`-gyel ment; előtte a `tm_core` alapértéke 4 szál volt (`terv_kieg2.md` 1.). [javítva 2026-11-30, a független átnézés után]
