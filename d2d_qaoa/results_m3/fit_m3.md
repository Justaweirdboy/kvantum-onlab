# M3 zajmodell: illesztés a 2. és 3. hardveres futásra

- **Készült:** 2026-11-20T12:20:22Z (UTC). Csak helyi számolás, semmi nem ment az IBM-hez.
- **Adat:** 155 áramkör, 317440 minta (2. futás: J1_main12, J2_A1, J2_A2, J2_notwirl; 3. futás: J4_notwirl12, J4_ref12). A büntetőtagos QAOA nincs benne (X-keverő, a modell nem érvényes rá).
- **Kód:** `d2d_noise_m3.py` (modell, önellenőrzés), `d2d_noise_m3_fit.py` (ez az illesztés). Minden szám: `fit_m3.json`.

## Röviden

- **A kiírás szerinti modell (egy Γ, független regiszterek) nem írja le az adatot.** Három helyen kellett bővíteni; mindhármat az adat kényszerítette ki, és mindhárom utólagos.
  - **A várakozás alatti bomlás gyorsabb, mint a kapuk alattié.** Várakozás közben 7,1/ms (≈ 140 µs), a twirling nélküli áramkör kapuideje alatt 3,6/ms, twirlinggel 0,18/ms.
  - **A regiszterek nem függetlenek.** Az érvényes arány 4–30%-kal nagyobb, mint a regiszterenkénti arányok szorzata; a kiolvasási szorzatállapotokon viszont pontosan a szorzat. Ezt egy kétkomponensű keverék írja le: a lövések 15%-ára esik a kapuhibák 78%-a.
  - **A költségréteg és az útválasztás CZ-kapui 2,1-szer annyi bitbillenést okoznak, mint a W-előkészítés és a keverő CZ-i.**
- **A Γ megosztása a twirling két beállítása között (H_tw) nem tartható.** A közös kapuidő-Γ-val a log-likelihood 842 egységgel rosszabb (1 paraméter). Twirlinggel a kapuidő alatti irányított bomlás szinte eltűnik, és bitbillenésként jelenik meg (a twirling véletlen Pauli-kerete a |1⟩→|0⟩ bomlást szimmetrikus billenéssé alakítja; ez értelmezés, nem mérés).
- **Az érvényes arányon az M3 jobb, mint az M1 és az M2** (binomiális log-likelihood a közös áramkörökön: M3 -173987, M2 -174814, M1 -174842; telített határ -173512). A különbség a W + várakozás áramkörökből jön, amelyeket az M1/M2 nem tud leírni. **Csak a KM-család áramkörein az M3 nem jobb:** M3 -163361, M2 -163201, M1 -163194, több paraméterrel.
- **Az M3 sem illeszkedik a mintavételi hibán belül.** A maradék eltérés az érvényes arányban jellemzően 1–3, legfeljebb kb. 5 százalékpont (részletek lent).
- **Mintán kívül, rögzített paraméterekkel:** 1. futás (DD nélkül) 6/15 pár kint, a 19-i éjszakai ismétlés 10/15 kint; 15 qubit: 9/12 kint, kalibrációval skálázva 11/12.

## A modell

Egy regiszter 3 qubit, az állapota a Hamming-súlya (w = 0…3). Az ideális áramkör a súlyt megőrzi. Feltevés: egy súlyszektoron belül a gerjesztés egyenletesen oszlik el a regiszter qubitjein.

- **Kezdet:** w = 1. A W-előkészítés része az áramkörnek (a CZ-i és az ideje számít), nincs külön előtényező.
- **Bitbillenés (kapuk):** egy regiszterre λ = ε_f · (2/n)·3 · (N_nc + k_c·N_c) billenés jut (Poisson); N_nc a W-előkészítés és a keverő CZ-száma (40 + 36·r), N_c a többi. Egy billenés w → w−1 (w/3 eséllyel) vagy w → w+1. Az egy regiszterre jutó CZ-szám egyenletes közelítés (2N/n qubitenként), nem az ISA-ból számolt.
- **Bomlás (idő):** w → w−1, w·Γ rátával. Γ_várakozás a beszúrt várakozásra, Γ_kapu a többi időre (τ = áramkörhossz − mérés hossza); a Γ_kapu twirlingenként külön.
- **Lépések:** a billenés és a bomlás K = 1024 lépésre egyenletesen elosztva; a K-függés elhanyagolható (log-likelihood K = 64 / 256 / 1024 / 4096: -791257,20 / -791257,63 / -791257,66 / -791257,66).
- **Kiolvasás:** qubitenkénti (p01, p10) ugyanannak a jobnak a |0…0⟩ és |1…1⟩ áramköréből; mért, nem illesztett. A J4_ref12 jobban nincs SPAM-áramkör, ott a 2 másodperccel később indult J4_notwirl12 értékei.
- **Regiszterek közti korreláció:** egy lövés kapuhibarátái (λ és az altéren belüli hiba) közös szorzót kapnak: π eséllyel ρ/π, különben (1−ρ)/(1−π). A bomlás és a kiolvasás független marad. Érvényes arány = E[∏ P_k(mért súly = 1)].
- **P(opt) utószűrve:** egy regiszter „tiszta”, ha nem érte billenés, bomlás, altéren belüli hiba (ε_z), és mindhárom bitje jól olvasódott ki. Az érvényesnek mért, de nem tiszta regisztert egyenletes véletlen értékre cseréljük (az M2 lokális újrasorsolása). Ide tartoznak azok a kiolvasási hibák is, amelyek az érvényes altérbe esnek (üres regiszter 0→1, kétszeres gerjesztés 1→0, 1→0 + 0→1 pár).

## Illesztett paraméterek (végső M3)

95%-os bootstrap intervallum, 200 újraillesztés: a minták újramintázása, illetve külön az 5 példányé.

| Paraméter | Érték | 95% (minták) | 95% (példányok) |
|---|---|---|---|
| ε_f, twirlinggel (%/CZ·qubit) | 0,369 | [0,361; 0,380] | [0,355; 0,378] |
| ε_f, twirling nélkül (%/CZ·qubit) | 0,193 | [0,187; 0,200] | [0,183; 0,200] |
| k_c: költség-/útválasztó CZ billenési rátája a W-/keverő-CZ-hez képest | 2,14 | [2,04; 2,25] | [2,02; 2,33] |
| ε_z, twirlinggel (%/CZ·qubit) | 0,125 | [0,095; 0,156] | [0,111; 0,141] |
| ε_z, twirling nélkül (%/CZ·qubit) | 0,077 | [0,053; 0,101] | [0,050; 0,099] |
| Γ_várakozás (1/ms) | 7,15 | [6,92; 7,52] | [7,14; 7,16] |
| Γ_kapu, twirlinggel (1/ms) | 0,18 | [0,05; 0,27] | [0,08; 0,27] |
| Γ_kapu, twirling nélkül (1/ms) | 3,61 | [3,49; 3,74] | [3,52; 3,69] |
| π: a „rossz” lövések aránya (%) | 15,2 | [14,7; 15,7] | [14,7; 15,8] |
| ρ: a kapuhibák ekkora része esik rájuk (%) | 77,6 | [76,7; 78,3] | [76,9; 78,8] |

Az intervallumok csak a mintavételi zajt mérik. A modell szisztematikus hibája (lásd a maradékokat) nincs bennük, ezért a paraméterek valódi bizonytalansága ennél nagyobb.

## Modellváltozatok

| Változat | Szabad paraméter | log-L (súlyminták, együttes) | log-L (regiszterenkénti) | log-L P(opt) | AIC (együttes + P(opt)) | log-L érvényes (binomiális) |
|---|---|---|---|---|---|---|
| M3A: kiírás szerinti M3: egy Γ, független regiszterek | 5 | -782823 | -782823 | -21661 | 1608979 | -177088 |
| M3C: Γ külön várakozásra és kapuidőre (twirlingenként), független regiszterek | 7 | -780684 | -780684 | -21660 | 1604702 | -176390 |
| M3C+s: ugyanez + költségréteg-szorzó | 8 | -780548 | -780549 | -21658 | 1604429 | -176568 |
| M3Am+s: végső szerkezet, de egyetlen Γ | 8 | -771188 | -775925 | -21651 | 1585694 | -174290 |
| M3Bm+s: végső szerkezet, a kapuidő Γ-ja közös (H_tw) | 9 | -770449 | -775254 | -21651 | 1584218 | -173982 |
| M3Cm: végső, költségréteg-szorzó nélkül | 9 | -770212 | -775640 | -21649 | 1583740 | -174650 |
| M3Cc+s: végső, de lognormális közös szorzóval | 9 | -769768 | -774903 | -21651 | 1582857 | -174354 |
| M3Cm+s: VÉGSŐ M3 | 10 | -769607 | -774374 | -21651 | 1582535 | -173987 |
| M3Cm+s+up: végső + fűtési ráta | 11 | -769607 | -774373 | -21651 | 1582537 | -173987 |

A független regiszteres változatokat a regiszterenkénti súlyhisztogramokra illesztettem (a kiírás szerint), a keverékes változatokat az együttes súlymintára (4⁴ = 256 kimenet áramkörönként).

## A Γ megosztása (H_tw)

| Összevetés | Δ log-L | Szabadsági fok | p |
|---|---|---|---|
| egy Γ → külön Γ_várakozás és közös Γ_kapu | 739,0 | 1 | 0.0e+00 |
| közös Γ_kapu → twirlingenként külön | 842,3 | 1 | 0.0e+00 |

- ΔAIC a végső modellhez képest: egy Γ 3158, közös Γ_kapu 1683.
- A p-értékek tájékoztatók: a likelihood pontosnak veszi a modellt, pedig látható szisztematikus maradék van. A robusztus rész az irány: twirlinggel a mély áramkörökben a 0-súly aránya kisebb (r = 6: 12,9% a 15,4% helyett), a 2-súlyé nagyobb (27,7% a 19,8% helyett).
- A W + várakozás áramkörökön a twirling nem változtat a bomláson (a 0-súly aránya 11,2 / 10,9% és 14,1 / 13,5%), tehát a Γ_várakozás közös.

## Illeszkedés áramkörcsoportonként (végső M3)

Mért / illesztett, %-ban; a 0- és 2-súly a regiszterek átlaga.

| Job | Twirling | Konfiguráció | CZ | τ (µs) | Érvényes | 0-súly | 2-súly | P(opt) utószűrve |
|---|---|---|---|---|---|---|---|---|
| J1_main12 | be | SPAM egy-forró (0) | 0 | 0,0 | 85,1 / 85,2 | 1,6 / 1,4 | 2,4 / 2,5 | – |
| J1_main12 | be | SPAM egy-forró (1) | 0 | 0,0 | 85,3 / 85,9 | 2,6 / 2,5 | 1,4 / 1,2 | – |
| J1_main12 | be | SPAM egy-forró (2) | 0 | 0,0 | 85,7 / 86,0 | 1,1 / 1,3 | 2,6 / 2,4 | – |
| J1_main12 | be | csak W | 40 | 1,3 | 73,7 / 71,2 | 3,7 / 3,5 | 4,2 / 5,5 | 1,09 / 1,23 |
| J1_main12 | be | W + 12,4 µs várakozás | 40 | 13,7 | 54,0 / 51,4 | 11,2 / 11,0 | 3,4 / 5,0 | – |
| J1_main12 | be | W + 17,5 µs várakozás | 40 | 18,8 | 46,4 / 44,9 | 14,1 / 13,9 | 3,7 / 4,7 | – |
| J1_main12 | be | γ = 0 | 76 | 3,6 | 65,4 / 64,7 | 3,8 / 4,5 | 5,9 / 7,5 | 1,81 / 1,69 |
| J1_main12 | be | KM r = 1 | 147 | 5,9 | 48,6 / 48,5 | 6,6 / 6,4 | 11,2 / 12,2 | 7,59 / 7,90 |
| J1_main12 | be | KM r = 2 | 269 | 9,7 | 36,1 / 33,8 | 8,4 / 8,2 | 15,5 / 16,5 | 9,51 / 9,86 |
| J1_main12 | be | fordított előjel r = 3 | 393 | 13,7 | 26,3 / 24,3 | 9,7 / 9,8 | 19,4 / 19,9 | 0,07 / 0,11 |
| J1_main12 | be | KM r = 3 | 393 | 13,7 | 26,6 / 24,3 | 10,1 / 9,8 | 18,8 / 19,9 | 11,51 / 12,02 |
| J1_main12 | be | KM r = 4 | 522 | 18,8 | 17,7 / 17,9 | 11,6 / 11,1 | 22,9 / 22,7 | 11,80 / 12,50 |
| J1_main12 | be | KM r = 6 | 807 | 27,1 | 10,3 / 10,2 | 12,9 / 13,2 | 27,7 / 27,2 | 12,76 / 10,82 |
| J2_A1 | be | csak W | 40 | 1,3 | 74,5 / 71,0 | 3,9 / 3,6 | 3,8 / 5,4 | 1,00 / 1,23 |
| J2_A1 | be | γ = 0 | 76 | 3,6 | 65,1 / 64,5 | 3,8 / 4,6 | 6,0 / 7,4 | 1,53 / 1,69 |
| J2_A1 | be | KM r = 3 | 393 | 13,7 | 26,4 / 24,3 | 9,9 / 9,9 | 18,8 / 19,8 | 12,06 / 12,00 |
| J2_A2 | be | csak W | 40 | 1,3 | 74,3 / 71,5 | 3,7 / 3,4 | 4,0 / 5,5 | 1,29 / 1,23 |
| J2_A2 | be | γ = 0 | 76 | 3,6 | 65,2 / 65,0 | 3,8 / 4,4 | 6,0 / 7,5 | 1,72 / 1,69 |
| J2_A2 | be | KM r = 3 | 393 | 13,7 | 26,6 / 24,4 | 10,2 / 9,7 | 19,1 / 19,9 | 11,64 / 12,03 |
| J4_ref12 | be | csak W | 40 | 1,3 | 75,9 / 72,4 | 3,4 / 3,4 | 3,5 / 5,3 | 1,22 / 1,23 |
| J4_ref12 | be | KM r = 3 | 393 | 13,7 | 27,1 / 24,6 | 9,9 / 9,7 | 18,5 / 19,8 | 12,51 / 12,05 |
| J2_notwirl | ki | csak W | 40 | 1,3 | 77,1 / 75,6 | 3,7 / 3,2 | 3,2 / 3,9 | 1,23 / 1,23 |
| J2_notwirl | ki | γ = 0 | 76 | 3,6 | 72,3 / 68,5 | 3,6 / 4,6 | 4,2 / 5,3 | 1,47 / 1,69 |
| J2_notwirl | ki | KM r = 3 | 393 | 13,7 | 37,6 / 34,3 | 11,1 / 10,7 | 12,7 / 14,0 | 13,77 / 13,50 |
| J4_notwirl12 | ki | SPAM egy-forró (0) | 0 | 0,0 | 86,6 / 87,0 | 1,2 / 1,3 | 2,3 / 2,1 | – |
| J4_notwirl12 | ki | SPAM egy-forró (1) | 0 | 0,0 | 86,7 / 86,3 | 2,4 / 2,5 | 1,1 / 1,2 | – |
| J4_notwirl12 | ki | SPAM egy-forró (2) | 0 | 0,0 | 86,8 / 88,3 | 1,1 / 1,1 | 2,4 / 2,0 | – |
| J4_notwirl12 | ki | csak W | 40 | 1,3 | 77,9 / 76,3 | 3,5 / 3,1 | 3,0 / 3,8 | 1,39 / 1,23 |
| J4_notwirl12 | ki | W + 12,4 µs várakozás | 40 | 13,7 | 56,9 / 54,7 | 10,9 / 10,8 | 2,6 / 3,4 | – |
| J4_notwirl12 | ki | W + 17,5 µs várakozás | 40 | 18,8 | 50,3 / 47,7 | 13,5 / 13,8 | 2,6 / 3,3 | – |
| J4_notwirl12 | ki | γ = 0 | 76 | 3,6 | 72,3 / 69,1 | 3,6 / 4,5 | 4,1 / 5,2 | 1,73 / 1,69 |
| J4_notwirl12 | ki | KM r = 1 | 147 | 5,9 | 59,2 / 55,9 | 7,0 / 6,8 | 7,0 / 8,8 | 7,35 / 8,08 |
| J4_notwirl12 | ki | KM r = 2 | 269 | 9,7 | 45,5 / 43,6 | 9,5 / 8,9 | 10,1 / 11,7 | 10,14 / 10,49 |
| J4_notwirl12 | ki | fordított előjel r = 3 | 393 | 13,7 | 39,8 / 34,6 | 10,1 / 10,6 | 12,0 / 13,9 | 0,12 / 0,09 |
| J4_notwirl12 | ki | KM r = 3 | 393 | 13,7 | 37,9 / 34,6 | 11,4 / 10,6 | 12,0 / 13,9 | 12,74 / 13,52 |
| J4_notwirl12 | ki | KM r = 4 | 522 | 18,8 | 27,3 / 27,4 | 12,9 / 12,5 | 16,5 / 15,8 | 15,34 / 14,99 |
| J4_notwirl12 | ki | KM r = 6 | 807 | 27,1 | 18,3 / 17,9 | 15,4 / 15,4 | 19,8 / 19,0 | 16,24 / 15,36 |

A 95%-os jóslati intervallumon (paraméter-bootstrap + mintavételi zaj) az illesztett csoportok 101 (csoport, mennyiség) párjából 41 van kint. Egy pontos modellnél kb. 5% lenne; a modell tehát a mintavételi hibánál rosszabbul illeszkedik.

## Összevetés az M1 és M2 modellel

Az M1-et és az M2-t ugyanezekre az áramkörökre illesztettem újra, twirlingenként külön, maximum likelihooddal (érvényes darabszám + optimum darabszám). W + várakozásra az M1/M2 a „csak W” értékét adja. Az M3-at a súlymintákra illesztettem, nem az érvényes arányra hangoltam.

| Áramkörök | Modell | Paraméter | log-L érvényes | log-L P(opt) | AIC |
|---|---|---|---|---|---|
| mind (145) | M1 | 6 | -174842 | -21657 | 393009 |
| mind (145) | M2 | 8 | -174814 | -21647 | 392939 |
| mind (145) | M3 a kiírás szerint | 5 | -177088 | -21661 | 397508 |
| mind (145) | M3 (végső) | 10 | -173987 | -21651 | 391297 |
| KM-család (KM, γ = 0, fordított előjel, csak W) (135) | M1 | 6 | -163194 | -21657 | 369714 |
| KM-család (KM, γ = 0, fordított előjel, csak W) (135) | M2 | 8 | -163201 | -21647 | 369713 |
| KM-család (KM, γ = 0, fordított előjel, csak W) (135) | M3 a kiírás szerint | 5 | -166114 | -21661 | 375561 |
| KM-család (KM, γ = 0, fordított előjel, csak W) (135) | M3 (végső) | 10 | -163361 | -21651 | 370044 |
| W + várakozás (4) | M1 | 6 | -6596 | 0 | 13203 |
| W + várakozás (4) | M2 | 8 | -6608 | 0 | 13232 |
| W + várakozás (4) | M3 a kiírás szerint | 5 | -6003 | 0 | 12015 |
| W + várakozás (4) | M3 (végső) | 10 | -5656 | 0 | 11331 |
| SPAM egy-forró (6) | M1 | 6 | -5052 | 0 | 10116 |
| SPAM egy-forró (6) | M2 | 8 | -5005 | 0 | 10025 |
| SPAM egy-forró (6) | M3 a kiírás szerint | 5 | -4971 | 0 | 9951 |
| SPAM egy-forró (6) | M3 (végső) | 10 | -4971 | 0 | 9961 |

Telített határ (minden áramkör a saját mért arányával): érvényes -173512, P(opt) -21572.

**Maradék a mélység szerint** (modell − mért, százalékpont; KM-rámpa):

| Twirling | r | CZ | Érvényes: M1 | M2 | M3 | P(opt) utószűrve: M1 | M2 | M3 |
|---|---|---|---|---|---|---|---|---|
| be | csak W | 40 | -2,1 | -1,9 | -3,1 | +0,1 | +0,1 | +0,1 |
| be | γ = 0 | 76 | +0,2 | -1,2 | -0,5 | -0,0 | +0,0 | +0,0 |
| be | KM r = 1 | 147 | +4,8 | +4,8 | -0,1 | +0,1 | +0,1 | +0,3 |
| be | KM r = 2 | 269 | +1,5 | +1,6 | -2,3 | -0,0 | +0,0 | +0,3 |
| be | KM r = 3 | 393 | -0,3 | -0,2 | -2,3 | -0,1 | -0,2 | +0,1 |
| be | KM r = 4 | 522 | +0,5 | +0,7 | +0,2 | +1,0 | +0,9 | +0,7 |
| be | KM r = 6 | 807 | -2,3 | -2,0 | -0,1 | +0,2 | +0,0 | -1,9 |
| be | fordított előjel r = 3 | 393 | +0,1 | +0,2 | -2,0 | +0,3 | +0,0 | +0,0 |
| ki | csak W | 40 | -1,8 | -1,7 | -1,6 | -0,1 | -0,1 | -0,1 |
| ki | γ = 0 | 76 | -1,8 | -2,5 | -3,5 | +0,1 | +0,1 | +0,1 |
| ki | KM r = 1 | 147 | +2,0 | +2,0 | -3,3 | +0,6 | +0,7 | +0,7 |
| ki | KM r = 2 | 269 | +2,6 | +2,6 | -1,9 | +0,1 | +0,1 | +0,3 |
| ki | KM r = 3 | 393 | -0,2 | -0,1 | -3,3 | +0,0 | -0,1 | +0,3 |
| ki | KM r = 4 | 522 | +1,8 | +1,9 | +0,1 | -0,3 | -0,5 | -0,4 |
| ki | KM r = 6 | 807 | -1,8 | -1,7 | -0,4 | +0,4 | +0,0 | -0,9 |
| ki | fordított előjel r = 3 | 393 | -2,2 | -2,2 | -5,2 | +0,2 | -0,0 | -0,0 |

## A feltevések ellenőrzése

**Regiszterek függetlensége** (érvényes arány / a regiszterenkénti egy-forró arányok szorzata; 1 = független):

| Job | Konfiguráció | Mért hányados | A végső M3 hányadosa |
|---|---|---|---|
| J1_main12 | KM r = 1 | 1,141 | 1,189 |
| J1_main12 | KM r = 2 | 1,202 | 1,186 |
| J1_main12 | KM r = 3 | 1,230 | 1,163 |
| J1_main12 | KM r = 4 | 1,232 | 1,138 |
| J1_main12 | KM r = 6 | 1,241 | 1,091 |
| J1_main12 | γ = 0 | 1,045 | 1,101 |
| J1_main12 | SPAM egy-forró (0) | 1,004 | 1,000 |
| J1_main12 | SPAM egy-forró (1) | 1,002 | 1,000 |
| J1_main12 | SPAM egy-forró (2) | 1,001 | 1,000 |
| J1_main12 | W + 12,4 µs várakozás | 1,043 | 1,038 |
| J1_main12 | W + 17,5 µs várakozás | 1,043 | 1,035 |
| J1_main12 | csak W | 1,049 | 1,047 |
| J1_main12 | fordított előjel r = 3 | 1,239 | 1,163 |
| J4_notwirl12 | KM r = 1 | 1,123 | 1,141 |
| J4_notwirl12 | KM r = 2 | 1,166 | 1,178 |
| J4_notwirl12 | KM r = 3 | 1,207 | 1,176 |
| J4_notwirl12 | KM r = 4 | 1,264 | 1,163 |
| J4_notwirl12 | KM r = 6 | 1,302 | 1,131 |
| J4_notwirl12 | γ = 0 | 1,039 | 1,046 |
| J4_notwirl12 | SPAM egy-forró (0) | 0,999 | 1,000 |
| J4_notwirl12 | SPAM egy-forró (1) | 1,001 | 1,000 |
| J4_notwirl12 | SPAM egy-forró (2) | 1,000 | 1,000 |
| J4_notwirl12 | W + 12,4 µs várakozás | 1,029 | 1,014 |
| J4_notwirl12 | W + 17,5 µs várakozás | 1,029 | 1,013 |
| J4_notwirl12 | csak W | 1,038 | 1,017 |
| J4_notwirl12 | fordított előjel r = 3 | 1,178 | 1,176 |

- A kiolvasási szorzatállapotokon a hányados 1,00: a kiolvasás regiszterenként független. Az áramkörökön 1,03–1,30, és a mélységgel nő.
- A „csak W” áramkörön a korreláció két regiszterpárra (0–3 és 1–2) korlátozódik (páronként 1,018, a többi 1,00). Ezt a közös szorzós keverék nem tudja visszaadni; ott a modell átlagosan jó, páronként nem.

**Egyenletes eloszlás a szektoron belül** (az egy-forrónak mért regiszterekben a gerjesztés helye; elvárt 1/3–1/3–1/3):

| Konfiguráció | Twirling | Legnagyobb eltérés 1/3-tól | Jellemző mintavételi hiba |
|---|---|---|---|
| csak W | be | 0,6 pont | 0,2 pont |
| csak W | ki | 1,9 pont | 0,3 pont |
| W + 12,4 µs várakozás | be | 4,1 pont | 1,1 pont |
| W + 12,4 µs várakozás | ki | 3,8 pont | 1,1 pont |
| W + 17,5 µs várakozás | be | 5,8 pont | 1,2 pont |
| W + 17,5 µs várakozás | ki | 4,1 pont | 1,1 pont |

- A W-állapoton az egyenletesség teljesül-e, azt a fenti eltérés mutatja; a várakozás után a gerjesztés helye a qubitenkénti T1 különbségei miatt eltolódhat. A QAOA-áramkörökben az ideális eloszlás sem egyenletes a regiszteren belül; ott a feltevés csak a kiolvasási hibák qubitenkénti különbségén keresztül számít (másodrendű).

## Mintán kívüli ellenőrzés, rögzített paraméterekkel

A paraméterek a fenti illesztésből valók, semmi nincs újraillesztve. Az intervallum a paraméter-bootstrapot és az új mérés mintavételi zaját tartalmazza, a napok közti driftet **nem**.

### 1. futás (2026-11-18), DD nélkül, twirlinggel

Kint: **6 / 15** pár. Az 1. futás és az ismétlés kiolvasási hibái a jobhoz mentett kalibrációból valók (2026-11-12-i bejegyzések), nem a job saját SPAM-méréséből.

| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |
|---|---|---|---|---|---|
| run_dd_off | csak W | 40 | 71,8 / 71,6 [70,7; 72,5] | 3,2 / 3,4 [3,2; 3,5] | 1,39 / 1,23 [1,00; 1,49] |
| run_dd_off | γ = 0 | 76 | 61,5 / 65,1 [64,1; 66,1] **KINT** | 3,6 / 4,3 [4,1; 4,6] **KINT** | 2,04 / 1,69 [1,33; 2,04] |
| run_dd_off | fordított előjel r = 3 | 393 | 26,7 / 24,4 [23,6; 25,2] **KINT** | 9,3 / 9,7 [9,4; 10,0] **KINT** | 0,00 / 0,11 [0,00; 0,25] |
| run_dd_off | KM r = 3 | 393 | 26,4 / 24,4 [23,6; 25,3] **KINT** | 9,9 / 9,7 [9,5; 10,0] | 11,07 / 12,03 [10,67; 13,33] |
| run_dd_off | KM r = 4 | 522 | 19,3 / 17,9 [17,2; 18,8] **KINT** | 10,9 / 11,1 [10,8; 11,4] | 11,72 / 12,52 [11,15; 14,35] |

### Ismétlés (2026-11-19 00:45), DD nélkül, twirlinggel

Kint: **10 / 15** pár. Az 1. futás és az ismétlés kiolvasási hibái a jobhoz mentett kalibrációból valók (2026-11-12-i bejegyzések), nem a job saját SPAM-méréséből.

| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |
|---|---|---|---|---|---|
| run_dd_off | csak W | 40 | 76,2 / 71,6 [70,7; 72,5] **KINT** | 3,7 / 3,4 [3,2; 3,5] **KINT** | 1,29 / 1,23 [1,00; 1,49] |
| run_dd_off | γ = 0 | 76 | 68,1 / 65,1 [64,1; 66,1] **KINT** | 3,9 / 4,3 [4,1; 4,6] **KINT** | 1,80 / 1,69 [1,33; 2,04] |
| run_dd_off | fordított előjel r = 3 | 393 | 32,9 / 24,4 [23,6; 25,2] **KINT** | 8,6 / 9,7 [9,4; 10,0] **KINT** | 0,09 / 0,11 [0,00; 0,25] |
| run_dd_off | KM r = 3 | 393 | 31,3 / 24,4 [23,6; 25,3] **KINT** | 9,4 / 9,7 [9,5; 10,0] **KINT** | 12,78 / 12,03 [10,67; 13,33] |
| run_dd_off | KM r = 4 | 522 | 22,4 / 17,9 [17,2; 18,8] **KINT** | 10,8 / 11,1 [10,8; 11,4] | 15,15 / 12,52 [11,15; 14,35] **KINT** |

### 1. futás, DD-vel (XpXm): a DD nincs a modellben, csak tájékoztatás

Kint: **7 / 15** pár. 

| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |
|---|---|---|---|---|---|
| run_dd_on | csak W | 40 | 70,6 / 71,6 [70,7; 72,5] **KINT** | 3,3 / 3,4 [3,2; 3,5] | 1,30 / 1,23 [1,00; 1,49] |
| run_dd_on | γ = 0 | 76 | 56,8 / 65,1 [64,1; 66,1] **KINT** | 4,2 / 4,3 [4,1; 4,6] | 1,99 / 1,69 [1,33; 2,04] |
| run_dd_on | fordított előjel r = 3 | 393 | 25,3 / 24,4 [23,6; 25,2] **KINT** | 9,1 / 9,7 [9,4; 10,0] **KINT** | 0,12 / 0,11 [0,00; 0,25] |
| run_dd_on | KM r = 3 | 393 | 23,8 / 24,4 [23,6; 25,3] | 9,7 / 9,7 [9,5; 10,0] | 10,45 / 12,03 [10,67; 13,33] **KINT** |
| run_dd_on | KM r = 4 | 522 | 15,9 / 17,9 [17,2; 18,8] **KINT** | 11,2 / 11,1 [10,8; 11,4] | 10,87 / 12,52 [11,15; 14,35] **KINT** |

### Ismétlés, DD-vel (XpXm): csak tájékoztatás

Kint: **6 / 15** pár. 

| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |
|---|---|---|---|---|---|
| run_dd_on | csak W | 40 | 75,1 / 71,6 [70,7; 72,5] **KINT** | 4,0 / 3,4 [3,2; 3,5] **KINT** | 1,43 / 1,23 [1,00; 1,49] |
| run_dd_on | γ = 0 | 76 | 62,7 / 65,1 [64,1; 66,1] **KINT** | 4,4 / 4,3 [4,1; 4,6] | 1,57 / 1,69 [1,33; 2,04] |
| run_dd_on | fordított előjel r = 3 | 393 | 28,4 / 24,4 [23,6; 25,2] **KINT** | 9,5 / 9,7 [9,4; 10,0] | 0,07 / 0,11 [0,00; 0,25] |
| run_dd_on | KM r = 3 | 393 | 27,2 / 24,4 [23,6; 25,3] **KINT** | 9,8 / 9,7 [9,5; 10,0] | 11,81 / 12,03 [10,67; 13,33] |
| run_dd_on | KM r = 4 | 522 | 19,4 / 17,9 [17,2; 18,8] **KINT** | 11,2 / 11,1 [10,8; 11,4] | 11,36 / 12,52 [11,15; 14,35] |

### 15 qubit (J3_q15), a 12 qubites paraméterekkel

Kint: **9 / 12** pár. 

| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |
|---|---|---|---|---|---|
| J3_q15 | csak W | 35 | 69,5 / 69,9 [69,2; 70,4] | 3,7 / 2,9 [2,8; 3,0] **KINT** | 0,75 / 0,82 [0,71; 0,99] |
| J3_q15 | KM r = 2 | 384 | 14,0 / 22,3 [21,6; 22,8] **KINT** | 11,4 / 8,8 [8,6; 9,0] **KINT** | 5,39 / 6,03 [5,29; 6,72] |
| J3_q15 | fordított előjel r = 3 | 582 | 6,7 / 13,3 [12,7; 13,8] **KINT** | 13,0 / 10,7 [10,4; 10,9] **KINT** | 0,29 / 0,05 [0,00; 0,15] **KINT** |
| J3_q15 | KM r = 3 | 582 | 6,5 / 13,3 [12,7; 13,8] **KINT** | 13,3 / 10,7 [10,5; 10,9] **KINT** | 5,06 / 7,32 [6,45; 8,19] **KINT** |

### 15 qubit, a régió kalibrációs hányadosával skálázva

Kint: **11 / 12** pár. Skálázás: kapuhibák ×0,79 (átlagos CZ-hiba hányadosa), bomlás ×1,26 (átlagos 1/T1 hányadosa).

| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |
|---|---|---|---|---|---|
| J3_q15 | csak W | 35 | 69,5 / 71,8 [71,2; 72,4] **KINT** | 3,7 / 2,6 [2,5; 2,7] **KINT** | 0,75 / 0,82 [0,68; 0,96] |
| J3_q15 | KM r = 2 | 384 | 14,0 / 27,7 [27,0; 28,3] **KINT** | 11,4 / 8,0 [7,8; 8,2] **KINT** | 5,39 / 6,34 [5,69; 7,03] **KINT** |
| J3_q15 | fordított előjel r = 3 | 582 | 6,7 / 17,9 [17,3; 18,5] **KINT** | 13,0 / 9,7 [9,5; 10,0] **KINT** | 0,29 / 0,04 [0,00; 0,11] **KINT** |
| J3_q15 | KM r = 3 | 582 | 6,5 / 17,9 [17,3; 18,5] **KINT** | 13,3 / 9,7 [9,5; 10,0] **KINT** | 5,06 / 8,10 [7,26; 8,89] **KINT** |

### 2. futás, XpXm DD-kar: csak tájékoztatás

Kint: **6 / 9** pár. 

| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |
|---|---|---|---|---|---|
| J2_xpxm | csak W | 40 | 74,0 / 70,3 [69,5; 71,2] **KINT** | 3,8 / 3,5 [3,3; 3,6] **KINT** | 1,28 / 1,23 [1,00; 1,49] |
| J2_xpxm | γ = 0 | 76 | 58,5 / 63,9 [63,1; 64,9] **KINT** | 4,8 / 4,5 [4,2; 4,6] **KINT** | 1,73 / 1,69 [1,38; 2,03] |
| J2_xpxm | KM r = 3 | 393 | 23,1 / 24,1 [23,3; 25,0] **KINT** | 10,7 / 9,8 [9,4; 10,1] **KINT** | 10,93 / 12,00 [10,86; 13,36] |

### 2. futás, XY4 DD-kar: csak tájékoztatás

Kint: **4 / 9** pár. 

| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |
|---|---|---|---|---|---|
| J2_xy4 | csak W | 40 | 74,0 / 70,9 [69,9; 72,0] **KINT** | 4,0 / 3,4 [3,3; 3,6] **KINT** | 1,13 / 1,23 [1,02; 1,53] |
| J2_xy4 | γ = 0 | 76 | 64,7 / 64,5 [63,4; 65,4] | 4,1 / 4,4 [4,2; 4,6] **KINT** | 1,76 / 1,69 [1,37; 2,01] |
| J2_xy4 | KM r = 3 | 393 | 27,1 / 24,2 [23,4; 25,0] **KINT** | 9,9 / 9,7 [9,5; 10,0] | 10,77 / 12,01 [10,64; 13,30] |

## Korlátok

- **A három bővítés utólagos.** A külön Γ-kat, a keveréket és a költségréteg-szorzót az adat láttán vezettem be; az illesztett futásokon mért egyezés nem független megerősítés. A próba a 4. futás.
- **A „rossz lövések” keveréke leíró.** Azt mondja, hogy a hibák lövésenként csomósodnak, de az okát nem (pl. regiszterek közti kétqubites hibák, időben ingadozó hibaráta). Páronkénti szerkezetet nem ad vissza.
- **Egyenletes CZ-elosztás.** A regiszterenkénti billenési lehetőségek száma nem az ISA-ból, hanem a 2N/n közelítésből jön.
- **Egy nap, egy régió.** Minden illesztett adat 2026-11-19 16:18–16:31 közötti, ugyanazon a 12 qubiten.
