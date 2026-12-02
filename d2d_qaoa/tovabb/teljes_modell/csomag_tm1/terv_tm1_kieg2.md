# Második kiegészítés a tm1-tervhez (terv_tm1_kieg2.md)

2026-11-30, 06:58. Mikor készült:
- a csomag befagyasztása (`predictions_tm1.json` `bf6fd218…`, `hashes_tm1.sha256`) után;
- minden tm1-hardveradat előtt.

A `terv_tm1.md` (`026fe921…`), a `terv_tm1_kieg.md` (`5a145646…`) és a befagyasztott fájlok változatlanok. A döntési szabály (párosított kétoldali t-próba, α = 5%, három kimenet, teljesség) **változatlan**.

Ez a fájl a csomag saját M1-jóslatát rögzíti, és azt, hogy a `terv_tm1_kieg.md` mely számai a 30 tesztpéldányra vonatkoznak, nem a 86 csomagpéldányra. Hash: `terv_tm1_kieg2.sha256`.

## 1. A csomag M1-jóslata

Forrás: `predictions_tm1.json`, a 86 friss példány (5000–5085) a 13. futás kalibrációjával, a megépített ISA-kon.

| | c_r4 (KM) | d_r4 (büntetőtagos) |
|---|---|---|
| nyers P(opt) | 1,086% | 1,257% |
| érvényes arány | 66,6% | 69,2% |
| P(opt ∣ érv.) | 1,63% | 1,86% |
| ideális P(opt) | 7,29% | 7,10% |

- **Δ = −0,171 pont.** A példányok 35/86-án c > d.
- **Szórás.** σ_b = 0,491 pont, σ_shot = 0,608 pont, σ_Δ = 0,781 pont, SE(N = 86) = 0,084 pont.
- **Horgony:** 9,47% (a csomag4 saját jóslata ugyanerre 9,23% volt; mérve 10,12–11,91%).

## 2. A szükségességi sáv a csomag számaival

- **A sáv** [0,82·M_c − 0,93·M_d; 0,93·M_c − 0,82·M_d] = **[−0,28; −0,02] pont**. Ez a 0-t éppen nem tartalmazza.
- **A terv2 3. pontját nem alkalmazom utólag újra.** Az a 30 tesztpéldányra volt előre rögzítve ([−0,13; +0,11], tartalmazza a 0-t), és ott teljesült.
- **A két forrást nem választottam szét.** Az eltérés a tesztkészlettől (Δ ≈ −0,01) két forrásból jöhet:
  - a példánykészletből;
  - a kalibrációból és az ISA-ból.

  A d ideális P(opt)-ja 5,74%-ról 7,10%-ra nő, ez a 30-as átlag SE-jének kb. 1,8-szerese. A c-é csak 7,01%-ról 7,29%-ra. Ez arra utal, hogy főleg a példánykészlet számít. Külön futást nem végzek.

## 3. A CZ-túlélési görbe a csomag példányain

A számítás ugyanaz, mint a `terv_tm1_kieg.md` 2. pontjában: túlélés c 0,2539, d 0,2500, szorozva a 86 példány ideális P(opt)-jával.

| jóslat | P_c | P_d | Δ | σ_Δ | erő, N = 86 |
|---|---|---|---|---|---|
| görbe | 1,85% | 1,78% | **+0,075 pont** | 1,04 | 10% |
| görbe × 0,7 | 1,30% | 1,24% | **+0,053 pont** | 0,81 | 9% |

**Mire vonatkoznak a korábbi számok.** A tesztkészletre, nem a csomagpéldányokra:
- a `terv_tm1_kieg.md` +0,24 és +0,35 pontja;
- az `eval_tm1.py`-ba írt állandók;
- a `terv_tm1_kieg.md` táblájának „M1 ≈ 0, erő ≈ 5%” sora.

## 4. Erő és megkülönböztetés a csomag jóslataival

**Erő a döntési szabályra, ha a valódi Δ = −0,171 pont:**

| | σ_Δ = 0,781 (jóslat) | σ_Δ = 0,923 (terv) |
|---|---|---|
| N = 86 | 52% | 40% |
| N = 43 | 29% | 22% |

**A két pontjóslat megkülönböztetése** (leíró, a döntési szabályon kívül).
- Az M1 −0,171 pontja és a görbe +0,05…+0,08 pontja között 0,22–0,25 pont a különbség.
- Ha az egyik igaz, a 95%-os CI a másikat 59–84% eséllyel zárja ki (σ_Δ 0,92 és 0,78 között).
- Ha a valódi Δ = −0,171, a CI 8–19% eséllyel fedi le az egész [−0,13; +0,11] sávot.

## 5. Az eredmény olvasata (a `terv_tm1_kieg.md` 3. pontjának kiegészítése)

**Mit közöl a jelentés.** A mért CI-t a csomagra érvényes két pontjóslathoz is viszonyítja:
- az M1 −0,171 pontjához (ezt az `eval_tm1.py` már kiírja „M1 mean Δ”-ként);
- a görbe +0,075 és +0,053 pontjához (ezt kézzel, e fájl alapján).

A +0,24 és +0,35 pontos összevetést, amelyet az `eval_tm1.py` kiír, a tesztkészletre vonatkozóként kell olvasni.

**Ha a szülő session az állandók cseréjét kéri.** Az `eval_tm1.py` újrabefagyasztása új predictions-hasht és új job-tageket jelent. Erről a szülő session dönt; ebben a sessionben nem csinálom meg.

Ekvivalencia-szabályt továbbra sem vezetek be.

Megjegyzés. A 3. pont erőoszlopa a görbe saját σ_Δ-jával (1,04 és 0,81 pont) számolt. A terv σ_Δ-jával (0,923) az erő 12% és 8%.
