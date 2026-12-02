# m = 3 gépi terv (terv_m3_gep.md): K1, m3 T(2,3), KM kontra büntetőtagos az ibm_kingstonon

2026-12-02. Ez a terv a `terv_m3.md` (`7a60124b…`) 8. pontja és a `terv_m3_kieg.md` (`8f809fce…`) 4. pontja szerinti külön gépi terv. A futó friss példányok, a jóslataik és minden gépi adat előtt készül; a hashe a `terv_m3_gep.sha256`-ban, és a manifest is rögzíti.

## 1. Miért ez a jelölt (a `terv_m3.md` 7. pontjának mechanikus kapuja)

**A K1 (m3 T(2,3), c3 vs d3) mélysége a szabály szerint r = 1** (`depth_m3.json`):
- a két kar átlagos M1 nyers P(opt)-jának minimuma a 10 kiválasztó példányon r = 1-en 1,08%, r = 2-n 0,98%;
- mindkét mélység ≤ 900 CZ.

**A K1 a 30 tesztpéldányon** (`gate_m3.json` jelöltsora):

| feltétel | érték | követelmény | eredmény |
|---|---|---|---|
| M1 nyers P(opt), c3 | 1,39% | ≥ 0,5% és ≥ 3 × 0,28% | teljesül |
| M1 nyers P(opt), d3 | 0,91% | ≥ 0,5% és ≥ 3 × 0,28% | hajszálon teljesül |
| erő Z = −0,20-nál | 99,4% | ≥ 80% | teljesül |
| erő Z = −0,10-nél | 61% | ≥ 50% | teljesül |

Az erő a tervezési modell szerint: N = 410, 5 job, σ_extra = 0,645.

**A K2-t és a K3/K4-et** a `terv_m3.md` 7.4 pontja szerint értékelem; a választást a `gate_m3.json` rögzíti. Ez a terv csak akkor érvényes, ha ott `pick = K1`.

## 2. Kérdés és olvasat (a `terv_m3_kieg.md` 4. pontja)

**Kérdés:** van-e M1-en felüli KM-többletveszteség az m = 3-as áramkörön, ahol a KM-keverő a felhasználókon ül (2 felhasználó × 1 réteg), és a költségréteg harmad- és negyedfokú?

**Elsődleges:**
- Z_i = P_c3,i/M̄_c3 − P_d3,i/M̄_d3;
  - P: mért nyers P(opt), az optimális érvényes bitsztringek beütésaránya;
  - M̄: a kar befagyasztott M1 nyers P(opt)-jának átlaga az összes futó példányon.
- Job-blokkolt Welch-próba, a teljes jobokon, kétoldali α = 5%.

**Előre rögzített olvasat:**
- Z̄ szignifikánsan < 0: „van M1-en felüli KM-többletveszteség az m = 3-as áramkörön”.
- Z̄ nem szignifikáns, és a CI kizárja a −0,10-et: „nincs kimutatható M1-en felüli KM-többletveszteség (a CI kizárja a −0,10-et)”.
- Z̄ nem szignifikáns, és a CI tartalmazza a −0,10-et: „nem informatív (a CI a −0,10-et is tartalmazza)”.
- Z̄ szignifikánsan > 0: „a KM az M1-hez mérve kevesebbet veszít, mint a büntetőtagos”.
- A tm3 Z_T-jével (−0,20) csak leíróan vetem össze: más nap, más áramkör, ott 16 KM-keverő-alkalmazás volt, itt 2.

**Másodlagos (leíró):**
- nyers Δ = P_c3 − P_d3 a befagyasztott M1-Δ-hoz mérve (z);
- R_c3, R_d3 és ρ = R_c3/R_d3, job-rétegzett bootstrap 95%;
- érvényes arány;
- a c3-karon a tiltott felhasználói 11 kód aránya, gép/M1 (bármely felhasználói regiszter 11);
- a horgony P(opt)-ja jobonként az M1-hez mérve;
- SPAM-bitflip;
- Cochran Q a jobok között.

## 3. Példányok, karok, jobok

**Példányok:**
- friss m3 T(2,3) példányok seed 20000-től a projekt szűrőjével (a mohó nem optimális, n_opt/n_feas ≤ 0,02);
- az átfedés 0 a `instances_m3.json`-nal és a `teljes_modell` minden más példánylistájával (n, p, m, seed szerint);
- **N = 5 × 78 = 390,** jobonként egymás utáni blokk, A–E;
- a karok sorrendje jobon belül példányonként váltakozik (c3, d3; majd d3, c3; …).

**Karok** (a `terv_m3.md` hangolásából, változatlanul):

| kar | rámpa | λ | CZ | időtartam |
|---|---|---|---|---|
| c3, r = 1 | `sel_c3_T2_3.json` r = 1 | – | kb. 427 | 23,6 µs |
| d3, r = 1 | `sel_d3_T2_3.json` r = 1 | 0,75 · γmax | kb. 426 | 23,3 µs |

- **Közös elrendezés:** `m3\noisy\layouts.json` `T2_3|c3+d3`.
- **Fordítás:** level 3, seed 0–9, a legkevesebb CZ; ALAP, 16 dt.
- **Ideális ellenőrzés:** dev < 1e-6.

**Jobonként:**
- SPAM 2 × 512 lövés + horgony (`c8_r3__i1013`) 512 lövés + 2 × 78 pub × 480 lövés = 159 pub;
- becsült számlázott idő kb. 25,8 s;
- `--max-exec 30`, **összesen ≤ 150 s.**
- Runtime-twirl, mérés-twirl és DD ki.

## 4. Kapu a ténylegesen futó példányokon (a beküldés előtt; `pkg_m3.py --gate`)

**GO** csak akkor, ha mind teljesül:
1. **M1-padló:** mindkét kar átlagos M1 nyers P(opt)-ja ≥ 0,5% és ≥ 3 × a véletlen tipp (n_opt/2^q).
2. **Erő** (job-blokkolt, a kiértékelő próbájával azonos formában):
   - ≥ 80% Z = −0,20-nál és ≥ 50% Z = −0,10-nél (a jósolt hatás felénél), σ_extra = 0,645;
   - érzékenység 0,34 és 0, leíró.
3. **QPU:**
   - keret = min(150 s, a tm4 utáni maradék − 30 s); a maradékot a `tm4_session.md` végéről és a `--usage --account uj` lekérdezésből veszem;
   - ha a keret < 150 s, a jobok számát a keretbe férő egész számra csökkentem (a hiányzó jobok „nem beküldött”-ként szerepelnek), és az erőt erre számolom újra.
4. **A `tm4_session.md` első sora „LEZÁRVA”.**
5. **A heti Claude-használat a kapunál < 45%.**

## 5. Menet

1. A terv és a config hash-elése (`terv_m3_gep.sha256`), utána `--instances`, `--build`, `--predict` (részekben), `--merge-pred`, `--gate`.
2. **Független review** (kód + terv + kapu), amíg „beküldhető” nem lesz.
   - Ha blokkoló hibát talál, és az egy javítási körben nem szűnik meg, nincs beküldés.
   - A javítás a befagyasztás előtt történik.
3. `--freeze --review-ok`, selftest, `sha256sum -c hashes_m3.sha256`, valódi `--dry-run J --real-backend --account uj` minden jobra.
4. `--usage --account uj` (keret, `d2d_m3` tagű jobok: 0).
5. **Beküldés:** jobonként pontosan egy `--submit J --max-exec 30 --account uj`, egymás után. A beküldés után tag-ellenőrzés (pontosan annyi `d2d_m3` job, ahány beküldés).
6. **Lekérés és kiértékelés:** `--fetch`, majd a befagyasztott `eval_m3.py` változtatás nélkül; eredmény a `HARDVER_EREDMENY_m3.md`-ben.

## 6. Leállási szabályok

- **A kapu NO-GO:** a csomag befagyasztatlanul marad, nincs beküldés; a NO-GO indoklással a `m3_eredmeny.md`-be kerül.
- **A tm4 08:00-ig nem „LEZÁRVA”:** ma reggel nincs beküldés. A csomag befagyasztva marad, a helyzetet jelentem.
- **Egy job beküldése meghiúsul:** az a job hiányzik; nem küldöm újra, kivéve, ha a szerveren igazoltan nincs `d2d_m3_{J}` tagű job és helyi beküldési jegyzőkönyv sem (a futtató őre).
- **Hiányzó vagy hibás job:** a kiértékelés a teljes jobokon fut; 1 teljes job alatt nincs próba.
