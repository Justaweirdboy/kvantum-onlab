# tm3b: L(6), költségben illesztett KM- és büntetőtagos karok, hardver/M1 arány-kontraszt (előre rögzített terv)

**Mikor készült:** 2026-12-01 kb. 03:50, a tm3 beküldése és minden tm3-gépi adat előtt, és a tm3b friss példányai, áramkörei és jóslatai előtt. Hash: `terv_tm3b.sha256`. Alap: `..\csomag_tm3\terv_tm3_kieg.md` 8. pont (`6954d9f9…`). A végrehajtás paraméterei a `tm3b_config.json`-ban vannak; ennek hashe alább szerepel, és a csomag minden lépése ellenőrzi.

tm3b_config.json SHA-256: dc69a8ba50f1732d994d9820c158fc45e544f7110d84fbb4a8feac97e14a7e51

## 0. Amit e terv előtt láttam

- A tm3 terve, kiegészítése, kapuja nem (a tm3 kapuja ekkor még nem futott), a tm3 friss példányainak 6 M1-értéke a folyamatnaplóból.
- L(6) M1-hangolás (`..\noisy2_L6.json`), kiválasztó átlagok:

| kar | CZ | idő | M1 nyers P(opt) | ideális |
|---|---|---|---|---|
| c r5 | 824 | 31,1 µs | 1,865% | 12,28% |
| c r3 | 500 | 19,7 µs | 1,749% | 5,47% |
| d 0,75γmax r8 | 816 | 20,0 µs | 3,235% | 14,09% |
| d 0,75γmax r6 (tm3) | 612 | 16,0 µs | 3,430% | 10,27% |

- A 14. futás arány-kontrasztja (példányonként Z_i = P_c,i/M̄_c − P_d,i/M̄_d): Z̄ = −0,251 (R_km 0,681, R_pen 0,933), SD 0,707. Felbontás: M1-jóslat szerinti Z-szórás 0,431, lövészaj 0,465, többlet 0,313.

## 1. Kérdés

Felhasználók nélkül (L(6), 12 bináris qubit), azonos CZ-számnál nagyobb-e a KM gépi vesztesége az M1-jóslathoz képest, mint a büntetőtagosé? A 14. futás T(4,4)-en, azonos költségű karokkal ezt mérte (0,68 vs 0,93). Ha L(6)-on is így van, a KM M1-en felüli többletvesztesége nem a felhasználókhoz kötött.

## 2. Karok

| szerep | kar | rámpa | elrendezés | CZ | a választás oka |
|---|---|---|---|---|---|
| km | c r5 | `sel_km.json` L6\|5 | L6\|c | 824 | a tm3 KM-karja |
| pen | d 0,75γmax r8 | `noisy2\ramps_extra.json` L6\|0.75gmax\|8 | L6\|d | 816 | CZ-ben illesztve a c r5-höz |
| km_shallow | c r3 | `sel_km.json` L6\|3 | L6\|c | 500 | időben illesztve a d r8-hoz |

Fordítás, ütemezés, dekóder, SPAM, horgony, twirl/DD és kalibráció (15. futás) a tm3-mal azonos.

## 3. Döntési szabály (elsődleges)

- Példányonként Z_i = P_c5,i / M̄_c5 − P_d8,i / M̄_d8 (mért nyers P(opt)). M̄ az adott kar befagyasztott M1-jóslatának átlaga a teljes jobok példányain.
- **Jobok mint blokkok:** J = 3 job (A, B, C), jobonként 57 példány. Z̄ = (1/J)·Σ_j Z̄_j; SE² = (1/J²)·Σ_j s²_j/n_j; Welch–Satterthwaite szabadságfok a J komponensre; kétoldali t-próba, α = 5%.
- **Kimenetek:**
  - Z̄ < 0, elutasítva: „azonos CZ-számnál a KM M1-hez viszonyított gépi vesztesége nagyobb, mint a büntetőtagosé (felhasználók nélkül)”;
  - Z̄ > 0, elutasítva: „… kisebb, mint a büntetőtagosé”;
  - különben: „nincs kimutatható különbség” (nem ekvivalencia).
- **Teljesség:** mint a tm3-ban. Ítélet ≥ 2 teljes jobbal, csak a teljes jobokon; 1 teljes job: leíró; 0: nincs adat. Mindhárom jobot beküldöm, mielőtt bármelyik eredményét megnézném.
- Összevonás a tm3-mal vagy korábbi futásokkal nincs.

## 4. Másodlagos (próbák „másodlagos” címkével, és leíró)

- V_i = P_c3/M̄_c3 − P_d8/M̄_d8 (időben illesztett KM kontra büntetőtagos), job-blokkolt próba.
- W_i = P_c3/M̄_c3 − P_c5/M̄_c5 (a KM hossza L(6)-on), job-blokkolt próba.
- Leíró: R karonként (bootstrap 95%, job-rétegzett), ρ = R_c5/R_d8; a nyers Δ (c5 − d8, c3 − d8) job-blokkolt CI-vel; horgony, SPAM.

## 5. Példányok, jobok, lövések

- **Példányok:** a projekt generátora és szűrője, L(6), seed 8000-től, az első 171 megtartott. Átfedés-ellenőrzés a tm3-mal és minden korábbi listával; azonos méretű átfedésnél leáll.
- **Kiosztás:** seed szerint növekvő sorrend, a k. példány a `jobs[k mod 3]` jobba.
- **Pubok jobonként:** SPAM ×2 (512), horgony (512, bájtazonosan), majd példányonként a három kar a (km, pen, km_shallow) hat permutációján k mod 6 szerint körbe. 3 + 57·3 = 174 pub.
- **Lövésszám:** a legnagyobb 16-tal osztható érték, amellyel minden job becsült elszámolt ideje ≤ 30 s (a tm3 képlete).
- **Gépidő:** a tm3b összesen legfeljebb 300 s mínusz a tm3 ténylegesen elszámolt ideje (a tm3 lekérési `job_meta.json`-jaiból). A futtató ezt beküldés előtt ellenőrzi.

## 6. Jóslat és kapu

- **Sorrend:** terv (hash) → példányok → áramkörök → M1-jóslat (15. futás kalibrációja) → kapu → befagyasztás → önteszt, ellenőrzés, review → beküldés.
- **Szórásmodell jobonként:** σ²_j = Var_i(Z_i, az M1-jóslat szerint) + átlagos lövésvariancia (Σ_a P_a(1−P_a)/(lövés·M̄_a²)) + 0,313² (a 14. futás többlete).
- **Az M1 Z̄ = 0-t jósol,** ezért az erőt alternatívákra számolom.
- **GO, ha mindkettő teljesül:**
  - erő ≥ 80% Z = −0,25-nél (a 14. futás hatása);
  - erő ≥ 50% Z = −0,125-nél.
- **Tervezési becslés:** SD ≈ 0,70, J = 3 mellett SE ≈ 0,054; erő kb. 99% és 63%. J = 2 mellett a második feltétel (kb. 47%) nem teljesülne, ezért J = 3.
- **NO-GO** esetén nincs befagyasztás és beküldés.

## 7. Mechanikus leállás

- Ha a tm3b kapujánál a heti Claude-használat ≥ 36%, nem küldöm be.
- Ha a review blokkoló hibát talál, és az egy javítási körben nem szűnik meg, nem küldöm be.
- Ha nem fér bele az éjszakába, követő vizsgálatként írom le.
- A tm3 sosem vár a tm3b-re.
