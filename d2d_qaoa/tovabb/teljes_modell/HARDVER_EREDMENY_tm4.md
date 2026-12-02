# A KM többletvesztesége 2 és 4 felhasználóval, a teljes modellen, 12 qubiten (tm4): 18. kingstoni futás, 6 job (2026-12-02 02:30)

Terv: `csomag_tm4\terv_tm4.md`, `terv_tm4_kieg.md` és `terv_tm4_kieg2.md`. Csomag: `csomag_tm4\`. Kiértékelés: `csomag_tm4\eredmeny_tm4.json`, napló `csomag_tm4\logs\eval_tm4.log`.

## Ítélet

- **Elsődleges** (terv 3. pont): Z̄_T25 = **+0,101**, 95% [+0,036; +0,166], p = 0,0024.
  - Az ítélet: **„2 felhasználóval a KM a jóslatához képest kevesebbet veszít, mint a büntetőtagos”.**
  - A tm3-ban 4 felhasználóval mért többletveszteség 2 felhasználóval nem jelent meg, és az előjel megfordult.
- **Másodlagos próbák** (α = 5%, korrekció nélkül, terv 4. pont):
  - **S1, Z̄_T44 = −0,191** [−0,277; −0,104], p = 2,5·10⁻⁵. Ugyanazon a napon, a tm3 karjaival, friss példányokon a tm3-hatás (−0,20) megismétlődött.
  - **S2, D = Z̄_T44 − Z̄_T25 = −0,292** [−0,400; −0,184], p = 2,0·10⁻⁷.
  - **S3, Q = Z̄_T25 − Z̄_T44/2 = +0,196** [+0,119; +0,274], p = 1,0·10⁻⁶.
- **Olvasat** (terv 10. pont): **„egyik nevesített hipotézis sem illik”**. Mindhárom elutasítva:
  - K (Z_T25 = 0);
  - F (lineáris, Q = 0);
  - J (jelenlét, D = 0).
  - A Z_T25 nem 0 és nem a Z_T44 fele vagy egésze, hanem ellentétes előjelű. A leíró φ = Z̄_T25 / Z̄_T44 = −0,53, bootstrap 95% [−1,16; −0,18].
- **Érzékenység** (reziduális SE, előre rögzítve): ugyanaz minden döntés. Z̄_T25 p = 0,0049; S1 p = 3,3·10⁻⁵; S2 p = 5,2·10⁻⁷; S3 p = 3,9·10⁻⁶.
- **Skála:** az S2′ = ln ρ_T44 − ln ρ_T25 = −0,40 [−0,54; −0,25], előjelben és szignifikanciában egyezik az S2-vel, ezért „skálaérzékeny” címke nincs.
- **Címkék:** nincs. A T(2,5)-karok CZ-ben (±10%) és időben illesztettek.
- **QPU: 6 × 31 s = 186 s** (becslés 216,5 s, keret 240 s). Az `uj` fiókon a futás előtt 378 s volt, utána 192 s maradt (`--usage` 02:29-kor és 02:39-kor).
- **Kvantumelőnyt ez nem jelent:** a mérés két QAOA-felírás gépi veszteségét veti össze a saját zajmodelles jóslatukhoz képest.

## Hatókör: mit jelent és mit nem

- **Az összetétel mentén értendő** (terv 1. pont). 12 qubiten a felhasználók és a párok száma együtt változik (T(2,5): 2 + 5, T(4,4): 4 + 4), ezért a futás a felhasználószámot nem választja el a párok számától.
- **A két modell karjai is különböznek:**

  | modell | kar | CZ | időtartam |
  |---|---|---|---|
  | T(2,5) | KM, c r3 | 644 | 25,5–26,0 µs |
  | | büntetőtagos, d 0,5γmax r3 | 593 | 25,8–26,0 µs |
  | T(4,4) | KM, c r4 | 840 | 34,0–34,2 µs |
  | | büntetőtagos, d 0,25γmax r4 | 854 | 31,7–31,8 µs |

  - A T(2,5)-ön mindkét kar sekélyebb és rövidebb, és más a hangolt λ.
  - A T(4,4)-en a KM-kar kb. 7%-kal hosszabb a büntetőtagosnál; a T(2,5)-ön az időarány 1,005.
  - A D és a Q kontrasztja ezért a felhasználószám, a párok száma, a mélység (r3 kontra r4), a CZ-szám (kb. 600 kontra kb. 850) és a λ együttes különbségét méri.
  - A tm4 azt mutatja, hogy a tm3-hatás nem általános „a teljes modellen a KM többet veszít” jelenség. Azt nem mutatja meg, hogy ezen tényezők közül melyik viszi.
- **Leíró karonkénti számok** (R = gépi / M1 nyers P(opt), job-rétegzett bootstrap 95%):

  | modell | kar | nyers P(opt) | érvényes arány | R |
  |---|---|---|---|---|
  | T(2,5) | KM | 0,69% | 61,9% | 0,74 [0,69; 0,80] |
  | | büntetőtagos | 0,52% | 50,5% | 0,64 [0,58; 0,70] |
  | T(4,4) | KM | 0,91% | 58,2% | 0,67 [0,59; 0,75] |
  | | büntetőtagos | 1,27% | 58,5% | 0,86 [0,76; 0,96] |

  - A T(2,5)-ön a KM nyersen is jobb (Δ = +0,17 pont, jósolt +0,11).
  - A T(4,4)-en a büntetőtagos (Δ = −0,36 pont, jósolt −0,11), mint a 14. (−0,43) és a 16. futásban (−0,40).
  - A modellek közötti fordulat leginkább a büntetőtagos kar R-jének különbségéből jön: 0,64 kontra 0,86. A KM-kar R-je hasonló: 0,74 kontra 0,67. Ez leíró megfigyelés, próba nem tartozik hozzá.
- **Jobonkénti Z̄:**
  - T(2,5): +0,23 / +0,23 / +0,10 / +0,11 / +0,02 / −0,08 (A–F), Cochran-Q p = 0,064, határeseti heterogenitás. A jobok a gépen 02:31 és 02:35 között egymás után futottak; ez leíró megfigyelés.
  - T(4,4): −0,21 / −0,19 / −0,23 / −0,04 / −0,08 / −0,40, Cochran-Q p = 0,20.
- **Utólagos, nem előre rögzített ellenőrzés: t-próba a hat jobátlagon** (df 5). Ez a jobok közötti ingadozást is a hibába számítja.

  | mennyiség | átlag | t | p |
  |---|---|---|---|
  | Z̄_T25 | +0,10 | 2,03 | 0,098 |
  | Z̄_T44 | −0,19 | −3,66 | 0,015 |
  | D | −0,29 | −5,11 | 0,004 |
  | Q | +0,20 | 4,19 | 0,009 |

  - Az S1 és az S2 ebben a szigorúbb változatban is szignifikáns. A T(4,4)-hatás ismétlődése és a két modell közötti különbség tehát robusztus.
  - A Z̄_T25 > 0 elsődleges ítélet, és vele a K elutasítása (így az „egyik sem illik” olvasat) viszont attól függ, hogy a jobok rögzített blokkok, ahogy a terv előírja. A jobok közötti ingadozás mellett ez nem szilárd.
  - Szilárdan ennyi mondható: 2 felhasználóval a KM M1-en felüli többletvesztesége nem jelent meg, a 4 felhasználósnál pedig szignifikánsan kisebb.
- **A T(2,5) büntetőtagos karja a CZ-illesztett r3, nem a hangolt r4** (807 CZ). A „KM nyersen is jobb” és a Z_T25 ehhez az illesztett karhoz képest értendő; a hangolt, mélyebb büntetőtagos karral nem mértünk.
- **A kapu szórásmodellje túlbecsült.**
  - A mért SE a Z̄_T25-re 0,033, a T(4,4)-re 0,044. A kapu 0,050-et és 0,054-et feltételezett (σ_extra,Z = 0,34-gyel).
  - A tényleges erő tehát nagyobb volt a tervezettnél. Ez az ítéleten nem változtat, de a következő tervezésnél számít.
- **Horgony és SPAM:**
  - A horgony (c8, 1013) nyers P(opt)-ja jobonként 7,0–11,9% (M1: 10,0%).
  - A SPAM átlagos bitátfordulása 1,0–1,4% (csupa 0) és 1,5–1,7% (csupa 1).

## A NO-GO és a lövésszám emelése

- **02:04, első kapu:** NO-GO. 448 lövéssel karonként és példányonként a Z̄_T25-próba ereje −0,10-nél 0,462 volt (legalább 0,50 kellett), −0,20-nál 0,962.
  - Ok: a T(2,5) kis P(opt)-ja miatt nagyobb a lövésvariancia, mint a tervezéskor feltételeztem.
  - A NO-GO-t leírtam, a session 02:10-kor lezárult.
  - Bizonyítékok változatlan másolatban: `logs\gate_tm4_nogo_0204.json`/`.log`, `logs\circuits_manifest_tm4_448_nogo_0204.json`.
- **02:15, a felhasználó döntése** (a szülő session továbbította): „Van gépidőm mehet a Go szerintem!!”. A szülő utasítása: több lövés, legfeljebb 240 s QPU.
- **02:21, `terv_tm4_kieg2.md`** (`a1e19b94…`, json `6adceca3…`, hash-elve, minden gépi adat előtt):
  - a lövésszám 576 lett (a kapuképes minimum 560, plusz 16 ráhagyás);
  - `--max-exec` jobonként 40 s, Σ 240 s.
  - A számítás kizárólag a már elkészült M1-jóslatból és az áramkörök időtartamából készült (`logs\lovesszam_kieg2.py`/`.out`).
  - A döntési szabály, a karok, a példányok, az áramkörök (a qpy-k bájtra azonosak) és a jóslat változatlan.
- **Őszinteségi megjegyzés:**
  - Az új kapu (0,978 / 0,510) konstrukció szerint teljesült: a lövésszámot ugyanazzal a kapumodellel választottam, amelyik az első kaput NO-GO-ra döntötte. A terv 9. pontja szerint NO-GO-nál nincs beküldés; ez alól ez a felhasználó kifejezett döntésével tett kivétel.
  - A σ_extra = 0,45-ös érzékenységgel az erő 0,472 lett volna.
  - Utólag a mért szórás kisebb volt, mint a kapu modellezte.

## A futás

| job | azonosító | beküldve | pub | lövés | elszámolt idő |
|---|---|---|---|---|---|
| A | `dc7n99kqtr3c73bcsoo0` | 02:30:06 | 175 | 100 608 | 31 s |
| B | `dc7n9dvm9nnc73d7lk90` | 02:30:23 | 175 | 100 608 | 31 s |
| C | `dc7n9idpv6mc73bsor7g` | 02:30:40 | 175 | 100 608 | 31 s |
| D | `dc7n9m9h8vic73c7q1rg` | 02:30:57 | 175 | 100 608 | 31 s |
| E | `dc7n9qfm9nnc73d7lkt0` | 02:31:13 | 175 | 100 608 | 31 s |
| F | `dc7n9ucqtr3c73bcsq2g` | 02:31:29 | 175 | 100 608 | 31 s |

- **Beküldés és jobok:**
  - ibm_kingston, `uj` fiók, jobonként pontosan egy beküldés, `max_execution_time` 40 s;
  - runtime-twirl, mérés-twirl és DD kikapcsolva;
  - mind a hat job teljes: hiánytalan pubok és lövésszámok, helyes tagek és backend, üres `problems`.
- **Gyűrű:** 51–52–53–54–55–59–75–74–73–72–71–58, ALAP-ütemezés 16 dt-s késleltetésekkel.
- **Példányok:**
  - 336 T(2,5) (seed 9000-től) és 180 T(4,4) (seed 10000-től), mind friss;
  - átfedés a korábbi csomagokkal: 0;
  - jobonként 56 + 30; karsorrend a jobon belüli, modellenkénti sorszám paritása szerint.
- **Karok:**
  - T(4,4): a tm3 karjai.
  - T(2,5):
    - KM: a terv2 szerinti zajos hangolás (`hangolas\noisy2_T2_5.json`) adta;
    - büntetőtagos: a hangolt λ (0,5γmax) a terv 5. pontjának CZ-illesztési szabályával; a hangolt r4 807 CZ-je kívül esett a ±10%-on, ezért az r3 (593 CZ) került be.
- **Jóslat:** M1 a 15. futás kalibrációjával (mint a tm3-ban). M̄(M1): T(2,5) KM 0,92%, büntetőtagos 0,81%; T(4,4) KM 1,36%, büntetőtagos 1,48%.
- **Előregisztráció:**
  - terv `1ba4d019…` és config `c3ba1f72…` (2026-12-01 18:00, a Fable-tervkritika után, minden zajos hangolás és jóslat előtt);
  - kieg `fd10d0e4…` (21:32: a Claude-küszöb 37% helyett 47%);
  - kieg2 `a1e19b94…` (02:21);
  - jóslat `predictions_tm4.json` `bfebf61ac49cb3c6de0cc624c4d837a0f25b8e54790f314c412b9ec16881938f`;
  - `hashes_tm4.sha256` 3783 fájl, beküldés előtt és kiértékelés előtt is OK;
  - tagek: `d2d_tm4`, `d2d_tm4_A`…`_F`, `psha_a_`/`psha_b_` a jóslat-hashből.
- **Ellenőrzések a beküldés előtt:**
  - selftest;
  - `sha256sum -c`;
  - `run_ibm_tm4.py --verify`;
  - `ellenoriz_model_files.py` → rendben;
  - FakeKingston és valódi `--dry-run --real-backend` mind a hat jobra;
  - független záró review (Opus): „beküldhető”;
  - keretlekérdezés (378 s) és tag-ellenőrzés (0 korábbi `d2d_tm4` job).
- **Kiértékelés:** a befagyasztott `eval_tm4.py`, változatlanul. Az első hívás argumentumhiba miatt (a `--counts` ismétlendő) futás nélkül állt le, a második lefutott.

## Folyamat-megjegyzések

- **A gép kétszer elaludt:** 2026-12-01 18:02–20:02 és 23:07–00:53 (Kernel-Power). A második alvást az `ebren_tart.ps1` nem akadályozta meg, ezért tartott az M1-jóslat 5 órán át a becsült kb. 3 helyett. A futást a `request_keep_awake` tartotta ébren. A számokat ez nem érintette.
- **Közös fájlok:** a `tm_core.py`, `tm_noisy*.py`, `noisy2\*`, `sel_*.json` és `instances.json` nem változott; a T(2,5) a `csomag_tm4\hangolas\` mappában, monkeypatch-csel kapott helyet. Az `ellenoriz_model_files.py` eredménye: rendben.
