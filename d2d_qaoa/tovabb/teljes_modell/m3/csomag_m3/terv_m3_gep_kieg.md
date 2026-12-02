# m = 3 gépi terv, kiegészítés (terv_m3_gep_kieg.md)

2026-12-02, kb. 02:40. A `terv_m3_gep.md` (`b9f4ed35…`) érvényes; ez a fájl a független review nyomán pontosít.
- **Időrend:** a befagyasztás, a csomag-kapu és minden gépi adat előtt készült.
- **Az M1-jóslat ekkor futott;** a számait nem láttam, csak a futásnapló egy-egy sorát (példányonkénti M1 P(opt)).

## 1. A mechanikus jelöltválasztás eredménye (`m3\gate_m3.json`, 02:32)

| jelölt | eredmény | indoklás |
|---|---|---|
| K1 (T(2,3), r = 1) | GO (szimulált feltételek) | M1 1,39% / 0,91% (véletlen tipp 0,28%); erő 99,4% / 61% |
| K2 (T(3,3), r = 1) | NO-GO | a d3 M1-átlaga 0,28% < 0,5%; erő −0,10-nél 37% |
| K3, K4 | nem értékeltem | a `terv_m3.md` 7.4 pontja szerint csak akkor számítanak, ha a K1 és a K2 is NO-GO; M1-sor nem készült hozzájuk |

- **pick = K1.**
- **A `gate_m3.json` két megjegyzése:**
  - a K3/K4 „nincs 900 CZ alatti mélység” szövege félrevezető; a valódi ok, hogy nincs M1-soruk;
  - az erőforrás-feltételek (a tm4 „LEZÁRVA”) ott még nem teljesültek; ezeket a csomag kapuja (`pkg_m3.py --gate`) a beküldés előtt újra ellenőrzi.

## 2. Review-javítás (blokkoló, befagyasztás előtt)

- **Hiba:** a kiértékelőből hiányzott a terv 2. pontjának negyedik olvasati ága. Szignifikánsan pozitív Z̄-nél a „nincs kimutatható…” mondatot adta volna.
- **Javítás:**
  - az `eval_m3.py`, a `pkg_m3.py` (a befagyasztott mondatok) és a `selftest_m3gep.py` most a terv négy mondatát adja;
  - az ág: „a KM az M1-hez mérve kevesebbet veszít, mint a büntetőtagos”.
- **Ellenőrzés:** új smoke-csomag és selftest: OK.
- Újrafordítás és új jóslat nem kellett: az áramkörök és a qpy-hashek ettől nem függenek.

## 3. Az „1 teljes job” szabály

A terv 6. pontja szerint „1 teljes job alatt nincs próba”. A kód (és a projekt eddigi csomagjai) szigorúbb, és ez érvényes:

| teljes jobok száma | eredmény |
|---|---|
| ≥ 2 | ítélet |
| pontosan 1 | csak leíró („egy job, nincs ítélet”) |
| 0 | „nincs adat” |

## 4. A terv elavult számai (a manifest szerint; a hash-elt tervet nem írtam át)

| | a terv becslése | a manifest szerint |
|---|---|---|
| CZ, c3 / d3 | kb. 427 / 426 | átlag kb. 449 / 453; szélsők 417–485 |
| időtartam | 23,6 / 23,3 µs | 22,4–28,6 µs |
| becsült számlázott idő | 25,8 s/job | 27,09–27,11 s/job |

- **A `--max-exec`** a futtató minimuma szerint ceil(27,11) + 2 = 30, a config felső határa is 30, így 5 × 30 = 150 s.
- **Tartalék:** a korábbi jobok tényleges számlázása a becslés 88–93%-a volt (tm3: 26 s a 29,5 s helyett; tm2b: 20 s a 21,5 helyett), így itt kb. 24–25 s várható.
  - 30 s körüli max-exec-kel még nem futottunk; a korábbi jobok 60 s-mal futottak.
  - Ha egy job a max-exec miatt megszakad, az hiányzó job; nem küldöm újra.

## 5. QPU-kapu

- A csomag kapuja a becsült összeget (kb. 135,5 s) veti össze a kerettel.
- A keretet a terv 4.3 pontja szerint a `--usage --account uj` lekérdezésből és a `tm4_session.md` végéről veszem.
- Ha a maradék − 30 s < 150 s, a jobok számát kézzel csökkentem a keretbe férő egész számra (E, D, … sorrendben marad ki), és az erőt erre a jobszámra újraszámolom. Ha így az erőfeltétel nem teljesül: NO-GO.

## 6. A hash

A `terv_m3_gep_kieg.sha256` tartalmazza. A csomag befagyasztásakor a `hashes_m3.sha256` is ezt a fájlt rögzíti.
