# Kiegészítés a tervhez (terv_kieg.md)

2026-11-30, a független kódreview után, a 16q és 20q futás, a `--derived` és a `--v6` előtt. A `terv.md` (SHA-256 `e3e703a5…`) változatlan; ez a fájl csak pontosít, a döntési szabályhoz nem nyúl. Hash: `terv_kieg.sha256`.

1. **(d) felfelé kiterjesztés.** A terv „legfeljebb 3 lépést” ír, de csak a 6 és 8 értéket sorolja fel. A kód harmadik lépése a 12. Eddig (T(2,3), L(4) és a futó méretek) egyszer sem lépett felfelé; ha mégis, a táblában jelzem.
2. **16q helyi λ-keresés (T(2,4), (b)).** A létra két vége 0,03125 és 4. Ha a legjobb pont a létra végén van, a keresés megáll; ezt `edge`-ként rögzítem, nem „belsőként”. A 3. áthelyezés után, ha a középpont még nem a legjobb, a kiértékelt pontok legjobbját veszem (`final_relocation`), a környezetét már nem értékelem ki.
3. **A (b) λ-rács felső vége alacsony mélységen.** r = 1–2-n a nyertes a kiterjesztett rács tetején (f = 4) marad a teljes (T(2,3)) és a lecsupaszított (L(4), L(5)) oldalon is. A terv szerint ezt jelzem, és nem bővítem tovább. Az r ≤ 2 (b)-karok tehát mindkét oldalon a rács szélére hangoltak.
4. **Párhuzamos futás.** Az L(4), L(5) (b) futás a `runs_ohL\` mappába írt, a T(2,3) a fő mappába, mert egy JSON-t csak egy folyamat írhat. A `--derived` és a `--v6` előtt a kettőt összefésülöm (a kulcsok diszjunktak), az elemző mindkét helyet olvassa. Módszertani változás nincs.
5. **Klasszikus SA.** A véletlenszám-folyam címkéje `[seed, n, p, m, 7]`, ezért n = 0-n sem azonos a v2 SA-jával. A terv ezt nem kéri; csak a találati arányt közlöm.
