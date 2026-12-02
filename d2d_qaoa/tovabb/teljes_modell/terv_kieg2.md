# Második kiegészítés (terv_kieg2.md)

2026-11-30, kb. 03:50. Ez a fájl a T(4,4) M1-sorok, valamint a 16q és 20q one-hot (b) bármely eredménye előtt készült. A `terv.md` (`e3e703a5…`), a `terv_kieg.md` (`6fa1624e…`) és a `terv2.md` (`77ecda67…`) változatlan; ez csak a végrehajtást rögzíti, döntési szabályhoz nem nyúl. Hash: `terv_kieg2.sha256`.

1. **A one-hot 16q (T(2,4)) és 20q (T(4,4)) (b) elmarad (terv §5, fordított sorrend).** 02:05 óta a felhasználó kérésére legfeljebb 3 nehéz folyamat futhat, mindegyik 1 szállal.
   - **Időbecslés a meglévő futásokból (4 szál, versengő folyamatokkal):**
     - L(5) (15q) 1D λ-rács: 43–322 s r-enként, kb. 35–65 s pontonként;
     - T(2,3) (13q) 2D rács: 2397 s.
   - **A 16q-ra:** a 16q állapot kétszer akkora, mint a 15q, és 1 szálon kb. 2–3× lassabb. Ez pontonként kb. 200–400 s.
   - **A helyi keresés:** r-enként 9–20 pont × 6 mélység, összesen kb. 3–13 óra. Ez a 2–3 órás korláton túl van, és a T(4,4) M1-hangolástól venné el a helyet.
   - **A 20q** a 16q nyertesére épül, ezért az is elmarad.
   - **Következmény:** az S6 szűkül. A 16q és 20q one-hot KM (a) számok (`eval_derived.json`, a bináris (c)-ből ideálisan azonos) leíróként maradnak, büntetőtagos pár és arány nélkül. A D1 és a D2 ettől nem függ.
2. **terv2, A. lépés.** Az első `--cost` futás a T(4,4) d r = 6 sornál leállt (KeyError), mert a `sel_penbin.json` T(4,4) r = 6 bejegyzése még nem készült el. A pen-bin befejezése után újrafuttattam; a többi sor a gyorsítótárból azonos.
   - CZ(r = 2): T(2,3) c 187, d 158; T(2,4) c 314, d 268; T(4,4) c 393, d 377.
   - Mindhárom méret észszerű, tehát **S* = T(4,4)**.
3. **terv2, 5. pont (gát): teljesül.** Az L(4) c r = 3 M1 tesztátlag 7,706% (30 példány), a korábbi 7,71%-kal egyezik. A T(2,3) §8-as M1-számait e fájl előtt nem néztem meg.
4. **Párhuzamos végrehajtás.**
   - **Előtöltés:** a T(4,4) kiválasztó rács alapsorait (c: r = 1–4; d: 4 λ × r ∈ {1, 2, 4, 6}) három, 1 szálas folyamat számolja külön részfájlokba (`noisy2/part_T4_4_*.json`, `--prefill`).
   - **Összefésülés:** a részfájlokat kulcs szerint összefésülöm a `noisy2_T4_4.json`-ba (`--merge`).
   - **Választás:** a változatlan `--select` logika fut le rajtuk, a terv2 2. pontja szerinti kiterjesztésekkel.
   - **Kiterjesztés és teszt:** ha a szabály kiterjesztést kér, azt ugyanígy előtöltéssel számolom. A teszt (2 × 30 sor) is két részre osztva fut.
   - Ez nem módszertani változás: a sorok determinisztikusak, és azonosak a soros futáséval.
