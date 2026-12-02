# KM kontra büntetőtagos ugyanabban a 8 qubites bináris kódban (8q3): 12. kingstoni futás (2026-11-29 22:21)

## A futás

- **Job:** `dc69eklhdvas73bs4npg`, ibm_kingston, egyetlen job.
  - 175 pub, 114 880 lövés.
  - Runtime-twirl, mérés-twirl és DD kikapcsolva; a ténylegesen beállított opciók naplózva.
- **Kérdés:** a projekt fő állítása, hogy a kényszermegőrző (KM) QAOA nyersen jobb a büntetőtagosnál. Eddig ez a 12 qubites one-hot kódon volt megmérve. Igaz-e a bináris kódban is, ahol a szimuláció szerint a büntetőtagos majdnem utoléri?
- **Karok,** ugyanazon a 12 fizikai qubiten, példányonként váltakozva, karonként 656 lövéssel:
  - `c8_r3`: 8 logikai qubit, bináris kód (00 = elutasítás), 3 szintű KM-keverő, r = 3, 282 CZ;
  - `b8_r6`: ugyanez a bináris kód és dekódolás, X-keverő büntetőtaggal, r = 6, λ = γmax+1, 444 CZ;
  - horgony: 1013 c8, 1024 lövés; SPAM.
- **A b8 kiválasztása:** előre rögzített szabállyal, a hardveradat előtt.
  - A szabály a terv hash-elése után futott: zajos M1, a 10 kiválasztó példány, r ∈ {3, 4, 5, 6} × λ-rács, és a legnagyobb nyers P(opt) nyer.
  - A kódot elvből választottuk: ugyanaz, mint a c8-é, így a kód és a dekódolás azonos; a keverő mellett a mélység (r = 3 vs 6) és a logikai elrendezés is eltér.
  - A b8 a saját logikai elrendezésével fut. A c8 elrendezésével kb. 35 CZ-vel többe kerülne.
- **Példányok:** 86 új, egyik sem szerepelt korábban hardveren.
  - A 8q2 14 tartalékmagja (1248–1277), majd 1278–1401 között 72 mag.
  - Szűrő: egyedi, nem elutasító optimum.
  - A reviewer a kiválasztást és a példányszűrést is reprodukálta.
- **QPU-idő:** 34 s (a becslés 39,4 s volt). A keret 460 → 494 s, a 28 napos gördülő ablakból **106 s maradt**, és 12-16 előtt semmi nem szabadul fel.
- **Előregisztráció:**
  - terv `eeea4936…` (a kiválasztás előtt), a kiegészítés `e990b686…` (a jóslat előtt);
  - jóslat: `predictions_8q3.json`, `1d0b2f43…`;
  - tagek: `d2d_8q3`, `psha_a_1d0b2f43…`, `psha_b_…ef9c`;
  - a 184 hash-elt fájl a beküldés és a kiértékelés előtt is egyezett.
- **Ellenőrzések a beküldés előtt:** független review („beküldhető”), valódi targetes dry-run, keretlekérdezés, tag-ellenőrzés.
- **Kiértékelés:** az előre rögzített `eval8q3.py`, változtatás nélkül. Kimenet: `csomag3/runs/fetch_dc69eklhdvas73bs4npg/eredmeny_8q3.json`. A lekérés `problems` listája üres.

## Döntések (párosított t-próba a példányokon, N = 86, df = 85)

| Döntés | Δ = c8 − b8, nyers P(opt) | Határok | Ítélet |
|---|---|---|---|
| **D1a**, kétoldali 95% | **+1,72 pont** (szórás 3,27) | [+1,02; +2,42] | **a KM jobb**, 58/86 példányon Δ > 0 |
| **D1b**, TOST, 90%, δ = ±1 pont | | [+1,13; +2,30] | **az ekvivalencia nem mutatható ki** |

- **Az előre rögzített együttes olvasat:** „a KM jobb, és a különbség 1 pontnál nagyobb is lehet: a fő állítás a bináris kódban is áll”.
- **Leíró, nem előre rögzített döntés:** a 90%-os intervallum alsó határa (+1,13) a δ = 1 pont fölött van. Egyoldali 5%-os szinten a különbség tehát 1 pontnál nagyobb.

## Leíró eredmények

| | c8_r3 (KM) | b8_r6 (büntetőtagos) |
|---|---|---|
| nyers P(opt), példányátlag (szórás) | **6,96%** (2,21) | **5,24%** (2,25) |
| min. / max. példány | 2,6 / 11,9% | 1,1 / 10,8% |
| az alapvonal (6,25%) fölötti példányok | 49/86 | 28/86 |
| érvényes arány | 69,5% | 70,0% |
| utószűrt P(opt) | 10,0% | 7,5% |
| M1-jóslat, nyers | 7,64% | 6,30% |
| hardver / M1 | 0,91 | 0,83 |
| ideális P(opt) | 14,6% | 13,6% |

- **A c8 alapvonalhoz viszonyított értéke nem döntés.** Ebben a futásban a c8 csak páros referencia. Az alapvonalra nincs előre rögzített döntés, és a 8q2 rögzített szövege szerint a 8q2-vel nem vonjuk össze.
  - Leíróan: a c8 itt 6,96%, a 8q2 más példányain 6,06% volt.
  - Hogy a 0,9 pontos eltérés a példányokból vagy a gép napon belüli változásából jön, ez a két futás nem választja szét.
  - A horgony (1013 c8) itt 11,33%; a 10. futásban 10,12%, a 11.-ben 10,25% volt. A különbség kb. 1 SE, 1024 lövéssel.
- **A b8 a modellhez képest jobban esik vissza** (0,83 vs 0,91). Kézenfekvő a hosszabb, több CZ-s áramkörnek tulajdonítani (444 vs 282), de a 13. futás ezt nem támasztja alá: ott a hardver/M1 arány a b8 mélységével nem csökkent (0,85 / 0,86 / 0,88). [javítva 2026-11-30, a független átnézés után]
- **A párosított különbség szórása (3,27 pont)** kétszerese a c8 − a12-ének (1,48). Ennek oka nem nagyobb karszórás (c8 2,21, b8 2,25 pont), hanem hogy a két kar példányszinten gyakorlatilag korrelálatlan (r ≈ −0,07; a c8–a12 páron kb. 0,58 volt); a 3,27-ből kb. 1,3 pont lövészaj. [javítva 2026-11-30, a független átnézés után]

## Mit jelent

1. **A KM előnye nem csak a one-hot kód tulajdonsága.** Ugyanabban a bináris kódban és dekódolással, a keverőt és vele a mélységet cserélve, a KM r = 3 nyersen +1,7 ponttal jobb, mint a szabály szerint legjobb büntetőtagos változat. Ez kb. 1,3×. A 7. futásban, a 12 qubites one-hot kódon a hardveren 3,2–5,9× volt (3,98% vs 0,68–1,26%; más példányok, más nap).
   - Az előny tehát kisebb, de megmarad.
   - Értelmezés, nem mért szétválasztás: a 12 qubites nagy arány egy része a one-hot kódolás és a büntetőtag együttes költsége lehetett.
2. **A KM ezt fele mélységgel és kevesebb CZ-vel éri el:** r = 3, 282 CZ, szemben az r = 6, 444 CZ-vel.
3. **Utószűrve is a KM a jobb:** 10,0% vs 7,5%. Az érvényes arány gyakorlatilag azonos (69,5 vs 70,0%), mert a két kar ugyanazt a kódot és dekódolást használja.
4. **Kvantumelőnyt ez nem jelent.** Ezen a méreten a kimerítő keresés, az 1-opt és az SA minden példányon megtalálja az optimumot. Ez a QAOA-n belüli felírási és keverő-összevetés.

## Korlátok

- **A b8 nyertese a rács szélén van** (r = 6 a felső határ, és az M1 szerint r-rel még nőne: 3,84 → 4,17 → 4,42 → 5,19%). A „KM jobb” ítélet a legfeljebb 6 rétegű b8-ra érvényes. Mélyebb büntetőtagosnál a hardverzaj valószínűleg ellene dolgozna, de ezt nem mértük.
  - [2026-11-29, utólag: a 13. futás (8q4, `HARDVER_EREDMENY_8q4.md`) 43 új példányon r = 6/8/10-en is a KM-et találta jobbnak (Holm). A b8 hardveres profilja lapos, r = 8-on 5,43%.]
- A két kar más logikai elrendezéssel fut, és részben más fizikai qubiteken mér. A kiolvasási hiba átlaga a 11. futás SPAM-pubjai szerint 1,34 vs 1,25%, a 12. futás saját SPAM-ja szerint 1,18 vs 1,20%; a különbség kicsi. [javítva 2026-11-30, a független átnézés után]
- Egy nap, egy gép. A példány-populáció egy generátor egy családja, nem elutasító, egyedi optimumú példányokra szűkítve.
- A kiválasztó és a tesztpopuláció kicsit eltér: a kiválasztó halmaz egy példányának optimuma elutasító.
- A sorrendet (terv → kiválasztás → jóslat) helyi fájlidők és hash-ek igazolják, külső időbélyeg nincs.
- A reviewer nem blokkoló megjegyzései:
  - az eval a terv és a qpy hash-ét nem nézi, a `--fetch` nem hívja a `verify_all`-t; a lekérés előtt külön lefutott a `--verify`;
  - kozmetikai eltérések vannak a terv szövegében.
