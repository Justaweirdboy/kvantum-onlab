# 7. kingstoni futás (csomag: hw6): terv és döntési szabályok, a zajos szimuláció eredménye előtt rögzítve

Ezt a fájlt 2026-11-25 16:19-kor írtam. Ekkor a `results_lambda/lambda_noisy.py` zajos szimulációja a 120 áramkörből 15-nél tartott. Csak a naplójában szereplő sorokat láttam: az 1039-es és az 1040-es példányt. Összesítést és párosított különbséget nem láttam. Alább csak a szabályok szerkezete és az eljárás van rögzítve. A számszerű jóslatokat a `predict_hw6.py` ebből a szimulációból számolja, ezzel a rögzített eljárással. A `predictions_hw6.json` tartalmazza ennek a fájlnak a SHA-256-ját. A jóslatfájl hash-e az IBM job tagjeibe kerül (`psha_a_…`, `psha_b_…`), így az IBM szerver rögzíti, hogy a jóslat a job létrehozásakor már létezett.

## Kérdés

Megmarad-e a valódi gépen a KM r = 3 utószűrt előnye egy erősebb büntetőtagos ellen? Az erősebb büntetőtagos: λ = 0,5·γmax, a rámpa az utószűrt mérőszámra választva. Ideálisan r = 3-on 16,1% vs 11,6% (`results_lambda/lambda_penfair.md`). Az 5. futás ellenfele (λ = 2γmax) ideálisan csak kb. 2,1% volt.

## Beállítás

- **Futás:** egy job, ibm_kingston, a rögzített ring12 gyűrű és elrendezés (ugyanaz, mint eddig), DD és twirling nélkül, áramkörönként 2048 minta.
- **Példányok:** a 15, eddig fel nem használt 12 qubites tesztpéldány: 1039, 1040, 1041, 1044, 1045, 1047, 1048, 1050, 1051, 1057, 1060, 1061, 1062, 1063, 1064. A `results_v3/instances.json` fájlsorrendjében ezek a maradékok, kihagyás nélkül.
- **Karok:**
  - **A:** KM r = 3, a projekt rámpájával;
  - **B:** pen r = 3, λ = 0,5γmax, utószűrt szabályú rámpával;
  - **C:** pen r = 6, λ = 0,5γmax, utószűrt szabályú rámpával;
  - **D:** pen r = 3, λ = γmax+1, energiaszabályú rámpával.
- **Horgonyok:** KM r = 3 és pen r = 3 (λ = 2γmax) az 1013-as példányon. Mellettük az 5 SPAM-áramkör.

## Döntési szabályok

Minden szabály a 15 új példányra vonatkozik. „Példányszintű CI” alatt a párosított t-intervallumot értem (n = 15, 95%). Mellette a példány + shot bootstrapot is közlöm.

- **R1 (elsődleges):** az A − B utószűrt P(opt)-különbség átlagának példányszintű 95%-os CI-je 0 fölött van. Ha 0 alatt van, a B jobb. Ha átfedi a 0-t, döntetlen.
- **R2:** ugyanez A − C-re.
- **R3:** a nyers P(opt)-ban A > B, A > C és A > D, mindegyik legalább 12/15 példányon. Ezt a szimuláció alapján várhatóan könnyű teljesíteni, így megerősítő szabály, nem kockázatos.
- **R4 (számszerű, kockázatos):** a négy karra az érvényes arány és az utószűrt P(opt) 15 példányos átlaga a jósolt sávban van.
  - **A jóslat** = a zajos szimuláció átlaga × korrekciós szorzó. A szorzó mennyiségenként külön számolódik: a 6. kingstoni futás (hw5) mért értéke osztva ugyanannak a zajos szimulációs módszernek a hw5-áramkörökön kapott értékével. A KM-szorzót kapja az A, a pen (2γmax) szorzóját a B, C és D. Ha a hw5-áramkörök ezzel a módszerrel még nincsenek szimulálva, a `predict_hw6.py` lefuttatja őket a jóslat előtt: a hw5 10 új példányán, KM r = 3 és pen r = 3 2γmax.
  - **A sáv** = jóslat ± max(2 · a szimuláció példányszintű SE-je, a jóslat 20%-a, 1 százalékpont).
  - **Ítélet:** az R4 megbukik, ha a 8 (kar, mennyiség) párból 2-nél több a sávon kívül esik.
- **R5 (driftellenőrzés):** a KM-horgony érvényes aránya a hw5-ös 39,7%-tól legfeljebb 5 pontra van.

**Mit tekintek a fő eredménynek:**
- Az R1 és az R2 kimenetét, akár teljesül, akár bukik, akár döntetlen.
- Az R4 jelzi, hogy a zajos szimuláció mennyire jósol ennél az új, kis érvényes arányú büntetőtagos áramkörnél.

## Ami nem változhat a jóslat után

A példánylista, a karok, a rámpák, a mintaszám, a beállítások és a fenti szabályok. A beküldés előtt a futtató ellenőrzi a jóslatfájl, a jóslatszkript és a csomag hash-ét, és eltérés esetén nem küld be semmit.
