# Algoritmus és állítás: irányok (Fable-ügynök, 2026-11-29)

Ez egy ügynök jelentése, a szülő session menti ide. A w*- és a Grover-tábla az ügynök saját számolása, nem ellenőriztem. Az útvonalak a `d2d_qaoa/` mappához képest értendők.

**Röviden:** a meglévő adatok alapján a KM-nek ezen a családon nincs védhető előnye a klasszikussal szemben. Egyetlen nagy, pozitív hatás van: a felírás együttható-pontossági tűrése (a „híd”). Ez felírási előny, nem kvantumelőny.

## 1. A legerősebb védhető állítás

- Egy 12 qubites (p = 4, 3 állapot) D2D-családon a rögzített lineáris rámpájú KM QAOA nyers P(opt)-ban ideálisan 2,3–5,6-szor jobb a neki kedvezően hangolt büntetőtagos QAOA-nál (r = 4–12; `results_lambda/lambda_penfair.md:9–16`). Az ibm_kingstonon r = 3-on (393 CZ, egy gyűrű, egy job) 15/15 új példányon jobb: 3,98% a 0,68–1,26% ellen (`ALLAPOT.md:58`).
- Ez a QAOA-n belüli felírási és hangolási különbség. Utószűrve közös hangolással 0,9–1,4×; a gépen +3,0 pont [0,8; 5,2], illetve r = 6 ellen +1,1 [−1,1; 3,3].
- **Nem állítható:**
  - klasszikus előny semmilyen egységben (a nyers hozam a 6,25% alatt, az R2 a 12,5% alatt);
  - skálázási előny (QAOA/1-opt 1,0 → 0,1).
- **A hozzájárulás pozitív megnevezése:** mennyiségi negatív eredmény (utolérési mélység kb. 1800 CZ, a zaj 400–550 CZ-nél dönt), kontrollokkal és megbukott, közölt jóslatokkal.

## 2. Saját számolások (az ügynöké)

**(a) w*:** a lövés legfeljebb ennyi költségkiértékelésbe kerülhet, hogy a sima KM TTS₉₉-e az 1-opt újraindításoké alatt legyen (nehéz család, `peldanykeszlet/index.json`):

| p | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|
| w*, r = 12 | 16 | 31 | 35 | 5 | 11 |
| w*, r = 4 | 4,7 | 5,2 | 3,2 | < 0 | < 0 |

Egy valódi lövés kb. 0,3 ms, egy kiértékelés µs nagyságrendű, tehát w ≳ 300. Az r = 12 a gépen nem futtatható.

**(b) Grover-mérce** (ismert optimum, azonos r = 12 körszám):

| p | 6 | 8 | 10 | 12 |
|---|---|---|---|---|
| KM QAOA r = 12 | 10,1% | 3,3% | 0,68% | 0,19% |
| Grover r = 12 | 63,9% | 9,2% | 1,05% | 0,12% |

- A rámpa körönként csak p = 12-n lépi át a strukturálatlan keresést.
- 12 qubiten r = 3-on a Grover 49%, a KM 16%.
- Ez mérce, nem versenytárs: az orákulum ismeri az optimumot.

## 3. Irányok

1. **Híd: együttható-pontosság.** Önlab előtt, 1–2 nap, 0 s QPU.
   - A meglévő adat: `ideas_science/exp5_precision.log`.

     | Példány, σ | csak költség | legjobb one-hot | domain-wall |
     |---|---|---|---|
     | v2, σ = 0,05 | 86,5% | 39,0% | 53,8% |
     | cikk kvantált, σ = 0,05 | 98,5% | 83,1% (λ = 16) | 96–97% |

   - Bővítés: 30–60 példány, p = 4–7, párosított CI.
   - Döntő: ha a csak-költség előnye p-vel nő, és a domain-wallt is veri, akkor a kényszer keverőbe tétele megszünteti a büntetőtag dinamikatartomány-költségét. Ha a domain-wall döntetlen, a gond a one-hot büntetőtag.
2. **A negatív eredmény lezárása költségegységben és Grover-mércével.** Önlab előtt, fél nap.
   - Mellé a hibrid (QAOA-minta + 1-opt) w*-ja is.
3. **Fix rámpa és paraméterátvitel:** csak megfogalmazás. A 15–18 qubites átvitel −0,04…+1,97 ponton belül van; p = 12, r = 32-n az átvitel ára 10,5% → 19,9%.
4. **Kényszermegőrző RQAOA.** Szakdolgozat-léptékű, spekuláció.
   - Várakozás alacsony.
   - Első lépés: p = 8 és 10, r = 1.
5. **A nyers rés r = 3–6-os többlete.** Alacsony prioritás.
   - A felbontás érvényes arányra és utószűrt hányadosra, a `lambda_penfair.md`-ből, 1–2 óra.

## 4. Amit nem javasol

- **Több csatorna:** az m = 3 már mért, és nem jobb.
- **p = 6-os nehéz család hardveren** [becslés]: a várható nyers hozam kb. ≤ 0,1%, a 0,27%-os triviális alapvonal alatt.
- **Kényszermegőrzés mint hibaszűrés:** lemérve, az R2 a 12,5% alatt marad.

## 5. A tisztességes negatív eredmény megfogalmazása

„Ezen a D2D-családon (3 állapot, 12–36 qubit) a kényszermegőrző lineáris rámpás QAOA a büntetőtagos QAOA-nál nyersen jobb, de:
- semmilyen vizsgált egységben (lövés, kiértékelés, idő) nem előzi meg az 1-optot és az SA-t;
- az aránya a mérettel romlik;
- a három megvizsgált mentési kísérlet (IWS, MCMC-javaslat, javítás) előnye klasszikusan is elérhető;
- lövésenkénti előny csak kb. 35 kiértékelésnél olcsóbb lövéssel volna, a valódi ár legalább tízszer ennyi.”
