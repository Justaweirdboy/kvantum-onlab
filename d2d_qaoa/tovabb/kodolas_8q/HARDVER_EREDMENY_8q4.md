# A büntetőtagos mélységskálája a KM ellen, 8 qubites bináris kódban (8q4): 13. kingstoni futás (2026-11-29 23:39)

## A futás

- **Job:** `dc6aj6mq4uuc73abamk0`, ibm_kingston, egyetlen job.
  - 175 pub, 84 096 lövés.
  - Runtime-twirl, mérés-twirl és DD kikapcsolva; a ténylegesen beállított opciók naplózva.
- **Kérdés:** a 8q3 („a KM jobb”) korlátja volt, hogy a büntetőtagos (b8) kiválasztott mélysége a rács szélén volt (r = 6), és a modell szerint mélyebben javulna. Utoléri-e a b8 a gépen a KM-et, ha mélyebb?
- **Karok,** ugyanazon a 12 fizikai qubiten, példányonként Williams-féle latin négyzet sorrendben, karonként 480 lövéssel:

  | kar | CZ | időtartam |
  |---|---|---|
  | `c8_r3`: KM, 3 szintű keverő | 282 | 13,4 µs |
  | `b8_r6`: X-keverő + büntetőtag, λ = γmax+1 | 444 | 18,6 µs |
  | `b8_r8` | 604 | 24,2 µs |
  | `b8_r10` | 764 | 30,0 µs |

  - A b8_r6 fordítási szabálya, λ-ja és CZ-száma (444) azonos a 8q3-éval; a példányok mások.
  - Az r = 8 és r = 10 rámpáját ugyanazzal az energiaszabállyal, ideális szimulációval, a 10 kiválasztó példányon számoltuk, hardveradat nélkül. Mindkettő belső optimum.
  - A három mélység (6/8/10) előre rögzített; hogy melyik a legjobb a gépen, azt a mérés mutatja, nem a modell.
  - Horgony: 1013 c8, 512 lövés; SPAM.
- **Példányok:** 43 új (1402–1493), egyik sem szerepelt korábban hardveren. Szűrő: egyedi, nem elutasító optimum. A reviewer újraszámolta.
- **QPU-idő:** 26 s (a becslés 29,4 s volt). A keret 494 → 520 s, a 28 napos gördülő ablakból **80 s maradt**, és 12-16 előtt semmi nem szabadul fel.
- **Előregisztráció:**
  - terv `ba3d796c…`, az áramkörök előtt;
  - jóslat: `predictions_8q4.json`, `160c58c1…`;
  - tagek: `d2d_8q4`, `psha_a_160c58c1…`, `psha_b_…d3b2`;
  - a 182 hash-elt fájl a beküldés és a kiértékelés előtt is egyezett.
- **Ellenőrzések a beküldés előtt:** független review („beküldhető”), valódi targetes dry-run, keretlekérdezés, tag-ellenőrzés.
- **Kiértékelés:** az előre rögzített `eval8q4.py`, változtatás nélkül. Kimenet: `csomag4/runs/fetch_dc6aj6mq4uuc73abamk0/eredmeny_8q4.json`. A lekérés `problems` listája üres.

## Döntés (három párosított t-próba, N = 43, df = 42, Holm, családi α = 5%)

| Δ_r = c8_r3 − b8_r, nyers P(opt) | átlag | szórás | 95% (korrigálatlan) | p | Holm-p | ítélet | Δ > 0 |
|---|---|---|---|---|---|---|---|
| r = 6 | **+1,66 pont** | 3,66 | [+0,53; +2,78] | 0,0049 | 0,0098 | a KM jobb | 24/43 |
| r = 8 | **+1,50 pont** | 3,74 | [+0,35; +2,65] | 0,0117 | 0,0117 | a KM jobb | 25/43 |
| r = 10 | **+1,80 pont** | 3,49 | [+0,73; +2,88] | 0,0015 | 0,0046 | a KM jobb | 28/43 |

- **Ítélet:** a KM minden vizsgált b8-mélységnél jobb.
- A 95%-os intervallumok korrigálatlanok. A döntés a Holm-p-ken alapul.

## Leíró eredmények

| | c8_r3 | b8_r6 | b8_r8 | b8_r10 |
|---|---|---|---|---|
| nyers P(opt), példányátlag | **6,93%** | 5,28% | **5,43%** | 5,13% |
| az alapvonal (6,25%) fölött | 23/43 | 13/43 | 14/43 | 14/43 |
| érvényes arány | 72,5% | 69,5% | 66,4% | 62,1% |
| utószűrt P(opt) | 9,5% | 7,6% | 8,2% | 8,2% |
| hardver / M1 | 0,89 | 0,85 | 0,86 | 0,88 |

- **A b8 hardveres mélységprofilja lapos.** A pontbecslés maximuma r = 8-on van (5,43%), ahogy az M1 is jósolta, de a b8-karok közti különbségek nem kimutathatók (utólagos párosított próba: r6 − r8 = −0,16 [−0,75; +0,44], r8 − r10 = +0,30 [−0,29; +0,89]), a maximum helye tehát zajon belül van. [javítva 2026-11-30, a független átnézés után] A 6 és a 10 közti teljes változás kb. 0,3 pont: a mélyebb rámpa ideális nyeresége és a több CZ zaja nagyjából kioltja egymást.
- **A b8_r6 most 5,28%, a 8q3-ban 5,24% volt** (más példányok). Csak leíró összevetés, összevonás nincs.
- **A c8 alapvonalhoz viszonyított értéke itt sem döntés.** A c8 csak páros referencia; a 6,93% leíró.
- **A horgony** (1013 c8) 11,91%. Korábban 10,12 / 10,25 / 11,33% volt; 512 lövésnél az SE kb. 1,4 pont. Az enyhe emelkedés nem szignifikáns, de a napon belüli lassú javulással összefér.

## Mit jelent

1. **A 8q3 „rács széle” korlátja lezárva, ezen a három mélységen.**
   - A büntetőtagos a gépen r = 6, 8 és 10 rétegnél sem éri utol a 3 rétegű KM-et. A különbség mindhárom mélységen kb. 1,5–1,8 pont.
   - Mélyebbre menni a gépen nem segít: a büntetőtagos profilja r = 8 körül lapos maximumot ad.
2. **A KM kevesebb CZ-vel jobb:** 282 CZ áll szemben 444–764-gyel (0,64–0,37-szer annyi).
3. **A fő állítás így:** a kényszermegőrző QAOA nyersen jobb a büntetőtagosnál a 12 qubites one-hot kódban (7. futás, 3,2–5,9×) és a 8 qubites bináris kódban is (8q3 és 8q4, kb. 1,3×, a b8 r = 6, 8 és 10 mélységén, egy λ-val). [2026-11-30, utólag: a 14. futás (a cikk teljes modellje, T(4,4), 12 bináris qubit, kb. 850 CZ) a hatókört pontosítja: a KM gépi előnyét a lecsupaszított modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen a hangolt büntetőtagos volt a jobb (Δ = −0,43 pont [−0,61; −0,25]), és a modell, a méret és a mélység hatása nem választható szét. Lásd `../teljes_modell/HARDVER_EREDMENY_tm1.md`.]
4. **Kvantumelőnyt ez nem jelent.** Ezen a méreten a kimerítő keresés, az 1-opt és az SA minden példányon megtalálja az optimumot.

## Korlátok

- Egy nap, egy gép, egy generátor egy családja (nem elutasító, egyedi optimumú példányok).
- 43 példány, 480 lövés/kar. Az erő Δ = 1,0 pontnál csak kb. 36% volt. Kisebb különbséget ez a futás nem mutatna ki, és a „KM jobb” nem mond semmit a különbség pontos nagyságáról.
- Az r = 8 és r = 10 rámpáját ideális szimuláció választotta. Egy zajra hangolt rámpa a b8-nak kicsit kedvezhetne; ezt nem vizsgáltuk.
- A reviewer nem blokkoló megjegyzései:
  - a rámpa-előállító kód nincs a repóban (bitre reprodukálható);
  - a `pkg8q4.py` a manifest után módosult (a `model_files` ezt rögzíti);
  - a végponttól végpontig tartó Holm-megállási önteszt hiányzik (az egységteszt lefedi);
  - az erőtábla minden mélységre azonos Δ-t feltételez.
