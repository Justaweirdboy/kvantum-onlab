# IWS-QAOA (iteratív melegindítású XY-keverős QAOA) a D2D csatornakiosztáson

Szimuláció, gépidő nélkül. Cikk: Bucher és mtsai, New J. Phys. 28, 084501 (2026), arXiv:2604.02083. Minden szkript ebben a mappában van; a projektfájlokat csak importálja.

## 0. Ítélet röviden

1. **A megvalósítás helyes** (2. szakasz): a melegindítás a keverő egyetlen alapállapota az egy-gerjesztéses blokkban (E = -1, rés >= 1,09), nulla torzításnál a projekt W-kezdése és keverője 1e-15 pontossággal visszajön, a Prop. 2 áramkör a mátrixexponenciálissal és a szimulátorral is egyezik (4e-16, ill. 1,5e-15).
2. **Jó melegindítással a nyereség triviális.** Az 1-opt minimum (i) a példányok 12-36 %-ában, az SA (3000 lépés, ii) 68-100 %-ában már maga az optimum; a QAOA-sikerek 48-87 % (i), ill. 90-100 % (ii) ennek a következménye (T4). A klasszikus lépés ott már megoldotta a feladatot, és olcsóbban, mint a QAOA (T5). A melegindítás != optimum esetekben a TTS99 sokkal rosszabb, mint a klasszikus folytatásé.
3. **Rossz melegindítással a P(opt) valóban nő**, a klasszikus költséggel együtt is (p = 12, r = 12: véletlen indítás 0,4 -> 35,1 %, legrosszabb 1-opt minimum 0,0 -> 25,5 % a 8. iterációra, azaz 7 frissítés / 700 lövés után; r = 3: 0,0 -> 7,5 %, ill. 0,0 -> 3,6 %). **De ez az iteráció (a minták visszacsatolása) érdeme, nem a melegindításé:** egyenletes indítással (a cikk eredeti algoritmusa, nincs klasszikus melegindítás) még több jön (p = 12: 69,8 % r = 12-n, 19,7 % r = 3-on). w = 1-nél egyik klasszikus melegindítás sem előzi meg TTS99-ben az egyenletes IWS-t (T3, mind az 5 méretre és r = 3, 12-re); w = 100, r = 3, p >= 8-on az SA-3000 ág kisebb (12 194 vs 26 603 p = 8-on), de ott a siker 90-100 %-a triviális (a klasszikus már megoldotta).
4. **Azonos költségkereten (TTS99) a rossz melegindítású IWS viszonya a klasszikus alapszintekhez r-től, w-től és e-tól függ, és legfeljebb p = 12-n nyer.** e = 0,2, w = 1, r = 12, p = 12: véletlen indítás 4 135 < 1-opt 5 441 (a legrosszabb indítás 8 238 nem); e = 0,4: mindkettő nyer (1 561, 1 865). r = 3-on egyik sem veri az 1-opt-ot (p = 12: 12 273 / 21 763 vs 5 441), a sima KM-et (28 763) igen. A sima KM-nél (447, r = 12) minden rossz indítású változat rosszabb. A melegindítással nem járó klasszikus alapszintek (1-opt, SA) tehát p = 12-n még közel állnak, és w = 100-nál mindenhol nyernek.
5. **Ami valódi, de szűk:** a cikk egyenletes indítású IWS-e (nincs klasszikus melegindítás) r = 3-on p >= 8-tól 1,6-9x kisebb TTS99-et ad a sima KM-nél (p = 12: 3 124 vs 28 763), és w = 1-nél minden p-n kisebbet az 1-opt újraindításoknál, de **csak ha egy QPU-lövés legfeljebb ~2-6 klasszikus kiértékelés árú** (w*, T7). r = 12-n a sima KM (első sikerig lövésenként) jobb vagy egyenlő az IWS-nél (w* = 21-35); azonos futásméretnél (T11) az IWS p >= 10-nél 1,0-1,3x-ot nyer, p <= 8-nál veszít, ez nem döntő. w = 100-nál az 1-opt újraindítások 4-5x (r = 12) ill. 12-20x (r = 3) jobbak az egyenletes IWS-nél. Kvantumelőnyt ez nem jelent.
6. **r = 0 kontroll (5.1):** kvantumrétegek nélkül (tiszta klasszikus EDA ugyanazzal a frissítéssel) az egyenletes indítású IWS előnye elvész: p = 12-n P(opt) 0,6 % (IWS r = 3: 19,7 %), TTS99 24 093 (sima KM: 28 763). Tehát az előny nem a klasszikus iterációból jön. A klasszikus r = 0 + 1-opt viszont (74,7 % mintánként, TTS99 7 487, w-független) w >= ~5-nél minden IWS-nél jobb, és az 1-opt újraindításokhoz hasonló.
7. **CZ-költség:** az illesztett keverő CZ-száma azonos a projektével (396 = 396 a 4 mag legjobbja; a kétqubites kapuk száma szerkezetileg ugyanaz, 2 CZ/él). A különbség csak egyqubites (virtuális rz) kapuk: +23 rz, +8 sx, +0,13 us (0,8 %).
8. **QPU-terv nem indokolt** (8. szakasz).

## 1. A módszer a cikk alapján (k = 3 állapotú one-hot regiszter)

A cikk HTML-jét két részletben olvastam (az első kb. 100 000 karaktert és a maradékot); a képleteket a WebFetch kivonatából vettem, az Algoritmus 2 és a Prop. 2 szövegét nem szó szerint. **Minden képletet numerikusan ellenőriztem** (iws_checks.py), a kivonat jelöléseire nem hagyatkoztam vakon.

| Cikk | Jelentés | Kód |
|---|---|---|
| \|W_P> = sum_i sqrt(P_i) \|e_i> (Eq. 8), sum P_i = 1 | torzított egy-gerjesztéses kezdőállapot; P_i = 1/k -> W | `W_P`, `init_state` |
| q_ij = P_i/(P_i + P_j) | páronkénti torzítás | `q_of` |
| H^WS_M(q) = -X sin a - Z cos a, a = 2 arccos(sqrt q) (Eq. 4); blokkban [[1-2q, -2 sqrt(q(1-q))], [-2 sqrt(q(1-q)), 2q-1]] | egyqubites melegindított keverő | `block(q)` |
| H_ij(q) = blockdiag(0, H^WS_M(q), 0) | a (e_i, e_j) párra beágyazva | `H_edge` |
| H_P = 1/(k-1) sum_{i<j} H_ij(q_ij) (Eq. 12) | melegindított XY-keverő; **Prop. 1: \|W_P> az egyetlen alapállapot az egy-gerjesztéses blokkban, E = -1** | `H_P` |
| exp(-i b H_ij(q)) = (Rz(f1) x I) U_XY(f2) (I x Rz(-f1)), f1 = arctan2((1-2q) sin b, cos b), f2 = arcsin(2 sqrt(q(1-q)) sin b), U_XY(b) = R_XX(-b) R_YY(-b) (Prop. 2) | áramköri felbontás | `iws_cz.edge_gate` |
| III.2.3 skálázás: H~ = (H + I_XY)/(2 sqrt(q(1-q))) - I_XY, megvalósítás: b -> b/(2 sqrt(q(1-q))) és P(f) x P(f), f = (1 - 1/(2 sqrt(q(1-q)))) b | a csatolás -1 marad | `block(q, scaled=True)` |
| P^(t+1)_{l,i} = (1/Z_l) sum_{x in X^(t)} exp(-b_T C(x)/D^(t)) x_{l,i}, D = max E - min E (Eq. 23); clamp [e/(k-1), 1-e] | iterációs szabály | `update_P`, `clamp_norm` |
| b_T = 15, e = 0,2, M = 100-500 lövés/iteráció; lineáris rámpa (Eq. 30); a rámpát egyszer, az egyenletes P(0)-n optimalizálják és minden iterációban újrahasználják | paraméterek | `run_iws` |

**Amit én választottam (a cikk nem egyértelmű, vagy más a helyzet):**
- **Qubit-sorrend a blokkban:** a Prop. 2 képlet pontosan akkor egyezik a 4x4 exp(-i b H_ij)-vel, ha a blokk első bázisállapota (e_i) = \|01> (az i opció a *második* tenzorfaktoron van), Rz(f1) az első, Rz(-f1) a második faktoron. Ez a kódban `qi` = i opció qubitje (`iws_checks.json`, `prop2`).
- **A keverő a projekt soros (Trotter) szerkezetét követi:** élenként exp(-i 2b H~_ij(q_ij)), a gyűrű (0,1),(1,2),(2,0) sorrendjében. A 2b a projekt normálása: q = 1/2-nél H~ = -sigma_x, és exp(+2ib sigma_x) pontosan a projekt `Sim.mixer(b)`-je (k = 3-ra H_M^projekt = 4 H_P^egyenletes). **A soros szorzatnak W_P nem sajátállapota** (egyenletes P-nél sem: \|<W\|U\|W>\|^2 = 0,930 b = 0,3-nál; torzított (0,8; 0,1; 0,1)-nél 0,978); a *H_P Hamilton-operátornak* alapállapota. Az összegre vett pontos exponenciális megtartaná (átfedés 1,0000), de azt a projekt sem használja, ezért itt sem.
- **Skálázott blokk:** a csatolást -1-en tartja (a CZ-szám és a projekt-normálás azonos), a sajátvektorok ugyanazok. A nem skálázott változat érzékenységi sora a T8-ban van; a következtetések nem függnek tőle.
- **Kiosztás -> P(0):** a cikk egyenletes P(0)-ból indul, klasszikus megoldásból nem (a cikk szerint éppen ezt kerüli). A mi leképezésünk: P(0)_{l,i} = 1-e a kijelölt opcióra, e/(k-1) a többire (a clamp határai; e = 0,2 -> (0,8; 0,1; 0,1)). Az (0) sor = a cikk eredeti algoritmusa, egyenletes P(0)-lal: ez a „klasszikus költség nélküli” hatodik ág.
- **Clamp:** a cikk szövege szerint [e/(k-1), 1-e]; újranormálást nem említ. Én a clamp után soronként újranormálok.
- **Rámpa:** nem újrahangolt; p = 4-en a projekt v3 rámpája (14,53 % ellenőrizve a 30 tesztpéldányon), p >= 6-on a `d2d_scale` rámpája r = 3 és 12 mélységre, ahogy a projekt a `scale_m2.json`-ban használja. Ez egyezik a cikk „egyszer, egyenletes P(0)-n” szabályával.
- **M és T:** a cikk M = 100-500 lövése N = 81 állapotnál értelmetlen, ezért M(p) = 10, 20, 50, 100, 100 (p = 4, 6, 8, 10, 12); T = 8 iteráció. M-pásztázás: T9.

## 2. Ellenőrzések (`iws_checks.py` -> `checks.json`, `iws_cz.py` -> `cz.json`)

| Ellenőrzés | Eredmény |
|---|---|
| Prop. 2 áramkör = expm(-i b H_ij(q)), 20 véletlen (q, b) | max hiba 4e-16 (a fenti konvencióval) |
| H_P alapállapota, 500 véletlen P | \|E0 + 1\| <= 1,1e-15; átfedés sqrt(P)-vel >= 1 - 7e-16; rés E1 - E0 >= 1,09 (nem skálázott), 1,20 (skálázott) |
| Nulla torzítás: keverő = `Sim.mixer(b)` | 4,5e-16 |
| Nulla torzítás: teljes evolúció = `Sim.probs`, r = 1, 3, 12 | <= 7,5e-15 (mindkét skálázás) |
| Nulla torzítás: kezdőállapot = W | 1,4e-17 |
| 0. iteráció P(opt) = `scale_m2.json` q3/q12, p = 6, 8, 3 mag | 1,9e-14 |
| p = 4 tesztpéldányok, r = 3, v3 rámpa | 14,53 % (a `scale` rámpával 14,83 %) |
| Logikai IWS-áramkör (Rz, rxx, ryy, P-kapuk) = szimulátor, p = 4, r = 3, torzított P, skálázott és nem skálázott | 1,5e-15, ill. 6e-16 |
| Szimulációs idő p = 12 (531 441 amplitúdó) | 0,035 s (r = 3), 0,14 s (r = 12) / evolúció |

## 3. Kísérleti elrendezés

- **Példányok:** p = 4 (12 qubit): az `instances.json` első 20 tesztpéldánya (szűrt: a mohó sosem optimális); p = 6, 8, 10, 12: `make_instance_v2(p, 2, 2000+i)`, i < 20 (a `d2d_scale` családja, szűretlen, a mohó 5-10 %-ban optimális). m = 2 csatorna, 3 qubit/pár, 12-36 qubit.
- **Szimuláció:** egzakt állapotvektor az érvényes altérben (3^p amplitúdó); a P_t(opt) egzakt, a minták (M/iteráció) ebből húzottak, a P-pálya ettől függ. Melegindítás-típusonként 4 független pálya/példány (új melegindítás-húzás + új mintavétel), 20 példány -> 80 pálya.
- **Melegindítások:** (0) egyenletes (cikk), (i) legjobb javító 1-opt minimum egyenletes véletlen kezdésből (kiértékelés: 1 + p·m·(lépés+1)), (ii) SA 3000 lépés, 1 újraindítás (3001 kiértékelés), (ii') SA 200 lépés (201), (iii) véletlen érvényes kiosztás (1), (iv) a példány **legrosszabb** 1-opt minimuma (az összes minimum felsorolva; költség nominálisan 1, a megtalálása nincs terhelve: ellenfél), (v) pontos optimum (orákulum, költség 0, felső korlát).
- **Költségmodell:** egység = 1 klasszikus költségkiértékelés. Egy QAOA-lövés ára w egység, + 1 kiértékelés (a minta költsége) + 1 frissítési egység (konzervatív, a súly kiszámítása). A sima KM-ben lövésenként w + 1. w = 1 és w = 100 szerepel; a keresztezési w* a T7-ben. A w valódi értéke ismeretlen, ezért a következtetéseket mindkettőre kimondom.
- **TTS99:** (a pályák/példányok összevonása a sikervalószínűségen: s_T = átlag; a sima KM-nél ugyanígy lövésenként, azaz „első sikerig” finomságú, az IWS-nél futásonként T·M lövés; a T11 az azonos futásméretű összevetést adja) (c0 + T·M·(w+2))·ln 0,01 / ln(1 - s_T), s_T = a futás sikerének valószínűsége (összevonva a példányokra és pályákra), futás = melegindítás + T iteráció; ha a melegindítás maga az optimum, a futás sikeres. T* = T minimalizálja. A „nem-triviális” TTS csak a melegindítás != optimum pályákra. Alapszintek: sima KM: (w+1)·ln 0,01/ln(1-P(opt)); 1-opt: a P(opt)/újraindítás és a kiértékelés/újraindítás átlaga az összes kezdőpontra (egzakt); SA: 1 újraindítás, lépésszám-pásztázás {100, 300, 1000, 3000}, 30 újraindítás/példány; kimerítő: 3^p (plafon).

## 4. Eredmények (e = 0,2, skálázott keverő, T = 8)

E1. (A T* = 8 érték – legrosszabb indítás, r = 3, p = 12 – felső becslés: a T tartomány széle.) Az iterációnkénti P(opt)-ot a T2 mutatja (0. -> 8. iteráció), az iterációk számát a T* a T3-ban (egyenletes: 1-3; rossz melegindítás: 2-8). **A 8. iterációra a P(opt) nem telít a rossz indításoknál**, az „iterációk száma” ott alsó becslés.
E2. A melegindítás **távolsága az optimumtól** döntő (T6): d = 0: marad (triviális); d = 2 az 1-opt minimumoknál 1,3 -> 40,7 % (p = 12, r = 12); d >= 5-nél gyakran alig nő.

### T1. Klasszikus és sima KM alapszintek (20 példány átlaga)

| p | qubit | N=3^p | #opt | mohó=opt % | 1-opt P(opt)/újraind. % | kiért./újraind. | 1-opt TTS99 | SA TTS99 (lépés) | KM r=3 P(opt) % | KM r=12 P(opt) % |
|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 12 | 81 | 1.00 | 0 | 36.5 | 23.6 | 239.5 | 459.4 (100) | 14.9 | 34.8 |
| 6 | 18 | 729 | 1.30 | 10 | 28.7 | 45.8 | 624.0 | 1 048 (100) | 3.8 | 23.2 |
| 8 | 24 | 6561 | 1.60 | 5 | 22.6 | 77.0 | 1 388 | 1 905 (100) | 0.7 | 11.2 |
| 10 | 30 | 59049 | 1.40 | 0 | 16.0 | 117.6 | 3 111 | 4 264 (100) | 0.1 | 5.2 |
| 12 | 36 | 531441 | 2.00 | 0 | 12.9 | 162.6 | 5 441 | 7 131 (300) | 0.0 | 2.0 |

### T2.3. P(opt) % r = 3: 1. -> 8. iteráció (T=8; a 8. iteráció 7 frissítés után); szögletes zárójelben a „melegindítás != optimum” részhalmaz

| melegindítás | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| (0) cikk: egyenletes P0 (nincs klasszikus indítás) | 14.9->78.0 | 3.8->60.0 | 0.7->44.4 | 0.1->30.4 | 0.0->19.7 |
| (i) 1-opt lokális minimum | 33.6->56.2 [0.8->36.3] | 25.3->44.8 [0.5->29.4] | 17.9->24.4 [0.2->9.1] | 13.5->16.2 [0.2->3.9] | 5.2->8.5 [0.1->4.0] |
| (ii) SA (3000 lépés) | 90.0->90.0 | 77.3->77.2 | 60.1->60.1 [0.1->0.2] | 38.5->40.1 [1.3->8.5] | 26.5->26.8 [0.3->1.8] |
| (ii') SA (200 lépés) | 67.6->73.2 [0.5->22.9] | 39.5->50.3 [1.5->23.2] | 18.4->24.3 [0.6->8.8] | 8.6->13.1 [0.4->5.9] | 3.3->5.1 [0.3->2.4] |
| (iii) véletlen érvényes | 8.6->55.2 [7.5->54.7] | 2.0->37.4 [2.0->37.4] | 0.2->26.1 [0.2->26.1] | 0.0->11.4 [0.0->11.4] | 0.0->7.5 [0.0->7.5] |
| (iv) legrosszabb 1-opt minimum | 1.3->45.9 [1.3->45.9] | 0.4->37.7 [0.4->37.7] | 0.1->13.7 [0.1->13.7] | 0.1->9.3 [0.1->9.3] | 0.0->3.6 [0.0->3.6] |
| (v) pontos optimum (orákulum) | 90.0->90.0 | 77.3->77.2 | 63.6->63.5 | 51.0->50.6 | 39.4->39.2 |
| sima KM r=3 (nincs iteráció) | 14.9 | 3.8 | 0.7 | 0.1 | 0.0 |

Melegindítás = optimum aránya %: ls1opt: 36/32/28/26/12; sa3000: 100/100/95/75/68; sa200: 75/50/29/16/8; rand: 1/0/0/0/0; worst: 0/0/0/0/0; opt: 100/100/100/100/100

### T2.12. P(opt) % r = 12: 1. -> 8. iteráció (T=8; a 8. iteráció 7 frissítés után); szögletes zárójelben a „melegindítás != optimum” részhalmaz

| melegindítás | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| (0) cikk: egyenletes P0 (nincs klasszikus indítás) | 34.8->96.8 | 23.2->92.0 | 11.2->88.2 | 5.2->74.7 | 2.0->69.8 |
| (i) 1-opt lokális minimum | 36.3->51.6 [1.1->25.1] | 31.3->57.8 [1.0->40.1] | 25.1->45.2 [0.4->28.1] | 22.8->46.1 [0.5->32.2] | 10.4->28.3 [0.4->20.8] |
| (ii) SA (3000 lépés) | 98.0->98.0 | 94.3->94.3 | 85.6->86.7 [0.1->22.9] | 65.7->69.3 [3.2->18.1] | 53.7->55.5 [0.6->6.4] |
| (ii') SA (200 lépés) | 73.6->76.0 [0.2->9.9] | 48.9->62.5 [3.5->30.8] | 26.0->42.8 [0.8->24.3] | 15.0->33.4 [1.3->23.1] | 6.7->23.3 [0.6->18.5] |
| (iii) véletlen érvényes | 22.8->66.2 [21.9->65.7] | 8.9->59.2 [8.9->59.2] | 2.3->50.9 [2.3->50.9] | 0.6->44.1 [0.6->44.1] | 0.4->35.1 [0.4->35.1] |
| (iv) legrosszabb 1-opt minimum | 4.4->58.9 [4.4->58.9] | 1.7->60.3 [1.7->60.3] | 0.7->41.9 [0.7->41.9] | 0.6->37.1 [0.6->37.1] | 0.0->25.5 [0.0->25.5] |
| (v) pontos optimum (orákulum) | 98.0->98.0 | 94.4->94.4 | 90.6->90.5 | 86.8->86.6 | 79.9->79.8 |
| sima KM r=12 (nincs iteráció) | 34.8 | 23.2 | 11.2 | 5.2 | 2.0 |

Melegindítás = optimum aránya %: ls1opt: 36/32/28/26/12; sa3000: 100/100/95/75/68; sa200: 75/50/29/16/8; rand: 1/0/0/0/0; worst: 0/0/0/0/0; opt: 100/100/100/100/100

### T3. TTS99, r = 3, w = 1 (költségegység; T* = a TTS-t minimalizáló iterációk száma)

| módszer | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| IWS (0) cikk: egyenletes P0 (nincs klasszikus indítás) | 88.5 (T*=1) | 273.1 (T*=2) | 782.4 (T*=2) | 2 134 (T*=3) | 3 124 (T*=3) |
| IWS (i) 1-opt lokális minimum | 462.0 (T*=1) | 998.7 (T*=1) | 2 678 (T*=1) | 4 124 (T*=1) | 9 050 (T*=1) |
| IWS (ii) SA (3000 lépés) | 3 031 (T*=1) | 3 061 (T*=1) | 4 743 (T*=1) | 8 533 (T*=1) | 11 755 (T*=1) |
| IWS (ii') SA (200 lépés) | 739.2 (T*=1) | 1 380 (T*=1) | 3 350 (T*=1) | 6 657 (T*=1) | 9 885 (T*=1) |
| IWS (iii) véletlen érvényes | 309.8 (T*=1) | 1 188 (T*=2) | 2 801 (T*=3) | 10 400 (T*=3) | 12 273 (T*=4) |
| IWS (iv) legrosszabb 1-opt minimum | 738.2 (T*=3) | 1 498 (T*=4) | 5 439 (T*=4) | 17 075 (T*=6) | 21 763 (T*=8) |
| sima KM r=3 | 57.0 | 240.3 | 1 239 | 6 451 | 28 763 |
| 1-opt újraindítások | 239.5 | 624.0 | 1 388 | 3 111 | 5 441 |
| SA (legjobb lépésszám) | 459.4 | 1 048 | 1 905 | 4 264 | 7 131 |
| kimerítő felsorolás (3^p) | 81.0 | 729.0 | 6 561 | 59 049 | 531 441 |

### T3. TTS99, r = 12, w = 1 (költségegység; T* = a TTS-t minimalizáló iterációk száma)

| módszer | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| IWS (0) cikk: egyenletes P0 (nincs klasszikus indítás) | 36.2 (T*=2) | 74.3 (T*=2) | 182.0 (T*=1) | 356.4 (T*=2) | 599.0 (T*=2) |
| IWS (i) 1-opt lokális minimum | 449.1 (T*=1) | 889.6 (T*=1) | 2 314 (T*=1) | 3 425 (T*=1) | 7 139 (T*=1) |
| IWS (ii) SA (3000 lépés) | 3 031 (T*=1) | 3 061 (T*=1) | 4 620 (T*=2) | 8 534 (T*=1) | 11 539 (T*=1) |
| IWS (ii') SA (200 lépés) | 755.3 (T*=1) | 1 327 (T*=1) | 3 274 (T*=1) | 5 356 (T*=1) | 7 352 (T*=1) |
| IWS (iii) véletlen érvényes | 169.8 (T*=1) | 527.6 (T*=1) | 1 503 (T*=1) | 3 978 (T*=2) | 4 135 (T*=2) |
| IWS (iv) legrosszabb 1-opt minimum | 361.3 (T*=2) | 885.5 (T*=2) | 2 876 (T*=2) | 7 805 (T*=3) | 8 238 (T*=4) |
| sima KM r=12 | 21.5 | 34.8 | 77.9 | 170.8 | 446.9 |
| 1-opt újraindítások | 239.5 | 624.0 | 1 388 | 3 111 | 5 441 |
| SA (legjobb lépésszám) | 459.4 | 1 048 | 1 905 | 4 264 | 7 131 |
| kimerítő felsorolás (3^p) | 81.0 | 729.0 | 6 561 | 59 049 | 531 441 |

### T3. TTS99, r = 3, w = 100 (költségegység; T* = a TTS-t minimalizáló iterációk száma)

| módszer | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| IWS (0) cikk: egyenletes P0 (nincs klasszikus indítás) | 3 008 (T*=1) | 9 285 (T*=2) | 26 603 (T*=2) | 72 549 (T*=3) | 106 222 (T*=3) |
| IWS (i) 1-opt lokális minimum | 9 109 (T*=1) | 20 226 (T*=1) | 60 009 (T*=1) | 102 142 (T*=1) | 201 448 (T*=1) |
| IWS (ii) SA (3000 lépés) | 4 021 (T*=1) | 5 041 (T*=1) | 12 194 (T*=1) | 34 123 (T*=1) | 47 010 (T*=1) |
| IWS (ii') SA (200 lépés) | 3 907 (T*=1) | 11 846 (T*=1) | 50 600 (T*=1) | 138 207 (T*=1) | 205 217 (T*=1) |
| IWS (iii) véletlen érvényes | 10 203 (T*=1) | 40 074 (T*=2) | 95 021 (T*=3) | 353 224 (T*=3) | 416 932 (T*=4) |
| IWS (iv) legrosszabb 1-opt minimum | 24 830 (T*=3) | 50 743 (T*=4) | 184 616 (T*=4) | 580 222 (T*=6) | 739 648 (T*=8) |
| sima KM r=3 | 2 881 | 12 133 | 62 565 | 325 796 | 1 452 508 |
| 1-opt újraindítások | 239.5 | 624.0 | 1 388 | 3 111 | 5 441 |
| SA (legjobb lépésszám) | 459.4 | 1 048 | 1 905 | 4 264 | 7 131 |
| kimerítő felsorolás (3^p) | 81.0 | 729.0 | 6 561 | 59 049 | 531 441 |

### T3. TTS99, r = 12, w = 100 (költségegység; T* = a TTS-t minimalizáló iterációk száma)

| módszer | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| IWS (0) cikk: egyenletes P0 (nincs klasszikus indítás) | 1 232 (T*=2) | 2 525 (T*=2) | 6 187 (T*=1) | 12 116 (T*=2) | 20 366 (T*=2) |
| IWS (i) 1-opt lokális minimum | 8 855 (T*=1) | 18 016 (T*=1) | 51 851 (T*=1) | 84 835 (T*=1) | 158 912 (T*=1) |
| IWS (ii) SA (3000 lépés) | 4 021 (T*=1) | 5 041 (T*=1) | 12 312 (T*=1) | 34 127 (T*=1) | 46 144 (T*=1) |
| IWS (ii') SA (200 lépés) | 3 992 (T*=1) | 11 393 (T*=1) | 49 441 (T*=1) | 111 191 (T*=1) | 152 625 (T*=1) |
| IWS (iii) véletlen érvényes | 5 591 (T*=1) | 17 653 (T*=1) | 50 790 (T*=1) | 135 021 (T*=2) | 140 379 (T*=2) |
| IWS (iv) legrosszabb 1-opt minimum | 12 090 (T*=2) | 29 867 (T*=2) | 97 473 (T*=2) | 265 078 (T*=3) | 279 879 (T*=4) |
| sima KM r=12 | 1 087 | 1 760 | 3 933 | 8 626 | 22 570 |
| 1-opt újraindítások | 239.5 | 624.0 | 1 388 | 3 111 | 5 441 |
| SA (legjobb lépésszám) | 459.4 | 1 048 | 1 905 | 4 264 | 7 131 |
| kimerítő felsorolás (3^p) | 81.0 | 729.0 | 6 561 | 59 049 | 531 441 |

### T4. Mennyi a nyereség triviális? (r = 12, w = 1, T* mellett)

| melegindítás | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| (i) 1-opt lokális minimum | opt=36%, s=42%, triv. hányad=87%, nem-triv. TTS=1 880 | opt=32%, s=41%, triv. hányad=79%, nem-triv. TTS=2 446 | opt=28%, s=37%, triv. hányad=75%, nem-triv. TTS=7 342 | opt=26%, s=43%, triv. hányad=61%, nem-triv. TTS=7 349 | opt=12%, s=26%, triv. hányad=48%, nem-triv. TTS=11 300 |
| (ii) SA (3000 lépés) | opt=100%, s=100%, triv. hányad=100%, nem-triv. TTS=inf | opt=100%, s=100%, triv. hányad=100%, nem-triv. TTS=inf | opt=95%, s=96%, triv. hányad=99%, nem-triv. TTS=36 595 | opt=75%, s=83%, triv. hányad=90%, nem-triv. TTS=33 589 | opt=68%, s=73%, triv. hányad=92%, nem-triv. TTS=43 772 |
| (ii') SA (200 lépés) | opt=75%, s=76%, triv. hányad=99%, nem-triv. TTS=8 480 | opt=50%, s=60%, triv. hányad=84%, nem-triv. TTS=4 574 | opt=29%, s=39%, triv. hányad=74%, nem-triv. TTS=8 575 | opt=16%, s=35%, triv. hányad=46%, nem-triv. TTS=9 071 | opt=8%, s=27%, triv. hányad=28%, nem-triv. TTS=9 782 |
| (iii) véletlen érvényes | opt=1%, s=57%, triv. hányad=2%, nem-triv. TTS=172.3 | opt=0%, s=41%, triv. hányad=0%, nem-triv. TTS=527.6 | opt=0%, s=37%, triv. hányad=0%, nem-triv. TTS=1 503 | opt=0%, s=50%, triv. hányad=0%, nem-triv. TTS=3 978 | opt=0%, s=49%, triv. hányad=0%, nem-triv. TTS=4 135 |
| (iv) legrosszabb 1-opt minimum | opt=0%, s=54%, triv. hányad=0%, nem-triv. TTS=361.3 | opt=0%, s=47%, triv. hányad=0%, nem-triv. TTS=885.5 | opt=0%, s=38%, triv. hányad=0%, nem-triv. TTS=2 876 | opt=0%, s=41%, triv. hányad=0%, nem-triv. TTS=7 805 | opt=0%, s=49%, triv. hányad=0%, nem-triv. TTS=8 238 |

### T5. Klasszikus folytatás a melegindításból (az r-től független; TTS99 kiértékelésben, P = siker/futás)

Megjegyzés: 1-opt minimumból az 1-opt folytatás üres lépés (az (i) és (iv) sora ezért egyezik a „megáll” oszloppal, ill. inf); a releváns klasszikus összevetés az új, független újraindítás (T1: 1-opt, SA), amelybe a már elköltött c0 nem számít bele. Melegindításból indított SA-t nem futtattam.

| melegindítás | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| (i) 1-opt lokális minimum | megáll: 234.2 (P=36%); +1-opt: 326.3 (P=36%) | megáll: 502.1 (P=32%); +1-opt: 654.4 (P=32%) | megáll: 1 163 (P=28%); +1-opt: 1 406 (P=28%) | megáll: 1 762 (P=26%); +1-opt: 2 080 (P=26%) | megáll: 5 715 (P=12%); +1-opt: 6 577 (P=12%) |
| (ii) SA (3000 lépés) | megáll: 3 001 (P=100%); +1-opt: 3 010 (P=100%) | megáll: 3 001 (P=100%); +1-opt: 3 014 (P=100%) | megáll: 4 613 (P=95%); +1-opt: 4 639 (P=95%) | megáll: 9 969 (P=75%); +1-opt: 8 650 (P=80%) | megáll: 12 296 (P=68%); +1-opt: 11 982 (P=69%) |
| (ii') SA (200 lépés) | megáll: 667.7 (P=75%); +1-opt: 697.6 (P=75%) | megáll: 1 335 (P=50%); +1-opt: 1 161 (P=57%) | megáll: 2 731 (P=29%); +1-opt: 2 830 (P=30%) | megáll: 5 220 (P=16%); +1-opt: 4 962 (P=19%) | megáll: 11 873 (P=8%); +1-opt: 9 996 (P=10%) |
| (iii) véletlen érvényes | megáll: 366.1 (P=1%); +1-opt: 229.0 (P=40%) | megáll: inf (P=0%); +1-opt: 762.6 (P=24%) | megáll: inf (P=0%); +1-opt: 1 128 (P=28%) | megáll: inf (P=0%); +1-opt: 4 486 (P=11%) | megáll: inf (P=0%); +1-opt: 7 208 (P=10%) |
| (iv) legrosszabb 1-opt minimum | megáll: inf (P=0%); +1-opt: inf (P=0%) | megáll: inf (P=0%); +1-opt: inf (P=0%) | megáll: inf (P=0%); +1-opt: inf (P=0%) | megáll: inf (P=0%); +1-opt: inf (P=0%) | megáll: inf (P=0%); +1-opt: inf (P=0%) |

### T6. P(opt) a 8. iterációban a melegindítás–optimum Hamming-távolság szerint (r = 12, p = 12 és p = 8; 0. -> 8. iteráció, %)

- p=8, ls1opt: d=0 (n=22): 90.2->90.2; d=2 (n=11): 1.7->67.2; d=3 (n=14): 0.5->42.8; d=4 (n=9): 0.0->20.3; d=5 (n=19): 0.0->2.0; d=6 (n=5): 0.0->14.3
- p=8, rand: d=2 (n=2): 9.1->92.8; d=3 (n=4): 11.9->90.0; d=4 (n=23): 3.4->67.1; d=5 (n=25): 1.2->57.8; d=6 (n=18): 0.3->24.7; d=7 (n=6): 0.0->15.2; d=8 (n=2): 0.0->0.0
- p=8, worst: d=2 (n=8): 3.8->91.3; d=3 (n=8): 2.4->85.2; d=4 (n=12): 0.1->42.0; d=5 (n=20): 0.1->32.1; d=6 (n=24): 0.0->29.4; d=7 (n=4): 0.0->0.0; d=8 (n=4): 0.0->22.7
- p=12, ls1opt: d=0 (n=10): 80.4->80.4; d=2 (n=18): 1.3->40.7; d=3 (n=3): 0.2->27.9; d=4 (n=13): 0.0->24.5; d=5 (n=17): 0.0->4.7; d=6 (n=10): 0.0->7.8; d=7 (n=7): 0.0->22.1; d=8 (n=2): 0.0->4.8
- p=12, rand: d=3 (n=1): 16.4->82.5; d=4 (n=1): 0.1->63.6; d=5 (n=2): 0.1->39.6; d=6 (n=17): 0.5->53.8; d=7 (n=15): 0.1->42.3; d=8 (n=18): 0.0->35.7; d=9 (n=12): 0.0->20.5; d=10 (n=8): 0.0->18.3; d=11 (n=5): 0.0->0.2; d=12 (n=1): 0.0->0.0
- p=12, worst: d=4 (n=4): 0.0->11.9; d=5 (n=8): 0.0->42.5; d=6 (n=16): 0.0->4.8; d=7 (n=28): 0.0->27.5; d=8 (n=16): 0.0->31.8; d=9 (n=4): 0.0->18.3; d=11 (n=4): 0.0->57.1

### T7. Keresztezési w*: ennél olcsóbb lövés (w < w*) esetén a módszer TTS99-e kisebb, mint a 1-opt újraindításoké (w = egy lövés ára kiértékelésben)

| módszer | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|
| sima KM r=3 | 7.4 | 4.2 | 1.2 | -0.0 | -0.6 |
| sima KM r=12 | 21.2 | 34.8 | 34.6 | 35.4 | 23.3 |
| IWS (0) r=3 | 6.1 | 4.9 | 3.3 | 2.4 | 3.2 |
| IWS (0) r=12 | 17.8 | 23.2 | 20.9 | 24.2 | 25.3 |

### T8. Érzékenység: ε és a keverő skálázása (P(opt) % a 8. iterációban, TTS99 w=1 zárójelben)

| konfiguráció | melegindítás | r | p=4 | p=6 | p=8 | p=10 | p=12 |
|---|---|---|---|---|---|---|---|
| ε=0,2 skálázott (fő) | unif | 3 | 78.0 (88.5) | 60.0 (273.1) | 44.4 (782.4) | 30.4 (2 134) | 19.7 (3 124) |
| ε=0,2 skálázott (fő) | unif | 12 | 96.8 (36.2) | 92.0 (74.3) | 88.2 (182.0) | 74.7 (356.4) | 69.8 (599.0) |
| ε=0,2 skálázott (fő) | ls1opt | 3 | 56.2 (462.0) | 44.8 (998.7) | 24.4 (2 678) | 16.2 (4 124) | 8.5 (9 050) |
| ε=0,2 skálázott (fő) | ls1opt | 12 | 51.6 (449.1) | 57.8 (889.6) | 45.2 (2 314) | 46.1 (3 425) | 28.3 (7 139) |
| ε=0,2 skálázott (fő) | rand | 3 | 55.2 (309.8) | 37.4 (1 188) | 26.1 (2 801) | 11.4 (10 400) | 7.5 (12 273) |
| ε=0,2 skálázott (fő) | rand | 12 | 66.2 (169.8) | 59.2 (527.6) | 50.9 (1 503) | 44.1 (3 978) | 35.1 (4 135) |
| ε=0,2 skálázott (fő) | worst | 3 | 45.9 (738.2) | 37.7 (1 498) | 13.7 (5 439) | 9.3 (17 075) | 3.6 (21 763) |
| ε=0,2 skálázott (fő) | worst | 12 | 58.9 (361.3) | 60.3 (885.5) | 41.9 (2 876) | 37.1 (7 805) | 25.5 (8 238) |
| ε=0,4 skálázott | unif | 3 | 57.2 (76.2) | 30.5 (271.9) | 15.4 (826.0) | 5.0 (2 737) | 2.2 (4 539) |
| ε=0,4 skálázott | unif | 12 | 95.4 (18.1) | 88.5 (32.7) | 72.9 (182.0) | 51.3 (402.5) | 36.0 (543.1) |
| ε=0,4 skálázott | ls1opt | 3 | 56.6 (210.3) | 29.2 (580.5) | 10.2 (1 902) | 3.8 (5 052) | 1.6 (7 172) |
| ε=0,4 skálázott | ls1opt | 12 | 69.5 (292.7) | 70.7 (598.4) | 53.2 (1 171) | 38.7 (2 051) | 28.6 (2 230) |
| ε=0,4 skálázott | rand | 3 | 55.7 (150.1) | 29.3 (460.1) | 10.7 (1 732) | 4.2 (5 480) | 2.0 (6 865) |
| ε=0,4 skálázott | rand | 12 | 81.3 (108.5) | 79.1 (238.6) | 50.8 (715.6) | 43.4 (1 406) | 31.9 (1 561) |
| ε=0,4 skálázott | worst | 3 | 55.7 (167.1) | 29.9 (471.0) | 12.2 (1 540) | 4.1 (5 975) | 1.5 (7 845) |
| ε=0,4 skálázott | worst | 12 | 75.9 (150.3) | 76.9 (349.9) | 59.5 (823.3) | 42.0 (1 538) | 29.8 (1 865) |
| ε=0,2 NEM skálázott | unif | 3 | 76.8 (85.9) | 60.0 (262.8) | 37.8 (764.6) | - | - |
| ε=0,2 NEM skálázott | unif | 12 | 94.6 (36.3) | 91.2 (76.8) | 87.6 (182.0) | - | - |
| ε=0,2 NEM skálázott | ls1opt | 3 | 68.0 (385.4) | 48.7 (878.8) | 24.7 (2 443) | - | - |
| ε=0,2 NEM skálázott | ls1opt | 12 | 52.8 (485.4) | 52.8 (986.3) | 40.5 (2 516) | - | - |
| ε=0,2 NEM skálázott | worst | 3 | 56.3 (508.0) | 44.2 (1 076) | 27.5 (3 003) | - | - |
| ε=0,2 NEM skálázott | worst | 12 | 42.0 (616.6) | 45.6 (1 369) | 37.8 (3 937) | - | - |

### T9. M-pásztázás (ε=0,2, skálázott; M lövés/iteráció; T iteráció): TTS99 w=1 (T*) és P(opt) % az utolsó iterációban

| M | p | melegindítás | r | TTS99 (w=1) | P(opt) % utolsó iter. |
|---|---|---|---|---|---|
| 10 | 8 | unif | 3 | 898.4 (T*=3) | 34.1 |
| 10 | 8 | unif | 12 | 123.7 (T*=2) | 72.3 |
| 10 | 8 | ls1opt | 3 | 1 509 (T*=1) | 29.0 |
| 10 | 8 | ls1opt | 12 | 1 417 (T*=1) | 40.5 |
| 10 | 8 | worst | 3 | 2 031 (T*=5) | 27.1 |
| 10 | 8 | worst | 12 | 1 429 (T*=2) | 31.8 |
| 10 | 12 | unif | 3 | 3 131 (T*=5) | 11.0 |
| 10 | 12 | unif | 12 | 549.3 (T*=2) | 37.8 |
| 10 | 12 | ls1opt | 3 | 4 310 (T*=10) | 13.2 |
| 10 | 12 | ls1opt | 12 | 3 494 (T*=8) | 34.5 |
| 10 | 12 | worst | 3 | 6 457 (T*=12) | 6.9 |
| 10 | 12 | worst | 12 | 2 579 (T*=6) | 29.5 |
| 50 (fő) | 8 | unif | 3 | 782.4 (T*=2) | 44.4 |
| 50 (fő) | 8 | unif | 12 | 182.0 (T*=1) | 88.2 |
| 50 (fő) | 8 | ls1opt | 3 | 2 678 (T*=1) | 24.4 |
| 50 (fő) | 8 | ls1opt | 12 | 2 314 (T*=1) | 45.2 |
| 50 (fő) | 8 | worst | 3 | 5 439 (T*=4) | 13.7 |
| 50 (fő) | 8 | worst | 12 | 2 876 (T*=2) | 41.9 |
| 100 (fő) | 12 | unif | 3 | 3 124 (T*=3) | 19.7 |
| 100 (fő) | 12 | unif | 12 | 599.0 (T*=2) | 69.8 |
| 100 (fő) | 12 | ls1opt | 3 | 9 050 (T*=1) | 8.5 |
| 100 (fő) | 12 | ls1opt | 12 | 7 139 (T*=1) | 28.3 |
| 100 (fő) | 12 | worst | 3 | 21 763 (T*=8) | 3.6 |
| 100 (fő) | 12 | worst | 12 | 8 238 (T*=4) | 25.5 |

### T10. p=4 (12 qubit), r = 1, 2: P(opt) % 1. -> 8. iteráció és TTS99 (w=1, w=100)

| melegindítás | r | P(opt) % | TTS99 w=1 | TTS99 w=100 |
|---|---|---|---|---|
| unif | 1 | 8.1->55.6 | 160.7 (T*=2) | 5 463 |
| unif | 2 | 10.8->70.6 | 116.8 (T*=2) | 3 972 |
| ls1opt | 1 | 28.7->50.4 | 421.7 (T*=1) | 8 314 |
| ls1opt | 2 | 31.2->53.1 | 447.5 (T*=1) | 8 823 |
| rand | 1 | 4.9->46.9 | 383.6 (T*=2) | 12 835 |
| rand | 2 | 6.3->59.9 | 301.5 (T*=2) | 10 086 |
| worst | 1 | 1.5->37.4 | 658.4 (T*=3) | 22 147 |
| worst | 2 | 1.3->44.6 | 679.2 (T*=2) | 22 726 |
| sima KM | 1 | 8.1 | 109.0 | 5 503 |
| sima KM | 2 | 10.8 | 80.7 | 4 073 |
| 1-opt újraind. | - | - | 239.5 | 239.5 |


## 5. Érzékenység és megjegyzések

- **e (T8):** a gyengébb torzítás (e = 0,4) a rossz melegindítésnek sokat segít (p = 12, r = 12, w = 1: legrosszabb 8 238 -> 1 865; véletlen 4 135 -> 1 561), mert kevésbé csapdáz. Az egyenletes indítást r = 12-n kissé javítja (599 -> 543), r = 3-on rontja (3 124 -> 4 539), és a P(opt) 69,8 -> 36,0 % (r = 12), mert a clamp felső határa korlátoz. e = 0,4-nél a rossz indítás p = 12-n r = 12-n veri az 1-opt-ot (5 441), de a sima KM-et (447) nem, és az egyenletes e = 0,2 indítást (599) sem.
- **Keverő skálázása (T8, p <= 8):** a nem skálázott blokk P(opt)-ban és TTS-ben hasonló; (i) és (iv) r = 3-on kissé jobb (p = 8, (iv): 3 003 vs 5 439), az egyenletes indítás gyakorlatilag azonos (egyenletesnél q = 1/2, nincs különbség; a különbség mintavételi zaj nagyságrendű). Nem fordítja meg a következtetéseket.
- **M (T9):** M = 10 (p = 8, 12) az egyenletes indításnál r = 12-n javít a TTS-en p = 8-nál (182 -> 124), p = 12-n alig (599 -> 549); a sima KM (p = 12: 447; p = 8: 78) ezt mindkét esetben megelőzi. A melegindítás-típusok sorrendje nem változik. M = 25 nem futott.
- **r = 1, 2 (T10, p = 4):** az egyenletes IWS TTS-e (161; 117) rosszabb a sima KM-nél (109; 81), mert N = 81 kicsi.
- **Zaj, statisztika:** nincs konfidenciaintervallum; 20 példány x 4 pálya/típus. A p = 4 szűrt, a többi szűretlen példánycsalád: a méretek közti trend részben ebből is jöhet. A TTS a példányokra összevont siker-valószínűségből van (nem példányonkénti medián); a KM és az IWS futásmérete eltér (T11); a `analysis_*.json` tartalmazza a `tts_med` (példányonkénti medián) értékeket is.

### T11. Azonos futásméret: sima KM n = T*·M lövéssel vs IWS (egyenletes indítás), w = 1

| p | r | IWS(0) T*·M | IWS(0) TTS (w=1) | KM azonos n | KM n=1 | KM legjobb n |
|---|---|---|---|---|---|---|
| 4 | 3 | 10 | 88 | 59 | 57 | 57 (n=1) |
| 4 | 12 | 20 | 36 | 28 | 22 | 22 (n=1) |
| 6 | 3 | 40 | 273 | 267 | 240 | 240 (n=1) |
| 6 | 12 | 40 | 74 | 62 | 35 | 35 (n=1) |
| 8 | 3 | 100 | 782 | 1336 | 1239 | 1239 (n=1) |
| 8 | 12 | 50 | 182 | 121 | 78 | 78 (n=1) |
| 10 | 3 | 300 | 2134 | 7238 | 6451 | 6451 (n=1) |
| 10 | 12 | 200 | 356 | 356 | 171 | 171 (n=1) |
| 12 | 3 | 300 | 3124 | 29762 | 28763 | 28763 (n=1) |
| 12 | 12 | 200 | 599 | 755 | 447 | 447 (n=1) |

KM n=1: a sima KM lövésenként újraindítva (az alapszint, T3-ban); „azonos n”: ugyanannyi lövés/futás, mint az IWS-é. r = 3-on az IWS p >= 8-tól 1,7-10x jobb azonos n-nél is; r = 12-n a rangsor n-függő (p = 8: KM 121 < IWS 182; p = 10: egyenlő; p = 12: IWS 599 < KM 755), 20 példányon és CI nélkül nem döntő.

## 5.1. r = 0 kontroll: a klasszikus EDA (`iws_eda.py`, `iws_eda_analyze.py`)

Az IWS frissítése klasszikus eloszlásbecslő (PBIL/cross-entropy szorzateloszláson). Kontroll: ugyanazok a példányok, M(p), T = 8, e = 0,2 és 0,4, ugyanaz a frissítési szabály (Eq. 23 + clamp + újranormálás), ugyanazok a melegindítások (azonos húzások) és a pályák száma, de **nincs QAOA-réteg**:
- **r = 0 EDA:** a minták a P_t szorzateloszlásból (|W_P> mérési eloszlása) jönnek; P_t(opt) = a szorzateloszlás optimum-valószínűsége (egzakt). Költség: húzás 1 egység (klasszikus, nem w!) + 1 kiértékelés + 1 frissítés = 3 egység/minta, tehát w-független; a szigorúan azonos elszámolású (húzás = w) változat a `eda_analysis.json` `tts_drawW` mezőjében van.
- **r = 0 + 1-opt:** minden mintát 1-opt-tal javítok (a minta + a javítás összes kiértékelése felszámolva, + 1 húzás + 1 frissítés), a javított minták mennek a frissítésbe. P_t(opt) = annak valószínűsége, hogy a javított minta optimum (egzakt, a P_t szorzateloszlásból).
Teljes tábla minden melegindításra, e = 0,2 és 0,4: `eda_tables.md`.

| indítás | p | r=0 EDA: P(opt) % 1.->8. | r=0 TTS99 | r=0+1-opt: P(opt) % | r=0+1-opt TTS99 | IWS r=3: P(opt) % | IWS r=3 TTS w=1 / w=100 | IWS r=12: P(opt) % | IWS r=12 TTS w=1 / w=100 | sima KM r=3 / r=12 (w=1) | 1-opt újraind. TTS |
|---|---|---|---|---|---|---|---|---|---|---|---|
| unif | 4 | 1.2->19.7 | 693.1 | 36.5->90.9 | 197.3 | 14.9->78.0 | 88.5 / 3 008 | 34.8->96.8 | 36.2 / 1 232 | 57.0 / 21.5 | 239.5 |
| unif | 6 | 0.2->7.6 | 2 502 | 28.7->86.6 | 416.9 | 3.8->60.0 | 273.1 / 9 285 | 23.2->92.0 | 74.3 / 2 525 | 240.3 / 34.8 | 624.0 |
| unif | 8 | 0.0->4.4 | 4 782 | 22.6->83.7 | 1 216 | 0.7->44.4 | 782.4 / 26 603 | 11.2->88.2 | 182.0 / 6 187 | 1 239 / 77.9 | 1 388 |
| unif | 10 | 0.0->2.4 | 9 789 | 16.0->79.0 | 3 723 | 0.1->30.4 | 2 134 / 72 549 | 5.2->74.7 | 356.4 / 12 116 | 6 451 / 170.8 | 3 111 |
| unif | 12 | 0.0->0.6 | 24 093 | 12.9->74.7 | 7 487 | 0.0->19.7 | 3 124 / 106 222 | 2.0->69.8 | 599.0 / 20 366 | 28 763 / 446.9 | 5 441 |
| rand | 4 | 1.4->16.8 | 964.7 | 39.9->90.9 | 417.3 | 8.6->55.2 | 309.8 / 10 203 | 22.8->66.2 | 169.8 / 5 591 | 57.0 / 21.5 | 239.5 |
| rand | 6 | 0.2->8.6 | 2 475 | 26.2->86.0 | 1 627 | 2.0->37.4 | 1 188 / 40 074 | 8.9->59.2 | 527.6 / 17 653 | 240.3 / 34.8 | 624.0 |
| rand | 8 | 0.0->3.1 | 8 666 | 23.9->82.3 | 7 750 | 0.2->26.1 | 2 801 / 95 021 | 2.3->50.9 | 1 503 / 50 790 | 1 239 / 77.9 | 1 388 |
| rand | 10 | 0.0->0.9 | 30 417 | 14.8->78.3 | 19 657 | 0.0->11.4 | 10 400 / 353 224 | 0.6->44.1 | 3 978 / 135 021 | 6 451 / 170.8 | 3 111 |
| rand | 12 | 0.0->0.5 | 34 975 | 13.0->73.9 | 27 152 | 0.0->7.5 | 12 273 / 416 932 | 0.4->35.1 | 4 135 / 140 379 | 28 763 / 446.9 | 5 441 |
| worst | 4 | 0.5->9.5 | 1 709 | 15.4->90.9 | 480.5 | 1.3->45.9 | 738.2 / 24 830 | 4.4->58.9 | 361.3 / 12 090 | 57.0 / 21.5 | 239.5 |
| worst | 6 | 0.1->6.5 | 3 132 | 13.0->85.2 | 1 773 | 0.4->37.7 | 1 498 / 50 743 | 1.7->60.3 | 885.5 / 29 867 | 240.3 / 34.8 | 624.0 |
| worst | 8 | 0.0->2.3 | 10 984 | 9.5->82.6 | 4 258 | 0.1->13.7 | 5 439 / 184 616 | 0.7->41.9 | 2 876 / 97 473 | 1 239 / 77.9 | 1 388 |
| worst | 10 | 0.0->0.7 | 48 640 | 8.6->78.4 | 7 846 | 0.1->9.3 | 17 075 / 580 222 | 0.6->37.1 | 7 805 / 265 078 | 6 451 / 170.8 | 3 111 |
| worst | 12 | 0.0->0.1 | 110 893 | 4.8->74.5 | 9 166 | 0.0->3.6 | 21 763 / 739 648 | 0.0->25.5 | 8 238 / 279 879 | 28 763 / 446.9 | 5 441 |

**Eredmény (e = 0,2; e = 0,4-nél ugyanez, csak gyengébb):**
- **A tiszta klasszikus EDA (r = 0) nem őrzi meg az IWS előnyét.** Egyenletes indítással p = 12-n a P(opt) 0,0 -> 0,6 % (IWS r = 3: 19,7 %, r = 12: 69,8 %), a TTS99 24 093 (r = 3 IWS: 3 124; sima KM r = 3: 28 763; 1-opt: 5 441). Vagyis r = 0-n a nyereség a sima KM szintjére esik vissza, a P(opt) iterációnkénti növekedésének zöme **a kvantumrétegekből** (ideális szimulációban) jön, nem a klasszikus frissítésből. A rossz indítások (véletlen, legrosszabb) r = 0-n gyakorlatilag nem javulnak (p = 12: 0,0 -> 0,5 / 0,1 %).
- **Az r = 0 + 1-opt ugyanakkor erős klasszikus módszer:** egyenletes indítással p = 12-n 12,9 -> 74,7 % mintánként (az IWS r = 12 69,8 %-ával azonos szint), a legrosszabb indításból is 4,8 -> 74,5 % (az 1-opt kiszedi a csapdából). TTS99 (w-független, mert nincs lövés): p = 4, 6, 8, 10, 12-n 197 / 417 / 1 216 / 3 723 / 7 487 az egyenletes indításnál; ez az 1-opt újraindításokkal (239 / 624 / 1 388 / 3 111 / 5 441) azonos nagyságrend (p <= 8-n kissé jobb, p >= 10-nél rosszabb), tehát az EDA-frissítés a 1-opt újraindításokhoz nem ad érdemi hozzáadott értéket.
- **IWS r = 3 és az r = 0 + 1-opt:** w = 1-nél az IWS r = 3 (egyenletes) 1,5-2,4x kisebb TTS99-et ad az r = 0 + 1-opt-nál (p = 4: 88 vs 197, p = 8: 782 vs 1 216, p = 12: 3 124 vs 7 487), de a lövés csak a kiértékelés árának 2-6-szorosáig éri meg (T7); w = 100-nál az r = 0 + 1-opt 14-22x jobb (p = 12: 7 487 vs 106 222).
- **Válasz a kérdésre:** az egyenletes indítású IWS r = 3-on p >= 8-tól mért előnye a sima KM-hez képest (1,7-10x) **kvantumrétegek nélkül elvész** (r = 0: ~ sima KM szint), tehát nem pusztán a klasszikus iterációból jön. De a *legjobb klasszikus kontroll* (r = 0 + 1-opt) a TTS99-ben w >= ~5-nél minden IWS-változatot megelőz, és az 1-opt újraindításokhoz képest sem rosszabb jelentősen. Az IWS-ben a QAOA-rétegek (a költségfüggvény szerkezetét használó mintavétel) tehát valódi, de csak lövésenként olcsó (w ~ 1-3) kvantumhardverre értelmes hozzáadott értéket adnak; erre nincs alap, és w = 100-nál a klasszikus módszerek nyernek. Az r = 0 minták nem használják a költségfüggvény szerkezetét (fekete doboz), ez egy igazságos, de gyenge klasszikus kontroll; az 1-opt hibrid már használja.

## 6. CZ-költség heavy-hex gyűrűn (`cz.json`, `iws_cz.py`)

Ugyanaz a fordítás, mint a `hullam1/cz_ido`-ban: 12 qubites ring12, FakeKingston célgép, `cz_lib.best_of`, p = 4, 1013-as példány, r = 3, a projekt elrendezése; **4 fordítómag** (a `cz_ido.md` 10-et használt: 393 CZ; a 4 mag legjobbja itt 396).

| Változat | CZ | idő us (méréssel) | sx | rz | 2q-mélység |
|---|---|---|---|---|---|
| projekt (rxx + ryy, W) | 396 | 16,93 | 888 | 541 | 135 |
| IWS, egyenletes P (skálázott) | 396 | 16,93 | 888 | 541 | 135 |
| IWS, torzított P (skálázott) | 396 | 17,06 | 896 | 564 | 135 |
| IWS, torzított P (nem skálázott) | 396 | 17,06 | 895 | 567 | 135 |

- **Az illesztett keverő kétqubites kapuszáma megegyezik a projekt keverőjével:** élenként ugyanaz az U_XY (2 CZ), a Prop. 2 és a skálázás csak Rz/P (virtuális) kaput ad. A torzított W-előkészítés ugyanaz a cry + cx lánc, más szögekkel. A tiszta (teljes összekötöttségű) keverő-szám 72 CZ (3 él x 2 CZ x 4 regiszter x 3 réteg), az útválasztás ezen nem változtat (a gráf ugyanaz).
- A többlet: +23 rz (virtuális, 0 ns), +8 sx (egyenletesnél 0, mert rz(0) kiesik), +0,13 us (+0,8 %). Az sx-többlet a Rz-bázisváltásokból jön.
- **A valódi többletköltség az iterációban van, nem a kapukban:** minden iterációhoz új szögek (q_ij -> f1, f2, W-szögek) és külön futtatás kell (T* = 1-3 egyenletesnél, 4-8 rossz indításnál), feltevés (nem mértem, kötött szögekkel fordítottam): a fordítás paraméterkötéssel egyszer elég. A futásonkénti hálózati/ütemezési többletet nem becsültem.
- Zajos szimulációt és hardvert nem futtattam; a blokkok hűségét nem mértem.

## 7. Korlátok és elhagyott

- Csak m = 2, egy rámpa-család (r = 3, 12 az 1-opt-hoz képest rögzített), a rámpa nincs újrahangolva az IWS-hez (a cikk szabálya, de a TTS-optimum lehet más); M = 25-ös M-pásztázás, T > 8 iteráció és konfidenciaintervallum elhagyva.
- Soros (Trotter) keverő, nem a pontos exponenciális; W_P ezért nem sajátállapot (2. szakasz).
- A melegindítás -> P(0) leképezés és a clamp utáni újranormálás az én választásom.
- A (iv) melegindítás költsége nominálisan 1 (a legrosszabb minimum megtalálása nincs terhelve), az (v)-é 0: mindkettő a QAOA-nak kedvez.
- A 12 qubites példányok N = 81 állapotúak: a kimerítő felsorolás (81) minden más módszert megelőz, az IWS ott csak módszertani próba.
- A CZ-becslés 4 fordítómagon, egy példányon; zajos szimuláció nem futott (a cikk 144 qubites hardveres eredményeit nem reprodukáltam).
- Futási idő: kb. 2 óra szimuláció, 2 folyamat, 1 szál/folyamat, BelowNormal prioritás.

## 8. Opcionális QPU-terv

**Nem indokolt.** 12 qubiten (p = 4) az IWS (0) r = 1, 2, 3 mellett rosszabb a sima KM-nél (T10, T3), és N = 81 miatt a kimerítő felsorolás mindkettőt megelőzi; a rossz melegindítás nem javít a TTS-en. Hardveres iteráció (T* = 2-8 külön futás) zajban csak a kapuszámot ismételné (azonos CZ), új információt nem adna. Ha mégis: 15 példány, r = 1, 2, egyenletes indítás, T = 3 iteráció (45 job x ~20 s), de a szimulációs eredmény ezt nem támogatja.

## 9. Fájlok

`iws_lib.py` (megvalósítás), `iws_checks.py` -> `checks.json`, `iws_run.py` -> `res/*.json` (nyers pályák), `iws_analyze.py` -> `analysis_*.json`, `tables_*.txt`, `iws_report.py` -> `tables_gen.md`, `iws_blocked.py` -> `blocked.json/md` (T11), `iws_eda.py`, `iws_eda_analyze.py` -> `eda_analysis.json`, `eda_tables.md` (5.1), `iws_cz.py` -> `cz.json`, `run*.log`.
