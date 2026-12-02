# Teljes modell: eredménytáblák (tm_analysis.py)

## Döntés (előregisztrált)

| összehasonlítás | Δ | ρ | 95% CI | ítélet | nagyság | minta |
|---|---|---|---|---|---|---|
| D1 T2_3 ↔ L4 | -0,882 | 0,41 | [0,31; 0,56] | KISEBB | lényeges | n=2/2 (részleges: r=1,2) |
| D1 T2_4 ↔ L5 | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat |
| D1 T4_4 ↔ L6 | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat |
| D2 T2_3 ↔ L4/L5 interp. | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat |

**D1 (bináris) kódolási ítélet:** nincs adat  
**D2 (one-hot) ítélet:** nincs adat

## Átlagok méretenként, karonként, mélységenként (teszt példányok)

| méret | kar | r | n | P(opt) | érvényes arány | P(opt|érvényes) |
|---|---|---|---|---|---|---|
| T2_3 | KM (a=c) | 0 | 2 | 0,93 % | 100,00 % | 0,93 % |
| T2_3 | KM (a=c) | 1 | 2 | 4,68 % | 100,00 % | 4,68 % |
| T2_3 | KM (a=c) | 2 | 2 | 7,14 % | 100,00 % | 7,14 % |
| T2_3 | bináris büntetőtagos (d) | 0 | 2 | 0,39 % | 42,19 % | 0,93 % |
| T2_3 | bináris büntetőtagos (d) | 1 | 2 | 4,54 % | 83,67 % | 5,42 % |
| T2_3 | bináris büntetőtagos (d) | 2 | 2 | 8,17 % | 86,55 % | 9,42 % |
| T2_3 | one-hot büntetőtagos (b) | 0 | 2 | 0,01 % | 1,32 % | 0,93 % |
| T2_3 | one-hot büntetőtagos (b) | 1 | 2 | 0,44 % | 39,97 % | 1,10 % |
| T2_3 | one-hot büntetőtagos (b) | 2 | 2 | 0,64 % | 59,03 % | 1,08 % |
| L4 | KM (a=c) | 0 | 2 | 1,23 % | 100,00 % | 1,23 % |
| L4 | KM (a=c) | 1 | 2 | 6,90 % | 100,00 % | 6,90 % |
| L4 | KM (a=c) | 2 | 2 | 8,90 % | 100,00 % | 8,90 % |
| L4 | bináris büntetőtagos (d) | 0 | 2 | 0,39 % | 31,64 % | 1,23 % |
| L4 | bináris büntetőtagos (d) | 1 | 2 | 3,03 % | 43,84 % | 7,30 % |
| L4 | bináris büntetőtagos (d) | 2 | 2 | 3,88 % | 71,38 % | 5,57 % |
| L4 | one-hot büntetőtagos (b) | 0 | 2 | 0,02 % | 1,98 % | 1,23 % |
| L4 | one-hot büntetőtagos (b) | 1 | 2 | 0,39 % | 25,43 % | 1,52 % |
| L4 | one-hot büntetőtagos (b) | 2 | 2 | 0,84 % | 61,95 % | 1,35 % |

## S4: mélységenkénti ℓ̄ és Δ_r (D1, D2)

| összehasonlítás | r | ℓ̄_T | ℓ̄_L | Δ_r | 95% CI |
|---|---|---|---|---|---|
| T2_3_vs_L4 | 1 | 0,025 | 0,814 | -0,789 | [-1,086; -0,492] |
| T2_3_vs_L4 | 2 | -0,146 | 0,830 | -0,976 | [-1,293; -0,659] |
| T2_4_vs_L5 | nincs adat |  |  |  |  |
| T4_4_vs_L6 | nincs adat |  |  |  |  |
| D2 T2_3 ↔ interp | nincs adat |  |  |  |  |

## S1: kombinatorikusan normált (ℓ* = ℓ − ln(2^q/n_feas))

| összehasonlítás | Δ* | ρ* | 95% CI | ítélet | nagyság | minta | eltolás |
|---|---|---|---|---|---|---|---|
| D1 T2_3 ↔ L4 | -0,595 | 0,55 | [0,41; 0,75] | KISEBB | lényeges | n=2/2 (részleges: r=1,2) | eltolás T/L: 0,863 / 1,151 |
| D2 | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat |  |

Kódolási ítélet (D1, normált): nincs adat

## S2: átlagos P(opt) aránya (R(r) = átlag P_KM / átlag P_pen)

| összehasonlítás | Δ_átl | ρ_átl | 95% CI | ítélet | nagyság | minta |
|---|---|---|---|---|---|---|
| D1 T2_3 ↔ L4 | -0,878 | 0,42 | [0,31; 0,56] | KISEBB | lényeges | n=2/2 (részleges: r=1,2) |
| D2 | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat | nincs adat |

R(r) méretenként (r=0: kombinatorikus 2^q/n_feas):

| méret | kódolás | r | R(r) |
|---|---|---|---|
| T2_3 | bin | 0 | 2,37 |
| T2_3 | bin | 1 | 1,03 |
| T2_3 | bin | 2 | 0,87 |
| T2_3 | oh | 0 | 75,85 |
| T2_3 | oh | 1 | 10,67 |
| T2_3 | oh | 2 | 11,17 |
| L4 | bin | 0 | 3,16 |
| L4 | bin | 1 | 2,28 |
| L4 | bin | 2 | 2,29 |
| L4 | oh | 0 | 50,57 |
| L4 | oh | 1 | 17,90 |
| L4 | oh | 2 | 10,62 |

## S3: utószűrt P(opt|érvényes) arány, érvényes arány

| méret / kódolás | r | P_KM(opt|ér.) | P_pen(opt|ér.) | hányados | érvényes arány (pen) | n |
|---|---|---|---|---|---|---|
| T2_3 / bin | 1 | 4,68 % | 5,42 % | 0,86 | 83,67 % | 2 |
| T2_3 / bin | 2 | 7,14 % | 9,42 % | 0,76 | 86,55 % | 2 |
| L4 / bin | 1 | 6,90 % | 7,30 % | 0,95 | 43,84 % | 2 |
| L4 / bin | 2 | 8,90 % | 5,57 % | 1,60 | 71,38 % | 2 |
| T2_3 / oh | 1 | 4,68 % | 1,10 % | 4,26 | 39,97 % | 2 |
| T2_3 / oh | 2 | 7,14 % | 1,08 % | 6,60 | 59,03 % | 2 |
| L4 / oh | 1 | 6,90 % | 1,52 % | 4,55 | 25,43 % | 2 |
| L4 / oh | 2 | 8,90 % | 1,35 % | 6,58 | 61,95 % | 2 |

## S4: választott λ és rámpa (kiválasztó példányok)

| kar | méret r | λ (f / f1,f2) | Δγ | Δβ | belső | él-jelzők |
|---|---|---|---|---|---|---|
| KM | L4 r=1 | – | 1,730 | 0,285 | igen | – |
| KM | L4 r=2 | – | 1,720 | 0,240 | igen | – |
| KM | T2_3 r=1 | – | 1,550 | 0,255 | igen | – |
| KM | T2_3 r=2 | – | 1,890 | 0,225 | igen | – |
| (d) bináris | L4 r=1 | 0.5gmax | 0,800 | 0,780 | igen | – |
| (d) bináris | L4 r=2 | 0.75gmax | 1,020 | 0,690 | igen | – |
| (d) bináris | T2_3 r=1 | 0.75gmax | 0,960 | 0,890 | igen | – |
| (d) bináris | T2_3 r=2 | 0.75gmax | 1,240 | 0,740 | igen | – |
| (b) one-hot | L4 r=1 | f1=None, f2=1.5 | 0,760 | 0,815 | igen | – |
| (b) one-hot | L4 r=2 | f1=None, f2=4.0 | 1,110 | 0,540 | igen | edge_f2 |
| (b) one-hot | T2_3 r=1 | f1=4.0, f2=2.0 | 1,350 | 0,785 | igen | edge_f1 |
| (b) one-hot | T2_3 r=2 | f1=4.0, f2=4.0 | 1,150 | 0,570 | igen | edge_f1,edge_f2 |
| (b) 16q | T2_3 r=1 | f1=4.0, f2=2.0 | 1,350 | 0,785 | igen | – |
| (b) 16q | T2_3 r=2 | f1=4.0, f2=4.0 | 1,150 | 0,570 | igen | – |
| (b) 20q | T2_3 r=1 | f1=4.0, f2=2.0 | 1,350 | 0,785 | igen | – |
| (b) 20q | T2_3 r=2 | f1=4.0, f2=4.0 | 1,150 | 0,570 | igen | – |

## S5: levetkőztetett példányok (ℓ_T − ℓ_D, r-átlag, páros bootstrap)

| derived méret | kódolás | n | átl. ℓ_T−ℓ_D | 95% CI | e^diff | megjegyzés |
|---|---|---|---|---|---|---|
| T2_3_der | bináris | 2 | -0,949 | [-1,019; -0,879] | 0,39 | a teljes modell ℓ-je kisebb (rosszabb KM-előny), mint a levetkőztetetté |
| T2_3_der | one-hot | 2 | 0,401 | [0,390; 0,412] | 1,49 | a teljes modell ℓ-je nagyobb |

## S6: one-hot 16q / 20q (leíró, ítélet nélkül) az L4, L5 mellett

| forrás / méret | r | ℓ̄(r) | R(r) | érvényes arány |
|---|---|---|---|---|
| penoh16 / T2_3 | 1 | 2,359 | 10,67 | 39,97 % |
| penoh16 / T2_3 | 2 | 2,395 | 11,17 | 59,03 % |
| penoh20 / T2_3 | 1 | 2,359 | 10,67 | 39,97 % |
| penoh20 / T2_3 | 2 | 2,395 | 11,17 | 59,03 % |
| ref / L4 | 1 | 2,875 | 17,90 | 25,43 % |
| ref / L4 | 2 | 2,355 | 10,62 | 61,95 % |

## Klasszikus mérce (teszt példányok átlaga)

| méret | n | egyenletes érv. P | mohó opt. | mohó+1-opt opt. | 1-opt véletlen kezdésből | SA találat/újraind. | KM r=6 | bin pen r=6 | one-hot pen r=6 | legjobb QAOA r=6 |
|---|---|---|---|---|---|---|---|---|---|---|
| T2_3 | 2 | 0,93 % | 0,00 % | 100,00 % | 44,44 % | 100,00 % | – | – | – | – |
| L4 | 2 | 1,23 % | 0,00 % | 0,00 % | 37,65 % | 100,00 % | – | – | – | – |

## V6: L4 one-hot, c2f-ext vs teljes rács (csak közlés)

| méret r | rács | f1 | f2 | Δγ | Δβ | e_rel | kiv. P(opt) | teszt P(opt) |
|---|---|---|---|---|---|---|---|---|
| L4 r=1 | c2f | None | 1.5 | 0,760 | 0,815 | 2,2192 | 0,40 % | 0,39 % |
| L4 r=1 | full | None | 1.5 | 0,760 | 0,810 | 2,2192 | 0,40 % | 0,39 % |
| L4 r=2 | c2f | None | 4.0 | 1,110 | 0,540 | 2,1937 | 0,84 % | 0,84 % |
| L4 r=2 | full | None | 4.0 | 1,120 | 0,540 | 2,1947 | 0,84 % | 0,84 % |

## Zajos M1 (terv 8.)

nincs adat


_Megjegyzés: ℓ-számításnál a P < 1e-12 értékek 1e-12-re vágva (vágott értékek száma: 0)._
