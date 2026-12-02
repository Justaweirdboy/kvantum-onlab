# Közös mérőszámkeret és alapvonal-létra a D2D-QAOA eredményekre

Keletkezett: 2026-11-25. Gépidő nem kellett hozzá: minden szám a már lefutott hét kingstoni futás nyers `counts`-ából és klasszikus számításból jön. A szkriptek a `hullam1/merokeret/` mappában vannak (`mk_*.py`), a közbenső adatok az `adatok/` alatt, a teljes számszerű kimenet a `merokeret.json`-ban. Minden véletlen lépés rögzített magú (mag: 20261126).

## 1. Definíciók

Feladat: D2D-csatornakiosztás, 12 qubit, 4 one-hot regiszter, 81 érvényes kiosztás; a 12 qubites példányok optimuma egyedi és nem utasít el (ellenőrizve, 30/30 példányon). A 15 qubites példányok (J3_q15, 5 db) külön sorokban szerepelnek: ott 243 érvényes állapot van és az optimum nem egyedi (1, 2, 4), egy részükön elutasít.

- **P(érvényes)** = érvényes lövések / összes lövés (minden regiszterben pontosan egy 1-es).
- **P(opt | érvényes)** = optimális lövések / érvényes lövések (az utószűrt mérőszám).
- **p_lövés** = optimális lövések / összes lövés. Mivel az optimum érvényes, p_lövés = P(érvényes)·P(opt | érvényes). **Ez a hasznosság mértéke**, mert az elutasított mintát nem kell ingyen kidobni.
- **Wilson**: 95%-os Wilson-intervallum a *lövések összevont számán* (a lövéseket függetlennek véve; ez nem veszi figyelembe a példányok közti szórást, ezért szűk).
- **Klaszteres bootstrap**: 4000 újramintavétel; a klaszter a példány. Ahol több job van (csoportsorok), kétszintű: job, azon belül példány. 95%-os percentilis-intervallum. 5 példányon vagy 2 jobon az intervallum durva.
- **TTS₉₉** = t_lövés · ln(0,01) / ln(1 − p_lövés). p = 0 esetén ∞; ilyenkor a Wilson-felső határból számolt érték alsó korlát. A TTS a p-ben nemlineáris, ezért a **példányok átlag-p-jéből** számolom, mellette a példányonkénti medián és legrosszabb értéket is megadom.
- **t_lövés** = a futás elszámolt QPU-ideje / a futás összes lövése (minden áramkör, a SPAM-, w_delay- és w_idle-áramkörök is; az összes job). Ez a **QPU elszámolt ideje** (`qpu_charge_time_seconds`), **nem falióra-idő**. A futásokon belül minden áramkör ugyanazt az átlagos t_lövést kapja; a mélyebb áramkör valójában többe kerül, ezért a mély konfigurációk TTS-e alulbecsült, a sekélyeké felülbecsült (a jobok saját t_lövése 0,29–0,39 ms (a rövid jobokban a job fix költsége nagyobb arányú) között van).
- **Érvényes TTS** = (t_lövés / P(érvényes)) · ln(0,01) / ln(1 − P(opt | érvényes)), vagyis az érvényes mintákra számolt TTS, visszaváltva lövésre. Mivel minden optimális minta érvényes, a „legalább egy érvényes optimális minta” valószínűsége lövésenként pontosan p_lövés, így a két TTS elsőrendben megegyezik; a különbség csak annyi, hogy az érvényes TTS a (1−P(opt|érv.)) hatványát használja. Külön harmadik jelentést nem vezettem be.

### Elszámolt QPU-idő és t_lövés futásonként

| Futás | Jobok | Áramkörök | Lövések összesen | QPU elszámolt idő | t_lövés | Megjegyzés |
|---|---|---|---|---|---|---|
| 1 | 2 | 60 | 122 880 | 42 s | 0,342 ms | két job: DD be / DD ki, twirling igen; az 1. job `job_usage_s` mezője 0 (a letöltés a befejezés előtt történt), a 42 s a megadott összeg (21+21) |
| 2 | 2 | 60 | 122 880 | 42 s | 0,342 ms | az 1. futás megismétlése |
| 3 | 7 | 164 | 380 928 | 131 s | 0,344 ms | 7 job; J2_notwirl twirling nélkül |
| 4 | 2 | 67 | 137 216 | 42 s | 0,306 ms | J4_notwirl12 mélységsor, J4_ref12 twirllel |
| 5 | 1 | 47 | 96 256 | 30 s | 0,312 ms | twirling nélkül, r=3,6,8 |
| 6 | 1 | 37 | 75 776 | 23 s | 0,304 ms | twirling nélkül, 15 példány; forrás: `usage_query.json` (23 s) |
| 7 | 1 | 67 | 137 216 | 40 s | 0,292 ms | twirling nélkül, erős büntetőtagos; a 40 s a result JSON `job_usage_s` mezője (a fetch-naplóban nem szerepel) |

## 2. Egységes összesítő tábla

### 2.1 Hardver (ibm_kingston), minden QAOA-áramkör

Beállítás: `tw` = twirling be (`tw-` ki), `DD-` = nincs dinamikus szétcsatolás, `DD:XpXm` = DD be. N = példányok száma a cellában (1 áramkör/példány, 2048 lövés; J3_q15: 4096, 15 qubit). A TTS-oszlopok a QPU elszámolt idejére vonatkoznak. Szimulált oszlop: zajmentes pontos p_lövés ugyanezekre a példányokra.

| Fut | Job | Beáll. | Konfig | r | N | P(érv.) % [Wilson] | P(opt\|érv.) % [Wilson] | p_lövés % [Wilson] | p_lövés % bootstrap | TTS₉₉ lövés [bootstrap] | TTS₉₉ QPU | Érv. TTS lövés | ideális p_lövés % |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | job_DD_be | tw DD:XpXm | cp_seq | 3 | 5 | 23,84 [23,02–24,67] | 10,45 [9,29–11,72] | 2,490 [2,206–2,810] | 1,992–2,930 | 183 [155–229] | 62,4 ms | 175 | 16,089 |
| 1 | job_DD_be | tw DD:XpXm | cp_seq | 4 | 5 | 15,93 [15,23–16,65] | 10,85 [9,43–12,45] | 1,729 [1,494–2,000] | 1,553–1,934 | 264 [236–294] | 90,3 ms | 252 | 19,452 |
| 1 | job_DD_be | tw DD:XpXm | gamma0_cp_seq | 1 | 5 | 56,78 [55,82–57,73] | 1,98 [1,65–2,37] | 1,123 [0,936–1,346] | 0,869–1,455 | 408 [314–528] | 139,4 ms | 406 | 1,697 |
| 1 | job_DD_be | tw DD:XpXm | pen | 6 | 5 | 13,44 [12,79–14,11] | 2,98 [2,20–4,02] | 0,400 [0,295–0,543] | 0,342–0,439 | 1 148 [1 046–1 345] | 392,3 ms | 1 133 | 4,765 |
| 1 | job_DD_be | tw DD:XpXm | w_only | 0 | 5 | 70,60 [69,71–71,47] | 1,30 [1,06–1,59] | 0,918 [0,751–1,122] | 0,762–1,064 | 499 [430–602] | 170,7 ms | 498 | 1,235 |
| 1 | job_DD_be | tw DD:XpXm | wrong_cp_seq | 3 | 5 | 25,31 [24,48–26,16] | 0,12 [0,04–0,34] | 0,029 [0,010–0,086] | 0,010–0,049 | 15 717 [9 429–47 155] | 5,37 s | 15 710 | 0,068 |
| 1 | job_DD_ki | tw DD- | cp_seq | 3 | 5 | 26,41 [25,56–27,27] | 11,09 [9,97–12,33] | 2,930 [2,620–3,274] | 2,676–3,271 | 155 [138–170] | 52,9 ms | 148 | 16,089 |
| 1 | job_DD_ki | tw DD- | cp_seq | 4 | 5 | 19,29 [18,53–20,06] | 11,70 [10,35–13,19] | 2,256 [1,986–2,562] | 1,895–2,617 | 202 [174–241] | 69,0 ms | 192 | 19,452 |
| 1 | job_DD_ki | tw DD- | gamma0_cp_seq | 1 | 5 | 61,53 [60,59–62,47] | 2,05 [1,73–2,43] | 1,260 [1,061–1,495] | 1,035–1,406 | 363 [325–443] | 124,2 ms | 362 | 1,697 |
| 1 | job_DD_ki | tw DD- | pen | 6 | 5 | 15,69 [15,00–16,41] | 3,42 [2,64–4,43] | 0,537 [0,413–0,698] | 0,400–0,654 | 855 [702–1 148] | 292,3 ms | 843 | 4,765 |
| 1 | job_DD_ki | tw DD- | w_only | 0 | 5 | 71,78 [70,90–72,64] | 1,39 [1,14–1,68] | 0,996 [0,821–1,208] | 0,742–1,260 | 460 [363–618] | 157,2 ms | 459 | 1,235 |
| 1 | job_DD_ki | tw DD- | wrong_cp_seq | 3 | 5 | 26,75 [25,90–27,61] | 0,00 [0,00–0,14] | 0,000 [0,000–0,038] | 0,000–0,000 | ∞ [∞–∞] (alsó korl.: 12 278) | ∞ | ∞ | 0,068 |
| 2 | job_DD_be | tw DD:XpXm | cp_seq | 3 | 5 | 27,16 [26,31–28,03] | 11,87 [10,72–13,12] | 3,223 [2,898–3,583] | 2,676–3,857 | 141 [117–170] | 48,1 ms | 134 | 16,089 |
| 2 | job_DD_be | tw DD:XpXm | cp_seq | 4 | 5 | 19,40 [18,65–20,18] | 11,42 [10,10–12,90] | 2,217 [1,949–2,520] | 1,699–2,734 | 205 [166–269] | 70,2 ms | 196 | 19,452 |
| 2 | job_DD_be | tw DD:XpXm | gamma0_cp_seq | 1 | 5 | 62,69 [61,74–63,62] | 1,57 [1,30–1,91] | 0,986 [0,812–1,197] | 0,742–1,260 | 465 [363–618] | 158,8 ms | 463 | 1,697 |
| 2 | job_DD_be | tw DD:XpXm | pen | 6 | 5 | 14,79 [14,11–15,49] | 3,24 [2,46–4,25] | 0,479 [0,362–0,632] | 0,332–0,635 | 960 [723–1 385] | 328,2 ms | 947 | 4,765 |
| 2 | job_DD_be | tw DD:XpXm | w_only | 0 | 5 | 75,13 [74,28–75,95] | 1,43 [1,19–1,72] | 1,074 [0,892–1,293] | 0,986–1,182 | 426 [387–465] | 145,7 ms | 426 | 1,235 |
| 2 | job_DD_be | tw DD:XpXm | wrong_cp_seq | 3 | 5 | 28,37 [27,50–29,25] | 0,07 [0,02–0,25] | 0,020 [0,005–0,071] | 0,000–0,039 | 23 576 [11 787–∞] | 8,06 s | 23 570 | 0,068 |
| 2 | job_DD_ki | tw DD- | cp_seq | 3 | 5 | 31,28 [30,39–32,18] | 12,77 [11,66–13,97] | 3,994 [3,632–4,391] | 3,232–4,521 | 113 [100–140] | 38,6 ms | 108 | 16,089 |
| 2 | job_DD_ki | tw DD- | cp_seq | 4 | 5 | 22,38 [21,59–23,20] | 15,14 [13,73–16,67] | 3,389 [3,055–3,757] | 2,881–3,984 | 134 [113–158] | 45,7 ms | 125 | 19,452 |
| 2 | job_DD_ki | tw DD- | gamma0_cp_seq | 1 | 5 | 68,07 [67,16–68,96] | 1,81 [1,52–2,15] | 1,230 [1,034–1,463] | 0,967–1,484 | 372 [308–474] | 127,1 ms | 371 | 1,697 |
| 2 | job_DD_ki | tw DD- | pen | 6 | 5 | 17,76 [17,04–18,52] | 3,63 [2,86–4,59] | 0,645 [0,507–0,819] | 0,420–0,908 | 712 [505–1 094] | 243,4 ms | 701 | 4,765 |
| 2 | job_DD_ki | tw DD- | w_only | 0 | 5 | 76,24 [75,41–77,05] | 1,29 [1,07–1,57] | 0,986 [0,812–1,197] | 0,918–1,064 | 465 [430–499] | 158,8 ms | 464 | 1,235 |
| 2 | job_DD_ki | tw DD- | wrong_cp_seq | 3 | 5 | 32,89 [31,99–33,81] | 0,09 [0,03–0,26] | 0,029 [0,010–0,086] | 0,000–0,068 | 15 717 [6 734–∞] | 5,37 s | 15 712 | 0,068 |
| 3 | J1_main12 | tw DD- | cp_seq | 1 | 5 | 48,58 [47,62–49,55] | 7,58 [6,87–8,35] | 3,682 [3,334–4,064] | 2,754–4,600 | 123 [98–165] | 42,2 ms | 120 | 8,509 |
| 3 | J1_main12 | tw DD- | cp_seq | 2 | 5 | 36,10 [35,18–37,04] | 9,47 [8,57–10,45] | 3,418 [3,083–3,788] | 2,822–3,926 | 132 [115–161] | 45,5 ms | 128 | 11,622 |
| 3 | J1_main12 | tw DD- | cp_seq | 3 | 5 | 26,60 [25,75–27,47] | 11,53 [10,38–12,78] | 3,066 [2,750–3,418] | 2,676–3,457 | 148 [131–170] | 50,9 ms | 141 | 16,089 |
| 3 | J1_main12 | tw DD- | cp_seq | 4 | 5 | 17,69 [16,96–18,44] | 11,76 [10,36–13,33] | 2,080 [1,821–2,375] | 1,650–2,559 | 219 [178–277] | 75,3 ms | 208 | 19,452 |
| 3 | J1_main12 | tw DD- | cp_seq | 6 | 5 | 10,27 [9,70–10,88] | 12,64 [10,77–14,79] | 1,299 [1,097–1,537] | 1,045–1,484 | 352 [308–438] | 121,1 ms | 332 | 24,817 |
| 3 | J1_main12 | tw DD- | gamma0_cp_seq | 1 | 5 | 65,40 [64,47–66,32] | 1,81 [1,51–2,15] | 1,182 [0,990–1,410] | 1,025–1,357 | 387 [337–447] | 133,2 ms | 386 | 1,697 |
| 3 | J1_main12 | tw DD- | pen | 3 | 5 | 19,45 [18,70–20,23] | 1,71 [1,22–2,38] | 0,332 [0,238–0,464] | 0,205–0,498 | 1 385 [922–2 243] | 476,2 ms | 1 375 | 1,140 |
| 3 | J1_main12 | tw DD- | pen | 6 | 5 | 15,17 [14,48–15,87] | 3,35 [2,56–4,36] | 0,508 [0,387–0,665] | 0,449–0,557 | 905 [825–1 023] | 311,1 ms | 892 | 4,765 |
| 3 | J1_main12 | tw DD- | w_only | 0 | 5 | 73,74 [72,88–74,58] | 1,09 [0,88–1,35] | 0,801 [0,646–0,993] | 0,684–0,938 | 573 [489–671] | 197,0 ms | 572 | 1,235 |
| 3 | J1_main12 | tw DD- | wrong_cp_seq | 3 | 5 | 26,28 [25,44–27,14] | 0,07 [0,02–0,27] | 0,020 [0,005–0,071] | 0,000–0,039 | 23 576 [11 787–∞] | 8,11 s | 23 570 | 0,068 |
| 3 | J2_A1 | tw DD- | cp_seq | 3 | 5 | 26,37 [25,52–27,23] | 12,15 [10,97–13,43] | 3,203 [2,879–3,562] | 2,607–3,848 | 141 [117–174] | 48,6 ms | 135 | 16,089 |
| 3 | J2_A1 | tw DD- | gamma0_cp_seq | 1 | 5 | 65,08 [64,15–66,00] | 1,52 [1,25–1,84] | 0,986 [0,812–1,197] | 0,771–1,211 | 465 [378–595] | 159,8 ms | 463 | 1,697 |
| 3 | J2_A1 | tw DD- | w_only | 0 | 5 | 74,45 [73,60–75,29] | 1,00 [0,80–1,25] | 0,742 [0,593–0,928] | 0,654–0,830 | 618 [552–702] | 212,6 ms | 617 | 1,235 |
| 3 | J2_A2 | tw DD- | cp_seq | 3 | 5 | 26,55 [25,71–27,42] | 11,66 [10,51–12,92] | 3,096 [2,777–3,449] | 2,588–3,545 | 146 [128–176] | 50,4 ms | 140 | 16,089 |
| 3 | J2_A2 | tw DD- | gamma0_cp_seq | 1 | 5 | 65,19 [64,26–66,10] | 1,72 [1,44–2,06] | 1,123 [0,936–1,346] | 1,006–1,240 | 408 [369–456] | 140,2 ms | 407 | 1,697 |
| 3 | J2_A2 | tw DD- | w_only | 0 | 5 | 74,27 [73,41–75,11] | 1,29 [1,06–1,57] | 0,957 [0,786–1,165] | 0,859–1,055 | 479 [434–534] | 164,7 ms | 478 | 1,235 |
| 3 | J2_notwirl | tw- DD- | cp_seq | 3 | 5 | 37,62 [36,68–38,56] | 13,76 [12,71–14,88] | 5,176 [4,763–5,622] | 4,678–5,684 | 87 [79–96] | 29,8 ms | 83 | 16,089 |
| 3 | J2_notwirl | tw- DD- | gamma0_cp_seq | 1 | 5 | 72,30 [71,43–73,16] | 1,47 [1,22–1,77] | 1,064 [0,883–1,282] | 0,879–1,289 | 430 [355–522] | 148,0 ms | 429 | 1,697 |
| 3 | J2_notwirl | tw- DD- | w_only | 0 | 5 | 77,15 [76,33–77,95] | 1,23 [1,01–1,50] | 0,947 [0,777–1,154] | 0,840–1,074 | 484 [426–546] | 166,4 ms | 483 | 1,235 |
| 3 | J2_xpxm | tw DD:XpXm | cp_seq | 3 | 5 | 23,11 [22,30–23,93] | 10,95 [9,75–12,27] | 2,529 [2,243–2,852] | 2,178–2,939 | 180 [154–209] | 61,8 ms | 172 | 16,089 |
| 3 | J2_xpxm | tw DD:XpXm | gamma0_cp_seq | 1 | 5 | 58,47 [57,51–59,42] | 1,72 [1,42–2,08] | 1,006 [0,830–1,218] | 0,859–1,123 | 456 [408–534] | 156,7 ms | 454 | 1,697 |
| 3 | J2_xpxm | tw DD:XpXm | w_only | 0 | 5 | 73,96 [73,10–74,80] | 1,28 [1,05–1,56] | 0,947 [0,777–1,154] | 0,674–1,172 | 484 [391–681] | 166,4 ms | 483 | 1,235 |
| 3 | J2_xy4 | tw DD:XY4 | cp_seq | 3 | 5 | 27,12 [26,27–27,99] | 10,77 [9,67–11,97] | 2,920 [2,611–3,264] | 2,529–3,242 | 155 [140–180] | 53,4 ms | 149 | 16,089 |
| 3 | J2_xy4 | tw DD:XY4 | gamma0_cp_seq | 1 | 5 | 64,75 [63,82–65,67] | 1,76 [1,47–2,11] | 1,143 [0,954–1,368] | 1,035–1,279 | 401 [358–443] | 137,8 ms | 399 | 1,697 |
| 3 | J2_xy4 | tw DD:XY4 | w_only | 0 | 5 | 73,96 [73,10–74,80] | 1,14 [0,92–1,40] | 0,840 [0,681–1,036] | 0,654–1,016 | 546 [451–702] | 187,8 ms | 545 | 1,235 |
| 3 | J3_q15 (15q) | tw DD- | cp_seq | 2 | 5 | 13,96 [13,49–14,44] | 5,46 [4,68–6,35] | 0,762 [0,652–0,890] | 0,376–1,147 | 602 [399–1 223] | 207,1 ms | 588 | 7,355 |
| 3 | J3_q15 (15q) | tw DD- | cp_seq | 3 | 5 | 6,45 [6,12–6,79] | 5,15 [4,08–6,47] | 0,332 [0,262–0,421] | 0,132–0,532 | 1 385 [863–3 491] | 476,2 ms | 1 351 | 10,748 |
| 3 | J3_q15 (15q) | tw DD- | w_only | 0 | 5 | 69,45 [68,82–70,08] | 0,75 [0,62–0,90] | 0,518 [0,428–0,626] | 0,229–0,815 | 887 [562–2 004] | 305,2 ms | 886 | 0,823 |
| 3 | J3_q15 (15q) | tw DD- | wrong_cp_seq | 3 | 5 | 6,66 [6,33–7,01] | 0,29 [0,11–0,75] | 0,020 [0,008–0,050] | 0,005–0,034 | 23 576 [13 471–94 312] | 8,11 s | 23 544 | 0,009 |
| 4 | J4_notwirl12 | tw- DD- | cp_seq | 1 | 5 | 59,19 [58,23–60,14] | 7,34 [6,71–8,03] | 4,346 [3,968–4,758] | 3,242–5,332 | 104 [84–140] | 31,7 ms | 102 | 8,509 |
| 4 | J4_notwirl12 | tw- DD- | cp_seq | 2 | 5 | 45,46 [44,50–46,42] | 10,14 [9,31–11,04] | 4,609 [4,220–5,033] | 4,102–5,078 | 98 [88–110] | 29,9 ms | 95 | 11,622 |
| 4 | J4_notwirl12 | tw- DD- | cp_seq | 3 | 5 | 37,88 [36,95–38,82] | 12,76 [11,75–13,85] | 4,834 [4,435–5,267] | 4,092–5,576 | 93 [80–110] | 28,4 ms | 89 | 16,089 |
| 4 | J4_notwirl12 | tw- DD- | cp_seq | 4 | 5 | 27,26 [26,40–28,13] | 15,30 [14,01–16,68] | 4,170 [3,800–4,575] | 3,389–4,854 | 108 [93–134] | 33,1 ms | 102 | 19,452 |
| 4 | J4_notwirl12 | tw- DD- | cp_seq | 6 | 5 | 18,35 [17,61–19,11] | 16,18 [14,58–17,91] | 2,969 [2,657–3,316] | 2,363–3,623 | 153 [125–193] | 46,8 ms | 142 | 24,817 |
| 4 | J4_notwirl12 | tw- DD- | gamma0_cp_seq | 1 | 5 | 72,32 [71,45–73,18] | 1,73 [1,46–2,05] | 1,250 [1,052–1,484] | 1,113–1,484 | 366 [308–411] | 112,1 ms | 365 | 1,697 |
| 4 | J4_notwirl12 | tw- DD- | pen | 3 | 5 | 31,38 [30,49–32,28] | 1,74 [1,34–2,26] | 0,547 [0,421–0,709] | 0,459–0,645 | 840 [712–1 001] | 257,0 ms | 835 | 1,140 |
| 4 | J4_notwirl12 | tw- DD- | pen | 6 | 5 | 24,77 [23,94–25,61] | 4,42 [3,68–5,29] | 1,094 [0,910–1,314] | 0,869–1,318 | 419 [347–528] | 128,2 ms | 412 | 4,765 |
| 4 | J4_notwirl12 | tw- DD- | w_only | 0 | 5 | 77,94 [77,13–78,73] | 1,39 [1,16–1,67] | 1,084 [0,901–1,304] | 0,801–1,338 | 423 [342–573] | 129,3 ms | 422 | 1,235 |
| 4 | J4_notwirl12 | tw- DD- | wrong_cp_seq | 3 | 5 | 39,78 [38,83–40,73] | 0,12 [0,05–0,29] | 0,049 [0,021–0,114] | 0,010–0,088 | 9 429 [5 237–47 155] | 2,89 s | 9 426 | 0,068 |
| 4 | J4_ref12 | tw DD- | cp_seq | 3 | 5 | 27,15 [26,30–28,02] | 12,52 [11,34–13,80] | 3,398 [3,065–3,767] | 2,832–3,965 | 133 [114–160] | 40,8 ms | 127 | 16,089 |
| 4 | J4_ref12 | tw DD- | w_only | 0 | 5 | 75,95 [75,11–76,77] | 1,22 [1,00–1,49] | 0,928 [0,760–1,133] | 0,840–1,016 | 494 [451–546] | 151,2 ms | 493 | 1,235 |
| 5 | J5_m3test | tw- DD- | cp_seq | 3 | 5 | 38,62 [37,68–39,57] | 13,50 [12,47–14,60] | 5,215 [4,801–5,662] | 4,951–5,605 | 86 [80–91] | 26,8 ms | 82 | 16,089 |
| 5 | J5_m3test | tw- DD- | cp_seq | 6 | 5 | 19,50 [18,75–20,28] | 18,78 [17,13–20,55] | 3,662 [3,315–4,044] | 2,754–4,648 | 123 [97–165] | 38,5 ms | 114 | 24,817 |
| 5 | J5_m3test | tw- DD- | cp_seq | 8 | 5 | 11,98 [11,37–12,63] | 11,90 [10,21–13,83] | 1,426 [1,214–1,674] | 0,967–1,885 | 321 [242–474] | 99,9 ms | 303 | 29,293 |
| 5 | J5_m3test | tw- DD- | cp_seq_stretch2 | 3 | 5 | 17,37 [16,65–18,12] | 8,60 [7,39–9,99] | 1,494 [1,277–1,748] | 1,182–1,797 | 306 [254–387] | 95,3 ms | 295 | 16,089 |
| 5 | J5_m3test | tw- DD- | cp_seq_stretch3 | 3 | 5 | 7,68 [7,18–8,21] | 3,05 [2,06–4,50] | 0,234 [0,158–0,349] | 0,127–0,391 | 1 963 [1 177–3 625] | 611,7 ms | 1 935 | 16,089 |
| 5 | J5_m3test | tw- DD- | w_only | 0 | 5 | 77,35 [76,53–78,15] | 0,98 [0,79–1,23] | 0,762 [0,611–0,950] | 0,615–0,889 | 602 [516–746] | 187,7 ms | 602 | 1,235 |
| 6 | J6_newinst12 | tw- DD- | cp_seq | 3 | 15 | 37,81 [37,27–38,35] | 13,74 [13,13–14,38] | 5,195 [4,953–5,449] | 4,632–5,768 | 86 [78–97] | 26,2 ms | 82 | 15,660 |
| 6 | J6_newinst12 | tw- DD- | pen | 3 | 15 | 32,83 [32,30–33,35] | 2,02 [1,77–2,32] | 0,664 [0,579–0,761] | 0,560–0,771 | 691 [595–820] | 209,8 ms | 686 | 1,172 |
| 6 | J6_newinst12 | tw- DD- | w_only | 0 | 2 | 77,12 [75,81–78,38] | 1,61 [1,23–2,12] | 1,245 [0,948–1,633] | 1,172–1,318 | 368 [347–391] | 111,6 ms | 367 | 1,235 |
| 7 | J7_pen_lam12 | tw- DD- | cp_seq | 3 | 16 | 36,46 [35,94–36,98] | 11,24 [10,69–11,82] | 4,099 [3,889–4,319] | 3,568–4,627 | 110 [97–127] | 32,1 ms | 106 | 13,703 |
| 7 | J7_pen_lam12 | tw- DD- | pen | 3 | 1 | 31,15 [29,18–33,19] | 1,10 [0,53–2,25] | 0,342 [0,166–0,704] | 0,342–0,342 | 1 345 [1 345–1 345] | 392,1 ms | 1 340 | 1,285 |
| 7 | J7_pen_lam12 | tw- DD- | pen_lam0.5gmax | 3 | 15 | 9,76 [9,44–10,10] | 8,27 [7,34–9,31] | 0,807 [0,713–0,914] | 0,573–1,038 | 568 [441–802] | 165,6 ms | 547 | 0,921 |
| 7 | J7_pen_lam12 | tw- DD- | pen_lam0.5gmax | 6 | 15 | 12,79 [12,42–13,16] | 9,88 [8,98–10,85] | 1,263 [1,144–1,394] | 1,029–1,491 | 362 [307–445] | 105,6 ms | 346 | 4,847 |
| 7 | J7_pen_lam12 | tw- DD- | pen_lamgmax+1 | 3 | 15 | 21,44 [20,98–21,90] | 3,17 [2,78–3,63] | 0,680 [0,594–0,779] | 0,553–0,824 | 675 [557–830] | 196,7 ms | 666 | 1,062 |
| 7 | J7_pen_lam12 [15 új] | tw- DD- | cp_seq | 3 | 15 | 36,36 [35,82–36,90] | 10,94 [10,37–11,53] | 3,978 [3,765–4,202] | 3,460–4,509 | 113 [100–131] | 33,1 ms | 109 | 13,393 |

### 2.2 Replikátum-csoportok (kétszintű bootstrap: job, majd példány)

Csak valódi ismétlések vannak összevonva (azonos beállítás, azonos konfiguráció). A különböző DD/twirling beállítású karok külön sorok maradtak. A G3 és G4 csoportban a példányhalmazok részben átfednek (5 régi példány minden futásban, 10 új a 6. futásban, 15 új a 7.-ben), ezért a példányok súlya nem egyenlő.

| Csoport | Jobok | Példány | P(érv.) % | P(opt\|érv.) % | p_lövés % [Wilson] | p_lövés % bootstrap | TTS₉₉ lövés [bootstrap] | TTS₉₉ QPU (súlyozott t_lövés) | példányonkénti TTS medián / legrosszabb |
|---|---|---|---|---|---|---|---|---|---|
| G1: cp_seq r=3, twirling be, DD ki (valódi replikátumok) | 6 | 5 | 27,39 | 11,98 | 3,281 [3,143–3,425] | 2,964–3,656 | 138 [124–153] | 46,5 ms | 147 / 163 |
| G2: cp_seq r=3, twirling be, DD XpXm | 3 | 5 | 24,70 | 11,12 | 2,747 [2,570–2,936] | 2,340–3,272 | 165 [138–194] | 56,6 ms | 178 / 215 |
| G3: cp_seq r=3, twirling ki, DD ki (5.–7. futás is, 30 példány) | 5 | 30 | 37,41 | 12,76 | 4,775 [4,640–4,913] | 4,201–5,338 | 94 [84–107] | 28,7 ms | 98 / 212 |
| G4: pen r=3 (λ=2γmax), twirling ki | 2 | 15 | 32,46 | 1,96 | 0,635 [0,562–0,716] | 0,503–0,723 | 723 [635–913] | 220,0 ms | 723 / 1 177 |

### 2.3 Parosított összevetés ugyanazokon a példányokon (KM / büntetőtagos, p_lövés hányados, példány-bootstrap)

| Futás | A | B | Példány | p_lövés A % | p_lövés B % | hányados A/B [95% CI] | A jobb (példányok) |
|---|---|---|---|---|---|---|---|
| 7 | cp_seq r=3 (15 új) | pen_lam0.5gmax r=3 | 15 | 3,98 | 0,81 | 4,93× [3,79–6,81] | 15/15 |
| 7 | cp_seq r=3 (15 új) | pen_lam0.5gmax r=6 | 15 | 3,98 | 1,26 | 3,15× [2,59–3,92] | 15/15 |
| 7 | cp_seq r=3 (15 új) | pen_lamgmax+1 r=3 | 15 | 3,98 | 0,68 | 5,85× [4,77–7,28] | 15/15 |
| 6 | cp_seq r=3 (15) | pen r=3 (λ=2γmax) | 15 | 5,20 | 0,66 | 7,82× [6,71–9,23] | 15/15 |

A 7. futás példája: a 15 új példányon a KM 3,98% [3,46–4,51], a büntetőtagos változatok 0,68–1,26%; lövésenként a KM 3,1–5,8-szor több optimumot ad. Az utószűrt előny (P(opt | érvényes): 10,9% a 3,2–9,9% ellen) ennél sokkal kisebb, mert a KM érvényes aránya 36%, a büntetőtagos változatoké 10–21%.

### 2.4 Szimulációs változatok

**(a) Helyi zajos szimuláció (FakeKingston, a hardveres csomagok szimulált megfelelői, ugyanazok az ISA-áramkörök és példányok).** Nincs QPU-idő, ezért a TTS csak lövésben van. A szimuláció a hardver zaját csak közelíti, a hardvertől való eltérés a modell hibája; a szimuláció itt kedvezőbb a hardvernél (pl. KM r = 3, 1–2. csomag: 5,0–5,1% szimulálva, 2,5–4,0% hardveren), vagyis a zajmodell optimista.A „Futás” a megfelelő hardveres csomag (1–2: a v3 csomag; a 4. futás csomagjához nincs helyi counts).

| Csomag | Job | Konfig | r | N | P(érv.) % | P(opt\|érv.) % | p_lövés % [Wilson] | p_lövés % bootstrap | TTS₉₉ lövés | hardveres p_lövés % (azonos job, azonos példányok) |
|---|---|---|---|---|---|---|---|---|---|---|
| 1-2 | job_DD_be | cp_seq | 3 | 5 | 36,52 | 13,74 | 5,020 [4,613–5,460] | 4,502–5,820 | 89 | 2,490 |
| 1-2 | job_DD_be | cp_seq | 4 | 5 | 30,45 | 15,62 | 4,756 [4,360–5,185] | 4,082–5,625 | 95 | 1,729 |
| 1-2 | job_DD_be | gamma0_cp_seq | 1 | 5 | 58,00 | 1,82 | 1,055 [0,874–1,272] | 0,967–1,152 | 434 | 1,123 |
| 1-2 | job_DD_be | pen | 6 | 5 | 24,87 | 4,67 | 1,162 [0,972–1,389] | 0,918–1,406 | 394 | 0,400 |
| 1-2 | job_DD_be | w_only | 0 | 5 | 62,21 | 1,26 | 0,781 [0,628–0,971] | 0,596–0,928 | 587 | 0,918 |
| 1-2 | job_DD_be | wrong_cp_seq | 3 | 5 | 34,79 | 0,22 | 0,078 [0,040–0,154] | 0,000–0,176 | 5 892 | 0,029 |
| 1-2 | job_DD_ki | cp_seq | 3 | 5 | 36,21 | 14,10 | 5,107 [4,698–5,551] | 4,521–5,693 | 88 | 2,930 |
| 1-2 | job_DD_ki | cp_seq | 4 | 5 | 29,82 | 15,16 | 4,521 [4,136–4,941] | 4,014–5,098 | 100 | 2,256 |
| 1-2 | job_DD_ki | gamma0_cp_seq | 1 | 5 | 59,50 | 1,44 | 0,859 [0,698–1,057] | 0,732–0,977 | 534 | 1,260 |
| 1-2 | job_DD_ki | pen | 6 | 5 | 25,75 | 5,20 | 1,338 [1,133–1,579] | 1,133–1,582 | 342 | 0,537 |
| 1-2 | job_DD_ki | w_only | 0 | 5 | 62,49 | 1,19 | 0,742 [0,593–0,928] | 0,674–0,811 | 618 | 0,996 |
| 1-2 | job_DD_ki | wrong_cp_seq | 3 | 5 | 35,99 | 0,08 | 0,029 [0,010–0,086] | 0,000–0,068 | 15 717 | 0,000 |
| 3 | J1_main12 | cp_seq | 1 | 5 | 50,56 | 8,00 | 4,043 [3,678–4,442] | 3,301–4,785 | 112 | 3,682 |
| 3 | J1_main12 | cp_seq | 2 | 5 | 44,30 | 10,91 | 4,834 [4,435–5,267] | 3,721–6,006 | 93 | 3,418 |
| 3 | J1_main12 | cp_seq | 3 | 5 | 36,47 | 14,38 | 5,244 [4,829–5,693] | 4,600–6,172 | 85 | 3,066 |
| 3 | J1_main12 | cp_seq | 4 | 5 | 30,40 | 15,19 | 4,619 [4,229–5,043] | 4,141–5,205 | 97 | 2,080 |
| 3 | J1_main12 | cp_seq | 6 | 5 | 19,71 | 16,06 | 3,164 [2,842–3,521] | 2,998–3,330 | 143 | 1,299 |
| 3 | J1_main12 | gamma0_cp_seq | 1 | 5 | 58,52 | 1,64 | 0,957 [0,786–1,165] | 0,791–1,123 | 479 | 1,182 |
| 3 | J1_main12 | pen | 3 | 5 | 24,14 | 2,14 | 0,518 [0,396–0,676] | 0,371–0,664 | 887 | 0,332 |
| 3 | J1_main12 | pen | 6 | 5 | 25,54 | 4,67 | 1,191 [0,999–1,421] | 0,996–1,445 | 384 | 0,508 |
| 3 | J1_main12 | w_only | 0 | 5 | 61,83 | 1,23 | 0,762 [0,611–0,950] | 0,566–0,928 | 602 | 0,801 |
| 3 | J1_main12 | wrong_cp_seq | 3 | 5 | 35,23 | 0,06 | 0,020 [0,005–0,071] | 0,000–0,059 | 23 576 | 0,020 |
| 3 | J2_A1 | cp_seq | 3 | 5 | 36,95 | 14,09 | 5,205 [4,791–5,652] | 4,531–5,879 | 86 | 3,203 |
| 3 | J2_A1 | gamma0_cp_seq | 1 | 5 | 59,27 | 1,81 | 1,074 [0,892–1,293] | 0,947–1,250 | 426 | 0,986 |
| 3 | J2_A1 | w_only | 0 | 5 | 62,24 | 1,24 | 0,771 [0,620–0,960] | 0,615–0,898 | 595 | 0,742 |
| 3 | J2_A2 | cp_seq | 3 | 5 | 36,54 | 14,03 | 5,127 [4,716–5,571] | 4,326–5,859 | 87 | 3,096 |
| 3 | J2_A2 | gamma0_cp_seq | 1 | 5 | 59,54 | 1,89 | 1,123 [0,936–1,346] | 0,957–1,289 | 408 | 1,123 |
| 3 | J2_A2 | w_only | 0 | 5 | 62,53 | 1,05 | 0,654 [0,516–0,830] | 0,537–0,762 | 702 | 0,957 |
| 3 | J2_notwirl | cp_seq | 3 | 5 | 35,45 | 14,52 | 5,146 [4,735–5,591] | 4,717–5,596 | 87 | 5,176 |
| 3 | J2_notwirl | gamma0_cp_seq | 1 | 5 | 59,17 | 1,82 | 1,074 [0,892–1,293] | 0,830–1,348 | 426 | 1,064 |
| 3 | J2_notwirl | w_only | 0 | 5 | 61,46 | 1,33 | 0,820 [0,663–1,014] | 0,713–0,918 | 559 | 0,947 |
| 3 | J2_xpxm | cp_seq | 3 | 5 | 36,08 | 13,13 | 4,736 [4,342–5,165] | 4,570–5,020 | 95 | 2,529 |
| 3 | J2_xpxm | gamma0_cp_seq | 1 | 5 | 59,13 | 1,65 | 0,977 [0,804–1,186] | 0,771–1,172 | 469 | 1,006 |
| 3 | J2_xpxm | w_only | 0 | 5 | 62,63 | 1,33 | 0,830 [0,672–1,025] | 0,566–1,191 | 552 | 0,947 |
| 3 | J2_xy4 | cp_seq | 3 | 5 | 35,64 | 13,12 | 4,678 [4,285–5,104] | 3,887–5,469 | 96 | 2,920 |
| 3 | J2_xy4 | gamma0_cp_seq | 1 | 5 | 59,51 | 1,79 | 1,064 [0,883–1,282] | 0,967–1,152 | 430 | 1,143 |
| 3 | J2_xy4 | w_only | 0 | 5 | 61,99 | 1,12 | 0,693 [0,550–0,874] | 0,439–0,908 | 662 | 0,840 |
| 3 | J3_q15 | cp_seq | 2 | 5 | 23,31 | 5,68 | 1,323 [1,176–1,489] | 0,850–1,797 | 346 | 0,762 |
| 3 | J3_q15 | cp_seq | 3 | 5 | 16,04 | 7,28 | 1,167 [1,029–1,324] | 0,630–1,704 | 392 | 0,332 |
| 3 | J3_q15 | w_only | 0 | 5 | 42,74 | 0,65 | 0,278 [0,215–0,360] | 0,127–0,449 | 1 652 | 0,518 |
| 3 | J3_q15 | wrong_cp_seq | 3 | 5 | 15,20 | 0,03 | 0,005 [0,001–0,028] | 0,000–0,015 | 94 312 | 0,020 |
| 5 | J5_m3test | cp_seq | 3 | 5 | 37,42 | 13,47 | 5,039 [4,632–5,480] | 4,395–5,762 | 89 | 5,215 |
| 5 | J5_m3test | cp_seq | 6 | 5 | 20,08 | 17,41 | 3,496 [3,157–3,870] | 2,988–4,316 | 129 | 3,662 |
| 5 | J5_m3test | cp_seq | 8 | 5 | 14,14 | 16,57 | 2,344 [2,068–2,655] | 2,236–2,520 | 194 | 1,426 |
| 5 | J5_m3test | cp_seq_stretch2 | 3 | 5 | 35,87 | 14,10 | 5,059 [4,651–5,500] | 4,404–5,635 | 89 | 1,494 |
| 5 | J5_m3test | cp_seq_stretch3 | 3 | 5 | 36,60 | 14,17 | 5,186 [4,773–5,632] | 4,648–5,771 | 86 | 0,234 |
| 5 | J5_m3test | w_only | 0 | 5 | 61,55 | 0,97 | 0,596 [0,464–0,764] | 0,479–0,732 | 771 | 0,762 |
| 6 | J6_newinst12 | cp_seq | 3 | 15 | 36,41 | 13,39 | 4,876 [4,641–5,123] | 4,349–5,410 | 92 | 5,195 |
| 6 | J6_newinst12 | pen | 3 | 15 | 26,02 | 1,98 | 0,514 [0,440–0,601] | 0,430–0,602 | 893 | 0,664 |
| 6 | J6_newinst12 | w_only | 0 | 2 | 62,01 | 1,26 | 0,781 [0,554–1,101] | 0,635–0,928 | 587 | 1,245 |
| 7 | J7_pen_lam12 | cp_seq | 3 | 16 | 35,98 | 11,17 | 4,019 [3,812–4,237] | 3,583–4,474 | 112 | 4,099 |
| 7 | J7_pen_lam12 | pen | 3 | 1 | 27,05 | 1,81 | 0,488 [0,265–0,897] | 0,488–0,488 | 941 | 0,342 |
| 7 | J7_pen_lam12 | pen_lam0.5gmax | 3 | 15 | 8,23 | 6,72 | 0,553 [0,476–0,643] | 0,407–0,716 | 830 | 0,807 |
| 7 | J7_pen_lam12 | pen_lam0.5gmax | 6 | 15 | 11,77 | 10,15 | 1,195 [1,079–1,322] | 1,019–1,393 | 383 | 1,263 |
| 7 | J7_pen_lam12 | pen_lamgmax+1 | 3 | 15 | 16,05 | 3,08 | 0,495 [0,422–0,580] | 0,394–0,596 | 928 | 0,680 |

**(b) Ideális (zajmentes, pontos) szimuláció** ugyanazokra a konfigurációkra és példányhalmazokra (a példányhalmaz = az adott hardveres cella példányai; az intervallum csak a példányok közti szórást fejezi ki, nincs lövészaj). A TTS lövésben.

| Konfig | r | Példányok | P(érv.) % | P(opt\|érv.) % | p_lövés % [bootstrap, példányok] | TTS₉₉ lövés |
|---|---|---|---|---|---|---|
| cp_seq | 1 | 5 | 100,00 | 8,51 | 8,509 [6,609–10,408] | 52 |
| cp_seq | 2 | 5 | 100,00 | 11,62 | 11,622 [9,683–13,562] | 37 |
| cp_seq | 3 | 5 | 100,00 | 16,09 | 16,089 [14,009–18,170] | 26 |
| cp_seq | 3 | 15 | 100,00 | 15,66 | 15,660 [14,204–17,134] | 27 |
| cp_seq | 3 | 15 | 100,00 | 13,39 | 13,393 [12,161–14,730] | 32 |
| cp_seq | 3 | 16 | 100,00 | 13,70 | 13,703 [12,448–15,078] | 31 |
| cp_seq | 4 | 5 | 100,00 | 19,45 | 19,452 [17,253–21,739] | 21 |
| cp_seq | 6 | 5 | 100,00 | 24,82 | 24,817 [21,476–28,110] | 16 |
| cp_seq | 8 | 5 | 100,00 | 29,29 | 29,293 [24,825–33,761] | 13 |
| cp_seq_stretch2 | 3 | 5 | 100,00 | 16,09 | 16,089 [14,009–18,170] | 26 |
| cp_seq_stretch3 | 3 | 5 | 100,00 | 16,09 | 16,089 [14,009–18,170] | 26 |
| gamma0_cp_seq | 1 | 5 | 100,00 | 1,70 | 1,697 [1,589–1,800] | 269 |
| pen | 3 | 1 | 53,93 | 2,38 | 1,285 [1,285–1,285] | 356 |
| pen | 3 | 5 | 50,97 | 2,24 | 1,140 [1,003–1,277] | 402 |
| pen | 3 | 15 | 54,39 | 2,15 | 1,172 [1,120–1,220] | 391 |
| pen | 6 | 5 | 70,33 | 6,78 | 4,765 [4,018–5,601] | 94 |
| pen_lam0.5gmax | 3 | 15 | 8,95 | 10,29 | 0,921 [0,759–1,104] | 498 |
| pen_lam0.5gmax | 6 | 15 | 21,01 | 23,07 | 4,847 [4,001–5,651] | 93 |
| pen_lamgmax+1 | 3 | 15 | 27,36 | 3,88 | 1,062 [0,964–1,163] | 431 |
| w_only | 0 | 2 | 100,00 | 1,23 | 1,235 [1,235–1,235] | 371 |
| w_only | 0 | 5 | 100,00 | 1,23 | 1,235 [1,235–1,235] | 371 |
| wrong_cp_seq | 3 | 5 | 100,00 | 0,07 | 0,068 [0,009–0,151] | 6 797 |
| cp_seq (15q) | 2 | 5 | 100,00 | 7,35 | 7,355 [4,211–10,498] | 60 |
| cp_seq (15q) | 3 | 5 | 100,00 | 10,75 | 10,748 [6,478–15,018] | 41 |
| w_only (15q) | 0 | 5 | 100,00 | 0,82 | 0,823 [0,494–1,235] | 557 |
| wrong_cp_seq (15q) | 3 | 5 | 100,00 | 0,01 | 0,009 [0,001–0,018] | 53 039 |

Megjegyzés: a `w_delay_*` és `w_idle_*` áramkörök (W-állapot várakozással) és a SPAM-áramkörök nem oldanak meg példányt, ezért kimaradnak a táblákból; a lövésszámuk viszont benne van a t_lövés nevezőjében.

## 3. Alapvonal-létra ugyanazokon a példányokon

### 3.1 Egység és átváltás

**Választás: két külön oszlop, nincs egyetlen átváltási szorzó.** Az egyik a költségfüggvény-kiértékelések száma (QAOA-nál 1 lövés = 1 minta = 1 kiértékelés, mert a mintát osztályozni kell; ez felső becslés, mert csak az érvényes mintát kell pontozni), a másik másodperc: a QPU-nál az elszámolt idő, a klasszikusnál a mért CPU-idő. Az ok: nincs elvi árfolyam. Egy kiértékelés CPU-ideje implementációfüggő (itt 3,33 µs a projekt Python-os `assign_cost`-jára, 3,69 µs a keresési ciklus teljes költségével együtt; egy optimalizált, fordított implementáció nagyságrendekkel gyorsabb lehetne, ezt nem mértem), a QPU-lövés ára pedig elszámolási konvenció. A számolásban a hurokköltséges 3,69 µs/kiértékelés szerepel. Az árfolyam kikövetkeztethető: 1 elszámolt QPU-lövés (0,32 ms átlag) ≈ 87 Python-kiértékelés CPU-ideje; ez a szám implementációtól függ, nem tulajdonság.

A klasszikus TTS₉₉ minden módszerre a p₉₉-kiértékelésszám: ahol a módszer egyetlen próbálkozás (újraindítás) pontos q sikervalószínűséggel és c kiértékeléssel megy, TTS = c · ln(0,01)/ln(1−q); a SA/tabu/PT esetén a független, újraindított láncok **első találatáig** eltelt kiértékelések 99. percentilise (1000 lánc/példány, kiértékelési keret 6000). Az 1-opt q-ja pontos (mind a 81, ill. 16 kezdőpontból futtatva), nincs mintavételi hiba.

### 3.2 A létra (12 qubit)

Ez a 30 hardveren mért 12 qubites példány (5 régi + 10 + 15 új); mellette a 7. futás 15 új példánya. A TTS-oszlop a **kiértékelésekben** (QPU-nál lövésekben) mért 99%-os költség; a CPU-másodperc = kiértékelés · 3,69 µs. „Átlag-q-ból” = a példányok átlag-sikervalószínűségéből; „medián / legrosszabb” = példányonként számolt TTS.

| Módszer | átlag q (próbánként) | kiértékelés/próba | TTS₉₉ kiértékelés, átlag-q-ból (30 pld) | TTS₉₉ medián / legrosszabb példány (30) | TTS₉₉ medián (7. futás 15 pld) | CPU-idő (30, medián) | Megjegyzés |
|---|---|---|---|---|---|---|---|
| Pontos optimum (teljes leszámolás) | 100,00% | 81,0 | 81 | 81 / 81 | 81 | 0,3 ms | legrosszabb eset 81 kiértékelés; véletlen sorrendben átlag 41 |
| Egyenletes érvényes tipp (1/81) | 1,23% | 1,0 | 371 | 371 / 371 | 371 | 1,4 ms | 1 kiértékelés/tipp |
| Elutasítás nélküli tipp (1/16) | 6,25% | 1,0 | 71 | 71 / 71 | 71 | 0,3 ms | FELTEVÉS: az optimum nem utasít el; ez a tudás nem áll a QAOA rendelkezésére |
| Egyenletes tipp a teljes 2^12 téren (1/4096) | 0,02% | 1,0 | 18 860 | 18 860 / 18 860 | 18 860 | 69,7 ms | 1 kiértékelés/tipp (az érvénytelen tipp ellenőrzése olcsóbb lenne) |
| Mohó | 0,00% | 1,0 | ∞ | ∞ / ∞ | ∞ | ∞ | 0/30 példányon optimális: a példányszűrő eleve kizárta a mohó-optimális példányokat, ezért a TTS végtelen konstrukció szerint |
| 1-opt egy újraindítással (egyenletes kezdés a 81-ből) | 35,80% | 23,6 | 245 | 240 / 431 | 237 | 0,9 ms | q és c pontos; TTS = c·ln0,01/ln(1−q) |
| 1-opt egy újraindítással (elutasítás nélküli kezdés, 16-ból) | 43,54% | 16,6 | 134 | 136 / 167 | 144 | 0,5 ms | q és c pontos; TTS = c·ln0,01/ln(1−q) |
| Szimulált hűtés (hangolt) | – | – | – | 250 / 388 | 252 | 0,9 ms | paraméterek [10, 0.05, 0.005]; cenzúrázott példány: 0; találati arány a kereten belül 100,0% |
| Tabu (hangolt) | – | – | – | 84 / 104 | 81 | 0,3 ms | paraméterek [5, 1000000]; cenzúrázott példány: 0; találati arány a kereten belül 100,0% |
| Párhuzamos temperálás (hangolt) | – | – | – | 287 / 362 | 301 | 1,1 ms | paraméterek [8, 0.1, 0.4]; cenzúrázott példány: 0; találati arány a kereten belül 100,0% |

### 3.3 QAOA ugyanabban a mértékegységben

| QAOA-változat | p_lövés % [Wilson] | TTS₉₉ lövés = kiértékelés (felső becslés) [bootstrap] | TTS₉₉ QPU elszámolt idő | példányonkénti TTS medián / legrosszabb (lövés) |
|---|---|---|---|---|
| KM r=3, twirling ki (G3: 5.–7. futás és társai, 30 pld) | 4,77 [4,64–4,91] | 94 [84–107] | 28,7 ms | 98 / 212 |
| KM r=3, 7. futás, 15 új példány | 3,98 [3,77–4,20] | 113 [100–131] | 33,1 ms | 114 / 212 |
| KM r=3, 6. futás, 15 pld | 5,20 [4,95–5,45] | 86 [78–97] | 26,2 ms | 86 / 152 |
| KM r=1 (4. futás J4_notwirl12, 5 pld) | 4,35 [3,97–4,76] | 104 [84–140] | 31,7 ms | 95 / 186 |
| büntetőtagos r=3 λ=0,5γmax (7. futás, 15 pld) | 0,81 [0,71–0,91] | 568 [441–802] | 165,6 ms | 723 / 3 141 |
| büntetőtagos r=6 λ=0,5γmax (7. futás, 15 pld) | 1,26 [1,14–1,39] | 362 [307–445] | 105,6 ms | 360 / 1 345 |
| büntetőtagos r=3 λ=γmax+1 (7. futás, 15 pld) | 0,68 [0,59–0,78] | 675 [557–830] | 196,7 ms | 723 / 1 884 |
| büntetőtagos r=3 λ=2γmax (G4: 4. és 6. futás, 15 pld) | 0,63 [0,56–0,72] | 723 [635–913] | 220,0 ms | 723 / 1 177 |

A legrosszabb példány TTS-ét a példányonkénti p 2048 lövéses becslése zajossá teszi (a p ~1% körül az SE ~20% relatív); a medián stabilabb.

Példány-kiegyensúlyozott KM-referencia (a 30 példány egyenlő súllyal, a példányon belül a jobok összevonva): p_lövés = 4,53%, TTS₉₉ = 99 lövés (≈ 30,3 ms elszámolt QPU-idő). Zajmentes szimulációban a KM r = 3 p_lövése 15,1% a G3 példányhalmazon (TTS₉₉ = 28 lövés) és 13,4% a 7. futás 15 példányán (TTS₉₉ = 32 lövés); ezek szimulációs értékek, nincs hozzájuk QPU-idő.

## 4. TTS₉₉-összevetés (a QAOA a KM r=3, twirling ki, 30 példány)

| Módszer | TTS₉₉ (kiértékelés / lövés) | hányszorosa a KM-nek (darabban) | idő: QPU elszámolt vagy CPU | hányszorosa a KM-nek (időben) |
|---|---|---|---|---|
| KM r=3, zajmentes szimuláció (G3 példányhalmaz) [SZIMULÁCIÓ, nincs QPU-idő] | 28 | 0,28× | – | – |
| Elutasítás nélküli tipp (1/16, feltevés) | 71 | 0,72× | 0,3 ms (CPU) | 0,009× |
| Pontos leszámolás | 81 | 0,82× | 0,3 ms (CPU) | 0,010× |
| Tabu (hangolt) | 84 | 0,85× | 0,3 ms (CPU) | 0,010× |
| KM r=3, hardver, lövés-összevont (G3) | 94 | 0,95× | 28,7 ms (QPU) | 0,949× |
| **KM r=3, hardver, példány-kiegyensúlyozott (30 pld, referencia)** | 99 | 1,00× | 30,3 ms (QPU) | 1,000× |
| KM r=3, hardver, 7. futás 15 új pld (a ladder 15-pld oszlopával azonos halmaz) | 113 | 1,14× | 33,1 ms (QPU) | 1,093× |
| 1-opt, elutasítás nélküli kezdés | 134 | 1,35× | 0,5 ms (CPU) | 0,016× |
| 1-opt, egyenletes kezdés | 245 | 2,47× | 0,9 ms (CPU) | 0,030× |
| Szimulált hűtés (hangolt) | 250 | 2,52× | 0,9 ms (CPU) | 0,031× |
| Párhuzamos temperálás (hangolt) | 287 | 2,89× | 1,1 ms (CPU) | 0,035× |
| büntetőtagos r=6 λ=0,5γmax (QAOA, lövés; 7. futás) | 362 | 3,65× | 105,6 ms (QPU) | 3,491× |
| Egyenletes érvényes tipp (1/81) | 371 | 3,74× | 1,4 ms (CPU) | 0,045× |
| Egyenletes tipp, 2^12 tér | 18 860 | 190,07× | 69,7 ms (CPU) | 2,303× |
| Mohó | ∞ | ∞× | ∞ (CPU) | ∞× |

A QAOA-sorok ideje a saját futás(ok) t_lövésével készült (KM: a G3 jobjainak súlyozott t_lövése, 0,29–0,34 ms/lövés), a klasszikusoké a mért CPU-idő kiértékelésenként; az időoszlop a darabszám-oszlop szorzata, nem külön mérés. A „hányszorosa” oszlopok a példány-kiegyensúlyozott KM-referenciához (a 30 példány átlagos p_lövése, egyenlő súllyal) viszonyítanak: 1× alatt a módszer olcsóbb, mint a KM. A lövés-összevont G3 érték kisebb (94), mert az 5 régi példány a 46 áramkörből 21-et ad és azok könnyebbek; a 6. futás önmagában 86 [78–97], a 7. futás 15 példánya 113 [100–131]: a leszámolás 81-e a G3 intervallumánál (alsó 84) alacsonyabb, a 6. futásénál (78–97) benne van, a 7. futásénál (alsó 100) alacsonyabb, tehát a „a KM több lövést kér, mint a leszámolás kiértékelést” csak a példány-kiegyensúlyozott és a 7. futásos adaton áll szilárdan; a lövés = kiértékelés azonosítás felső becslés (csak az érvényes mintát pontoznánk: ≈0,37× annyi kiértékelés). A zajmentes szimulációs sor mutatja, hogy a hardveres lövésszám zajeffektus: zaj nélkül a KM lényegesen kevesebb lövésből is megoldana, mint a leszámolás.

## 5. „Megkülönböztethető-e a véletlentől” görbe (twirling nélküli mélységsor)

Adatok: 4. futás J4_notwirl12 (r = 1, 2, 3, 4, 6) és 5. futás J5_m3test (r = 8; r = 3, 6 átfedésként), mind KM (`cp_seq`), 5 példány, 2048 lövés/példány = 10 240 lövés/cella, twirling és DD nélkül. Kritérium (előre rögzítve): a kimenet **megkülönböztethetetlen** a nullától, ha a null értéke benne van az összevont Wilson-intervallumban **és** a klaszteres bootstrap-intervallumban is. Nullák: P(érvényes) = 81/4096 = 1,98%; p_lövés = 1/4096 = 0,0244% (a null mellett 2,5 találat várható 10 240 lövésben) és 1/81 = 1,235%.

| Futás | r | CZ | P(érv.) % [Wilson] | vs 1,98% | p_lövés % [Wilson] | p_lövés % bootstrap | vs 1/4096 (db: vártam 2,5) | vs 1/81 | P(opt\|érv.) % [Wilson] (vs 1,235%) |
|---|---|---|---|---|---|---|---|---|---|
| J4 | 1 | 147 | 59,19 [58,23–60,14] | megkülönböztethető | 4,346 [3,968–4,758] | 3,291–5,381 | megkülönböztethető (445 db) | megkülönböztethető | 7,34 [6,71–8,03] (kívül) |
| J4 | 2 | 269 | 45,46 [44,50–46,42] | megkülönböztethető | 4,609 [4,220–5,033] | 4,102–5,078 | megkülönböztethető (472 db) | megkülönböztethető | 10,14 [9,31–11,04] (kívül) |
| J4 | 3 | 393 | 37,88 [36,95–38,82] | megkülönböztethető | 4,834 [4,435–5,267] | 4,053–5,605 | megkülönböztethető (495 db) | megkülönböztethető | 12,76 [11,75–13,85] (kívül) |
| J4 | 4 | 522 | 27,26 [26,40–28,13] | megkülönböztethető | 4,170 [3,800–4,575] | 3,389–4,854 | megkülönböztethető (427 db) | megkülönböztethető | 15,30 [14,01–16,68] (kívül) |
| J4 | 6 | 807 | 18,35 [17,61–19,11] | megkülönböztethető | 2,969 [2,657–3,316] | 2,354–3,672 | megkülönböztethető (304 db) | megkülönböztethető | 16,18 [14,58–17,91] (kívül) |
| J5 | 3 | 393 | 38,62 [37,68–39,57] | megkülönböztethető | 5,215 [4,801–5,662] | 4,951–5,605 | megkülönböztethető (534 db) | megkülönböztethető | 13,50 [12,47–14,60] (kívül) |
| J5 | 6 | 807 | 19,50 [18,75–20,28] | megkülönböztethető | 3,662 [3,315–4,044] | 2,754–4,648 | megkülönböztethető (375 db) | megkülönböztethető | 18,78 [17,13–20,55] (kívül) |
| J5 | 8 | 1089 | 11,98 [11,37–12,63] | megkülönböztethető | 1,426 [1,214–1,674] | 0,967–1,885 | megkülönböztethető (146 db) | megkülönböztethetetlen | 11,90 [10,21–13,83] (kívül) |

Sodródás-ellenőrzés (ugyanaz a konfiguráció és ugyanaz az 5 példány a 4. és az 5. futásban, párosított példány-bootstrap): r = 3: Δp_lövés = 0,38 pont [-0,51; 1,04], ΔP(érv.) = 0,74 pont [-0,45; 1,93]; r = 6: Δp_lövés = 0,69 pont [0,06; 1,33], ΔP(érv.) = 1,15 pont [0,35; 1,95]. Az r = 6-nál mindkét különbség intervalluma kizárja a nullát (az 5. futás magasabb): a két futás között ~1 pontos sodródás van, ezért az r = 8 pontot (5. futás) a 4. futás r = 1–6 pontjaival csak ezzel a bizonytalansággal lehet egy görbére fűzni; az r = 3-nál a különbség intervalluma tartalmazza a nullát. A görbe verdiktjeit ez nem érinti (a nullától való távolság nagyságrendekkel nagyobb), kivéve az r = 8 / 1/81 összevetést, ahol 1 pontos eltolás eldöntheti a kimenetet.

**Ítélet.**
- **P(érvényes) mind a 6 mélységen (r = 1–8, 147–1089 CZ) megkülönböztethető a 1,98%-tól**: r = 8-nál is 11,98% [11,37–12,63], vagyis ~6×. Egy tökéletesen depolarizált kimenet 1,98%-ot adna; a kimenet még nem ide ért. (A valódi zajhatár a T1-lecsengés miatt a nulla felé torzul, ezért az 1,98% csak közelítő nulla.)
- **p_lövés az 1/4096-hoz képest mind a 6 mélységen megkülönböztethető** (r = 8: 146 találat a várt 2,5 helyett).
- **p_lövés az 1/81-hez (az egyenletes érvényes tipphez) képest r = 1–6-ig megkülönböztethető (felette), r = 8-nál már nem**: 1,43 [1,21–1,67] (bootstrap 0,97–1,88), az 1,235% benne van mindkét intervallumban (pontos binomiális p = 0,081). Ez a nyers hozamra igaz: a jel az 1/81 szintje körül eltűnik, mert az érvényes arány 12%-ra esett.
- Az utószűrt P(opt | érvényes) r = 8-nál még 11,90%, kb. 10-szerese az 1,235%-nak: a kimenet **az érvényes mintákon belül** r = 8-nál is információt hordoz, de lövésenként ez már nem hozam. Vagyis a nyers hozamnál a keresztezés az r = 8 körül van (az 1/81-nél), az 1/16-nál (6,25%) a KM nem lépi át egyik mélységen sem.
- Nem extrapolálok r = 8 fölé: az r = 8 egyetlen futás és 5 példány; az 1/4096 nullához 10 240 lövésben ~2,5 találatot várunk, tehát az 1/4096-nál a teszt nagy erejű, az 1/81-nél (r = 8, p = 0,08, 5 példány, ~1 pontos futásközi sodródás) gyenge, ezért az r = 8 / 1/81 verdikt nem szilárd.

## 6. CVaR (opcionális; Barron és mtsai 2024)

A CVaR_α az **érvényes mintákon** számolt, a legjobb α-hányad átlagköltsége, relatív az optimumhoz: (CVaR − opt)/opt (kisebb a jobb). Az ideál a pontos zajmentes eloszlás (a KM r = 3 rögzített rámpájával, amelyből a tárolt ideális p_opt-ot bitre azonosan reprodukáltam: max eltérés 0.0). Referencia: az egyenletes érvényes mintavevő (W-állapot) pontos CVaR-ja. A hardveres érték 95%-os példány-bootstrap CI-vel. **α = 0,1-nél a CVaR telítődik, amint P(opt | érvényes) ≥ 10%**: a KM r = 3 ideálisan 13,7% > 10%, ezért az ideális CVaR₀,₁ éppen az optimum (0), a hardveres 11% is majdnem; ezért α = 0,1 itt kevéssé informatív, α = 0,25 a szelektívebb.

| Futás | Konfig | r | N | CVaR₀,₁ hardver [CI] | CVaR₀,₁ ideál | CVaR₀,₂₅ hardver [CI] | CVaR₀,₂₅ ideál | CVaR₀,₂₅ egyenletes érvényes | a hézag hányada, amit a hardver bezár (α=0,25) |
|---|---|---|---|---|---|---|---|---|---|
| 6 | cp_seq | 3 | 15 | 0,001 [0,000–0,004] | -0,000 | 0,092 [0,061–0,128] | 0,070 | 0,832 | 97% |
| 6 | pen | 3 | 15 | 0,339 [0,238–0,456] | – | 0,684 [0,522–0,855] | – | 0,832 | – |
| 7 | cp_seq | 3 | 16 | 0,004 [0,001–0,008] | 0,000 | 0,088 [0,068–0,114] | 0,063 | 0,683 | 96% |
| 7 | pen_lam0.5gmax | 3 | 15 | 0,033 [0,016–0,050] | – | 0,156 [0,124–0,196] | – | 0,641 | – |
| 7 | pen_lam0.5gmax | 6 | 15 | 0,015 [0,005–0,027] | – | 0,102 [0,079–0,126] | – | 0,641 | – |
| 7 | pen_lamgmax+1 | 3 | 15 | 0,128 [0,098–0,163] | – | 0,354 [0,290–0,419] | – | 0,641 | – |

A büntetőtagos sorokhoz az ideális CVaR-t nem számoltam (nem szerepel a cvar-szkriptben). A hardveres KM CVaR₀,₂₅ az ideálishoz képest 0,092 vs 0,070 (6. futás) és 0,088 vs 0,063 (7. futás): az érvényes mintákon belül a hardver az ideális jóságának ~96–97%-át adja az egyenletes mintavevőhöz képest. Ez az utószűrt kép; a lövésenkénti hozamot (2. szakasz) nem váltja ki.

## 7. A hangolás költsége

**QAOA (szimuláció, nincs QPU-idő):**
- Rámpaválasztás (KM, 12 qubit): 3321 rácspont (Δγ, Δβ) mélységenként, mindegyik egy teljes 12 qubites pontos QAOA-szimuláció a 10 kiválasztó példányon, a mélységek: [1, 2, 3, 4, 5, 6, 8, 12]; ez r-enként 33 210 szimuláció (a mélységek összege: 265 680).
- Büntetőtagos: 921 rácspont mélységenként és λ-nként, a λ-választás (λ-rács: γmax+1, 1,5/2/3/1,0/0,75/0,5·γmax) a 10 kiválasztó példány átlagos P(opt)-ján (`results_lambda/lambda_penfair.md`, 373 s CPU).
- A teljes rámpaválasztás CPU-ideje (`ramp_selection.json`, minden méret és módszer): 1638 s. Ezt egyszer fizettem 12 qubiten, a hardveres futásokban nincs példányonkénti tanítás; a költség tehát egyszeri, a példányok között nem ismétlődik (de a kiválasztó halmazra kell a szimuláció).
- A hardveres futtatás előtti további költség: a zajmodell-illesztés, a gyűrű- és elrendezésválasztás (nem számszerűsítve ide).

**Klasszikus heurisztikák (CPU, kiértékelés-egység), a kiválasztó példányokon (instances.json, 10 db, a hardveres 30-tól diszjunkt):**

| Módszer | rács | rácspont | futás/pont × példány × keret | felhasznált kiértékelés (korai leállással) | legjobb paraméter | pontszám (átlag p₉₉) | rácsszél? |
|---|---|---|---|---|---|---|---|
| SA | T₀=f₀·γmax, T₁=f₁·γmax (geometriai), újraindítás hossza L | 180 | 300 × 10 × 3000 | 53 662 083 | (10, 0.05, 0.005) | 239 | 1. param, 2. param, 3. param |
| tabu | tiltás hossza, újraindítás-küszöb | 20 | 300 × 10 × 3000 | 9 047 086 | (5, 1000000) | 81 | nem |
| PT | K replika, T_alsó, T_felső (·γmax) | 80 | 300 × 10 × 3000 | 18 077 546 | (8, 0.1, 0.4) | 285 | 1. param, 2. param |

A SA és a PT optimuma a rács szélén van (SA: legrövidebb újraindítás és leghidegebb séma; PT: legtöbb replika). A rácsot az első kör után egyszer bővítettem, a szél maradt. A 81 állapotú térben a „hangolt” SA lényegében rövid újraindítású hegymászó. A tabu optimuma (tiltás 5, újraindítás nélkül) gyakorlatilag a tér bejárása (≈81–104 kiértékelés), ezért a pontos leszámolással egyenértékű. A QAOA-oldali megfelelő hangolási költség a fenti szimulációszám; a két költség mértékegysége nem azonos (szimulált kapuműveletek vs. kiértékelések), ezért nem összegzem őket.

## 8. A védhető állítás

**Állítható (12 qubit, ibm_kingston, twirling nélküli KM r = 3; a 30 hardveren mért példány egyenlő súlyú átlaga, bootstrap a példányokon). A robusztus állítások: 1., 2., 4.; a 3. csak a megjelölt szűkítéssel.**
1. **(robusztus)** Lövésenként a KM-minták 3,7-szor több optimumot adnak, mint az egyenletes érvényes tipp (p_lövés 4,53% [bootstrap 4,13–4,95] az 1,235% ellen); a 7. futás 15 új példányán a büntetőtagosnál 3,1–5,8-szor több (a hányados 95%-os CI-je 2,6–7,3 a három változatra együtt, és 15/15 példányon a KM jobb).
2. **(robusztus)** A KM lövésenként **kevesebb** optimumot ad, mint az elutasítás nélküli véletlen tipp (0,73×; 1/16 = 6,25% a 4,53% ellen; a KM bootstrap-intervallumának felső széle 4,95% < 6,25%), és mint amit a zajmentes ideál ad (15,1%); az 1/16 alapvonal azt a tudást használja, hogy az optimum nem utasít el, a QAOA ezt nem használja.
3. **(szűkítéssel)** 99%-os találathoz a KM-nek **99 lövés** kell (bootstrap 91–109; a 7. futás 15 példányán 113 [100–131]). Ez **nem kevesebb**, mint a teljes leszámolás 81 kiértékelése, az elutasítás nélküli tipp 71 és a tabu 84 kiértékelése (a 6. futás önmagában 86 [78–97], tehát a 81-et nem zárja ki; a lövés = kiértékelés azonosítás felső becslés, érvényes-csak pontozással ≈0,37× annyi kiértékelés lenne); **kevesebb** ≈1,3–2,5-szer, mint az 1-opt újraindításos változatok (134–245 kiértékelés), és 3,7-szer kevesebb az egyenletes érvényes tippnél (371). Zajmentes szimulációban a KM 28 lövéssel (G3 példányhalmaz) a leszámolás alatt lenne: a hardveren a különbség zajeffektus.
   Vagyis a sablon-állítás iránya itt fordított: számban a KM kevesebb lövésből ér el 99%-ot, mint az 1-opt újraindításai kiértékelésből, de nem kevesebből, mint a teljes leszámolás, az elutasítás nélküli tipp vagy a tabu. Ugyanakkora (≈24) kiértékelésnél egy 1-opt újraindítás 35,8%-ot ad, a KM 24 lövése 1−(1−0,0453)²⁴ ≈ 67%-ot, tehát kis költségkeretnél a KM jobb az egyetlen 1-opt újraindításnál, de a teljes tér bejárása (81) és a tabu már 99%-ot ad.
4. **(robusztus) Időben a klasszikus nyer**: a KM TTS₉₉-e ≈30,3 ms elszámolt QPU-idő (nem falióra), az 1-opt újraindításos sorozatának TTS₉₉-e 0,9 ms CPU-idő (Python, hurokköltséggel), a teljes leszámolás 0,3 ms. A leszámolás időben csak akkor lenne lassabb a KM-nél, ha egy kiértékelés ≥ 374 µs-ba kerülne (a mért 3,69 µs-nak 101-szorosa); az 1-opt (egyenletes kezdés) esetén ≥ 124 µs.
5. A mélységsor szerint a kimenet a véletlentől r = 8-ig (1089 CZ) megkülönböztethető az érvényes arányban és az 1/4096-hoz képest; a nyers hozamban az egyenletes érvényes tipptől az r = 8 már nem különbözik (ez a verdikt nem szilárd, lásd fent).

**Ami NEM állítható:** hogy a KM klasszikus előnyt ad (ezen a 81 állapotú téren a pontos leszámolás 81 kiértékelés); hogy a KM hasznosabb az elutasítás nélküli tippnél; hogy a büntetőtagos utószűrt mérőszámon vett különbségei a hasznosságot jellemzik; hogy az eredmény más méretre vagy más gépre általánosítható (egy gyűrű, egy gép, 12 qubit; a 15 qubites adat csak 5 példány); hogy az r = 8 alatti mélységekben a sodródás nulla.

## 9. Korlátok

- A t_lövés futásonkénti átlag, minden áramkörre azonos; a mélyebb áramkör valójában drágább. A QPU elszámolt ideje job-szintű (a job fix költsége is benne van), nem falióra-idő.
- Az 1. futás első jobjának ideje nem volt rögzítve (0); a 42 s a megadott összeg. A 6. futás ideje a `usage_query.json`-ból van.
- Wilson-intervallum az összevont lövéseken a példányok közti szórást nem vesz figyelembe, ezért szűkebb a bootstrap-nál; 5 példányon és 2 jobon a klaszteres bootstrap durva (kevés klaszter).
- A G3/G4 csoportok jobjai nem azonos példányhalmazon futottak; a súlyozás nem egyenlő. A csoportok csak replikátumokat vonnak össze, de a futások között eltelt napok (sodródás) a bootstrapban nem modellezettek (lásd a görbe sodródás-ellenőrzését).
- A klasszikus heurisztikák hangolása kicsi, 81 állapotú téren zajlott; az optimum a rács szélén van, ezért a SA/PT/tabu TTS valószínűleg még javítható (felső becslés), de a leszámolás (81) alatti érték nem érhető el garantáltan. A kiértékelésszám-egység a Python-megvalósításhoz kötött CPU-idővel jár.
- Az „elutasítás nélküli tipp” (1/16) feltevése, hogy az optimum nem utasít el (a 12 qubites példányokon ellenőrizve); a 15 qubites példányok egy részén ez nem igaz, ott a q_norefuse a JSON-ban példányonként szerepel.
- A QAOA TTS-ében 1 lövés = 1 kiértékelés felső becslés; a lövés mellett a hangolás (szimuláció) költsége nincs a TTS-ben, külön szerepel a 7. szakaszban.
- A véletlen-nullák (1/4096, 81/4096) egyenletes eloszlásra vonatkoznak; a valódi zajhatár T1-lecsengés és kiolvasási hiba miatt eltér.
- A mélységgörbe 5 példányra és egy-egy futásra épül (r = 8 egyetlen futás).
- A szimulációs sorok (FakeKingston) csak a hardveres csomagok szimulált megfelelői; nem minden futáshoz van helyi counts (a 4. futás J4 csomagjához nincs). A `hw_noisy_part*.json` (4096 lövés, 10 példány), a `fixed_ramp.json` (30 tesztpéldány, mélységsor) és a `results_lambda/` szimulációs adatai nincsenek a táblákban; a zajos szimulációk csak a tárolt arányokat tartalmazzák.
- A 15 qubites példányok klasszikus alapvonalai (pontos q, 1-opt) csak az `adatok/baselines.json`-ban vannak, a metaheurisztikák csak 12 qubiten futottak.
- A TTS-összevetés fő sora a példány-kiegyensúlyozott KM-érték; a lövés-összevont G3 érték (94) az 5 régi példányt túlsúlyozza.

## 10. Fájlok

`mk_common.py` (betöltők, metrikák, Wilson, TTS), `mk_hw.py` (összesítő tábla), `mk_base.py` (alapvonal-létra, hangolás), `mk_curve.py` (görbe), `mk_cvar.py` (CVaR), `mk_report.py` (ez a jelentés), `adatok/*.json` (közbenső adatok), `merokeret.json` (összefoglaló). Futtatás: `python -I mk_hw.py; mk_base.py; mk_curve.py; mk_cvar.py; mk_report.py` a `.venv` Pythonjával.