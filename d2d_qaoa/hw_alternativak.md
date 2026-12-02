# Nem IBM-es kapualapú gépek ingyenes kerettel – hol futna jobban a KM-QAOA? (2026-11-20)

**Mért eredmény az IonQ Forte-1-en (2026-11-20, Open Quantum Public, Amazon Braketen át)**

Az alábbi becslés az IonQ termékoldalának számaira épült, és **a mérés nem igazolta.**

| | IonQ Forte-1 | jóslat | kingston |
|---|---|---|---|
| csak W, érvényes (16 CX, 200 minta) | **54,5% ± 3,5** | 88,3% | 78,2% |
| KM r = 3, érvényes (160 CX, 300 minta) | **24,7% ± 2,5** | 49,6% | 38,7% |
| KM r = 3, utószűrt P(opt) | 9,5% | – | 15,9% (ideális 18,4%) |

- **A pre-regisztrált P1 eredménye: rosszabb**, a P2 (a modell) mindkét áramkörön elbukott. Két jóslatfájl készült, mindkettő a beküldés előtt: `results_ionq/predictions_ionq.md` (2026-11-20 16:00:38; egyoldalú H1, 499 minta) és `results_oq1/predictions_oq1.md` (fájlidő 17:44; kétoldalú P1, P2, 300 + 200 minta).
- **Utólagos elemzés: a KM r = 3 lemaradása egyetlen regiszterben van.** Abban van a hibás 2. programqubit (P(1) 0,53–0,54 mindkét jobban; nem csak kiolvasási hiba, a mechanizmus ismeretlen). A másik három regiszteren a KM r = 3 különbsége a kingstonhoz képest −0,3 pont [−6,2; +6,0] (46,3% vs 46,6%; a 0. regisztert az adat láttán hagytuk ki, ekkora mintán ennél kisebb eltérés nem zárható ki). A csak W ugyanitt szignifikánsan rosszabb az IonQ-n (73,0% vs 82,0%, p = 0,003).
- **A „nem jobb” szilárd, a „rosszabb r = 3-on” nem.**
- **Egyik előzetes szám sem írja le jól ezt az utat.** A job kalibrációja szerint a 2q-hűség 98,99% (nem a termékoldal 99,6%-a), de ez sem: a 98,99%-os kalibrációs modell a csak W-t túl-, a KM-et alábecsli.
  - Az adatokhoz egy kb. 3%-os, egyenetlen előkészítés/kiolvasás jellegű hiba illik, mellette CX-enként 0,4–0,85% szivárgás.
- **Részletek:** `results_oq1/runs/eval_20261124_134525/` (`eval_oq1.md`, `diag_oq1.md`).

**Röviden (a mérés előtti becslés)**
- **Az ioncsapda egymagában nem elég.** All-to-all összeköttetésnél nincs SWAP, így a kétqubites kapuk száma 2,5–3,5-szer kisebb, mint a kingstoni gyűrűn. Ez viszont csak akkor ad jobb érvényes arányt, ha a kétqubites hiba kb. 0,73% alatt van (r = 3, natív ZZ-kapuval). Az AQT IBEX Q1 (1,3%) ezért rosszabb lenne a kingstonnál. A négyzetrácsos szupravezetők (IQM, Rigetti, 99,5%) is rosszabbak lennének.
- **Az IonQ Forte (0,4%) és a Quantinuum (≤ 0,1%) jobb lenne.** A becslés szerint az érvényes arány r = 3-on kb. 57%, illetve kb. 90% lenne, a kingstonon mért 37,9% helyett. Az IonQ-n a nyers P(opt) a 6,25%-os triviális alapvonal határára kerülne, natív ZZ-fordítással valószínűleg fölé.
- **Ingyen ténylegesen ez érhető el:**
  - Open Quantum: az árlista szerint 50 $, bankkártya nélkül, 90 naponta megújul.
    - Az új fiókon ténylegesen 25 Spark-kredit jelent meg (2026-11-20).
    - Egy kredit 1 $, jobonként felfelé kerekítve (az árkalkulátor szerint).
    - Ez az IonQ Forte-1-en egy 499 mintás job, vagy 300 + 200 minta.
  - IonQ Research Credits: legfeljebb 10 000 $. MSc-hallgató is pályázhat, Magyarország a listán van, a bírálat legfeljebb 3 munkanap.
  - A Quantinuumhoz hallgatói ingyenes utat nem találtam.
- **Javaslat (eredetileg):**
  1. Egy teszt az IonQ Forte-1-en az Open Quantum ingyenes, 25 kredites keretéből: KM r = 3 300 mintával + csak W 200 mintával. *Lefutott, lásd fent: P1 szerint rosszabb a kingstonnál, de csak a „nem jobb” szilárd.*
  2. Ha a teszt beigazolja a becslést, IonQ-kutatói kredit egy szűkített csomagra. *A teszt nem igazolta.* Kutatói kreditre csak akkor érdemes pályázni, ha az aktuális kalibráció 2q-hibája tartósan 0,73% alatt van. A pályázatba a hibás qubitet elkülönítő ismétlés is kerüljön bele (`disable_qubit_rewiring`).

Minden oldalt 2026-11-20-án néztem meg. A „B” jelű forrást a beépített böngészőben magam olvastam, az „F” jelűt egy segédügynök olvasta WebFetch-csel. A „K” jelű csak keresési kivonatból van, ezt nem ellenőriztem. A legtöbb gyártói oldal dátum nélküli. Ahol van dátum, odaírtam.

---

## 0. A terhelés, amivel számoltam

**Referencia: a 3. futás** (2026-11-19 16:30, twirling nélkül, `results_hw3`).
- **57 áramkör × 2048 minta = 116 736 minta.** Ebből 50 QAOA-áramkör (5 példány × {KM r = 1, 2, 3, 4, 6; büntetőtagos r = 3, 6; csak W; γ = 0; fordított előjel}), 5 kiolvasás-kalibráló és 2 „W + várakozás”.
- A feladatban szereplő „≈ 50 × 2048 ≈ 100 ezer” helyett ezzel a valódi csomaggal számoltam.

**Kétqubites kapuk a KM-áramkörre** (12 qubit, 5 példány átlaga):

| r | ibm_kingston, rögzített gyűrű (mért CZ) | négyzetrács 4×5, szabad útválasztás (CZ) | all-to-all, CZ/CX | all-to-all, natív ZZ(θ)/XX(θ) | all-to-all 15 qubit, CZ / ZZ |
|---|---|---|---|---|---|
| 0 (csak W) | 40 | – | 16 | 16 | 20 / 20 |
| 1 | 147 | 94 | 64 | 52 | 90 / 70 |
| 2 | 269 | 177 | 112 | 88 | 160 / 120 |
| 3 | 393 | 264 | 160 | 124 | 230 / 170 |
| 4 | 522 | 357 | 208 | 160 | 300 / 220 |
| 6 | 807 | 532 | 304 | 232 | 440 / 320 |
| 8 | (1089) | – | 400 | 304 | 580 / 420 |

- **All-to-all képlet:**
  - CZ-bázisban 16 + 48·r. A W-előkészítés 4 regiszter × 4 CZ. Rétegenként 12 ZZ-tag × 2 CZ, plusz 12 gyűrűél × (XX+YY) × 2 CZ.
  - Natív ZZ-vel 16 + 36·r, mert egy ZZ-tag 1 kapu, egy XX+YY él pedig 2 kapu.
  - 15 qubiten 20 ZZ-tag van rétegenként.
- **A teljes 57-es csomag:**
  - kingston: 18 415 CZ;
  - all-to-all: 7 512 CZ, illetve natív ZZ-vel 5 292 kétqubites és kb. 12 500 egyqubites kapu.
- **Hogyan számoltam:**
  - a `results_hw3/hw/qpy/` logikai áramköreit fordítottam Qiskit 2.6.1-gyel;
  - `transpile(..., coupling_map=CouplingMap.from_full(12) | from_grid(4,5), basis_gates=[cz,rz,sx,x] | [rzz,rz,r], optimization_level=3)`;
  - 3–6 fordítómagból a legkisebb értéket vettem.
  - A négyzetrács csak a rácsgeometria hatását mutatja. Nem az IQM vagy a Rigetti valódi célgépe.

---

## 1. Szolgáltatók és gépek

### 1a. Gépek

| Gép, technológia | Qubit, összeköttetés | 2q-hűség, T1/T2 (gyártói szám) | Ingyenes elérés | A 57 × 2048-as futás ára / keretfogyás | Qiskitből |
|---|---|---|---|---|---|
| **IonQ Forte-1 / Forte Enterprise**, ioncsapda | 36, all-to-all [1] | 2q-hiba 0,4%, 1q 0,02%, SPAM 0,5%, T1 10–100 s, T2 ~1 s [1] (B); az Enterprise-adatok ugyanezek [2] | **IonQ Research Credits**: ≤ 10 000 $ pályázatra [4] (B); **Open Quantum**: 50 $ / 90 nap [10] (B) | Open Quantum: 57 × 0,18 + 116 736 × 0,048 = **5 614 $** (az új fiók 25 kredites kerete ≈ egy 499 mintás job). Braket: 57 × 0,30 + 116 736 × 0,08 = **9 356 $** [8]. Azure / IonQ-lista: kb. **17 800 $** (lent) [5] | `openquantum-sdk[qiskit]` [47]; `qiskit-ionq` [42]; `qiskit-braket-provider`; `azure-quantum[qiskit]` [6] |
| IonQ Aria 1, ioncsapda (csak az Azure-on) | 25, all-to-all [6] | 2q 99,6%, SPAM 99,61%, T1 10–100 s, T2 1 s; kapuidő 1q 135 µs, 2q 600 µs [6] (F, Azure-oldal) | nincs (fizetős Azure) | Azure: 0,000220 $ / 1q-kapu-minta, 0,000975 $ / 2q-kapu-minta, legalább 12,42 $ (hibacsökkentés nélkül) programonként [5] (B) | `azure-quantum[qiskit]` |
| IonQ Tempo | 100 (cél) [3] | csak célérték: 99,9% [3] (F) | nem elérhető, „Inquire” [3] | – | – |
| **Quantinuum Helios**, ioncsapda (QCCD) | 98, all-to-all [16] | 2q 99,921%, 1q 99,9975% (blog, 2025-11-05) [16][17] (F); T1/T2 nincs megadva | **nem találtam** hallgatói ingyenes utat. A Guppy Access Program határideje 2026-09-07 volt, lejárt [19] (F). | HQC = 5 + C·(N1q + 10·N2q + 5·Nm)/5000 [5] (B) → **≈ 28 500 HQC** (57 · 5 + 2048 · (12 491 + 10 · 5 292 + 5 · 684) / 5000 = 28 478; a 684 = 57 · 12 mérés). Az HQC dollárára nem nyilvános („contact Quantinuum sales”) [5]. | `qnexus` + `pytket-qiskit` [45]; Azure |
| Quantinuum H2 | 56, all-to-all [18] | 2q „above 99.9%”, 1q „above 99.99%” [18] (F) | nincs; az Azure-on előfizetés: 125 000 $/hó 10 000 HQC-ért [5] (B) | ≈ 28 500 HQC, mint fent | Azure, `qnexus` |
| **AQT IBEX Q1**, ioncsapda | **12**, teljesen összekötött [20] (a 15 qubites pont nem fér rá) | 2q (98,7 ± 0,3)%, átlagos 2q-hiba 1,3% (0,9–1,8%), 1q (99,97 ± 0,01)%, szomszédos áthallás (1,0 ± 0,4)%; T1/T2 nincs megadva [20] (B) | AQT-től közvetlenül nincs. Az AQT oldala az Open Quantum ingyenes kreditjére mutat [21] (F). | Open Quantum: 57 × 0,18 + 116 736 × 0,0141 = **1 656 $** (50 $ ≈ 3 533 minta). AQT-tól közvetlenül 0,03 €/áramkör + 0,02 €/minta = **2 336 €** [21]. Braket: **2 760 $** [8]. Áramkörönként legfeljebb 2000 minta [9][21]. | `qiskit-aqt-provider` 2.0.2 [44]; Open Quantum; Braket |
| **IQM Garnet / Emerald**, szupravezető | 20 / 54, négyzetrács, hangolható csatolók [14][23] | Garnet: medián CZ 99,51% (Open Quantum-oldal [14], F). Emerald: medián 2q 99,5%, max. 99,85% (IQM-blog, 2025-08-05 [23], F). T1/T2: gyártói számot nem találtam. | **IQM Resonance Starter**: ingyenes, „Access to our latest QPUs (up to 1h)” [22] (B). Ugyanezen az oldalon a segédügynökök WebFetch-csel „up to 30 credits per month, based on availability”-t is láttak (F), és a 2025-07-10-i sajtó is ezt írta. A böngészőben ma csak az „(up to 1h)” látszott. Egy kredit értéke, és hogy kell-e bankkártya, nem nyilvános; az árlista bejelentkezés mögött van. | Open Quantum: Garnet 57 × 0,18 + 116 736 × 0,00087 = **112 $** (50 $ ≈ 25 áramkör × 2048), Emerald **122 $**. Braket: 186 $ / 204 $ [8]. Resonance pay-as-you-go: „starting at $0.30/sec” [22]; a gépidő nem ismert. | `iqm-client[qiskit]` [24]; Open Quantum; Braket |
| **Rigetti Cepheus-1-108Q**, szupravezető | 108, 12 db 9 qubites chiplet, négyzetrács [26] | medián 2q 99,5% (Rigetti, 2026-11-11, HPCwire-en olvasva [25], F); az Open Quantum-oldalon 99,1% és T1 25 µs, T2 10 µs [15] (F, nem gyártói) | nincs közvetlenül. Az Open Quantum 50 $-ja a teljes csomagot fedezi. | Open Quantum: 57 × 0,18 + 116 736 × 0,000255 = **40 $**. Braket: 57 × 0,30 + 116 736 × 0,000425 = **67 $** [8]. Azure: 0,02 $ / 10 ms végrehajtási idő [5]; a mintaidő nem ismert. | Open Quantum; `qiskit-braket-provider`; Azure (QIR) |
| QuTech **Quantum Inspire** Tuna-9 / Tuna-17, szupravezető | 9 / 17, ritka rács, „ninja-star” elrendezés [27][28] | **nincs hivatalos szám** (próbáltam: backends, transmons, kbase, FAQ, sajtó). Nem hivatalos oldal: a legjobb pár Bell-hűsége 93,5% (K). | **ingyenes, „no usage caps”** (The Quantum Insider, 2026-07-10 [31], F); „Quick and free registration” [27]. Hardveren egyszerre legfeljebb 3 job lehet sorban [30]. | 0 $. Hardveres job jellemzően 30–90 s [30]. A 12 qubit csak a Tuna-17-re fér. | `qiskit-quantuminspire` [32] |
| OQC Toshiko, szupravezető | 32 [33] | gyártói számot nem találtam; a cikkekben szereplő 2q-értékek csak kivonatból vannak (K) | nincs; „Apply for your account”, árlista nincs [33] (F) | nem számolható | nincs Qiskit-provider |
| **EuroHPC Quantum Access Pilot**: Piast-Q (ioncsapda, AQT), Euro-Q-Exa (IQM), VLQ, Lucy (fotonikus) | Piast-Q 20; Euro-Q-Exa 54; VLQ 24, csillag; Lucy 12 [36] | gyártói/üzemeltetői szám a Piast-Q-ra nincs publikálva (K) | **ingyenes, pályázattal**. Havi határidők, a következő **2026-12-01 10:00 CET**. Hozzáférés legfeljebb 2 héttel a határidő után, 3 vagy 6 hónapra [34][35] (F). Hogy egyedül pályázhat-e hallgató, nem találtam; valószínűleg Cinkler tanár úrnak kell beadnia (ez feltevés). | 0 $; az igényelhető QPU-órák csak egy képen vannak [34] | gépenként eltér |
| Semleges atom, kapualapú | – | – | **nincs elérhető**. A QuEra Aquila (Braket) és a Pasqal Fresnel (Azure, 3 000 €/QPU-óra [5]) analóg gép. Az Infleqtion Sqale-re a Superstaq oldalán Qiskit-útmutató van, de hozzáférési feltétel nincs [39]. Atom Computing: nyilvános elérést nem találtam. | – | – |
| Egyéb | – | – | Quandela Belenos (fotonikus, 12 qubit, OVHcloud [38]): ilyen mély áramkörre nem alkalmas. Alice & Bob Boson 4: „1 free hour every month” (K, nem ellenőrzött); macskaqubites tesztchip. | – | – |
| *Viszonyítás: ibm_kingston*, szupravezető | 156, heavy-hex | a gyűrűn átlagos CZ-hiba 0,200%, átlagos kiolvasási hiba 1,33% (a 11-19 16:30-as futáskor mentett, valójában 2026-11-19 01:06-os kalibrációs pillanatképből) | Open Plan: 10 perc / 28 nap (a 11-18-i jegyzet szerint) | a 3. futás 42 s volt | natív |

### 1b. Aggregátorok és kreditprogramok

| Út | Mit ad ingyen | Kártya? Pályázat? Ki jogosult? | Megjegyzés |
|---|---|---|---|
| **Open Quantum** [10][12] (B) | „$50 of quantum compute free at signup, no credit card”. Spark-kredit, 90 naponta megújul, 90 nap után lejár. Ajánlásonként +50 $. | Kártya nem kell, pályázat nem kell. Regisztrációkor az országot és azt kérik, hogy magánszemély, hallgató/oktató vagy cég vagy-e. A fiókot az USA Consolidated Screening Listjével vetik össze, a szankcionált országokban nem elérhető („students … in nearly every country can sign up”, frissítve 2026-08-26 [46]) (B). | Csak a Public Compute-on fut, amely „approximately half the price”. A publikus jobok „aggregated, anonymized data” formában a hálózatot is segítik [10]. **Ezt László döntse el.** Egy job egy áramkör, és a pontos árat beküldés előtt ajánlatként adja vissza [12]. Gépek: IonQ Forte-1 és Forte Enterprise, AQT IBEX Q1, IQM Garnet és Emerald, Rigetti Cepheus (frissítve 2026-11-02 [13]). |
| **IonQ Research Credits** [4] (B) | „up to $10,000 in credits per accepted proposal” | Pályázat kell, folyamatosan beadható, a bírálat „no more than three business days”. „masters students” is jogosult; **Hungary** a listán van. Igazolás: a kari névsor, vagy egy PI / tanszéki levél. Fiók a beadáshoz nem kell. | A kupon 60 napon belül váltandó be, a kredit 12 hónapig él. Csak IonQ-gépre és a megadott projektre használható. Az IonQ Cloudon vagy partnerfelhőn fut. Köszönetnyilvánítás kell. |
| Amazon Braket [8] (F) | csak szimulátor: „one hour … per month for the first twelve months” | – | Minden QPU-ra 0,30 $ / task. Az IonQ-n hibacsökkentéssel legalább 2 500 minta kell taskonként [8]. |
| AWS Cloud Credit for Research [41] (F) | hallgatónak legfeljebb 5 000 $ | Pályázat kell, a bírálat 90–120 nap. MSc- és PhD-hallgató is jogosult. | Hogy Braket-QPU-ra költhető-e, az oldal nem írja. |
| **Azure Quantum** [5][7] (B) | **ma nem látok ingyenes keretet.** A kredit-GYIK (`azure-quantum-credits`) 2026-11-20-án minden nyelven a díjszabás oldalra irányít át. A díjszabás oldal (frissítve 2026-11-03) ingyenes kreditet nem említ. A régi „500 $ szolgáltatónként” ajánlat csak régi oldalakon és keresési kivonatokban szerepel. | – | IonQ, Quantinuum, Rigetti, Pasqal fizetősen |
| qBraid [40] (F) | QPU-kreditet nem ad (az ingyenes csomag 100 CPU-óra) | ellenőrzött hallgatónak −20% | „100 credits = $1”. Az IonQ Forte 8 kredit/minta (0,08 $). Az Open Quantum gépei qBraidből is elérhetők. |

**Az „≈ 17 800 $” levezetése** (Azure / IonQ-lista, Forte) [5][43]:
- **Képlet és árak:** költség = m + 0,0001645 $·N1q·C + 0,001121 $·N2q·C, ahol C a minták száma, m pedig a programonkénti minimum. Az m hibacsökkentés nélkül 25,79 $, hibacsökkentéssel 168,20 $.
- **A csomag kapuszámai:** natív ZZ-vel ΣN1q ≈ 12 491, ΣN2q = 5 292.
- **A kapukra jutó rész:** 2048 · (12 491 · 0,0001645 + 5 292 · 0,001121) ≈ 16 358 $.
- **A minimum:** 57 · 25,79 $ ≈ 1 470 $.
- **A minimum értelmezése:** az oldal az m-et hozzáadja, de „minimum price”-nak hívja. Ha csak alsó korlát, a végösszeg kb. 16 400 $.
- **Ellenőrzés:** az IonQ saját doksijának példája (1000 minta, 400 1q-, 150 2q-kapu → 233,95) ugyanezekkel a díjtételekkel számol [43].

---

## 2. Melyik lenne jobb ennél az áramkörnél, és miért

### 2a. Az egyszerű modell, és hogy az IBM-en működik

**Érvényes arány ≈ R · G**, ahol:
- **R = (1 − ε_ki)^12:** mind a 12 qubitet jól olvassuk ki;
- **G = (1 − ε_2q)^N:** egyik kétqubites kapu sem hibázik.

Minden hibát érvénytelennek veszünk, az egyqubites hibát, a várakozást és az áthallást pedig külön nem számoljuk. A két egyszerűsítés ellentétes irányba hat.

**Ellenőrzés a 3. futáson** (a kingstoni gyűrű kalibrációja, a 11-19 16:30-as futáskor mentett, valójában 01:06-os pillanatkép: ε_2q = 0,200%, ε_ki = 1,33%, R = 0,851):

| | csak W | r = 1 | r = 2 | r = 3 | r = 4 | r = 6 |
|---|---|---|---|---|---|---|
| N (CZ) | 40 | 147 | 269 | 393 | 522 | 807 |
| modell | 78,6% | 63,4% | 49,7% | 38,7% | 29,9% | 16,9% |
| mért | 77,9% | 59,2% | 45,5% | 37,9% | 27,3% | 18,3% |

A modell 4,25 százalékponton belül van. Az IBM-en ez részben szerencse: a várakozás és az áthallás okozta többlethibát kb. kiegyenlítik azok a hibák, amelyek után a minta érvényes marad. Más gépre ezért csak nagyságrendi becslés.

### 2b. Mikor éri meg a SWAP nélküli gép? (break-even)

Ennyi kétqubites hiba alatt jobb az érvényes arány a kingstonon mértnél:

| Összeköttetés | r = 3 (mért 37,9%) | r = 6 (mért 18,3%) |
|---|---|---|
| all-to-all, natív ZZ (N = 124 / 232), SPAM 0,5% | **ε_2q < 0,73%** | < 0,70% |
| all-to-all, CZ (N = 160 / 304), R = 1 | < 0,60% | < 0,56% |
| négyzetrács, CZ (N = 264 / 532), R = 1 | < 0,37% | < 0,32% |

**A SWAP-ok elhagyása kb. 3-szoros kapuhiba-többletet bír el, többet nem.**

### 2c. Becslés gépenként

A gyártó saját átlagos RB-hibájával számoltam. Ahol nincs publikált kiolvasási szám, ott R = 1, tehát az érték felső becslés. Az IonQ-nál R = 0,995^12 = 0,942.

| Gép (ε_2q, N) | érvényes r = 1 | r = 3 | r = 6 | nyers P(opt) felső becslése (érvényes × ideális) r = 3 / r = 6 |
|---|---|---|---|---|
| ibm_kingston, **mért** | 59,2% | 37,9% | 18,3% | mért: 4,83% / 2,97% |
| **IonQ Forte** (0,4%, natív ZZ) | 76% | **57%** | **37%** | 9,2% / 9,2% |
| IonQ Forte (0,4%, CX-bázis) | 73% | 50% | 28% | 8,0% / 6,9% |
| **Quantinuum Helios** (0,079%) | ≤ 96% | **≤ 91%** | **≤ 83%** | ≤ 14,6% / ≤ 20,7% |
| Quantinuum H2 (0,1%) | ≤ 95% | ≤ 88% | ≤ 79% | ≤ 14,2% / ≤ 19,7% |
| AQT IBEX Q1 (1,3%) | ≤ 51% | **≤ 20%** | ≤ 5% | ≤ 3,2% / ≤ 1,2% |
| IQM Garnet (0,49%, rács) | ≤ 63% | ≤ 27% | ≤ 7% | ≤ 4,4% / ≤ 1,8% |
| Rigetti Cepheus (0,5% / 0,9%, rács) | ≤ 62% / 43% | ≤ 27% / 9% | ≤ 7% / 1% | ≤ 4,3% / ≤ 1,7% |

Az ideális P(opt) az 5 példányon: r = 1: 8,5%, r = 3: 16,1%, r = 6: 24,8%.

**Mit jelent ez:**
- **IonQ Forte:**
  - Az érvényes arány r = 3-on kb. másfélszeres, r = 6-on kb. kétszeres lenne a kingstonhoz képest.
  - A nyers P(opt) kb. 6,5–9% lenne natív ZZ-fordítással. Az IBM-en a mért nyers érték a felső becslés 0,7–0,8-szerese volt, ebből jön az alsó érték. CX-bázisú fordítással ugyanez a szorzó 5–6,4%-ot ad.
    - A 6,25%-os triviális alapvonalnak tehát **a határán** van, natív ZZ-fordítással valószínűleg fölötte. A kingstonon ez egyik mélységen sem sikerült.
  - Utószűrve az ideálishoz közelebb kerülne: r = 6-on a kingstoni 16,2% és az ideális 24,8% között.
- **Quantinuum:** a legjobb hely. r = 6-on is kb. 80% érvényes arány, nyersen kb. 15–20% P(opt). Ingyen viszont nem elérhető.
- **AQT, IQM, Rigetti, Quantum Inspire:** a becslés szerint a kingstonnál rosszabbak vagy hasonlók.
  - Az AQT-n a SWAP-ok hiányát elviszi az 1,3%-os kapuhiba és az 1%-os szomszédos áthallás.
  - Az IQM-en és a Rigettin a rács jobb a heavy-hexnél, de nem eléggé. A T1 kb. 25 µs (Rigetti, Open Quantum-adat), ami a kingstoni ~200 µs töredéke. Ezért a várakozás ott jobban fáj.
  - A Tuna-17-re nincs hivatalos hűség. A szögek π/36 (5°) lépésben kerekednek [29]: a β = 0,15 rad-os első réteg szöge akár 29%-kal is elcsúszhat.
- **Klasszikus előnyt egyik gép sem hoz.** A Quantinuum becsült 15–20%-a is messze van az 1-opt lokális keresés 35,8%-ától. Ez a mérés a hardverek minőségét és a felírás zajtűrését hasonlítaná össze.

### 2d. Amit a modell nem fog meg (ionos gépeken)

- **A várakozás itt mást jelent:**
  - Az IBM-en a várakozás főleg T1-lecsengéssel rontott, 1/100–1/170 µs közötti, a várakozás hosszától függő rátával (nem egyetlen exponenciális), és ez a regiszter súlyát változtatja.
  - Az ionoknál T1 10–100 s [1]. Az áramkör hossza viszont ms-os nagyságrend: az Aria kapuidejével (2q 600 µs, 1q 135 µs [6]; a Forte saját oldala kapuidőt nem ad) az r = 3 sorosan kb. 0,1 s. A lecsengés így ≤ 1%-ot visz.
  - A T2 ~1 s mellett a fázisvesztés kb. 10% nagyságrendű lehet. Ez a súlyt nem rontja, de az érvényes mintákon belül a P(opt)-ot igen.
- **Az RB-számok optimisták:** a teljes áramkör közbeni áthallást és a várakozást nem tartalmazzák. Az AQT-nél az áthallást külön meg is adják (1%).
- **Hibacsökkentés:**
  - Az IonQ saját felhőjén a debiasing 500 minta fölött alapból be van kapcsolva [43]. A `qiskit-ionq`-ban `debiasing=True/False` [42].
  - Az Open Quantum doksijában erről nem találtam semmit.
  - A kingstoni nyers számokkal csak kikapcsolt hibacsökkentés mellett lehet összevetni.

---

## 3. Javaslat

**1. Gyors, ingyenes próba az IonQ Forte-1-en, az Open Quantum 25 kredites keretéből**
- **Mit futtass:** az 1013-as példányon KM r = 3 (300 minta) és „csak W” (200 minta), ugyanazokkal a szögekkel, mint a kingstonon.
  - Ára 15 + 10 = **25 kredit**, ennyi a teljes ingyenes keret (2026-11-20).
  - Az árat az Open Quantum kalkulátora és a `--quote` árajánlata adja: 1 kredit = 1 $, jobonként felfelé kerekítve. A Public már a felezett ár (499 minta: Public 25, Private 49 kredit).
  - A binomiális hiba 300 mintánál ±2,9, 200 mintánál ±2,3 pont.
- **Mihez hasonlítsd:** ugyanennek a példánynak a kingstoni, twirling nélküli számaihoz (`results_hw3/hw/runs/submit_20261119_163012/result_J4_notwirl12__dbvhc14ii22c73ckdgj0.json`):
  - csak W: érvényes 78,2%;
  - KM r = 3: érvényes 38,7%, nyers P(opt) 6,15%, utószűrt 15,9%, ideális 18,4%.
- **Mi várható és mi a hibája:**
  - A becslés szerint az érvényes arány kb. 88% (csak W) és kb. 57% (r = 3).
  - 500 mintánál az érvényes arány binomiális hibája kb. 2,2 pont, így a kb. 19 pontos különbség egyértelműen látszana. **A teszt tehát az érvényes arányt dönti el.**
  - A nyers P(opt) hibája kb. 1,3 pont. Ebből a 6,25%-os alapvonal átlépése még nem dönthető el.
- **Hibacsökkentés:** az IonQ felhőjén a debiasing 500 mintától alapból bekapcsol [43]. Az Open Quantum Forte-1 job-sémájában nincs rá kapcsoló, ezért jobonként 500 alatt maradunk.
- **Szimulátorok:** az Open Quantum szimulátorai (Qiskit Aer, Cirq, PennyLane, Quantum Rings) ingyenesek, de ideálisak. Csak a beküldési út ellenőrzésére jók (`--sim`).
  - Az IonQ saját `forte-1` zajmodellje ingyenes, de közvetlen IonQ Cloud-fiók kell hozzá, és legfeljebb 29 qubitig fut (docs.ionq.com/features/simulation-with-noise-models).
  - Az IonQ szerint ez közelítés, amely nem jósolja meg, sikerül-e egy adott áramkör a gépen.
- **A beküldő szkript:** `results_oq1/run_openquantum_ionq.py`, az előre rögzített jóslattal (`results_oq1/predictions_oq1.md`).
  - Lépések: `--selftest` → `--inspect` → `--sim` → `--quote` → `--submit` → `--fetch`.
  - Kreditet csak a `--submit` használ, és az is csak az árajánlat után, „igen”-re.
- **Az első lépések, ezeket László végezze, én nem regisztráltam:**
  1. Regisztráció az openquantum.com-on (kártya nem kell). Előtte olvasd el a Terms of Use-t és a Privacy Policyt, mert a publikus jobok adatait anonimizálva felhasználják [10].
  2. A portálon SDK-kulcs (`OPENQUANTUM_CLIENT_ID`, `OPENQUANTUM_CLIENT_SECRET`).
  3. `pip install "openquantum-sdk[qiskit]"` (core 1.2.2 + Qiskit-plugin 1.1.2 [47]; a marketingoldal ugyanezt `openquantum-sdk-qiskit` néven írja [11]), majd `OpenQuantumService().return_backend("ionq:forte-1")`.
  4. Először az ingyenes szimulátoron (`ibm:qiskit`) futtasd, és nézd meg a beküldés előtti árajánlatot [12].
  5. Derítsd ki, hogy a hibacsökkentés (debiasing) kikapcsolható-e, és az legyen kikapcsolva.
- **Más, ugyanebből a 50 dollárból:** a teljes 57-es csomag a Rigetti Cepheuson kb. 40 $-ba kerülne, és összevetné a négyzetrácsot a heavy-hexszel. A becslés szerint viszont nem lesz jobb a kingstonnál, ezért csak másodiknak érdemes.

**2. Ha a próba igazolja a becslést: IonQ Research Credits** [4]
- **Mit kérj:**
  - Egy szűkített csomagot: 5 példány × {csak W, KM r = 1, 3, 6} + 5 kiolvasás-kalibráló áramkör = 25 áramkör × 1024 minta. Ennél a nyers P(opt) hibája ~0,9 pont.
  - Ára kb. **2 060 $** a Braketen, kb. **4 000 $** az IonQ gate-shot listaárán. Kérj 5 000 $-t.
  - A teljes 57 × 2048-as csomag csak a Braket mintánkénti árán fér bele a 10 000 $-ba (9 356 $), az IonQ saját felhőjén (kb. 17 800 $) nem.
- **Az első lépés:** László kitölti a pályázati űrlapot (ionq.com/programs/research-credits/application, a díjkalkulátor ott van).
  - Témakör: „Evaluation or comparison between hardware platforms”.
  - Igazolásnak Cinkler tanár úr kari névsor-bejegyzése vagy levele kell; érdemes őt társpályázónak felvenni.
  - A bírálat legfeljebb 3 munkanap.

**Amit nem javaslok most**
- **AQT IBEX Q1:** drága (kb. 1 650 $), és a becslés szerint rosszabb a kingstonnál.
- **IQM és Rigetti:** rács + 99,5% → rosszabb. Az IQM Resonance Starter („up to 1h”) ingyenes összevetésnek jó lehet, de a kredit értéke nem nyilvános.
- **Quantum Inspire:** nincs hűségadat, és a szögek kerekednek.
- **Quantinuum:** ez lenne a legjobb, de ingyenes út nincs. A szűkített csomag is kb. 6 200 HQC lenne; ehhez intézményi megkeresés kellene.
- **EuroHPC (Piast-Q):** csak pályázattal, és a hűség nem publikált. Ha az AQT IBEX-szintjén van, rosszabb a kingstonnál. A december 1-jei határidő csak akkor érdekes, ha a szakdolgozathoz kell.

---

## Források

B = beépített böngészőben magam olvastam; F = WebFetch (segédügynök); K = csak keresési kivonat. Minden megnézés 2026-11-20; dátum nélküli oldal, ha nincs más jelölve.

1. IonQ Forte, specifikációk: https://ionq.com/quantum-systems/forte (B)
2. IonQ Forte Enterprise: https://ionq.com/quantum-systems/forte-enterprise (F)
3. IonQ Tempo: https://ionq.com/quantum-systems/tempo (F)
4. IonQ Research Credits, Call for Proposals és GYIK: https://ionq.com/programs/research-credits/call-for-proposals (B); űrlap: https://ionq.com/programs/research-credits/application
5. Azure Quantum díjszabás (IonQ, Quantinuum, Rigetti, Pasqal), utolsó frissítés 2026-11-03: https://learn.microsoft.com/en-us/azure/quantum/pricing (B)
6. Azure IonQ provider (Aria-adatok, target-nevek), frissítve 2026-08-29: https://learn.microsoft.com/en-us/azure/quantum/provider-ionq (F)
7. Azure Quantum Credits GYIK, átirányít a díjszabásra: https://learn.microsoft.com/en-us/azure/quantum/azure-quantum-credits (B)
8. Amazon Braket díjszabás: https://aws.amazon.com/braket/pricing/ (F)
9. Braket kvóták (AQT ≤ 2000 minta/task): https://docs.aws.amazon.com/braket/latest/developerguide/braket-quotas.html (F)
10. Open Quantum díjszabás és ingyenes keret: https://www.openquantum.com/pricing (B)
11. Open Quantum Qiskit plugin: https://www.openquantum.com/frameworks/qiskit (B)
12. Open Quantum Credits & Pricing doksi: https://docs.openquantum.com/concepts/credits/ (B)
13. Open Quantum backendlista, frissítve 2026-11-02: https://docs.openquantum.com/concepts/backends/ (B)
14. Open Quantum IQM-oldal (Garnet 99,51%): https://www.openquantum.com/providers/iqm (F)
15. Open Quantum Rigetti-oldal (Cepheus 99,1%, T1/T2): https://www.openquantum.com/providers/rigetti (F)
16. Quantinuum Helios-bejelentés, 2025-11-05: https://www.quantinuum.com/blog/introducing-helios-the-most-accurate-quantum-computer-in-the-world (F)
17. Quantinuum Helios termékoldal: https://www.quantinuum.com/products-solutions/quantinuum-systems/helios (F)
18. Quantinuum H2: https://www.quantinuum.com/hardware/h2 (F)
19. Quantinuum Guppy Access Program: https://www.quantinuum.com/guppy-on-quantinuum-systems (F)
20. AQT IBEX Q1: https://www.aqt.eu/products/ibex-q1/ (B)
21. AQT felhőhozzáférés és árak: https://www.aqt.eu/?p=7372 (F)
22. IQM Resonance csomagok: https://www.iqm.tech/products/iqm-resonance/ (B); az árlista bejelentkezés mögött van: https://resonance.iqm.tech/pricing (B)
23. IQM Emerald blog, 2025-08-05: https://iqm.tech/blog/new-on-iqm-resonance-iqm-emerald-almost-3x-qubits-for-the-same-reliable-quality/ (F)
24. IQM Qiskit-útmutató: https://docs.iqm.tech/iqm-client/user_guide_qiskit.html (F)
25. Rigetti Q3 2026 sajtóközlemény, 2026-11-11 (HPCwire-en): https://www.hpcwire.com/off-the-wire/rigetti-releases-q3-2026-financial-results-reports-improved-fidelity-on-108-qubit-system/ (F)
26. Braket Rigetti-oldal (Cepheus felépítés): https://aws.amazon.com/braket/quantum-computers/rigetti/ (F)
27. Quantum Inspire backendek: https://www.quantum-inspire.com/backends/ (F)
28. Quantum Inspire transmonok: https://www.quantum-inspire.com/backends/transmons/ (F)
29. Tuna operational specifics (π/36 kerekítés, csak CZ): https://www.quantum-inspire.com/kbase/tuna-operational-specifics/ (F)
30. Quantum Inspire GYIK (3 job a sorban, 30–90 s): https://www.quantum-inspire.com/faq/ (F)
31. The Quantum Insider a Tuna-17-ről, 2026-07-10: https://thequantuminsider.com/2026/07/10/quantum-inspire-adds-new-open-architecture-quantum-processor-tuna-17/ (F)
32. qiskit-quantuminspire doksi: https://qutech-delft.github.io/qiskit-quantuminspire/getting_started/submitting.html (F)
33. OQC Cloud: https://oqc.tech/access/oqc-cloud/ (F)
34. EuroHPC Quantum Access Pilot pályázati oldal, 2026-06-25: https://www.eurohpc-ju.europa.eu/eurohpc-ju-call-proposals-quantum-access-pilot-mode_en (F)
35. EuroHPC-bejelentés, 2026-06-25: https://www.eurohpc-ju.europa.eu/eurohpc-ju-opens-access-its-quantum-computers-2026-06-25_en (F)
36. EuroHPC kvantumgépek: https://eurohpc-ju.europa.eu/eurohpc-quantum-computers/our-quantum-computers_en (F)
37. Piast-Q avatás (AQT, 20 qubit, all-to-all), 2025-06-23: https://www.eurohpc-ju.europa.eu/inauguration-piast-q-leap-european-quantum-computing-2025-06-23_en (K)
38. OVHcloud QPU-k (Quandela Belenos): https://www.ovhcloud.com/en-ca/public-cloud/qpu/ (F)
39. Superstaq / Infleqtion Sqale: https://superstaq.readthedocs.io/en/latest/optimizations/sqale/sqale.html (F)
40. qBraid díjszabás: https://qbraid.com/pricing, https://docs.qbraid.com/v2/home/pricing (F)
41. AWS Cloud Credit for Research: https://aws.amazon.com/government-education/research-and-technical-computing/cloud-credit-for-research/ (F)
42. qiskit-ionq: https://github.com/qiskit-community/qiskit-ionq (F)
43. IonQ job cost és debiasing: https://docs.ionq.com/guides/job-cost-and-usage (F)
44. qiskit-aqt-provider 2.0.2: https://pypi.org/project/qiskit-aqt-provider/ (F)
45. qnexus: https://pypi.org/project/qnexus/ (F)
46. Open Quantum Export Compliance, frissítve 2026-08-26: https://www.openquantum.com/compliance (B)
47. Open Quantum Qiskit plugin, telepítés és hitelesítés: https://docs.openquantum.com/qiskit-plugin/getting-started/ (B); backend-beállítások: https://docs.openquantum.com/qiskit-plugin/backends-targets/ (B); `auto_approve_quote`: https://docs.openquantum.com/core-sdk/job-submission/ (B); csomag: https://pypi.org/project/openquantum-sdk/ (B)

**Nem találtam, pedig több úton kerestem:**
- egy IQM-kredit értékét;
- az IQM, az AQT és a Piast-Q gyártói T1/T2-értékeit;
- a Tuna-gépek hűségét;
- az OQC árait;
- a Quantinuum HQC-dollárárát;
- a Forte kapuidejét;
- azt, hogy az Open Quantumon az IonQ-jobokon be van-e kapcsolva a debiasing.

**Az `onlab_oldal.html`** „Hol futtatható valós gépen” táblázatát ugyanezekkel a számokkal frissítettem (2026-11-20).
