# Kiolvasási hiba korrekciója a meglévő hardveres eredményeken, előre rögzített terv

Készült minden korrigált szám kiszámolása előtt; a hash-e a `terv.sha256`-ban. 0 s QPU: csak helyi számolás a meglévő countsokból, hardver, QiskitRuntimeService és hitelesítő adat nélkül. Az utólagos változtatás csak egy külön `terv_kieg.md`-ben lehet, ez a fájl nem módosul.

## Kérdés

Mennyit változtat a tenzorált kiolvasási korrekció a négy meglévő job nyers P(opt)-ján és érvényes arányán, és ugyanaz az előre rögzített szabály más címkét ad-e a korrigált példányértékeken?

## Mit láttam már, a terv előtt

- A négy job nyers kiértékelését (`eval_stdout.txt`): 8q2 D1 6,06% [5,75; 6,37] → NEM DÖNTHETŐ, D2 +1,99 pont [1,73; 2,26]; 8q3 Δ = +1,72 [1,02; 2,42]; 8q4 Δ = 1,66 / 1,50 / 1,80 pont; 10. futás c8 7,25%, c8 − a12 +2,34 pont.
- A SPAM-pubok néhány kulcsát: a 10. futásban a csupa 0 kulcs 428/512, a csupa 1 kulcs 399/512; a 11. futásban 446/512 és 406/512. Ebből durván 10–15%-os felfelé korrekció várható egy 8 bites célállapotra, ami a 6,06%-ot a 6,25% fölé tolhatja. Ezt ezért előre rögzítem lent („Mi számít következtetés-változásnak”).
- Korrigált számot nem számoltam, a SPAM-ból mátrixot nem becsültem.

## Adatok (csak olvasás)

| futás | job | counts | manifest | kiértékelő |
|---|---|---|---|---|
| 10. | `dc67j95s2omc738hknvg` | `csomag\runs\fetch_…\counts_8q.json` | `csomag\circuits_manifest.json` | `eval8.py` |
| 11. (8q2) | `dc68dbqnj2vs73dmemlg` | `csomag2\runs\fetch_…\counts_8q2.json` | `circuits_manifest_8q2.json` | `eval8q2.py` |
| 12. (8q3) | `dc69eklhdvas73bs4npg` | `csomag3\runs\fetch_…\counts_8q3.json` | `circuits_manifest_8q3.json` | `eval8q3.py` |
| 13. (8q4) | `dc6aj6mq4uuc73abamk0` | `csomag4\runs\fetch_…\counts_8q4.json` | `circuits_manifest_8q4.json` | `eval8q4.py` |

A kalibráció a jobok saját `job_meta.json`-jából (`calibration_at_job_time`). A dekódolást (`valid_of`) és a nyers kiértékelést (`evaluate`) a kiértékelő modulokból importálom, fájlútvonal alapján, módosítás és `--out` nélkül.

## Elsődleges módszer

- **Mátrix:** jobonként egy, a job saját `spam12_zeros` és `spam12_ones` pubjaiból (2 × 512 lövés). Jobok között nincs összevonás.
  - Qubitenként p01(q) = P(1-et olvas | 0 előkészítve), a zeros pubból; p10(q) = P(0-t olvas | 1 előkészítve), a ones pubból. A 12 bites SPAM-kulcsot qubitenként marginalizálom.
  - A_q = [[1 − p01, p10], [p01, 1 − p10]], az oszlop az előkészített, a sor a mért érték; a teljes modell ⊗_j A_{q_j} (qubitenként független, tenzorált).
- **Bitsorrend:**
  - A SPAM clbit → fizikai qubit térképét a qpy-ból olvasom (várt: [52, 53, 55, 71, 72, 74, 58, 73, 75, 51, 54, 59]).
  - Az áramkörök clbit j-je a manifest `measured_physical_qubits[j]`-je; ezt is a qpy-val ellenőrzöm.
  - A kulcs jobbról j. karaktere a j. clbit. Eltérésnél a szkript leáll.
- **Áramkörönként** a saját `measured_physical_qubits` szerinti A_q-kat használom. A c8 és a b8 részben más fizikai qubiteken mér; az a12 12 qubiten, a c8, b8 és d8 8 qubiten.
- **A P(opt) korrekciója (elsődleges becslő):** a célállapot pontos korrigált valószínűsége, vagyis a tenzorált inverzzel kapott kvázi-eloszlás opt komponense:
  P_korr(opt) = Σ_x Π_j (A_{q_j}⁻¹)[opt_j, x_j] · p̂(x).
  - Lineáris és levágás nélküli: a negatív példányérték is megmarad, mert a becslő a mátrix adott értéke mellett torzítatlan.
  - A negatívak kezelése az elsődleges becslőben tehát: **nincs vágás és nincs vetítés.**
- **Korrigált érvényes arány:** a kvázi-eloszlás összege az érvényes halmazon (lineáris, a dekóder `valid_of`-ja szerint).
- **Korrigált utószűrt P(opt):** P_korr(opt) / érvényes_korr; csak leíró.
- **Szorzó:** a korrigált karátlag osztva a nyers karátlaggal, nem a példányonkénti arányok átlaga. Ugyanígy az érvényes arányra.

## Érzékenységi változatok (nem elsődlegesek)

- **V1, vetítés:** a teljes kvázi-eloszlást a legközelebbi valószínűségi eloszlásra vetítem: euklideszi vetítés a szimplexre, a Smolin–Gambetta–Smith (2012) eljárás diagonális esete. Ennek az opt komponense és érvényes összege. Ez várhatóan lefelé húz, és a 8 és 12 bites karon eltérő mértékben.
- **V2, másodlagos módszer (kalibráció):** p01 = p10 = `readout_error`, a job saját `job_meta.json`-jából.
- **V3, kalibráció, aszimmetrikus:** p01 = `prob_meas1_prep0`, p10 = `prob_meas0_prep1`, ugyanonnan.
- A változatokon ugyanazok a próbák futnak; a címke-összevetés ezekre is leíró.

## A SPAM-becslés bizonytalansága

- A mátrix egy jobon belül minden példányra közös. A hibája N-nel nem csökken, és a t-intervallumban nincs benne. A fő táblák t-intervallumai a mátrix pontbecslésére feltételesek.
- **Bootstrap:** a két SPAM-hisztogramot multinomiálisan újramintavételezem (512–512 lövés), B = 2000, mag 20261130 (`numpy.random.default_rng`).
  - Replikációnként: új mátrixok, új korrigált példányértékek, és ugyanazok a statisztikák.
- **Jelentem:**
  - a szorzó, a korrigált átlagok és különbségek 2,5–97,5%-os percentilisét;
  - szabályonként a replikációk arányát, amelyekben a szabály a korrigált értékeken ugyanazt a címkét adja, mint a korrigált pontbecslésen;
  - ugyanezt a nyers címkéhez képest.

## Statisztika: minden futáson a saját terv szabálya, a korrigált példányértékeken

- **10. futás (`eval8`, 3 példány):**
  - D1: a c8_r3 átlaga a 6,25%-hoz, egyoldali 95%-os z (1,6449), lövészajjal. A lineáris becslő áramkörönkénti varianciája (Σ_x w_x² p̂(x) − P_korr²) / n.
  - D2: c8 − a12 párosítva, SE = √(Σ var) / k, egyoldali 95%.
  - A D3-sávokat (modelljóslatok a nyers értékre) nem értékelem újra.
- **8q2 (N = 86):**
  - D1: a c8 átlaga a 6,25%-hoz, egyoldali 95%-os t-határok (df = 85).
  - D2: c8 − a12 párosítva, egyoldali 95%-os t.
- **8q3 (N = 86):**
  - D1a: c8 − b8, kétoldali 95%-os t.
  - D1b: a 90%-os t-intervallum a ±1,0 pontos sávban.
- **8q4 (N = 43):** a három párosított, kétoldali t-próba (c8 − b8_r6/r8/r10), Holm-korrekcióval, α = 5%.
- **Karonkénti tábla:**
  - a nyers és a korrigált átlag, egységesen kétoldali 95%-os t-CI-vel (a 10. futáson z, lövészajjal);
  - a szorzó, a nyers és a korrigált érvényes arány;
  - a horgony (c8 i1013) leíró sorként.
- **Alapvonal:** a korrigált c8 összevetése a 6,25%-kal minden futáson **csak leíró**.

## Mi számít következtetés-változásnak

- **Definíció:** ugyanaz az előre rögzített szabály a korrigált példányértékeken más címkét ad, mint a nyerseken. Ezt így jelentem: „a korrigált skálán a címke X lenne”. Leíró, és a bootstrap-arány mutatja, mennyire stabil.
- **Az előre regisztrált döntéseket ez nem írja felül.** A D1, D2, D1a/D1b és a Holm-ítéletek a nyers adaton rögzítettek maradnak. Különösen: a 8q2 D1 NEM DÖNTHETŐ marad akkor is, ha a korrigált alsó határ a 6,25% fölött van.
- **A korrigált érték nem „a gép teljesítménye”:** a gép a nyers eloszlást adja. A korrigált érték becslés arra, mit adnának a kapu- (és előkészítési) hibák önmagukban, kiolvasási hiba nélkül, a tenzorált modell mellett.

## A torzítás várt iránya (előre leírva, az adat dönt)

- **Bitszám:** a P(opt) szorzója a mért bitek számával nő (12 > 8). A c8/a12 arány ezért 1 felé mozdul.
  - A c8 − a12 pontkülönbség bármerre mozdulhat, mert a c8 alapértéke nagyobb: (m_c − 1)·c − (m_a − 1)·a.
- **Érvényes arány:**
  - a one-hot 12 bites kódot egyetlen bitbillenés is érvénytelenné teszi, a bin8-at csak a 11-es regiszter, ezért az a12 érvényes aránya várhatóan sokkal jobban nő, mint a c8-é;
  - a nyers D2-szerű összevetés tehát a kevesebb mért qubites kar javára torzít.
- **c8 kontra b8:** mindkettő 8 bites, és az opt kulcsban mindkettőben 4 darab 1-es van (bin8). A különbség csak a qubitenkénti kiolvasási hibák eltéréséből jöhet, várhatóan kicsi.

## Korlátok

- A zeros/ones pubok az előkészítés (reset) és az X-kapu hibáját is tartalmazzák, ezért a korrekció a tiszta kiolvasási hibát kissé túlkorrigálja.
- A SPAM egyszerre 12 qubitet olvas (az áthallás más lehet, mint 8 qubites méréskor), és csak a job elején fut (sodródás).
- A tenzorált modell nem kezeli a korrelált kiolvasási hibát. Leíró ellenőrzés: a SPAM-pubokban a mért P(csupa 0) és P(csupa 1) a tenzorált jóslathoz képest.
- A szivárgást (|2⟩) a modell nem kezeli külön.
- A korrekció a példányok közti szórást is nagyjából a szorzóval növeli, ezért a korrigált intervallumok szélesebbek.

## Ellenőrzések a korrigált számok előtt (a szkript leáll, ha bármelyik hibás)

1. A `terv.md` SHA-256-ja egyezik a `terv.sha256`-tal; a hash bekerül a `mitigacio.md`-be.
2. A kiértékelő modulok hash-ellenőrzése (`check_hashes`) lefut.
3. A nyers értékek pontosan visszajönnek a modulok `evaluate()`-jéből: áramkörönként 1e-12-re, és a döntési számok is (6,06 [5,75; 6,37]; +1,99; +1,72; 1,66 / 1,50 / 1,80; 7,25 és +2,34).
4. Egységmátrixszal a korrigált érték megegyezik a nyerssel (1e-12).
5. **Szintetikus oda-vissza próba,** 8 és 12 biten:
   - egy véletlen eloszlást egy olyan mátrixon tolok át, ahol egy qubit erősen aszimmetrikus, majd invertálok, és vissza kell kapnom a bemenetet (1e-10); ez a bitsorrend-hibát fogja meg;
   - a lineáris opt- és érvényes-súly egyezik a teljes kvázi-vektor megfelelő komponensével.
6. Futtatás `-B`-vel és `sys.dont_write_bytecode = True`-val; a végén ellenőrzöm, hogy a `csomag*` alatt nincs a futás kezdeténél újabb fájl, és nincs `__pycache__`.

## Kimenet

A `mitigacio\` mappában:
- `terv.md`, `terv.sha256`;
- `mitigacio.py`;
- `mitigacio.json` (minden szám);
- `mitigacio.log` (stdout);
- `mitigacio.md`: táblák, a címke-összevetés és egy 3 soros összefoglaló a beszámolóhoz.
