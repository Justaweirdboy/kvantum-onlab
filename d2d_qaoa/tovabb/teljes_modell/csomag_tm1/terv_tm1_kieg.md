# Kiegészítés a tm1-tervhez (terv_tm1_kieg.md)

2026-11-30, a szülő session kérésére. A `terv_tm1.md` (`026fe921…`) 05:43:03-kor már hash-elve volt, ezért nem írom át; ez a fájl kiegészíti.

Mikor készült:
- az áramkörépítéssel párhuzamosan: íráskor (05:44) a `qpy\` mappa üres volt, a hash-eléskor már részben elkészült. Az áramköröket nem néztem meg, és e fájl számai nem függnek tőlük; a T(4,4) M1-tesztsorokból és a `costs_tm1.json`-ból valók;
- a csomag M1-jóslata (13. futás kalibrációja) előtt;
- minden tm1-hardveradat előtt.

A döntési szabály (párosított kétoldali t-próba, α = 5%, három kimenet, teljesség) **változatlan**. Hash: `terv_tm1_kieg.sha256`.

## 1. A fő próba pontossága (2 × 86, 624 lövés, ≤ 40 s)

**Szórás.** σ_Δ² = σ_b² + σ_shot².
- σ_b = 0,708 pont, a T(4,4) M1-teszt Δ_i példányközi szórása.
- σ_shot = 0,592 pont, binomiális lövészaj P ≈ 1,10%-nál, 624 lövéssel.
- Így σ_Δ = 0,923 pont.

| | N = 86 (elsődleges) | N = 43 (4 × 43-as változat) |
|---|---|---|
| SE | 0,100 pont | 0,141 pont |
| 95%-os CI félszélessége | ±0,198 pont | ±0,284 pont |
| MDE (80%) | 0,28 pont | 0,40 pont |

**Összevetés a szükségességi sávval** ([−0,13; +0,11] pont, szélessége 0,24 pont).
- A várható CI szélessége (0,40 pont) nagyobb a sávnál.
- Ha a mért átlag a [−0,09; +0,07] pont tartományba esik, a CI az egész sávot lefedi. Az M1 szerinti Δ ≈ 0 mellett ennek esélye kb. 57%.
- **Ebben az esetben a jelentés szó szerint kimondja: „a sáv előjelét ez a futás nem tudja eldönteni”.**

## 2. Második, előre rögzített pontjóslat: a CZ-túlélési görbe

**Forrás:** `kodolas_8q\cz_gazdasagossag.md` (utólagos, leíró illesztés a 8 qubites karokon). Túlélés ≈ 0,64 · 0,9989^CZ.

**Számítás:** a jóslat az ideális P(opt) és a túlélés szorzata, példányonként, a 30 T(4,4) M1-tesztpéldány ideális értékeivel. A túlélés c 840 CZ-nél 0,2539, d 854 CZ-nél 0,2500.

| jóslat | P_c | P_d | Δ | σ_b | σ_Δ | erő, N = 86 | erő, N = 43 |
|---|---|---|---|---|---|---|---|
| M1 (13. futás kalibrációja a csomag ISA-ján; ez a `predictions_tm1.json`-ban lesz) | ~1,10% | ~1,11% | ≈ 0 | 0,708 | 0,923 | ≈ 5% (α) | ≈ 5% |
| görbe | 1,78% | 1,43% | **+0,35 pont** | 1,01 | 1,24 | 73% | 43% |
| görbe × 0,7 (a 12 qubites one-hot kar a görbe alatt volt) | 1,25% | 1,00% | **+0,24 pont** | 0,71 | 0,93 | 67% | 39% |

Ugyanez az M1-szórással (σ_Δ = 0,923): az erő N = 86-nál +0,24 pontnál 66%, +0,35 pontnál 94%; N = 43-nál 38%, illetve 68%.

**Ellentmondás, amelyet a gép tesztel.**
- Azonos CZ-szám mellett a görbe a KM ideális 1,22-szeres előnyét megtartaná.
- Az M1 0,99-szeres arányt ad.
- A gép nem a két jóslat közül választ (ezt a döntési szabály nem kéri), hanem a mért Δ-t a CI-vel mindkettő mellé teszi.

## 3. Az eredmény olvasata (leíró, a döntési szabályon kívül)

A jelentés mindig közli a következőket:
- a mért Δ-t és a 95%-os CI-t;
- tartalmazza-e a CI a 0-t (M1);
- tartalmazza-e a +0,24 és a +0,35 pontot (görbe);
- tartalmazza-e az egész szükségességi sávot.

Esetek:
- **„nincs kimutatható különbség” esetén:**
  - ha a CI a +0,24 pontot sem tartalmazza, a görbe jóslatát ez a futás nem támogatja;
  - ha mindkét pontjóslatot tartalmazza, a futás a kettő között nem tesz különbséget.
- **„a KM jobb” vagy „a büntetőtagos jobb” esetén:** ugyanezek az összevetések, változatlanul.

Ekvivalencia-szabályt nem vezetek be. A „nincs kimutatható különbség” nem jelenti, hogy a két kar egyforma.
