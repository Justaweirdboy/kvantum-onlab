# CZ-gazdaságosság: miért nyer a KM a gépen, ha ideálisan a mélyebb büntetőtagos jobb? (utólagos, leíró elemzés)

2026-11-30. Gépidő nélkül. A forrás a 11–13. futás (8q2, 8q3, 8q4) előre rögzített kiértékelésének `eredmeny_*.json` fájlja és a jóslatfájlok ideális értékei. **Ez nem előre rögzített döntés**, a futások saját döntéseit nem írja felül. Különböző napok és példányok átlagaiból számol.

## A túlélési arány (hardveres / ideális nyers P(opt)) karonként

| futás | kar | N | ideális | hardveres | arány | CZ | µs |
|---|---|---|---|---|---|---|---|
| 8q2 | c8_r3 (KM) | 86 | 14,42% | 6,06% | 0,42 | 282 | 13,4 |
| 8q2 | a12_r3 (12 qubites one-hot KM) | 86 | 14,42% | 4,07% | 0,28 | 393 | 16,0 |
| 8q3 | c8_r3 (KM) | 86 | 14,55% | 6,96% | 0,48 | 282 | 13,4 |
| 8q3 | b8_r6 (büntetőtagos) | 86 | 13,57% | 5,24% | 0,39 | 444 | 18,7 |
| 8q4 | c8_r3 (KM) | 43 | 14,69% | 6,93% | 0,47 | 282 | 13,4 |
| 8q4 | b8_r6 | 43 | 13,34% | 5,28% | 0,40 | 444 | 18,7 |
| 8q4 | b8_r8 | 43 | 17,55% | 5,43% | 0,31 | 604 | 24,2 |
| 8q4 | b8_r10 | 43 | 20,88% | 5,13% | 0,25 | 764 | 29,8 |

## Egyszerű illesztés a 8 qubites (bináris kódú) karokon

Súlyozott log-lineáris illesztés, 7 pont:

- **túlélés ≈ 0,64 · 0,9989^CZ**;
- a paraméterek közelítők: az illesztő szkript nincs mentve, és a súlyozástól függően A = 0,63–0,66, az alap 0,9987–0,9989 (840 CZ-nél a túlélés 0,23–0,25) [javítva 2026-11-30, a független átnézés után];
- a maradék legfeljebb ±0,035;
- az időtartammal (µs) ugyanilyen jó az illesztés, mert ezeknél a karoknál a CZ-szám és az időtartam együtt nő. A kettő ebből nem választható szét.

## Mit mutat

1. **A KM és a büntetőtagos pontjai egy görbére illeszthetők.** A KM-et azonban csak 282 CZ-nél, a büntetőtagost csak 444–764 CZ-nél mértük, így a család és a CZ-szám hatása ebből nem választható szét. Az M1 azonos CZ-nél eltérő túlélést ad a két családnak (a 12 qubites teljes modellen M1/ideális: KM 0,15–0,16, büntetőtagos 0,18–0,19). [javítva 2026-11-30, a független átnézés után] [2026-11-30, utólag: a 14. futás 840 és 854 CZ-nél a két családnak eltérő túlélést mért (hardver/ideális: KM 0,10, büntetőtagos 0,17), a közös görbe ott nem áll meg, és a görbe a szintet is túlbecsülte (1,85% és 1,78% jósolt, 0,74% és 1,17% mért); lásd `tovabb/teljes_modell/HARDVER_EREDMENY_tm1.md`.]
2. **A KM hasonló ideális P(opt)-ot kevesebb CZ-vel ér el** (kb. kétharmadnyival).
   - A c8_r3 282 CZ-vel 14,7%-ot ad.
   - A büntetőtagosnak ehhez kb. 6 réteg és 444 CZ kell (13,3%).
   - A mélyebb büntetőtagos ideálisan jobb (r = 10-en 20,9%), de 764 CZ-vel a túlélés 0,25.
   - Ezért nyer a gépen a KM: a hardveres P(opt) ≈ ideális × túlélés(CZ).
3. **Mennyi kellene a büntetőtagosnak?** Ugyanezzel a görbével r = 8-on (604 CZ) a c8 6,9%-ához kb. 21–22% ideális P(opt) kellene; 17,6% van. Ez a görbe extrapolációja, nem mérés.
4. **A 12 qubites one-hot KM a görbe alatt van.**
   - 393 CZ-nél a görbe kb. 0,41-et adna, a mért 0,28.
   - A one-hot kód tehát a CZ-számon túl is veszít, kb. 0,7-es szorzóval.
   - Értelmezés, nem mért szétválasztás: a lehetséges okok a több mért qubit (12 vs 8), a több érvénytelen kódszó és a hosszabb áramkör. A zajmodell-attribúció (`tovabb/zajmodell_8q/zajmodell_8q.md`) ugyanebbe az irányba mutat.

## A 15. futás után (2026-12-01)

- A görbe (ideális × 0,64·0,9989^CZ) a 15. futás négy 8 qubites karjának szintjét kb. ±0,8 ponton belül adta (jósolt 6,54 / 5,55 / 6,73 / 5,33%, mért 6,27 / 5,88 / 7,38 / 6,09%).
- A teljes modell 8 qubites KM-karja drágább (408 vs 336 CZ), mégsem rosszabb, mert az ideális P(opt)-ja magasabb (16,0% vs 12,6%). Az „az nyer, amelyik olcsóbb” megfogalmazás helyett: a gépi P(opt) kb. ideális × túlélés(CZ); hogy melyik kar nyer, a kettő szorzatán múlik.

## Korlátok

- Utólagos, nem előre rögzített elemzés.
- 7 pont, három futás, különböző példányok és napok.
- A CZ-szám és az időtartam itt nem választható szét.
- A túlélési görbe ebben a tartományban (282–764 CZ) érvényes. A görbe paraméterei a gépre és a napra jellemzőek.

**A beszámolóba egy mondatban:** a gépen a nyers P(opt) jó közelítéssel az ideális érték és egy CZ-számmal exponenciálisan csökkenő túlélési arány szorzata (0,64 · 0,9989^CZ a 8 qubites karokon). A KM azért nyer, mert hasonló ideális P(opt)-ot kb. kétharmadnyi CZ-vel ér el (282 vs 444; pontos egyezéshez a büntetőtagosnak kb. 480–520 CZ kellene). Ez utólagos, leíró elemzés, és a módszer hatása a CZ-számtól itt nem választható szét. [javítva 2026-11-30, a független átnézés után] [2026-11-30, utólag: a 14. futás 840 és 854 CZ-nél a két családnak eltérő túlélést mért (hardver/ideális 0,10 és 0,17), a közös görbe ott nem áll meg, és a görbe a szintet is túlbecsülte.]
