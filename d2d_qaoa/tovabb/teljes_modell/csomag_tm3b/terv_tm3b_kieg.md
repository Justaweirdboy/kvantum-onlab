# tm3b kiegészítés (terv_tm3b_kieg.md)

**Mikor készült:** 2026-12-01 kb. 04:00, a `terv_tm3b.md` (`08fb1d74…`) után, a tm3b áramkörei, jóslata, kapuja és minden gépi adat (tm3 és tm3b) előtt. Hash: `terv_tm3b_kieg.sha256`. A tm3b befagyasztott jóslata ennek a hashét is rögzíti.

A `terv_tm3b.md` döntési szabálya (Z_b, J = 3, kapu) változatlan. Ez a fájl a független kódellenőrzés nyomán eltéréseket közöl és olvasatot rögzít.

## 1. Eltérés a tm3-kiegészítés sorrendjétől

- A `..\csomag_tm3\terv_tm3_kieg.md` 8. pontja szerint a tm3b kódja csak a tm3 befagyasztása után készülhetett volna. Ehelyett 03:53–03:56-kor készült, a tm3 befagyasztása előtt.
- Ekkor tm3-gépi adat nem létezett, és a tm3 összefésült jóslatát vagy kapuját sem láttam. Az érvényességet ez nem érinti.
- Ami megmarad a szabályból: **a tm3b jóslata csak a tm3 befagyasztása után indul**, és a tm3 sosem vár a tm3b-re.

## 2. Mit láttam a `terv_tm3b.md` előtt (a 0. pont pontosítása)

- A tm3 tervét és kiegészítését (ezeket én írtam).
- A tm3 friss példányaiból a jóslatnaplók első 6 M1-értékét. A tm3 kapuját, összefésült jóslatát és tm3-gépi adatot nem.

## 3. Előre rögzített együttes olvasat (Z_b és V_b)

A Z_b két kart vet össze, amelyek CZ-számban illesztettek (824 vs 816), de időtartamban nem (31 vs 20 µs). Egy, az M1 által alulbecsült, idővel növő (várakozási) hiba is negatívvá teheti a Z_b-t. Ezért:

| Z_b | V_b (c r3 vs d r8, időben illesztett) | olvasat |
|---|---|---|
| < 0, szignifikáns | < 0, szignifikáns | **családhatás:** a KM M1-en felüli többletvesztesége azonos CZ-nél és azonos időnél is megvan, felhasználók nélkül |
| < 0, szignifikáns | nem kimutatható vagy > 0 | az ok **hossz/idő vagy család; nem választható szét** |
| nem kimutatható | bármi | azonos CZ-nél nem mutatható ki KM-többletveszteség (leírva) |
| > 0, szignifikáns | bármi | a KM azonos CZ-nél az M1-hez képest kevesebbet veszít (leírva) |

Az ítélet szövege (`terv_tm3b.md` 3. pont) változatlan. A „családhatás” olvasat csak az első sorban használható.

## 4. Korlátok, előre

- **A σ_extra,Z = 0,313** a 14. futás T(4,4)-adataiból jön (624 lövés). L(6)-ra nincs gépi alap; a kapu erőbecslése ezen a feltevésen nyugszik.
- **Ha a tm3 nem kerül beküldésre** (például a tm3 kapuja NO-GO), a tm3b sem fut, mert a gépidő-őr a tm3 beküldési jegyzőkönyveiből számol.
- **A `max_execution_time`** sosem lehet nagyobb a maradék keretnél (300 s − a tm3 tényleges ideje − a korábbi tm3b-jobok becslése). Alapértelmezésben a futtató erre vágja, megadott `--max-exec`-nél elutasít.
- A konfiguráció `primary`/`secondary` kulcsait a kód nem olvassa. A szerepek (km = c r5, pen = d r8, km_shallow = c r3) kódban rögzítettek, és ezekkel egyeznek.
