# tm3 kiegészítés (terv_tm3_kieg.md)

**Mikor készült:** 2026-12-01 kb. 03:48, a `terv_tm3.md` (`3df0a8b3…`, 03:31) után; az M1-jóslat összefésülése, a kapu, a befagyasztás és minden gépi adat előtt. Beküldés nem történt. Hash: `terv_tm3_kieg.sha256`. A befagyasztott `predictions_tm3.json` ennek a fájlnak a hashét is rögzíti, így a job-tagekben szereplő jóslathash ezt is köti.

A `terv_tm3.md` érvényes. Ez a fájl a döntési szabályhoz nem nyúl (az elsődleges próba, a kapu, a karok, a példányok és a jobok változatlanok); másodlagos próbákat rögzít, a 4. pont olvasatát pontosítja, és egy külön, feltételes kiegészítő blokkot (tm3b) ír elő.

## 1. Időrend: a felhasználó kiegészítése

- A szülő session kb. 03:35-kor továbbította a felhasználó kiegészítését: „kritikus ágensek is nézzenek rá azért, akár új ötleteket bevinni stb, a teljesnek mehet több csatorna vagy m, amit lehet növelni”. A kérés szerint ez a terv hash-elése előtt kellett volna; **a terv ekkor már hash-elve volt (03:31).**
- **Ezért:**
  - egy független tervkritikus (Fable modell) megkapta a hash-elt tervet, a saját következtetéseim nélkül; értékelte a tervet és az m = 3-at, és új ötleteket javasolt;
  - egy másik független ellenőr (szintén Fable) a csomag kódját nézte át a tervvel szemben;
  - a döntés és az indoklás ebben a fájlban van.

## 2. Döntés: a tm3 a hash-elt formájában marad; m = 3 ma éjjel nem fut

**Amit magam ellenőriztem:**
- a `tm_core.qubo_bin` `assert m == 2`-t tartalmaz, a bináris út (dekóder, keverő, `bin_index`) m = 2-re épül;
- m = 3-nál a felhasználónak is 2 bit kell (3 állapot), így a qubitszám 2n + 2p. A T(4,4) 16 qubit lenne, az M1 határa 12; 12 qubiten csak T(2,4), T(3,3), T(4,2) és L(6) férne el.

**A tervkritikus szerkezeti érvei (elfogadom):**
- m = 3-nál a párnak 4 állapota van 2 biten, **nincs tiltott kódszó**. A párokon a KM és a büntetőtagos keverő egybeesik; L(p)-n egyáltalán nincs kényszer, így a T–L kontraszt elfajul. A tiltott kódszó a felhasználókhoz kerül (3 állapot 2 biten).
- A költség **nem marad kvadratikus**: a pár–pár tagok negyedfokúak, a felhasználó–pár tagok harmadfokúak.
- A kritikus naiv szintézissel rétegenként kb. 4–8× több CZ-t becsült. Ez becslés, nem mérés; az iránya biztos.
- A teljes lánc (QUBO, költségréteg, keverők, dekóder, kiértékelő) m = 2-es. Az új hangolás, fordítás, jóslat és review becsült ideje 6–10 óra, nagy hibakockázattal; felügyelet nélkül nem biztonságos.

**Következmény:** az m = 3 nem élesíti a 14. futás kérdését, hanem lecseréli („a tiltott kódszó kódolással való megszüntetése jobb-e mindkét családnál?”). Követő vizsgálatnak javaslom, előbb szimulációban (például a pároknál 3 bites kódolással, amely kvadratikus marad).

## 3. Új, előre rögzített másodlagos próbák: a hardver/M1 arányok kontrasztja

**Miért.** A terv 3. pontjának E_m-je (mért Δ̄_m − jósolt Δ̄_m) egy közös gépi/M1 tényezővel (h) szennyezett: ha a gép minden kart h-szorosára visz, E_m = (h − 1)·Δ_M1,m. Ez T-n ≈ 0, de L-en (Δ_M1 ≈ −1,1 pont) +0,1…+0,2 pont, családhatás nélkül is. Az E_m ezért leíró kimenet marad; a terv 3. pontjának E_m-olvasatai helyett az alábbi arány-kontrasztok olvasandók.

**Definíció** (modellenként, csak a teljes jobokon):
- M̄_{m,a} = az a kar befagyasztott M1 nyers P(opt)-jának átlaga az m modell teljes jobjainak példányain;
- Z_i = P_km,i / M̄_km − P_pen,i / M̄_pen (mért nyers P(opt)-k), példányonként. Átlaga R_km − R_pen, ahol R = hardver/M1; egy közös napi tényező kiesik belőle.
- T(4,4)-en ezen felül W_i = P_c2,i / M̄_c2 − P_c4,i / M̄_c4 (a sekély és a hosszú KM aránykülönbsége).

**Próbák** (job-blokkolt Welch, ugyanaz a gépezet, mint az I-nél, kétoldali α = 5%, „másodlagos próba” címkével, nem az elsődleges ítélet része):
- Z̄_T, Z̄_L (egymintás, jobonként blokkolva), Z̄_L − Z̄_T (kétmintás, mint I), W̄_T.

**Validálás a 14. futás példányonkénti adatain (0 s gépidő):**
- Z̄ = −0,251 (R_km 0,681 − R_pen 0,933), SD 0,707, SE 0,076, t = −3,30, p = 0,0014.
- Tervezési SE 136 példánnyal modellenként kb. 0,061, Z̄_L − Z̄_T-re kb. 0,086.

**Olvasat:**
- Z_T < 0 és Z_L < 0, mindkettő szignifikáns: a KM M1-en felüli gépi többletvesztesége nem a felhasználókhoz kötött.
- Z_T < 0 szignifikáns, Z_L nem kimutatható: a többletveszteség a teljes modell áramköréhez kötött (felhasználók vagy szerkezet).
- Z_T nem kimutatható: a 14. futás KM-többletvesztesége most nem ismétlődött; ezt közlöm.
- Z_L − Z_T szignifikáns: a KM többletvesztesége a két modellen eltér.
- W_T > 0 szignifikáns: a hosszabb KM (c4) a jóslathoz képest többet veszít, mint a rövidebb (c2), tehát a többletveszteség a KM hosszával nő. Nem kimutatható: hosszfüggés nem mutatható ki.
- Más mintázat: leírva, ítélet nélkül.
- **Korlát:** a Z_L a c5 (824 CZ, 31 µs) és a d6 (612 CZ, 16 µs) kart veti össze. Az M1 a CZ-szám és az idő különbségét modellezi, de egy, az M1-ben nem szereplő, hosszal növő veszteség a Z_L-t negatívba vinné; erre szól a tm3b (6. pont).
- **Leíró:** ρ_m = R_km/R_pen, ρ_L/ρ_T és R_c2/R_c4, job-rétegzett bootstrap 95% CI-vel.

## 4. Az olvasat pontosítása (`terv_tm3.md` 4. pont)

- **„I > 0 szignifikáns, Δ_L > 0 szignifikáns”:** a „teljesen nem” helyett: „a teljes modellen a KM–büntetőtagos különbség a KM-nek kevésbé kedvező (a Δ_T előjele a mért szerint)”.
- **„I < 0 szignifikáns, Δ_L nem kimutatható vagy > 0”:** a „14. futás fordulása nem a felhasználókból ered” helyett: „a KM-nek a teljes modell a kedvezőbb; a felhasználók hozzáadása a csak párokból állóhoz képest nem rontja a KM helyzetét; a 14. futás fordulásának okáról a 3. pont arány-kontrasztjai szólnak”.
- **A jelentés sorrendje:** elöl az arány-kontrasztok (Z_T, Z_L, Z_L − Z_T, W_T) és az E_m, utána az I. Az I < 0 az M1 szerint szinte biztos, ezért önmagában keveset mond.
- **Δ_len:** ha mindkét nevesített jóslat a mért CI-ben van, „a felbontás nem elég”; ha egyik sem, „egyik sem illeszkedik”.

## 5. A kiértékelés és a futtató pontosításai (a kódellenőrzés nyomán, gépi adat előtt)

- **A jóslattal való összevetés** (z, E_m, a Δ_len nevesített jóslatai) ugyanazokon a teljes jobokon készül, mint a mérés.
- **Az értékelő** a saját befagyasztott hashét ellenőrzi. Minden jobhoz, amelynek van beküldési jegyzőkönyve job-azonosítóval, counts fájl kell; egy teljes job így nem hagyható ki csendben.
- **A futtató:**
  - csak az `uj` fiókkal küld be és kér le;
  - jobonként kizárólagos zárfájlt vesz fel a szerveroldali ellenőrzés előtt;
  - lekérést csak akkor enged, ha mind a négy jobnak van beküldési jegyzőkönyve (különben naplózott indoklás kell);
  - a `--verify` ezt a fájlt is ellenőrzi.
- **Sorrend a jobon belül:** 34 példány a hat permutáción körbe; a pozíciók 11/11/12 arányban oszlanak meg, minden jobban ugyanígy. A terv „kiegyensúlyozott” szava ezt a ciklikus elrendezést jelenti.
- **Az SE csak jobon belüli;** egy job × modell eltolódás csak a leíró Cochran-Q-ban látszik (a terv szerint).
- **Az első job előtt** `--usage --account uj`: a fiók kerete és a szerveren lévő `d2d_tm3` tagű jobok. Ha egy későbbi jobot a keret miatt nem lehet beküldeni, az hiányzó job (a terv 2. pontja).

## 6. Mit láttam e fájl előtt a friss példányokból

- A jóslat folyamatnaplóinak első sorait: 6 friss M1-értéket (T(4,4) 7000 és 7001, mindhárom kar) és a horgony M1-értékét (9,98%). Mást nem; összefésült jóslat, kapu vagy példányszintű L(6)-jóslat nem volt előttem.
- A szülő `terv3_B86.json`-ja 03:12:30-tól létezett, tehát a terv hash-elésekor már elkészült; a terv ellenkező állítása téves. Nem olvastam el, és nem használom.

## 7. További korlátok (a tervkritikustól)

- **Az elrendezés a családdal együtt változik.** A KM és a büntetőtagos más fizikai elrendezésen fut; a 14. futás hibamintája szerint a KM-többletveszteség két pár-regiszteren koncentrálódott. Ez fizikai éleknek is betudható.
- **A σ_extra,L feltevés;** L(6)-ra nincs gépi adat.
- **A T(4,4) → L(6) váltás nem tiszta „felhasználó” faktor:** egyszerre változik a párok száma (4 → 6), a rétegenkénti CZ, a hangolt mélység és az elrendezés.

## 8. tm3b: L(6), költségben illesztett karok (külön, feltételes kísérlet)

**Cél:** felhasználók nélkül, azonos CZ-számnál a KM hardver/M1 aránya a büntetőtagosé alá esik-e? Ez a 14. futás azonos költségű összevetésének L-oldali párja.

**Karok** (mind a meglévő L(6)-rácsból, a rámpák megvannak, új hangolás nincs):

| kar | CZ | idő | a választás oka |
|---|---|---|---|
| c r5 | 824 | 31 µs | a tm3 KM-karja |
| d 0,75γmax r8 | 816 | 20 µs | CZ-ben illesztve a c r5-höz |
| c r3 | 500 | 19,7 µs | időben illesztve a d r8-hoz |

**Szabályok:**
- **Elsődleges:** Z_b = a P_c5/M̄_c5 − P_d8/M̄_d8 job-blokkolt átlaga, kétoldali α = 5%. A nyers Δ itt is előre eldöntött lenne (M1: d r8 3,24% vs c r5 1,87%).
- **Másodlagos:** c r3 kontra d r8 és c r5 kontra c r3, ugyanígy arányként; a nyers Δ-k leírók.
- **Példányok:** friss L(6)-seedek 8000-től, a tm3-tól és minden korábbi listától diszjunktan; 2 job, jobonként 57 példány × 3 kar + SPAM + horgony = 174 pub; a lövésszám a tm3 képletével, ≤ 30 s jobonként.
- **Kapu:** az M1 a Z_b-re definíció szerint 0-t jósol, ezért az erőt alternatívára számolom: a 14. futás hatására (Z = −0,25) legalább 80%, a felére legalább 50% kell.
- **Saját, hash-elt terv** (`csomag_tm3b\terv_tm3b.md`) a tm3 beküldése előtt, hogy a tm3 adatai ne befolyásolhassák. Kód csak a tm3 befagyasztása után, jóslat csak a tm3 jóslata után. Összevonás a tm3-mal nincs.
- **Gépidő:** a keret 300 s mínusz a tm3 ténylegesen felhasznált ideje; a `max_execution_time` ezen belül.
- **Mechanikus leállás:**
  - ha a tm3b kapujánál a heti Claude-használat ≥ 36%, nem küldöm be;
  - ha a review blokkoló hibát talál, és az egy javítási körben nem szűnik meg, nem küldöm be;
  - ha a tm3b nem fér bele az éjszakába, követő vizsgálatként írom le.
- **A tm3 sosem vár a tm3b-re.**
