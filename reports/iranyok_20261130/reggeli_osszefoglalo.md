# Reggeli összefoglaló, 2026-11-30

> [Utólag, 11-30 kb. 14:45: a teljes modell gépi csomagja a felhasználó döntésére be lett küldve (14. kingstoni futás, job `dc6nopeq4uuc73abt9b0`, 14:38, QPU 34 s). Az előre rögzített ítélet: a büntetőtagos jobb, Δ = KM − büntetőtagos = −0,43 pont [−0,61; −0,25], p = 7,6·10⁻⁶ (nyers P(opt): KM 0,74%, büntetőtagos 1,17%, 0,63×).]
>
> [Utólag, 11-30: hatókör: a KM gépi előnyét a lecsupaszított (csak párokból álló) modellen, legfeljebb 282 CZ-s KM-karral mértük; a teljes modellen, T(4,4)-en, kb. 850 CZ-nél a hangolt büntetőtagos volt a jobb. A modell, a méret és a mélység hatása nem választható szét. Kvantumelőnyt ez nem jelent.]
>
> [Utólag, 11-30: a zajmodell (−0,17 pont) és a CZ-túlélési görbe (+0,08 pont) is tévedett, a mért különbség mindkettőnél negatívabb. A NO-GO kimenetében tévedtem: mindkét jóslat a valódinál kisebb különbséget várt, így a futás ereje a ténylegesnél kisebbnek látszott.]
>
> [Utólag, 11-30: a QPU-keret 520 → 554 s, a 28 napos ablakból 46 s maradt (eddig 80 s). Részletek: `d2d_qaoa/tovabb/teljes_modell/HARDVER_EREDMENY_tm1.md`. Az alábbi szöveg a reggeli állapotot adja, ezért változatlan.]

Éjjel csak szimuláció és utólagos elemzés futott. Gépre nem küldtem semmit, commit nem volt. Reggel két független átnézés (Fable) ellenőrizte a munkát; a megállapításaik alapján javított mondatok „[javítva 2026-11-30, a független átnézés után]” jelöléssel szerepelnek a fájlokban.

## Eredmények

| téma | eredmény | fájl |
|---|---|---|
| Zajmodell, holdout a 13. futásra | Az M1 a futás előtt rögzített jóslatával a KM–büntetőtagos különbséget átlagosan 0,1 ponton belül adta (legfeljebb 0,18; a mért különbségek SE-je kb. 0,5 pont). Az abszolút szintet a sűrű kódokon kb. 14%-kal túlbecsüli; arra a kódonkénti empirikus szorzó a legjobb (MAE 0,19 pont). **A holdout csak eljárásilag vak:** a kódja nem olvasta a 13. futás adatait, de időben azok után rögzült. | `d2d_qaoa/tovabb/zajmodell_8q/zajmodell_8q.md` |
| Kiolvasási hiba korrekciója | Előre rögzített döntést nem változtat meg. A 8 qubites KM (8q2) 6,06%-ról 6,61%-ra nő, de ez leíró és pengeélen van. | `d2d_qaoa/tovabb/mitigacio/mitigacio.md` |
| CZ-gazdaságosság | A gépen a nyers P(opt) ≈ ideális × túlélés(CZ), kb. 0,64 · 0,9989^CZ (a paraméterek közelítők). A KM hasonló ideális értéket kb. kétharmadnyi CZ-vel ér el. A módszer és a CZ-szám hatása ebből nem választható szét. Utólagos, leíró elemzés. | `d2d_qaoa/tovabb/kodolas_8q/cz_gazdasagossag.md` |
| A cikk teljes modellje, hagyományos felhasználókkal (szimuláció) | A KM előnye itt **kisebb**, mint a csak D2D-párokból álló modellen: a KM/büntetőtagos arány a csak párokból állóhoz képest 0,66–0,74-szeres (bináris), illetve 0,88-szoros (one-hot). Bináris kódolásban ez nagyrészt kombinatorikus (a felhasználói qubitnek nincs érvénytelen kódszava), one-hot kódolásban a hátrány megmarad. Zajjal (M1), 12 qubiten, kb. 850 CZ-nél a 30 tesztpéldányon a két kar egyforma (kb. 1,1%); a csomag 86 példányán 1,09% a KM és 1,26% a büntetőtagos. Kvantumelőny nincs. A cikk célfüggvényét és kényszereit használja, de a projekt saját példánygenerátorával (az eltérések a 8. részben). | `d2d_qaoa/tovabb/teljes_modell/teljes_modell.md` |
| A teljes modell gépi csomagja | **Kész és ellenőrzött, de nincs beküldve.** Lásd alább. | `d2d_qaoa/tovabb/teljes_modell/csomag_tm1/` |
| Iránylista a 9–13. futás után | 1. a beszámoló, 2. a CZ-elemzés (kész), 3. a poszter | `reports/iranyok_20261130/iranyok.md` |

Tegnap este, emlékeztetőül: a 12–13. futás szerint a KM a 8 qubites bináris kódban is jobb, kb. 1,3-szeresen, a büntetőtagos r = 6, 8 és 10 rétegű változatánál is (egy λ-val).

## A független átnézés

- **A 9–13. gépi futás:** minden hash egyezik, a job-tagek hordozzák a jóslat hash-ét, és minden előre rögzített döntés a nyers countokból számjegyre reprodukálható. Blokkoló hiba nincs. Javított leírások:
  - a Q2 három jobja egyszerre, ismeretlen sorrendben futott, ezért a „B a két referencia között” állítás nem igazolt;
  - az `ALLAPOT.md` a 8q2 NEM DÖNTHETŐ eredményét túlértelmezte („az alapvonalnál van”);
  - hatókör: „r ≤ 10” helyett r = 6, 8, 10; „csak a keverőt cserélve” helyett a mélység is eltér; „fele vagy harmada annyi CZ” helyett 0,64–0,37-szer annyi;
  - a 10. futásnál a terv az áramkörök és a jóslat után készült, és a v1 kiértékelő helyben felülíródott; ez most a Korlátokban szerepel.
- **Az éjszakai munka:** minden döntési szám, tábla és hash reprodukálható, a teljes modell a cikk célfüggvényét pontosan adja. Javított leírások: a holdout vaksága, a CZ-mondat, a „nagyrészt kombinatorikus” hatóköre, a cikktől való eltérések listája, és a beküldési döntés indoklása (lent).

## Keretek

- **QPU:** 80 s maradt 12-16-ig, éjjel nem használtam.
- **Claude heti kvóta:** 20% a megengedett 35%-ból (a két átnézés után).
- **A gép:** kb. 02:07-ig túlterhelt volt (100% CPU, 3,6 GB szabad RAM; 6 workeres zajmodell-futás, 4 szálas szimulációk). Ekkor vezettem be a legfeljebb 3 egyszálas folyamat szabályát; 02:11–02:15 között még egyszer 4 nehéz folyamat futott, utána a szabály tartott, és a szabad RAM 7–9 GB maradt.

## Amiről te döntesz

1. **A teljes modell gépi futása (12 qubit, 86 példány, kb. 40 s).**
   - **Miért nem küldtem be:** a beküldési feltételt 05:43-kor rögzítettem. Szövegszerűen teljesült volna, de a két alternatív értéket (+0,24 és +0,35 pont) a 30 tesztpéldányból becsültem, és ott az ideális KM/büntetőtagos arány (1,22) felfelé kilengett (a kiválasztó 10 példányon 0,99, a csomag 86 példányán 1,03). Az erőtábla fájlja a feltétel rögzítésekor már létezett, bár csak utána olvastam el, ezért a feltétel nem tekinthető igazoltan vaknak.
   - **A ténylegesen futó 86 példányon:** az M1 −0,17 pontot jósol (a büntetőtagos javára), a CZ-görbe +0,05…+0,08 pontot. Az előre rögzített, 0 elleni próba ereje az M1 jóslatára 40–52%, a görbéére legfeljebb 15%. A feltételt ezért a szándéka szerint olvastam, és gépi adat nélkül felülbíráltam.
   - **Önkritika:** a gépi szabályt éjjel menet közben lazítottam (az eredeti szabály csak érdemi KM-előny esetén engedett volna gépi vázlatot, és az nem teljesült), így olyan csomag épült, amely a saját erőtáblája szerint a fő kérdést nem tudja eldönteni. Ez egy órányi CPU-t vitt el, gépidőt nem.
   - **Ami a futás mellett szólna:** leíróan, ha az egyik zajjóslat igaz, a CI a másikat 59–84% eséllyel kizárja; ez nem előre rögzített szabály.
   - **Az én javaslatom:** ne küldjük be. Ha mégis mehet, előtte frissíteni kell az értékelő két beégetett leíró számát (új hash, új tagek), és jön a szokásos ellenőrzési sor.
   - **Alternatíva:** erősebb jelet adna egy 8 qubites teljes modell (T(2,3)), de az új, előre rögzített terv lenne.
2. **A maradék 80 s:** hagyjuk-e tartaléknak a védésre.

## Emlékeztetők

- **Ericsson-poszter:**
  - a név és a cím a megosztott Google Sheetbe még a héten;
  - a fájl feltöltése **dec. 2-ig (szerda)**;
  - a workshop dec. 8-án 9–11-ig lesz.
- **EuroHPC-határidő:** 2026-12-01 10:00 CET, a konzulens dönt róla.
- **Beszámoló a konzulensnek a héten,** legfeljebb 10 oldal.
  - A rövidítési terv a `beszamolo/TODO.md` elején van.
  - A 9–13. futás és az éjszakai eredmények még nincsenek benne.
  - A beszámoló-session archiválva van, szükség esetén visszahozható.
