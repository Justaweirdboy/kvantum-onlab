# IonQ Forte-1 próba az Open Quantum ingyenes keretéből: lépésről lépésre

> **Elavult (2026-11-20 este), ne kövesd.** Ugyanezt a próbát a `results_oq1\` mappa viszi SDK-val, a „Nem IBM-es kvantumgépek” sessionben. Ott a fiók már él, és a valódi keret **25 kredit**, nem 50 $: egy 499 mintás job 25 kredit, így az alábbi terv második jobja nem férne bele. Ha a két utat együtt futtatnád, a második elfogyasztaná az első elől a keretet.
>
> A mappa áramkörei (`*.qasm`, csak `cx` kétqubites kapuval, visszaolvasva és ideálisan szimulálva ellenőrizve) és a 16:00-kor rögzített jóslat (`9ae13172…`, N = 160 → 49,6%) tartaléknak megmaradnak. Ezek kellenek, ha a `results_oq1` natív `rzz`/`rxx`/`ryy` változatánál nem igazolható a szögkonvenció.

Két áramkör, egyenként 499 mintával az IonQ Forte-1 ioncsapdás gépén. Becsült költség: 2 × (0,18 + 499 × 0,048) = **48,26 $** a regisztrációkor kapott ingyenes 50 $-ból (árlista: openquantum.com/pricing, megnézve 2026-11-20).

## Mit méri

- **A kérdés:** ugyanaz a KM r = 3 áramkör (1013-as példány, ugyanazok a szögek) SWAP nélküli, ioncsapdás gépen több érvényes mintát ad-e, mint az ibm_kingstonon.
  - A kingstoni érték 38,7% volt, twirling nélkül, 393 CZ-vel. Itt 160 CX kell.
  - Az előre rögzített jóslat 49,6% (`predictions_ionq.md`, SHA-256 `9ae131725db2d4cb…`, 2026-11-20 16:00).
- **A kontroll:** a csak W áramkör. Jóslat 88,3%, a kingstonon 78,2% volt.
- **Amit nem dönt el:** 499 mintánál a nyers P(opt) hibája kb. 1,1 pont, ezért a 6,25%-os alapvonal átlépése csak akkor dönthető el, ha az érték messze esik tőle.

## Fájlok ebben a mappában

- `w_only_r0_seed1013.qasm`, `cp_seq_r3_seed1013.qasm`: a feltöltendő áramkörök. OpenQASM 2.0, kapuk: rz, rx, x, cx; a mérés q[i] → meas[i].
- `predictions_ionq.md` és `.json`: a futás előtt rögzített jóslat. Ha akarod, a hash-t a futás előtt elküldheted Cinkler tanár úrnak.
- `eval_ionq.py`: a kiértékelés. Az önteszt fut: `--selftest`.
- `export_ionq.py`: az áramkörök előállítása (újrafuttatni nem kell; ha mégis, a jóslatfájl időbélyege és hash-e megváltozik).

## Lépések (a regisztrációt és a beküldést neked kell elvégezned)

1. **Regisztráció:** www.openquantum.com, „Start free”. Bankkártya nem kell.
   - Előtte olvasd el a Terms of Use-t és a Privacy Policyt. Az ingyenes kredit csak a „Public Compute”-on fut, és ott a jobok adatait anonimizálva, összesítve felhasználják.
   - A regisztrációkor az országot és a státuszt (hallgató) kérik.
2. **Ingyenes próba a szimulátoron**, ebből derül ki a bitsorrend:
   - Jobs → New Job.
   - Backend: **Qiskit (ibm:qiskit)** szimulátor. Béta, ingyenes.
   - Shots: **2000**. Fájl: `cp_seq_r3_seed1013.qasm`. Submit.
   - Ha *Completed*: Download, és mentsd ide: `results_ionq/runs/sim_cp_r3.json`.
3. **A két hardveres job. Előbb a KM r = 3 menjen, mert az válaszol a kérdésre; a csak W csak kontroll.**
   - Jobs → New Job, Backend: **IonQ Forte-1**, Shots: **499**, fájl: `cp_seq_r3_seed1013.qasm`.
   - **Compute Tier: Public Compute, Queue: Standard Queue.**
     - A Private Compute mintánként kétszeres áron fut (0,096 $). Így egyetlen job is kb. 48 $, és a második már nem férne bele.
     - A Priority Queue-t sem választanám.
   - **Beküldés előtt nézd meg a kiírt árat:** kb. 24,13 $ legyen (0,18 + 499 × 0,048). Ha ennél sokkal több, **ne küldd be**, hanem szólj.
   - Ha a felület hibacsökkentést (error mitigation, debiasing) kínál, kapcsold ki. Az IonQ saját felhőjén 500 minta alatt ez magától is ki van kapcsolva, de az Open Quantumon ez nem igazolt.
   - Submit.
   - Utána ugyanígy a `w_only_r0_seed1013.qasm`-mal, szintén 499 mintával, Public / Standard beállítással.
   - Az IonQ-sor hosszú is lehet (órák, akár napok). Ha egy job *Failed* vagy *Canceled* lesz, a kreditet visszaadják.
4. **Letöltés:** ha mindkettő *Completed*, a Download gombbal mentsd le őket:
   - `results_ionq/runs/forte1_w_only.json`
   - `results_ionq/runs/forte1_cp_r3.json`
   - Ha a ⋯ menüben van „Download Calibration”, azt is: `results_ionq/runs/forte1_calibration.json`.
5. **Kiértékelés** (szólj, és lefuttatom, vagy futtasd magad):

```bash
python results_ionq/eval_ionq.py --w results_ionq/runs/forte1_w_only.json --r3 results_ionq/runs/forte1_cp_r3.json --sim results_ionq/runs/sim_cp_r3.json
```

A szkript a projekt gyökeréből (`d2d_qaoa`) fut, a venv Pythonjával. Kimenet: `results_ionq/runs/eval_ionq.md`.

## Ha valami nem stimmel

- **A portál nem fogadja el a fájlt:** küldd el a hibaüzenetet, átfordítom más kapukészletre.
- **Az eredmény formája szokatlan:** a szkript bitsor-, egész- és hexakulcsú, darabszámos vagy valószínűséges szótárat keres. Ha nem találja, küldd el a JSON elejét.
- **A szimulátoron a P(opt) egyik bitsorrenddel sem kb. 18,4%:** a feltöltés vagy a fordítás hibás, ilyenkor a hardveres jobokat ne küldd be.
- **Más a szimulátoros és a hardveres eredmény kulcsformátuma** (például az egyik bitsor, a másik egész szám): a szkript ilyenkor a hardveres r = 3 adatából dönti el a sorrendet. Ha a két forrás ellentmond, hibával megáll, és nem számol csendben rossz P(opt)-ot.
