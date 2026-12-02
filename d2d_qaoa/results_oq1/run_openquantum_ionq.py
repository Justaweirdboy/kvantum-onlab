#!/usr/bin/env python
r"""run_openquantum_ionq.py: kis próba az IonQ Forte-1-en, az Open Quantumon keresztül (OQ1).

EZT A FÁJLT TE FUTTATOD. A szkript csak az Open Quantum saját SDK-ján keresztül (openquantum-sdk[qiskit] 1.2.2) éri el
a fiókodat. Kulcsot nem olvas be, nem ír ki és nem ment el: a hitelesítést az SDK oldja meg a környezeti változókból vagy
a mentett fiókból. Kreditet csak a --submit használ, és az is csak az árajánlat kiírása és az "igen" begépelése után.

=== Mit futtat ===
Két áramkört a 3. kingstoni futás (results_hw3, J4_notwirl12) csomagjából, változatlan szögekkel, az 1013-as példányon:
  w_only_r0_seed1013   csak W-előkészítés + mérés (all-to-all gépen 16 kétqubites kapu)
  cp_seq_r3_seed1013   KM (szekvenciális XY-gyűrű) r = 3, a rögzített rámpa szögeivel (124–160 kétqubites kapu)
Áramkörönként egy job, Public Compute, Standard sor.
  Ár (openquantum.com/pricing és az ottani kalkulátor, 2026-11-20): 1 kredit = 1 $, jobonként felfelé kerekítve;
  a Public a felezett ár (Forte-1: 0,18 $/job + 0,048 $/minta; Private: 0,36 $ + 0,096 $). 499 minta = 25 kredit
  (Private: 49), 300 minta = 15, 200 minta = 10. Az új fiók kerete az --inspect szerint 25 Spark-kredit, ezért vagy
  egy 499 mintás job fér bele, vagy 300 + 200 minta (--shots-each).
A pontos árat az Open Quantum beküldés előtt árajánlatként adja vissza; a szkript ezt (minden tervvel) kiírja.
A jóslat és a döntési szabály: predictions_oq1.md (a beküldés előtt rögzítve).

=== Előkészítés (László) ===
1. openquantum.com: regisztráció (kártya nem kell), e-mail megerősítése, a Terms of Use elfogadása a portálon.
   A Public Compute jobjainak adatait az Open Quantum anonimizálva felhasználja, és a publikációkban hivatkozni kell rá
   (www.openquantum.com/citation).
2. https://www.openquantum.com/keys -> Create SDK Key. A Client ID-t és a Client Secretet a portál csak egyszer mutatja:
   tedd jelszókezelőbe.
3. PowerShellben, a projekt mappájában (a titkot ne gépeld be szövegként, és ne kerüljön fájlba):
       . .\oq_kulcs.ps1                    # rejtett bekérés: OPENQUANTUM_CLIENT_ID / _SECRET csak erre a munkamenetre
       python .\oq_kulcs_mentes.py          # a titok a Windows Credential Managerbe kerül (accounts.json-ba nem)
   Utána az OpenQuantumService() magától betölti a mentett fiókot. A kulcs ne kerüljön ebbe a mappába, és ne kerüljön gitbe.
   A kísérlet végén töröld a mentett kulcsot:
       python -c "from openquantum_sdk.accounts import delete_account; print(delete_account(name='default'))"
   és vond vissza a portálon is (www.openquantum.com/keys): csak az szünteti meg a kulcs költési jogát.
4. pip install "openquantum-sdk[qiskit]==1.2.2"   (a projekt .venv-jében már fent van)

=== Használat (sorrendben) ===
  python run_openquantum_ionq.py --selftest       # fiók NÉLKÜL: helyi fordítás + ideális Aer-szimuláció; bitsorrend,
                                                  #   mérőszámok, kapuszámok (mindkét út), counts-formátumok, jóslatfájl hash-e
  python run_openquantum_ionq.py --inspect        # fiók kell, INGYENES: keret, gépállapot és sor, a Forte-1 natív kapui,
                                                  #   a job-beállítások sémája (debiasing?), a lefordított kapuszám, jóslat
  python run_openquantum_ionq.py --sim            # fiók kell, INGYENES: ugyanez az út a platform Qiskit-szimulátorán
                                                  #   (ibm:qiskit). Megáll, ha az ár nem 0. Ellenőrzi, hogy az ideális
                                                  #   P(opt) jön ki (ez a végponttól végpontig bitsorrend-próba).
  python run_openquantum_ionq.py --preflight [--route cx] [--circuits ..] [--shots-each ..]
                                                  # fiók kell, INGYENES: minden kijelölt áramkörre (1) a fordítás és a
                                                  #   QASM (nyers + a ténylegesen feltöltött, gate-definíciók nélküli) a
                                                  #   runs/preflight_*-ba, (2) a Forte-1 előkészítése (create_job NÉLKÜL),
                                                  #   a szerver átírt bemenete (processed_data) letöltve és összefoglalva,
                                                  #   hogy a szögek összevethetők legyenek, (3) a pontosan feltöltött bájtok
                                                  #   futtatása a platform szimulátorán (ibm:qiskit, 0 kredit): ideális-e
                                                  #   a P(opt). Ha a nem szabványos kapukat (rzz/rxx/ryy) a szimulátor nem
                                                  #   ismeri: "nem dönthető el" (ez nem hiba, de a --route cx a biztos út).
  python run_openquantum_ionq.py --quote          # fiók kell, INGYENES: feltölti és előkészíti a két jobot, kiírja az
                                                  #   árajánlatot és a keretet. NEM küld be semmit.
  python run_openquantum_ionq.py --submit         # KREDITET HASZNÁL: árajánlat, és csak "igen" begépelése után beküld.
                                                  #   A job-azonosítók azonnal a runs/submit_*/submission.json-ba kerülnek.
  python run_openquantum_ionq.py --fetch [RUN_DIR ...] [--wait]
                                                  # eredmény + kalibráció letöltése, kiértékelés a jóslat és a kingston
                                                  #   ellen (eval_oq1.md). Több RUN_DIR is megadható: a kiértékelés közös
                                                  #   (runs/eval_*-ba kerül), ha egy áramkör kétszer szerepel, a későbbi
                                                  #   mappa számít. RUN_DIR nélkül: a legutóbbi, job-azonosítós submit_*.
  Tervezett, lépcsős menet (a keret 25 kredit; a két beküldés külön, hogy az első eredményét lásd a második előtt):
    1. python run_openquantum_ionq.py --preflight                    # ingyenes; ellenőrizd a kimenetet és a preflight.json-t
    2. python run_openquantum_ionq.py --submit --circuits cp_seq_r3_seed1013 --shots-each cp_seq_r3_seed1013=300 \
         --expect-credits 15 --expect-n2 cp_seq_r3_seed1013=<N> --yes --wait
    3. ellenőrzés (job lefutott-e, a számok hihetők-e)
    4. python run_openquantum_ionq.py --submit --circuits w_only_r0_seed1013 --shots-each w_only_r0_seed1013=200 \
         --expect-credits 10 --expect-n2 w_only_r0_seed1013=16 --yes --wait
    5. python run_openquantum_ionq.py --fetch <submit_dir1> <submit_dir2>    # közös kiértékelés
  További kapcsolók:
    --shots N              mintaszám áramkörönként (alap 500)
    --shots-each NÉV=N     áramkörönkénti mintaszám (többször is megadható), pl. a 25 kredites kerethez:
                           --shots-each cp_seq_r3_seed1013=300 --shots-each w_only_r0_seed1013=200
    --circuits A,B         csak ezek az áramkörök (--quote/--submit/--preflight); a beküldés sorrendje mindig: KM r = 3,
                           aztán csak W, hogy ha a második beküldés elbukik, a döntő áramkör már bent legyen
    --route {auto,zz,cx}   fordítási út a Forte-1-re: auto = a két út közül a kevesebb kétqubites kapus (alap); zz = csak
                           a natív rzz/rxx/ryy (KM: 124 kapu); cx = csak CX + egyqubites kapuk (KM: 160 kapu). A ZZ-út
                           kapui (rzz/rxx/ryy) nincsenek az stdgates.inc-ben: a feltöltött QASM-ben definíció nélkül
                           szerepelnek, a szerver szögkonvenciója nem ellenőrzött -> a --submit megtagadja, ha nem adod
                           meg az --allow-nonstd-gates-t. A cx-út csak szabványos kaput használ.
    --allow-nonstd-gates   engedi a nem szabványos kapukat (rzz/rxx/ryy) a --submit-ban (csak a --preflight után!)
    --config KULCS=ÉRTÉK   a job configuration_data-jába (többször is megadható); az ÉRTÉK JSON-ként értelmeződik
                           (false, 0, "off"), ha az nem sikerül, szövegként. Pl. a debiasing kikapcsolása azzal a
                           kulcsnévvel és értékkel, amelyet az --inspect kiír.
    --allow-debias         tudatosan engedi a hibacsökkentést (a kingstoni nyers számokkal így nem összevethető)
    --force                engedi a vártnál több kétqubites kaput (alapból megáll)
    --yes                  a --submit nem kérdez rá; csak az --expect-credits N (a teljes ajánlat kreditben) és minden
                           beküldött áramkörre egy --expect-n2 NÉV=N (a kétqubites kapuszám) megadásával működik, és megáll,
                           ha az ajánlat vagy a kapuszám eltér. --yes nélkül az "igen" begépelése kell.
    --expect-credits N     a --submit megáll, ha az összes ajánlott kredit nem N
    --expect-n2 NÉV=N      a --submit megáll, ha a NÉV áramkör kétqubites kapuszáma nem N (többször is megadható)

=== Hibacsökkentés (debiasing) ===
Az IonQ saját felhőjén a debiasing 500 mintától alapból be van kapcsolva (docs.ionq.com/guides/job-cost-and-usage). A
kingstoni számokkal csak nyers mérés vethető össze. A --quote és a --submit ezért megáll, ha
  - a job-séma tartalmaz debiasing / error-mitigation jellegű kulcsot, és azt nem adtad meg --config-gal, vagy
  - nincs ilyen kulcs, és a mintaszám >= 500 (ekkor: --shots 499; vagy --allow-debias), vagy
  - a --config-gal igaz értékű debiasing/mitigation kulcsot adtál meg (hamis: false, 0, "off", "no" stb. rendben).
"""
import argparse
import datetime as _dt
import glob
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import sys
import time

try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

HERE = os.path.dirname(os.path.abspath(__file__))
D2D = os.path.dirname(HERE)
PKG = os.path.join(D2D, "results_hw3", "hw")
IBM_RESULT = os.path.join(PKG, "runs", "submit_20261119_163012", "result_J4_notwirl12__dbvhc14ii22c73ckdgj0.json")
RUN_IBM_HW2 = os.path.join(D2D, "results_hw2", "hw", "run_ibm_hw2.py")     # metrics_from_counts innen
PRED_FILE = os.path.join(HERE, "predictions_oq1.md")
RUNS = os.path.join(HERE, "runs")

BACKEND = "ionq:forte-1"
SIM_BACKEND = "ibm:qiskit"
CIRCUITS = ["w_only_r0_seed1013", "cp_seq_r3_seed1013"]
SUBMIT_ORDER = ["cp_seq_r3_seed1013", "w_only_r0_seed1013"]    # a döntő (P1) áramkör megy előbb
MAX_2Q = {"w_only_r0_seed1013": 24, "cp_seq_r3_seed1013": 170}   # ennél több kétqubites kapu: megáll (--force)
SHOTS = 500
SIM_SHOTS = 4000
SUBCATEGORY = "oth:oth"
PLAN, PRIORITY = "public", "standard"
TRANSPILE_SEEDS = range(6)
NQ = 12
PRICE_TASK, PRICE_SHOT = 0.18, 0.048     # USD, Public, IonQ Forte-1 (openquantum.com/pricing, 2026-11-20)
E2Q, ERO = 0.004, 0.005                  # IonQ Forte: 2q-hiba 0,4%, SPAM-hiba 0,5% (ionq.com/quantum-systems/forte)
MODEL_TOL = 0.05                         # P2: a modell saját tűrése (az IBM-en 4 ponton belül volt)
DEBIAS_RE = re.compile(r"debias|mitigat|sharpen|symmetr", re.I)
# Az stdgates.inc kapui: ezeket minden OpenQASM3-értelmező definíció nélkül ismeri. Minden más (rzz, rxx, ryy, sxdg, ...)
# a Qiskit exportjában gate-definícióval szerepel, a feltöltés viszont minden definíciót eltávolít.
STDGATES = {"p", "x", "y", "z", "h", "s", "sdg", "t", "tdg", "sx", "rx", "ry", "rz", "cx", "cy", "cz", "cp", "crx", "cry",
            "crz", "ch", "swap", "ccx", "cswap", "cu", "CX", "phase", "cphase", "id", "u1", "u2", "u3"}
ROUTES = ("auto", "zz", "cx")
TERMINAL = ("Completed", "Failed", "Canceled")


# ----------------------------------------------------------------------------
# Csomag, referencia, modell
# ----------------------------------------------------------------------------
def load_ibm_helpers():
    """A kingstoni futtató (run_ibm_hw2.py) mérőszám-függvényei, hogy a két gép számai pontosan ugyanúgy készüljenek."""
    spec = importlib.util.spec_from_file_location("run_ibm_hw2", RUN_IBM_HW2)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load_package():
    """Vissza: (logikai áramkörök név szerint, példányok név szerint). A QPY-k mérést is tartalmaznak ('meas' regiszter)."""
    from qiskit import qpy
    with open(os.path.join(PKG, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    circs, insts = {}, {}
    for name in CIRCUITS:
        c = meta["circuits"][name]
        with open(os.path.join(PKG, "qpy", c["logical_file"]), "rb") as fh:
            circs[name] = qpy.load(fh)[0]
        insts[name] = meta["instances"][c["inst"]]
    return circs, insts


def ibm_reference():
    """Ugyanezek az áramkörök az ibm_kingstonon (2026-11-19 16:30, twirling és DD nélkül, 2048 minta)."""
    with open(IBM_RESULT, encoding="utf-8") as f:
        res = json.load(f)
    out = {}
    for row in res["circuits"]:
        if row["name"] in CIRCUITS:
            m = row["metrics"]
            out[row["name"]] = dict(
                shots=m["shots"], feasible=m["feasible_raw"], feasible_se=m["feasible_se"],
                p_opt_raw=m.get("p_opt_raw"), p_opt_raw_se=m.get("p_opt_raw_se"),
                p_opt_post=m.get("p_opt_post"), p_opt_post_se=m.get("p_opt_post_se"),
                ideal_p_opt=row["ideal"]["p_opt"], cz=row["cz"])
    missing = [n for n in CIRCUITS if n not in out]
    if missing:
        raise SystemExit(f"a kingstoni eredményfájlban nincs: {missing}")
    return out


def predicted_valid(n2):
    """Érvényes arány ~ (1 - e_ki)^12 * (1 - e_2q)^N (hw_alternativak.md, 2a)."""
    return (1 - ERO) ** NQ * (1 - E2Q) ** n2


def gate_counts(qc):
    n1 = n2 = nm = nbig = 0
    for ins in qc.data:
        op = ins.operation
        if op.name == "measure":
            nm += 1
        elif op.name in ("barrier", "delay"):
            continue
        elif op.num_qubits == 1:
            n1 += 1
        elif op.num_qubits == 2:
            n2 += 1
        else:
            nbig += 1
    return dict(n1=n1, n2=n2, nm=nm, n_multi=nbig)


def nonstd_ops(qc):
    """A (tömörített) áramkörben használt, az stdgates.inc-ben nem szereplő műveletek (mérés és barrier nélkül)."""
    return sorted({ins.operation.name for ins in qc.data} - STDGATES - {"measure", "barrier"})


def strip_barriers(qc):
    from qiskit.transpiler.passes import RemoveBarriers
    return RemoveBarriers()(qc)


def measure_map(qc):
    """{klasszikus bit: fizikai qubit} a lefordított áramkör méréseiből."""
    return {qc.find_bit(ins.clbits[0]).index: qc.find_bit(ins.qubits[0]).index
            for ins in qc.data if ins.operation.name == "measure"}


def identity_readout(qc, n=NQ):
    """Az i. logikai qubit az i. fizikai qubiten van, és az i. klasszikus bitbe mérjük. Így a kiolvasás akkor is helyes,
    ha a gép nem a mérési utasítás szerint, hanem qubitindex szerint adja vissza a bitsort."""
    return measure_map(qc) == {i: i for i in range(n)}


def compact_to_register(tqc, n):
    """A célgépre fordított (pl. 36 qubites, fizikai $i qubitekre hivatkozó) áramkört egy n qubites 'q' regiszterre teszi.
    Csak rögzített 0..n-1 elrendezésnél szabad: a QASM3 így 'qubit[n] q;' deklarációt kap (fizikai $i jelölés nélkül
    a szimulátor nem tudja kiszámolni a qubitszámot), és nem kér 36 qubites szimulációt."""
    from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
    used = {tqc.find_bit(q).index for ins in tqc.data for q in ins.qubits}
    if used and max(used) >= n:
        raise ValueError(f"a fordított áramkör a {max(used)}. qubitet is használja, nem tömöríthető {n} qubitre")
    qr, cr = QuantumRegister(n, "q"), ClassicalRegister(tqc.num_clbits, "meas")
    out = QuantumCircuit(qr, cr, global_phase=tqc.global_phase)
    for ins in tqc.data:
        out.append(ins.operation, [qr[tqc.find_bit(q).index] for q in ins.qubits],
                   [cr[tqc.find_bit(c).index] for c in ins.clbits])
    return out


ZZ_ONLY_OPS = {"rzz", "rxx", "ryy", "rz", "rx", "ry", "x", "y", "z", "h", "s", "sdg", "sx", "sxdg", "t", "tdg"}
CX_ONLY_OPS = {"cx", "rz", "rx", "ry", "x", "y", "z", "h", "s", "sdg", "sx", "t", "tdg"}


def _restricted_target(backend, allowed, need):
    from qiskit.transpiler import CouplingMap, Target
    tgt = backend.target
    ops = sorted(op for op in tgt.operation_names if op in allowed)
    if not set(need) <= set(ops):
        return None
    cmap = tgt.build_coupling_map() or CouplingMap.from_full(tgt.num_qubits)
    return Target.from_configuration(basis_gates=ops + ["measure"], num_qubits=tgt.num_qubits, coupling_map=cmap)


def zz_only_target(backend):
    """A gép saját célgépe, csak a natív, tetszőleges szögű rzz/rxx/ryy és az egyqubites kapukkal (cx és swap nélkül).
    A teljes célgépen a 3. szint a kalibrációs hibaértékek miatt CX-re bonthatja az rzz-t (2 kapu 1 helyett); ez az út
    ezt kerüli. Csak olyan kapu marad, amely a gép célgépén is szerepel, tehát a beküldési ellenőrzésen átmegy."""
    return _restricted_target(backend, ZZ_ONLY_OPS, {"rzz", "rxx", "ryy"})


def cx_only_target(backend):
    """Mint a zz_only_target, de csak cx + szabványos egyqubites kapukkal (rxx/ryy/rzz/swap/gpi/gpi2/sxdg nélkül): a QASM-ben
    csak stdgates.inc-beli kapu lesz, így a feltöltés utáni (definíció nélküli) szöveg félreérthetetlen."""
    return _restricted_target(backend, CX_ONLY_OPS, {"cx"})


def transpile_best(qc, *, backend=None, seeds=TRANSPILE_SEEDS, route="auto", **kw):
    """optimization_level=3, rögzített elrendezés (0..11 -> 0..11; all-to-all gépen ez nem kerül kapuba), a legkevesebb
    kétqubites kapuval járó út és fordítómag. Géppel az utak: a gép teljes célgépe ("teljes célgép"), a csak natív ZZ-kapus
    szűkítés ("natív ZZ-kapuk") és a csak CX-es ("csak CX-kapuk"). route=auto: az első kettő, az első a döntetlennél;
    route=zz / cx: csak az az egy. Vissza: (áramkör, kapuszámok, mag)."""
    from qiskit import transpile
    kw.setdefault("initial_layout", list(range(qc.num_qubits)))
    routes = [("teljes célgép", dict(backend=backend))]
    if backend is not None:
        zt, ct = zz_only_target(backend), cx_only_target(backend)
        zr, cr = ("natív ZZ-kapuk", dict(target=zt)), ("csak CX-kapuk", dict(target=ct))
        if route == "zz":
            routes = [zr] if zt is not None else []
        elif route == "cx":
            routes = [cr] if ct is not None else []
        elif zt is not None:
            routes.append(zr)
        if not routes:
            raise SystemExit(f"--route {route}: a gép célgépén nincs meg a szükséges kapu (zz: rzz+rxx+ryy, cx: cx).")
    best = None
    for label, rk in routes:
        for s in seeds:
            t = transpile(strip_barriers(qc), optimization_level=3, seed_transpiler=s, **rk, **kw)
            g = gate_counts(t)
            g["identity_readout"] = identity_readout(t, qc.num_qubits)
            if g["identity_readout"]:
                t = compact_to_register(t, qc.num_qubits)
            g["route"] = label
            g["nonstd_ops"] = nonstd_ops(t)
            key = (not g["identity_readout"], g["n_multi"], g["n2"])
            if best is None or key < (not best[1]["identity_readout"], best[1]["n_multi"], best[1]["n2"]):
                best = (t, g, s)
    return best


def _keyfmt(keys, nbits):
    """A kulcsok formátuma: (megnevezés, kulcs -> bitsor függvény). Lásd normalize_counts."""
    if all(k[:2].lower() == "0x" for k in keys):
        return "hexa (0x..)", lambda k: format(int(k, 16), f"0{nbits}b")
    if all(re.fullmatch(f"[01]{{{nbits}}}", k) for k in keys):
        return f"bináris {nbits} bit", lambda k: k
    if all(re.fullmatch("[01]+", k) for k in keys) and max(map(len, keys)) == nbits:
        return f"bináris, nullákkal kiegészítve {nbits} bitre", lambda k: k.zfill(nbits)
    if all(k.isdigit() for k in keys) and (any(c in "23456789" for k in keys for c in k) or max(map(len, keys)) < nbits):
        # IonQ hisztogram-konvenció: az egész i. bitje a qubit i; a format(k, "012b") így Qiskit-sorrendű (kis-endian).
        return "decimális egész (IonQ hisztogram)", lambda k: format(int(k), f"0{nbits}b")
    return None, None


def normalize_counts(raw, nbits=NQ, shots=None):
    """Az Open Quantum kimenetéből (counts, fmt): counts = {bitsor: darab}, a kulcs Qiskit-sorrendű (a jobb szélső karakter a
    0. klasszikus bit); a --sim/--preflight ezt végponttól végpontig ellenőrzi. fmt: a felismert kulcs- és értékformátum.
    Tárolók: kulcs->szám szótár; {"counts"|"histogram": ..}; {"results": {..} vagy [{..}]}; egyelemű lista.
    Kulcsok (szóközök nélkül): mind 0x.. (hexa), mind pontosan nbits jegyű bináris, mind [01]+ és a leghosszabb nbits jegyű
    (kiegészítjük), mind számjegy és (van benne 2-9 vagy a leghosszabb rövidebb nbits-nél) -> decimális egész (IonQ
    hisztogram). Minden más ValueError. Értékek: nem negatív szám; törtértéknél (összeg 1 ± 1e-3) shots kell, és
    darab = round(p*shots), legfeljebb 0,05 eltéréssel (különben talán debiased/mitigált kimenet)."""
    d, cont = raw, "szótár"
    for _ in range(6):
        if isinstance(d, list) and len(d) == 1:
            d = d[0]
        elif isinstance(d, dict) and isinstance(d.get("counts"), dict):
            d, cont = d["counts"], "counts"
        elif isinstance(d, dict) and isinstance(d.get("histogram"), dict):
            d, cont = d["histogram"], "histogram"
        elif isinstance(d, dict) and isinstance(d.get("results"), (dict, list)):
            d = d["results"]
        else:
            break
    snip = str(raw)[:200]
    if not isinstance(d, dict) or not d:
        raise ValueError(f"a kimenet nem counts-szótár: {snip}")
    items = []
    for k, v in d.items():
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
            raise ValueError(f"nem szám érték a kimenetben ({k!r}: {v!r}): {snip}")
        if v < 0:
            raise ValueError(f"negatív érték a kimenetben ({k!r}: {v!r}): {snip}")
        items.append((str(k).strip().replace(" ", ""), v))
    keys = [k for k, _ in items]
    kname, conv = _keyfmt(keys, nbits)
    if conv is None:
        raise ValueError(f"ismeretlen kulcsformátum a kimenetben (nem 0x.., nem {nbits} bites bináris, nem decimális egész): "
                         f"{snip}. A nyers kimenet a run-mappában van; a bitsorrendet kézzel kell egyeztetni.")
    vals = [v for _, v in items]
    if all(float(v).is_integer() for v in vals):
        vkind, nums = "darabszám", [int(v) for v in vals]
    else:
        if shots is None or abs(sum(vals) - 1) > 1e-3:
            raise ValueError(f"nem egész értékek a kimenetben, és nem (shots-ra vonatkoztatható) valószínűségek: {snip}")
        nums = [round(v * shots) for v in vals]
        if any(abs(v * shots - n) > 0.05 for v, n in zip(vals, nums)):
            raise ValueError(f"a valószínűségek nem egész darabszámnak felelnek meg {shots} mintánál (talán debiased/mitigált "
                             f"kimenet): {snip}")
        vkind = f"valószínűség -> darabszám ({shots} mintával)"
    out = {}
    for k, n in zip(keys, nums):
        b = conv(k)
        if len(b) != nbits:
            raise ValueError(f"{len(b)} bites kulcs, {nbits} kellene: {k!r} (a hexa/decimális érték túl nagy): {snip}")
        out[b] = out.get(b, 0) + n
    return out, f"{kname}; {vkind}" + (f"; tároló: {cont}" if cont != "szótár" else "")


def pct(x, d=1):
    return "–" if x is None else f"{100 * x:.{d}f}%"


# ----------------------------------------------------------------------------
# Open Quantum
# ----------------------------------------------------------------------------
def connect():
    """OpenQuantumService a mentett fiókból vagy a környezeti változókból; a kulcsot ez a szkript nem látja."""
    try:
        from openquantum_sdk_qiskit import OpenQuantumService
    except ImportError:
        raise SystemExit('Hiányzik az SDK: pip install "openquantum-sdk[qiskit]==1.2.2"')
    svc = OpenQuantumService()
    try:
        orgs = svc.management.list_user_organizations(limit=20)
    except Exception as e:
        svc.close()
        raise SystemExit(
            f"Nem sikerült bejelentkezni az Open Quantumba ({type(e).__name__}: {e}).\n"
            "Töltsd be a kulcsot rejtett bekéréssel:  . .\\oq_kulcs.ps1  majd  python .\\oq_kulcs_mentes.py  "
            "(Windows Credential Manager); lásd a fájl fejlécét. A titkot ne gépeld be szövegként.")
    if not orgs.organizations:
        svc.close()
        raise SystemExit("A fiókhoz nem tartozik szervezet. Lépj be a portálon (openquantum.com), és fejezd be a regisztrációt.")
    return svc, orgs.organizations[0]


def balance(svc, org):
    b = svc.management.get_credit_balance(org.id)
    return float(b.spark_credits), float(b.full_credits)


def parse_config(items):
    cfg = {}
    for it in items or []:
        if "=" not in it:
            raise SystemExit(f"--config KULCS=ÉRTÉK alakú legyen, nem: {it!r}")
        k, v = it.split("=", 1)
        try:
            cfg[k.strip()] = json.loads(v)
        except ValueError:
            cfg[k.strip()] = v
    return cfg


def schema_keys(backend):
    from openquantum_sdk_qiskit.oq_backend import schema_property_keys
    return sorted(schema_property_keys(getattr(backend, "_configuration_schema", None)))


def _truthy(v):
    """A --config értéke igaz-e (a "false", "off", "no", 0, null, "" hamis)."""
    if isinstance(v, str):
        return v.strip().lower() not in ("", "0", "false", "off", "no", "none", "null", "disabled")
    return bool(v)


def check_debias(backend, cfg, shots, allow):
    deb = [k for k in schema_keys(backend) if DEBIAS_RE.search(k)]
    if allow:
        return deb
    on = [k for k, v in cfg.items() if DEBIAS_RE.search(k) and _truthy(v)]
    if on:
        raise SystemExit(f"A --config bekapcsolt hibacsökkentési kulcsot ad meg: {on}. A kingstoni nyers számokkal így nem "
                         "vethető össze; kapcsold ki (pl. =false), vagy --allow-debias, ha tudatosan vállalod.")
    if deb:
        missing = [k for k in deb if k not in cfg]
        if missing:
            raise SystemExit(
                f"A job-sémában hibacsökkentési kulcs van: {missing}. Add meg kikapcsolva, pl. "
                f"--config {missing[0]}=false (a pontos értékeket az --inspect írja ki), vagy --allow-debias.")
    elif shots >= 500:
        raise SystemExit(
            "A job-sémában nincs debiasing-kulcs, és az IonQ 500 mintától alapból bekapcsolja a debiasingot. "
            "Futtasd --shots 499-cel (vagy --allow-debias, ha tudatosan vállalod).")
    return deb


def export_payload(tqc, backend):
    """A QASM3-szöveg bájtjai, ahogy a Qiskit-exporter adja (gate-definíciókkal)."""
    from openquantum_sdk_qiskit import export_circuit_to_qasm
    return export_circuit_to_qasm(tqc, "qasm3", backend=backend)


def uploaded_bytes(payload):
    """Amit az SDK feltöltése valójában a szerverre küld: az összes gate-definíció eltávolítva (utils.strip_gate_definitions)."""
    from openquantum_sdk.utils import strip_gate_definitions
    return strip_gate_definitions(payload)


def download_processed(url):
    """A szerver által átírt bemenet (processed_data_url) szövege; a letöltés hibája nem végzetes (None, hibaüzenet)."""
    import requests
    try:
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        return r.text, None
    except Exception as e:
        return None, f"{type(e).__name__}: {e}"


def prepare(svc, org, backend, short, tqc, name, shots, cfg, plan=PLAN, priority=PRIORITY):
    """Feltöltés + előkészítés + árajánlat. Kreditet NEM von le (az csak a create_job-nál történik)."""
    from openquantum_sdk.models import JobPreparationCreate
    sch = svc.scheduler
    payload = export_payload(tqc, backend)
    stripped = uploaded_bytes(payload)       # ugyanez megy fel (az SDK is eltávolítja a definíciókat), ennek a hash-ét rögzítjük
    upload_id = sch.upload_job_input(file_content=payload)
    # A gép job-sémájának alapértékei + a megadott kulcsok (a szimulátoroknál pl. a kötelező "engine" így kerül bele).
    conf = backend.job_configuration_data(configuration_data=dict(cfg), shots=int(shots))
    prep = JobPreparationCreate(organization_id=org.id, backend_class_id=short, name=name, upload_endpoint_id=upload_id,
                                job_subcategory_id=SUBCATEGORY, shots=int(shots), configuration_data=conf,
                                submitted_with="sdk", input_format="qasm")
    resp = sch.prepare_job(prep)
    res = sch.wait_for_preparation(resp.id, timeout=900, interval=3.0)
    sel = sch.choose_plan_and_priority(res, execution_plan=plan, queue_priority=priority)
    quote = [dict(plan=q.name, price=q.price, priorities=[(p.name, p.price_increase) for p in q.queue_priorities])
             for q in res.quote]
    echo = res.shots if res.shots is not None else (res.configuration_data or {}).get("shots")
    processed, perr = (None, None)
    if getattr(res, "processed_data_url", None):
        processed, perr = download_processed(res.processed_data_url)
    return dict(name=name, preparation_id=resp.id, qasm=payload.decode("utf-8"), qasm_uploaded=stripped.decode("utf-8"),
                uploaded_sha256=hashlib.sha256(stripped).hexdigest(), shots=int(shots), shots_echo=echo,
                configuration_data=res.configuration_data, message=res.message, quote=quote,
                processed=processed, processed_error=perr, has_processed_url=bool(getattr(res, "processed_data_url", None)),
                selection=dict(execution_plan_id=sel.execution_plan_id, queue_priority_id=sel.queue_priority_id,
                               plan=sel.plan_name, priority=sel.priority_name, total_credits=sel.total_cost))


def print_quotes(preps, bal):
    total = 0
    for p in preps:
        s = p["selection"]
        total += s["total_credits"]
        echo = p.get("shots_echo")
        sh = f"{p['shots']}" + ("" if echo == p["shots"] else f", a szerver visszaadta: {echo}")
        print(f"  {p['name']}: {s['plan']} + {s['priority']} = {s['total_credits']} kredit "
              f"(minták: {sh}; configuration_data: {p['configuration_data']})")
        for q in p["quote"]:                       # minden terv, hogy a Public/Private különbség is látsszon
            opts = ", ".join(f"{name} {q['price'] + inc}" for name, inc in q["priorities"])
            print(f"      ajánlat: {q['plan']}: {opts} kredit")
        if p.get("message"):
            print(f"    üzenet: {p['message']}")
    usd = sum(math.ceil(PRICE_TASK + (p.get("shots") or 0) * PRICE_SHOT) for p in preps)
    print(f"  ÖSSZESEN: {total} kredit. A Public árlistából (1 kredit = 1 $, jobonként felfelé kerekítve): {usd} kredit.")
    print(f"  Keret: Spark {bal[0]:g}, Full {bal[1]:g} kredit.")
    return total


def new_run_dir(prefix):
    d = os.path.join(RUNS, f"{prefix}_{_dt.datetime.now().strftime('%Y%m%d_%H%M%S')}")
    os.makedirs(d, exist_ok=False)
    return d


def write_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=1, default=str)
    os.replace(tmp, path)


# ----------------------------------------------------------------------------
# Parancsok
# ----------------------------------------------------------------------------
def cmd_selftest(args):
    """Fiók nélkül: a fordítás, a bitsorrend és a mérőszámok ugyanazok-e, mint a kingstoni kiértékelésben."""
    from qiskit.transpiler import CouplingMap
    from qiskit_aer import AerSimulator
    H = load_ibm_helpers()
    circs, insts = load_package()
    ref = ibm_reference()
    sim = AerSimulator(seed_simulator=7)
    shots = 40000
    ok = True
    expect = {("rzz", "w_only_r0_seed1013"): 16, ("rzz", "cp_seq_r3_seed1013"): 124,
              ("cx", "w_only_r0_seed1013"): 16, ("cx", "cp_seq_r3_seed1013"): 160}
    for basis in (["rzz", "rz", "r"], ["cx", "rz", "rx", "ry"]):
        for name in CIRCUITS:
            t, g, s = transpile_best(circs[name], seeds=range(3), coupling_map=CouplingMap.from_full(NQ),
                                     basis_gates=basis)
            counts, _ = normalize_counts(sim.run(t, shots=shots).result().get_counts())
            met = H.metrics_from_counts(insts[name], counts)
            ideal = ref[name]["ideal_p_opt"]
            se = math.sqrt(ideal * (1 - ideal) / shots)
            good = met["feasible_raw"] == 1.0 and abs(met["p_opt_raw"] - ideal) < 4 * se
            want = expect[(basis[0], name)]
            good_n2 = g["n2"] == want and g["identity_readout"]
            msg = (f"  {basis[0]:3s} {name}: 2q={g['n2']} (várt {want}) 1q={g['n1']} kiolvasás 0..11->0..11: "
                   f"{'igen' if g['identity_readout'] else 'NEM'}  érvényes={pct(met['feasible_raw'])}  "
                   f"P(opt)={pct(met['p_opt_raw'], 2)} (ideális {pct(ideal, 2)}, 4σ={pct(4 * se, 2)})  "
                   f"jóslat={pct(predicted_valid(g['n2']))}")
            print(msg + ("" if good and good_n2 else "   <-- HIBA"))
            ok &= good and good_n2
            if name == "cp_seq_r3_seed1013":     # a próba érzékeny-e a bitsorrendre?
                rev = H.metrics_from_counts(insts[name], {k[::-1]: v for k, v in counts.items()})
                sens = abs(rev["p_opt_raw"] - ideal) > 4 * se
                print(f"      fordított bitsorrenddel P(opt)={pct(rev['p_opt_raw'], 2)} -> a próba "
                      f"{'érzékeny' if sens else 'NEM érzékeny'} a bitsorrendre")
                ok &= sens
    ok &= selftest_routes(circs)
    ok &= selftest_normalize()
    print(f"  kingstoni referencia: " + "; ".join(f"{n}: érvényes {pct(r['feasible'])}" for n, r in ref.items()))
    print(f"  jóslatfájl SHA-256: {sha256(PRED_FILE)}")
    print("ÖNPRÓBA:", "RENDBEN" if ok else "HIBA")
    return 0 if ok else 1


def selftest_routes(circs):
    """A kényszerített utak kapuszáma és a nem szabványos kapuk felismerése, a Forte-1 célgépével egyező kapukészleten."""
    from qiskit import QuantumCircuit
    from qiskit.transpiler import CouplingMap, Target

    class FakeBe:
        target = Target.from_configuration(
            basis_gates=["cx", "h", "rx", "rxx", "ry", "ryy", "rz", "rzz", "s", "sdg", "swap", "sx", "sxdg", "t", "tdg",
                         "x", "y", "z", "measure"], num_qubits=NQ, coupling_map=CouplingMap.from_full(NQ))
    ok = True
    expect = {("zz", "w_only_r0_seed1013"): 16, ("zz", "cp_seq_r3_seed1013"): 124,
              ("cx", "w_only_r0_seed1013"): 16, ("cx", "cp_seq_r3_seed1013"): 160}
    for route in ("zz", "cx"):
        for name in CIRCUITS:
            t, g, s = transpile_best(circs[name], backend=FakeBe, seeds=range(3), route=route)
            want_ns = ["rxx", "ryy", "rzz"] if (route, name) == ("zz", "cp_seq_r3_seed1013") else None
            good = g["n2"] == expect[(route, name)] and g["identity_readout"] and                 (g["nonstd_ops"] == [] if route == "cx" else (want_ns is None or g["nonstd_ops"] == want_ns))
            print(f"  út {route}: {name}: 2q={g['n2']} (várt {expect[(route, name)]}) út={g['route']!r} "
                  f"nem szabványos kapuk={g['nonstd_ops']}" + ("" if good else "   <-- HIBA"))
            ok &= good
    q = QuantumCircuit(2); q.h(0); q.cx(0, 1); q.rzz(0.3, 0, 1); q.barrier(); q.measure_all()
    good = nonstd_ops(q) == ["rzz"]
    print(f"  nonstd_ops(h,cx,rzz) = {nonstd_ops(q)}" + ("" if good else "   <-- HIBA"))
    return ok & good


def selftest_normalize():
    B = lambda k: format(k, "012b")
    cases = [
        ({"0x1": 3}, {B(1): 3}, None),
        ({"counts": {"000000000010": 5}}, {B(2): 5}, None),
        ({B(5): 2, B(7): 1}, {B(5): 2, B(7): 1}, "bináris 12 bit"),
        ({"0x5": 2, "0xFFF": 1}, {B(5): 2, B(4095): 1}, "hexa"),
        ({"1": 3, "100000000000": 2}, {B(1): 3, B(2048): 2}, "nullákkal"),
        ({"1": 100, "10": 50, "100": 50}, {B(1): 100, B(10): 50, B(100): 50}, "decimális"),   # max hossz < 12 -> decimális
        ({"5": 3, "4095": 1}, {B(5): 3, B(4095): 1}, "decimális"),
        ({"0001 0000 0001": 4}, {"000100000001": 4}, None),
        ({B(1): 0.25, B(2): 0.75}, {B(1): 25, B(2): 75}, "valószínűség"),
        ({B(1): 0.3333, B(2): 0.3333, B(4): 0.3334}, {B(1): 3, B(2): 3, B(4): 3}, None),   # shots=9
        ({"histogram": {"3": 0.25, "4": 0.75}}, {B(3): 25, B(4): 75}, "histogram"),
        ({"results": {"counts": {B(1): 4.0}}}, {B(1): 4}, "darabszám"),
        ({"results": [{"counts": {B(1): 4}}]}, {B(1): 4}, None),
        ([{"counts": {B(1): 4}}], {B(1): 4}, None),
        ([{B(1): 4}], {B(1): 4}, None),
    ]
    ok = True
    for raw, want, fm in cases:
        shots = 9 if isinstance(raw, dict) and raw.get(B(4)) == 0.3334 else 100
        try:
            got, fmt = normalize_counts(raw, shots=shots)
        except ValueError as e:
            got, fmt = f"ValueError {e}", ""
        good = got == want and (fm is None or fm in fmt)
        print(f"  normalize_counts({str(raw)[:60]}) -> {str(got)[:60]} [{fmt}]" + ("" if good else "   <-- HIBA"))
        ok &= good
    bad = [{B(1): -1}, {"0x1": 1, B(1): 1}, {"1" * 36: 1}, {B(1): 0.5}, {B(1): 0.4, B(2): 0.55}, {}, {"4096": 1},
           {B(1): True}, {"abc": 1}, {B(1): 0.3, B(2): 0.69}, {"0x1000": 1}, [{"a": 1}, {"b": 2}], "x"]
    for raw in bad:
        try:
            normalize_counts(raw, shots=100)
            print(f"  normalize_counts({str(raw)[:50]}) NEM hibázott   <-- HIBA")
            ok = False
        except ValueError:
            pass
    return ok


def cmd_inspect(args):
    svc, org = connect()
    with svc:
        print(f"Szervezet: {org.name} ({org.id})")
        bal = balance(svc, org)
        print(f"Keret: Spark {bal[0]:g}, Full {bal[1]:g} kredit")
        for row in svc.backends(name="ionq"):
            print(f"  {row.get('short_code')}: {row.get('status')}, fogad jobot: {row.get('accepting_jobs')}, "
                  f"sor: {row.get('queue_depth')}")
        be = svc.return_backend(BACKEND)
        tgt = be.target
        print(f"\n{BACKEND}: {tgt.num_qubits} qubit; natív műveletek: {sorted(tgt.operation_names)}")
        print(f"  mintakorlát: min {getattr(be, '_min_shots', None)}, max {getattr(be, 'max_shots', None)}")
        print(f"  job-séma kulcsai: {schema_keys(be)}")
        for o in be.configuration_options():
            ch = [(c.value, c.title) for c in getattr(o, "choices", ())] if getattr(o, "choices", None) else ""
            print(f"    - {o.key} ({o.json_type}): alapérték {o.default!r}; {o.title}"
                  f"{'; választható: ' + str(ch) if ch else ''}{'; ' + o.description if o.description else ''}")
        deb = [k for k in schema_keys(be) if DEBIAS_RE.search(k)]
        print(f"  hibacsökkentési kulcs(ok): {deb or 'nincs -> a --submit-hoz --shots 499 kell'}")
        circs, _ = load_package()
        print("\nFordítás a Forte-1 célgépére (optimization_level=3, 6 mag):")
        for name in CIRCUITS:
            t, g, s = transpile_best(circs[name], backend=be, route=args.route)
            flag = "" if g["n2"] <= MAX_2Q[name] and not g["n_multi"] else "   <-- több a vártnál"
            ro = "" if g["identity_readout"] else f"   <-- a mérés nem 0..11 -> 0..11: {measure_map(t)}"
            print(f"  {name}: 2q={g['n2']} 1q={g['n1']} mérés={g['nm']} ({g['route']}, mag {s}); jóslat: érvényes "
                  f"{pct(predicted_valid(g['n2']))}; nem szabványos kapuk: {g['nonstd_ops'] or 'nincs'}{flag}{ro}")
        per = math.ceil(PRICE_TASK + args.shots * PRICE_SHOT)
        print(f"\nVárható ár (Public): jobonként ceil(0,18 + {args.shots} × 0,048) = {per} kredit, a két jobra {2 * per}.")
    return 0


def cmd_sim(args):
    """A teljes út (fordítás, QASM, feltöltés, ajánlat, job, letöltés, mérőszám) a platform ingyenes szimulátorán."""
    from openquantum_sdk.models import JobCreate
    H = load_ibm_helpers()
    circs, insts = load_package()
    ref = ibm_reference()
    svc, org = connect()
    run_dir = new_run_dir("sim")
    ok = True
    with svc:
        sch = svc.scheduler
        be = svc.return_backend(SIM_BACKEND)
        log = dict(backend=SIM_BACKEND, shots=SIM_SHOTS, circuits={})
        for name in CIRCUITS:
            t, g, s = transpile_best(circs[name], backend=be, seeds=range(2))
            print(f"  {name}: kiolvasás 0..11 -> 0..11: {'igen' if g['identity_readout'] else 'NEM'}")
            p = prepare(svc, org, be, SIM_BACKEND, t, f"oq1-sim-{name}", SIM_SHOTS, {}, plan="auto", priority="auto")
            if p["selection"]["total_credits"] != 0:
                raise SystemExit(f"A szimulátor ára nem 0 ({p['selection']}), megálltam. Semmit nem küldtem be.")
            sel = p["selection"]
            job = sch.create_job(JobCreate(job_preparation_id=p["preparation_id"],
                                           execution_plan_id=sel["execution_plan_id"],
                                           queue_priority_id=sel["queue_priority_id"]))
            job = sch.wait_for_job(job.id, timeout=3600, interval=5)
            raw = sch.download_job_output(job)
            write_json(os.path.join(run_dir, f"output_{name}.json"), raw)
            counts, _ = normalize_counts(raw, shots=SIM_SHOTS)
            met = H.metrics_from_counts(insts[name], counts)
            ideal = ref[name]["ideal_p_opt"]
            se = math.sqrt(ideal * (1 - ideal) / met["shots"])
            good = met["feasible_raw"] > 0.999 and abs(met["p_opt_raw"] - ideal) < 4 * se
            ok &= good
            print(f"  {name}: 2q={g['n2']} érvényes={pct(met['feasible_raw'])} P(opt)={pct(met['p_opt_raw'], 2)} "
                  f"(ideális {pct(ideal, 2)}, 4σ={pct(4 * se, 2)})" + ("" if good else "   <-- ELTÉR"))
            log["circuits"][name] = dict(job_id=job.id, gates=g, metrics={k: v for k, v in met.items() if k != "reg_weights"})
        write_json(os.path.join(run_dir, "sim.json"), log)
    print(f"SZIMULÁTOR-PRÓBA: {'RENDBEN' if ok else 'ELTÉR (lásd fent; a bitsorrendet ellenőrizd)'}  ->  {run_dir}")
    return 0 if ok else 1




def selected_circuits(args):
    """A beküldés sorrendje: a döntő KM r = 3 előbb, hogy ha a második beküldés elbukik, a fontosabb már bent legyen."""
    if args.circuits is None:
        names = SUBMIT_ORDER
    else:
        names = [c.strip() for c in args.circuits.split(",") if c.strip()]
        if not names:
            raise SystemExit(f"--circuits: üres választás ({args.circuits!r}); választható: {CIRCUITS}")
    bad = [n for n in names if n not in CIRCUITS]
    if bad:
        raise SystemExit(f"ismeretlen áramkör: {bad}; választható: {CIRCUITS}")
    return [n for n in SUBMIT_ORDER if n in names]


def _name_int(item, flag):
    """'NÉV=N' -> (NÉV, N); hibánál tiszta SystemExit."""
    if "=" not in item:
        raise SystemExit(f"{flag} NÉV=N alakú legyen, nem: {item!r}")
    k, v = (x.strip() for x in item.split("=", 1))
    if k not in CIRCUITS:
        raise SystemExit(f"{flag}: ismeretlen áramkör {k!r}; választható: {CIRCUITS}")
    try:
        return k, int(v)
    except ValueError:
        raise SystemExit(f"{flag}: a(z) {k} értéke egész szám legyen, nem: {v!r}")


def shots_map(args, names):
    """Áramkörönkénti mintaszám: --shots az alap, --shots-each NÉV=N felülírja (pl. a 25 kredites kerethez)."""
    out = {n: int(args.shots) for n in names}
    for it in args.shots_each or []:
        k, v = _name_int(it, "--shots-each")
        if k in out:
            out[k] = v
    return out


def expectations(args, names):
    """(várt összkredit vagy None, {áramkör: várt n2}). --yes mellett mindkettő kötelező, minden beküldött áramkörre."""
    exp_n2 = dict(_name_int(it, "--expect-n2") for it in args.expect_n2 or [])
    extra = [k for k in exp_n2 if k not in names]
    if extra:
        raise SystemExit(f"--expect-n2: nem beküldött áramkör: {extra}; a beküldendők: {names}")
    if args.yes:
        miss = []
        if args.expect_credits is None:
            miss.append("--expect-credits N")
        miss += [f"--expect-n2 {n}=N" for n in names if n not in exp_n2]
        if miss:
            raise SystemExit("A --yes (kérdezés nélküli beküldés) csak a várt értékek megadásával működik; hiányzik: "
                             + ", ".join(miss) + ". Semmit nem küldtem be.")
    return args.expect_credits, exp_n2


def _prepare_all(svc, org, args, strict=False, exp_n2=None):
    cfg = parse_config(args.config)
    names = selected_circuits(args)
    shots = shots_map(args, names)
    be = svc.return_backend(BACKEND)
    deb = check_debias(be, cfg, max(shots.values()), args.allow_debias)
    circs, _ = load_package()
    trans = {}
    for name in names:
        t, g, s = transpile_best(circs[name], backend=be, route=args.route)
        if not g["identity_readout"]:
            raise SystemExit(f"{name}: a fordítás után a mérés nem 0..11 -> 0..11 ({measure_map(t)}); megálltam, mert így "
                             "a kiolvasott bitsor sorrendje nem biztos. Semmit nem küldtem be.")
        if (g["n2"] > MAX_2Q[name] or g["n_multi"]) and not args.force:
            raise SystemExit(f"{name}: {g['n2']} kétqubites kapu (várt legfeljebb {MAX_2Q[name]}); megálltam (--force).")
        nonstd = g.get("nonstd_ops") or []
        if nonstd and strict and not args.allow_nonstd_gates:
            raise SystemExit(
                f"{name}: a fordítás nem szabványos kaput használ: {nonstd} ({g['route']}). Ezek nincsenek az stdgates.inc-ben, a "
                "feltöltés minden gate-definíciót eltávolít, így a QASM-ben definíció nélkül szerepelnek, és a szerver "
                "szögkonvenciója nem ellenőrzött: rossz szögekkel is lefuthatna, kreditért. Előbb --preflight, vagy "
                "--route cx (csak szabványos kapu); tudatos vállalás: --allow-nonstd-gates. Semmit nem küldtem be.")
        if nonstd:
            print(f"  FIGYELEM: {name}: nem szabványos kapuk a QASM-ben: {nonstd} (a szögkonvenció nem ellenőrzött; --preflight)")
        if strict and exp_n2 and name in exp_n2 and g["n2"] != exp_n2[name]:
            raise SystemExit(f"{name}: a kétqubites kapuszám {g['n2']}, a várt (--expect-n2) {exp_n2[name]}; megálltam. "
                             "Semmit nem küldtem be.")
        be.validate_circuit(t, shots=shots[name])
        trans[name] = (t, g, s)
    preps = [prepare(svc, org, be, BACKEND, trans[n][0], f"oq1-{n}", shots[n], cfg) for n in names]
    return be, cfg, deb, names, trans, preps


def cmd_quote(args):
    svc, org = connect()
    with svc:
        _, cfg, deb, names, trans, preps = _prepare_all(svc, org, args)
        for n in names:
            g = trans[n][1]
            print(f"  {n}: 2q={g['n2']} ({g['route']}; nem szabványos kapuk: {g['nonstd_ops'] or 'nincs'}) -> jóslat: "
                  f"érvényes {pct(predicted_valid(g['n2']))}")
        print("Árajánlat (NEM küldtem be semmit):")
        print_quotes(preps, balance(svc, org))
    return 0


def check_online(svc):
    """A Forte-1 sorának állapota beküldés előtt: Online és fogad jobot."""
    row = next((r for r in svc.backends(name="ionq") if r.get("short_code") == BACKEND), None)
    if row is None:
        raise SystemExit(f"A(z) {BACKEND} nem szerepel a gépek listáján; megálltam. Semmit nem küldtem be.")
    if row.get("status") != "Online" or row.get("accepting_jobs") is not True:
        raise SystemExit(f"A(z) {BACKEND} most nem fogad jobot (állapot: {row.get('status')}, fogad jobot: "
                         f"{row.get('accepting_jobs')}); megálltam. Semmit nem küldtem be.")
    return row


def save_sub(path, sub, tries=3):
    """submission.json mentése kis újrapróbálkozással; hamis, ha nem sikerült."""
    err = None
    for _ in range(tries):
        try:
            write_json(path, sub)
            return True
        except OSError as e:
            err = e
            time.sleep(1)
    print(f"  FIGYELEM: a {path} nem menthető ({err}); a job-azonosítókat a fenti kiírásból jegyezd fel!")
    return False


def reconcile_jobs(sch, org, names):
    """create_job hibája után: a portál job-listájában keres 'oq1-<áramkör>' nevű jobokat."""
    found = []
    try:
        for j in sch.list_jobs(org.id, limit=20).jobs:
            if j.name in {f"oq1-{n}" for n in names}:
                found.append(dict(id=j.id, name=j.name, status=j.status, submitted_at=j.submitted_at,
                                  credits_used=j.credits_used))
    except Exception as e:
        found.append(dict(error=f"{type(e).__name__}: {e}"))
    return found


def cmd_submit(args):
    from qiskit import qpy
    from openquantum_sdk.models import JobCreate
    names = selected_circuits(args)
    exp_credits, exp_n2 = expectations(args, names)      # --yes esetén hiányzó várt érték: még a bejelentkezés előtt megáll
    pred_hash = sha256(PRED_FILE)
    script_hash = sha256(os.path.abspath(__file__))
    print(f"Jóslat: {PRED_FILE}\n  SHA-256 {pred_hash}")
    svc, org = connect()
    with svc:
        sch = svc.scheduler
        be, cfg, deb, names, trans, preps = _prepare_all(svc, org, args, strict=True, exp_n2=exp_n2)
        for n in names:
            g = trans[n][1]
            print(f"  {n}: 2q={g['n2']} 1q={g['n1']} ({g['route']}; nem szabványos kapuk: {g['nonstd_ops'] or 'nincs'}) "
                  f"-> jóslat: érvényes {pct(predicted_valid(g['n2']))}")
        for p in preps:                                  # a szerver által visszaadott mintaszám egyezzen a kértel
            if p["shots_echo"] != p["shots"]:
                raise SystemExit(f"{p['name']}: kért mintaszám {p['shots']}, az előkészítés ezt adta vissza: "
                                 f"{p['shots_echo']}; megálltam. Semmit nem küldtem be.")
        shots = {p["name"][4:]: p["shots"] for p in preps}
        print(f"\nBeküldés: {BACKEND}, {PLAN} + {PRIORITY}, minták: {shots}, configuration_data {cfg}")
        bal = balance(svc, org)
        total = print_quotes(preps, bal)
        if total > bal[0] + bal[1]:
            raise SystemExit("Az ajánlat több, mint a keret; megálltam. Semmit nem küldtem be.")
        if exp_credits is not None and abs(total - exp_credits) > 1e-9:
            raise SystemExit(f"Az ajánlat összesen {total:g} kredit, a várt (--expect-credits) {exp_credits:g}; megálltam. "
                             "Semmit nem küldtem be.")
        check_online(svc)
        if not args.yes:
            try:
                ans = input(f"\nBeküldjem a(z) {len(names)} jobot ({', '.join(names)})? Ez kreditet használ. Írd be: igen  > ")
            except (EOFError, KeyboardInterrupt):
                print("\nNincs válasz a kérdésre. Nem küldtem be semmit.")
                return 1
            if ans.strip().lower() != "igen":
                print("Nem küldtem be semmit.")
                return 1
        run_dir = new_run_dir("submit")
        spath = os.path.join(run_dir, "submission.json")
        try:
            ibm_sha = sha256(IBM_RESULT)
        except OSError:
            ibm_sha = None
        shutil.copy2(PRED_FILE, os.path.join(run_dir, os.path.basename(PRED_FILE)))
        sub = dict(backend=BACKEND, organization_id=org.id, plan=PLAN, priority=PRIORITY, shots=shots,
                   configuration_data=cfg, debias_keys=deb, allow_debias=args.allow_debias, route_arg=args.route,
                   allow_nonstd_gates=args.allow_nonstd_gates, expect_credits=exp_credits, expect_n2=exp_n2,
                   predictions_file=os.path.basename(PRED_FILE), predictions_sha256=pred_hash,
                   script_file=os.path.basename(__file__), script_sha256=script_hash, ibm_result_sha256=ibm_sha,
                   created_local=_dt.datetime.now().isoformat(timespec="seconds"), balance_before=bal,
                   total_quoted_credits=total, target_ops=sorted(be.target.operation_names), circuits=names, transpiled={},
                   jobs=[], note="A kétqubites kapuszám a kliensoldali fordításé; az IonQ fordítója újrafordíthatja.")
        for n, p in zip(names, preps):
            t, g, s = trans[n]
            with open(os.path.join(run_dir, f"isa_{n}.qpy"), "wb") as f:
                qpy.dump(t, f)
            for suffix, key in (("raw", "qasm"), ("uploaded", "qasm_uploaded")):
                with open(os.path.join(run_dir, f"{n}.{suffix}.qasm"), "w", encoding="utf-8", newline="") as f:
                    f.write(p[key])
            sub["transpiled"][n] = dict(g, seed=s, predicted_valid=predicted_valid(g["n2"]))
            sub["jobs"].append(dict(circuit=n, job_id=None, status="előkészítve, még nincs beküldve",
                                    preparation_id=p["preparation_id"], quote=p["quote"], selection=p["selection"],
                                    shots=p["shots"], shots_echo=p["shots_echo"], configuration_data=p["configuration_data"],
                                    route=g["route"], n2=g["n2"], nonstd_ops=g["nonstd_ops"],
                                    uploaded_sha256=p["uploaded_sha256"]))
        write_json(spath, sub)                           # a create_job ELŐTT: ami a szerveren készül, itt is nyoma legyen
        for name, p, entry in zip(names, preps, sub["jobs"]):
            sel = p["selection"]
            try:
                job = sch.create_job(JobCreate(job_preparation_id=p["preparation_id"],
                                               execution_plan_id=sel["execution_plan_id"],
                                               queue_priority_id=sel["queue_priority_id"]))
            except Exception as e:
                entry["create_error"] = f"{type(e).__name__}: {e}"
                entry["status"] = "a create_job hibára futott; a portálon ellenőrizendő"
                found = reconcile_jobs(sch, org, [name])
                entry["reconcile_list_jobs"] = found
                save_sub(spath, sub)
                print(f"\nHIBA a(z) {name} job létrehozásakor: {entry['create_error']}")
                print(f"A list_jobs 'oq1-{name}' nevű találatai: {found or 'nincs'}")
                print("ELŐBB NÉZD MEG A PORTÁLT (www.openquantum.com/dashboard): lehet, hogy a job (és a kredit levonása) "
                      "mégis megtörtént. Nem próbáltam újra, és a többi jobot nem hoztam létre. A már beküldött "
                      f"job-azonosítók: {[j['job_id'] for j in sub['jobs'] if j.get('job_id')] or 'nincs'}; részletek: {spath}")
                return 2
            print(f"  beküldve: {name} -> job {job.id} ({job.status})")      # az azonosító azonnal látszik
            entry["job_id"], entry["status"] = job.id, job.status
            save_sub(spath, sub)
    print(f"\nKész: {run_dir}\nEredmény: python run_openquantum_ionq.py --fetch \"{run_dir}\" --wait")
    if args.wait:
        args.run_dirs = [run_dir]
        return cmd_fetch(args)
    return 0


def _job_ids(sub):
    return [j for j in sub.get("jobs", []) if j.get("job_id")]


def latest_run():
    """A legutóbbi runs/submit_*, amelynek submission.json-ában van job-azonosító; None, ha nincs."""
    for d in sorted(glob.glob(os.path.join(RUNS, "submit_*")), reverse=True):
        try:
            with open(os.path.join(d, "submission.json"), encoding="utf-8") as f:
                if _job_ids(json.load(f)):
                    return d
        except (OSError, ValueError):
            continue
    return None


def cmd_fetch(args):
    dirs = [os.path.normpath(d) for d in (args.run_dirs or [])]
    if not dirs:
        d = latest_run()
        if d is None:
            print("Nincs még beküldés job-azonosítóval (runs/submit_*/submission.json).")
            return 1
        dirs = [d]
    subs = []
    for d in dirs:
        path = os.path.join(d, "submission.json")
        if not os.path.isfile(path):
            print(f"Nincs ilyen run-mappa, vagy nincs benne submission.json: {d}")
            return 1
        try:
            with open(path, encoding="utf-8") as f:
                subs.append((d, path, json.load(f)))
        except ValueError as e:
            print(f"A {path} nem olvasható JSON ({e}).")
            return 1
    if not any(_job_ids(sub) for _, _, sub in subs):
        print("A megadott beküldések egyikében sincs job-azonosító (nem ment be job); nincs mit letölteni.")
        return 1
    svc, org = connect()
    raws = {}
    with svc:
        sch = svc.scheduler
        for i, (d, path, sub) in enumerate(subs):
            print(f"Run: {d}")
            for j in sub["jobs"]:
                if not j.get("job_id"):
                    print(f"  {j['circuit']}: nincs job-azonosító (nem ment be), kihagyva")
                    continue
                try:
                    if args.wait:
                        job = sch.wait_for_job(j["job_id"], timeout=args.timeout, interval=15, verbose=True,
                                               raise_on_failure=False, raise_on_timeout=False)
                    else:
                        job = sch.get_job(j["job_id"])
                except Exception as e:
                    j["fetch_error"] = f"{type(e).__name__}: {e}"
                    print(f"  {j['circuit']}: job {j['job_id']}: a státusz nem kérdezhető le ({j['fetch_error']})")
                    save_sub(path, sub)
                    continue
                j["status"], j["message"] = job.status, job.message
                j.pop("fetch_error", None)
                print(f"  {j['circuit']}: job {j['job_id']} -> {job.status}" + (f" ({job.message})" if job.message else ""))
                if job.status == "Completed":
                    try:
                        raw = sch.download_job_output(job)
                        write_json(os.path.join(d, f"output_{j['circuit']}.json"), raw)    # azonnal, nyersen
                        raws[(i, j["circuit"])] = raw
                        j["output_file"] = f"output_{j['circuit']}.json"
                    except Exception as e:
                        j["download_error"] = f"{type(e).__name__}: {e}"
                        print(f"    az eredmény nem tölthető le: {j['download_error']}")
                    if getattr(job, "calibration_data_url", None):
                        try:
                            write_json(os.path.join(d, f"calibration_{j['circuit']}.json"), sch.download_job_calibration(job))
                        except Exception as e:
                            print(f"    a kalibráció nem tölthető le: {e}")
                save_sub(path, sub)
    counts, meta = {}, {}
    for i, (d, path, sub) in enumerate(subs):               # normalizálás csak a letöltések után, hibánként elkapva
        for j in _job_ids(sub):
            c = j["circuit"]
            if (i, c) not in raws:
                continue
            try:
                n2 = (sub.get("transpiled") or {}).get(c, {}).get("n2", j.get("n2"))
                if n2 is None:
                    raise ValueError("a submission.json-ban nincs a kétqubites kapuszám (n2)")
                cnt, fmt = normalize_counts(raws[(i, c)], shots=j.get("shots"))
            except Exception as e:
                j["normalize_error"] = f"{type(e).__name__}: {e}"
                print(f"  {c}: az eredmény nem értelmezhető: {j['normalize_error']}")
                continue
            j.pop("normalize_error", None)
            j["format"] = fmt
            if c in counts:
                print(f"  {c} több mappában is szerepel; a későbbi ({d}) számít, a korábbi ({meta[c]['dir']}) nem.")
            counts[c] = cnt
            meta[c] = dict(dir=d, n2=n2, shots=j.get("shots"), format=fmt, route=j.get("route") or
                           (sub.get("transpiled") or {}).get(c, {}).get("route"),
                           nonstd_ops=j.get("nonstd_ops"))
        save_sub(path, sub)
    pending = [(j["circuit"], j.get("status")) for _, _, sub in subs for j in _job_ids(sub) if j.get("status") not in TERMINAL]
    if pending:
        print(f"Még nem lefutott job(ok): {pending}. Később futtasd újra a --fetch-et (vagy --wait). Nem értékeltem ki.")
        return 1
    if not counts:
        print("Nincs értelmezhető eredmény (a jobok elbuktak, megszakadtak, vagy a kimenet nem értelmezhető); nincs mit kiértékelni.")
        return 1
    out_dir = dirs[0] if len(dirs) == 1 else new_run_dir("eval")
    return evaluate(out_dir, subs, counts, meta)


def evaluate(out_dir, subs, counts, meta):
    """subs: [(mappa, submission.json útvonal, tartalom)]; counts/meta: áramkör -> darabszámok / n2, mintaszám, formátum."""
    H = load_ibm_helpers()
    _, insts = load_package()
    ref = ibm_reference()
    cur_pred, cur_script = sha256(PRED_FILE), sha256(os.path.abspath(__file__))
    try:
        cur_ibm = sha256(IBM_RESULT)
    except OSError:
        cur_ibm = None
    rows, out = [], dict(run_dirs=[d for d, _, _ in subs], circuits={})
    names = [n for n in CIRCUITS if n in counts]
    warn, info = [], []
    for name in names:
        met = H.metrics_from_counts(insts[name], counts[name])
        m = meta[name]
        pred = predicted_valid(m["n2"])
        r = ref[name]
        p2 = abs(met["feasible_raw"] - pred) <= 2 * met["feasible_se"] + MODEL_TOL
        tot = sum(counts[name].values())
        if m["shots"] is not None and tot != m["shots"]:
            warn.append(f"{name}: a kimenet mintaszáma {tot}, a kért {m['shots']}; a kiértékelés a kapott számokkal készült.")
        out["circuits"][name] = dict(n2=m["n2"], route=m["route"], nonstd_ops=m["nonstd_ops"], shots_requested=m["shots"],
                                     shots_counted=tot, format=m["format"], run_dir=m["dir"], predicted_valid=pred,
                                     p2_model_ok=p2, ibm=r, ionq={k: v for k, v in met.items()})
        rows.append((name, m["n2"], met, pred, r, p2))
    name3 = "cp_seq_r3_seed1013"
    if name3 in counts:
        m3, r3 = out["circuits"][name3]["ionq"], ref[name3]
        d = m3["feasible_raw"] - r3["feasible"]
        s = math.sqrt(m3["feasible_se"] ** 2 + r3["feasible_se"] ** 2)
        p1 = dict(diff=d, se=s, verdict="jobb" if d > 2 * s else ("rosszabb" if d < -2 * s else "nem dönthető el"))
        # Bitsorrend-próba: helyes sorrendben a P(opt) messze a fordított sorrendű fölött van (ideálisan 18,4% vs 0,03%).
        rev = H.metrics_from_counts(insts[name3], {k[::-1]: v for k, v in counts[name3].items()})
        out["reversed_order_p_opt_raw"] = rev["p_opt_raw"]
        if rev["p_opt_raw"] > m3["p_opt_raw"] + 2 * m3["p_opt_raw_se"]:
            warn.append(f"GYANÚS BITSORREND: fordított sorrenddel a nyers P(opt) {pct(rev['p_opt_raw'], 2)}, a feltételezett "
                        f"sorrenddel {pct(m3['p_opt_raw'], 2)}. Ne értékeld ki, amíg a kiolvasási konvenciót nem tisztáztad.")
    else:
        p1 = dict(verdict="nincs adat (a KM r = 3 nem futott le)")
    missing = [n for n in CIRCUITS if n not in counts]
    p2_all = all(x[5] for x in rows) if not missing else None
    p2_verdict = "nem teljes" if missing else ("tart" if p2_all else "elbukik")
    pred_ok = True
    for d, _, sub in subs:                                   # hash-ellenőrzések beküldésenként
        rec = sub.get("predictions_sha256")
        ok = rec == cur_pred
        pred_ok &= ok
        if not ok:
            warn.append(f"{os.path.basename(d)}: a jóslatfájl a beküldés óta megváltozott (rögzített {str(rec)[:12]}…, mostani "
                        f"{cur_pred[:12]}…); a kiértékelés a beküldéskori hash-hez képest érvénytelen.")
        for key, cur, what in (("script_sha256", cur_script, "a szkript"), ("ibm_result_sha256", cur_ibm, "a kingstoni eredményfájl")):
            if sub.get(key) is None:
                info.append(f"{os.path.basename(d)}: {what} hash-e nincs rögzítve")
            elif sub[key] != cur:
                info.append(f"{os.path.basename(d)}: {what} a beküldés óta megváltozott")
    out.update(P1=p1, P2=dict(model_ok=p2_all, verdict=p2_verdict, circuits=names, missing=missing), warnings=warn, info=info,
               predictions_sha256_ok=pred_ok)
    os.makedirs(out_dir, exist_ok=True)
    write_json(os.path.join(out_dir, "eval_oq1.json"), out)
    shots_txt = ", ".join(f"{n}: {out['circuits'][n]['shots_counted']}" for n in names)
    cfgs = {json.dumps(sub.get("configuration_data"), sort_keys=True, default=str) for _, _, sub in subs}
    lines = [f"# OQ1 kiértékelés: IonQ Forte-1 vs ibm_kingston (1013-as példány)", "",
             f"Run: {', '.join('`' + os.path.basename(d) + '`' for d, _, _ in subs)}; minták (kapott): {shots_txt}; "
             f"configuration_data: `{' | '.join(sorted(cfgs))}`; a jóslatfájl hash-e {'egyezik' if pred_ok else 'NEM egyezik'}.", "",
             "| Áramkör | 2q (IonQ / kingston CZ) | érvényes: IonQ / jóslat / kingston | nyers P(opt): IonQ / kingston | "
             "utószűrt P(opt): IonQ / kingston | ideális | P2 (modell) |",
             "|---|---|---|---|---|---|---|"]
    for name, n2, met, pred, r, p2 in rows:
        lines.append(
            f"| {name} | {n2} / {r['cz']} | {pct(met['feasible_raw'])} ± {100 * met['feasible_se']:.1f} / {pct(pred)} / "
            f"{pct(r['feasible'])} ± {100 * r['feasible_se']:.1f} | {pct(met['p_opt_raw'], 2)} ± {100 * met['p_opt_raw_se']:.2f} / "
            f"{pct(r['p_opt_raw'], 2)} | {pct(met['p_opt_post'], 1)} / {pct(r['p_opt_post'], 1)} | {pct(r['ideal_p_opt'], 1)} | "
            f"{'tart' if p2 else 'elbukik'} |")
    p1_txt = (f"d = {100 * p1['diff']:+.1f} pont, 2s = {200 * p1['se']:.1f} pont -> **{p1['verdict']}**"
              if "diff" in p1 else p1["verdict"])
    p2_txt = (f"**nem teljes** (hiányzik: {', '.join(missing)}; a meglévő áramkör(ök) soronkénti eredménye a táblában)"
              if missing else f"{p2_verdict} ({', '.join(names)}; tűrés: 2·se + {100 * MODEL_TOL:.0f} pont)")
    lines += [""] + [f"- **{w}**" for w in warn] + [
        f"- **P1 (KM r = 3, jobb-e a kingstonnál):** {p1_txt}.",
        f"- **P2 (modell):** {p2_txt}.",
        f"- **Nyers P(opt):** csak kiírva; {shots_txt} mintánál a 6,25%-os alapvonal átlépése nem dönthető el.",
        "- **Út / kapuk:** " + "; ".join(f"{n}: {out['circuits'][n]['route']}, 2q={out['circuits'][n]['n2']}, nem szabványos kapuk: "
                                      f"{out['circuits'][n]['nonstd_ops'] or 'nincs'}" for n in names),
        "- **Kimeneti formátum:** " + "; ".join(f"{n}: {out['circuits'][n]['format']}" for n in names),
        "- A kétqubites kapuszám a kliensoldali fordításé; az IonQ fordítója újrafordíthatja."]
    lines += [f"- {x}" for x in info]
    with open(os.path.join(out_dir, "eval_oq1.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


# ----------------------------------------------------------------------------
# --preflight: ingyenes ellenőrzés a drága beküldés előtt
# ----------------------------------------------------------------------------
def first_2q_gates(qc, n=15):
    out = []
    for ins in qc.data:
        op = ins.operation
        if op.num_qubits == 2 and op.name != "barrier":
            ps = []
            for x in op.params:
                try:
                    ps.append(round(float(x), 6))
                except (TypeError, ValueError):
                    ps.append(str(x))
            out.append((op.name, [qc.find_bit(q).index for q in ins.qubits], ps))
            if len(out) >= n:
                break
    return out


def _gate_list(obj):
    """A JSON első, 'gate' kulcsú elemekből álló listája (a szerver átírt bemenetének kapulistája)."""
    if isinstance(obj, list) and obj and all(isinstance(x, dict) for x in obj) and any("gate" in x for x in obj):
        return obj
    for v in (obj.values() if isinstance(obj, dict) else obj if isinstance(obj, list) else []):
        r = _gate_list(v)
        if r is not None:
            return r
    return None


def _gate_qubits(g):
    qs = []
    for k in ("target", "targets", "control", "controls", "qubits", "qubit"):
        v = g.get(k)
        qs += [v] if isinstance(v, int) else [x for x in v if isinstance(x, int)] if isinstance(v, list) else []
    return qs


def summarize_processed(text, n=15):
    """A szerver átírt bemenetének rövid összefoglalója (sorok): típus, hossz, kapuhisztogram, az első kétqubites kapuk."""
    lines = [f"típus: {'OpenQASM' if 'OPENQASM' in text[:300] else 'szöveg'}, hossz: {len(text)} karakter"]
    try:
        obj = json.loads(text)
    except ValueError:
        obj = None
    if obj is None:
        two = [l.strip() for l in text.splitlines() if re.search(r"q\[\d+\]\s*,\s*q\[\d+\]", l)][:n]
        return lines + [f"az első {len(two)} kétqubites sor:"] + [f"  {l}" for l in two]
    lines[0] = f"típus: JSON, hossz: {len(text)} karakter"
    gates = _gate_list(obj)
    if gates is None:
        top = list(obj)[:10] if isinstance(obj, dict) else type(obj).__name__
        return lines + [f"nem találtam kapulistát; legfelső kulcsok: {top}"]
    hist = {}
    for g in gates:
        hist[str(g.get("gate"))] = hist.get(str(g.get("gate")), 0) + 1
    two = [g for g in gates if len(_gate_qubits(g)) >= 2][:n]
    return lines + [f"kapuhisztogram: {dict(sorted(hist.items()))}", f"az első {len(two)} kétqubites kapu:"] + \
        [f"  {json.dumps(g, ensure_ascii=False)}" for g in two]


def sim_check(svc, org, sbe, name, stripped, inst, ideal, run_dir):
    """A pontosan feltöltendő bájtok a platform szimulátorán. Vissza: dict(verdict=PASS|ELTÉR|nem dönthető el, ...)."""
    from openquantum_sdk.models import JobCreate, JobPreparationCreate
    sch = svc.scheduler
    H = load_ibm_helpers()
    try:
        up = sch.upload_job_input(file_content=stripped)
        conf = sbe.job_configuration_data(shots=SIM_SHOTS)
        resp = sch.prepare_job(JobPreparationCreate(
            organization_id=org.id, backend_class_id=SIM_BACKEND, name=f"oq1-preflight-sim-{name}", upload_endpoint_id=up,
            job_subcategory_id=SUBCATEGORY, shots=SIM_SHOTS, configuration_data=conf, submitted_with="sdk",
            input_format="qasm"))
        res = sch.wait_for_preparation(resp.id, timeout=900, interval=3.0)
        sel = sch.choose_plan_and_priority(res, execution_plan="auto", queue_priority="auto")
    except Exception as e:
        return dict(verdict="nem dönthető el", message=f"a szimulátor-előkészítés elbukott: {type(e).__name__}: {e}")
    if sel.total_cost != 0:
        raise SystemExit(f"A szimulátor ára nem 0 ({sel.total_cost}), megálltam. Semmit nem küldtem be.")
    job_id = None
    try:
        job = sch.create_job(JobCreate(job_preparation_id=resp.id, execution_plan_id=sel.execution_plan_id,
                                       queue_priority_id=sel.queue_priority_id))
        job_id = job.id
        job = sch.wait_for_job(job.id, timeout=3600, interval=5)
        raw = sch.download_job_output(job)
        write_json(os.path.join(run_dir, f"sim_output_{name}.json"), raw)
        counts, fmt = normalize_counts(raw, shots=SIM_SHOTS)
        met = H.metrics_from_counts(inst, counts)
    except Exception as e:
        return dict(verdict="nem dönthető el", job_id=job_id, message=f"a szimulátor-job elbukott: {type(e).__name__}: {e}")
    se = math.sqrt(ideal * (1 - ideal) / met["shots"])
    good = met["feasible_raw"] > 0.999 and abs(met["p_opt_raw"] - ideal) < 4 * se
    return dict(verdict="PASS" if good else "ELTÉR", job_id=job_id, format=fmt, ideal_p_opt=ideal, four_sigma=4 * se,
                metrics={k: v for k, v in met.items() if k != "reg_weights"})


def cmd_preflight(args):
    """Ingyenes: nyers és feltöltött QASM mentése, a Forte-1 előkészítése (create_job nélkül), a szerver átírt bemenetének
    letöltése, és a feltöltött bájtok futtatása a platform szimulátorán."""
    circs, insts = load_package()
    ref = ibm_reference()
    cfg = parse_config(args.config)
    names = selected_circuits(args)
    shots = shots_map(args, names)
    svc, org = connect()
    run_dir = new_run_dir("preflight")
    log = dict(backend=BACKEND, sim_backend=SIM_BACKEND, route=args.route, shots=shots, configuration_data=cfg,
               created_local=_dt.datetime.now().isoformat(timespec="seconds"), circuits={})
    allok = True
    with svc:
        be = svc.return_backend(BACKEND)
        sbe = svc.return_backend(SIM_BACKEND)
        for name in names:
            print(f"\n=== {name} ===")
            rec = log["circuits"][name] = {}
            t, g, s = transpile_best(circs[name], backend=be, route=args.route)
            payload = export_payload(t, be)
            stripped = uploaded_bytes(payload)
            for suffix, data in (("raw", payload), ("uploaded", stripped)):
                with open(os.path.join(run_dir, f"{name}.{suffix}.qasm"), "wb") as f:
                    f.write(data)
            rec.update(route=g["route"], n2=g["n2"], nonstd_ops=g["nonstd_ops"], identity_readout=g["identity_readout"],
                       uploaded_sha256=hashlib.sha256(stripped).hexdigest(), seed=s)
            print(f"  út: {g['route']} (mag {s}), 2q={g['n2']}, nem szabványos kapuk: {g['nonstd_ops'] or 'nincs'}, kiolvasás "
                  f"0..11->0..11: {'igen' if g['identity_readout'] else 'NEM'}; feltöltött QASM SHA-256 {rec['uploaded_sha256'][:16]}…")
            print("  a saját első 15 kétqubites kapunk (név, qubitek, szögek):")
            for gt in first_2q_gates(t):
                print(f"    {gt}")
            # (b) Forte-előkészítés, create_job nélkül
            try:
                p = prepare(svc, org, be, BACKEND, t, f"oq1-preflight-{name}", shots[name], cfg)
                rec.update(quote=p["quote"], selection=p["selection"], shots_echo=p["shots_echo"],
                           processed_data=p["processed"] is not None, processed_url_present=p["has_processed_url"],
                           processed_error=p["processed_error"], prepare_message=p["message"])
                print(f"  Forte-előkészítés: {p['selection']['plan']} + {p['selection']['priority']} = "
                      f"{p['selection']['total_credits']} kredit, minták (szerver): {p['shots_echo']}")
                if p["processed"] is not None:
                    with open(os.path.join(run_dir, f"processed_{name}.txt"), "w", encoding="utf-8") as f:
                        f.write(p["processed"])
                    try:
                        write_json(os.path.join(run_dir, f"processed_{name}.json"), json.loads(p["processed"]))
                    except ValueError:
                        pass
                    print("  a szerver átírt bemenete (processed_data):")
                    for l in summarize_processed(p["processed"]):
                        print(f"    {l}")
                elif p["has_processed_url"]:
                    print(f"  processed_data: a letöltés elbukott: {p['processed_error']}")
                else:
                    print("  processed_data: nincs (az eredeti feltöltés fut)")
            except Exception as e:
                rec.update(prepare_error=f"{type(e).__name__}: {e}")
                print(f"  Forte-előkészítés elbukott: {rec['prepare_error']}")
            # (c) a pontosan feltöltendő bájtok a szimulátoron
            sim = rec["sim"] = sim_check(svc, org, sbe, name, stripped, insts[name], ref[name]["ideal_p_opt"], run_dir)
            m = sim.get("metrics")
            print(f"  szimulátor-ellenőrzés: {sim['verdict']}" + (
                f" (érvényes={pct(m['feasible_raw'])}, P(opt)={pct(m['p_opt_raw'], 2)}, ideális {pct(sim['ideal_p_opt'], 2)}, "
                f"4σ={pct(sim['four_sigma'], 2)}; formátum: {sim['format']})" if m else f": {sim.get('message')}"))
            allok &= sim["verdict"] == "PASS" and "prepare_error" not in rec
    write_json(os.path.join(run_dir, "preflight.json"), log)
    verd = {n: r["sim"]["verdict"] for n, r in log["circuits"].items()}
    print(f"\nPREFLIGHT: {'RENDBEN' if allok else 'NEM MINDEN RENDBEN / nem dönthető el'} {verd}  ->  {run_dir}")
    return 0 if allok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    for flag in ("--selftest", "--inspect", "--sim", "--preflight", "--quote", "--submit"):
        g.add_argument(flag, action="store_true")
    g.add_argument("--fetch", nargs="*", metavar="RUN_DIR")
    ap.add_argument("--shots", type=int, default=SHOTS)
    ap.add_argument("--shots-each", action="append", metavar="NÉV=N",
                    help="áramkörönkénti mintaszám, felülírja a --shots-ot (pl. cp_seq_r3_seed1013=300)")
    ap.add_argument("--circuits", help=f"vesszővel elválasztva, a --quote/--submit/--preflight-hoz (alap: mind; {','.join(CIRCUITS)})")
    ap.add_argument("--route", choices=ROUTES, default="auto", help="fordítási út a Forte-1-re (alap: auto)")
    ap.add_argument("--config", action="append", metavar="KULCS=ÉRTÉK")
    ap.add_argument("--allow-debias", action="store_true")
    ap.add_argument("--allow-nonstd-gates", action="store_true",
                    help="engedi az stdgates.inc-ben nem szereplő kapukat (rzz/rxx/ryy)")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--wait", action="store_true")
    ap.add_argument("--timeout", type=int, default=6 * 3600, help="--wait legfeljebb ennyi másodpercig vár (alap 6 óra)")
    ap.add_argument("--yes", action="store_true", help="kérdezés nélkül beküld; --expect-credits és --expect-n2 kell hozzá")
    ap.add_argument("--expect-credits", type=float, metavar="N", help="megáll, ha az összes ajánlott kredit nem N")
    ap.add_argument("--expect-n2", action="append", metavar="NÉV=N",
                    help="megáll, ha a NÉV áramkör kétqubites kapuszáma nem N")
    args = ap.parse_args(argv)
    args.run_dirs = None
    if args.fetch is not None:
        args.run_dirs = args.fetch
        return cmd_fetch(args)
    if args.selftest:
        return cmd_selftest(args)
    if args.inspect:
        return cmd_inspect(args)
    if args.sim:
        return cmd_sim(args)
    if args.preflight:
        return cmd_preflight(args)
    if args.quote:
        return cmd_quote(args)
    return cmd_submit(args)


if __name__ == "__main__":
    sys.exit(main())
