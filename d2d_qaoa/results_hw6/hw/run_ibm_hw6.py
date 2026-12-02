#!/usr/bin/env python
"""run_ibm_hw2.py: a MÁSODIK hardveres futás csomagja az IBM ibm_kingston gépére (a v3 futtató, run_ibm_v3.py
kiterjesztése). EZT A FÁJLT TE FUTTATOD. A csomagot a results_hw2/build_hw2_package.py készítette; az semmit nem
küldött be és nem jelentkezett be sehova. Ez a szkript is csak a --submit / --real-dryrun / --fetch kapcsolókkal nyúl
az IBM-fiókhoz.

=== Az IBM-fiók megadása (a token NEM kerül sem ebbe a fájlba, sem más fájlba ebben a mappában; ez a szkript soha nem
    olvas be, nem kér be és nem ír ki tokent, csak a QiskitRuntimeService() hívást használja) ===
Ugyanúgy, mint a run_ibm_v3.py-nál (lásd annak a fejlécét): vagy QiskitRuntimeService.save_account(...) egyszer (a
kulcs ekkor TITKOSÍTATLANUL a ~/.qiskit/qiskit-ibm.json fájlba kerül), vagy csak erre a munkamenetre a
QISKIT_IBM_TOKEN / QISKIT_IBM_INSTANCE / QISKIT_IBM_CHANNEL környezeti változók.

=== Mi más, mint a v3 futtatóban ===
A csomag JOBOK ("karok", angolul arm) LISTÁJA. Minden karnak saját neve, áramkörlistája, mintaszáma, régiója és saját
Sampler-beállítása van: DD be/ki, DD-sorozat (XpXm / XY4), gate twirling be/ki. Egy kar = egy IBM-job. A karok a
package_meta.json "jobs" listájában vannak; a beküldéskor a submission.json-ba karnévvel kerülnek be, és a --fetch a
kar neve szerint (nem a DD logikai értéke szerint) ellenőriz.
  J1_main12   12 qubit, DD ki, twirling be: 5 példány x 10 konfiguráció + 5 SPAM + 2 "W + várakozás" áramkör
  J2_*        12 qubit, DD/twirling karok: 5 példány x {KM r=3, gamma=0, csak W} + 2 SPAM
                J2_A1, J2_A2 = DD ki + twirling (A/A ismétlés: a beküldési sorrendben a többi kart közrefogják)
                J2_xpxm, J2_xy4 = DD (XpXm, XY4) + twirling;  J2_notwirl = DD ki, twirling ki
  J3_q15      15 qubit, DD ki, twirling be: 5 példány x {KM r=2, r=3, fordított előjel r=3, csak W} + 2 SPAM

=== Használat ===
    python run_ibm_hw2.py                     # SZÁRAZ FUTÁS, fiók NEM kell: FakeKingston-ra fordít, kiírja a CZ-számokat
                                              #   és karonként + összesen az ELSZÁMOLT gépidő becslését. Nem küld be semmit.
    python run_ibm_hw2.py --real-dryrun       # a VALÓDI gép aktuális kalibrációjára fordít (fiók kell), NEM küld be semmit
    python run_ibm_hw2.py --submit            # karonként egy jobot küld be. QPU-időt használ! Előbb kiírja a gépet, a
                                              #   régiókat, karonként a beállításokat és a becsült elszámolt időt, és csak
                                              #   akkor küld, ha begépeled: igen   (--yes: kérdés nélkül)
    python run_ibm_hw2.py --fetch [JOB ...]   # nyers counts + ISA + kalibráció mentése (runs/), mérőszámok, SPAM-korrekció,
                                              #   karok összevetése. Job-azonosító nélkül: a legutóbbi beküldés összes jobja.
    python run_ibm_hw2.py --local-sim         # fiók nélkül: ugyanez az út végig a helyi SamplerV2(FakeKingston) szimulátoron
                                              #   (a helyi mód a DD-t és a twirlinget FIGYELMEN KÍVÜL HAGYJA)
    python run_ibm_hw2.py --analyse RUN_DIR   # egy már letöltött futás újraértékelése (fiók nem kell)
    python run_ibm_hw2.py --selftest          # önellenőrzés (fiók nélkül)
  További kapcsolók: --arms A,B,... (csak ezek a karok; alapértelmezés: mind), --ring pinned|auto, --shots N (minden
  karra), --max-exec-s N (minden karra; alapértelmezés: karonként 2 x becsült elszámolt idő + 20 s), --budget-s N (a
  --submit megáll, ha az összes kar becsült elszámolt ideje ennél több; alapértelmezés 200 s).

Régiók: a 12 qubites karok a v3 RÖGZÍTETT gyűrűjén és elrendezésén futnak (ugyanaz, mint az első futásé). A 15 qubites
kar egy rögzített, összefüggő 15 qubites régión (12-es gyűrű + 3 szomszédos qubit) fut; a csomag tartalék-jelölteket is
tárol. A választás determinisztikus: a rögzített régió marad, KIVÉVE ha az élő kalibráció szerint hibás/hiányzó qubitje
vagy éle van; ekkor a szkript FIGYELMEZTET, és a legjobb használható jelöltet használja. --ring auto: a legjobb
pontszámú jelölt az aktuális kalibráción. A ténylegesen használt régió a runs/.../submission.json-ba kerül.

Elszámolt idő becslése: modell = minták x (áramkörhossz + 250 us ismétlési késleltetés) jobonként; elszámolt ~
max(1,047 x modell + 3,95 s, 1,290 x modell). EGYETLEN mért pontból (az első futás 21 s-os jobjából) kalibrált szabály.
Jobonként végrehajtási időkorlát van beállítva (sampler.options.max_execution_time). Job mód, nincs Batch / Session.
"""
import argparse
import glob
import hashlib
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "4")      # megosztott gép: a helyi szimuláció legfeljebb 4 szálat használjon

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BACKEND = "ibm_kingston"
SEEDS_TRANSPILER = list(range(10))
REP_DELAY_S = 250e-6            # feltevés a QPU-idő becsléséhez (az IBM alapértelmezett ismétlési késleltetése)
NOMINAL = {12: (300, 30e-6), 15: (500, 30e-6)}     # névleges áramkör (CZ-szám, hossz) a régiók rangsorolásához
BILL_SLOPE, BILL_FIXED, BILL_PROP = 1.047, 3.95, 1.290   # elszámolt ~ max(1.047*modell + 3.95 s, 1.290*modell)
BUDGET_S = 200.0                # egy futási nap becsült elszámolt idejének felső korlátja (--budget-s)
DELAY_ALIGN_DT = 16             # a "W + várakozás" késleltetését ennyi dt többszörösére kerekítjük


def billed_estimate(model_s):
    """Elszámolt gépidő becslése a modellidőből (minták x (hossz + 250 us)); az első futás egyetlen mért jobjából."""
    return max(BILL_SLOPE * model_s + BILL_FIXED, BILL_PROP * model_s)


def default_max_exec(billed_s):
    return int(math.ceil(2.0 * billed_s + 20.0))


def set_low_priority():
    """BelowNormal prioritás (megosztott gép). A kezelő 64 bites: argtypes nélkül a ctypes csonkolná, és a hívás némán elbukna."""
    try:
        if os.name == "nt":
            import ctypes
            k = ctypes.windll.kernel32
            k.GetCurrentProcess.restype = ctypes.c_void_p
            k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
            k.SetPriorityClass.restype = ctypes.c_int
            return bool(k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000))   # BELOW_NORMAL_PRIORITY_CLASS
        os.nice(10)
        return True
    except Exception:
        return False


# ----------------------------------------------------------------------------
# Csomag
# ----------------------------------------------------------------------------
def load_package(here=HERE):
    """Vissza: (meta, logikai áramkörök szótára név szerint). A származtatott ("w_delay") áramköröknek nincs saját
    QPY-fájljuk: fordításkor készülnek az alap-áramkörükből."""
    from qiskit import qpy
    with open(os.path.join(here, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    logical = {}
    for name, c in meta["circuits"].items():
        if c.get("logical_file"):
            with open(os.path.join(here, "qpy", c["logical_file"]), "rb") as fh:
                logical[name] = qpy.load(fh)[0]
    return meta, logical


def select_arms(meta, names=None):
    arms = meta["jobs"]
    if not names:
        return list(arms)
    known = {a["arm"] for a in arms}
    bad = [n for n in names if n not in known]
    if bad:
        raise SystemExit(f"ismeretlen kar: {bad}; a csomag karjai: {sorted(known)}")
    return [a for a in arms if a["arm"] in names]       # a csomag sorrendjében


def options_text(o):
    dd = f"DD {o['dd_sequence']}" if o["dd"] else "DD ki"
    return f"{dd}, twirling {'be' if o['twirling'] else 'ki'}"


# ----------------------------------------------------------------------------
# Mérőszámok
# ----------------------------------------------------------------------------
def assignment_cost(inst, a):
    p, m = inst["p"], inst["m"]
    beta, gamma = np.array(inst["beta"]), np.array(inst["gamma"])
    c = 0.0
    for k in range(p):
        if a[k] == m:
            c += gamma[k]
            continue
        for l in range(p):
            if l != k and a[l] == a[k]:
                c += beta[k, l, a[k]]
    return c


def register_weights(counts, p, m):
    """Regiszterenkénti Hamming-súly eloszlása: w[k][h] = azon minták aránya, ahol a k. regiszterben h darab 1-es van."""
    s = m + 1
    w = np.zeros((p, s + 1))
    S = 0.0
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]
        S += n
        for k in range(p):
            w[k, b[k * s:(k + 1) * s].count("1")] += n
    return (w / S).tolist() if S else w.tolist()


def metrics_from_counts(inst, counts, p=None, m=None):
    """Bitsor (Qiskit little-endian: a jobb szélső karakter a 0. qubit); a k*(m+1)+j qubit jelentése: a k. pár a j. opciót
    használja (j = m: elutasítás). Érvényes = minden párnál pontosan egy 1-es. inst=None (SPAM, W + várakozás): csak az
    érvényes arány és a Hamming-súlyok. Az *_se mezők binomiális mintavételi hibák (egy áramkör)."""
    if inst is not None:
        p, m = inst["p"], inst["m"]
    s = m + 1
    S = nf = nopt = 0.0
    excess = 0.0
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]
        S += n
        regs = [b[k * s:(k + 1) * s] for k in range(p)]
        if all(rg.count("1") == 1 for rg in regs):
            nf += n
            if inst is not None:
                c = assignment_cost(inst, [rg.index("1") for rg in regs])
                nopt += n * (abs(c - inst["opt"]) < 1e-9)
                excess += n * (c - inst["opt"]) / inst["opt"]
    f = nf / S
    out = dict(shots=S, n_feasible=nf, feasible_raw=f, feasible_se=math.sqrt(max(f * (1 - f), 0.0) / S),
               reg_weights=register_weights(counts, p, m))
    if inst is None:
        return out
    po = nopt / S
    post = (nopt / nf) if nf else None
    out.update(n_opt=nopt, p_opt_raw=po, p_opt_raw_se=math.sqrt(max(po * (1 - po), 0.0) / S), p_opt_post=post,
               p_opt_post_se=(math.sqrt(max(post * (1 - post), 0.0) / nf) if nf else None),
               rel_excess_post=(excess / nf) if nf else None, shots_per_feasible=(S / nf) if nf else None)
    return out


def pub_counts(pub_result):
    """Counts egy SamplerV2 pub-eredményből (a mérési regiszter neve 'meas'; ha más, az elsőt veszi)."""
    data = pub_result.data
    reg = getattr(data, "meas", None)
    if reg is None:
        reg = next(iter(data.values()))
    return {k: int(v) for k, v in reg.get_counts().items()}


# ---- SPAM: kiolvasási (assignment) mátrix a jobon belüli |0...0> és |1...1> áramkörökből ----
_MASKS = {}


def state_masks(inst, p=None, m=None):
    """(érvényes maszk, optimum maszk) a 2^n bitsoron (index = int(bitsor, 2), a 0. qubit a legkisebb helyiérték)."""
    if inst is not None:
        p, m = inst["p"], inst["m"]
    key = (p, m, None if inst is None else json.dumps([inst["beta"], inst["gamma"], inst["opt"]]))
    if key in _MASKS:
        return _MASKS[key]
    s, n = m + 1, p * (m + 1)
    idx = np.arange(1 << n)
    feas = np.ones(1 << n, dtype=bool)
    for k in range(p):
        w = sum((idx >> (k * s + j)) & 1 for j in range(s))
        feas &= w == 1
    opt = np.zeros(1 << n, dtype=bool)
    if inst is not None:
        for i in np.where(feas)[0]:
            a = [next(j for j in range(s) if (int(i) >> (k * s + j)) & 1) for k in range(p)]
            opt[i] = abs(assignment_cost(inst, a) - inst["opt"]) < 1e-9
    _MASKS[key] = (feas, opt)
    return feas, opt


def prob_vector(counts, n):
    v = np.zeros(1 << n)
    for k, c in counts.items():
        v[int(k.replace(" ", ""), 2)] += c
    return v / v.sum()


def apply_axes(vec, mats):
    """mats[i] (2x2) az i. bitre hat (i = klasszikus bit indexe, little-endian)."""
    n = len(mats)
    t = vec.reshape((2,) * n)
    for i, M in enumerate(mats):
        ax = n - 1 - i
        t = np.moveaxis(np.tensordot(M, t, axes=([1], [ax])), 0, ax)
    return t.reshape(-1)


def confusion(p01, p10):
    """Egy qubit kiolvasási mátrixa: oszlop = előkészített, sor = mért. p01 = P(mért 1 | előkészített 0), p10 = P(mért 0 | 1)."""
    return np.array([[1 - p01, p10], [p01, 1 - p10]])


def spam_rates(counts_zeros, counts_ones, meas_phys):
    """Fizikai qubitenkénti (p01, p10) a |0...0> és |1...1> áramkör mért bitjeiből. meas_phys[i] = az i. klasszikus bitet
    mérő fizikai qubit. Az előkészítés (X-kapu) hibája a p10-be olvad; a modell tenzorszorzat (qubitenként független)."""
    n = len(meas_phys)
    out = {}
    for tag, counts in (("p01", counts_zeros), ("p10", counts_ones)):
        S = sum(counts.values())
        ones = np.zeros(n)
        for key, c in counts.items():
            b = key.replace(" ", "")[::-1]
            for i in range(n):
                if b[i] == "1":
                    ones[i] += c
        frac = ones / S
        for i, q in enumerate(meas_phys):
            out.setdefault(int(q), {})[tag] = float(frac[i] if tag == "p01" else 1.0 - frac[i])
            out[int(q)]["shots_" + tag] = S
    return out


def readout_corrected(inst, counts, meas_phys, rates, p=None, m=None):
    """Kiolvasás-korrigált mérőszámok: a qubitenkénti kiolvasási mátrixok inverze a mért eloszlásra (kvázi-valószínűségek,
    lehetnek kicsit negatívak). rates: spam_rates() eredménye fizikai qubitenként."""
    n = len(meas_phys)
    mats = [np.linalg.inv(confusion(rates[int(q)]["p01"], rates[int(q)]["p10"])) for q in meas_phys]
    v = apply_axes(prob_vector(counts, n), mats)
    feas, opt = state_masks(inst, p, m)
    f = float(v[feas].sum())
    out = dict(feasible_ro=f, neg_mass=float(-v[v < 0].sum()))
    if inst is not None:
        o = float(v[opt].sum())
        out.update(p_opt_ro=o, p_opt_post_ro=(o / f) if f > 0 else None)
    return out


def predicted_readout_feasible(bits, meas_phys, rates, p, m):
    """A tenzorszorzat-modell jóslata: a 'bits' szorzatállapot (bits[i] = az i. qubit előkészített értéke) mekkora
    valószínűséggel olvasódik ki ÉRVÉNYES (regiszterenként egy 1-es) bitsorként."""
    s = m + 1
    tot = 1.0
    for k in range(p):
        qs = range(k * s, (k + 1) * s)
        # P(a regiszter mért súlya 1) = sum_j P(j. bit 1-nek, a többi 0-nak olvasódik)
        pr1 = []
        for i in qs:
            r = rates[int(meas_phys[i])]
            pr1.append((1 - r["p10"]) if bits[i] else r["p01"])
        reg = 0.0
        for a in range(s):
            t = 1.0
            for b in range(s):
                t *= pr1[b] if b == a else (1 - pr1[b])
            reg += t
        tot *= reg
    return tot


# ---- összesítés ----
SUM_KEYS = ("feasible_raw", "p_opt_raw", "p_opt_post", "rel_excess_post", "feasible_ro", "p_opt_ro", "p_opt_post_ro")


def summarise(rows):
    """rows: az eredményfájl 'circuits' listája. Átlag a példányokon konfigurációnként, binomiális mintavételi SE-vel
    (a példányok közti szórás NINCS benne: ugyanazokat a példányokat hasonlítjuk össze)."""
    groups = {}
    for c in rows:
        groups.setdefault((c["kind"], c["config"], c["r"]), []).append(c)
    out = []
    for (kind, config, r), lst in sorted(groups.items()):
        row = dict(kind=kind, config=config, r=r, n=len(lst))
        for k in SUM_KEYS:
            v = [c["metrics"][k] for c in lst if c["metrics"].get(k) is not None]
            row[k] = float(np.mean(v)) if v else None
        nn = len(lst)
        row["feasible_se"] = math.sqrt(sum(c["metrics"]["feasible_se"] ** 2 for c in lst)) / nn
        if all(c["metrics"].get("p_opt_raw_se") is not None for c in lst):
            row["p_opt_raw_se"] = math.sqrt(sum(c["metrics"]["p_opt_raw_se"] ** 2 for c in lst)) / nn
            pse = [c["metrics"].get("p_opt_post_se") for c in lst]
            row["p_opt_post_se"] = (math.sqrt(sum(x ** 2 for x in pse)) / nn) if all(x is not None for x in pse) else None
        w = np.mean([np.mean(np.array(c["metrics"]["reg_weights"]), axis=0) for c in lst], axis=0)
        row["weight_hist"] = w.tolist()                 # P(regiszter súlya = 0, 1, 2, 3), regiszterekre és példányokra átlagolva
        ideal = [c["ideal"] for c in lst if c.get("ideal")]
        if ideal:
            row["ideal_p_opt"] = float(np.mean([i["p_opt"] for i in ideal]))
            row["ideal_feasible"] = float(np.mean([i["feasible"] for i in ideal]))
        row["cz"] = float(np.mean([c["cz"] for c in lst if c.get("cz") is not None] or [float("nan")]))
        out.append(row)
    return out


def _f(v, scale=100.0, d=2):
    return "   n/a" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{scale * v:.{d}f}"


def print_summary(rows, title):
    print(f"\n=== {title}: átlag a példányokon, % (zárójelben a binomiális mintavételi SE) ===")
    print(f"{'konfiguráció':22s} {'r':>2s} {'n':>2s} {'CZ':>5s} {'érvényes':>14s} {'P(opt) nyers':>14s} {'P(opt|érv.)':>14s} "
          f"{'érv. RO-korr.':>13s} {'P(opt|érv.) RO':>14s} {'ideális':>8s} {'súly 0/1/2/3 %':>22s}")
    for r in rows:
        w = "/".join(f"{100 * x:.1f}" for x in r["weight_hist"])
        print(f"{r['config']:22s} {r['r']:2d} {r['n']:2d} {_f(r['cz'], 1, 0):>5s} "
              f"{_f(r['feasible_raw']):>7s} ({_f(r.get('feasible_se'))}) {_f(r['p_opt_raw']):>7s} ({_f(r.get('p_opt_raw_se'))}) "
              f"{_f(r['p_opt_post']):>7s} ({_f(r.get('p_opt_post_se'))}) {_f(r['feasible_ro']):>13s} {_f(r['p_opt_post_ro']):>14s} "
              f"{_f(r.get('ideal_p_opt')):>8s} {w:>22s}")


# ----------------------------------------------------------------------------
# Régiók (12-es gyűrű, 15 qubites régió), kalibráció
# ----------------------------------------------------------------------------
def find_rings(edges, length=12):
    adj = {}
    for a, b in edges:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    rings = []

    def dfs(path, seen):
        if len(path) == length:
            if path[0] in adj[path[-1]] and path[1] < path[-1]:
                rings.append(list(path))
            return
        for nb in adj[path[-1]]:
            if nb > path[0] and nb not in seen:
                seen.add(nb)
                path.append(nb)
                dfs(path, seen)
                path.pop()
                seen.discard(nb)
    for s in sorted(adj):
        dfs([s], {s})
    return rings


def _cz_err(tgt, a, b):
    for q in ((a, b), (b, a)):
        pr = tgt["cz"].get(q) if q in tgt["cz"] else None
        if pr is not None and pr.error is not None:
            return float(pr.error)
    return None


def coupling_edges(tgt):
    return {tuple(sorted(e)) for e in tgt.build_coupling_map().get_edges()}


def region_score(tgt, qubits, edges=None):
    """Névleges áramkör (NOMINAL[n] darab CZ egyenletesen a régió élein, adott hosszú, qubitenként egy kiolvasás) becsült
    log-hűsége a kalibrációból; -inf, ha valamelyik qubit vagy él hiányzik / hibás (>= 50% hiba), vagy a régió nem
    összefüggő. 12-es gyűrűre ugyanazt adja, mint a v3 ring_score."""
    qs = list(qubits)
    n_cz, t_nom = NOMINAL.get(len(qs), (300, 30e-6))
    all_e = coupling_edges(tgt) if edges is None else edges
    inside = sorted(e for e in all_e if e[0] in qs and e[1] in qs)
    qp = tgt.qubit_properties
    lf, det = 0.0, dict(cz=[], ro=[], t1=[], t2=[])
    for q in qs:
        ro = tgt["measure"][(q,)].error if (q,) in tgt["measure"] else None
        t1 = qp[q].t1 if qp and qp[q] is not None else None
        t2 = qp[q].t2 if qp and qp[q] is not None else None
        if ro is None or ro >= 0.5 or not t1 or not t2:
            return -math.inf, None
        lf += math.log(1 - ro) - t_nom * 0.5 * (1 / t1 + 1 / t2)
        det["ro"].append(float(ro))
        det["t1"].append(float(t1))
        det["t2"].append(float(t2))
    if len(inside) < len(qs) - 1:
        return -math.inf, None
    for a, b in inside:
        e = _cz_err(tgt, a, b)
        if e is None or e >= 0.5:
            return -math.inf, None
        lf += n_cz / len(inside) * math.log(1 - e)
        det["cz"].append(e)
    seen, todo = {qs[0]}, [qs[0]]                 # összefüggőség
    while todo:
        x = todo.pop()
        for a, b in inside:
            y = b if a == x else a if b == x else None
            if y is not None and y not in seen:
                seen.add(y)
                todo.append(y)
    if len(seen) != len(qs):
        return -math.inf, None
    return lf, dict(max_cz_err=max(det["cz"]), mean_cz_err=float(np.mean(det["cz"])), max_readout_err=max(det["ro"]),
                    mean_readout_err=float(np.mean(det["ro"])), min_t1_us=min(det["t1"]) * 1e6, min_t2_us=min(det["t2"]) * 1e6,
                    n_edges=len(inside))


def region_candidates(tgt, region):
    """A régió jelöltjei az adott kalibráción: [(qubitek helyi sorrendben, elrendezés)], az ELSŐ a rögzített.
    ring: a rögzített gyűrű + a gép összes 12-es gyűrűje (ugyanazzal a gyűrűn belüli elrendezéssel);
    candidates: a csomagban tárolt jelöltek (mindegyik a saját elrendezésével)."""
    if region["kind"] == "ring":
        cands = [(list(region["qubits"]), list(region["layout"]))]
        for ring in find_rings(coupling_edges(tgt), len(region["qubits"])):
            if sorted(ring) != sorted(region["qubits"]):
                cands.append((ring, list(region["layout"])))
        return cands
    return [(list(c["qubits"]), list(c["layout"])) for c in region["candidates"]]


def pick_region(tgt, region, mode="pinned"):
    """A használt régió kiválasztása a kapott kalibráción. Vissza: (qubitek, elrendezés, info).
    mode="pinned" (alapértelmezés, determinisztikus): a rögzített régió marad, kivéve ha HIBÁS - csak ekkor vált,
    figyelmeztetéssel, a legjobb használható jelöltre. A helyezés csak tájékoztatás.
    mode="auto" (kérésre): a legjobb pontszámú használható jelölt."""
    if mode not in ("pinned", "auto"):
        raise ValueError(f"ismeretlen régió-mód: {mode}")
    edges = coupling_edges(tgt)
    cands = region_candidates(tgt, region)
    scored = []
    for i, (qs, lay) in enumerate(cands):
        s, det = region_score(tgt, qs, edges)
        scored.append(dict(i=i, qubits=qs, layout=lay, score=s, detail=det))
    good = sorted([x for x in scored if x["score"] > -math.inf], key=lambda x: (-x["score"], x["i"]))
    pin = scored[0]
    rank = next((k + 1 for k, x in enumerate(good) if x["i"] == 0), None)
    broken = rank is None
    name = region.get("name", "?")
    info = dict(region=name, kind=region["kind"], pinned_qubits=pin["qubits"], pinned_score=pin["score"], pinned_detail=pin["detail"],
                pinned_rank=rank, pinned_broken=broken, mode=mode, n_candidates=len(scored), n_usable=len(good),
                best_qubits=good[0]["qubits"] if good else None, best_score=good[0]["score"] if good else None)
    if (broken or mode == "auto") and not good:
        raise RuntimeError(f"a(z) {name} régiónak egyetlen használható jelöltje sincs a kalibráció szerint")
    use = pin
    if broken:
        use = good[0]
        print(f"\n!!! FIGYELMEZTETÉS ({name}): a rögzített régiónak az aktuális kalibráció szerint HIBÁS qubitje vagy éle van. "
              f"A legjobb használható jelöltet használom helyette: {use['qubits']} (pontszám {use['score']:.3f}, 1/{len(good)}).\n")
    elif mode == "auto" and rank != 1:
        use = good[0]
        print(f"\n--ring auto ({name}): a rögzített régió (helyezés {rank}/{len(good)}, pontszám {pin['score']:.3f}) helyett a "
              f"legjobb pontszámút használom: {use['qubits']} (pontszám {use['score']:.3f}).\n")
    elif rank > max(1, len(good) // 2):
        print(f"\nTájékoztatás ({name}): a rögzített régió helyezése az aktuális kalibráción {rank}/{len(good)} (pontszám "
              f"{pin['score']:.3f}; a legjobb: {good[0]['qubits']}, {good[0]['score']:.3f}). Nem hibás, ezért MEGTARTOM; a "
              "legjobbhoz: --ring auto.\n")
    info.update(used_qubits=list(use["qubits"]), used_score=use["score"], used_detail=use["detail"],
                used_rank=next(k + 1 for k, x in enumerate(good) if x["i"] == use["i"]), replaced=use["i"] != 0,
                layout=list(use["layout"]), physical_layout=[use["qubits"][i] for i in use["layout"]])
    return list(use["qubits"]), list(use["layout"]), info


def region_target(tgt, qubits):
    """A régió n qubites Target-je (i helyi index <-> qubits[i] fizikai qubit), a kalibrációval együtt."""
    from qiskit.transpiler import Target
    idx = {q: i for i, q in enumerate(qubits)}
    qp = [tgt.qubit_properties[q] for q in qubits] if tgt.qubit_properties else None
    new = Target(num_qubits=len(qubits), dt=tgt.dt, qubit_properties=qp)
    for name in ("cz", "rz", "sx", "x", "measure", "delay", "reset"):
        if name not in tgt.operation_names:
            continue
        props = {}
        for qargs, pr in tgt[name].items():
            if qargs is not None and all(q in idx for q in qargs):
                props[tuple(idx[q] for q in qargs)] = pr
        new.add_instruction(tgt.operation_from_name(name), props)
    return new


def transpile_pinned(qc, tgt_r, layout, seed):
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    t = generate_preset_pass_manager(optimization_level=3, target=tgt_r, initial_layout=list(layout), seed_transpiler=seed).run(qc)
    got = list(t.layout.initial_index_layout(filter_ancillas=True))
    if got != list(layout):
        raise RuntimeError(f"a fordító megváltoztatta a rögzített elrendezést: {got} != {layout}")
    return t


def embed(t_r, qubits, n_phys):
    from qiskit import QuantumCircuit
    full = QuantumCircuit(n_phys)
    for cr in t_r.cregs:
        full.add_register(cr)
    full.compose(t_r, qubits=[qubits[i] for i in range(t_r.num_qubits)], clbits=list(range(t_r.num_clbits)), inplace=True)
    return full


def circuit_duration_s(isa, tgt):
    try:
        return float(isa.estimate_duration(tgt, unit="s"))
    except Exception:
        return None


def measured_qubits(isa):
    """meas[i] = az i. klasszikus bitet mérő fizikai qubit (az útválasztás végső permutációja után)."""
    meas = {}
    for ci in isa.data:
        if ci.operation.name == "measure":
            meas[isa.find_bit(ci.clbits[0]).index] = isa.find_bit(ci.qubits[0]).index
    return [meas[i] for i in range(len(meas))]


def with_delay_before_measure(t_r, delay_dt):
    """Ugyanaz az áramkör, de minden mért qubiten delay_dt hosszú várakozás a mérés előtt ("W + várakozás" kontroll)."""
    out = t_r.copy_empty_like()
    meas = []
    for ci in t_r.data:
        if ci.operation.name == "measure":
            meas.append(ci)
        elif ci.operation.name != "barrier":
            out.append(ci.operation, ci.qubits, ci.clbits)
    for ci in meas:
        out.delay(int(delay_dt), ci.qubits[0], unit="dt")
    for ci in meas:
        out.append(ci.operation, ci.qubits, ci.clbits)
    return out


def calibration_snapshot(backend, region_infos):
    """Kalibrációs pillanatkép: a használt régiók qubitjei és élei részletesen + (ha van) a teljes backend.properties()."""
    tgt = backend.target
    qp = tgt.qubit_properties
    snap = dict(backend=getattr(backend, "name", str(backend)), taken_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), regions={})
    edges = coupling_edges(tgt)
    for name, info in region_infos.items():
        qs = info["used_qubits"]
        d = dict(qubits={}, cz={})
        for q in qs:
            ro = tgt["measure"][(q,)] if (q,) in tgt["measure"] else None
            sx = tgt["sx"][(q,)] if (q,) in tgt["sx"] else None
            d["qubits"][str(q)] = dict(t1=getattr(qp[q], "t1", None) if qp else None, t2=getattr(qp[q], "t2", None) if qp else None,
                                       readout_error=getattr(ro, "error", None), readout_duration=getattr(ro, "duration", None),
                                       sx_error=getattr(sx, "error", None))
        for a, b in sorted(e for e in edges if e[0] in qs and e[1] in qs):
            for qa in ((a, b), (b, a)):
                pr = tgt["cz"].get(qa) if qa in tgt["cz"] else None
                if pr is not None:
                    d["cz"][f"{qa[0]}-{qa[1]}"] = dict(error=pr.error, duration=pr.duration)
        snap["regions"][name] = d
    try:
        props = backend.properties()
        snap["backend_properties"] = props.to_dict() if props is not None else None
    except Exception as e:
        snap["backend_properties"] = None
        snap["backend_properties_error"] = repr(e)
    return snap


def build_isa(backend, meta, logical, arms, ring_mode="pinned", seeds=SEEDS_TRANSPILER):
    """A kiválasztott karok áramkörei a régiójukra fordítva (10 fordítómag, a legkevesebb CZ). Egy áramkör csak egyszer
    fordul le, akkor is, ha több karban szerepel. Vissza: (isa név szerint, statisztika név szerint, régió-infók)."""
    tgt = backend.target
    isa, stats, infos = {}, {}, {}
    for rname in sorted({a["region"] for a in arms}):
        region = dict(meta["regions"][rname], name=rname)
        qubits, layout, info = pick_region(tgt, region, ring_mode)
        infos[rname] = info
        tgt_r = region_target(tgt, qubits)
        names = []
        for a in arms:
            if a["region"] == rname:
                names += [n for n in a["circuits"] if n not in names]
        local = {}
        for nme in [n for n in names if meta["circuits"][n]["kind"] != "w_delay"]:
            best, czs = None, []
            for s in seeds:
                t = transpile_pinned(logical[nme], tgt_r, layout, s)
                cz = int(t.count_ops().get("cz", 0))
                czs.append(cz)
                if best is None or (cz, t.depth()) < (best[1], best[2]):
                    best = (t, cz, t.depth(), s)
            local[nme] = best[0]
            full = embed(best[0], qubits, tgt.num_qubits)
            isa[nme] = full
            stats[nme] = dict(name=nme, region=rname, cz=best[1], cz_all_seeds=czs, depth=int(best[2]), best_seed=best[3],
                              duration_s=circuit_duration_s(full, tgt), meas_phys=measured_qubits(full))
        for nme in [n for n in names if meta["circuits"][n]["kind"] == "w_delay"]:
            c = meta["circuits"][nme]
            base = c["base"]
            if base not in local:                                  # az alap-áramkör nincs a kiválasztott karokban
                local[base] = transpile_pinned(logical[base], tgt_r, layout, seeds[0])
            match = [stats[n]["duration_s"] for n in names
                     if n in stats and (meta["circuits"][n]["config"], meta["circuits"][n]["r"]) == tuple(c["match"])]
            match = [d for d in match if d is not None]
            t_base = circuit_duration_s(embed(local[base], qubits, tgt.num_qubits), tgt)
            if match and t_base is not None:
                target_s, src = float(np.mean(match)), "a kar saját áramköreiből"
            else:
                target_s, src = float(c["match_duration_fake_s"]), "a csomagban tárolt FakeKingston-értékből"
                t_base = t_base if t_base is not None else float(c["base_duration_fake_s"])
            d_dt = max(0, int(round((target_s - t_base) / tgt.dt / DELAY_ALIGN_DT)) * DELAY_ALIGN_DT)
            t = with_delay_before_measure(local[base], d_dt)
            full = embed(t, qubits, tgt.num_qubits)
            isa[nme] = full
            dur = circuit_duration_s(full, tgt)
            stats[nme] = dict(name=nme, region=rname, cz=int(t.count_ops().get("cz", 0)), cz_all_seeds=None, depth=int(t.depth()),
                              best_seed=None, duration_s=dur if dur is not None else t_base + d_dt * tgt.dt, meas_phys=measured_qubits(full),
                              delay_dt=d_dt, delay_s=d_dt * tgt.dt, matched_duration_s=target_s, matched_from=src)
    return isa, stats, infos


def make_plan(meta, arms, stats, shots_override=None, max_exec_override=None):
    """Karonkénti terv: áramkörök, minták, modellidő, becsült elszámolt idő, időkorlát."""
    plan = []
    for a in arms:
        shots = int(shots_override or a["shots"])
        durs = []
        for n in a["circuits"]:
            d = stats[n]["duration_s"]
            durs.append(d if d is not None else meta["circuits"][n]["fake"]["duration_s"])
        model = sum((d + REP_DELAY_S) * shots for d in durs)
        billed = billed_estimate(model)
        plan.append(dict(arm=a["arm"], region=a["region"], options=dict(a["options"]), shots=shots, n_circuits=len(durs),
                         circuits=list(a["circuits"]), model_s=model, billed_est_s=billed,
                         max_exec_s=int(max_exec_override) if max_exec_override else default_max_exec(billed)))
    return plan


def print_budget(meta, plan, stats, infos, backend_name):
    print(f"\nGép: {backend_name}")
    for rname, info in infos.items():
        print(f"régió {rname}: {info['used_qubits']} (pontszám {info['used_score']:.3f}, helyezés {info['used_rank']}/{info['n_usable']} "
              f"- csak tájékoztatás{'; a RÖGZÍTETT RÉGIÓ LECSERÉLVE' if info['replaced'] else '; a rögzített régió'})")
        print(f"  elrendezés (i. logikai qubit -> fizikai qubit): {info['physical_layout']}")
    print(f"\n{'áramkör':34s} {'régió':7s} {'CZ (min/med/max 10 magon)':>26s} {'mélység':>8s} {'hossz [us]':>11s} {'csomagbeli CZ':>14s}")
    for n, s in stats.items():
        d = "n/a" if s["duration_s"] is None else f"{s['duration_s'] * 1e6:.1f}"
        czs = s["cz_all_seeds"]
        cz = f"{s['cz']}/{int(np.median(czs))}/{max(czs)}" if czs else f"{s['cz']}"
        print(f"{n:34s} {s['region']:7s} {cz:>26s} {s['depth']:>8d} {d:>11s} {meta['circuits'][n]['fake']['cz']:>14d}")
    print(f"\n{'kar':12s} {'régió':7s} {'beállítás':28s} {'áramkör':>8s} {'minta':>6s} {'modell [s]':>11s} {'ELSZÁMOLT becslés [s]':>22s} {'időkorlát [s]':>14s}")
    for p in plan:
        print(f"{p['arm']:12s} {p['region']:7s} {options_text(p['options']):28s} {p['n_circuits']:>8d} {p['shots']:>6d} {p['model_s']:>11.1f} "
              f"{p['billed_est_s']:>22.1f} {p['max_exec_s']:>14d}")
    tot = sum(p["billed_est_s"] for p in plan)
    print(f"\nÖSSZESEN: {len(plan)} job, {sum(p['n_circuits'] * p['shots'] for p in plan)} minta, modellidő {sum(p['model_s'] for p in plan):.1f} s, "
          f"becsült ELSZÁMOLT idő {tot:.0f} s; a legrosszabb eset (minden job az időkorlátig fut): {sum(p['max_exec_s'] for p in plan)} s.")
    print(f"A becslés szabálya: elszámolt ~ max({BILL_SLOPE} x modell + {BILL_FIXED} s, {BILL_PROP} x modell), modell = minták x (áramkörhossz "
          f"+ {REP_DELAY_S * 1e6:.0f} us). EGYETLEN mért jobból kalibrálva (első futás: modell 16,27 s -> elszámolt 21 s); tájékoztató érték.")
    return tot


def confirm_submit(backend_name, infos, plan, budget_s=BUDGET_S, assume_yes=False, ask=input):
    """Beküldés előtti összefoglaló és megerősítés. True: mehet. A felhasználónak az 'igen' szót kell begépelnie; minden
    más válasz (üres sor, EOF, nem interaktív futás) megszakítja a beküldést. assume_yes (--yes): kérdés nélkül.
    Megáll (False), ha valamelyik kar modellideje önmagában meghaladja az időkorlátját, vagy ha az összes kar becsült
    elszámolt ideje meghaladja a napi keretet (budget_s)."""
    print("\n=== BEKÜLDÉS ELŐTT ===")
    print(f"gép:                  {backend_name}")
    for rname, info in infos.items():
        print(f"régió {rname}:      {info['used_qubits']}" + (" (NEM a rögzített régió!)" if info["replaced"] else " (a rögzített régió)")
              + f", helyezés {info['used_rank']}/{info['n_usable']}, mód: {info['mode']}")
    for p in plan:
        print(f"kar {p['arm']:12s} {p['n_circuits']:3d} áramkör x {p['shots']} minta; {options_text(p['options'])}; becsült ELSZÁMOLT idő "
              f"{p['billed_est_s']:.1f} s; időkorlát {p['max_exec_s']} s")
    tot = sum(p["billed_est_s"] for p in plan)
    print(f"ÖSSZESEN:             {len(plan)} job, becsült ELSZÁMOLT idő {tot:.0f} s (napi keret: {budget_s:.0f} s); "
          f"legrosszabb eset az időkorlátokkal: {sum(p['max_exec_s'] for p in plan)} s")
    for p in plan:
        if p["model_s"] > p["max_exec_s"]:
            print(f"\nNEM küldöm be: a(z) {p['arm']} kar modellideje ({p['model_s']:.1f} s) önmagában meghaladja a jobonkénti időkorlátot "
                  f"({p['max_exec_s']} s), a jobot az IBM megszakítaná. Csökkentsd a mintaszámot (--shots) vagy emeld a korlátot (--max-exec-s).")
            return False
        if p["billed_est_s"] > p["max_exec_s"]:
            print(f"figyelem: a(z) {p['arm']} kar becsült elszámolt ideje meghaladja az időkorlátját; ha a job megszakad, emeld: --max-exec-s")
    if tot > budget_s:
        print(f"\nNEM küldöm be: a becsült elszámolt idő ({tot:.0f} s) meghaladja a napi keretet ({budget_s:.0f} s). Hagyj ki karokat "
              "(--arms ...), csökkentsd a mintaszámot (--shots), vagy emeld a keretet (--budget-s).")
        return False
    if assume_yes:
        print("--yes: megerősítés nélkül beküldöm.")
        return True
    try:
        ans = ask("A beküldés QPU-időt fogyaszt. Ha biztosan be akarod küldeni, írd be: igen > ")
    except EOFError:
        ans = ""
    if ans.strip().lower() != "igen":
        print("Megszakítva: semmit nem küldtem be.")
        return False
    return True


def set_options(sampler, options, shots, max_exec_s=None):
    """Egy kar Sampler-beállításai. options: dict(dd=bool, dd_sequence="XpXm"|"XY4"|None, twirling=bool)."""
    if max_exec_s is not None:
        sampler.options.max_execution_time = int(max_exec_s)
    sampler.options.default_shots = int(shots)
    sampler.options.dynamical_decoupling.enable = bool(options["dd"])
    if options["dd"]:
        sampler.options.dynamical_decoupling.sequence_type = options["dd_sequence"]
    sampler.options.twirling.enable_gates = bool(options["twirling"])
    sampler.options.twirling.enable_measure = False
    if options["twirling"]:
        sampler.options.twirling.num_randomizations = "auto"


def options_from_sampler(sampler):
    o = sampler.options
    dd = bool(o.dynamical_decoupling.enable)
    return dict(dd=dd, dd_sequence=o.dynamical_decoupling.sequence_type if dd else None, twirling=bool(o.twirling.enable_gates))


def options_from_job_inputs(opts):
    """A job saját (elküldött) beállításaiból: dict(dd, dd_sequence, twirling); ami nem derül ki, az None."""
    opts = opts or {}
    dd = (opts.get("dynamical_decoupling") or {}).get("enable")
    seq = (opts.get("dynamical_decoupling") or {}).get("sequence_type")
    tw = (opts.get("twirling") or {}).get("enable_gates")
    return dict(dd=None if dd is None else bool(dd), dd_sequence=seq if dd else None, twirling=None if tw is None else bool(tw))


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def save_json(path, data):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1, default=_json_default)
    os.replace(tmp, path)


def save_submission(run_dir, meta, isa, stats, infos, backend, plan, jobs):
    """ISA-áramkörök (QPY), régiók, kalibrációs pillanatkép, karok és job-azonosítók: MÉG a beküldéskor elmentve.
    jobs: [dict(job_id, arm)] - a már beküldött karok; a terv (plan) minden kart tartalmaz."""
    from qiskit import qpy
    os.makedirs(run_dir, exist_ok=True)
    names = list(isa)
    with open(os.path.join(run_dir, "isa_circuits.qpy"), "wb") as fh:
        qpy.dump([isa[n] for n in names], fh)
    by_arm = {p["arm"]: p for p in plan}
    rec_jobs = []
    for j in jobs:
        p = by_arm[j["arm"]]
        rec_jobs.append(dict(job_id=j["job_id"], arm=j["arm"], region=p["region"], options=dict(p["options"]), shots=p["shots"],
                             circuit_names=list(p["circuits"]), max_execution_time_s=p["max_exec_s"], model_s=p["model_s"],
                             billed_est_s=p["billed_est_s"], submitted_utc=j.get("submitted_utc")))
    rec = dict(backend=getattr(backend, "name", str(backend)), created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               package_built_utc=meta.get("built_utc"), jobs=rec_jobs, planned_arms=[p["arm"] for p in plan],
               isa_names=names, isa_file="isa_circuits.qpy", transpile=stats, regions=infos,
               calibration=calibration_snapshot(backend, infos))
    save_json(os.path.join(run_dir, "submission.json"), rec)
    return rec


# ----------------------------------------------------------------------------
# hw6: rögzített jóslat ellenőrzése és job-tagek (a hw5 futtatóhoz képest EZ az egyetlen új rész, a fetch tag-visszaolvasásával)
# ----------------------------------------------------------------------------
PRED_JSON, PRED_SHA, PRED_SCRIPT = "predictions_hw6.json", "predictions_hw6.sha256", "predict_hw6.py"


def file_sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def job_tags_for(h):
    """A jóslatfájl SHA-256-ja (64 hex) két 32 karakteres tagben + a futás címkéje."""
    return ["d2d_hw6", "psha_a_" + h[:32], "psha_b_" + h[32:]]


def verify_prediction(base_dir=None, runner_path=None):
    """--submit előtt: a rögzített jóslat megléte és épsége. Vissza: a jóslatfájl SHA-256-ja. SystemExit, ha
      - nincs predictions_hw6.json (vagy .sha256): 'nincs rögzített jóslat';
      - a jóslatfájl újraszámolt SHA-256-ja nem egyezik a predictions_hw6.sha256-tal;
      - a jóslatfájlban rögzített script_sha256 (predict_hw6.py), package_meta_sha256 (hw/package_meta.json) vagy
        runner_sha256 (ez a futtató) hiányzik vagy nem egyezik a fájlok mostani hash-ével."""
    base_dir = base_dir or os.path.dirname(HERE)
    runner_path = runner_path or os.path.abspath(__file__)
    pj, ps = os.path.join(base_dir, PRED_JSON), os.path.join(base_dir, PRED_SHA)
    if not os.path.isfile(pj) or not os.path.isfile(ps):
        raise SystemExit(f"nincs rögzített jóslat ({pj if not os.path.isfile(pj) else ps} hiányzik): a --submit nem fut le, semmit nem küldtem be.")
    h = file_sha256(pj)
    with open(ps, encoding="utf-8") as f:
        toks = f.read().split()
    want = toks[0].lower() if toks else ""
    if h != want:
        raise SystemExit(f"a jóslatfájl SHA-256-ja ({h}) NEM egyezik a rögzítettel ({want or 'üres fájl'}): a --submit leáll, semmit nem küldtem be.")
    with open(pj, encoding="utf-8") as f:
        pred = json.load(f)
    for key, path in (("script_sha256", os.path.join(base_dir, PRED_SCRIPT)),
                      ("package_meta_sha256", os.path.join(base_dir, "hw", "package_meta.json")),
                      ("runner_sha256", runner_path)):
        rec = pred.get(key)
        if not rec:
            raise SystemExit(f"a jóslatfájlban nincs rögzítve a {key}: a --submit leáll, semmit nem küldtem be.")
        if not os.path.isfile(path):
            raise SystemExit(f"a {key} ellenőrzéséhez szükséges fájl hiányzik ({path}): a --submit leáll, semmit nem küldtem be.")
        if file_sha256(path) != str(rec).lower():
            raise SystemExit(f"a {os.path.basename(path)} SHA-256-ja ({file_sha256(path)}) nem egyezik a jóslatban rögzített {key} értékkel ({rec}): "
                             "a --submit leáll, semmit nem küldtem be.")
    return h


def add_tags_to_submission(run_dir, tags, h):
    """A job-tagek (és a jóslat hash-e) a submission.json-ba: felső szinten és jobonként."""
    path = os.path.join(run_dir, "submission.json")
    with open(path, encoding="utf-8") as f:
        rec = json.load(f)
    rec["job_tags"], rec["predictions_sha256"] = list(tags), h
    for j in rec.get("jobs", []):
        j["job_tags"] = list(tags)
    save_json(path, rec)
    return rec


def read_job_tags(job, job_entry):
    """--fetch: a job tagjeinek visszaolvasása a szerverről (ha a runtime engedi) + egyeztetés a beküldéskor mentettel."""
    out = {}
    try:
        got = job.tags
        got = list(got() if callable(got) else got)
        out["job_tags_from_server"] = got
        exp = (job_entry or {}).get("job_tags")
        if exp is not None:
            out["job_tags_match_submission"] = sorted(exp) == sorted(got)
            if not out["job_tags_match_submission"]:
                print(f"FIGYELEM: a job tagjei a szerveren ({got}) nem egyeznek a beküldéskor mentettekkel ({exp})")
    except Exception as e:
        out["job_tags_error"] = repr(e)
    return out


def find_submission(job_id, here=HERE):
    for f in sorted(glob.glob(os.path.join(here, "runs", "*", "submission.json"))):
        with open(f, encoding="utf-8") as fh:
            rec = json.load(fh)
        for j in rec.get("jobs", []):
            if j["job_id"] == job_id:
                return os.path.dirname(f), rec, j
    return None, None, None


def latest_run(prefix="submit_", here=HERE):
    runs = sorted(d for d in glob.glob(os.path.join(here, "runs", prefix + "*")) if os.path.exists(os.path.join(d, "submission.json")))
    return runs[-1] if runs else None


def check_result_against_submission(meta, job_entry, job_id, pub_shots, opts_from_job=None):
    """Az eredmény <-> áramkör párosítás a BEKÜLDÉSKOR mentett, KARONKÉNTI áramkörsorrend szerint történik (az i. pub a kar
    i. áramköre); itt ellenőrizzük, hogy ez a párosítás érvényes. RuntimeError, ha nem:
      - a job szerepel-e a beküldési jegyzőkönyvben, és a jegyzőkönyv szerinti karja létezik-e a csomagban,
      - a karhoz mentett áramkörnév-sorrend megegyezik-e a csomag mostani sorrendjével,
      - az eredményben ugyanannyi pub van-e, mint ahány áramkört a kar beküldött,
      - minden pub mintaszáma megegyezik-e a kar beküldött mintaszámával,
      - a job saját beállításai (DD be/ki, DD-sorozat, twirling) megegyeznek-e a karhoz mentettekkel (ha elérhetők).
    Vissza: a kar neve."""
    if job_entry is None or job_entry.get("job_id") != job_id:
        raise RuntimeError(f"a {job_id} job nem szerepel a beküldési jegyzőkönyvben")
    arm = job_entry.get("arm")
    pkg = {a["arm"]: a for a in meta["jobs"]}
    if arm not in pkg:
        raise RuntimeError(f"a {job_id} job karja ({arm}) nincs a csomagban")
    names = list(job_entry.get("circuit_names", []))
    if names != list(pkg[arm]["circuits"]):
        raise RuntimeError(f"a {job_id} job ({arm}) beküldésekor mentett áramkörsorrend nem egyezik a csomag mostani sorrendjével "
                           "(a csomag a beküldés óta megváltozott?) - az eredmények nem párosíthatók biztonsággal")
    if len(pub_shots) != len(names):
        raise RuntimeError(f"a {job_id} job ({arm}) eredményében {len(pub_shots)} áramkör van, a beküldött {len(names)} helyett")
    bad = [(n_, s_) for n_, s_ in zip(names, pub_shots) if int(s_) != int(job_entry["shots"])]
    if bad:
        raise RuntimeError(f"a {job_id} job ({arm}) mintaszáma eltér a beküldöttől ({job_entry['shots']}): {bad[:3]}")
    exp = job_entry["options"]
    got = opts_from_job or {}
    for k in ("dd", "twirling"):
        if got.get(k) is not None and bool(got[k]) != bool(exp[k]):
            raise RuntimeError(f"a {job_id} job '{k}' beállítása a job szerint {got[k]}, a beküldési jegyzőkönyv szerint ({arm}) {exp[k]} "
                               "- a job-azonosító nem a várt karhoz tartozik")
    if exp["dd"] and got.get("dd") and got.get("dd_sequence") is not None and got["dd_sequence"] != exp["dd_sequence"]:
        raise RuntimeError(f"a {job_id} job DD-sorozata a job szerint {got['dd_sequence']}, a jegyzőkönyv szerint ({arm}) {exp['dd_sequence']}")
    return arm


def evaluate_job(meta, result, job_id, run_dir, rec, job_entry, opts_from_job=None, extra=None, quiet=False):
    """Nyers counts mentése + mérőszámok egy job (kar) eredményéből, a párosítás ellenőrzése után. Ha a karban van
    |0...0> és |1...1> SPAM-áramkör, a kiolvasás-korrigált mérőszámok is bekerülnek."""
    os.makedirs(run_dir, exist_ok=True)
    all_counts = [pub_counts(pub) for pub in result]
    arm = check_result_against_submission(meta, job_entry, job_id, [sum(c.values()) for c in all_counts], opts_from_job)
    names = job_entry["circuit_names"]
    tr = rec["transpile"]
    rows = []
    for nme, counts in zip(names, all_counts):
        c = meta["circuits"][nme]
        inst = meta["instances"][c["inst"]] if c.get("inst") else None
        rows.append(dict(name=nme, kind=c["kind"], config=c["config"], r=c["r"], seed=c.get("seed"), p=c["p"], m=c["m"],
                         cz=tr[nme]["cz"], duration_s=tr[nme]["duration_s"], meas_phys=tr[nme]["meas_phys"], ideal=c.get("ideal"),
                         spam_bits=c.get("spam_bits"), counts=counts, metrics=metrics_from_counts(inst, counts, c["p"], c["m"])))
    rates = None
    z = [r for r in rows if r["kind"] == "spam" and r["config"] == "spam_zeros"]
    o = [r for r in rows if r["kind"] == "spam" and r["config"] == "spam_ones"]
    if z and o:
        rates = spam_rates(z[0]["counts"], o[0]["counts"], z[0]["meas_phys"])
        for r in rows:
            c = meta["circuits"][r["name"]]
            inst = meta["instances"][c["inst"]] if c.get("inst") else None
            r["metrics"].update(readout_corrected(inst, r["counts"], r["meas_phys"], rates, c["p"], c["m"]))
            if r["kind"] == "spam":
                r["metrics"]["feasible_pred_tensor"] = predicted_readout_feasible(r["spam_bits"], r["meas_phys"], rates, c["p"], c["m"])
    summ = summarise(rows)
    out = dict(job_id=job_id, arm=arm, region=job_entry["region"], options=job_entry["options"], shots=job_entry["shots"],
               fetched_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), spam_rates=rates, circuits=rows, summary=summ)
    out.update(extra or {})
    path = os.path.join(run_dir, f"result_{arm}__{job_id}.json")
    save_json(path, out)
    if not quiet:
        print_summary(summ, f"kar {arm} (job {job_id}; {options_text(job_entry['options'])})")
        print("nyers adatok:", path)
    return out


# ----------------------------------------------------------------------------
# Futás szintű kiértékelés: SPAM, W + várakozás, karok összevetése
# ----------------------------------------------------------------------------
def load_run(run_dir):
    res = {}
    for f in sorted(glob.glob(os.path.join(run_dir, "result_*.json"))):
        with open(f, encoding="utf-8") as fh:
            d = json.load(fh)
        res[d["arm"]] = d
    return res


def arm_comparison(res, ref="J2_A1", repeat="J2_A2", prefix="J2_"):
    """A DD / twirling karok összevetése a referenciakarral (A1), konfigurációnként: különbség és binomiális SE.
    Az A/A ismétlés (A2 - A1) különbsége mutatja, mekkora eltérés jön pusztán az időbeli driftből / mintavételből;
    egy kar hatását akkor jelöljük ("kimutatható"), ha |különbség| > 2 SE ÉS nagyobb, mint az |A2 - A1| különbség."""
    if ref not in res:
        return None
    base = {(r["config"], r["r"]): r for r in res[ref]["summary"] if r["kind"] == "qaoa"}
    aa = {}
    if repeat in res:
        for r in res[repeat]["summary"]:
            k = (r["config"], r["r"])
            if k in base:
                aa[k] = {q: (r[q] - base[k][q]) if r[q] is not None and base[k][q] is not None else None
                         for q in ("feasible_raw", "p_opt_raw", "p_opt_post")}
    out = []
    for arm, d in res.items():
        if not arm.startswith(prefix) or arm == ref:
            continue
        for r in d["summary"]:
            k = (r["config"], r["r"])
            if r["kind"] != "qaoa" or k not in base:
                continue
            row = dict(arm=arm, options=d["options"], config=r["config"], r=r["r"])
            for q, se in (("feasible_raw", "feasible_se"), ("p_opt_raw", "p_opt_raw_se"), ("p_opt_post", "p_opt_post_se")):
                if r[q] is None or base[k][q] is None or r.get(se) is None or base[k].get(se) is None:
                    row[q] = None
                    continue
                diff = r[q] - base[k][q]
                s = math.sqrt(r[se] ** 2 + base[k][se] ** 2)
                a = aa.get(k, {}).get(q)
                row[q] = dict(value=r[q], ref=base[k][q], diff=diff, se=s, z=(diff / s) if s > 0 else None, aa_diff=a,
                              detectable=bool(abs(diff) > 2 * s and (arm == repeat or a is None or abs(diff) > abs(a))))
            out.append(row)
    return out


def analyse_run(meta, run_dir, quiet=False):
    """A futás összes letöltött karjából: SPAM-táblázat, W + várakozás, karok összevetése -> analysis.json + kiírás."""
    res = load_run(run_dir)
    out = dict(run_dir=os.path.basename(run_dir), arms={a: dict(job_id=d["job_id"], options=d["options"], shots=d["shots"],
                                                               summary=d["summary"]) for a, d in res.items()})
    spam, wdel = [], []
    for arm, d in res.items():
        for r in d["circuits"]:
            if r["kind"] == "spam":
                spam.append(dict(arm=arm, name=r["name"], feasible_raw=r["metrics"]["feasible_raw"], feasible_se=r["metrics"]["feasible_se"],
                                 feasible_pred_tensor=r["metrics"].get("feasible_pred_tensor")))
            if r["kind"] == "w_delay":
                wdel.append(dict(arm=arm, name=r["name"], duration_s=r["duration_s"], feasible_raw=r["metrics"]["feasible_raw"],
                                 feasible_se=r["metrics"]["feasible_se"], feasible_ro=r["metrics"].get("feasible_ro")))
        if d.get("spam_rates"):
            rt = d["spam_rates"]
            out.setdefault("spam_rates", {})[arm] = dict(mean_p01=float(np.mean([v["p01"] for v in rt.values()])),
                                                         mean_p10=float(np.mean([v["p10"] for v in rt.values()])), per_qubit=rt)
    out["spam"] = spam
    out["w_delay"] = wdel
    out["arm_comparison"] = arm_comparison(res)
    save_json(os.path.join(run_dir, "analysis.json"), out)
    if quiet:
        return out
    if spam:
        print("\n=== SPAM-áramkörök: érvényes arány, % (onehot*: szorzatállapot, regiszterenként egy 1-es) ===")
        print(f"{'kar':12s} {'áramkör':22s} {'mért érvényes':>14s} {'SE':>6s} {'tenzormodell jóslata':>21s}")
        for s in spam:
            print(f"{s['arm']:12s} {s['name']:22s} {_f(s['feasible_raw']):>14s} {_f(s['feasible_se']):>6s} {_f(s['feasible_pred_tensor']):>21s}")
        for arm, v in out.get("spam_rates", {}).items():
            print(f"  {arm}: átlagos P(1|0) = {100 * v['mean_p01']:.2f}%, P(0|1) = {100 * v['mean_p10']:.2f}%")
        print("  (a |0...0> és |1...1> soha nem érvényes; az onehot-sorok jóslata a |0...0>, |1...1> áramkörből becsült, qubitenként "
              "független kiolvasási modellből jön - eltérés = állapotfüggő kiolvasási hiba / áthallás)")
    if wdel:
        print("\n=== W + várakozás (DD nélkül): mennyit ront pusztán az idő ===")
        for w in wdel:
            print(f"  {w['arm']:12s} {w['name']:18s} hossz {w['duration_s'] * 1e6:6.1f} us: érvényes {_f(w['feasible_raw'])}% (SE {_f(w['feasible_se'])}), "
                  f"RO-korrigált {_f(w['feasible_ro'])}%")
        for arm, d in res.items():
            for r in d["summary"]:
                if r["config"] == "w_only":
                    print(f"  {arm:12s} {'csak W (várakozás nélkül)':18s}: érvényes {_f(r['feasible_raw'])}% (SE {_f(r['feasible_se'])})")
    cmp_ = out["arm_comparison"]
    if cmp_:
        print("\n=== DD / twirling karok a J2_A1 referenciához képest (százalékpont; zárójelben a binomiális SE; A/A = J2_A2 - J2_A1) ===")
        print(f"{'kar':12s} {'beállítás':26s} {'konfiguráció':16s} {'érvényes':>20s} {'P(opt) nyers':>20s} {'P(opt|érv.)':>20s}")
        for row in cmp_:
            cells = []
            for q in ("feasible_raw", "p_opt_raw", "p_opt_post"):
                c = row[q]
                cells.append("n/a" if c is None else f"{100 * c['diff']:+.2f} ({100 * c['se']:.2f}){'*' if c['detectable'] else ' '}")
            print(f"{row['arm']:12s} {options_text(row['options']):26s} {row['config'] + ' r=' + str(row['r']):16s} "
                  + " ".join(f"{c:>20s}" for c in cells))
        print("  * = |különbség| > 2 SE és nagyobb, mint az A/A ismétlés különbsége. A példányok ugyanazok minden karban.")
    return out


# ----------------------------------------------------------------------------
# Beküldés / letöltés / helyi szimuláció
# ----------------------------------------------------------------------------
def fetch(job_ids, meta, arm_hint=None):
    from qiskit_ibm_runtime import QiskitRuntimeService
    if not job_ids:
        run = latest_run("submit_")
        if run is None:
            raise SystemExit("nincs mentett beküldés (runs/submit_*); add meg a job-azonosítókat")
        with open(os.path.join(run, "submission.json"), encoding="utf-8") as fh:
            job_ids = [j["job_id"] for j in json.load(fh)["jobs"]]
        print(f"a legutóbbi beküldés ({os.path.basename(run)}) jobjai: {job_ids}")
    service = QiskitRuntimeService()            # a mentett fiókból / környezeti változókból tölt; token nincs a fájlban
    dirs = []
    for jid in job_ids:
        run_dir, rec, j = find_submission(jid)
        if run_dir is None:
            raise SystemExit(f"a {jid} jobhoz nincs mentett submission.json (runs/*/). A kar <-> job párosítás enélkül nem "
                             "ellenőrizhető, ezért nem értékelem ki. (A beküldés minden job után ment; keresd meg a runs/ mappát.)")
        job = service.job(jid)
        extra, opts = {}, None
        try:                                    # a job saját adatai: ISA-áramkörök, beállítások
            inputs = job.inputs
            extra["job_options"] = inputs.get("options")
            opts = options_from_job_inputs(inputs.get("options"))
            extra["options_from_job"] = opts
            from qiskit import qpy
            pubs = inputs.get("pubs") or []
            circs = [p[0] if isinstance(p, (tuple, list)) else getattr(p, "circuit", p) for p in pubs]
            if circs:
                with open(os.path.join(run_dir, f"isa_from_job_{jid}.qpy"), "wb") as fh:
                    qpy.dump(circs, fh)
                extra["isa_from_job_file"] = f"isa_from_job_{jid}.qpy"
                extra["physical_qubits_used"] = sorted({c.find_bit(q).index for c in circs for ci in c.data for q in ci.qubits})
        except Exception as e:
            extra["job_inputs_error"] = repr(e)
        extra.update(read_job_tags(job, j))
        try:
            backend = job.backend()
            when = getattr(job, "creation_date", None)
            props = backend.properties(datetime=when) if when is not None else backend.properties()
            extra["calibration_at_job_time"] = props.to_dict() if props is not None else None
            extra["backend"] = backend.name
            extra["job_creation_date"] = str(when)
        except Exception as e:
            extra["calibration_error"] = repr(e)
        try:
            extra["job_metrics"] = job.metrics()
            extra["job_usage_s"] = job.usage()
        except Exception as e:
            extra["job_metrics_error"] = repr(e)
        out = evaluate_job(meta, job.result(), jid, run_dir, rec, j, opts, extra)
        if extra.get("job_usage_s") is not None:
            print(f"elszámolt gépidő: {extra['job_usage_s']} s (becslés volt: {j.get('billed_est_s', float('nan')):.1f} s) - kar {out['arm']}")
        if run_dir not in dirs:
            dirs.append(run_dir)
    for d in dirs:
        analyse_run(meta, d)
        print("futás szintű kiértékelés:", os.path.join(d, "analysis.json"))
        print("jóslatok összevetése:  python " + os.path.join(os.path.dirname(HERE), "compare_hw2.py") + " " + d)


def local_sim(meta, logical, arms, shots=None, ring_mode="pinned", max_exec_s=None, seeds=SEEDS_TRANSPILER, quiet=False, tag="local_"):
    """Fiók nélkül: a teljes út (fordítás -> karonként egy 'job' -> mentés -> ellenőrzés -> mérőszámok -> futás szintű
    kiértékelés) a helyi SamplerV2(FakeKingston) szimulátoron. A HELYI MÓD A DD, A TWIRLING ÉS AZ IDŐKORLÁT BEÁLLÍTÁSÁT
    FIGYELMEN KÍVÜL HAGYJA: a karok itt csak a kódút próbái, a köztük látszó különbség tiszta mintavételi zaj."""
    import warnings
    from qiskit_ibm_runtime import SamplerV2
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    set_low_priority()
    backend = FakeKingston()
    try:
        backend.set_options(max_parallel_threads=4)
    except Exception:
        pass
    isa, stats, infos = build_isa(backend, meta, logical, arms, ring_mode, seeds)
    plan = make_plan(meta, arms, stats, shots, max_exec_s)
    if not quiet:
        print_budget(meta, plan, stats, infos, "FakeKingston (helyi szimulátor)")
        print("\nHELYI SZIMULÁCIÓ: a DD és a twirling beállítását a helyi mód figyelmen kívül hagyja (a karok csak a kódút próbái).")
    run_dir = os.path.join(HERE, "runs", tag + time.strftime("%Y%m%d_%H%M%S"))
    jobs, results = [], []
    for p in plan:
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sampler = SamplerV2(mode=backend)
            set_options(sampler, p["options"], p["shots"], p["max_exec_s"])
            assert sampler.options.max_execution_time == p["max_exec_s"] and options_from_sampler(sampler) == p["options"], p["arm"]
            job = sampler.run([(isa[n],) for n in p["circuits"]], shots=p["shots"])
            res = job.result()
        jid = "local-" + p["arm"]
        jobs.append(dict(job_id=jid, arm=p["arm"], submitted_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())))
        results.append((jid, res, options_from_sampler(sampler)))
        if not quiet:
            print(f"[helyi szimuláció] {p['arm']}: {p['n_circuits']} áramkör x {p['shots']} minta, {time.time() - t0:.0f} s", flush=True)
        rec = save_submission(run_dir, meta, isa, stats, infos, backend, plan, jobs)
    outs = [evaluate_job(meta, res, jid, run_dir, rec, next(j for j in rec["jobs"] if j["job_id"] == jid), opts,
                         dict(note="helyi szimuláció (FakeKingston zajmodell), nem valódi hardver; DD/twirling nincs szimulálva"), quiet=quiet)
            for jid, res, opts in results]
    analyse_run(meta, run_dir, quiet=quiet)
    if not quiet:
        print("\nfutás mappája:", run_dir)
    return outs, run_dir


# ----------------------------------------------------------------------------
# Önellenőrzés
# ----------------------------------------------------------------------------
def selftest():
    """Önellenőrzés fiók nélkül: (1) mérőszámok kézi counts-on, (2) SPAM-korrekció szintetikus kiolvasási mátrixszal,
    (3) zajmentes Aer-minták az ideális értékekhez képest, (4) elszámolási szabály és időkorlát, (5) W + várakozás,
    (6) régióválasztás, (7) a beküldés megerősítése, (8) karok / beállítások rögzítése és a --fetch ellenőrzései,
    (9) karok összevetése, (10) helyi SamplerV2(FakeKingston) a teljes úton (kicsinyítve)."""
    import contextlib
    import copy
    import io
    set_low_priority()
    meta, logical = load_package()
    rng = np.random.default_rng(1)

    def silent(f, *a, **k):
        with contextlib.redirect_stdout(io.StringIO()):
            return f(*a, **k)

    def key_of(a, p, m):
        bits = ["0"] * (p * (m + 1))
        for k, j in enumerate(a):
            bits[k * (m + 1) + j] = "1"
        return "".join(bits)[::-1]

    # 1. kézi counts, 12 és 15 qubiten
    for ikey in (next(k for k, v in meta["instances"].items() if v["p"] == 4), next(k for k, v in meta["instances"].items() if v["p"] == 5)):
        inst = meta["instances"][ikey]
        p, m = inst["p"], inst["m"]
        opt_a = inst["opt_assignments"][0]
        other = [(j + 1) % (m + 1) for j in opt_a]
        assert abs(assignment_cost(inst, opt_a) - inst["opt"]) < 1e-9
        bad = "1" * (p * (m + 1))                              # minden regiszter súlya 3
        two = list(key_of(opt_a, p, m)[::-1])                  # a 0. regiszterben két 1-es
        two[(opt_a[0] + 1) % (m + 1)] = "1"
        two = "".join(two)[::-1]
        counts = {key_of(opt_a, p, m): 30, key_of(other, p, m): 50, bad: 15, two: 5}
        mt = metrics_from_counts(inst, counts)
        assert abs(mt["feasible_raw"] - 0.8) < 1e-12 and abs(mt["p_opt_raw"] - 0.3) < 1e-12 and abs(mt["p_opt_post"] - 0.375) < 1e-12
        exp_exc = 50 * (assignment_cost(inst, other) - inst["opt"]) / inst["opt"] / 80
        assert abs(mt["rel_excess_post"] - exp_exc) < 1e-12
        assert abs(mt["feasible_se"] - math.sqrt(0.8 * 0.2 / 100)) < 1e-12 and abs(mt["p_opt_post_se"] - math.sqrt(0.375 * 0.625 / 80)) < 1e-12
        w = np.array(mt["reg_weights"])
        assert w.shape == (p, m + 2) and np.allclose(w.sum(1), 1)
        assert np.allclose(w[0], [0, 0.80, 0.05, 0.15]) and np.allclose(w[1], [0, 0.85, 0, 0.15])
        v = prob_vector(counts, p * (m + 1))
        feas, opt = state_masks(inst)
        assert int(feas.sum()) == (m + 1) ** p and abs(v[feas].sum() - 0.8) < 1e-12 and abs(v[opt].sum() - 0.3) < 1e-12
        mv = metrics_from_counts(None, counts, p, m)
        assert abs(mv["feasible_raw"] - 0.8) < 1e-12 and "p_opt_raw" not in mv
    print("selftest 1 OK: kézi counts (12 és 15 qubit) -> érvényes 0.8, P(opt) 0.3, P(opt|érv.) 0.375, SE-k, regiszterenkénti "
          "Hamming-súlyok, bitsor-vektor maszkok")

    # 2. SPAM-korrekció szintetikus kiolvasási mátrixszal (egzakt várható értékeken és mintavételezve)
    inst = meta["instances"][next(k for k, v in meta["instances"].items() if v["p"] == 4)]
    p, m, n = 4, 2, 12
    feas, opt = state_masks(inst)
    truth = rng.random(1 << n) * 0.02
    truth[feas] += rng.random(int(feas.sum()))
    truth[opt] += 3.0
    truth /= truth.sum()
    phys = [int(q) for q in rng.permutation(np.arange(40, 40 + n))]      # klasszikus bit -> fizikai qubit (permutálva)
    true_rates = {q: dict(p01=float(rng.uniform(0.002, 0.04)), p10=float(rng.uniform(0.005, 0.06))) for q in phys}
    noisy = apply_axes(truth, [confusion(true_rates[q]["p01"], true_rates[q]["p10"]) for q in phys])
    big = 10 ** 12
    as_counts = {format(i, f"0{n}b"): float(noisy[i] * big) for i in range(1 << n) if noisy[i] > 0}
    rc = readout_corrected(inst, as_counts, phys, true_rates)
    assert abs(rc["feasible_ro"] - truth[feas].sum()) < 1e-9 and abs(rc["p_opt_ro"] - truth[opt].sum()) < 1e-9
    assert abs(rc["p_opt_post_ro"] - truth[opt].sum() / truth[feas].sum()) < 1e-9
    raw_f = float(noisy[feas].sum())
    assert abs(raw_f - truth[feas].sum()) > 0.02                         # a korrekció tényleg csinál valamit
    S = 200000                                                           # a rátabecslés a |0..0>, |1..1> mintákból
    spam_phys = sorted(phys)                                             # a SPAM-áramkör más bit -> qubit sorrendben mér
    z = apply_axes(np.eye(1 << n)[0], [confusion(true_rates[q]["p01"], true_rates[q]["p10"]) for q in spam_phys])
    o = apply_axes(np.eye(1 << n)[-1], [confusion(true_rates[q]["p01"], true_rates[q]["p10"]) for q in spam_phys])
    cz_ = {format(i, f"0{n}b"): int(c) for i, c in enumerate(rng.multinomial(S, z)) if c}
    co_ = {format(i, f"0{n}b"): int(c) for i, c in enumerate(rng.multinomial(S, o)) if c}
    est = spam_rates(cz_, co_, spam_phys)
    for q in phys:
        for k in ("p01", "p10"):
            assert abs(est[q][k] - true_rates[q][k]) < 5 * math.sqrt(true_rates[q][k] / S) + 1e-4, (q, k)
    rc2 = readout_corrected(inst, as_counts, phys, est)
    assert abs(rc2["feasible_ro"] - truth[feas].sum()) < 0.004 and abs(rc2["p_opt_ro"] - truth[opt].sum()) < 0.004
    bits = [0] * n
    for k in range(p):
        bits[k * 3 + 1] = 1
    prod = np.zeros(1 << n)
    prod[sum(b << i for i, b in enumerate(bits))] = 1.0
    exact = float(apply_axes(prod, [confusion(true_rates[q]["p01"], true_rates[q]["p10"]) for q in phys])[feas].sum())
    assert abs(predicted_readout_feasible(bits, phys, true_rates, p, m) - exact) < 1e-12
    print(f"selftest 2 OK: SPAM-korrekció szintetikus kiolvasási mátrixszal: nyers érvényes {raw_f:.4f} -> korrigált "
          f"{rc['feasible_ro']:.4f} = igazi {truth[feas].sum():.4f} (1e-9); mintákból becsült rátákkal 0.004-en belül; a bit -> "
          "fizikai qubit permutáció kezelve; az egy-forró szorzatállapot tenzormodell-jóslata egzakt")

    # 3. zajmentes Aer-minták == a csomagban tárolt ideális értékek (12 és 15 qubit)
    from qiskit import transpile
    from qiskit_aer import AerSimulator
    aer = AerSimulator(method="statevector", max_parallel_threads=4)
    nsh = 200000
    q12 = [n_ for n_, c in meta["circuits"].items() if c["kind"] == "qaoa" and c["p"] == 4]
    q15 = [n_ for n_, c in meta["circuits"].items() if c["kind"] == "qaoa" and c["p"] == 5]
    pick = q12[:10] + q15[:4]
    for nme in pick:
        c = meta["circuits"][nme]
        cnt = aer.run(transpile(logical[nme], aer, optimization_level=1), shots=nsh, seed_simulator=7).result().get_counts()
        mt = metrics_from_counts(meta["instances"][c["inst"]], cnt)
        for k, ik in (("p_opt_raw", "p_opt"), ("feasible_raw", "feasible")):
            tol = 5 * math.sqrt(max(c["ideal"][ik] * (1 - c["ideal"][ik]), 1e-9) / nsh) + 1e-9
            assert abs(mt[k] - c["ideal"][ik]) < tol, (nme, k, mt[k], c["ideal"][ik])
    for nme, c in meta["circuits"].items():
        if c["kind"] == "spam":
            cnt = aer.run(transpile(logical[nme], aer, optimization_level=1), shots=100, seed_simulator=7).result().get_counts()
            want = "".join(str(b) for b in c["spam_bits"])[::-1]
            assert cnt == {want: 100}, (nme, cnt)
    print(f"selftest 3 OK: zajmentes minták mérőszámai == a csomagban tárolt ideális (egzakt) értékek, {len(pick)} áramkör "
          "(12 és 15 qubit), 5 szigma; a SPAM-áramkörök pontosan a megadott bitsort adják")

    # 4. elszámolási szabály, időkorlát
    assert abs(billed_estimate(16.27) - 21.0) < 0.05 and billed_estimate(5.0) == BILL_SLOPE * 5.0 + BILL_FIXED
    assert default_max_exec(21.0) == 62
    print("selftest 4 OK: elszámolási szabály: 16,27 s modell -> 21,0 s (az első futás mért jobja); kis jobnál a fix tag dominál")

    # 5-6. fordítás FakeKingston-ra (kis részhalmaz), W + várakozás, régióválasztás
    from qiskit.transpiler import InstructionProperties
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    backend = FakeKingston()
    tgt = backend.target
    j1 = next(a for a in meta["jobs"] if a["arm"] == "J1_main12")
    seed0 = meta["circuits"][next(n_ for n_ in j1["circuits"] if meta["circuits"][n_]["kind"] == "qaoa")]["seed"]
    keep = [n_ for n_ in j1["circuits"] if meta["circuits"][n_]["kind"] != "qaoa"
            or (meta["circuits"][n_]["seed"] == seed0 and meta["circuits"][n_]["config"] in ("cp_seq", "w_only", "gamma0_cp_seq")
                and meta["circuits"][n_]["r"] in (0, 1, 3, 4))]
    sub = copy.deepcopy(meta)
    small = [dict(j1, circuits=keep)]
    for a in meta["jobs"]:
        if a["arm"].startswith("J2_"):
            small.append(dict(a, circuits=[n_ for n_ in a["circuits"] if n_ in keep]))
    j3 = next(a for a in meta["jobs"] if a["arm"] == "J3_q15")
    keep3 = [n_ for n_ in j3["circuits"] if meta["circuits"][n_]["kind"] == "spam"] + \
            [n_ for n_ in j3["circuits"] if meta["circuits"][n_]["kind"] == "qaoa" and meta["circuits"][n_]["config"] in ("w_only", "cp_seq")
             and meta["circuits"][n_]["r"] in (0, 2)][:2]
    small.append(dict(j3, circuits=keep3))
    sub["jobs"] = small
    isa, stats, infos = silent(build_isa, backend, sub, logical, small, "pinned", [0, 1])
    for nme, s in stats.items():
        c = meta["circuits"][nme]
        if c["kind"] == "w_delay":
            tm = [stats[x]["duration_s"] for x in keep if (meta["circuits"][x]["config"], meta["circuits"][x]["r"]) == tuple(c["match"])]
            assert tm and abs(s["duration_s"] - float(np.mean(tm))) <= DELAY_ALIGN_DT * tgt.dt + 1e-12, (nme, s["duration_s"], tm)
            assert s["cz"] == stats[c["base"]]["cz"] and s["delay_dt"] % DELAY_ALIGN_DT == 0 and s["delay_dt"] > 0
            assert isa[nme].count_ops().get("delay", 0) == 12 and isa[nme].count_ops()["measure"] == 12
        if c["kind"] == "spam":
            assert s["cz"] == 0 and s["meas_phys"] == infos[s["region"]]["physical_layout"]
        assert sorted(s["meas_phys"]) == sorted(infos[s["region"]]["used_qubits"])
    assert infos["ring12"]["used_qubits"] == meta["regions"]["ring12"]["qubits"] and not infos["ring12"]["replaced"]
    assert infos["reg15"]["used_qubits"] == meta["regions"]["reg15"]["candidates"][0]["qubits"] and not infos["reg15"]["replaced"]
    print("selftest 5 OK: W + várakozás: ugyanaz a W-áramkör + késleltetés a mérés előtt, a hossza 16 dt-n belül egyezik a KM r=3 / "
          "r=4 áramkörökével; a SPAM-áramkörök az elrendezés szerinti fizikai qubiteken mérnek")
    for rname in ("ring12", "reg15"):
        region = dict(meta["regions"][rname], name=rname)
        q1, l1, i1 = silent(pick_region, tgt, region)
        assert silent(pick_region, tgt, region)[0] == q1                 # kétszer ugyanaz (dry run == submit)
        qa, la, ia = silent(pick_region, tgt, region, "auto")
        assert ia["used_rank"] == 1
        tb = copy.deepcopy(tgt)
        a_, b_ = next(e for e in sorted(coupling_edges(tgt)) if e[0] in q1 and e[1] in q1)
        for qa_ in ((a_, b_), (b_, a_)):
            if qa_ in tb["cz"]:
                tb.update_instruction_properties("cz", qa_, InstructionProperties(duration=tb["cz"][qa_].duration, error=1.0))
        q4, l4, i4 = silent(pick_region, tb, region)                     # hibás él a rögzített régión: vált
        assert i4["replaced"] and i4["pinned_broken"] and sorted(q4) != sorted(q1) and not ({a_, b_} <= set(q4))
        cands = region_candidates(tgt, region)
        worst = min((x for x in cands if region_score(tgt, x[0])[0] > -math.inf), key=lambda x: region_score(tgt, x[0])[0])
        rw = dict(region, qubits=worst[0], layout=worst[1], candidates=[dict(qubits=worst[0], layout=worst[1])]
                  + [dict(qubits=c[0], layout=c[1]) for c in cands if c[0] != worst[0]])
        qw, lw, iw = silent(pick_region, tgt, rw)                        # a legrosszabb, de nem hibás jelölt: MARAD
        assert qw == worst[0] and not iw["replaced"] and iw["used_rank"] == iw["n_usable"]
    s12, _ = region_score(tgt, meta["regions"]["ring12"]["qubits"])
    assert abs(s12 - meta["regions"]["ring12"]["score_fake_v3"]) < 1e-9
    print("selftest 6 OK: régióválasztás (12-es gyűrű és 15 qubites régió): a rögzített marad (a legrosszabb helyezésű is), hibás "
          "élnél a legjobb használható jelöltre vált, --ring auto a legjobbat adja; a 12-es gyűrű pontszáma == a v3-é")

    # 7. beküldés előtti megerősítés
    plan = make_plan(sub, small, stats)
    assert all(p["max_exec_s"] == default_max_exec(p["billed_est_s"]) for p in plan)

    def eof(_):
        raise EOFError
    assert silent(confirm_submit, "teszt", infos, plan, 200.0, False, lambda _: "igen") is True
    assert silent(confirm_submit, "teszt", infos, plan, 200.0, False, lambda _: " IGEN ") is True
    for ans in ("", "i", "yes", "nem", "y"):
        assert silent(confirm_submit, "teszt", infos, plan, 200.0, False, lambda _, a=ans: a) is False
    assert silent(confirm_submit, "teszt", infos, plan, 200.0, False, eof) is False
    assert silent(confirm_submit, "teszt", infos, plan, 200.0, True, eof) is True
    assert silent(confirm_submit, "teszt", infos, plan, 1.0, True, eof) is False                       # napi keret fölött
    over = [dict(plan[0], model_s=500.0)] + plan[1:]
    assert silent(confirm_submit, "teszt", infos, over, 10000.0, True, eof) is False                   # időkorlát fölött
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        confirm_submit("teszt", infos, plan, 200.0, True, eof)
    txt = buf.getvalue()
    assert all(p["arm"] in txt and f"{p['billed_est_s']:.1f} s" in txt for p in plan) and "ÖSSZESEN" in txt
    print("selftest 7 OK: a --submit megerősítése: csak az 'igen' válasz küld; üres / EOF / más válasz megszakít; --yes kihagyja; "
          "napi keret vagy időkorlát fölött nem küld; karonként és összesen kiírja a becsült elszámolt időt")

    # 8. karok / beállítások rögzítése, --fetch ellenőrzései
    from qiskit_ibm_runtime import SamplerV2
    import warnings
    seen = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for a in meta["jobs"]:
            sm = SamplerV2(mode=backend)
            set_options(sm, a["options"], a["shots"], 77)
            assert options_from_sampler(sm) == a["options"] and sm.options.max_execution_time == 77 and sm.options.default_shots == a["shots"]
            assert sm.options.twirling.enable_measure is False
            seen[a["arm"]] = options_from_sampler(sm)
    assert seen["J2_A1"] == seen["J2_A2"] == dict(dd=False, dd_sequence=None, twirling=True) == seen["J1_main12"]
    assert seen["J2_xpxm"] == dict(dd=True, dd_sequence="XpXm", twirling=True) and seen["J2_xy4"] == dict(dd=True, dd_sequence="XY4", twirling=True)
    assert seen["J2_notwirl"] == dict(dd=False, dd_sequence=None, twirling=False)
    assert options_from_job_inputs({"dynamical_decoupling": {"enable": True, "sequence_type": "XY4"}, "twirling": {"enable_gates": False}}) \
        == dict(dd=True, dd_sequence="XY4", twirling=False)
    assert options_from_job_inputs({}) == dict(dd=None, dd_sequence=None, twirling=None)
    jobs = [dict(job_id="id-" + p["arm"], arm=p["arm"]) for p in plan]
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        rec = silent(save_submission, td, sub, isa, stats, infos, backend, plan, jobs)
        with open(os.path.join(td, "submission.json"), encoding="utf-8") as fh:
            rec2 = json.load(fh)
        from qiskit import qpy
        with open(os.path.join(td, "isa_circuits.qpy"), "rb") as fh:
            assert len(qpy.load(fh)) == len(rec2["isa_names"]) == len(isa)
    assert [j["arm"] for j in rec2["jobs"]] == [p["arm"] for p in plan]
    for j, p in zip(rec2["jobs"], plan):
        assert j["options"] == p["options"] and j["circuit_names"] == p["circuits"] and j["shots"] == p["shots"] and j["job_id"] == "id-" + p["arm"]
    assert set(rec2["calibration"]["regions"]) == {"ring12", "reg15"} and len(rec2["calibration"]["regions"]["reg15"]["qubits"]) == 15
    ent = {j["arm"]: j for j in rec2["jobs"]}
    e = ent["J2_xy4"]
    ok = [e["shots"]] * len(e["circuit_names"])
    chk = check_result_against_submission
    assert chk(sub, e, e["job_id"], ok, dict(dd=True, dd_sequence="XY4", twirling=True)) == "J2_xy4"
    assert chk(sub, e, e["job_id"], ok, None) == "J2_xy4"
    assert chk(sub, e, e["job_id"], ok, dict(dd=None, dd_sequence=None, twirling=None)) == "J2_xy4"

    def fails(*a):
        try:
            chk(*a)
        except RuntimeError:
            return True
        return False
    assert fails(sub, e, e["job_id"], ok[:-1], None)                                                    # kevesebb pub
    assert fails(sub, e, e["job_id"], ok[:-1] + [ok[0] - 1], None)                                      # eltérő mintaszám
    assert fails(sub, e, e["job_id"], ok, dict(dd=False, dd_sequence=None, twirling=True))              # a job DD-je nem a karé
    assert fails(sub, e, e["job_id"], ok, dict(dd=True, dd_sequence="XpXm", twirling=True))             # más DD-sorozat (XpXm kar jobja)
    assert fails(sub, e, e["job_id"], ok, dict(dd=True, dd_sequence="XY4", twirling=False))             # a twirling nem a karé
    assert fails(sub, ent["J2_notwirl"], ent["J2_notwirl"]["job_id"], ok, dict(dd=False, dd_sequence=None, twirling=True))
    assert fails(sub, e, "masik-job", ok, None)                                                         # másik job bejegyzése
    assert fails(sub, None, e["job_id"], ok, None)                                                      # nincs a jegyzőkönyvben
    assert fails(sub, dict(e, circuit_names=e["circuit_names"][::-1]), e["job_id"], ok, None)           # megváltozott sorrend
    assert fails(sub, dict(e, arm="nincs_ilyen"), e["job_id"], ok, None)                                # ismeretlen kar
    assert fails(meta, e, e["job_id"], ok, None)                                                        # a csomag karja azóta más
    print("selftest 8 OK: karonkénti Sampler-beállítások (DD ki / XpXm / XY4, twirling be / ki) beállítva és visszaolvasva; a "
          "submission.json karnévvel rögzíti a jobokat; --fetch ellenőrzések: áramkör- és mintaszám, mentett sorrend, DD, DD-sorozat, "
          "twirling, kar (hibás esetben megáll)")

    # 9. karok összevetése kézi számokon
    def fake_arm(arm, opts, f, po):
        nsh = 2000
        row = dict(name="x", kind="qaoa", config="cp_seq", r=3, seed=1, cz=1,
                   metrics=dict(feasible_raw=f, feasible_se=math.sqrt(f * (1 - f) / nsh), p_opt_raw=po, p_opt_raw_se=math.sqrt(po * (1 - po) / nsh),
                                p_opt_post=po / f, p_opt_post_se=math.sqrt(po / f * (1 - po / f) / (nsh * f)), reg_weights=[[0, 1, 0, 0]]))
        return dict(arm=arm, options=opts, summary=summarise([row]))
    A = dict(dd=False, dd_sequence=None, twirling=True)
    res = dict(J2_A1=fake_arm("J2_A1", A, 0.30, 0.03), J2_A2=fake_arm("J2_A2", A, 0.31, 0.03),
               J2_xy4=fake_arm("J2_xy4", dict(dd=True, dd_sequence="XY4", twirling=True), 0.40, 0.03),
               J2_xpxm=fake_arm("J2_xpxm", dict(dd=True, dd_sequence="XpXm", twirling=True), 0.305, 0.03))
    cmp_ = {r["arm"]: r for r in arm_comparison(res)}
    se = math.sqrt(0.3 * 0.7 / 2000 + 0.4 * 0.6 / 2000)
    assert abs(cmp_["J2_xy4"]["feasible_raw"]["diff"] - 0.10) < 1e-12 and abs(cmp_["J2_xy4"]["feasible_raw"]["se"] - se) < 1e-12
    assert cmp_["J2_xy4"]["feasible_raw"]["detectable"] and not cmp_["J2_xpxm"]["feasible_raw"]["detectable"]
    assert abs(cmp_["J2_xy4"]["feasible_raw"]["aa_diff"] - 0.01) < 1e-12 and not cmp_["J2_A2"]["feasible_raw"]["detectable"]
    print("selftest 9 OK: karok összevetése: különbség, binomiális SE, A/A különbség, 'kimutatható' jelölés")

    # 10. helyi SamplerV2(FakeKingston) a teljes úton (kicsinyített csomag, 256 minta)
    outs, run_dir = silent(local_sim, sub, logical, small, 256, "pinned", None, [0, 1], True, "selftest_")
    assert len(outs) == len(small) and all(sum(r["counts"].values()) == 256 for o in outs for r in o["circuits"])
    assert all(os.path.exists(os.path.join(run_dir, f)) for f in ("submission.json", "isa_circuits.qpy", "analysis.json"))
    res = load_run(run_dir)
    assert set(res) == {a["arm"] for a in small}
    j1o = res["J1_main12"]
    assert j1o["spam_rates"] and all("feasible_ro" in r["metrics"] for r in j1o["circuits"])
    for r in j1o["circuits"]:
        if r["config"] in ("spam_zeros", "spam_ones"):
            assert r["metrics"]["feasible_raw"] < 0.05
        if r["config"].startswith("spam_onehot"):
            assert r["metrics"]["feasible_raw"] > 0.6 and abs(r["metrics"]["feasible_raw"] - r["metrics"]["feasible_pred_tensor"]) < 0.12
    with open(os.path.join(run_dir, "analysis.json"), encoding="utf-8") as fh:
        an = json.load(fh)
    assert an["arm_comparison"] and len(an["w_delay"]) == 2 and an["spam"]
    print("selftest 10 OK: helyi SamplerV2(FakeKingston) út minden karral (kicsinyítve): nyers counts, ISA QPY, régiók, kalibráció, "
          "SPAM-korrekció, karok összevetése elmentve ->", run_dir)
    print("  (a helyi szimuláció a DD-t és a twirlinget nem szimulálja)")
    print("MINDEN ÖNELLENŐRZÉS RENDBEN")


def main():
    for _st in (sys.stdout, sys.stderr):        # Hungarian text on a cp1252 Windows console
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser(description="hw2 csomag: száraz futás (alapértelmezés), --real-dryrun, --submit, --fetch")
    ap.add_argument("--submit", action="store_true", help="TÉNYLEGES beküldés (karonként egy job); enélkül semmi nem megy el")
    ap.add_argument("--real-dryrun", action="store_true", help="fordítás a valódi gépre, beküldés nélkül (fiók kell)")
    ap.add_argument("--fetch", nargs="*", metavar="JOB_ID", help="job-azonosítók; üresen: a legutóbbi beküldés összes jobja")
    ap.add_argument("--local-sim", action="store_true", help="fiók nélkül: helyi szimuláció a teljes úton (DD/twirling nélkül)")
    ap.add_argument("--analyse", metavar="RUN_DIR", help="letöltött futás újraértékelése (fiók nem kell)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--arms", default=None, help="vesszővel elválasztott karnevek (alapértelmezés: mind)")
    ap.add_argument("--shots", type=int, default=None, help="mintaszám minden karra (alapértelmezés: a csomag karonkénti értéke)")
    ap.add_argument("--yes", action="store_true", help="--submit: ne kérjen megerősítést (alapértelmezés: be kell gépelni, hogy 'igen')")
    ap.add_argument("--ring", choices=("pinned", "auto"), default="pinned",
                    help="pinned (alapértelmezés): a rögzített régiók, csak hibás elem esetén vált; auto: a legjobb pontszámú jelölt")
    ap.add_argument("--max-exec-s", type=int, default=None, help="jobonkénti időkorlát [s] minden karra (alapértelmezés: 2 x becslés + 20 s)")
    ap.add_argument("--budget-s", type=float, default=BUDGET_S, help=f"napi keret a becsült elszámolt időre (alapértelmezés {BUDGET_S:.0f} s)")
    args = ap.parse_args()
    if args.selftest:
        selftest()
        return
    pred_sha = None
    if args.submit:                              # a jóslat ellenőrzése MINDEN más előtt (fiók, fordítás): eltérésnél SystemExit
        pred_sha = verify_prediction()
        print(f"rögzített jóslat rendben: {PRED_JSON} SHA-256 {pred_sha}; job-tagek: {job_tags_for(pred_sha)}")
    meta, logical = load_package()
    if args.analyse:
        d = args.analyse if os.path.isabs(args.analyse) else os.path.join(HERE, args.analyse)
        analyse_run(meta, d)
        return
    if args.fetch is not None:
        fetch(args.fetch, meta)
        return
    arms = select_arms(meta, args.arms.split(",") if args.arms else None)
    if args.local_sim:
        local_sim(meta, logical, arms, args.shots, args.ring, args.max_exec_s)
        return
    if not (args.submit or args.real_dryrun):
        from qiskit_ibm_runtime.fake_provider import FakeKingston     # helyi modell, fiók nem kell
        backend = FakeKingston()
        isa, stats, infos = build_isa(backend, meta, logical, arms, args.ring)
        tot = print_budget(meta, make_plan(meta, arms, stats, args.shots, args.max_exec_s), stats, infos, "FakeKingston (helyi modell, SZÁRAZ FUTÁS)")
        print(f"Napi keret (--budget-s): {args.budget_s:.0f} s -> {'BELEFÉR' if tot <= args.budget_s else 'NEM FÉR BELE (a --submit megállna)'}.")
        print("\nSemmit nem küldtem be. Valódi gépre fordítás beküldés nélkül: --real-dryrun; tényleges beküldés: --submit "
              "(megerősítést kér: 'igen')")
        return
    from qiskit_ibm_runtime import QiskitRuntimeService
    service = QiskitRuntimeService()            # a mentett fiókból / környezeti változókból tölt; token nincs a fájlban
    backend = service.backend(BACKEND)
    isa, stats, infos = build_isa(backend, meta, logical, arms, args.ring)
    plan = make_plan(meta, arms, stats, args.shots, args.max_exec_s)
    tot = print_budget(meta, plan, stats, infos, backend.name + " (VALÓDI kalibráció)")
    if not args.submit:
        print(f"Napi keret (--budget-s): {args.budget_s:.0f} s -> {'BELEFÉR' if tot <= args.budget_s else 'NEM FÉR BELE (a --submit megállna)'}.")
        print("\n--real-dryrun: semmit nem küldtem be. Tényleges beküldés: python run_ibm_hw2.py --submit"
              + (f" --arms {args.arms}" if args.arms else "") + (" --ring auto" if args.ring == "auto" else ""))
        return
    if not confirm_submit(backend.name, infos, plan, args.budget_s, assume_yes=args.yes):
        return
    from qiskit_ibm_runtime import SamplerV2
    jobs = []
    run_dir = os.path.join(HERE, "runs", "submit_" + time.strftime("%Y%m%d_%H%M%S"))
    for p in plan:
        sampler = SamplerV2(mode=backend)       # job mód
        set_options(sampler, p["options"], p["shots"], p["max_exec_s"])
        sampler.options.environment.job_tags = job_tags_for(pred_sha)
        job = sampler.run([(isa[n],) for n in p["circuits"]], shots=p["shots"])
        jobs.append(dict(job_id=job.job_id(), arm=p["arm"], submitted_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())))
        print(f"JOB ({p['arm']}; {options_text(p['options'])}; tagek {job_tags_for(pred_sha)}):", job.job_id())
        save_submission(run_dir, meta, isa, stats, infos, backend, plan, jobs)   # minden job után mentünk
        add_tags_to_submission(run_dir, job_tags_for(pred_sha), pred_sha)
    print("beküldési jegyzőkönyv (ISA QPY, régiók, kalibráció, karok, job-azonosítók):", run_dir)
    print("eredmények letöltése:  python run_ibm_hw2.py --fetch        (vagy: --fetch " + " ".join(j["job_id"] for j in jobs) + ")")


if __name__ == "__main__":
    main()
