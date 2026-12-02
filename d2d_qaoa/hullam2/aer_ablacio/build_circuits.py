"""Új ISA-áramkörök helyi fordítással (semmit nem küld be): (1) KM r=3 a várakozás-helyek jelölőivel (W, M1, M2, END, R1..R3),
(2) az út-keverő 349 CZ-s változata (út 01-12, keresett elrendezés, újrahangolt rámpa). A fordítás a projekt módszerével:
12 qubites gyűrű-target (a project gyűrű kalibrációjával), rögzített elrendezés, legjobb fordítómag a legkevesebb CZ szerint.
Kimenet: isa12/*.qpy + isa12/index.json. A helyi qubitindex = gyűrűpozíció (a Cal.phys sorrendje)."""
import json
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(PROJ, "hullam1", "cz_ido"))
import numpy as np  # noqa: E402

import cz_lib as Z  # noqa: E402  (a projekt eszközei; csak olvas; os.chdir a projektgyökérbe)
from qiskit import QuantumCircuit, qpy  # noqa: E402

OUTD = os.path.join(HERE, "isa12")
os.makedirs(OUTD, exist_ok=True)
D, W3, V = Z.D, Z.W3, Z.V

MARK = {"W": 101, "M1": 102, "M2": 103, "END": 104, "R1": 105, "R2": 106, "R3": 107}   # placeholder delay hossz dt-ben


def marker(qc, key):
    qc.barrier()
    for q in range(12):
        qc.delay(MARK[key], q, unit="dt")
    qc.barrier()


def sandwich(qc, key):
    qc.barrier()
    for q in range(12):
        qc.h(q)
    marker(qc, key)
    for q in range(12):
        qc.h(q)
    qc.barrier()


def _gauge(qc, rng, p=4, m=2):
    """Mértéktrükk: regiszterenként közös véletlen Rz(phi) mind a 3 qubitre (az egy-gerjesztéses szektoron globális fázis)."""
    for k in range(p):
        phi = float(rng.uniform(0, 2 * np.pi))
        for j in range(m + 1):
            qc.rz(phi, D.qidx(m, k, j))


def logical_marked(mdl, x, mixer_edges=Z.RING_EDGES, gauge_rng=None):
    """A cz_lib.logical-lal azonos kapusorrend, de a keverő a regiszterek első élénél kettéválik (a regiszterek függetlenek, a
    sorrendcsere unitér-azonos), és a jelölők (placeholder delay-ek) minden változatban ugyanott vannak."""
    p, m, n = mdl["p"], mdl["m"], mdl["n"]
    r = len(x) // 2
    qc = QuantumCircuit(n)
    for k in range(p):
        D.w_state(qc, [D.qidx(m, k, j) for j in range(m + 1)])
    if gauge_rng is not None:
        _gauge(qc, gauge_rng)
    marker(qc, "W")
    terms = Z.zz_terms(mdl)
    for l in range(r):
        g = float(x[l])
        for i, c in enumerate(mdl["hz_n"]):
            if abs(c) > 1e-12:
                qc.rz(2 * g * c, i)
        for (a, b, c) in Z.zz_order_default(terms, l):
            qc.rzz(2 * g * c, a, b)
        b_ = float(x[r + l])
        for part, edges in enumerate((mixer_edges[:1], mixer_edges[1:])):
            for k in range(p):
                for (a, c) in edges:
                    qa, qb = D.qidx(m, k, a), D.qidx(m, k, c)
                    qc.rxx(-2 * b_, qa, qb)
                    qc.ryy(-2 * b_, qa, qb)
            if part == 0:
                sandwich(qc, f"R{l + 1}")
        if gauge_rng is not None:
            _gauge(qc, gauge_rng)
        if l < r - 1:
            marker(qc, f"M{l + 1}")
    marker(qc, "END")
    qc.measure_all()
    return qc


def transpile_best(qc, layout, seeds, tgt=None):
    tgt = tgt or Z.TGT12
    best = None
    for s in seeds:
        t = W3.transpile_pinned(qc, tgt, layout, s) if tgt is Z.TGT12 else Z.transpile(qc, layout, s, tgt)
        cz = int(t.count_ops().get("cz", 0))
        if best is None or (cz, t.depth()) < best[0]:
            best = ((cz, t.depth()), t, s)
    return best[1], best[2], best[0][0]


def save(name, t, meta):
    with open(os.path.join(OUTD, name + ".qpy"), "wb") as f:
        qpy.dump(t, f)
    idx_path = os.path.join(OUTD, "index.json")
    idx = json.load(open(idx_path)) if os.path.exists(idx_path) else {}
    idx[name] = meta
    json.dump(idx, open(idx_path, "w"), indent=1)


def gauge_frames(seed=1013, n_frames=3, tseed=27):
    """A jelölt KM r=3 áramkör mértéktrükkös változatai (azonos fordítómaggal; új Rz-k a rétegek határán). Kimenet: isa12/km3_gauge_seed*_f*.qpy"""
    mdl = Z.model_of(seed)
    x3 = Z.xr(3)
    for f in range(n_frames):
        qc = logical_marked(mdl, x3, gauge_rng=np.random.default_rng(900 + f))
        t = W3.transpile_pinned(qc, Z.TGT12, Z.LAYOUT, tseed)
        save(f"km3_gauge_seed{seed}_f{f}", t, dict(seed=seed, cz=int(t.count_ops().get("cz", 0)), kind="km3_gauge", frame=f))


def main(seeds_n=4, which=("marked", "path")):
    t00 = time.time()
    x3 = Z.xr(3)
    for sd in (1013, 1016, 1019):
        mdl = Z.model_of(sd)
        if "marked" in which:
            qc = logical_marked(mdl, x3)
            t, bs, cz = transpile_best(qc, Z.LAYOUT, list(range(40)))
            save(f"km3_marked_seed{sd}", t, dict(seed=sd, cz=cz, best_seed=bs, kind="km3_marked", layout=list(Z.LAYOUT)))
            print(f"[{time.time() - t00:.0f}s] km3_marked_seed{sd}: {cz} CZ (seed {bs})", flush=True)
        if "path" in which:
            fr = json.load(open(os.path.join(PROJ, "hullam1", "cz_ido", "a_popt.json")))["variants"]["ut_01_12"]["retuned"]
            xp = W3.ramp(fr["dg"], fr["db"], 3)
            lay = json.load(open(os.path.join(PROJ, "hullam1", "cz_ido", "layout_search_raw.json")))["ut_01_12|default"][0]["layout"]
            qc = Z.logical(mdl, xp, [(0, 1), (1, 2)], Z.zz_order_default, "WCM", measure=True)
            t, bs, cz = transpile_best(qc, lay, list(Z.SEEDS))
            save(f"path_seed{sd}", t, dict(seed=sd, cz=cz, best_seed=bs, kind="path_01_12", layout=lay, ramp=[fr["dg"], fr["db"]]))
            print(f"[{time.time() - t00:.0f}s] path_seed{sd}: {cz} CZ (seed {bs})", flush=True)


if __name__ == "__main__":
    main()
