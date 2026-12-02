"""1. lepes: a c_r4 CZ-szamanak bontasa (kevero / fazisszeparator / utvonalazas) + keverovaltozatok CZ-szama + idealis egyezes.

  python ok_bontas.py [--n 5]
Kimenet: bontas.json. Csak transpile es statevector (gepido, IBM-hivas nincs).
"""
import argparse
import time

import numpy as np

import ok_core as K
from ok_core import C, E, TN, save_json


def ideal_check(inst, st, x, kind):
    """a 12 qubites aramkor statevector-eloszlasa == KMSimK (3 szintu alter) eloszlasa a bit-indexeken"""
    from qiskit.quantum_info import Statevector
    qc = K.circ(inst, x, kind)
    pv = np.abs(Statevector(qc).data) ** 2
    sim = K.KMSimK(inst, st, kind)
    r = len(x) // 2
    pk = sim.evolve(np.array(x[:r])[None, :], list(x[r:]))[0]
    ref = np.zeros_like(pv)
    np.add.at(ref, sim.bit_index_bin, pk)
    return float(np.abs(pv - ref).max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=5)
    a = ap.parse_args()
    insts = C.get_set(C.HERE, K.MODEL, "test", a.n)
    sel_c = TN.sels()[0][f"{K.MODEL}|4"]
    xc = C.ramp(sel_c["dg"], sel_c["db"], 4)
    v = TN.sels()[1][f"{K.MODEL}|4"]["per_lambda"]["0.25gmax"]
    xd = C.ramp(v["dg"], v["db"], 4)
    Lc, Ld = K.layout_c(), K.layout_d()
    rows = []
    for inst, st in insts:
        t0 = time.time()
        row = dict(seed=inst["seed"])
        # c_r4 (tm1) es reszei
        qc = C.circ_c(inst, xc)
        row["c_r4_ring"] = K.cz_ring(qc, Lc)[1]
        row["c_r4_free"] = K.cz_free(qc)
        row["c_nomix_ring"] = K.cz_ring(K.circ(inst, xc, "seq", mix=False), Lc)[1]
        row["c_nomix_free"] = K.cz_free(K.circ(inst, xc, "seq", mix=False))
        row["c_nocost_ring"] = K.cz_ring(K.circ(inst, xc, "seq", cost=False), Lc)[1]
        row["c_nocost_free"] = K.cz_free(K.circ(inst, xc, "seq", cost=False))
        # d_r4 (tm1)
        lam = E.lam_value(inst, 0.25)
        qd = C.circ_d(inst, xd, lam)
        row["d_r4_ring"] = K.cz_ring(qd, Ld)[1]
        row["d_r4_free"] = K.cz_free(qd)
        # keverovaltozatok (azonos rampaval, csak CZ)
        for kind in K.KINDS:
            q = K.circ(inst, xc, kind)
            row[f"{kind}_ring"] = K.cz_ring(q, Lc)[1]
            row[f"{kind}_ring_dlayout"] = K.cz_ring(q, Ld)[1]
            row[f"{kind}_free"] = K.cz_free(q)
            row[f"{kind}_idealdev"] = ideal_check(inst, st, xc, kind)
        # seq kevero a tm1 eredeti aramkorevel egyezik-e
        from qiskit.quantum_info import Statevector
        row["seq_vs_circ_c"] = float(np.abs(np.abs(Statevector(K.circ(inst, xc, "seq")).data) ** 2
                                            - np.abs(Statevector(qc).data) ** 2).max())
        row["time_s"] = time.time() - t0
        rows.append(row)
        print(row, flush=True)
    keys = [k for k in rows[0] if k not in ("seed",)]
    summ = {k: float(np.mean([r[k] for r in rows])) for k in keys}
    out = dict(note="1. lepes bontas; min CZ 10 transpile-seedbol; ring = rogzitett 12-es gyuru a tm1 c/d elrendezessel, "
                    "free = minden-mindennel (utvonalazas nelkul)", rows=rows, mean=summ)
    save_json(K.os.path.join(K.HERE, "bontas.json"), out)
    for k, v in summ.items():
        print(f"{k:24s} {v:10.3g}")


if __name__ == "__main__":
    main()
