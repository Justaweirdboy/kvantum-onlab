"""CZ-pilot a terv hash-elese elott: a 12 qubites kingstoni gyurun (FakeKingston target), szabad SABRE-elrendezes, 6 transpile-seed,
pilot-seedeken (900001-tol, a vizsgalattol diszjunkt). Csak CZ, melyseg, idotartam; P(opt) nem. Kimenet: m3/pilot_cz.json"""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402
import time  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m3_core as M  # noqa: E402
from m3_core import C, V3, np  # noqa: E402
import tm_noisy as TN  # noqa: E402

M.SIZES3.update({"T1_3": (1, 3), "T1_4": (1, 4)})
SIZES = sys.argv[1].split(",") if len(sys.argv) > 1 else ["T1_3", "L4", "T2_3", "L5", "T3_3", "T2_4", "L6"]


def cz_of(qc):
    qm = V3.with_measure(qc)
    best = None
    for s in range(6):
        t = V3.transpile_pinned(qm, TN.tgt12(), None, s)
        cz = int(t.count_ops().get("cz", 0))
        if best is None or cz < best[0]:
            best = (cz, t)
    t = best[1]
    try:
        H = V3.H
        dur = float(H.circuit_duration_s(V3.embed(t, TN.ring(), H.get_fake().target.num_qubits)) * 1e6)
    except Exception:  # noqa: BLE001
        dur = None
    return best[0], dur


def main():
    path = os.path.join(M.HERE, "pilot_cz.json")
    d = M.load_json(path) if os.path.exists(path) else dict(rows=[], zero_opt=[])
    for size in SIZES:
        n, p = M.SIZES3[size]
        inst = C.make_instance_full(n, p, 3, 900001)
        lam = 0.75 * float(np.max(inst["gamma"]))
        for r in (1, 2):
            x = C.ramp(1.0, 0.3, r)
            for arm, qc in (("c3", M.circ_c3(inst, x)), ("d3", M.circ_d3(inst, x, lam))):
                if n == 0 and arm == "d3":
                    continue
                t0 = time.time()
                cz, dur = cz_of(qc)
                row = dict(size=size, arm=arm, r=r, nq=M.nq3(n, p), cz=cz, dur_us=dur, n_terms=len(M.terms_of(M.cost_diag3(inst), M.nq3(n, p))[0]),
                           t_s=time.time() - t0)
                d["rows"].append(row)
                M.save_json(path, d)
                print(row, flush=True)
    # p <= 2: a 0-koltsegu optimum aranya (strukturalis allitas ellenorzese, 20 pilot-seed)
    for size, (n, p) in (("T2_2", (2, 2)), ("T4_2", (4, 2))):
        z = [C.exact_stats_full(C.make_instance_full(n, p, 3, 900100 + s))["opt"] == 0 for s in range(20)]
        d["zero_opt"].append(dict(size=size, frac_opt_zero=float(np.mean(z))))
    M.save_json(path, d)
    print(d["zero_opt"])


if __name__ == "__main__":
    main()
