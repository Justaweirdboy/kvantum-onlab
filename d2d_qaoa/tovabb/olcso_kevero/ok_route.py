"""K1: utvonalazas-szkenneles egy tesztpeldanyon (a CZ-szam peldanyfuggetlen): c_r4 (seq), alt1, d_r4; rogzitett sajat
elrendezes es szabad elrendezes, N transpile-seed.  python ok_route.py [--n 200] -> route.json"""
import argparse

import numpy as np

import ok_core as K
from ok_core import C, E, V3, TN, load_json, save_json


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200)
    a = ap.parse_args()
    inst, st = C.get_set(C.HERE, K.MODEL, "test", 1)[0]
    sc = TN.sels()[0][f"{K.MODEL}|4"]
    xc = C.ramp(sc["dg"], sc["db"], 4)
    ra = load_json(K.os.path.join(K.HERE, "ramps.json"))["alt1"]
    xa = C.ramp(ra["dg"], ra["db"], 4)
    v = TN.sels()[1][f"{K.MODEL}|4"]["per_lambda"]["0.25gmax"]
    xd = C.ramp(v["dg"], v["db"], 4)
    rs = load_json(K.os.path.join(K.HERE, "ramps.json"))["star2"]
    xs = C.ramp(rs["dg"], rs["db"], 4)
    arms = {"c_r4": (C.circ_c(inst, xc), K.layout_c()), "alt1": (K.circ(inst, xa, "alt1"), K.layout_c()),
            "star2": (K.circ(inst, xs, "star2"), K.layout_c()),
            "d_r4": (C.circ_d(inst, xd, E.lam_value(inst, 0.25)), K.layout_d())}
    out = dict(seed=inst["seed"], n_seeds=a.n, arms={})
    for name, (qc, lay) in arms.items():
        qm = V3.with_measure(qc)
        res = {}
        for mode, L in (("pinned", lay), ("free", None)):
            czs = [int(V3.transpile_pinned(qm, TN.tgt12(), L, s).count_ops().get("cz", 0)) for s in range(a.n)]
            res[mode] = dict(min=min(czs), p10=float(np.percentile(czs, 10)), median=float(np.median(czs)),
                             min_seeds0_9=min(czs[:10]))
        res["free_alltoall"] = K.cz_free(qc)
        out["arms"][name] = res
        print(name, res, flush=True)
    out["swap_network_bound_note"] = "linearis swap-halozat 12 qubiten: 66 ZZ+SWAP blokk * 3 CZ = 198 CZ/reteg (+ kevero), r=4: 792 + kevero"
    save_json(K.os.path.join(K.HERE, "route.json"), out)


if __name__ == "__main__":
    main()
