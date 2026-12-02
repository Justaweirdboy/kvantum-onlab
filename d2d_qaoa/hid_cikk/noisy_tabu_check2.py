"""A noisy_tabu ervenytelen-osztalyozasanak pontos ellenorzese olyan leszamolhato m >= p esetben, ahol a zajos
alapallapot ervenytelen is lehet (F1, p = 2, m = 9 es p = 3, m = 6; 20-21 bit), ugyanazokkal a zajhuzasokkal.

    python noisy_tabu_check2.py   # -> noisy_tabu_check2.json
"""
import os

import numpy as np

import hc_core as H
import noisy_tabu_check as C

OUT = os.path.join(H.HERE, "noisy_tabu_check2.json")


def main():
    H.set_low_priority()
    out = {}
    for p, m in ((2, 9), (3, 6)):
        inst = H.paper_instance(p, m, 5100, quantised=True)
        f = H.form_oh(inst, H.PAPER_LAMBDA)
        rng = np.random.default_rng(21)
        D = 20
        Z = rng.standard_normal((D, f.T))
        for sg in (0.05, 0.1, 0.2, 0.3):
            ex, tb = [], []
            for d in range(D):
                ex.append(C.exact_class(inst, f, sg, Z[d])[0])
                tb.append(C.tabu_class(inst, f, sg, Z[d], rng, 2000, 20)[0])
            r = dict(agree=float(np.mean([a == b for a, b in zip(ex, tb)])),
                     exact_inv=float(np.mean([a == "inv" for a in ex])), tabu_inv=float(np.mean([b == "inv" for b in tb])))
            out[f"p{p}m{m}|{sg}"] = r
            print(p, m, sg, r, flush=True)
    H.save_json(OUT, out)


if __name__ == "__main__":
    main()
