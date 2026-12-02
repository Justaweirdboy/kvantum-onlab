"""A noisy_tabu.py ellenorzese.
(a) Leszamolhato m >= p esetben (F1, p = 4, m = 4, 20 bit) UGYANAZOKKAL a zajhuzasokkal a tabu-osztalyozas
    (ervenytelen / optimalis / ervenyes, de nem optimalis) vs a pontos alapallapot (hc_core.scan).
(b) Keret-ellenorzes n = 380-on (F1, p = m = 19, mag 5100): 2000 lepes x 21 kezdes vs 10 000 lepes x 101 kezdes.

    python noisy_tabu_check.py    # -> noisy_tabu_check.json
"""
import os

import numpy as np

import hc_core as H
import noisy_tabu as NT
import tabu_cikk as TB

OUT = os.path.join(H.HERE, "noisy_tabu_check.json")


def classify(inst, X):
    ok, a = TB.decode(inst, X)
    if not ok[0]:
        return "inv"
    return "opt" if np.isclose(TB.assign_costs(inst, a)[0], 0.0, atol=1e-15) else "sub"


def tabu_class(inst, f, sg, z, rng, iters, starts):
    n = f.n
    m, p = inst["m"], inst["p"]
    x_opt = np.zeros(n)
    for k in range(p):
        x_opt[k * (m + 1) + k] = 1
    const, hq, Qs = NT.noisy_qubo(f, sg, z)
    X0 = np.vstack([x_opt[None, :], rng.integers(0, 2, (starts, n))])
    bX, bE = NT.tabu_from(const, hq, Qs, X0, iters, rng, max(1, min(20, n // 4)))
    j = int(np.argmin(bE))
    return classify(inst, bX[j:j + 1]), float(bE[j])


def exact_class(inst, f, sg, z):
    """Pontos alapallapot leszamolassal (darabolva)."""
    s = f.scale("dwave")
    w = f.w() / s + sg * z
    best, bidx = np.inf, None
    N = f.n_states()
    for st in range(0, N, 1 << 16):
        Z, idx = f.chunk_spins(st, min(N, st + (1 << 16)))
        E = f.const / s + f.monomials(Z) @ w
        i = int(E.argmin())
        if E[i] < best:
            best, bidx = float(E[i]), int(idx[i])
    if bidx < 0:
        return "inv", best
    A, c = H.exact_costs(inst)
    return ("opt" if np.isclose(c[bidx], 0.0, atol=1e-15) else "sub"), best


def main():
    H.set_low_priority()
    out = {}
    inst = H.paper_instance(4, 4, 5100, quantised=True)
    f = H.form_oh(inst, H.PAPER_LAMBDA)
    rng = np.random.default_rng(11)
    D = 30
    Z = rng.standard_normal((D, f.T))
    agree = {}
    for sg in NT.SIG:
        ex, tb = [], []
        for d in range(D):
            ce, ee = exact_class(inst, f, sg, Z[d])
            ct, et = tabu_class(inst, f, sg, Z[d], rng, 2000, 20)
            ex.append(ce)
            tb.append(ct)
        agree[str(sg)] = dict(agree=float(np.mean([a == b for a, b in zip(ex, tb)])),
                              exact_inv=float(np.mean([a == "inv" for a in ex])), tabu_inv=float(np.mean([b == "inv" for b in tb])),
                              exact_opt=float(np.mean([a == "opt" for a in ex])), tabu_opt=float(np.mean([b == "opt" for b in tb])))
        print("p4 m4", sg, agree[str(sg)], flush=True)
    out["exact_p4_m4"] = agree
    inst = H.paper_instance(19, 19, 5100, quantised=True)
    f = H.form_oh(inst, H.PAPER_LAMBDA)
    rng = np.random.default_rng(12)
    bud = {}
    for sg in (0.015, 0.02):
        rows = []
        for d in range(5):
            z = rng.standard_normal(f.T)
            c1, e1 = tabu_class(inst, f, sg, z, np.random.default_rng(100 + d), 2000, 20)
            c2, e2 = tabu_class(inst, f, sg, z, np.random.default_rng(200 + d), 10000, 100)
            rows.append(dict(small=c1, big=c2, e_small=e1, e_big=e2))
        bud[str(sg)] = rows
        print("n380", sg, rows, flush=True)
    out["budget_n380"] = bud
    H.save_json(OUT, out)


if __name__ == "__main__":
    main()
