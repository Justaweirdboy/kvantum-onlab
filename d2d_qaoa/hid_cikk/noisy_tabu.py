"""Kenyszersertes a cikk meretein: a ZAJOS (befagyasztott Gauss, D-Wave-normalas) OH(lambda = 16) QUBO alapallapota
ervenyes-e, ha m >= p (az optimum 0)? A 2^n ter nem szamolhato vegig, ezert a zajos QUBO-n tabukereses fut (20
veletlen kezdes + az ismert optimumbol indulo kezdes, 2000 lepes). Heurisztika: ha a talalt legjobb ervenytelen
allapot, akkor a zajos alapallapot energiaja legfeljebb ennyi (az optimum biztosan nem alapallapot), de egy meg
melyebb ervenyes allapotot elvileg a tabu elteveszthet.

    python noisy_tabu.py      # -> noisy_tabu.json
"""
import os
import time

import numpy as np

import hc_core as H
import tabu_cikk as TB

OUT = os.path.join(H.HERE, "noisy_tabu.json")
SIG = [0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05, 0.1]
CASES = [("F1", 19, 19), ("F1", 10, 19), ("F1", 10, 10), ("F1", 5, 19), ("F2", 19, 19), ("F2", 10, 19)]
SEEDS = [5100, 5101, 5102]
N_DRAW = 30


def noisy_qubo(form, sig, z):
    """Zajos, normalt Ising -> QUBO (x = (1 - Z)/2): E = c + h'x + x^T Qu x."""
    s = form.scale("dwave")
    nh = len(form.hidx)
    h = form.h / s
    h = h.copy()
    h[form.hidx] += sig * z[:nh]
    Jv = form.jv / s + sig * z[nh:]
    n = form.n
    Jm = np.zeros((n, n))
    Jm[form.ja, form.jb] = Jv
    Jsym = Jm + Jm.T
    hq = -2 * h - 2 * Jsym.sum(1)
    Qs = 4 * Jsym                    # E = const + hq.x + 0.5 x^T Qs x
    const = form.const / s + h.sum() + Jv.sum()
    return const, hq, Qs


def tabu_from(const, h, Qs, X0, n_iter, rng, tenure):
    """Mint tabu_cikk.tabu, de adott kezdoallapotokbol."""
    R, n = X0.shape
    X = X0.astype(float).copy()
    F = h[None, :] + X @ Qs
    E = const + X @ h + 0.5 * ((X @ Qs) * X).sum(1)
    best, bestX = E.copy(), X.copy()
    tab = np.zeros((R, n), dtype=np.int64)
    ar = np.arange(R)
    scale = max(np.abs(h).max(), np.abs(Qs).max())
    eps, tie = 1e-12 * scale, 1e-14 * scale
    for it in range(n_iter):
        d = (1 - 2 * X) * F
        allowed = tab <= it
        asp = (E[:, None] + d) < (best[:, None] - eps)
        cand = np.where(allowed | asp, d, np.inf) + tie * rng.random((R, n))
        i = cand.argmin(1)
        di = d[ar, i]
        xo = X[ar, i].copy()
        X[ar, i] = 1 - xo
        E = E + di
        F = F + Qs[i, :] * (1 - 2 * xo)[:, None]
        tab[ar, i] = it + 1 + tenure
        imp = E < best - eps
        best[imp] = E[imp]
        bestX[imp] = X[imp]
    return bestX, best


def main():
    H.set_low_priority()
    out = H.load_json(OUT, {})
    t0 = time.time()
    for fam, p, m in CASES:
        for sd in SEEDS:
            key = f"{fam}|p{p}|m{m}|{sd}"
            if key in out:
                continue
            inst = H.paper_instance(p, m, sd, quantised=(fam == "F1"))
            f = H.form_oh(inst, H.PAPER_LAMBDA)
            n = f.n
            # ismert optimum (m >= p): pair k -> csatorna k
            a_opt = np.arange(p)
            x_opt = np.zeros(n)
            for k in range(p):
                x_opt[k * (m + 1) + a_opt[k]] = 1
            rng = np.random.default_rng(H.seed_of("noisy_tabu", key))
            Z = rng.standard_normal((N_DRAW, f.T))
            res = {}
            for sg in SIG:
                inval = notopt = 0
                for d in range(N_DRAW):
                    const, hq, Qs = noisy_qubo(f, sg, Z[d])
                    X0 = np.vstack([x_opt[None, :], rng.integers(0, 2, (20, n))])
                    bX, bE = tabu_from(const, hq, Qs, X0, 2000, rng, max(1, min(20, n // 4)))
                    j = int(np.argmin(bE))
                    ok, a = TB.decode(inst, bX[j:j + 1])
                    c = TB.assign_costs(inst, a)[0]
                    if not ok[0]:
                        inval += 1
                    elif not np.isclose(c, 0.0, atol=1e-15):
                        notopt += 1
                res[str(sg)] = dict(p_invalid=inval / N_DRAW, p_valid_subopt=notopt / N_DRAW,
                                    p_opt=1 - (inval + notopt) / N_DRAW)
            out[key] = dict(fam=fam, p=p, m=m, seed=sd, n=n, res=res)
            H.save_json(OUT, out)
            print(key, f"n={n}", " ".join(f"{sg}:{v['p_invalid']:.2f}/{v['p_opt']:.2f}" for sg, v in res.items()),
                  f"[{time.time() - t0:.0f} s]", flush=True)


if __name__ == "__main__":
    main()
