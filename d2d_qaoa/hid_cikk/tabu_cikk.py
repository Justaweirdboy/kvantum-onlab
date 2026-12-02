"""A cikk sajat alapvonala: tabukereses (SAJAT megvalositas, nem a D-Wave TabuSampler) es bitszintu SA a buntetotagos
(one-hot, lambda = 16) QUBO-n, egybites lepesekkel, igy a kenyszersertes is megjelenhet.

    python tabu_cikk.py --selftest
    python tabu_cikk.py --small        # F1 p=4..7, m=2 tesztpeldanyok (a cikk kvantalt beallitasa) -> tabu_small.json
    python tabu_cikk.py --paper-sizes  # a cikk meretei, ahol az optimum ismert (m=1: 2^p leszamolas; m >= p: 0) -> tabu_paper.json
"""
import argparse
import math
import os
import time

import numpy as np

import hc_core as H
import d2d_scale as S  # noqa: E402

SMALL_OUT = os.path.join(H.HERE, "tabu_small.json")
PAPER_OUT = os.path.join(H.HERE, "tabu_paper.json")
BUDGETS = [100, 1000, 10000]
R = 100


def qubo(inst, lam):
    c, h, Q = H.D.build_qubo(inst, penalty=True, lam=lam)
    return c, h, Q + Q.T


def tabu(const, h, Qs, R, budgets, rng, tenure=None):
    """Egybites tabukereses R fuggetlen, veletlen kezdesbol, egyszerre (vektorizalva). Minden lepesben a legjobb nem
    tabu lepes (aspiracio: tabu lepes is, ha uj legjobbat ad), veletlen holtverseny-feloldassal; tabuhossz
    min(20, n/4). Visszaad: a legjobb allapot es energia minden keret-hataron."""
    n = len(h)
    tenure = tenure if tenure is not None else max(1, min(20, n // 4))
    X = rng.integers(0, 2, (R, n)).astype(float)
    F = h[None, :] + X @ Qs
    E = const + X @ h + 0.5 * ((X @ Qs) * X).sum(1)
    best, bestX = E.copy(), X.copy()
    tab = np.zeros((R, n), dtype=np.int64)
    ar = np.arange(R)
    scale = max(np.abs(h).max(), np.abs(Qs).max())
    eps = 1e-12 * scale
    tie = 1e-14 * scale
    out = {}
    for it in range(max(budgets)):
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
        if imp.any():
            best[imp] = E[imp]
            bestX[imp] = X[imp]
        if it + 1 in budgets:
            out[it + 1] = (bestX.copy(), best.copy())
    return out


def sa_bits(const, h, Qs, R, sweeps, rng):
    """Bitszintu SA a neal alapbeallitasahoz hasonlo homersekleti tartommannyal (forro: ln2/max dE, hideg: ln100/min dE),
    geometriai utemezes, szekvencialis sopres. Visszaad: a vegallapot (R x n)."""
    n = len(h)
    absrow = np.abs(Qs).sum(1) + np.abs(h)
    nz = np.concatenate([np.abs(h[h != 0]), np.abs(Qs[Qs != 0])])
    b_hot = math.log(2) / absrow.max()
    b_cold = math.log(100) / nz.min()
    betas = b_hot * (b_cold / b_hot) ** (np.arange(sweeps) / max(1, sweeps - 1))
    X = rng.integers(0, 2, (R, n)).astype(float)
    F = h[None, :] + X @ Qs
    for bt in betas:
        for i in range(n):
            d = (1 - 2 * X[:, i]) * F[:, i]
            acc = (d <= 0) | (rng.random(R) < np.exp(-bt * np.maximum(d, 0)))
            if acc.any():
                sgn = (1 - 2 * X[acc, i])
                X[acc, i] = 1 - X[acc, i]
                F[acc] += sgn[:, None] * Qs[i][None, :]
    return X


def decode(inst, X):
    p, m = inst["p"], inst["m"]
    s = m + 1
    b = X.reshape(len(X), p, s)
    ok = (b.sum(2) == 1).all(1)
    a = b.argmax(2)
    return ok, a


def assign_costs(inst, a):
    p, m, beta, gamma = inst["p"], inst["m"], inst["beta"], inst["gamma"]
    c = np.zeros(len(a))
    for k in range(p):
        c += (a[:, k] == m) * gamma[k]
        for l in range(p):
            if l != k:
                same = (a[:, k] == a[:, l]) & (a[:, k] < m)
                c += same * beta[k, l, np.minimum(a[:, k], m - 1)]
    return c


def score(inst, X, opt):
    ok, a = decode(inst, X)
    c = assign_costs(inst, a)
    isopt = ok & np.isclose(c, opt, rtol=1e-9, atol=1e-15)
    refused = (a == inst["m"]).sum(1)
    return dict(p_opt=float(isopt.mean()), p_valid=float(ok.mean()), any_opt=bool(isopt.any()),
                mean_refused_valid=float(refused[ok].mean()) if ok.any() else None,
                best_valid_cost=float(c[ok].min()) if ok.any() else None)


def selftest():
    inst = H.paper_instance(4, 2, 5100)
    A, c = H.exact_costs(inst)
    const, h, Qs = qubo(inst, 16.0)
    # energia = QUBO-atlo
    rng = np.random.default_rng(0)
    X = rng.integers(0, 2, (50, len(h))).astype(float)
    E = const + X @ h + 0.5 * ((X @ Qs) * X).sum(1)
    ci, hi, Qi = H.D.build_qubo(inst, True, 16.0)
    E2 = H.D.qubo_diag(ci, hi, Qi, X.astype(np.int8))
    ok1 = np.allclose(E, E2)
    out = tabu(const, h, Qs, 20, [200], rng)
    Xb, Eb = out[200]
    Eb2 = const + Xb @ h + 0.5 * ((Xb @ Qs) * Xb).sum(1)
    ok2 = np.allclose(Eb, Eb2)
    sc = score(inst, Xb, c.min())
    ok3 = sc["p_opt"] > 0.9
    Xs = sa_bits(const, h, Qs, 100, 200, rng)
    sc4 = score(inst, Xs, c.min())
    ok4 = sc4["p_opt"] > 0.3 and sc4["p_valid"] > 0.9        # egybites SA a one-hot QUBO-n ~70%-on megreked (gat: lambda)
    print(f"[{'OK ' if ok1 else 'HIBA'}] QUBO-energia; [{'OK ' if ok2 else 'HIBA'}] tabu energia-konyveles; "
          f"[{'OK ' if ok3 else 'HIBA'}] tabu megoldja a kis peldanyt ({sc['p_opt']:.2f}); [{'OK ' if ok4 else 'HIBA'}] SA")
    print("OSSZESEN:", "OK" if (ok1 and ok2 and ok3 and ok4) else "HIBA")


def run_small():
    out = H.load_json(SMALL_OUT, {})
    t0 = time.time()
    for p in (4, 5, 6, 7):
        key = f"F1|p{p}"
        if key in out:
            continue
        rows = []
        for inst in H.get_instances("F1", p, 2, "test"):
            A, c = H.exact_costs(inst)
            opt = float(c.min())
            rng = np.random.default_rng(H.seed_of("small", p, inst["seed"]))
            const, h, Qs = qubo(inst, H.PAPER_LAMBDA)
            tb = tabu(const, h, Qs, R, BUDGETS, rng)
            row = dict(seed=int(inst["seed"]), n_opt=int(np.isclose(c, opt).sum()), n_assign=len(c))
            for bgt in BUDGETS:
                row[f"tabu{bgt}"] = score(inst, tb[bgt][0], opt)
            for sw in (100, 1000):
                row[f"sa_bit{sw}"] = score(inst, sa_bits(const, h, Qs, R, sw, rng), opt)
            # a projekt kiosztasszintu alapvonalai
            C = c.reshape((3,) * p)
            fin, _ = S.ls_table(C)
            row["oneopt"] = float(np.isclose(c[fin], opt).mean())
            bests = S.sa_table(inst, c, rng)
            row["sa_assign"] = float(np.mean(np.isclose(bests, opt)))
            row["random_valid"] = row["n_opt"] / len(c)
            rows.append(row)
        out[key] = rows
        H.save_json(SMALL_OUT, out)
        print(f"{key}: tabu100 {np.mean([r['tabu100']['p_opt'] for r in rows]):.3f}  tabu1000 "
              f"{np.mean([r['tabu1000']['p_opt'] for r in rows]):.3f}  sa_bit1000 {np.mean([r['sa_bit1000']['p_opt'] for r in rows]):.3f} "
              f"[{time.time() - t0:.0f} s]", flush=True)


def run_paper_sizes(seeds=(5100, 5101, 5102, 5103, 5104)):
    out = H.load_json(PAPER_OUT, {})
    t0 = time.time()
    for fam in ("F2", "F1"):
        for m in (1, 10, 19):
            for p in range(2, 20):
                key = f"{fam}|m{m}|p{p}"
                if key in out:
                    continue
                rows = []
                for sd in seeds:
                    inst = H.paper_instance(p, m, sd, quantised=(fam == "F1"))
                    if m == 1:
                        A, c = H.exact_costs(inst)
                        opt, known = float(c.min()), "pontos (2^p leszamolas)"
                        n_ref = int((A[np.argmin(c)] == m).sum())
                    elif m >= p:
                        opt, known, n_ref = 0.0, "0 (m >= p)", 0
                    else:
                        opt, known, n_ref = None, "legjobb ismert", None
                    rng = np.random.default_rng(H.seed_of("paper", fam, m, p, sd))
                    const, h, Qs = qubo(inst, H.PAPER_LAMBDA)
                    tb = tabu(const, h, Qs, 50, BUDGETS, rng)
                    if opt is None:
                        allc = []
                        for bgt in BUDGETS:
                            ok, a = decode(inst, tb[bgt][0])
                            if ok.any():
                                allc.append(assign_costs(inst, a[ok]).min())
                        opt = float(min(allc))
                    row = dict(seed=sd, n=p * (m + 1), opt=opt, known=known, refused_in_opt=n_ref)
                    for bgt in BUDGETS:
                        row[f"tabu{bgt}"] = score(inst, tb[bgt][0], opt)
                    if m == 1:
                        row["sa_bit1000"] = score(inst, sa_bits(const, h, Qs, 50, 1000, rng), opt)
                    rows.append(row)
                out[key] = rows
                H.save_json(PAPER_OUT, out)
                print(f"{key} n={p * (m + 1)}: tabu " + " ".join(
                    f"{b}:{np.mean([r[f'tabu{b}']['p_opt'] for r in rows]):.2f}/{np.mean([r[f'tabu{b}']['p_valid'] for r in rows]):.2f}"
                    for b in BUDGETS) + f"  [{time.time() - t0:.0f} s]", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--small", action="store_true")
    ap.add_argument("--paper-sizes", action="store_true")
    a = ap.parse_args()
    H.set_low_priority()
    if a.selftest:
        selftest()
    if a.small:
        run_small()
    if a.paper_sizes:
        run_paper_sizes()
