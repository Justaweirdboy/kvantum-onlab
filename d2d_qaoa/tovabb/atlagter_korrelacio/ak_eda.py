"""2b: fa-alapu EDA (Chow-Liu, MIMIC) kvantumretegek nelkul, az IWS-QAOA hianyzo klasszikus kontrollja.
Ugyanazok a peldanyok (iws_run.instances_for), M, T, eps, beta_T, huzasok es Boltzmann-sulyozas, mint az IWS-ben es az
r = 0 EDA-ban (iws_eda.py). A szorzat-EDA az eredeti mintavevovel es RNG-vel fut, igy a tarolt palyakat pontosan vissza kell adnia.

    python ak_eda.py --p 4 6 8 10 12 --eps 0.2 0.02 --T 30
Kimenet: eda_p{p}_eps{eps}.json."""
import argparse
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ak_lib as A  # noqa: E402
import numpy as np  # noqa: E402

IWS = os.path.join(A.PROJ, "hullam2", "iws_qaoa")
sys.path.insert(0, IWS)
import iws_lib as L  # noqa: E402
import iws_run as R  # noqa: E402
import iws_eda as E0  # noqa: E402   (csak fuggvenyek: prod_vec, sample_idx, run_eda; a main() nem fut)

S = A.S
MODELS = ("prod", "cl", "mimic")
MODEL_ID = {"prod": 0, "cl": 1, "mimic": 2}


def weights(samp, c, beta_T):
    C = c[samp]
    d = C.max() - C.min()
    w = np.exp(-beta_T * (C - C.min()) / d) if d > 0 else np.ones_like(C)
    return w / w.sum()


def fit(samp, c, p, eps, beta_T, kind):
    """Sulyozott fa/lanc. Visszaad (root, root_marg, edges, conds) ; conds[(a,b)] (3,3): P(x_b | x_a), vagva [eps/2, 1-eps]."""
    w = weights(samp, c, beta_T)
    dig = L.idx_digits(samp, p)
    m1 = np.stack([np.bincount(dig[:, l], weights=w, minlength=3) for l in range(p)])
    m2 = {}
    for k in range(p):
        for l in range(k + 1, p):
            m2[(k, l)] = np.bincount(dig[:, k] * 3 + dig[:, l], weights=w, minlength=9).reshape(3, 3)
    if kind == "cl":
        edges, _ = A.chow_liu_edges(m1, m2, p)
        root = 0
    else:   # MIMIC: legkisebb entropia, utana mindig a legkisebb felteteles entropia az elozohoz kepest
        def H(v):
            v = v[v > 0]
            return float(-(v * np.log(v)).sum())
        root = int(np.argmin([H(m1[k]) for k in range(p)]))
        chain, edges = [root], []
        while len(chain) < p:
            a = chain[-1]
            cand = [b for b in range(p) if b not in chain]
            hc = [H(A.pair_of(m2, a, b).ravel()) - H(m1[a]) for b in cand]
            b = cand[int(np.argmin(hc))]
            edges.append((a, b))
            chain.append(b)
    conds = {}
    for a, b in edges:
        J = A.pair_of(m2, a, b)
        rows = np.where(m1[a][:, None] > 0, J / np.maximum(m1[a][:, None], 1e-300), m1[b][None, :])
        conds[(a, b)] = L.clamp_norm(rows, eps)
    rm = L.clamp_norm(m1[root][None, :], eps)[0]
    return root, rm, edges, conds


def sample_tree(model, M, p, rng):
    root, rm, edges, conds = model
    x = np.zeros((M, p), dtype=np.int64)
    u = rng.random(M)
    cum = np.cumsum(rm)
    x[:, root] = (u > cum[0]).astype(np.int64) + (u > cum[1]).astype(np.int64)
    for a, b in edges:
        cm = np.cumsum(conds[(a, b)], axis=1)[x[:, a]]
        u = rng.random(M)
        x[:, b] = (u > cm[:, 0]).astype(np.int64) + (u > cm[:, 1]).astype(np.int64)
    idx = np.zeros(M, dtype=np.int64)
    for l in range(p):
        idx = idx * 3 + x[:, l]
    return idx


def popt_model(model, opt_dig):
    root, rm, edges, conds = model
    q = 0.0
    for o in opt_dig:
        v = rm[o[root]]
        for a, b in edges:
            v *= conds[(a, b)][o[a], o[b]]
        q += v
    return float(q)


def table_model(model, p):
    root, rm, edges, conds = model
    sh = [1] * p
    sh[root] = 3
    Lg = np.broadcast_to(np.log(rm).reshape(sh), (3,) * p).copy()
    for a, b in edges:
        sh = [1] * p
        sh[a] = 3
        sh[b] = 3
        lc = np.log(conds[(a, b)])
        Lg += (lc if a < b else lc.T).reshape(sh)
    return np.exp(Lg.ravel())


def run_tree(sim, final, steps, opt_dig, T, M, rng, eps, beta_T, polish, kind):
    p = sim.p
    model = (0, np.full(3, 1 / 3), [(0, b) for b in range(1, p)], {(0, b): np.full((3, 3), 1 / 3) for b in range(1, p)})
    popt, evs = [], []
    basin = sim.is_opt[final]
    for t in range(T):
        if polish:
            popt.append(float(table_model(model, p)[basin].sum()))
        else:
            popt.append(popt_model(model, opt_dig))
        samp = sample_tree(model, M, p, rng)
        if polish:
            evs.append(int(S.ls_evals(steps[samp], p, 2).sum()))
            samp = final[samp]
        else:
            evs.append(0)
        model = fit(samp, sim.c, p, eps, beta_T, kind)
    return popt, evs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, nargs="+", required=True)
    ap.add_argument("--eps", type=float, nargs="+", default=[0.2, 0.02])
    ap.add_argument("--T", type=int, default=30)
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--out", default=HERE)
    a = ap.parse_args()
    A.low_priority()
    for p in a.p:
        M = R.M_OF_P[p]
        insts = R.instances_for(p, a.n)
        for eps in a.eps:
            path = os.path.join(a.out, f"eda_p{p}_eps{eps}.json")
            data = dict(meta=dict(p=p, M=M, T=a.T, eps=eps, beta_T=R.BETA_T, n=len(insts), n_draw=R.N_DRAW, models=MODELS), inst={})
            t0 = time.time()
            for inst in insts:
                sim = L.WSim(inst)
                C = S.cost_table(inst)
                final, steps = S.ls_table(C)
                opt_dig = L.idx_digits(np.nonzero(sim.is_opt)[0], p)
                tr = []
                for d in range(R.N_DRAW):
                    for pol in (0, 1):
                        # szorzat: az iws_eda.run_eda pontosan, az eredeti RNG-maggal
                        rr = np.random.default_rng([p, inst["seed"], R.TYPE_ID["unif"], d, 77, pol, int(eps * 100)])
                        P0 = np.full((p, 3), 1 / 3)
                        po, ev = E0.run_eda(sim, final, steps, P0, a.T, M, rr, eps, R.BETA_T, bool(pol))
                        tr.append(dict(model="prod", draw=d, polish=pol, popt=po, evs=ev))
                        for kind in ("cl", "mimic"):
                            rr = np.random.default_rng([p, inst["seed"], R.TYPE_ID["unif"], d, 77, pol, int(eps * 100), MODEL_ID[kind]])
                            po, ev = run_tree(sim, final, steps, opt_dig, a.T, M, rr, eps, R.BETA_T, bool(pol), kind)
                            tr.append(dict(model=kind, draw=d, polish=pol, popt=po, evs=ev))
                data["inst"][str(inst["seed"])] = dict(n_opt=int(sim.is_opt.sum()), traj=tr)
            A.save(path, data)
            print(f"p={p} eps={eps} KESZ {time.time()-t0:.0f}s", flush=True)
    print("KESZ", flush=True)


if __name__ == "__main__":
    main()
