"""r = 0 kontroll: a tiszta klasszikus EDA (PBIL/CE szorzateloszlason), ugyanaz a frissitesi szabaly es melegindites, mint az IWS-ben.
  v1: a minták a P_t szorzateloszlásból (|W_P> merési eloszlása, QAOA-rétegek nélkül)
  v2: minden mintát 1-opt-tal javítunk (best-improvement, a kiértékelések felszámolva), a javított minták mennek a frissítésbe.
Futtatás: python iws_eda.py --p 4 6 8 10 12 --eps 0.2 0.4 -> res/eda_p{p}_eps{eps}.json"""
import argparse, json, os, time
import numpy as np
import iws_lib as L
from iws_lib import S, V, D
import iws_run as R

HERE = os.path.dirname(os.path.abspath(__file__))


def prod_vec(P):
    v = np.ones(1)
    for l in range(P.shape[0]):
        v = np.kron(v, P[l])
    return v


def sample_idx(P, M, rng):
    p = P.shape[0]
    u = rng.random((M, p))
    cum = np.cumsum(P, axis=1)
    d = (u > cum[None, :, 0]).astype(np.int64) + (u > cum[None, :, 1]).astype(np.int64)
    idx = np.zeros(M, dtype=np.int64)
    for l in range(p):
        idx = idx * 3 + d[:, l]
    return idx


def run_eda(sim, final, steps, P0, T, M, rng, eps, beta_T, polish):
    P = P0.copy(); popt, evs = [], []
    mask = sim.is_opt[final] if polish else sim.is_opt        # a bazis, ahonnan egy minta (javítva) az optimumba jut
    for t in range(T):
        pr = prod_vec(P)
        popt.append(float(pr[mask].sum()))
        samp = sample_idx(P, M, rng)
        if polish:
            ev = int(S.ls_evals(steps[samp], sim.p, 2).sum())
            samp = final[samp]
        else:
            ev = 0
        evs.append(ev)
        P = L.update_P(samp, sim.c, sim.p, eps, R.BETA_T)
    return popt, evs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, nargs="+", required=True)
    ap.add_argument("--eps", type=float, nargs="+", default=[0.2])
    ap.add_argument("--n", type=int, default=20)
    a = ap.parse_args()
    S.V3.set_low_priority()
    for p in a.p:
        M = R.M_OF_P[p]; insts = R.instances_for(p, a.n)
        for eps in a.eps:
            path = os.path.join(HERE, "res", f"eda_p{p}_eps{eps}.json")
            data = dict(meta=dict(p=p, M=M, T=R.T_IT, eps=eps, n=len(insts)), inst={}); t0 = time.time()
            for inst in insts:
                sim = L.WSim(inst); C = S.cost_table(inst); final, steps = S.ls_table(C)
                locmin = np.nonzero(final == np.arange(sim.N))[0]
                worst_idx = int(locmin[np.argmax(sim.c[locmin])]); opt_idx = np.nonzero(sim.is_opt)[0]
                tr = []
                for ty in R.TYPES:
                    for d in range(R.N_DRAW):
                        rng = np.random.default_rng([p, inst["seed"], R.TYPE_ID[ty], d, int(eps * 100)])
                        if ty == "unif": widx, c0 = None, 0
                        elif ty == "ls1opt": widx, c0 = L.ls_index_start(C, final, steps, rng)
                        elif ty == "sa3000": widx, c0 = L.sa_idx(sim, rng, 3000)
                        elif ty == "sa200": widx, c0 = L.sa_idx(sim, rng, 200)
                        elif ty == "rand": widx, c0 = int(rng.integers(sim.N)), 1
                        elif ty == "worst": widx, c0 = worst_idx, 1
                        else: widx, c0 = int(rng.choice(opt_idx)), 0
                        P0 = np.full((p, 3), 1 / 3) if widx is None else L.P_from_assignment(L.digits_of(widx, p), eps)
                        w_opt = False if widx is None else bool(sim.is_opt[widx])
                        for pol in (0, 1):
                            rr = np.random.default_rng([p, inst["seed"], R.TYPE_ID[ty], d, 77, pol, int(eps * 100)])
                            popt, evs = run_eda(sim, final, steps, P0, R.T_IT, M, rr, eps, R.BETA_T, bool(pol))
                            tr.append(dict(type=ty, draw=d, polish=pol, c0=int(c0), warm_opt=w_opt, popt=popt, evs=evs))
                data["inst"][str(inst["seed"])] = tr
            json.dump(data, open(path, "w")); print(f"p={p} eps={eps} KESZ {time.time()-t0:.0f}s", flush=True)

if __name__ == "__main__":
    main()
