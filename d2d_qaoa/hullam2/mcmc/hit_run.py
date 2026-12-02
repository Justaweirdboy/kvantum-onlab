"""Varhato talalati ido az optimumig (javaslat = 1 koltsegkiertekeles = 1 lovés), egyenletes kezdesbol, tobb T-n."""
import argparse, json, time
from mcmc_core import *
from bench_lib import classical_benchmarks
setup()
ap = argparse.ArgumentParser()
ap.add_argument("--ps", default="3,4,5,6,7")
ap.add_argument("--n", type=int, default=10)
a = ap.parse_args()
TH = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, float("inf")]
fixed = json.load(open(os.path.join(HERE, "results", "fixed.json")))


def hit_over_T(Q, c, is_opt):
    return [hitting_time(mh_P(Q, c, T), is_opt) for T in TH]


for p in [int(x) for x in a.ps.split(",")]:
    fn = os.path.join(HERE, "results", f"hit_p{p}.json")
    res = json.load(open(fn)) if os.path.exists(fn) else {}
    gapres = json.load(open(os.path.join(HERE, "results", f"gap_test_p{p}.json")))
    for i in range(a.n):
        key = str(TEST_SEED0 + i)
        if key in res:
            continue
        t0 = time.time()
        inst, c = instance(p, TEST_SEED0 + i)
        is_opt = c == c.min()
        r = dict(bench=classical_benchmarks(inst, c, TEST_SEED0 + i), TH=TH)
        r["uniform"] = hit_over_T(Q_uniform(p), c, is_opt)
        r["local_unif"] = hit_over_T(Q_local_unif(p), c, is_opt)
        r["local_hb"] = [hitting_time(P_heatbath(c, p, min(T, 1e9)), is_opt) for T in TH]
        for f in ("a", "b", "c"):
            grid = GRID_C if f == "c" else GRID_AB
            cache = {al: Layden(c, p, al) for al in ALPHAS} if f == "c" else None
            if p <= 6:
                todo = list(range(len(grid)))
            else:
                G = np.nan_to_num(np.array(gapres[key][f])[:, :, 1], nan=-1.0)
                todo = sorted(set([fixed[f]["idx"]] + [int(G[:, j].argmax()) for j in range(G.shape[1])]))
            H = {}
            for gi in todo:
                Q = family_Q(f, c, p, grid[gi], cache)
                H[gi] = hit_over_T(Q, c, is_opt)
            r[f"H_{f}"] = {str(k): v for k, v in H.items()}
            r[f"fixed_idx_{f}"] = fixed[f]["idx"]
        res[key] = r
        json.dump(res, open(fn + ".tmp", "w")); os.replace(fn + ".tmp", fn)
        print("hit", p, i, round(time.time() - t0, 1), flush=True)
