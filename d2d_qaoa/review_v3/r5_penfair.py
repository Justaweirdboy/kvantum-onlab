"""Fairness of the penalty baseline: the v3 rule picks the penalty ramp by the PENALISED energy (per lambda) and only lambda by P(opt).
What does the penalty method reach if (dg, db, lambda) are all chosen by mean P(opt) on the 12-qubit SELECTION set (same grid),
and, symmetrically, what does CP reach under that rule? Evaluated on the 30 TEST instances. Uses V3.Pen3 / CP3 (validated in r1)."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "4"
import ctypes, json, sys, time, warnings
warnings.simplefilter("ignore")
import numpy as np
if os.name == "nt":
    k = ctypes.windll.kernel32; k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
import d2d_v3 as V3, d2d_v2 as V
R = os.path.join(HERE, "..", "results_v3")
idata = V3.load_instances(R); sel = V3.load_json(os.path.join(R, "ramp_selection.json")); fr = V3.rows_of(os.path.join(R, "fixed_ramp.json"))
S = [i for i in idata["instances"] if (i["p"], i["m"]) == (4, 2) and i["role"] == "selection"]
T = [i for i in idata["instances"] if (i["p"], i["m"]) == (4, 2) and i["role"] == "test"]
def grid_popt(sims, kind, r, dgs, dbs, key="p_opt"):
    ls = (np.arange(1, r + 1) - 0.5) / r
    G = np.asarray(dgs)[:, None] * ls[None, :]
    P = np.zeros((len(dgs), len(dbs)))
    for sim in sims:
        bsz = max(1, 32768 // sim.N)
        for j, db in enumerate(dbs):
            for a in range(0, len(G), bsz):
                pr = sim.evolve(G[a:a + bsz], db * (1 - ls), kind)
                P[a:a + bsz, j] += pr[:, sim.is_opt].sum(1)
    return P / len(sims)
t0 = time.time()
for r in (4, 8, 12):
    res = {}
    for method in ("pen", "cp_seq"):
        best = None
        for ln in ([n for n, _ in V.LAMBDA_FACTORS] if method == "pen" else [None]):
            sims = [V3.make_sim(method, V.inst_from_json(i), i["exact"], ln) for i in S]
            st = V3.GRID_STEP[method]
            dgs = np.round(np.arange(st[0], 4.0 + 1e-9, st[0]), 6); dbs = np.round(np.arange(st[1], 1.0 + 1e-9, st[1]), 6)
            P = grid_popt(sims, V3.kind_of(method), r, dgs, dbs)
            a, b = np.unravel_index(P.argmax(), P.shape)
            if best is None or P[a, b] > best[0]:
                best = (float(P[a, b]), float(dgs[a]), float(dbs[b]), ln)
        _, dg, db, ln = best
        tv = []
        for i in T:
            sim = V3.make_sim(method, V.inst_from_json(i), i["exact"], ln)
            tv.append(sim.metrics(sim.probs(V3.ramp(dg, db, r), V3.kind_of(method))))
        ref = np.mean([x["p_opt"] for x in fr if (x["p"], x["m"]) == (4, 2) and x["method"] == method and x["select"] == "sel12" and x["r"] == r])
        e = sel["entries"][f"{method}|4,2|{r}"]
        res[method] = np.mean([x["p_opt"] for x in tv])
        print(f"r={r:2d} {method:7s}: P(opt)-selected ramp dg={dg} db={db} lam={ln} (sel P(opt) {100*best[0]:.2f}%) -> TEST P(opt) {100*res[method]:.2f}% feasible {100*np.mean([x['feasible'] for x in tv]):.1f}% "
              f"| v3 energy-selected: dg={e['dg']} db={e['db']} lam={e['lam_name']} -> TEST {100*ref:.2f}%   [{time.time()-t0:.0f}s]")
        sys.stdout.flush()
    print(f"      ratio CP/penalty under the P(opt) rule: {res['cp_seq']/res['pen']:.1f}x")
