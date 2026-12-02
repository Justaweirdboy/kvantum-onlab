"""Context for P(opt)-per-sample numbers: how often does the cheapest classical randomised heuristic hit the optimum per sample?
(a) uniform random start + 1-opt local search (V.local_search), exact over ALL 3^p starts; (b) noisy-sim claims per instance."""
import os, sys, json, glob, itertools, warnings
warnings.simplefilter("ignore")
import numpy as np
from scipy.stats import wilcoxon
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
import d2d_v2 as V, d2d_qaoa as D
R = os.path.join(HERE, "..", "results_v3")
idata = json.load(open(os.path.join(R, "instances.json"), encoding="utf-8"))
fr = json.load(open(os.path.join(R, "fixed_ramp.json"), encoding="utf-8"))["rows"]
for size in ((4, 2), (5, 2), (6, 2)):
    hit, nev, r12, r4 = [], [], [], []
    for i in [q for q in idata["instances"] if (q["p"], q["m"]) == size and q["role"] == "test"]:
        inst = V.inst_from_json(i); opt = i["exact"]["opt"]; p, m = size
        h = []
        for a in itertools.product(range(m + 1), repeat=p):
            la, lc = V.local_search(inst, list(a))
            h.append(lc == opt)
        hit.append(np.mean(h))
        g = lambda r: next(x["p_opt"] for x in fr if (x["p"], x["m"]) == size and x["seed"] == i["seed"] and x["method"] == "cp_seq" and x["select"] == "sel12" and x["r"] == r)
        r12.append(g(12)); r4.append(g(4))
    hit, r12, r4 = map(np.array, (hit, r12, r4))
    print(f"{size}: uniform random start + 1-opt local search reaches the optimum with probability {100*hit.mean():.1f}% per start (min {100*hit.min():.1f}, max {100*hit.max():.1f}) | "
          f"ideal CP ramp r=4 {100*r4.mean():.1f}%, r=12 {100*r12.mean():.1f}% | local search > ramp r=12 on {100*(hit>r12).mean():.0f}% of instances")
nr = sum((json.load(open(f, encoding="utf-8"))["rows"] for f in sorted(glob.glob(os.path.join(R, "hw_noisy*.json")))), [])
def col(c, r, key, dd=True, tag="pinned"):
    return {x["seed"]: x[key] for x in nr if x["config"] == c and x["r"] == r and x["dd"] == dd and x["ring_tag"] == tag}
seeds = sorted(col("cp_seq", 3, "p_opt_raw"))
A = lambda d: np.array([d[s] for s in seeds])
cp3r, cp3p, penr, penp = A(col("cp_seq", 3, "p_opt_raw")), A(col("cp_seq", 3, "p_opt_post")), A(col("pen", 6, "p_opt_raw")), A(col("pen", 6, "p_opt_post"))
w, g0 = A(col("w_only", 0, "p_opt_post")), A(col("gamma0_cp_seq", 1, "p_opt_post"))
print("noisy sim, 10 instances, DD on, pinned ring:")
print(f"  RAW P(opt): cp_seq r=3 {100*cp3r.mean():.2f}% vs pen r=6 {100*penr.mean():.2f}%: CP better on {100*(cp3r>penr).mean():.0f}%, p={wilcoxon(cp3r, penr).pvalue:.4f}")
print(f"  RAW P(opt) of cp_seq r=3 vs the classical no-refusal-random / best-shared-marginal baseline 6.25%: CP above on {100*(cp3r>0.0625).mean():.0f}% of instances (max {100*cp3r.max():.2f}%)")
print(f"  post-selected: pen r=6 vs w_only: pen better on {100*(penp>w).mean():.0f}%, p={wilcoxon(penp, w).pvalue:.4f}; pen r=6 vs gamma0: {100*(penp>g0).mean():.0f}%, p={wilcoxon(penp, g0).pvalue:.4f}; pen post {100*penp.mean():.2f}% vs 6.25% baseline: above on {100*(penp>0.0625).mean():.0f}%")
print(f"  post-selected cp_seq r=3 {100*cp3p.mean():.2f}% vs 6.25%: above on {100*(cp3p>0.0625).mean():.0f}%")
for tag in ("alt_best_disjoint", "alt_median"):
    a = A(col("cp_seq", 3, "p_opt_raw", True, tag)); print(f"  ring {tag}: RAW P(opt) {100*a.mean():.2f}%  feasible {100*A(col('cp_seq', 3, 'feasible_raw', True, tag)).mean():.1f}%")
