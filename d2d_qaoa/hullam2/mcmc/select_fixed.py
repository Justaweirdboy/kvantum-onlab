"""Rogzitett beallitas: a p=4 kivalaszto peldanyokon (seed 3000..3004) az az (g,b) / (alpha,t), amelyik a T in {0.5,1,2,4}
hofokokon a legnagyobb atlagos log(delta_abs)-ot adja. A tesztpeldanyokon valtozatlanul hasznaljuk."""
import json
from mcmc_core import *
res = json.load(open(os.path.join(HERE, "results", "gap_sel_p4.json")))
out = {}
for f, grid in (("a", GRID_AB), ("b", GRID_AB), ("c", GRID_C)):
    L = []
    for k, r in res.items():
        G = np.array(r[f])[:, 1:, 1]                    # T = 0.5..4, delta_abs
        L.append(np.log(np.maximum(G, 1e-15)))
    m = np.mean(L, axis=(0, 2))
    i = int(m.argmax())
    out[f] = dict(idx=i, params=list(grid[i]), mean_log_delta=float(m[i]), top5=[list(grid[j]) + [float(m[j])] for j in np.argsort(-m)[:5]])
    print(f, out[f])
json.dump(out, open(os.path.join(HERE, "results", "fixed.json"), "w"), indent=1)
