"""SA ujrahangolasa p=6,7-re (kivalaszto seedek 3000-3002), majd kiertekeles a teszt peldanyokon (hullam1 rács-konvencio)."""
import json, itertools, sys
from bench_lib import *
setup()
out = {}
for p in (6, 7):
    sel = [instance(p, 3000 + i) for i in range(3)]
    best = None
    for L, T0, T1 in itertools.product((10, 25, 50, 100, 200, 400, 1000), (0.2, 0.4, 0.8, 1.6), (0.02, 0.05, 0.1)):
        if T1 >= T0:
            continue
        vals = []
        for i, (inst, c) in enumerate(sel):
            rng = np.random.default_rng([i, p, L])
            f = sa_first_hit(inst, c, rng, 60, L, T0, T1, 12000)
            fin = np.isfinite(f)
            vals.append(float(f[fin].mean()) if fin.mean() > 0.9 else 1e9)
        m = float(np.exp(np.mean(np.log(vals))))
        if best is None or m < best[0]:
            best = (m, L, T0, T1)
    n = 8 if p == 7 else 10
    ev = []
    for i in range(n):
        inst, c = instance(p, TEST_SEED0 + i)
        rng = np.random.default_rng([TEST_SEED0 + i, p, 17])
        f = sa_first_hit(inst, c, rng, 300, best[1], best[2], best[3], 40000)
        fin = np.isfinite(f)
        ev.append(dict(mean=float(f[fin].mean()), frac=float(fin.mean())))
    out[str(p)] = dict(params=best[1:], sel_gm=best[0], test_gm=float(np.exp(np.mean(np.log([e["mean"] for e in ev])))), test=ev)
    print(p, out[str(p)]["params"], out[str(p)]["sel_gm"], out[str(p)]["test_gm"], min(e["frac"] for e in ev), flush=True)
json.dump(out, open(os.path.join(HERE, "results", "sa_tune.json"), "w"), indent=1)
