"""Racskereses + rest minden (p, peldany, csalad, T)-re. Checkpoint: results/gap_<set>_p<p>.json (peldanyonkent)."""
import argparse, json, os, time
from mcmc_core import *
setup()
ap = argparse.ArgumentParser()
ap.add_argument("--set", default="test")           # test | sel
ap.add_argument("--ps", default="3,4,5,6,7")
ap.add_argument("--n", type=int, default=10)
ap.add_argument("--fams", default="a,b,c")
a = ap.parse_args()
os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
seed0 = TEST_SEED0 if a.set == "test" else SEL_SEED0
for p in [int(x) for x in a.ps.split(",")]:
    fn = os.path.join(HERE, "results", f"gap_{a.set}_p{p}.json")
    res = json.load(open(fn)) if os.path.exists(fn) else {}
    for i in range(a.n):
        key = str(seed0 + i)
        if key in res and all(f in res[key] for f in a.fams.split(",")):
            continue
        t0 = time.time()
        inst, c = instance(p, seed0 + i)
        r = res.get(key, {})
        r["sigma"], r["cmin"], r["cmax"] = float(c.std()), float(c.min()), float(c.max())
        red = (p >= 7)
        if "cl" not in r:
            r["cl"] = classical_gaps(c, p, REDUCED_T if red else None)
        for f in a.fams.split(","):
            if f not in r:
                r[f] = gap_block(f, c, p, keep=reduced_keep(f) if red else None, tkeep=REDUCED_T if red else None).tolist()
        res[key] = r
        json.dump(res, open(fn + ".tmp", "w")); os.replace(fn + ".tmp", fn)
        print(a.set, p, i, round(time.time() - t0, 1), flush=True)
