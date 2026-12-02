"""Res-soproes: lam=1 az x-racson (p=4..7), lam-szelet x=0.6-nal (p=4..6); checkpoint."""
import json
import os
import time

import numpy as np

import nz_common as Z
import nz_gap as G
import nz_sweep as W

XS_G = W.XS
cells = [(p, 1.0, x, 20) for p in (4, 5, 6) for x in XS_G]
cells += [(7, 1.0, x, 10) for x in (0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0)]
cells += [(p, lam, x, 20) for p in (4, 5, 6) for lam in (0.0, 0.5) for x in (0.3, 0.6)]
path = W.P("sweep_gap.json")
data = W.lj(path, dict(rows=[], done=[]))
done = set(data["done"])
Z.low_priority()
t0 = time.time()
for key in cells:
    ks = json.dumps(key)
    if ks in done:
        continue
    p, lam, x, n = key
    for i in range(n):
        inst = Z.make_point(p, Z.SEED_SWEEP + i, x, lam)
        r = G.min_gap(inst)
        r.update(p=p, lam=lam, x=x, i=i)
        data["rows"].append(r)
    data["done"].append(ks)
    W.sj(path, data)
    W.log("gap", key, f"{len(data['done'])}/{len(cells)}, {time.time() - t0:.0f}s")
