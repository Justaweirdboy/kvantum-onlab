"""Durva elo-szkenneles: az optimumban elutasitott parok aranya a p-normalt x = gamma/Ibar mentén (rács kitüzesehez)."""
import json
import os

import numpy as np

import nz_common as Z

XS = [0.02, 0.04, 0.06, 0.08, 0.1, 0.13, 0.16, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7, 1.0, 1.5, 2.0]
out = {}
for p in (4, 5, 6, 7, 8):
    for lam in (1.0, 0.0):
        row = []
        for x in XS:
            fr, anyr = [], []
            for i in range(20):
                inst = Z.make_point(p, Z.SEED_SWEEP + i, x, lam)
                c = Z.cost_tensor(inst).ravel()
                io = c <= c.min() + Z.TOL
                rc = Z.refusal_counts(p)[io]
                fr.append(rc.mean() / p)
                anyr.append(rc.min() >= 1)
            row.append((x, float(np.mean(fr)), float(np.mean(anyr))))
        out[f"{p}|{lam}"] = row
        print(p, lam, " ".join(f"{x}:{f:.2f}/{a:.2f}" for x, f, a in row), flush=True)
json.dump(out, open(os.path.join(Z.HERE, "prescan.json"), "w"))
