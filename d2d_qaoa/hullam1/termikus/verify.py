#!/usr/bin/env python
"""Checks: P(opt) of the recomputed distributions against the project's stored values (tolerance 1e-9)."""
import os, sys, json, glob
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, PROJ)
import numpy as np
import termikus_core as T
import d2d_v2 as V, d2d_v3 as V3, d2d_scale as S

def load_rows(prefix):
    rows = []
    for f in sorted(glob.glob(os.path.join(HERE, "raw", prefix + "*.json"))):
        rows += json.load(open(f, encoding="utf-8"))["rows"]
    return rows

out = {}
# 1. scale family vs results_scale/scale_m2.json
sc = json.load(open(os.path.join(PROJ, "results_scale", "scale_m2.json"), encoding="utf-8"))
rows = load_rows("scale_p")
mx, n = 0.0, 0
for rw in rows:
    ref = sc["rows"][f"{rw['p']}|{rw['seed']}"]
    for r in T.RS:
        d = abs(rw["depths"][str(r)]["p_opt"] - ref[f"q{r}"]); mx = max(mx, d); n += 1
out["scale_vs_stored"] = dict(n_values=n, max_abs_diff=mx, ok=bool(mx <= 1e-9), n_instances=len(rows))
# 2. v3 12-qubit test instances vs fixed_ramp.json (each row's own dg/db)
fr = json.load(open(os.path.join(PROJ, "results_v3", "fixed_ramp.json"), encoding="utf-8"))["rows"]
fr = {(x["seed"], x["r"]): x for x in fr if x["p"] == 4 and x["method"] == "cp_seq" and x["select"] == "sel12"}
v3rows = load_rows("v3_12q")
idata = V3.load_instances(os.path.join(PROJ, "results_v3"))
mx, n, mxi, ramp_mismatch = 0.0, 0, 0.0, 0
for rw in v3rows:
    ins = [i for i in V3.insts_of(idata, (4, 2), "test", 30) if i["seed"] == rw["seed"]][0]
    inst = V.make_instance_v2(4, 2, rw["seed"])
    mxi = max(mxi, float(np.abs(inst["beta"] - np.array(ins["beta"])).max()), float(np.abs(inst["gamma"] - np.array(ins["gamma"])).max()))
    cp = V3.CP3(inst)
    for r in T.RS:
        ref = fr[(rw["seed"], r)]
        d = abs(rw["depths"][str(r)]["p_opt"] - ref["p_opt"]); mx = max(mx, d); n += 1
        ramp_mismatch += (abs(ref["dg"] - rw["depths"][str(r)]["dg"]) > 0 or abs(ref["db"] - rw["depths"][str(r)]["db"]) > 0)
out["v3_vs_fixed_ramp"] = dict(n_values=n, max_abs_diff=mx, ok=bool(mx <= 1e-9), n_instances=len(v3rows),
                               instance_regen_max_diff=mxi, ramp_mismatch=int(ramp_mismatch))
# 3. independent simulator (d2d_v3.CP3, full assignment list) against the feasible-subspace Sim: whole distribution
mxd = 0.0; cnt = 0
import math
for (p, seed) in [(4, 2000), (6, 2003), (7, 2010), (8, 2001)]:
    inst = V.make_instance_v2(p, 2, seed)
    cp = V3.CP3(inst); sim = S.Sim(inst)
    for r in T.RS:
        dg, db = json.load(open(os.path.join(PROJ, "results_scale", "scale_m2.json")))["ramps"][str(r)]["dg"], json.load(open(os.path.join(PROJ, "results_scale", "scale_m2.json")))["ramps"][str(r)]["db"]
        ls = (np.arange(1, r + 1) - 0.5) / r
        a = cp.evolve((dg * ls)[None, :], db * (1 - ls), "seq")[0]; b = sim.probs(dg, db, r)
        mxd = max(mxd, float(np.abs(a - b).max())); cnt += 1
out["cp3_vs_sim_full_distribution"] = dict(n=cnt, max_abs_diff_P=mxd, ok=bool(mxd <= 1e-9))
json.dump(out, open(os.path.join(HERE, "verify_result.json"), "w", encoding="utf-8"), indent=1)
print(json.dumps(out, indent=1))
