"""A peldanykeszlet fuggetlen ellenorzese: (1) a tarolt optimum es kiosztasok a projekt D.assign_cost-javal; (2) az optimum es degeneraltsag
nyers all_costs-szal (p<=12); (3) ujrageneralas a generatorbol (seed, beta, gamma azonos); (4) a beta a make_instance_v2-vel egyezik."""
import json
import os

import numpy as np

import nz_common as Z
import nehezseg_gen as G

OUT = os.path.join(Z.HERE, "peldanykeszlet")
ix = json.load(open(os.path.join(OUT, "index.json"), encoding="utf-8"))
bad = 0
res = {}
for k, v in ix.items():
    p = v["p"]
    worst = dict(opt_dev=0.0, beta_dev=0.0)
    for idx, name in enumerate(v["files"]):
        d = json.load(open(os.path.join(OUT, name + ".json"), encoding="utf-8"))
        inst = dict(p=p, m=2, beta=np.array(d["beta"]), gamma=np.array(d["gamma"]), seed=d["generator"]["seed"])
        # (1)
        for a in d["optimal_assignments"]:
            c = Z.D.assign_cost(inst, list(a))
            worst["opt_dev"] = max(worst["opt_dev"], abs(c - d["optimum"]))
        # (2)
        c = Z.V.all_costs(inst)
        if abs(c.min() - d["optimum"]) > 1e-9 or int((c <= c.min() + 1e-9).sum()) != d["n_optimal"]:
            bad += 1; print("OPT MISMATCH", name)
        ref = [sum(1 for x in a if x == 2) for a in d["optimal_assignments"]]
        if min(ref) != max(ref) or ref[0] != d["rejected_in_optimum"]:
            bad += 1; print("REFUSAL MISMATCH", name)
        # (4)
        b = Z.V.make_instance_v2(p, 2, inst["seed"])["beta"]
        worst["beta_dev"] = max(worst["beta_dev"], float(np.abs(b - inst["beta"]).max()))
        # (3) csak p<=10 (a generate() vegigjatsza a jelolteket; p=12-n a seed-bol kozvetlenul)
        beta, pts, P, gamma, info, C = G.analyse(p, d["generator"]["seed"])
        if not (info["accepted"] and np.array_equal(gamma, inst["gamma"]) and np.array_equal(beta, inst["beta"]) and info["opt"] == d["optimum"]):
            bad += 1; print("REGEN MISMATCH", name)
    res[k] = worst
    print("p", p, worst, flush=True)
# (3b) a generate() a fajlok sorrendjet adja (p=4,6,8: minden index; p>=10: 0. es 29.)
for p in (4, 6, 8, 10, 12):
    for idx in (0, 29):
        inst = G.generate(p, idx)
        if inst["seed"] != json.load(open(os.path.join(OUT, f"d2d_p{p:02d}_i{idx:02d}.json")))["generator"]["seed"]:
            bad += 1; print("GENERATE ORDER MISMATCH", p, idx)
print("HIBAK:", bad)
json.dump(dict(bad=bad, worst=res), open(os.path.join(Z.HERE, "keszlet_ellenorzes.json"), "w"), indent=1)
