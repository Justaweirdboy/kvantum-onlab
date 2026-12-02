"""Statikus elemzes: a programozott (zajos / kvantalt) problema alapallapota haromfele felirasban.

    python static_sweep.py --stage main --workers 6      # -> static_results.json (folytathato)
    python static_sweep.py --time-one                    # egy p=6-os peldany idomerese
"""
import argparse
import multiprocessing as mp
import os
import time

import numpy as np

import hc_core as H

OUT = os.path.join(H.HERE, "static_results.json")

STAGES = {
    "main": [("F3", 4, 2), ("F3", 5, 2), ("F3", 6, 2),
             ("F1", 4, 2), ("F1", 5, 2), ("F1", 6, 2),
             ("F2", 2, 1), ("F2", 3, 1), ("F2", 4, 1), ("F2", 5, 1), ("F2", 6, 1), ("F2", 7, 1), ("F2", 8, 1),
             ("F2", 9, 1), ("F2", 10, 1), ("F2", 4, 2), ("F2", 5, 2),
             ("F4", 4, 2), ("F4", 6, 2), ("F4", 8, 2)],
    "p7": [("F1", 7, 2)],
}
GATE_NORM = {("F3", 4), ("F3", 5)}
OH_MAX_BITS = 21


def task_key(fam, p, m, role, seed):
    return f"{fam}|{p}|{m}|{role}|{seed}"


def run_instance(args):
    fam, p, m, role, k = args
    H.set_low_priority()
    t0 = time.time()
    inst = H.get_instances(fam, p, m, role)[k]
    A, c = H.exact_costs(inst)
    opt = float(c.min())
    oa = A[int(np.argmin(c))]
    g = float(inst["gamma"].max())
    sig = H.SIG_RAW if fam == "F2" else H.SIG_STD
    n_oh = p * (m + 1)
    forms = []
    lam_min = kap_min = None
    if n_oh <= OH_MAX_BITS:
        for name, fac in H.LAM_FACS:
            if fam == "F2" and fac is None:
                continue
            forms.append(("OH", name, H.form_oh(inst, H.lam_of(inst, fac))))
        if fam in ("F1", "F2"):
            forms.append(("OH", "cikk16", H.form_oh(inst, H.PAPER_LAMBDA)))
        lam_min = H.min_strength(H.form_oh, inst, c, opt, 0.0, 4 * g)
        forms.append(("OH", "orakulum", H.form_oh(inst, 1.1 * lam_min)))
    if m >= 2:
        for name, fac in H.KAP_FACS:
            forms.append(("DW", name, H.form_dw(inst, fac * g)))
        kap_min = H.min_strength(H.form_dw, inst, c, opt, 0.0, 8 * g)
        forms.append(("DW", "orakulum", H.form_dw(inst, 1.1 * kap_min)))
    else:
        forms.append(("DW", "m1", H.form_dw(inst, g)))     # m = 1: minden allapot ervenyes, a kappa-tag allando
    forms.append(("KO", "-", H.form_ko(inst)))
    norms = ["dwave", "gate"] if (fam, p) in GATE_NORM else ["dwave"]
    res = []
    for fk, name, f in forms:
        for norm in norms:
            nd = 200 if f.n <= 18 else 100
            rng = np.random.default_rng(H.seed_of(fam, p, m, inst["seed"], fk, name, norm))
            r = H.scan(f, c, opt, oa, sig, nd, rng, norm=norm)
            r.update(form=fk, name=name, gs0=H.gs_ground(f, c, opt)["p_opt"])
            res.append(r)
    return task_key(fam, p, m, role, inst["seed"]), dict(
        fam=fam, p=p, m=m, role=role, seed=int(inst["seed"]), opt=opt, gmax=g,
        lam_min=lam_min, kap_min=kap_min, n_assign=int(len(c)), forms=res, wall_s=time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="main")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--time-one", action="store_true")
    a = ap.parse_args()
    if a.time_one:
        t = time.time()
        key, r = run_instance(("F3", 6, 2, "test", 0))
        print(key, f"{time.time() - t:.1f} s", [(x["form"], x["name"], round(x["p_opt"][8], 3)) for x in r["forms"]])
        return
    data = H.load_json(OUT, {})
    tasks = []
    for fam, p, m in STAGES[a.stage]:
        for role in ("selection", "test"):
            insts = H.get_instances(fam, p, m, role)
            for k, inst in enumerate(insts):
                if task_key(fam, p, m, role, inst["seed"]) not in data:
                    tasks.append((fam, p, m, role, k))
    tasks.sort(key=lambda t: -(t[1] * (t[2] + 1)))        # nagyok elore
    print(f"{len(tasks)} feladat, {a.workers} folyamat", flush=True)
    t0 = time.time()
    with mp.Pool(a.workers, initializer=H.set_low_priority) as pool:
        for i, (key, r) in enumerate(pool.imap_unordered(run_instance, tasks)):
            data[key] = r
            if i % 5 == 0 or i == len(tasks) - 1:
                H.save_json(OUT, data)
            print(f"[{time.time() - t0:7.0f} s] {i + 1}/{len(tasks)} {key} {r['wall_s']:.0f} s", flush=True)
    H.save_json(OUT, data)
    print("kesz", flush=True)


if __name__ == "__main__":
    main()
