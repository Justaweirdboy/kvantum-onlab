"""Sopres: gamma (p-normalt x) x csatorna-aszimmetria (lam) x p; kvantilis valtozat; SA-hangolas; rampa-kontroll.
Hasznalat:  python nz_sweep.py tune|main|quant|ramp|all     (checkpoint: a kesz cellakat kihagyja)"""
import itertools
import json
import os
import sys
import time

import numpy as np

import nz_common as Z

PS = (4, 5, 6, 7, 8)
LAMS = (0.0, 0.5, 1.0)
XS = (0.08, 0.13, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.3)
NINST = 60
QS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)       # literal kvantilis: gamma = a q-kvantilise az I_k-knak
FS = (0.1, 0.2, 0.3, 0.4, 0.5)                           # cel-elutasitasi arany (kalibralt kvantilis)
P = lambda f: os.path.join(Z.HERE, f)


def lj(path, default=None):
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    return default


def sj(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ---------------------------------------------------------------- SA-hangolas (kulon magok: 4000..4019)
def tune():
    out = {}
    f0s, f1s = (0.1, 0.25, 0.5, 1, 2, 4), (0.05, 0.1, 0.2, 0.4, 0.8)
    for p in PS:
        res = {}
        for f0, f1 in itertools.product(f0s, f1s):
            if f1 > f0:
                continue
            v = []
            for x in (0.2, 0.4, 0.6, 0.8):
                for i in range(20):
                    inst = Z.make_point(p, Z.SEED_TUNE + i, x, 1.0)
                    C = Z.cost_tensor(inst)
                    io = C.ravel() <= C.min() + Z.TOL
                    rng = np.random.default_rng([7, p, i, int(x * 100)])
                    v.append(Z.sa_runs(C, io, rng, f0, f1, Z.move_scale(C, rng), R=100))
            res[(f0, f1)] = float(np.mean(v))
        best = max(res, key=res.get)
        out[str(p)] = dict(f0=best[0], f1=best[1], score=res[best], worst=min(res.values()), median=float(np.median(list(res.values()))))
        log("SA tune p", p, out[str(p)])
    sj(P("sa_cfg.json"), out)


def sa_cfg_of(p):
    d = lj(P("sa_cfg.json"))
    return (d[str(p)]["f0"], d[str(p)]["f1"])


# ---------------------------------------------------------------- foso sopres
def run_cells(cells, path, builder, label):
    ramps = Z.load_ramps()
    data = lj(path, dict(rows=[], done=[]))
    done = set(data["done"])
    t0 = time.time()
    for key in cells:
        ks = json.dumps(key)
        if ks in done:
            continue
        p = key[0]
        for i in range(NINST):
            inst, tag = builder(key, i)
            r = Z.metrics(inst, ramps, sa_cfg_of(p), seed_key=1)
            r.update(tag)
            r["i"] = i
            r["seed"] = Z.SEED_SWEEP + i
            data["rows"].append(r)
        data["done"].append(ks)
        sj(path, data)
        log(label, key, f"{len(data['done'])} cella, {time.time() - t0:.0f}s")


def build_main(key, i):
    p, lam, x = key
    return Z.make_point(p, Z.SEED_SWEEP + i, x, lam), dict(variant="main", lam=lam, x=x)


def main_sweep():
    cells = [(p, lam, x) for p in PS for lam in LAMS for x in XS]
    run_cells(cells, P("sweep_main.json"), build_main, "main")


# ---------------------------------------------------------------- kvantilis valtozat
def refusal_energy_table(inst0):
    """E_r: a legolcsobb interferenciakoltseg pontosan r elutasitott parral (gamma=0 koltsegtabla)."""
    p = inst0["p"]
    C = Z.cost_tensor(Z.with_gamma(inst0, 0.0)).ravel()
    rc = Z.refusal_counts(p)
    return np.array([C[rc == r].min() for r in range(p + 1)])


def calibrate_gamma(E, t):
    """Kozos gamma, amelynel az optimum elutasitasszama t (ha t nincs a also konvex burkon: a legkozelebbi csucs); a szakasz kozepe.
    Visszaad: gamma, a burok-csucs (elerheto elutasitasszam)."""
    p = len(E) - 1
    pts = [(r, E[r]) for r in range(p + 1)]
    hull = []
    for q in pts:
        while len(hull) >= 2 and (hull[-1][1] - hull[-2][1]) * (q[0] - hull[-1][0]) >= (q[1] - hull[-1][1]) * (hull[-1][0] - hull[-2][0]) - 1e-12:
            hull.pop()
        hull.append(q)
    rs = [h[0] for h in hull]
    t_eff = min(rs, key=lambda r: (abs(r - t), r))
    j = rs.index(t_eff)
    lo = 0.0 if j == len(hull) - 1 else (hull[j][1] - hull[j + 1][1]) / (hull[j + 1][0] - hull[j][0])
    hi = (hull[j - 1][1] - hull[j][1]) / (hull[j][0] - hull[j - 1][0]) if j > 0 else lo + 1.0
    return 0.5 * (lo + hi), t_eff


def build_quant(key, i):
    p, kind, val = key
    base = Z.base_instance(p, Z.SEED_SWEEP + i)
    I = Z.tot_interference(base)
    if kind == "q":
        g = float(np.quantile(I, val))
        tag = dict(variant="quant_q", q=val, gamma=g)
    else:
        E = refusal_energy_table(base)
        t = max(1, int(round(val * p)))
        t = min(t, p - 2)
        g, t_eff = calibrate_gamma(E, t)
        tag = dict(variant="quant_f", f=val, t_target=t, t_hull=int(t_eff), gamma=g, q_rank=float(np.mean(I <= g)))
    return Z.with_gamma(base, g), tag


def quant_sweep():
    cells = [(p, "q", q) for p in PS for q in QS] + [(p, "f", f) for p in PS for f in FS]
    run_cells(cells, P("sweep_quant.json"), build_quant, "quant")


# ---------------------------------------------------------------- rampa-kontroll (p=5, r=8: ujravalasztott rampa vs rogzitett)
def ramp_control():
    import d2d_scale as S
    ramps = Z.load_ramps()
    out = []
    p, r = 5, 8
    for x in (0.2, 0.6, 1.0):
        sims = [S.Sim(Z.make_point(p, Z.SEED_TUNE + i, x, 1.0)) for i in range(10)]
        sel = S.select_local_recentre(sims, r, ramps[r])
        new = (sel["dg"], sel["db"])
        vals = {"fixed": [], "reselected": []}
        for i in range(NINST):
            inst = Z.make_point(p, Z.SEED_SWEEP + i, x, 1.0)
            sim = S.Sim(inst)
            io = sim.c <= sim.c.min() + Z.TOL
            for nm, (dg, db) in (("fixed", ramps[r]), ("reselected", new)):
                vals[nm].append(float(sim.probs(dg, db, r)[io].sum()))
        rec = dict(p=p, r=r, x=x, ramp_fixed=list(ramps[r]), ramp_new=list(new), q_fixed=vals["fixed"], q_new=vals["reselected"])
        out.append(rec)
        log("ramp", x, ramps[r], new, np.mean(vals["fixed"]), np.mean(vals["reselected"]))
    sj(P("ramp_kontroll.json"), out)


if __name__ == "__main__":
    Z.low_priority()
    cmd = sys.argv[1] if len(sys.argv) > 1 else "all"
    if cmd in ("tune", "all"):
        if not os.path.exists(P("sa_cfg.json")) or cmd == "tune":
            tune()
    if cmd in ("main", "all"):
        main_sweep()
    if cmd in ("quant", "all"):
        quant_sweep()
    if cmd in ("ramp", "all"):
        ramp_control()
