"""terv3 B kiegeszites (utolagos, leiro): sekelyebb KM a 86 tm1-csomagpeldanyon, a gepi meresehez kotve.

M1 a 13. futas kalibraciojaval, a tm1-csomag fordito utjan (pinned layout, ALAP, 16 dt, render8), c r = 2, 3
(es ellenorzeskent c r = 4 nehany peldanyon). A gepen mert d_r4 es c_r4 a 14. futasbol.
  python tm_terv3_B86.py --part k --nparts K
  python tm_terv3_B86.py --analyse
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.dont_write_bytecode = True
import argparse  # noqa: E402
import glob  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PK = os.path.join(HERE, "csomag_tm1")
sys.path.insert(0, PK)
import pkg_tm1 as P  # noqa: E402

OUT = os.path.join(HERE, "terv3_B86")
FETCH14 = os.path.join(PK, "runs", "fetch_dc6nopeq4uuc73abt9b0")


def jobs():
    insts = P.chosen_instances()
    js = [(x, "c", r) for x in insts for r in (2, 3)]
    js += [(x, "c", 4) for x in insts[:3]]                  # ellenorzes a csomag josolatahoz
    return js


def one(idict, fam, r):
    import pkg8
    N = P.m1_run13()
    inst = P.C.inst_from_json(idict)
    qc, qcm = P.T2.logical(inst, P.MODEL, fam, P.LAM if fam == "d" else None, r)
    t, bs, czs = P.V3.transpile_pinned_all(qcm, P.TN.tgt12(), P.layout_of(fam), list(range(10)))
    ops, perm = N.local_ops(t)
    sch = N.C.to_sched(ops, N.cal("run13"))
    full = pkg8.render8(ops, perm, f"{fam}_r{r}__i{idict['seed']}", sch)
    ops2, perm2 = N.extract_full(full)
    pid = N.marginal(N.C.ideal_probs(ops2), perm2)
    assert float(np.abs(pid - P.TN.ideal_vec(qc)).max()) < 1e-6
    q, info = N.sim_m1(ops2, perm2, "run13", N.m1_params())
    pv = N.marginal(q, perm2)
    oi = P.opt_indices(idict)
    ok = P.valid_mask()
    return dict(seed=idict["seed"], fam=fam, r=r, cz=int(min(czs)), dur_us=float(info["dur_us"]), p_opt_raw=float(pv[oi].sum()),
                valid=float(pv[ok].sum()), ideal_p_opt=float(pid[oi].sum()))


def run_part(k, K):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"part_{k}.json")
    d = json.load(open(path, encoding="utf-8")) if os.path.exists(path) else dict(rows=[])
    done = {(x["seed"], x["fam"], x["r"]) for x in d["rows"]}
    mine = jobs()[k::K]
    for idict, fam, r in mine:
        if (idict["seed"], fam, r) in done:
            continue
        t0 = time.time()
        row = one(idict, fam, r)
        d["rows"].append(row)
        json.dump(d, open(path, "w", encoding="utf-8"), indent=1)
        print(time.strftime("[%H:%M:%S]"), f"i{row['seed']} {fam} r={r} cz={row['cz']} raw={row['p_opt_raw']:.4f} [{time.time()-t0:.0f}s]", flush=True)


def h_exp(cz, a, b):
    return math.exp(math.log(a) + (math.log(b) - math.log(a)) * (cz - 282) / (840 - 282))


def h_loglin(cz, a, b):
    return a + (b - a) * (math.log(cz) - math.log(282)) / (math.log(840) - math.log(282))


def analyse():
    from scipy import stats
    rows = {}
    for p in glob.glob(os.path.join(OUT, "part_*.json")):
        for x in json.load(open(p, encoding="utf-8"))["rows"]:
            rows[(x["seed"], x["fam"], x["r"])] = x
    pred = json.load(open(os.path.join(PK, "predictions_tm1.json"), encoding="utf-8"))["per_circuit"]
    hw = json.load(open(os.path.join(FETCH14, "eredmeny_tm1.json"), encoding="utf-8"))["per_circuit"]
    seeds = [x["seed"] for x in P.chosen_instances()]
    chk = [(s, rows[(s, "c", 4)]["p_opt_raw"], pred[f"c_r4__i{s}"]["M1"]["p_opt_raw"]) for s in seeds if (s, "c", 4) in rows]
    m1 = {r: np.array([rows[(s, "c", r)]["p_opt_raw"] for s in seeds]) for r in (2, 3)}
    m1[4] = np.array([pred[f"c_r4__i{s}"]["M1"]["p_opt_raw"] for s in seeds])
    cz = {r: np.array([rows[(s, "c", r)]["cz"] for s in seeds]) for r in (2, 3)}
    cz[4] = np.full(len(seeds), 840)
    hw_c4 = np.array([hw[f"c_r4__i{s}"]["p_opt_raw"] for s in seeds])
    hw_d4 = np.array([hw[f"d_r4__i{s}"]["p_opt_raw"] for s in seeds])
    h840 = float(hw_c4.mean() / m1[4].mean())
    out = dict(check_c_r4=chk, h840_measured=h840, m1_mean={r: float(v.mean()) for r, v in m1.items()},
               cz={r: sorted(set(int(c) for c in v)) for r, v in cz.items()}, hw_mean=dict(c_r4=float(hw_c4.mean()), d_r4=float(hw_d4.mean())),
               breakeven={r: float(hw_d4.mean() / m1[r].mean()) for r in (2, 3, 4)}, scenarios={})
    KM = {"alacsony (0,82 -> mert)": lambda z: h_exp(z, 0.82, h840), "kozepso (0,88 -> mert)": lambda z: h_exp(z, 0.88, h840),
          "magas (0,91 -> mert)": lambda z: h_exp(z, 0.91, h840), "ln CZ-ben linearis (0,88 -> mert)": lambda z: h_loglin(z, 0.88, h840),
          "lapos (mert)": lambda z: h840}
    for kn, f in KM.items():
        sc = {}
        for r in (2, 3):
            Pc = np.array([f(z) for z in cz[r]]) * m1[r]
            D = Pc - hw_d4
            se = D.std(ddof=1) / math.sqrt(len(D))
            tc = stats.t.ppf(0.975, len(D) - 1)
            sc[f"c_r{r}"] = dict(h=float(np.mean([f(z) for z in cz[r]])), P_hw=float(Pc.mean()), delta=float(D.mean()),
                                 ci=[float(D.mean() - tc * se), float(D.mean() + tc * se)])
        out["scenarios"][kn] = sc
    D4 = hw_c4 - hw_d4
    out["measured_c4_minus_d4"] = float(D4.mean())
    json.dump(out, open(os.path.join(HERE, "terv3_B86.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print("ellenorzes c r4 (uj ut vs csomag):", [(s, round(a, 5), round(b, 5)) for s, a, b in chk])
    print(f"h840 mert = {h840:.3f}; M1 c: r2 {100*m1[2].mean():.3f}%, r3 {100*m1[3].mean():.3f}%, r4 {100*m1[4].mean():.3f}%; CZ {out['cz']}")
    print(f"gepen: c_r4 {100*hw_c4.mean():.3f}%, d_r4 {100*hw_d4.mean():.3f}%; kiegyenlito h*: " +
          ", ".join(f"r{r} {v:.2f}" for r, v in out["breakeven"].items()))
    for kn, sc in out["scenarios"].items():
        print(kn, " | ".join(f"{c}: h {v['h']:.2f}, P {100*v['P_hw']:.2f}%, Δ {100*v['delta']:+.2f} [{100*v['ci'][0]:+.2f}; {100*v['ci'][1]:+.2f}]"
                              for c, v in sc.items()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", type=int)
    ap.add_argument("--nparts", type=int, default=4)
    ap.add_argument("--analyse", action="store_true")
    a = ap.parse_args()
    if a.part is not None:
        run_part(a.part, a.nparts)
    if a.analyse:
        analyse()


if __name__ == "__main__":
    main()
