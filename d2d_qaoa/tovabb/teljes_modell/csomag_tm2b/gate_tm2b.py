"""tm2b kapu (terv_tm2b.md): regi + friss peldanyok, jobkiosztas, M1-josolat (§8, q1), blokkolt ero.

  python gate_tm2b.py --instances
  python gate_tm2b.py --part k --nparts K      # a hianyzo sorok k. resze
  python gate_tm2b.py --power
(OMP/OPENBLAS/MKL_NUM_THREADS=1)
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.dont_write_bytecode = True
import argparse  # noqa: E402
import glob  # noqa: E402
import math  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.dirname(HERE)
TM2 = os.path.join(TM, "csomag_tm2")
sys.path.insert(0, TM)
sys.path.insert(0, TM2)
import tm_core as C  # noqa: E402
import gate_tm2 as G2  # noqa: E402

GATE = os.path.join(HERE, "gate")
ARMS = G2.ARMS
FRESH_SEED = {"T2_3": 6050, "L4": 6091}
N_PER = 86
BUDGET_JOB_S = 22.0
SCEN = dict(G2.SCEN)
SCEN_DESC = {"csaladtipusu (KM lapos 0,68, pen 0,89)": ("flat", 0.68, 0.89)}


def instances():
    old = C.load_json(os.path.join(TM2, "instances.json"))
    out, logs = [], list(old["filter_log"])
    for m in ARMS:
        n, p = C.SIZES[m]
        C.SEED_START = FRESH_SEED[m]
        fresh, fl = C.select_instances_full(n, p, C.M2, 0, 43, size=m)
        logs.append(dict(fl, note="tm2b friss"))
        grp = [dict(d, origin="tm2") for d in old["instances"] if d["size"] == m] + [dict(d, origin="tm2b_fresh") for d in fresh]
        grp.sort(key=lambda d: d["seed"])
        assert len(grp) == N_PER and len({d["seed"] for d in grp}) == N_PER
        for k, d in enumerate(grp):
            d["job"] = "A" if k % 2 == 0 else "B"
            d["role"] = "test"
        out += grp
        C.tlog(f"{m}: friss {fl['tried']} probalt, {fl['kept']} megtartva ({fl['seed_first']}..{fl['seed_last']})")
    C.save_json(os.path.join(HERE, "instances.json"), dict(config=dict(rule="terv_tm2b: seed szerint, paros k -> A"),
                                                           filter_log=logs, instances=out))


def load_rows(model):
    out, seen = [], set()
    for p in sorted(glob.glob(os.path.join(TM2, "gate", f"pred_{model}*.json")) + glob.glob(os.path.join(GATE, f"pred_{model}*.json"))):
        for x in C.load_json(p)["rows"]:
            k = (x["fam"], x["r"], x["seed"])
            if k not in seen:
                seen.add(k)
                out.append(x)
    return out


def pred_part(k, K):
    import tm_noisy as NZ
    NZ.ISA = os.path.join(GATE, f"isa_p{k}")
    jobs = []
    for m in ARMS:
        done = {(x["fam"], x["r"], x["seed"]) for x in load_rows(m)}
        for inst, st in C.get_set(HERE, m, "test", N_PER):
            for fam, r in ARMS[m]:
                if (fam, r, inst["seed"]) not in done:
                    jobs.append((m, inst, st, fam, r))
    mine = jobs[k::K]
    C.tlog(f"part {k}/{K}: {len(mine)} of {len(jobs)}")
    P = NZ.N8.m1_params()
    docs = {}
    for m, inst, st, fam, r in mine:
        path = os.path.join(GATE, f"pred_{m}_p{k}.json")
        d = docs.setdefault(m, C.load_json(path) if os.path.exists(path) else dict(meta=dict(note=f"terv_tm2b kapu, part {k}"), rows=[]))
        base, opt = NZ.prep(m, inst, st)
        row = NZ.one(m, fam, r, inst, st, base, opt, P)
        d["rows"].append(row)
        C.save_json(path, d)
        C.tlog(f"{m} {fam} r={r} i{inst['seed']} cz={row['cz']} raw={row['p_opt_raw']:.4f} sim={row['sim_s']:.0f}s")


def blocked_power(groups, extra, alpha=0.05):
    """groups[(m, j)] = (mean, var) ; I = 1/2 sum_j (L_j - T_j); SE^2 = 1/4 sum (v/43)"""
    from scipy import stats
    comps = []
    I = 0.0
    for j in ("A", "B"):
        I += 0.5 * (groups[("L4", j)][0] - groups[("T2_3", j)][0])
        for m in ARMS:
            comps.append(0.25 * (groups[(m, j)][1] + extra ** 2) / 43)
    se2 = sum(comps)
    df = se2 ** 2 / sum(c ** 2 / 42 for c in comps)
    se = math.sqrt(se2)
    tc = stats.t.ppf(1 - alpha / 2, df)
    nc = I / se
    return dict(I=I, se=se, df=df, power=float(stats.nct.sf(tc, df, nc) + stats.nct.cdf(-tc, df, nc)))


def power():
    insts = C.load_json(os.path.join(HERE, "instances.json"))["instances"]
    job = {(d["size"], d["seed"]): d["job"] for d in insts}
    R = {}
    for m in ARMS:
        rows = load_rows(m)
        for fam, r in ARMS[m]:
            R[(m, fam)] = {x["seed"]: x for x in rows if x["fam"] == fam and x["r"] == r}
    seeds = {(m, j): sorted(s for (mm, s), jj in job.items() if mm == m and jj == j) for m in ARMS for j in "AB"}
    for (m, j), ss in seeds.items():
        assert len(ss) == 43 and all(s in R[(m, "c")] and s in R[(m, "d")] for s in ss), (m, j)
    fixed = 2 * G2.SPAM_SHOTS * (G2.SPAM_DUR_S + G2.REP) + G2.ANCHOR_SHOTS * (G2.ANCHOR_DUR_US * 1e-6 + G2.REP)
    per = {j: sum(R[(m, fam)][s]["dur_us"] * 1e-6 + G2.REP for m in ARMS for fam, _ in ARMS[m] for s in seeds[(m, j)]) for j in "AB"}
    shots = 8192
    while max(G2.billed(fixed + shots * per[j]) for j in "AB") > BUDGET_JOB_S:
        shots -= 16
    jobs = {j: dict(model_s=fixed + shots * per[j], billed_s=G2.billed(fixed + shots * per[j])) for j in "AB"}
    out = dict(shots=shots, jobs=jobs, billed_total_s=sum(v["billed_s"] for v in jobs.values()), scenarios={})

    def scen(fc, hd):
        groups = {}
        for m in ARMS:
            for j in "AB":
                ss = seeds[(m, j)]
                Pc = np.array([R[(m, "c")][s]["p_opt_raw"] * fc(R[(m, "c")][s]["cz"]) for s in ss])
                Pd = np.array([R[(m, "d")][s]["p_opt_raw"] * hd for s in ss])
                D = Pc - Pd
                shot = float(np.mean(Pc * (1 - Pc) / shots + Pd * (1 - Pd) / shots))
                groups[(m, j)] = (float(D.mean()), float(D.var(ddof=1) + shot))
        res = dict(delta={f"{m}_{j}": groups[(m, j)][0] for m in ARMS for j in "AB"})
        res["elsodleges"] = blocked_power(groups, G2.SIGMA_EXTRA)
        res["tiszta_M1"] = blocked_power(groups, 0.0)
        return res

    for sn, (km, hd) in SCEN.items():
        out["scenarios"][sn] = scen((lambda cz: 1.0) if km is None else (lambda cz, km=km: G2.h_km(cz, *km)), hd)
    for sn, (_, hc, hd) in SCEN_DESC.items():
        out["scenarios"][sn] = scen(lambda cz, hc=hc: hc, hd)
    p1, p2 = out["scenarios"]["M1"]["elsodleges"]["power"], out["scenarios"]["alacsony"]["elsodleges"]["power"]
    out["gate"] = dict(power_M1=p1, power_low=p2, go=bool(p1 >= 0.70 and p2 >= 0.50))
    C.save_json(os.path.join(HERE, "gate_tm2b.json"), out)
    print(f"loves {shots}; job A {jobs['A']['model_s']:.2f} s -> {jobs['A']['billed_s']:.2f} s; job B {jobs['B']['model_s']:.2f} s -> "
          f"{jobs['B']['billed_s']:.2f} s; osszesen {out['billed_total_s']:.2f} s")
    for sn, res in out["scenarios"].items():
        e, t = res["elsodleges"], res["tiszta_M1"]
        print(f"{sn}: I {100*e['I']:+.2f} pont, SE {100*e['se']:.2f}, ero {e['power']:.0%} | tiszta M1: SE {100*t['se']:.2f}, ero {t['power']:.0%}"
              f" | Δ {', '.join(f'{k} {100*v:+.2f}' for k, v in res['delta'].items())}")
    print("KAPU:", "GO" if out["gate"]["go"] else "NO-GO", out["gate"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instances", action="store_true")
    ap.add_argument("--part", type=int)
    ap.add_argument("--nparts", type=int, default=7)
    ap.add_argument("--power", action="store_true")
    a = ap.parse_args()
    if a.instances:
        instances()
    if a.part is not None:
        pred_part(a.part, a.nparts)
    if a.power:
        power()


if __name__ == "__main__":
    main()
