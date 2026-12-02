"""tm2 kapu (terv_tm2.md): friss peldanyok, M1-josolat a §8 csovezetekkel, ero a kolcsonhatasra.

  python gate_tm2.py --instances
  python gate_tm2.py --pred T2_3      # es kulon folyamatban: --pred L4
  python gate_tm2.py --power
(OMP/OPENBLAS/MKL_NUM_THREADS=1)
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.dont_write_bytecode = True
import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.dirname(HERE)
sys.path.insert(0, TM)
import tm_core as C  # noqa: E402

GATE = os.path.join(HERE, "gate")
ARMS = {"T2_3": [("c", 4), ("d", 4)], "L4": [("c", 3), ("d", 6)]}
N_INST = 43
SEED0 = 6000
BUDGET_S = 26.0
REP = 250e-6
SPAM_SHOTS = ANCHOR_SHOTS = 512
SPAM_DUR_S = 3e-6
ANCHOR_DUR_US = 13.404
SIGMA_EXTRA = 0.0313
SCEN = {"M1": (None, 1.0), "alacsony": ((0.82, 0.62), 0.93), "magas": ((0.91, 0.74), 0.85)}


def instances():
    C.SEED_START = SEED0
    out, logs = [], []
    for m in ARMS:
        n, p = C.SIZES[m]
        insts, fl = C.select_instances_full(n, p, C.M2, 0, N_INST, size=m)
        out += insts
        logs.append(fl)
        C.tlog(f"{m}: tried {fl['tried']}, kept {fl['kept']}, seeds {fl['seed_first']}..{fl['seed_last']}")
    C.save_json(os.path.join(HERE, "instances.json"), dict(config=dict(generator="tm_core.make_instance_full", seed_start=SEED0,
                                                                       n_test=N_INST), filter_log=logs, instances=out))


def pred(model):
    import tm_noisy as NZ
    NZ.ISA = os.path.join(GATE, "isa")
    path = os.path.join(GATE, f"pred_{model}.json")
    d = C.load_json(path) if os.path.exists(path) else dict(meta=dict(note="terv_tm2 kapu, tm_noisy.one (q1)"), rows=[])
    done = {(x["fam"], x["r"], x["seed"]) for x in d["rows"]}
    P = NZ.N8.m1_params()
    for inst, st in C.get_set(HERE, model, "test", N_INST):
        base, opt = NZ.prep(model, inst, st)
        for fam, r in ARMS[model]:
            if (fam, r, inst["seed"]) in done:
                continue
            row = NZ.one(model, fam, r, inst, st, base, opt, P)
            d["rows"].append(row)
            C.save_json(path, d)
            C.tlog(f"{model} {fam} r={r} i{inst['seed']} cz={row['cz']} dur={row['dur_us']} raw={row['p_opt_raw']:.4f} "
                   f"ideal={row['ideal_p_opt']:.4f} sim={row['sim_s']:.0f}s")


def load_rows(model):
    import glob
    out, seen = [], set()
    for p in sorted(glob.glob(os.path.join(GATE, f"pred_{model}*.json"))):
        for x in C.load_json(p)["rows"]:
            k = (x["fam"], x["r"], x["seed"])
            if k not in seen:
                seen.add(k)
                out.append(x)
    return out


def pred_part(k, K):
    """a hatralevo sorok k. resze K kozul (mindket modell), kulon reszfajlba; a sorok determinisztikusak"""
    import tm_noisy as NZ
    NZ.ISA = os.path.join(GATE, f"isa_p{k}")
    jobs = []
    for m in ARMS:
        done = {(x["fam"], x["r"], x["seed"]) for x in load_rows(m)}
        for inst, st in C.get_set(HERE, m, "test", N_INST):
            for fam, r in ARMS[m]:
                if (fam, r, inst["seed"]) not in done:
                    jobs.append((m, inst, st, fam, r))
    mine = jobs[k::K]
    C.tlog(f"part {k}/{K}: {len(mine)} of {len(jobs)} remaining rows")
    P = NZ.N8.m1_params()
    docs = {}
    for m, inst, st, fam, r in mine:
        path = os.path.join(GATE, f"pred_{m}_p{k}.json")
        d = docs.setdefault(m, C.load_json(path) if os.path.exists(path) else dict(meta=dict(note=f"terv_tm2 kapu, part {k}"), rows=[]))
        base, opt = NZ.prep(m, inst, st)
        row = NZ.one(m, fam, r, inst, st, base, opt, P)
        d["rows"].append(row)
        C.save_json(path, d)
        C.tlog(f"{m} {fam} r={r} i{inst['seed']} cz={row['cz']} dur={row['dur_us']} raw={row['p_opt_raw']:.4f} sim={row['sim_s']:.0f}s")


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


def h_km(cz, a, b):
    return math.exp(math.log(a) + (math.log(b) - math.log(a)) * (cz - 282) / (840 - 282))


def welch_power(m1, v1, n1, m2, v2, n2, alpha=0.05):
    from scipy import stats
    se = math.sqrt(v1 / n1 + v2 / n2)
    df = (v1 / n1 + v2 / n2) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
    nc = (m1 - m2) / se
    tc = stats.t.ppf(1 - alpha / 2, df)
    return float(stats.nct.sf(tc, df, nc) + stats.nct.cdf(-tc, df, nc)), float(se), float(df)


def power():
    rows = {m: load_rows(m) for m in ARMS}
    R = {}
    for m, arms in ARMS.items():
        for fam, r in arms:
            R[(m, fam)] = {x["seed"]: x for x in rows[m] if x["fam"] == fam and x["r"] == r}
    seeds = {m: sorted(set(R[(m, "c")]) & set(R[(m, "d")])) for m in ARMS}
    assert all(len(s) == N_INST for s in seeds.values()), {m: len(s) for m, s in seeds.items()}
    # loves: a tenyleges aramkorhosszakbol
    per = sum(x["dur_us"] * 1e-6 + REP for m in ARMS for fam, _ in ARMS[m] for x in R[(m, fam)].values())
    fixed = 2 * SPAM_SHOTS * (SPAM_DUR_S + REP) + ANCHOR_SHOTS * (ANCHOR_DUR_US * 1e-6 + REP)
    shots = 8192
    while billed(fixed + shots * per) > BUDGET_S:
        shots -= 16
    model_s = fixed + shots * per
    out = dict(shots=shots, model_time_s=model_s, billed_s=billed(model_s), n_pubs=4 * N_INST + 3, arms={}, scenarios={})
    for m, arms in ARMS.items():
        for fam, r in arms:
            xs = list(R[(m, fam)].values())
            out["arms"][f"{m}_{fam}_r{r}"] = dict(cz=[min(x["cz"] for x in xs), max(x["cz"] for x in xs)],
                                                   dur_us=float(np.mean([x["dur_us"] for x in xs])),
                                                   m1_mean=float(np.mean([x["p_opt_raw"] for x in xs])),
                                                   ideal_mean=float(np.mean([x["ideal_p_opt"] for x in xs])))
    for sn, (km, hd) in SCEN.items():
        g = {}
        for m in ARMS:
            Pc = np.array([R[(m, "c")][s]["p_opt_raw"] * (1.0 if km is None else h_km(R[(m, "c")][s]["cz"], *km)) for s in seeds[m]])
            Pd = np.array([R[(m, "d")][s]["p_opt_raw"] * hd for s in seeds[m]])
            D = Pc - Pd
            shot = float(np.mean(Pc * (1 - Pc) / shots + Pd * (1 - Pd) / shots))
            g[m] = dict(Pc=float(Pc.mean()), Pd=float(Pd.mean()), delta=float(D.mean()), sd_between=float(D.std(ddof=1)),
                        shot_sd=math.sqrt(shot), var=float(D.var(ddof=1) + shot))
        I = g["L4"]["delta"] - g["T2_3"]["delta"]
        res = dict(groups=g, interaction=I)
        for tag, ex in (("elsodleges", SIGMA_EXTRA), ("tiszta_M1", 0.0)):
            vL, vT = g["L4"]["var"] + ex ** 2, g["T2_3"]["var"] + ex ** 2
            pw, se, df = welch_power(g["L4"]["delta"], vL, N_INST, g["T2_3"]["delta"], vT, N_INST)
            res[tag] = dict(power=pw, se=se, df=df, sigma_L=math.sqrt(vL), sigma_T=math.sqrt(vT))
        out["scenarios"][sn] = res
    p1, p2 = out["scenarios"]["M1"]["elsodleges"]["power"], out["scenarios"]["alacsony"]["elsodleges"]["power"]
    out["gate"] = dict(power_M1=p1, power_low=p2, go=bool(p1 >= 0.70 and p2 >= 0.50))
    C.save_json(os.path.join(HERE, "gate_tm2.json"), out)
    print(f"loves {shots}, modellido {model_s:.2f} s, elszamolt {billed(model_s):.2f} s, pub {out['n_pubs']}")
    for a, v in out["arms"].items():
        print(f"  {a}: CZ {v['cz']}, {v['dur_us']:.1f} us, M1 {100*v['m1_mean']:.2f}%, ideal {100*v['ideal_mean']:.2f}%")
    for sn, res in out["scenarios"].items():
        g = res["groups"]
        print(f"{sn}: Δ_T {100*g['T2_3']['delta']:+.2f}, Δ_L {100*g['L4']['delta']:+.2f}, I {100*res['interaction']:+.2f} pont | "
              f"elsodleges: σ_T {100*res['elsodleges']['sigma_T']:.2f}, σ_L {100*res['elsodleges']['sigma_L']:.2f}, "
              f"SE {100*res['elsodleges']['se']:.2f}, ero {res['elsodleges']['power']:.0%} | tiszta M1: SE {100*res['tiszta_M1']['se']:.2f}, "
              f"ero {res['tiszta_M1']['power']:.0%}")
    print("KAPU:", "GO" if out["gate"]["go"] else "NO-GO", out["gate"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instances", action="store_true")
    ap.add_argument("--pred", choices=list(ARMS))
    ap.add_argument("--power", action="store_true")
    ap.add_argument("--part", type=int, default=None)
    ap.add_argument("--nparts", type=int, default=5)
    a = ap.parse_args()
    if a.part is not None:
        return pred_part(a.part, a.nparts)
    if a.instances:
        instances()
    if a.pred:
        pred(a.pred)
    if a.power:
        power()


if __name__ == "__main__":
    main()
