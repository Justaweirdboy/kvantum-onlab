"""terv3 B: melysegvalasztas gepi korrekcioval, T(4,4), 30 tesztpeldany (leiro).

Bemenet: noisy2_T4_4.json (teszt: c r4, d 0.25gmax r4), noisy2/part_T4_4_terv3_c.json (c r2, r3),
noisy2/part_T4_4_terv3_d.json (d 0.5gmax r2). Kimenet: terv3_B.json.
"""
import json
import math
import os

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))


def load(p):
    with open(os.path.join(HERE, p), encoding="utf-8") as f:
        return json.load(f)["rows"]


rows = [r for r in load("noisy2_T4_4.json") if r["role"] == "test"]
for part in ("noisy2/part_T4_4_terv3_c.json", "noisy2/part_T4_4_terv3_d.json"):
    rows += [r for r in load(part) if r["role"] == "test"]
ARMS = {"c_r2": ("c", None, 2), "c_r3": ("c", None, 3), "c_r4": ("c", None, 4),
        "d_r2": ("d", "0.5gmax", 2), "d_r4": ("d", "0.25gmax", 4)}
data = {}
for name, (fam, lam, r) in ARMS.items():
    sel = {x["seed"]: x for x in rows if x["fam"] == fam and x["lam"] == lam and x["r"] == r}
    data[name] = sel
seeds = sorted(set.intersection(*[set(v) for v in data.values()]))
assert len(seeds) == 30, len(seeds)


def h_exp(cz, h282, h840):
    return math.exp(math.log(h282) + (math.log(h840) - math.log(h282)) * (cz - 282) / (840 - 282))


def h_loglin(cz, h282, h840):
    return h282 + (h840 - h282) * (math.log(cz) - math.log(282)) / (math.log(840) - math.log(282))


KM = {"alacsony": lambda cz: h_exp(cz, 0.82, 0.62), "kozepso": lambda cz: h_exp(cz, 0.88, 0.68),
      "magas": lambda cz: h_exp(cz, 0.91, 0.74), "ln CZ-ben linearis": lambda cz: h_loglin(cz, 0.88, 0.68),
      "lapos 0,68": lambda cz: 0.68}
PEN = {"0,85": 0.85, "0,89": 0.89, "0,93": 0.93}


def arr(name, key="p_opt_raw"):
    return np.array([data[name][s][key] for s in seeds], float)


out = dict(seeds=seeds, m1={}, cz={}, scenarios={})
for a in ARMS:
    out["m1"][a] = dict(mean_raw=float(arr(a).mean()), sd=float(arr(a).std(ddof=1)), valid=float(arr(a, "valid").mean()),
                        ideal=float(arr(a, "ideal_p_opt").mean()))
    out["cz"][a] = [int(min(arr(a, "cz"))), int(max(arr(a, "cz")))]
Pd4 = arr("d_r4")
czs = {a: arr(a, "cz") for a in ARMS}
for kn, kf in KM.items():
    for pn, hd in PEN.items():
        sc = {}
        for c in ("c_r2", "c_r3", "c_r4"):
            hc = np.array([kf(z) for z in czs[c]])
            Pc = hc * arr(c)
            D = Pc - hd * Pd4
            m, se = D.mean(), D.std(ddof=1) / math.sqrt(len(D))
            tc = stats.t.ppf(0.975, len(D) - 1)
            hstar = hd * Pd4.mean() / arr(c).mean()
            sc[c] = dict(h_c_mean=float(hc.mean()), P_hw_c=float(Pc.mean()), P_hw_d4=float(hd * Pd4.mean()),
                         delta=float(m), ci=[float(m - tc * se), float(m + tc * se)], n_pos=int((D > 0).sum()),
                         h_c_breakeven=float(hstar))
        hdr2 = hd * arr("d_r2")
        sc["d_r2_hw"] = float(hdr2.mean())
        out["scenarios"][f"KM {kn} | pen {pn}"] = sc
with open(os.path.join(HERE, "terv3_B.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, indent=1, ensure_ascii=False)
print("M1 (30 teszt):", {a: round(100 * v["mean_raw"], 3) for a, v in out["m1"].items()}, "CZ:", out["cz"])
for k, sc in out["scenarios"].items():
    print(k, " | ".join(f"{c}: Δ {100*v['delta']:+.2f} [{100*v['ci'][0]:+.2f};{100*v['ci'][1]:+.2f}] h*={v['h_c_breakeven']:.2f} hc={v['h_c_mean']:.2f}"
                        for c, v in sc.items() if c.startswith("c_")), f"| d_r2 hw {100*sc['d_r2_hw']:.2f}")
