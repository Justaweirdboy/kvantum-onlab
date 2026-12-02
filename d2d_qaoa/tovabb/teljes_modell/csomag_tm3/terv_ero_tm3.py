"""tm3 tervezesi erotabla (a terv_tm3.md elott): a 30 tesztpeldany M1-sorai (tm_noisy2, q1) alapjan, J job es karkeszlet szerint.

Csak olvas: ..\\noisy2_T4_4.json, ..\\noisy2_L6.json, ..\\noisy2\\part_T4_4_terv3_c.json (T4_4 c r=2 tesztsorok).
  python terv_ero_tm3.py --l6-km "c:-:R" --l6-pen "d:LAM:R"   ->  terv_ero_tm3.json + tabla
A friss peldanyok josolata NEM itt keszul; ez csak a J es a karkeszlet rogzitesehez kell (terv_tm3.md).
"""
import argparse
import json
import math
import os

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.dirname(HERE)
REP = 250e-6
SPAM_DUR = 3e-6
ANCHOR_DUR = 13.404e-6
SPAM_SHOTS = ANCHOR_SHOTS = 512
BUDGET = 30.0
SIG_T = 0.0041
SIG_PESS = 0.0062
SCEN = {"M1": ("none", 1.0), "alacsony_loglin": ((0.82, 0.62), 0.93), "csaladtipusu": (0.68, 0.93), "magas": ((0.91, 0.74), 0.85)}


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


def hkm(spec, cz):
    if spec == "none":
        return 1.0
    if isinstance(spec, (int, float)):
        return float(spec)
    a, b = spec
    return math.exp(math.log(a) + (math.log(b) - math.log(a)) * (cz - 282) / (840 - 282))


def rows_of(path, fam, lam, r, role="test"):
    d = json.load(open(path, encoding="utf-8"))
    return {x["seed"]: x for x in d["rows"] if x["fam"] == fam and x.get("lam") == lam and x["r"] == r and x["role"] == role}


def parse(s):
    fam, lam, r = s.split(":")
    return fam, (None if lam == "-" else lam), int(r)


def power(I, comps, alpha=0.05):
    se2 = sum(c for c, _ in comps)
    df = se2 ** 2 / sum(c * c / d for c, d in comps)
    se = math.sqrt(se2)
    tc = stats.t.ppf(1 - alpha / 2, df)
    nc = I / se
    return dict(est=I, se=se, df=df, power=float(stats.nct.sf(tc, df, nc) + stats.nct.cdf(-tc, df, nc)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--l6-km", required=True)
    ap.add_argument("--l6-pen", required=True)
    a = ap.parse_args()
    T = dict(km=rows_of(os.path.join(TM, "noisy2_T4_4.json"), "c", None, 4), pen=rows_of(os.path.join(TM, "noisy2_T4_4.json"), "d", "0.25gmax", 4),
             sh=rows_of(os.path.join(TM, "noisy2", "part_T4_4_terv3_c.json"), "c", None, 2))
    L = dict(km=rows_of(os.path.join(TM, "noisy2_L6.json"), *parse(a.l6_km)), pen=rows_of(os.path.join(TM, "noisy2_L6.json"), *parse(a.l6_pen)))
    for nm, g in (("T", T), ("L", L)):
        for k, v in g.items():
            assert len(v) == 30, (nm, k, len(v))
    sT, sL = sorted(T["km"]), sorted(L["km"])
    arms = {("T", k): (np.array([T[k][s]["p_opt_raw"] for s in sT]), np.array([T[k][s]["cz"] for s in sT]),
                       float(np.mean([T[k][s]["dur_us"] for s in sT]))) for k in T}
    arms.update({("L", k): (np.array([L[k][s]["p_opt_raw"] for s in sL]), np.array([L[k][s]["cz"] for s in sL]),
                            float(np.mean([L[k][s]["dur_us"] for s in sL]))) for k in L})
    PT = 0.5 * (arms[("T", "km")][0].mean() + arms[("T", "pen")][0].mean())
    PL = 0.5 * (arms[("L", "km")][0].mean() + arms[("L", "pen")][0].mean())
    sigL_fac = max(1.0, PL / PT)
    out = dict(inputs=dict(l6_km=a.l6_km, l6_pen=a.l6_pen, P_T=PT, P_L=PL, sigma_extra_T=SIG_T, sigma_extra_L=SIG_T * sigL_fac,
                           arms={f"{g}_{k}": dict(mean_raw=float(v[0].mean()), cz=float(v[1].mean()), dur_us=v[2]) for (g, k), v in arms.items()}),
               table=[])
    print("arms (30 test instances, M1 q1):", json.dumps(out["inputs"]["arms"], indent=0))
    print(f"P_T {100*PT:.3f}%  P_L {100*PL:.3f}%  sigma_extra_L factor {sigL_fac:.3f}")
    for shallow in (False, True):
        n = 34 if shallow else 43
        armsT = ["km", "pen"] + (["sh"] if shallow else [])
        per_shot = n * (sum(arms[("T", k)][2] * 1e-6 + REP for k in armsT) + sum(arms[("L", k)][2] * 1e-6 + REP for k in ("km", "pen")))
        fixed = 2 * SPAM_SHOTS * (SPAM_DUR + REP) + ANCHOR_SHOTS * (ANCHOR_DUR + REP)
        shots = 8192
        while billed(fixed + shots * per_shot) > BUDGET:
            shots -= 16
        bjob = billed(fixed + shots * per_shot)
        for J in range(2, 9):
            row = dict(J=J, shallow=shallow, n_per_job=n, N_per_group=n * J, shots=shots, billed_job_s=bjob, billed_total_s=J * bjob, scen={})
            for sn, (km, pen) in SCEN.items():
                def adj(g, k):
                    p, cz, _ = arms[(g, k)]
                    return p * (np.array([hkm(km, c) for c in cz]) if k in ("km", "sh") else pen)

                def grp(g, k1, k2, sig):
                    p1, p2 = adj(g, k1), adj(g, k2)
                    D = p1 - p2
                    shot = float(np.mean(p1 * (1 - p1) / shots + p2 * (1 - p2) / shots))
                    return float(D.mean()), float(D.var(ddof=1) + shot + sig ** 2)
                res = {}
                for tag, sigT in (("prim", SIG_T), ("pess", SIG_PESS), ("m1", 0.0)):
                    sigL = sigT * sigL_fac
                    mT, vT = grp("T", "km", "pen", sigT)
                    mL, vL = grp("L", "km", "pen", sigL)
                    compsI = [(vT / (J * J * n), n - 1)] * J + [(vL / (J * J * n), n - 1)] * J
                    res[tag] = dict(I=power(mL - mT, compsI), I_half=power(0.5 * (mL - mT), compsI), dT=power(mT, [(vT / (J * J * n), n - 1)] * J),
                                    dL=power(mL, [(vL / (J * J * n), n - 1)] * J))
                    if shallow:
                        m2, v2 = grp("T", "sh", "pen", sigT)
                        ml, vl = grp("T", "sh", "km", sigT)
                        res[tag]["dT2"] = power(m2, [(v2 / (J * J * n), n - 1)] * J)
                        res[tag]["dlen"] = power(ml, [(vl / (J * J * n), n - 1)] * J)
                row["scen"][sn] = res
            out["table"].append(row)
            r = row["scen"]
            low = min(r["alacsony_loglin"]["prim"]["I"]["power"], r["csaladtipusu"]["prim"]["I"]["power"])
            extra = f" | I/2 pow {r['M1']['prim']['I_half']['power']:.2f} (pess {r['M1']['pess']['I_half']['power']:.2f}) | SE dT {100*r['M1']['prim']['dT']['se']:.3f}"
            if shallow:
                extra += (f" | dlen M1 {100*r['M1']['prim']['dlen']['est']:+.3f} csal {100*r['csaladtipusu']['prim']['dlen']['est']:+.3f} "
                         f"SE {100*r['M1']['prim']['dlen']['se']:.3f}")
            print(f"J={J} sh={int(shallow)} n={n} shots={shots} job {bjob:.1f}s tot {J*bjob:.0f}s | I M1 {100*r['M1']['prim']['I']['est']:+.3f} "
                  f"SE {100*r['M1']['prim']['I']['se']:.3f} pow {r['M1']['prim']['I']['power']:.2f} (pess {r['M1']['pess']['I']['power']:.2f}) | "
                  f"low: loglin I {100*r['alacsony_loglin']['prim']['I']['est']:+.3f} pow {r['alacsony_loglin']['prim']['I']['power']:.2f}, "
                  f"csal I {100*r['csaladtipusu']['prim']['I']['est']:+.3f} pow {r['csaladtipusu']['prim']['I']['power']:.2f} -> min {low:.2f} | "
                  f"dT {100*r['M1']['prim']['dT']['est']:+.3f} dL {100*r['M1']['prim']['dL']['est']:+.3f} pow {r['M1']['prim']['dL']['power']:.2f}{extra}")
    named = {}
    for nm, spec in (("hossz", (0.88, 0.68)), ("csalad", 0.68)):
        ps, czs, _ = arms[("T", "sh")]
        pk, czk, _ = arms[("T", "km")]
        named[nm] = float(np.mean(ps * np.array([hkm(spec, c) for c in czs]) - pk * np.array([hkm(spec, c) for c in czk])))
    out["delta_len_named_test"] = named
    print("Delta_len (T, c2 - c4) a tesztpeldanyokon:", {k: f"{100*v:+.3f} pont" for k, v in named.items()})
    json.dump(out, open(os.path.join(HERE, "terv_ero_tm3.json"), "w", encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main()
