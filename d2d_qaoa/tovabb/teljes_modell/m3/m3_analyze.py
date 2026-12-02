"""m3 ideális kiértékelés (terv_m3.md 5. pont). Bemenet: m3/eval_*_*.json és a közös m = 2-es eval_km.json, eval_penbin.json
(csak olvasás, a hashük a kimenetbe kerül). Kimenet: m3/eredmeny_m3_ideal.json + táblák a stdout-ra."""
import sys

sys.dont_write_bytecode = True
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.abspath(os.path.join(HERE, ".."))
RS = [1, 2, 3, 4, 5, 6]
NB, BSEED = 10000, 12345
FLOOR = 1e-12
M3SZ = {"T1_3": (1, 3), "T2_3": (2, 3), "T3_3": (3, 3), "T2_4": (2, 4), "L4": (0, 4), "L5": (0, 5), "L6": (0, 6)}
M2SZ = {"T2_3": (2, 3), "T2_4": (2, 4), "T4_4": (4, 4), "L4": (0, 4), "L5": (0, 5), "L6": (0, 6)}


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def comb_m3(size):
    n, p = M3SZ[size]
    return math.log(2 ** (2 * n + 2 * p) / (3 ** n * 4 ** p))


def comb_m2(size):
    n, p = M2SZ[size]
    return math.log(2 ** (n + 2 * p) / (2 ** n * 3 ** p))


def table(rows, arm, size):
    """{seed: {r: p_opt}}"""
    out = {}
    for x in rows:
        if x["arm"] == arm and x["size"] == size:
            out.setdefault(x["seed"], {})[x["r"]] = x["p_opt"]
    return out


def ell_per_inst(km, pen, offset=0.0):
    """példányonként L_i = mean_r ln(P_km/P_pen) - offset, és mélységenként ℓ̄(r)"""
    seeds = sorted(set(km) & set(pen))
    L = np.array([[math.log(max(km[s][r], FLOOR) / max(pen[s][r], FLOOR)) - offset for r in RS] for s in seeds])
    return L.mean(1), L.mean(0), seeds


def boot1(v):
    rng = np.random.default_rng(BSEED)
    idx = rng.integers(0, len(v), (NB, len(v)))
    b = v[idx].mean(1)
    return float(np.exp(v.mean())), [float(np.exp(np.percentile(b, 2.5))), float(np.exp(np.percentile(b, 97.5)))]


def boot2(a, b):
    """exp(mean a - mean b), a és b függetlenül újramintavételezve"""
    rng = np.random.default_rng(BSEED)
    ia = rng.integers(0, len(a), (NB, len(a)))
    ib = rng.integers(0, len(b), (NB, len(b)))
    d = a[ia].mean(1) - b[ib].mean(1)
    return float(np.exp(a.mean() - b.mean())), [float(np.exp(np.percentile(d, 2.5))), float(np.exp(np.percentile(d, 97.5)))]


def label(rho, ci):
    lab = "NAGYOBB" if ci[0] > 1 else ("KISEBB" if ci[1] < 1 else "NEM DÖNTHETŐ")
    if rho >= 1.25 or rho <= 0.8:
        lab += ", lényeges"
    return lab


def combined(labels):
    base = [x.split(",")[0] for x in labels]
    if all(b == "NAGYOBB" for b in base):
        return "NAGYOBB"
    if all(b == "KISEBB" for b in base):
        return "KISEBB"
    if "NAGYOBB" in base and "KISEBB" in base:
        return "VEGYES"
    return "NEM DÖNTHETŐ"


def main():
    m2km_p, m2pen_p = os.path.join(TM, "eval_km.json"), os.path.join(TM, "eval_penbin.json")
    m2km, m2pen = load(m2km_p)["rows"], load(m2pen_p)["rows"]
    files = {"eval_km.json (m2)": sha(m2km_p), "eval_penbin.json (m2)": sha(m2pen_p)}
    m3 = {}
    for fn in sorted(os.listdir(HERE)):
        if fn.startswith("eval_") and fn.endswith(".json"):
            m3[fn] = load(os.path.join(HERE, fn))["rows"]
            files[fn] = sha(os.path.join(HERE, fn))
    rows3 = [x for v in m3.values() for x in v]
    res = dict(files=files, per_size_m3={}, E1={}, E2={}, E3={}, S1_E1={}, S1_E2={}, S1_E3={}, Q3={}, L_descr={}, S2={},
               lam_check={}, lamA_sens={})

    # m3 ρ_T méretenként (+ S1)
    L3 = {}
    for size in ("T1_3", "T2_3", "T3_3", "T2_4"):
        km, pen = table(rows3, "c3", size), table(rows3, "d3", size)
        if not km or not pen:
            continue
        Li, lr, seeds = ell_per_inst(km, pen)
        Ls, _, _ = ell_per_inst(km, pen, comb_m3(size))
        L3[size] = (Li, Ls)
        rho, ci = boot1(Li)
        rs, cs = boot1(Ls)
        res["per_size_m3"][size] = dict(n=len(seeds), rho=rho, ci=ci, label=label(rho, ci), ell_by_r=[float(x) for x in lr],
                                        rho_S1=rs, ci_S1=cs, label_S1=label(rs, cs), comb=math.exp(comb_m3(size)))
        res["S2"][size] = {str(r): float(np.mean([km[s][r] for s in seeds]) / np.mean([pen[s][r] for s in seeds])) for r in RS}
        lc = [x for x in rows3 if x["arm"] == "d3" and x["size"] == size and x["r"] > 0]
        res["lam_check"][size] = dict(min_feasible=float(np.mean([x["lam_min_feasible"] for x in lc])),
                                      min_is_opt=float(np.mean([x["lam_min_is_opt"] for x in lc])))
    for size in ("T2_3", "T2_4"):                       # kieg. 2. pont: λ = f·A érzékenység (leíró)
        km, penA = table(rows3, "c3", size), table(rows3, "d3A", size)
        if km and penA:
            Li, lr, seeds = ell_per_inst(km, penA)
            Ls, _, _ = ell_per_inst(km, penA, comb_m3(size))
            rho, ci = boot1(Li)
            rs, cs = boot1(Ls)
            res["lamA_sens"][size] = dict(n=len(seeds), rho=rho, ci=ci, label=label(rho, ci), rho_S1=rs, ci_S1=cs,
                                          label_S1=label(rs, cs), ell_by_r=[float(x) for x in lr])
    L2 = {}
    for size in ("T2_3", "T2_4", "T4_4"):
        km, pen = table(m2km, "a=c", size), table(m2pen, "d", size)
        Li, lr, seeds = ell_per_inst(km, pen)
        Ls, _, _ = ell_per_inst(km, pen, comb_m2(size))
        L2[size] = (Li, Ls)
        rho, ci = boot1(Li)
        res.setdefault("per_size_m2", {})[size] = dict(n=len(seeds), rho=rho, ci=ci, ell_by_r=[float(x) for x in lr])

    # E1 (azonos n, p) és E2 (azonos qubitszám)
    for key, a, b, dst, dsts in [("T2_3", "T2_3", "T2_3", "E1", "S1_E1"), ("T2_4", "T2_4", "T2_4", "E1", "S1_E1"),
                                 ("8q m3 T1_3 / m2 T2_3", "T1_3", "T2_3", "E2", "S1_E2"),
                                 ("10q m3 T2_3 / m2 T2_4", "T2_3", "T2_4", "E2", "S1_E2"),
                                 ("12q m3 T3_3 / m2 T4_4", "T3_3", "T4_4", "E2", "S1_E2"),
                                 ("12q m3 T2_4 / m2 T4_4", "T2_4", "T4_4", "E2", "S1_E2"),
                                 ("3 kenyszerregiszter: m3 T3_3 / m2 T2_3", "T3_3", "T2_3", "E3", "S1_E3")]:
        if a not in L3:
            continue
        rho, ci = boot2(L3[a][0], L2[b][0])
        res[dst][key] = dict(rho=rho, ci=ci, label=label(rho, ci))
        rs, cs = boot2(L3[a][1], L2[b][1])
        res[dsts][key] = dict(rho=rs, ci=cs, label=label(rs, cs))
    if len(res["E1"]) == 2:
        res["E1_itelet"] = combined([v["label"] for v in res["E1"].values()])          # nyers: teljes hatás
        res["E1_itelet_S1"] = combined([v["label"] for v in res["S1_E1"].values()])    # elsődleges (terv_m3.md 5. pont)

    # Q3 kódolás (L4, párosítva)
    km, o3 = table(rows3, "c3", "L4"), table(rows3, "o3pen", "L4")
    if km and o3:
        Li, lr, seeds = ell_per_inst(km, o3)
        Ls, _, _ = ell_per_inst(km, o3, math.log(16))
        rho, ci = boot1(Li)
        rs, cs = boot1(Ls)
        lc = [x for x in rows3 if x["arm"] == "o3pen" and x["r"] > 0]
        res["Q3"] = dict(n=len(seeds), rho=rho, ci=ci, label=label(rho, ci), ell_by_r=[float(x) for x in lr], rho_S1=rs, ci_S1=cs,
                         label_S1=label(rs, cs), lam_min_feasible=float(np.mean([x["lam_min_feasible"] for x in lc])),
                         lam_min_is_opt=float(np.mean([x["lam_min_is_opt"] for x in lc])))

    # L leíró
    for size in ("L4", "L5", "L6"):
        km3 = table(rows3, "c3", size)
        km2, pen2 = table(m2km, "a=c", size), table(m2pen, "d", size)
        res["L_descr"][size] = {str(r): dict(m3_c3=float(np.mean([v[r] for v in km3.values()])) if km3 else None,
                                             m2_km=float(np.mean([v[r] for v in km2.values()])),
                                             m2_pen=float(np.mean([v[r] for v in pen2.values()]))) for r in [0] + RS}
    # mélységenkénti átlagok
    res["mean_p_opt"] = {}
    for arm in ("c3", "d3", "o3pen"):
        for size in M3SZ:
            t = table(rows3, arm, size)
            if t:
                res["mean_p_opt"][f"{arm}|{size}"] = {str(r): float(np.mean([v[r] for v in t.values()])) for r in [0] + RS}
    out = os.path.join(HERE, "eredmeny_m3_ideal.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)
    print(json.dumps({k: res[k] for k in ("per_size_m3", "E1", "E1_itelet", "E1_itelet_S1", "E2", "E3", "S1_E1", "S1_E2", "S1_E3", "Q3", "lam_check", "lamA_sens") if k in res},
                     indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
