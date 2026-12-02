"""4. lepes (opcionalis): a hardveres mintak CVaR_alpha-ja (alpha = 0,1; 0,25) az idealishoz kepest (Barron es mtsai 2024, arXiv:2312.00733).
Csak az ERVENYES mintakon, koltseg minimalizalasa: CVaR_a = az ervenyes mintak legjobb a-hanyadanak atlagkoltsege (tort hatarsulyal);
relativ: (CVaR - opt)/opt. Az ideal a CP3 (d2d_v3) pontos eloszlasabol, a rogzitett rampaval (ramp_selection.json). Kimenet: adatok/cvar.json."""
import sys
sys.dont_write_bytecode = True
import json
import os

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mk_common as C  # noqa: E402
import d2d_v3 as V3  # noqa: E402  (csak a CP3 szimulator; nem hiv hardvert)

OUT = os.path.join(C.HERE, "adatok")
ALPHAS = (0.1, 0.25)


def cvar_from_pairs(costs, weights, alpha):
    o = np.argsort(costs, kind="stable")
    c, w = np.asarray(costs, float)[o], np.asarray(weights, float)[o]
    tot = w.sum()
    need = alpha * tot
    cum = np.cumsum(w)
    k = int(np.searchsorted(cum, need - 1e-12))
    take = w.copy()
    take[k + 1:] = 0
    take[k] = need - (cum[k - 1] if k > 0 else 0.0)
    return float((c * take).sum() / need)


def sample_cvar(inst, counts, alpha):
    p, m = inst["p"], inst["m"]
    s = m + 1
    costs, ws = [], []
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]
        regs = [b[k * s:(k + 1) * s] for k in range(p)]
        if all(rg.count("1") == 1 for rg in regs):
            costs.append(C.D.assign_cost(inst, [rg.index("1") for rg in regs])); ws.append(n)
    if not ws:
        return None
    return cvar_from_pairs(costs, ws, alpha)


def main():
    insts = C.load_instances()
    rng = np.random.default_rng(C.SEED + 4)
    e3 = json.load(open(C.P("results_v3/ramp_selection.json")))["entries"]["cp_seq|4,2|3"]
    x3 = V3.T.lr_params(e3["dg"], e3["db"], 3)
    out = {}
    checks = []
    for rid, arms in ((6, ["J6_newinst12"]), (7, ["J7_pen_lam12"])):
        jobs = [j for j in C.load_run(rid) if j["arm"] in arms]
        for cfg in ("cp_seq", "pen", "pen_lam0.5gmax", "pen_lamgmax+1", "w_only"):
            for r in (3, 6):
                cs = sorted([c for j in jobs for c in j["circuits"] if c["kind"] == "qaoa" and c["config"] == cfg and c["r"] == r and c["p"] == 4],
                            key=lambda c: c["seed"])
                if not cs or (cfg in ("pen", "w_only") and len(cs) < 2):
                    continue
                if cfg == "cp_seq" and r == 6:
                    continue
                rows = []
                for c in cs:
                    inst = insts[(4, c["seed"])]
                    cps = V3.CP3(inst, inst["st"])
                    opt = inst["opt"]
                    uni = {a: cvar_from_pairs(cps.c, np.ones(cps.N), a) for a in ALPHAS}
                    rec = dict(seed=c["seed"], opt=opt, uni={str(a): (uni[a] - opt) / opt for a in ALPHAS})
                    n_valid_frac = C.counts_metrics(inst, c["counts"])
                    rec["n_valid"] = n_valid_frac["n_valid"]
                    for a in ALPHAS:
                        v = sample_cvar(inst, c["counts"], a)
                        rec[f"hw_{a}"] = None if v is None else (v - opt) / opt
                    if cfg == "cp_seq" and r == 3:
                        pr = cps.probs(x3, "seq")
                        mt = cps.metrics(pr)
                        checks.append(abs(mt["p_opt"] - c["ideal"]["p_opt"]))
                        for a in ALPHAS:
                            rec[f"ideal_{a}"] = (cvar_from_pairs(cps.c, pr, a) - opt) / opt
                    rows.append(rec)
                summ = dict(run=rid, config=cfg, r=r, n=len(rows))
                for a in ALPHAS:
                    hw = np.array([x[f"hw_{a}"] for x in rows if x[f"hw_{a}"] is not None])
                    uni = np.array([x["uni"][str(a)] for x in rows])
                    idx = rng.integers(0, len(hw), (C.N_BOOT, len(hw)))
                    summ[f"hw_{a}"] = float(hw.mean()); summ[f"hw_{a}_ci"] = C.ci(hw[idx].mean(1))
                    summ[f"uni_{a}"] = float(uni.mean())
                    if f"ideal_{a}" in rows[0]:
                        idl = np.array([x[f"ideal_{a}"] for x in rows])
                        summ[f"ideal_{a}"] = float(idl.mean())
                        summ[f"gap_closed_{a}"] = float((uni.mean() - hw.mean()) / (uni.mean() - idl.mean())) if uni.mean() > idl.mean() else None
                out[f"{rid}:{cfg}:r{r}"] = dict(summary=summ, rows=rows)
    out["_check_ideal_p_opt_max_abs_diff"] = float(max(checks)) if checks else None
    json.dump(out, open(os.path.join(OUT, "cvar.json"), "w"), indent=1)
    print("ideal check max |dp_opt|:", out["_check_ideal_p_opt_max_abs_diff"])
    for k, v in out.items():
        if k.startswith("_"):
            continue
        print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v["summary"].items() if a not in ("run",)})


if __name__ == "__main__":
    main()
