"""1. resz: pontos KM-QAOA (r = 12, 32, 64), atlagter-QAOA es Potts-MFA (D = k*r melysegek), mindegyik ugyanazzal a
kozos log-racs keresovel hangolva a kivalaszto peldanyokon (E: <C>/<C>_W, elsodleges; Q: P(opt), masodlagos), a teszten merve.

    python ak_part1.py --method exact --p 12 --depths 64
    python ak_part1.py --method mf --p 6 8 10 12
    python ak_part1.py --method mfa --p 6 8 10 12
Kimenet: part1_{method}_p{p}.json (melysegenkent ellenorzopont)."""
import argparse
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ak_lib as A  # noqa: E402
import numpy as np  # noqa: E402

DEPTHS_MF = sorted({int(round(k * r)) for k in A.KS for r in A.RS_EXACT})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, choices=["exact", "mf", "mfa"])
    ap.add_argument("--p", type=int, nargs="+", required=True)
    ap.add_argument("--depths", type=int, nargs="+", default=None)
    ap.add_argument("--out", default=HERE)
    a = ap.parse_args()
    A.low_priority()
    ramps = A.load(os.path.join(A.PROJ, "results_scale", "scale_m2.json"))["ramps"]
    for p in a.p:
        depths = a.depths or (list(A.RS_EXACT) if a.method == "exact" else DEPTHS_MF)
        path = os.path.join(a.out, f"part1_{a.method}_p{p}.json")
        data = A.load(path) if os.path.exists(path) else dict(meta=dict(p=p, method=a.method, sel=A.SEL, test=A.TEST), depth={})
        sel = [A.Prob(A.load_hard(p, i)) for i in A.SEL]
        test = [A.Prob(A.load_hard(p, i)) for i in A.TEST]
        data["meta"]["test_n_optimal"] = [pr.inst["n_optimal"] for pr in test]
        data["meta"]["test_basin_1opt"] = [pr.inst["basin"] for pr in test]
        data["meta"]["test_names"] = [pr.inst["name"] for pr in test]
        for D in depths:
            if str(D) in data["depth"]:
                continue
            t0 = time.time()
            if a.method == "exact":
                evs, evt, grid = A.eval_exact(sel, D), A.eval_exact(test, D), A.GRID_QAOA
            elif a.method == "mf":
                evs, evt, grid = A.eval_mf(sel, D), A.eval_mf(test, D), A.GRID_QAOA
            else:
                evs, evt, grid = A.eval_mfa(sel, D), A.eval_mfa(test, D), A.GRID_MFA
            res, cache = A.log_search(evs, grid["x0"], grid["y0"], grid["fx"], grid["fy"])
            ent = dict(search=res, grid=[[k[0], k[1], float(v[0].mean()), float(v[1].mean())] for k, v in cache.items()])
            for rule in ("E", "Q"):
                x, y = res[rule]["x"], res[rule]["y"]
                out = evt(np.array([x]), np.array([y]))
                ent[f"test_{rule}"] = dict(x=x, y=y, Q=out["Q"][:, 0].tolist(), E=out["E"][:, 0].tolist(),
                                           sel_Q=cache[(x, y)][1].tolist(), sel_E=cache[(x, y)][0].tolist())
            if a.method == "exact" and str(D) in ramps:
                dg, db = ramps[str(D)]["dg"], ramps[str(D)]["db"]
                out = evt(np.array([dg]), np.array([db]))
                ent["test_project"] = dict(x=dg, y=db, Q=out["Q"][:, 0].tolist(), E=out["E"][:, 0].tolist())
            ent["sec"] = time.time() - t0
            data["depth"][str(D)] = ent
            A.save(path, data)
            qE, qQ = np.mean(ent["test_E"]["Q"]), np.mean(ent["test_Q"]["Q"])
            print(f"{a.method} p={p} D={D}: E-szabaly ({res['E']['x']:.3g},{res['E']['y']:.3g}) belso={res['E']['interior']} "
                  f"teszt P(opt) {100*qE:.2f}% | Q-szabaly ({res['Q']['x']:.3g},{res['Q']['y']:.3g}) belso={res['Q']['interior']} "
                  f"teszt {100*qQ:.2f}% | {len(cache)} pont, {ent['sec']:.0f} s", flush=True)
    print("KESZ", flush=True)


if __name__ == "__main__":
    main()
