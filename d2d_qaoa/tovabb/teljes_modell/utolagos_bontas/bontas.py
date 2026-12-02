# -*- coding: utf-8 -*-
"""Utólagos, előre nem rögzített, leíró bontás: rho = R_KM/R_pen  ->  érvényes-arány tag + érvényes-altéren-belüli tag.
Csak olvas (counts, manifest, befagyasztott M1-jóslatok, a csomagok saját circuit_metrics-e); csak ide ír. IBM-hez nem nyúl."""
import os, sys, json, glob, importlib.util
sys.dont_write_bytecode = True
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.dirname(HERE)
BOOT, SEED = 2000, 12345


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def jl(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def counts_of(run_dir):
    by = {}
    for p in sorted(glob.glob(os.path.join(run_dir, "fetch_*", "counts_*.json"))):
        cj = jl(p)
        assert not cj.get("problems"), (p, cj.get("problems"))
        for pub in cj["pubs"]:
            if pub["circuit"].startswith(("spam", "c8_")):
                continue
            assert pub["circuit"] not in by, pub["circuit"]
            by[pub["circuit"]] = {k: int(v) for k, v in pub["counts"].items()}
    return by


# ---- run definitions: (key, pkg dir, eval file, manifest, predictions, runs dir, model list, role map km/pen)
RUNS = [
    dict(key="tm4", label="tm4 (18. futás)", pkg="csomag_tm4", ev="eval_tm4.py", man="circuits_manifest_tm4.json", pred="predictions_tm4.json", runs="runs", kind="n"),
    dict(key="tm3", label="tm3 (16. futás)", pkg="csomag_tm3", ev="eval_tm3.py", man="circuits_manifest_tm3.json", pred="predictions_tm3.json", runs="runs", kind="n"),
    dict(key="tm3b", label="tm3b (17. futás)", pkg="csomag_tm3b", ev="eval_tm3b.py", man="circuits_manifest_tm3b.json", pred="predictions_tm3b.json", runs="runs", kind="n"),
    dict(key="tm1", label="tm1 (14. futás)", pkg="csomag_tm1", ev="eval_tm1.py", man="circuits_manifest_tm1.json", pred="predictions_tm1.json", runs="runs", kind="tm1"),
    dict(key="m3", label="m3 (19. futás)", pkg=os.path.join("m3", "csomag_m3"), ev="eval_m3.py", man="circuits_manifest_m3.json", pred="predictions_m3.json", runs="runs", kind="m3"),
]


def build_rows(R):
    d = os.path.join(TM, R["pkg"])
    ev = load_mod(os.path.join(d, R["ev"]), "ev_" + R["key"])
    man, pred = jl(os.path.join(d, R["man"])), jl(os.path.join(d, R["pred"]))
    pc = pred["per_circuit"]
    by = counts_of(os.path.join(d, R["runs"]))
    out = {}   # model -> list of dict(job, seed, hw_raw/hw_v/m1_raw/m1_v for km, pen)
    tmp = {}
    for c in man["circuits"]:
        nm = c["name"]
        if R["kind"] == "n":
            if c.get("role") not in ("km", "pen"):
                continue
            model, role = c["model"], c["role"]
            met = ev.circuit_metrics(by[nm], c["n_users"], c["n_pairs"], c["opt_clbit_indices"])
        elif R["kind"] == "m3":
            if c.get("role") not in ("A", "B"):
                continue
            model, role = c["model"], {"A": "km", "B": "pen"}[c["role"]]
            met = ev.circuit_metrics(by[nm], c["decoder"], c["n_users"], c["n_pairs"], c["opt_clbit_indices"])
        else:  # tm1
            if c.get("fam") not in ("c", "d"):
                continue
            model, role = man["model"], {"c": "km", "d": "pen"}[c["fam"]]
            met = ev.circuit_metrics(by[nm], c["decoder"], c["opt_clbit_indices"])
        m1 = pc[nm]["M1"]
        job = c.get("job", "A")
        tmp.setdefault(model, {}).setdefault((job, c["instance"]), {})[role] = dict(raw=met["p_opt_raw"], v=met["valid"], mraw=m1["p_opt_raw"], mv=m1["valid"])
    for model, dd in tmp.items():
        rows = []
        for (job, seed), r in sorted(dd.items()):
            assert set(r) == {"km", "pen"}, (model, job, seed, set(r))
            rows.append(dict(job=job, seed=seed, **{f"{a}_{k}": r[a][k] for a in ("km", "pen") for k in ("raw", "v", "mraw", "mv")}))
        out[model] = rows
    return out, sorted({r["job"] for rr in out.values() for r in rr})


def stats(raw_hw, v_hw, raw_m, v_m):
    """arrays of per-instance means for one arm -> R, Rv, Rc"""
    R = raw_hw / raw_m
    Rv = v_hw / v_m
    return R, Rv, R / Rv


def point(rows, idx=None):
    A = {k: np.array([r[k] for r in rows], float) for k in rows[0] if k not in ("job", "seed")}
    if idx is not None:
        A = {k: v[idx] for k, v in A.items()}
    M = {k: v.mean() for k, v in A.items()}
    o = {}
    for a in ("km", "pen"):
        o["R_" + a] = M[a + "_raw"] / M[a + "_mraw"]
        o["Rv_" + a] = M[a + "_v"] / M[a + "_mv"]
        o["Rc_" + a] = o["R_" + a] / o["Rv_" + a]
    o["rho"] = o["R_km"] / o["R_pen"]
    o["lnrho"] = np.log(o["rho"])
    o["T_v"] = np.log(o["Rv_km"] / o["Rv_pen"])
    o["T_c"] = np.log(o["Rc_km"] / o["Rc_pen"])
    o["hw_valid_km"], o["m1_valid_km"], o["hw_valid_pen"], o["m1_valid_pen"] = M["km_v"], M["km_mv"], M["pen_v"], M["pen_mv"]
    o["hw_raw_km"], o["m1_raw_km"], o["hw_raw_pen"], o["m1_raw_pen"] = M["km_raw"], M["km_mraw"], M["pen_raw"], M["pen_mraw"]
    return o


def boot(rows, rng):
    jobs = sorted({r["job"] for r in rows})
    sel = {j: np.array([i for i, r in enumerate(rows) if r["job"] == j]) for j in jobs}
    A = {k: np.array([r[k] for r in rows], float) for k in rows[0] if k not in ("job", "seed")}
    S = {k: np.zeros(BOOT) for k in A}
    for j in jobs:
        ii = sel[j]
        draw = ii[rng.integers(0, len(ii), (BOOT, len(ii)))]   # BOOT x n_j, a pár (km, pen) együtt mozog
        for k in A:
            S[k] += A[k][draw].sum(1)
    N = len(rows)
    M = {k: S[k] / N for k in S}
    o = {}
    for a in ("km", "pen"):
        o["R_" + a] = M[a + "_raw"] / M[a + "_mraw"]
        o["Rv_" + a] = M[a + "_v"] / M[a + "_mv"]
        o["Rc_" + a] = o["R_" + a] / o["Rv_" + a]
    o["rho"] = o["R_km"] / o["R_pen"]
    o["lnrho"] = np.log(o["rho"])
    o["T_v"] = np.log(o["Rv_km"] / o["Rv_pen"])
    o["T_c"] = np.log(o["Rc_km"] / o["Rc_pen"])
    return o


def analyse(rows):
    p = point(rows)
    b = boot(rows, np.random.default_rng(SEED))
    res = {k: float(v) for k, v in p.items()}
    res["n"] = len(rows)
    res["jobs"] = sorted({r["job"] for r in rows})
    res["ci"] = {k: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for k, v in b.items()}
    res["T_v_over_T_c"] = float(p["T_v"] / p["T_c"]) if p["T_c"] != 0 else None
    res["T_v_share_of_lnrho"] = float(p["T_v"] / p["lnrho"]) if abs(p["lnrho"]) > 1e-12 else None
    # a megosztás bootstrap-CI-ja, csak ha ln rho CI-ja nem tartalmazza a 0-t
    lo, hi = res["ci"]["lnrho"]
    res["lnrho_ci_excludes_0"] = bool(lo > 0 or hi < 0)
    if res["lnrho_ci_excludes_0"]:
        sh = b["T_v"] / b["lnrho"]
        res["T_v_share_ci"] = [float(np.percentile(sh, 2.5)), float(np.percentile(sh, 97.5))]
    return res


def main():
    results = {}
    for R in RUNS:
        rows_by_model, jobs = build_rows(R)
        for model, rows in rows_by_model.items():
            key = f"{R['key']}|{model}"
            results[key] = dict(run=R["label"], model=model, **analyse(rows))
            r = results[key]
            print(f"{key:12s} n={r['n']:3d} jobs={''.join(r['jobs'])}  R_km={r['R_km']:.3f} R_pen={r['R_pen']:.3f} rho={r['rho']:.3f} | "
                  f"Rv {r['Rv_km']:.3f}/{r['Rv_pen']:.3f} Rc {r['Rc_km']:.3f}/{r['Rc_pen']:.3f} | lnrho={r['lnrho']:+.3f} T_v={r['T_v']:+.3f} T_c={r['T_c']:+.3f}")
    with open(os.path.join(HERE, "bontas_eredmeny.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
