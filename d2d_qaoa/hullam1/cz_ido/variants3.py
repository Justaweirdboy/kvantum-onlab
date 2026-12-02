"""Pareto: 50 fordítómag, a legkevesebb 2q-kapus ill. a legrövidebb (ALAP) áramkör kiválasztása, üresjárat-adatokkal.
A hossz mérést is tartalmaz (2,28 us). rzz idő: FELTEVÉS 68 ns (nincs adat)."""
import json, time
from multiprocessing import Pool
import variants as VA
from variants import *

def run(cfg):
    use_rzz = cfg.get("tgt") == "rzz"
    tgt = target_with_rzz(VA.ASSUMED_RZZ_NS) if use_rzz else TGT12
    mdl = model_of(SEED0); x = xr(3)
    qc = logical(mdl, x, VA.MIX[cfg.get("mixer", "ring")], zz_order_default, "WCM", measure=True)
    rows = []
    for s in range(50):
        t = transpile(qc, cfg.get("layout", LAYOUT), s, tgt)
        sm = summarize(t, rzz_ns=VA.ASSUMED_RZZ_NS if use_rzz else None, tgt=tgt)
        rows.append(dict(seed=s, n2q=n2q(t), total_us=sm["total_us"], idle_inner_mean_us=sm["idle_inner_mean_us"], idle_inner_max_us=sm["idle_inner_max_us"],
                         idle_inner_max_qubit=sm["idle_inner_max_qubit"], depth=sm["depth"], per_qubit_inner_us=sm["per_qubit_inner_us"], sx=sm["sx"]))
    mc = min(rows, key=lambda r: (r["n2q"], r["total_us"]))
    mt = min(rows, key=lambda r: (r["total_us"], r["n2q"]))
    return dict(name=cfg["name"], min_cz=mc, min_time=mt, n2q_range=[min(r["n2q"] for r in rows), max(r["n2q"] for r in rows)],
                time_range=[min(r["total_us"] for r in rows), max(r["total_us"] for r in rows)],
                n2q_median=float(np.median([r["n2q"] for r in rows])), time_median=float(np.median([r["total_us"] for r in rows])))

if __name__ == "__main__":
    ls = json.load(open(os.path.join(HERE, "layout_search_raw.json")))
    sa = lambda k: ls[k][0]["layout"]
    cf = [dict(name="alap"), dict(name="ring SA", layout=sa("ring|default")),
          dict(name="ut01-12 @projekt", mixer="ut_01_12"), dict(name="ut01-12 @SA", mixer="ut_01_12", layout=sa("ut_01_12|default")),
          dict(name="ut01-20 @SA", mixer="ut_01_20", layout=sa("ut_01_20|default")),
          dict(name="rzz @projekt", tgt="rzz"), dict(name="rzz+ut01-12 @SA", tgt="rzz", mixer="ut_01_12", layout=sa("ut_01_12|default")),
          dict(name="rzz+ut01-20 @SA", tgt="rzz", mixer="ut_01_20", layout=sa("ut_01_20|default"))]
    with Pool(8) as p:
        res = p.map(run, cf)
    for r in res:
        print("%-20s minCZ: %3d / %.2f us | minT: %3d / %.2f us | 2q range %s time range [%.2f, %.2f] med %.0f/%.2f" % (
            r["name"], r["min_cz"]["n2q"], r["min_cz"]["total_us"], r["min_time"]["n2q"], r["min_time"]["total_us"], r["n2q_range"],
            r["time_range"][0], r["time_range"][1], r["n2q_median"], r["time_median"]))
    json.dump(res, open(os.path.join(HERE, "variants3.json"), "w"), indent=1, default=float)
