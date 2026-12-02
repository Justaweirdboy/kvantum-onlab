"""(a) Nyitott ut-XY keverő: ideális P(opt) a projekt fix rámpájával (és újra-hangolt rámpával) a 30 tesztpéldányon."""
from cz_lib import *
import json, time
OUTJ = os.path.join(os.path.dirname(os.path.abspath(__file__)), "a_popt.json")
RING3 = [(0, 1), (1, 2), (2, 0)]
VARS = {"ring(01,12,20)": RING3,
        "ut_01_12": [(0, 1), (1, 2)], "ut_12_01": [(1, 2), (0, 1)],
        "ut_12_20": [(1, 2), (2, 0)], "ut_20_12": [(2, 0), (1, 2)],
        "ut_20_01": [(2, 0), (0, 1)], "ut_01_20": [(0, 1), (2, 0)]}
def sims_of(role, n=None):
    ds = W3.insts_of(IDATA, (4, 2), role, n)
    return [W3.CP3(V.inst_from_json(d), d["exact"]) for d in ds]
def with_edges(sims, edges):
    for s in sims: s.edges = edges
    return sims
def popt(sims, x):
    return np.array([s.metrics(s.probs(x, "seq"))["p_opt"] for s in sims])
def main():
    t0 = time.time()
    res = dict(note="fix rampa: dg=%.3f db=%.3f r=3 (results_v3/ramp_selection.json), 30 tesztpeldany (4,2); alap(egyenletes tipp) P(opt) peldanyonkent kulon", variants={})
    x = xr(3)
    test = sims_of("test")
    base = np.mean([d["baselines"]["p_rand_norefuse"] for d in W3.insts_of(IDATA, (4, 2), "test")])
    res["baseline_p_rand_norefuse_mean"] = float(base)
    res["p_w_state"] = float(np.mean([s.metrics(np.full(s.N, 1.0 / s.N))["p_opt"] for s in test]))
    sel = sims_of("selection")
    for name, ed in VARS.items():
        with_edges(test, ed); with_edges(sel, ed)
        p = popt(test, x)
        e = dict(edges=ed, n_edges=len(ed), p_opt_fixed_ramp_mean=float(p.mean()), p_opt_fixed_ramp_min=float(p.min()), p_opt_fixed_ramp_max=float(p.max()),
                 p_opt_per_instance={str(d["seed"]): float(v) for d, v in zip(W3.insts_of(IDATA, (4, 2), "test"), p)})
        # ujra-hangolt rampa (a 10 valogatasi peldanyon, ugyanazzal az eljarassal mint a projekt)
        rr = W3.select_ramp_full(sel, "cp_seq", 3)
        xr_ = W3.ramp(rr["dg"], rr["db"], 3)
        p2 = popt(test, xr_)
        e.update(retuned=dict(dg=rr["dg"], db=rr["db"], interior=rr["interior"]), p_opt_retuned_mean=float(p2.mean()), p_opt_retuned_min=float(p2.min()), p_opt_retuned_max=float(p2.max()))
        res["variants"][name] = e
        print(name, "fix: %.4f  retuned(%.3f,%.3f): %.4f" % (p.mean(), rr["dg"], rr["db"], p2.mean()), "[%.0fs]" % (time.time() - t0), flush=True)
    # a gyuru szimulatora ellenorzes: ring == projekt
    ref = np.mean([W3.CP3(V.inst_from_json(d), d["exact"]).metrics(W3.CP3(V.inst_from_json(d), d["exact"]).probs(x, "seq"))["p_opt"] for d in W3.insts_of(IDATA, (4, 2), "test")])
    res["project_ring_check"] = float(ref)
    json.dump(res, open(OUTJ, "w"), indent=1)
if __name__ == "__main__":
    main()
