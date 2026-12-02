"""Report-vs-JSON, leakage and statistics checks (light)."""
import json, os, glob, math
import numpy as np
from scipy.stats import wilcoxon
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results_v3")
J = lambda f: json.load(open(os.path.join(R, f), encoding="utf-8"))
idata, sel, fr, cr, ir, st = J("instances.json"), J("ramp_selection.json"), J("fixed_ramp.json")["rows"], J("controls.json")["rows"], J("interp.json")["rows"], J("stats.json")
cost = J("hw_cost.json"); lay = J("hw_layout.json"); pk = J(os.path.join("hw", "package_meta.json"))
nr = sum((json.load(open(f, encoding="utf-8"))["rows"] for f in sorted(glob.glob(os.path.join(R, "hw_noisy*.json")))), [])
sizes = [(4, 2), (5, 2), (6, 2)]
print("== split")
for s in sizes:
    a = [i["seed"] for i in idata["instances"] if (i["p"], i["m"]) == s and i["role"] == "selection"]
    b = [i["seed"] for i in idata["instances"] if (i["p"], i["m"]) == s and i["role"] == "test"]
    print(s, "sel", len(a), "test", len(b), "overlap", set(a) & set(b), "max sel", max(a), "min test", min(b))
    rows = [x for x in fr if (x["p"], x["m"]) == s]
    print("   fixed_ramp rows use only test seeds:", {x["seed"] for x in rows} <= set(b), "| interp:", {x["seed"] for x in ir if (x["p"], x["m"]) == s} <= set(b),
          "| n_selection_instances used:", {e["n_selection_instances"] for k, e in sel["entries"].items() if k.split("|")[1] == f"{s[0]},{s[1]}"})
print("== 'applied unchanged': dg/db/lam in sel12 test rows identical to 12q selection entry at every size")
bad = 0
for x in fr:
    if x["select"] == "sel12":
        e = sel["entries"][f"{x['method']}|4,2|{x['r']}"]
        bad += not (x["dg"] == e["dg"] and x["db"] == e["db"] and x["lam_name"] == e["lam_name"])
print("   mismatches:", bad, "of", sum(x["select"] == "sel12" for x in fr))
print("== headline means recomputed (P(opt) %, sel12)")
M = lambda s, m, r, select="sel12": 100 * np.mean([x["p_opt"] for x in fr if (x["p"], x["m"]) == s and x["method"] == m and x["r"] == r and x["select"] == select])
for s in sizes:
    print(s, {m: [round(M(s, m, r), 1) for r in (4, 8, 12)] for m in ("cp_seq", "cp_exact", "pen")},
          "own-sel12 diff cp_seq/cp_exact:", [round(M(s, m, r, "own") - M(s, m, r), 2) for m in ("cp_seq", "cp_exact") for r in (1, 4, 8, 12)] if s != (4, 2) else "")
print("== per-instance spread at r=12 cp_seq (min / median / max P(opt) %)")
for s in sizes:
    v = np.array([x["p_opt"] for x in fr if (x["p"], x["m"]) == s and x["method"] == "cp_seq" and x["r"] == 12 and x["select"] == "sel12"]) * 100
    print("  ", s, round(v.min(), 1), round(np.median(v), 1), round(v.max(), 1))
print("== ramp r=12 vs trained r=6 (per instance)")
for s in sizes:
    for m in ("cp_seq", "cp_exact"):
        a = {x["seed"]: x["p_opt"] for x in fr if (x["p"], x["m"]) == s and x["method"] == m and x["r"] == 12 and x["select"] == "sel12"}
        for obj in ("energy", "cvar0.25"):
            b = {x["seed"]: x["p_opt"] for x in ir if (x["p"], x["m"]) == s and x["method"] == m and x["r"] == 6 and x["objective"] == obj}
            k = sorted(b); d = np.array([a[q] - b[q] for q in k])
            print(f"   {s} {m:8s} ramp12 {100*np.mean([a[q] for q in k]):.1f} vs INTERP6-{obj:8s} {100*np.mean([b[q] for q in k]):.1f}: ramp better on {100*(d>0).mean():.0f}% , Wilcoxon p={wilcoxon(d).pvalue:.3g}")
print("== INTERP diagnostics: nfev vs maxiter, does trained energy beat the ramp's energy?")
for s in sizes:
    rr = [x for x in ir if (x["p"], x["m"]) == s]
    for obj in ("energy", "cvar0.25"):
        q = [x for x in rr if x["objective"] == obj]
        print("  ", s, obj, "hit_maxiter %.2f" % np.mean([x["hit_maxiter"] for x in q]), "by r:", [round(float(np.mean([x["hit_maxiter"] for x in q if x["r"] == r])), 2) for r in range(1, 7)],
              "| trained P(opt) < ramp P(opt) in %.1f%% of rows" % (100 * np.mean([x["p_opt"] < x["ramp_p_opt"] - 1e-12 for x in q])),
              "| r=6: %.1f%%" % (100 * np.mean([x["p_opt"] < x["ramp_p_opt"] - 1e-12 for x in q if x["r"] == 6])))
print("== statistics")
ts = st["tests"]; ps = np.array([t["wilcoxon_p"] for t in ts])
print("  number of tests:", len(ts), "| p<0.05 uncorrected:", int((ps < 0.05).sum()), "| Bonferroni (p<0.05/n):", int((ps < 0.05 / len(ts)).sum()),
      "| Holm survivors:", int(sum(p <= 0.05 / (len(ps) - i) for i, p in enumerate(np.sort(ps)) if all(np.sort(ps)[:i + 1] <= 0.05 / (len(ps) - np.arange(i + 1))))))
print("  tests with 0.05/n < p < 0.05 (significant only without correction):")
for t in ts:
    if 0.05 / len(ts) < t["wilcoxon_p"] < 0.05:
        print("     ", t["size"], t["label"], round(t["wilcoxon_p"], 4), "A>B", round(t["frac_a_gt_b"], 2))
print("  min possible two-sided exact Wilcoxon p: n=30 ->", 2 / 2 ** 30, " n=10 ->", 2 / 2 ** 10)
print("== depth choice: what if P_ideal came from the SELECTION instances (no test data)?")
tab = cost["meta"]["choice"]["table"]
for m in ("cp_seq", "cp_exact", "pen"):
    out = []
    for r in (1, 2, 3, 4, 6, 8):
        t = tab[f"{m}|{r}"]; ps_ = sel["entries"][f"{m}|4,2|{r}"]["sel_p_opt"]
        out.append((r, round(100 * (t["F"] * t["p_ideal"] + (1 - t["F"]) * t["background"]), 2), round(100 * (t["F"] * ps_ + (1 - t["F"]) * t["background"]), 2)))
    print("  ", m, "(r, est from test, est from selection):", out, "-> test-based top:", sorted(out, key=lambda z: -z[1])[:2], "selection-based top:", sorted(out, key=lambda z: -z[2])[:2])
print("  seeds costed in H2':", sorted({x["seed"] for x in cost["rows"]}), "| free-routing seeds:", sorted({x["seed"] for x in cost["rows"] if x["routing"] == "free"}))
print("== F*P_ideal+(1-F)*bg prediction vs noisy simulation (raw P(opt) %, pinned, DD on)")
for (c, r) in (("cp_seq", 3), ("cp_seq", 4), ("pen", 6)):
    v = [x for x in nr if x["config"] == c and x["r"] == r and x["dd"] and x["ring_tag"] == "pinned"]
    t = tab[f"{c}|{r}"]
    print(f"   {c} r={r}: predicted {100*(t['F']*t['p_ideal']+(1-t['F'])*t['background']):.2f}  simulated {100*np.mean([x['p_opt_raw'] for x in v]):.2f}  feasible {100*np.mean([x['feasible_raw'] for x in v]):.1f}  F {100*t['F']:.1f}  n={len(v)}")
print("== noisy sim instances / package instances are the first test seeds (not picked by performance)")
t12 = [i["seed"] for i in idata["instances"] if (i["p"], i["m"]) == (4, 2) and i["role"] == "test"]
print("   noisy seeds:", sorted({x["seed"] for x in nr}), "== first 10:", sorted({x["seed"] for x in nr}) == t12[:10])
print("   package seeds:", sorted(int(k) for k in pk["instances"]), "== first 5:", sorted(int(k) for k in pk["instances"]) == t12[:5])
ten = [np.mean([x["p_opt"] for x in fr if x["seed"] == sd and (x["p"], x["m"]) == (4, 2) and x["method"] == "cp_seq" and x["r"] == 3 and x["select"] == "sel12"]) for sd in t12]
print("   ideal cp_seq r=3 P(opt): first 5 %.2f%%, first 10 %.2f%%, all 30 %.2f%%" % (100 * np.mean(ten[:5]), 100 * np.mean(ten[:10]), 100 * np.mean(ten)))
print("== noisy: effective sampling cost. shots per optimum = 1/P(opt raw); uniform feasible classical sampling needs 81")
for (c, r) in (("cp_seq", 3), ("cp_seq", 4), ("pen", 6), ("w_only", 0)):
    v = [x for x in nr if x["config"] == c and x["r"] == r and x["dd"] and x["ring_tag"] == "pinned"]
    print(f"   {c} r={r}: raw P(opt) {100*np.mean([x['p_opt_raw'] for x in v]):.2f}% -> {1/np.mean([x['p_opt_raw'] for x in v]):.0f} shots per optimum; post-selected {100*np.mean([x['p_opt_post'] for x in v]):.2f}%")
print("== package")
print("   keys:", list(pk.keys())); print("   qpu estimate:", pk["qpu_time_estimate"])
print("   any token-like string in package_meta:", any(w in json.dumps(pk).lower() for w in ("token", "apikey", "api_key", "crn:")))
