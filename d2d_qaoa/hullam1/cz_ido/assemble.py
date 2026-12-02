"""Összeállítás: cz_ido.json + a markdown-táblák nyers adata."""
import json, os
import estimate as E
HERE = os.path.dirname(os.path.abspath(__file__))
L = lambda f: json.load(open(os.path.join(HERE, f), encoding="utf-8"))
dec, ap, v1, v2, v3, rg = L("decomp.json"), L("a_popt.json"), L("variants.json"), L("variants2.json"), L("variants3.json"), L("rings_alap.json")
byname = {r["name"]: r for r in v1 + v2}
v3n = {r["name"]: r for r in v3}
ring_ideal = ap["variants"]["ring(01,12,20)"]["p_opt_fixed_ramp_mean"]
def ideal(mix, retuned=False):
    k = {"ring": "ring(01,12,20)", "ut_01_12": "ut_01_12", "ut_01_20": "ut_01_20"}[mix]
    return ap["variants"][k]["p_opt_retuned_mean" if retuned else "p_opt_fixed_ramp_mean"]
rows_def = [  # (kulcs, megjelenített név, v1/v2 név, v3 név, mixer)
 ("V0", "alap: gyűrű-keverő, projekt elrendezés", "alap (gyuru, projekt elrendezes)", "alap", "ring"),
 ("V1a", "(a) út 01-12, projekt elrendezés", "a: ut 01-12, projekt elrendezes", "ut01-12 @projekt", "ut_01_12"),
 ("V1ac", "(a)+(c) út 01-12, keresett elrendezés", "c: SA elrendezes ut_01_12|default #1", "ut01-12 @SA", "ut_01_12"),
 ("V1ac2", "(a)+(c) út 01-20, keresett elrendezés", "c: SA elrendezes ut_01_20|default #1", "ut01-20 @SA", "ut_01_20"),
 ("V2b", "(b) tört rzz, gyűrű, projekt elrendezés", "b: rzz (gyuru, projekt elrendezes)", "rzz @projekt", "ring"),
 ("V2abc", "(a)+(b)+(c) rzz + út 01-12, keresett elr.", "a+b+c: rzz + ut 01-12, SA elrendezes", "rzz+ut01-12 @SA", "ut_01_12"),
 ("V2abc2", "(a)+(b)+(c) rzz + út 01-20, keresett elr.", "a+b+c: rzz + ut 01-20, SA elrendezes", "rzz+ut01-20 @SA", "ut_01_20"),
 ("V3c", "(c) gyűrű, keresett elrendezés", "c: SA elrendezes ring|default #1", "ring SA", "ring"),
 ("V4d", "(d) élszínezéses költség-sorrend", "d: elszinezes sorrend", None, "ring"),
 ("V5e", "(e) opt_level=2 (=3)", "e: opt_level=2", None, "ring"),
]
out = dict(note="BECSLÉS, nem jóslat; lásd estimate.py és cz_ido.md", anchor=dict(valid=E.V0, T_us=E.T0, cz=E.CZ0, floor=E.FLOOR, L0=E.L0, rho0=E.RHO0),
           decomposition=dec, a_popt={k: {kk: vv for kk, vv in v.items() if kk != "p_opt_per_instance"} for k, v in ap["variants"].items()},
           a_popt_baselines=dict(p_rand_norefuse=ap["baseline_p_rand_norefuse_mean"], p_w_state=ap["p_w_state"]),
           variants=[], rings=rg)
for key, disp, n1, n3, mix in rows_def:
    r = byname[n1]; m = r["main"]
    row = dict(key=key, name=disp, n2q=m["n2q"], n2q_inst_mean=r["n2q_inst_mean"], n2q_inst_range=[r["n2q_inst_min"], r["n2q_inst_max"]],
               cz=m["cz"], rzz=m["rzz"], total_us=m["total_us"], total_no_measure_us=r["main_no_measure_us"], depth=m["depth"], depth_2q=m["depth_2q"],
               idle_inner_mean_us=m["idle_inner_mean_us"], idle_inner_max_us=m["idle_inner_max_us"], idle_inner_max_qubit=m["idle_inner_max_qubit"],
               per_qubit_inner_us=m["per_qubit_inner_us"], per_qubit_total_us=m["per_qubit_total_us"],
               check_state_maxdiff=r.get("check_state_maxdiff"), check_sector_maxdiff=r.get("check_sector_maxdiff"),
               rzz_in_bounds=r.get("rzz_in_bounds"), rzz_angle_range=r.get("rzz_angle_min_max"),
               ideal_p_opt_fixed_ramp=ideal(mix), ideal_p_opt_retuned_ramp=ideal(mix, True),
               unitary_same_as_baseline=(mix == "ring"))
    if n3:
        t = v3n[n3]
        row["pareto50"] = dict(min_cz=dict(n2q=t["min_cz"]["n2q"], total_us=t["min_cz"]["total_us"]), min_time=dict(n2q=t["min_time"]["n2q"], total_us=t["min_time"]["total_us"]),
                               n2q_range=t["n2q_range"], time_range=t["time_range"])
    row["estimate_fixed_ramp"] = E.estimate(m["n2q"], m["total_us"], ideal(mix))
    if mix != "ring":
        row["estimate_retuned_ramp"] = E.estimate(m["n2q"], m["total_us"], ideal(mix, True))
    out["variants"].append(row)
out["extra_variants"] = {r["name"]: dict(n2q=r["main"]["n2q"], total_us=r["main"]["total_us"]) for r in v1 + v2 if r["name"] not in {x[2] for x in rows_def}}
json.dump(out, open(os.path.join(HERE, "cz_ido.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=float)
print("%-46s %5s %6s %6s %6s | %s | ideal fix/retune | valid M1/M2/M3 [lo-hi] | raw M1/M2/M3 | needed valid" % ("variáns", "2q", "T", "idleμ", "idlemax", "46%"))
for r in out["variants"]:
    e = r["estimate_fixed_ramp"]
    ef = r.get("estimate_retuned_ramp")
    print("%-46s %5d %6.2f %6.2f %6.2f(q%d) | %.1f/%.1f | valid %.1f/%.1f/%.1f [%.1f-%.1f] raw %.2f/%.2f/%.2f need %.0f%%" % (
        r["name"], r["n2q"], r["total_us"], r["idle_inner_mean_us"], r["idle_inner_max_us"], r["idle_inner_max_qubit"],
        100 * r["ideal_p_opt_fixed_ramp"], 100 * r["ideal_p_opt_retuned_ramp"],
        100 * e["valid_M1"], 100 * e["valid_M2"], 100 * e["valid_M3"], 100 * e["valid_lo"], 100 * e["valid_hi"],
        100 * e["p_opt_raw_est"]["M1"], 100 * e["p_opt_raw_est"]["M2"], 100 * e["p_opt_raw_est"]["M3"], 100 * e["valid_needed_for_raw_gt_baseline"]))
    if ef:
        print("%-46s  retuned ramp: raw M1/M2/M3 %.2f/%.2f/%.2f need valid %.0f%%" % ("", 100*ef["p_opt_raw_est"]["M1"], 100*ef["p_opt_raw_est"]["M2"], 100*ef["p_opt_raw_est"]["M3"], 100*ef["valid_needed_for_raw_gt_baseline"]))
print(json.dumps(out["a_popt"], indent=0)[:1800])
print(out["a_popt_baselines"])
