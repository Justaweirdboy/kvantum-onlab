"""K1 feltételes számítás + a „CZ nélküli keverő” korlát + pontos csillag (csak ideális). Leíró, utólagos kiegészítés.
  python ok_bound.py -> bound.json
kappa: az M1/idealis arany CZ-szerinti log-meredeksege, ket becsles (a terv_ok_kieg2 szerint az alt1 nem zajmero):
  (a) star2 vs c_r4 (825 vs 840 CZ, azonos csalad, kozel azonos idealis), (b) c r=3 vs c r=4 (606 vs 840 CZ, noisy2 sorok).
"""
import math

import numpy as np

import ok_core as K
import ok_run as R
from ok_core import C, V3, TN, load_json, save_json, os


def ratio(m1, ideal):
    return float(np.mean(m1) / np.mean(ideal))


def main():
    rows = load_json(os.path.join(C.HERE, "noisy2_T4_4.json"))["rows"]
    c4 = {x["seed"]: x for x in rows if x["role"] == "test" and x["fam"] == "c" and x["r"] == 4}
    d4 = {x["seed"]: x for x in rows if x["role"] == "test" and x["fam"] == "d" and x.get("lam") == "0.25gmax" and x["r"] == 4}
    c3 = {x["seed"]: x for x in load_json(os.path.join(C.HERE, "noisy2", "part_T4_4_terv3_c.json"))["rows"]
          if x["role"] == "test" and x["fam"] == "c" and x["r"] == 3}
    s2 = {x["seed"]: x for x in load_json(K.os.path.join(K.HERE, "m1_star2.json"))["rows"]}
    seeds = sorted(c4)
    assert set(seeds) == set(d4) == set(s2) and set(c3) == set(seeds), (len(c3),)
    Pc = np.array([c4[s]["p_opt_raw"] for s in seeds])
    Pd = np.array([d4[s]["p_opt_raw"] for s in seeds])
    Ps = np.array([s2[s]["p_opt_raw"] for s in seeds])
    r_c4 = ratio(Pc, [c4[s]["ideal_p_opt"] for s in seeds])
    r_s2 = ratio(Ps, [s2[s]["ideal_p_opt"] for s in seeds])
    r_c3 = ratio([c3[s]["p_opt_raw"] for s in seeds], [c3[s]["ideal_p_opt"] for s in seeds])
    cz_c3 = float(np.mean([c3[s]["cz"] for s in seeds]))
    kap = {"a: star2 vs c_r4": math.log(r_s2 / r_c4) / (840 - 825), "b: c r3 vs c r4": math.log(r_c3 / r_c4) / (840 - cz_c3)}
    out = dict(ratios=dict(c_r4=r_c4, star2=r_s2, c_r3=r_c3, c_r3_cz=cz_c3), kappa=kap, cases={})
    route = load_json(K.os.path.join(K.HERE, "route.json"))["arms"]
    best = {k: min(v["pinned"]["min"], v["free"]["min"]) for k, v in route.items()}
    out["best_found_cz"] = best
    for kn, kv in kap.items():
        def sc(P, cz0, cz1):
            return P * math.exp(-kv * (cz1 - cz0))
        cases = {
            "K1: c_r4 es d_r4 a legjobb talalt CZ-n": (sc(Pc, 840, best["c_r4"]), best["c_r4"], sc(Pd, 854, best["d_r4"])),
            "K1: star2 es d_r4 a legjobb talalt CZ-n": (sc(Ps, 825, best["star2"]), best["star2"], sc(Pd, 854, best["d_r4"])),
            "korlat: CZ nelkuli kevero seq-minoseggel, tm1-utvonalazas (792 vs 854)": (sc(Pc, 840, 792), 792, Pd),
            "korlat: CZ nelkuli kevero, legjobb talalt utvonalazas": (sc(Pc, 840, best["c_r4"] - 48), best["c_r4"] - 48,
                                                                      sc(Pd, 854, best["d_r4"])),
        }
        for cn, (Pv, cz, Pdd) in cases.items():
            j = R.judge(Pv, Pdd, float(cz))
            pos = [k for k, v in j["scenarios"].items() if v["mean"] > 0]
            out["cases"][f"{cn} | kappa {kn}"] = dict(cz=cz, m1_v=float(Pv.mean()), m1_d=float(Pdd.mean()), middle=j["middle"],
                                                      verdict=j["verdict"], n_positive_of_15=j["n_positive_of_15"],
                                                      positive_scenarios=pos, h_c_mid=j["h_c_mid"], h_c_star=j["h_c_star"])
            print(f"{cn} | {kn}: cz={cz} M1 {Pv.mean()*100:.3f} vs d {Pdd.mean()*100:.3f}  mid {j['middle']['mean']*100:+.2f} "
                  f"[{j['middle']['lo']*100:+.2f}; {j['middle']['hi']*100:+.2f}] npos {j['n_positive_of_15']} {pos}", flush=True)
    # pontos csillag: rampa + idealis (30) + CZ (10 seed)
    sel = C.get_set(C.HERE, K.MODEL, "selection", 10)
    res = C.strip_profile(V3.select_ramp_full([K.KMSimK(i, st, "starx") for i, st in sel], "cp_seq", 4))
    x = C.ramp(res["dg"], res["db"], 4)
    ids = []
    for inst, st in C.get_set(C.HERE, K.MODEL, "test", 30):
        sim = K.KMSimK(inst, st, "starx")
        pr = sim.evolve(np.array(x[:4])[None, :], list(x[4:]))[0]
        ids.append(float(pr[sim.is_opt].sum()))
    inst0, st0 = C.get_set(C.HERE, K.MODEL, "test", 1)[0]
    from ok_bontas import ideal_check
    out["starx"] = dict(dg=res["dg"], db=res["db"], e_rel=res["e_rel"], interior=res["interior"], ideal_mean=float(np.mean(ids)),
                        cz_ring=K.cz_ring(K.circ(inst0, x, "starx"), K.layout_c())[1], cz_free=K.cz_free(K.circ(inst0, x, "starx")),
                        idealdev=ideal_check(inst0, st0, x, "starx"))
    print("starx", out["starx"], flush=True)
    print("ratios", out["ratios"], "kappa", kap)
    save_json(K.os.path.join(K.HERE, "bound.json"), out)


if __name__ == "__main__":
    main()
