"""1. resz: ILP-nehezseg (terv.md 2. szakasz). Soros, egy folyamat, folytathato; kimenet: ilp_results.json.

Modellek: A = alap linearizacio, B = A + globalis klikkvagasok. Elsodleges keret: csomopontkorlat (A 5000, B 10 000);
idoplafon (A 600 s, B 1800 s) csak biztonsagi. LP-korlatok: naiv, glob, haromszog+glob.
"""
import sys

import numpy as np
import psutil

import nk_common as K

OUT = K.HERE + "/ilp_results.json"
NODE_A, NODE_B = 5000, 10000
CAP_A, CAP_B = 600.0, 1800.0
PLAN = [("hard", [6, 8, 10, 12], list(range(30))),
        ("v2", [6, 8, 10, 12, 15, 18, 21, 24, 30, 36, 40], list(range(2000, 2010))),
        ("hardx", [14, 16, 18, 20, 24, 28, 32, 36, 40], list(range(10)))]


def why(r, node_lim, cap):
    if r["proven"]:
        return "optimum"
    if r["nodes"] >= node_lim:
        return "csomopontkorlat"
    if r["time_s"] >= cap * 0.98:
        return "idoplafon"
    return "egyeb:" + r["message"][:40]


def slim(r, node_lim, cap):
    keep = ("status", "proven", "nodes", "time_s", "cpu_s", "dual", "gap", "fun", "n_refused", "cost_check", "assign")
    o = {k: r.get(k) for k in keep}
    o["stop"] = why(r, node_lim, cap)
    return o


def main():
    fams = sys.argv[1].split(",") if len(sys.argv) > 1 else [f for f, _, _ in PLAN]
    data = K.load_json(OUT, dict(meta=dict(node_A=NODE_A, node_B=NODE_B, cap_A=CAP_A, cap_B=CAP_B, threads="BLAS 1; HiGHS MIP soros"),
                                 rows=[]))
    have = {(r["family"], r["p"], r["idx"]) for r in data["rows"]}
    for fam, ps, idxs in PLAN:
        if fam not in fams:
            continue
        a_mode = "full"            # full -> few -> off
        b_mode = "full"            # ELTERES a tervtol (17:15 utan, a hardx p = 16-18 csomopontszamai alapjan): a B-re is az A szabalya
        for p in ps:
            n_fail_A, n_A = 0, 0
            n_fail_B, n_B = 0, 0
            for j, idx in enumerate(idxs):
                if (fam, p, idx) in have:
                    r = next(x for x in data["rows"] if (x["family"], x["p"], x["idx"]) == (fam, p, idx))
                    if r.get("A") is not None:
                        n_A += 1
                        n_fail_A += not r["A"]["proven"]
                    if r.get("B") is not None:
                        n_B += 1
                        n_fail_B += not r["B"]["proven"]
                    continue
                inst = K.get_inst(fam, p, idx)
                row = dict(family=fam, p=p, idx=idx, name=inst["name"], t_target=inst.get("t_target"),
                           load_start=psutil.cpu_percent(interval=1.0))
                row["lp_naive"] = K.lp_bound(inst)["bound"]
                row["lp_glob"] = K.lp_bound(inst, False, True)["bound"]
                lb = K.lp_bound(inst, True, True)
                row["lp_triglob"], row["lp_triglob_s"] = lb["bound"], lb["time_s"]
                run_A = a_mode == "full" or (a_mode == "few" and j < 3)
                if run_A:
                    rA = K.ilp_solve(inst, CAP_A, node_limit=NODE_A)
                    row["A"] = slim(rA, NODE_A, CAP_A)
                    n_A += 1
                    n_fail_A += not rA["proven"]
                else:
                    row["A"] = None
                run_B = b_mode == "full" or (b_mode == "few" and j < 3)
                if run_B:
                    rB = K.ilp_solve(inst, CAP_B, node_limit=NODE_B, cuts=("glob",))
                    row["B"] = slim(rB, NODE_B, CAP_B)
                    n_B += 1
                    n_fail_B += not rB["proven"]
                else:
                    row["B"] = None
                row["load_end"] = psutil.cpu_percent(interval=1.0)
                data["rows"].append(row)
                K.save_json(OUT, data)
                a, b = row["A"], row["B"]
                K.log(f"{inst['name']}: A {'-' if a is None else (a['stop'], a['nodes'], round(a['time_s'], 1), a['fun'])} | "
                      f"B {'-' if b is None else (b['stop'], b['nodes'], round(b['time_s'], 1), b['fun'], b.get('n_refused'))} "
                      f"(cel {row['t_target']}) | LP glob {row['lp_glob']:.1f} tri+glob {row['lp_triglob']:.1f} | terheles {row['load_start']:.0f}%")
            if a_mode == "few":
                a_mode = "off"
            elif a_mode == "full" and n_A and n_fail_A >= 0.5 * n_A:
                a_mode = "few"
            if b_mode == "few":
                b_mode = "off"
            elif b_mode == "full" and n_B and n_fail_B >= 0.5 * n_B:
                b_mode = "few"
            K.log(f"== {fam} p={p}: A nem igazolt {n_fail_A}/{n_A}; kovetkezo A-mod: {a_mode} | B nem igazolt {n_fail_B}/{n_B}; kovetkezo B-mod: {b_mode}")


if __name__ == "__main__":
    main()
