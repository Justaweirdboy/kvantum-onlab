"""K2: az ok_run.m1_row reprodukalja-e a noisy2_T4_4.json c r=4 sorait (seq kevero, tm1-rampa).  python ok_repro.py -> repro.json"""
import ok_core as K
from ok_core import C, load_json, save_json
import ok_run as R
import noisy8 as N8

ref = {x["seed"]: x for x in load_json(K.os.path.join(C.HERE, "noisy2_T4_4.json"))["rows"]
       if x["role"] == "test" and x["fam"] == "c" and x["r"] == 4}
Pm = N8.m1_params()
dg, db = R.tm1_ramp_c()
rows = []
for inst, st in C.get_set(C.HERE, K.MODEL, "test", 2):
    row = R.m1_row(inst, st, "seq", dg, db, Pm)
    o = ref[inst["seed"]]
    row.update(ref_p_opt_raw=o["p_opt_raw"], ref_cz=o["cz"], diff=abs(row["p_opt_raw"] - o["p_opt_raw"]))
    rows.append(row)
    print(inst["seed"], row["cz"], o["cz"], row["p_opt_raw"], o["p_opt_raw"], row["diff"], flush=True)
ok = all(r["diff"] <= 1e-4 for r in rows)
save_json(K.os.path.join(K.HERE, "repro.json"), dict(rows=rows, ok=ok, tol=1e-4))
print("REPRO OK" if ok else "REPRO FAIL")
