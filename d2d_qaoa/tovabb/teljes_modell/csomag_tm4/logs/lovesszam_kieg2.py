"""tm4 kieg2 (2026-12-02): a legkisebb 16-tal oszthato lovesszam, amellyel a valtozatlan kapu (terv 9., sigma_extra 0,34) mindket erofeltetele teljesul,
csak a befagyasztott M1-josbol (pred_raw_tm4.json) es a megepitett aramkorok idotartamabol; gepi adat nincs. Kimenet: logs/lovesszam_kieg2.out"""
import copy
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import pkg_tm4 as P  # noqa: E402
from tm_core import load_json  # noqa: E402

c = P.cfg(os.path.join(HERE, P.ARMS_T25), need_t25=True)
man = load_json(os.path.join(HERE, P.MANIFEST))
raw = load_json(os.path.join(HERE, "pred_raw_tm4.json"))["per_circuit"]
P.check_pred_sha(man, raw)
dur = {cc["name"]: cc["duration_us"] * 1e-6 for cc in man["circuits"]}
seeds_by_job = {j: man["jobs"][j]["instances"] for j in c["jobs"]}
gc = c["gate"]
rows = []
for n in range(448, 769, 16):
    m2 = copy.deepcopy(man)
    m2["shots_per_arm_instance"] = n
    g = P.gate_compute(m2, raw, c, None)
    p20, p10 = g["primary"]["Z_T25"]["power"]["-0.20"], g["primary"]["Z_T25"]["power"]["-0.10"]
    b = max(P.job_pubs(c, seeds_by_job[j], dur, n)[2] for j in c["jobs"])
    ok = p20 >= gc["power_main_min"] and p10 >= gc["power_half_min"]
    rows.append((n, g["primary"]["Z_T25"]["se"], p20, p10, b, ok))
    print(f"lovesszam {n}: SE {g['primary']['Z_T25']['se']:.4f} ero -0,20 {p20:.3f} -0,10 {p10:.3f}  becsult elszamolt ido/job (max) {b:.2f} s, 6 job {6*b:.1f} s  "
          f"{'KAPU OK' if ok else '-'}")
nmin = min(r[0] for r in rows if r[5])
print(f"legkisebb megfelelo lovesszam: {nmin}")
