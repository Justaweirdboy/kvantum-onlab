"""Onteszt: nk_common koltseg / 1-opt / ILP a projekt sajat kodjaval es a tarolt optimumokkal szemben."""
import numpy as np
import nk_common as K
import d2d_qaoa as D
import d2d_v2 as V

rng = np.random.default_rng(1)
ok = True
# 1) koltseg == d2d_qaoa.assign_cost
for fam, p, i in [("v2", 6, 2000), ("v2", 13, 2001), ("hard", 8, 3), ("hard", 12, 7)]:
    inst = K.get_inst(fam, p, i)
    pinst = dict(p=p, m=K.M, beta=inst["beta"], gamma=inst["gamma"])
    A = rng.integers(0, K.S, (200, p))
    c1 = K.costs(inst, A)
    c2 = np.array([D.assign_cost(pinst, list(a)) for a in A])
    d = np.abs(c1 - c2).max()
    print(f"koltseg {fam} p={p}: max|diff| {d:.2e}")
    ok &= d < 1e-9
    # 2) 1-opt == d2d_v2.local_search (vegallapot, kiertekeles)
    A0 = rng.integers(0, K.S, (60, p))
    Af, st, ev = K.one_opt(inst, A0)
    same = 0
    for r in range(len(A0)):
        a, c = V.local_search(pinst, list(A0[r]))
        same += (list(Af[r]) == a)
    print(f"1-opt {fam} p={p}: azonos vegallapot {same}/{len(A0)}, evals median {np.median(ev)}")
    ok &= same == len(A0)
# 3) ILP == tarolt optimum (nehez csalad)
for p in (6, 8, 10, 12):
    for i in (0, 1):
        inst = K.inst_hard(p, i)
        r = K.ilp_solve(inst, 60)
        print(f"ILP hard p={p} i={i}: {r['fun']} (tarolt {inst['opt_ref']}), csomopont {r['nodes']}, {r['time_s']:.2f}s, ref {r['n_refused']} (cel {inst['t_target']}), check {r['cost_check']}")
        ok &= abs(r["fun"] - inst["opt_ref"]) < 1e-6 and abs(r["cost_check"] - r["fun"]) < 1e-6
# 4) LP korlatok: naiv = 0
inst = K.inst_hard(8, 0)
for tri, gl in [(False, False), (True, False), (False, True), (True, True)]:
    b = K.lp_bound(inst, tri, gl)
    print(f"LP hard p=8 tri={tri} glob={gl}: {b['bound']:.3f} / opt {inst['opt_ref']}  ({b['time_s']:.2f}s, {b['n_cuts']} vagas)")
print("ONTESZT", "OK" if ok else "HIBA")
