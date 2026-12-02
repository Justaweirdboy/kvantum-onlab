"""Validate lib against the project code on a few v3 test instances."""
from lib import *
for (p, m, seed) in [(4, 2, 1013), (5, 2, 1010), (6, 2, 1005)]:
    inst = V.make_instance_v2(p, m, seed)
    C = cost_tensor(inst)
    assert np.allclose(C.ravel(), V.all_costs(inst))
    st = V.exact_stats(inst)
    sim = V3.CP3(inst, st)
    assert abs(sim.scale - scale_of(inst)) < 1e-12
    g, b = ramp(*RAMP_SEQ[8], 8)
    pr = qaoa_probs(C, sim.scale, g, b, "seq")
    pr0 = sim.probs(np.concatenate([g, b]), "seq")
    assert np.allclose(pr, pr0, atol=1e-12), abs(pr - pr0).max()
    final, steps = ls_table(C)
    ref = V3.ls_all_starts(inst, st["opt"])
    mine = float((C.ravel()[final] == st["opt"]).mean())
    assert abs(mine - ref["p_opt"]) < 1e-12, (mine, ref["p_opt"])
    print(p, m, seed, "ok  LS", round(mine, 4), " QAOA r=8", round(float(pr[C.ravel() == st['opt']].sum()), 4))
