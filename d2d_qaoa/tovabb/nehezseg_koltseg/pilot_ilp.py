"""Pilot (a terv elott): ILP csomopontszam es ido v2 / nehez csaladon, valtozatok: alap, y egesz, vagasokkal; LP-korlatok."""
import sys
import numpy as np
import nk_common as K

tl = float(sys.argv[1]) if len(sys.argv) > 1 else 60
for fam, p, idx in [("hard", 12, 2), ("v2", 12, 2000), ("v2", 18, 2000), ("v2", 24, 2000), ("v2", 30, 2000), ("v2", 40, 2000)]:
    inst = K.get_inst(fam, p, idx)
    out = [f"{fam} p={p}"]
    for name, kw in [("alap", {}), ("y_int", dict(y_int=True)), ("glob", dict(cuts=("glob",))), ("tri+glob", dict(cuts=("tri", "glob")))]:
        r = K.ilp_solve(inst, tl, **kw)
        out.append(f"{name}: {r['fun']:.1f} dual {r['dual']:.1f} n={r['nodes']} {r['time_s']:.1f}s st={r['status']} ref={r.get('n_refused')}")
    root = K.ilp_solve(inst, tl, node_limit=1)
    out.append(f"gyoker(alap) dual {root['dual']:.1f}")
    for tri, gl in [(True, True)]:
        b = K.lp_bound(inst, tri, gl)
        out.append(f"LP tri+glob {b['bound']:.1f} ({b['time_s']:.1f}s)")
    K.log(" | ".join(out))
