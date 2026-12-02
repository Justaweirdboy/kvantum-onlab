"""Masodik hofok-normalizalas: T = tau * sigma_C (peldanyonkent). Rogzitett beallitasok, klasszikus javaslatok, gamma=0 (fuggetlen
regiszterenkenti) javaslat legjobb beta-val. Checkpoint: results/sigma_p<p>.json"""
import json, time
from mcmc_core import *
setup()
fixed = json.load(open(os.path.join(HERE, "results", "fixed.json")))
TAUS = [0.05, 0.1, 0.2, 0.4]
import sys
for p in [int(x) for x in sys.argv[1].split(",")]:
    fn = os.path.join(HERE, "results", f"sigma_p{p}.json")
    res = json.load(open(fn)) if os.path.exists(fn) else {}
    for i in range(int(sys.argv[2]) if len(sys.argv) > 2 else 10):
        key = str(TEST_SEED0 + i)
        if key in res:
            continue
        t0 = time.time()
        inst, c = instance(p, TEST_SEED0 + i)
        sg = float(c.std())
        cache = {al: Layden(c, p, al) for al in ALPHAS}
        Qs = {f: family_Q(f, c, p, tuple(fixed[f]["params"]), cache) for f in "abc"}
        Qu, Ql = Q_uniform(p), Q_local_unif(p)
        Q0 = [Q_of(U_mdm(c, p, 0.0, b)) for b in BETAS if b > 0]
        r = {"sigma": sg}
        for tau in TAUS:
            T = tau * sg
            d = {f: gap_sym(Qs[f], c, T)[1] for f in "abc"}
            d["egyenletes"] = gap_sym(Qu, c, T)[1]
            d["lokalis_egyenletes"] = gap_sym(Ql, c, T)[1]
            d["lokalis_hofurdo"] = gap_general(P_heatbath(c, p, T), gibbs(c, T))[1]
            d["gamma0_best"] = max(gap_sym(q, c, T)[1] for q in Q0)
            r[str(tau)] = d
        res[key] = r
        json.dump(res, open(fn + ".tmp", "w")); os.replace(fn + ".tmp", fn)
        print("sigma", p, i, round(time.time() - t0, 1), flush=True)
