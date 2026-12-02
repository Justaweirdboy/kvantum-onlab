import time
import numpy as np
from core import *
import core as C

sel, test = load("selection"), load("test")
print(len(sel), len(test))
ok = True
rng = np.random.default_rng(1)
for ins in sel[:2] + test[:1]:
    # 1. Ising + ancilla == diag
    for fac in (0.25, None, 3.0):
        q, diag, lam = ins.pen(fac)
        ic, Jm = ising_jm(q)
        S = 1 - 2 * ins.bits.astype(float)
        s = np.concatenate([np.ones((N, 1)), S], 1)
        E = ic - 0.5 * np.einsum("bi,ij,bj->b", s, Jm, s)
        err = np.abs(E - diag).max()
        print("ising ancilla err", err)
        ok &= err < 1e-8
    # 2. Potts relaxed energy == cost on lattice
    W, g = potts_tensors(ins.inst)
    th = A81 * 2 * np.pi / 3
    err = np.abs(potts_energy(th, W, g) - ins.c81).max()
    print("potts energy err", err); ok &= err < 1e-9
    # 3. DW QUBO
    for lam in (0.0, 5.0):
        q = dw_qubo(ins.inst, lam)
        bits, feas, idx = dw_decode()
        d = D.qubo_diag(*q, bits)
        err = np.abs(d[feas] - ins.c81[idx[feas]]).max()
        pen = np.abs(d[~feas] - ins.c81[idx[~feas]] - lam * (np.where(feas[~feas], 0, 1))).max() if False else 0
        print("dw err", err); ok &= err < 1e-9
    # 4. SA exact vs MC (keep seeded)
    q, diag, lam = ins.pen(1.0)
    for (K, T0, T1) in [(5, 1.0 * ins.gmax, 0.1 * ins.gmax), (30, 2.0 * ins.gmax, 0.05 * ins.gmax)]:
        p = sa_bit_dist(diag, 12, K, T0, T1)
        pm = sa_bit_mc(diag, 12, K, T0, T1, 200000, np.random.default_rng(7))
        m1, m2 = metrics_from_dist(p, ins.feas, ins.is_opt), metrics_from_dist(pm, ins.feas, ins.is_opt)
        print("SA bit exact", m1, "MC", m2)
        ok &= abs(m1["raw"] - m2["raw"]) < 0.01 and abs(m1["feas"] - m2["feas"]) < 0.01 and abs(p.sum() - 1) < 1e-9
        p = sa_reg_dist(ins.c81, K, T0, T1)
        pm = sa_reg_mc(ins.c81, K, T0, T1, 200000, np.random.default_rng(8))
        print("SA reg exact", p[ins.is_opt81].sum(), "MC", pm[ins.is_opt81].sum())
        ok &= abs(p[ins.is_opt81].sum() - pm[ins.is_opt81].sum()) < 0.01
t = time.time(); sa_bit_dist(diag, 12, 100, 1.0, 0.1); print("sa_bit K=100 ido", time.time() - t)
t = time.time(); bsb_samples(ising_jm(ins.pen(1.0)[0])[1], 100, .5, 1, 1, 1, 3000, rng); print("bsb", time.time() - t)
t = time.time(); potts_samples(*potts_tensors(ins.inst), ins.gmax, 100, .3, 2, .3, 3000, rng); print("potts", time.time() - t)
print("OK" if ok else "FAIL")
