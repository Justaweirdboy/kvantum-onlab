"""Probe (examiner review, 2026-11-18): how does the fixed 12-qubit ramp scale beyond 18 qubits,
and what happens on the D-Wave paper's own quantised instance model?  Ideal, feasible-subspace simulation (CP3).
Unfiltered instances, 8 seeds per size -> NOT comparable 1:1 with the filtered test sets of the report."""
import os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "4"
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import d2d_qaoa as D, d2d_v2 as V, d2d_v3 as W
W.set_low_priority()
RAMP = {4: (2.12, 0.215), 8: (2.33, 0.180), 12: (2.27, 0.170)}

def ramp_x(r):
    dg, db = RAMP[r]; t = (np.arange(1, r + 1) - 0.5) / r
    return np.concatenate([dg * t, db * (1 - t)])

def ls_frac(A, c, p, s, is_opt):
    """fraction of ALL starts from which best-improvement 1-opt ends in an optimum (vectorised)."""
    N = len(c); idx = np.arange(N); best = c.copy(); nxt = idx.copy()
    for k in range(p):
        w = s ** (p - 1 - k)
        for j in range(s):
            nb = idx + (j - A[:, k]) * w
            cb = c[nb]; imp = cb < best - 1e-12
            best = np.where(imp, cb, best); nxt = np.where(imp, nb, nxt)
    for _ in range(64):
        n2 = nxt[nxt]
        if (n2 == nxt).all(): break
        nxt = n2
    return float(is_opt[nxt].mean())

def paper_inst(p, m, seed):
    i = D.make_instance(p, m, seed)          # channel-independent, linear 1..5, gamma = 15 (paper sec. 5)
    return dict(p=p, m=m, seed=seed, beta=np.repeat(i["beta"][:, :, None], m, 2), gamma=np.full(p, 15.0))

def run(tag, gen, sizes, seeds=range(1000, 1008)):
    print(f"\n== {tag} ==\n p m qubits  n_feas | uniform  LS/start | r=4    r=8    r=12  | opt refuses | n_opt")
    for p, m in sizes:
        rows = []
        for sd in seeds:
            inst = gen(p, m, sd); st = V.exact_stats(inst); sim = W.CP3(inst, st)
            q = [sim.metrics(sim.probs(ramp_x(r)))["p_opt"] for r in (4, 8, 12)]
            rows.append([st["p_rand_feasible"], ls_frac(sim.A, sim.c, p, m + 1, sim.is_opt)] + q + [st["opt_refuses"], st["n_opt"]])
        a = np.array(rows, float).mean(0)
        print(f"{p:2d} {m} {p*(m+1):4d} {(m+1)**p:8d} | {100*a[0]:6.3f}  {100*a[1]:6.1f}  | {100*a[2]:5.1f}  {100*a[3]:5.1f}  {100*a[4]:5.1f} | {a[5]:.2f} | {a[6]:.1f}", flush=True)

t0 = time.time()
run("v2 generator (student's model), unfiltered", V.make_instance_v2, [(4,2),(6,2),(8,2),(10,2),(4,3),(6,3),(8,3),(5,4),(7,4)])
run("paper model (channel-indep., beta 1..5 linear, gamma=15)", paper_inst, [(4,2),(6,2),(8,2),(10,2),(6,3),(8,3),(7,4)])
print("time", round(time.time() - t0, 1), "s")
