"""How loose is 'INTERP hit maxiter, so trained values are lower bounds'?  Own feasible-subspace simulator (no d2d imports),
energy objective, cp_seq, r=6: restart from the stored COBYLA result and continue with L-BFGS-B (numerical gradient) to convergence."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "2"
import ctypes, json, math, itertools, sys
import numpy as np
if os.name == "nt":
    k = ctypes.windll.kernel32; k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000)
from scipy.optimize import minimize
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results_v3")
J = lambda f: json.load(open(os.path.join(R, f), encoding="utf-8"))
idata, sel, ir, fr = J("instances.json"), J("ramp_selection.json"), J("interp.json")["rows"], J("fixed_ramp.json")["rows"]

class Sim:
    def __init__(self, inst):
        p, m = inst["p"], inst["m"]; s = m + 1
        b, g = np.array(inst["beta"]), np.array(inst["gamma"])
        A = np.array(list(itertools.product(range(s), repeat=p)))
        c = np.zeros(len(A))
        for k in range(p):
            c += (A[:, k] == m) * g[k]
            for l in range(p):
                if l != k:
                    c += ((A[:, k] == A[:, l]) & (A[:, k] < m)) * b[k, l, np.minimum(A[:, k], m - 1)]
        n = p * s; h = np.zeros(n); Q = np.zeros((n, n))
        for k in range(p):
            h[k * s + m] += g[k]
            for l in range(k + 1, p):
                for j in range(m):
                    Q[k * s + j, l * s + j] += b[k, l, j] + b[l, k, j]
        hz = -(h / 2 + (Q + Q.T).sum(1) / 4)
        self.scale = max(np.abs(hz).max(), np.abs(Q).max() / 4)
        self.c, self.p, self.s, self.N = c, p, s, len(A)
        self.opt = c.min(); self.is_opt = c == self.opt
    def mixer(self, beta):
        s = self.s; M = np.eye(s, dtype=complex)
        for a, b in [(0, 1), (1, 2), (2, 0)]:
            E = np.eye(s, dtype=complex); E[a, a] = E[b, b] = math.cos(2 * beta); E[a, b] = E[b, a] = 1j * math.sin(2 * beta)
            M = E @ M
        return M
    def probs(self, x):
        r = len(x) // 2
        psi = np.full(self.N, 1 / math.sqrt(self.N), complex)
        for l in range(r):
            psi = psi * np.exp(-1j * x[l] * self.c / self.scale)
            t = psi.reshape((self.s,) * self.p); M = self.mixer(x[r + l])
            for ax in range(self.p):
                t = np.moveaxis(np.tensordot(M, t, axes=([1], [ax])), 0, ax)
            psi = t.reshape(-1)
        return np.abs(psi) ** 2

for size, nI in (((4, 2), 30), ((6, 2), 12)):
    tests = [i for i in idata["instances"] if (i["p"], i["m"]) == size and i["role"] == "test"][:nI]
    out = []
    for inst in tests:
        sim = Sim(inst)
        row = next(x for x in ir if (x["p"], x["m"]) == size and x["seed"] == inst["seed"] and x["method"] == "cp_seq" and x["objective"] == "energy" and x["r"] == 6)
        x0 = np.array(row["params"])
        pr0 = sim.probs(x0)
        assert abs(pr0[sim.is_opt].sum() - row["p_opt"]) < 1e-9 and abs(pr0 @ sim.c - row["train_obj"]) < 1e-7, "own simulator does not reproduce the stored trained row"
        f = lambda z: float(sim.probs(z) @ sim.c)
        res = minimize(f, x0, method="L-BFGS-B", options=dict(maxiter=3000, maxfun=200000, ftol=1e-13, gtol=1e-9))
        pr1 = sim.probs(res.x)
        r12 = next(x for x in fr if (x["p"], x["m"]) == size and x["seed"] == inst["seed"] and x["method"] == "cp_seq" and x["select"] == "sel12" and x["r"] == 12)
        out.append((row["p_opt"], pr1[sim.is_opt].sum(), (row["train_obj"] - sim.opt) / sim.opt, (res.fun - sim.opt) / sim.opt, row["ramp_p_opt"], r12["p_opt"], res.nfev, row["nfev"], res.x[6:].min()))
    o = np.array(out)
    print(f"{size} n={len(o)} cp_seq energy r=6: stored COBYLA P(opt) {100*o[:,0].mean():.1f}% -> continued to convergence {100*o[:,1].mean():.1f}% "
          f"(improved on {100*(o[:,1]>o[:,0]+1e-9).mean():.0f}% of instances, max gain {100*(o[:,1]-o[:,0]).max():.1f} pts) | rel. excess energy {100*o[:,2].mean():.1f}% -> {100*o[:,3].mean():.1f}%")
    print(f"      fixed ramp r=6: {100*o[:,4].mean():.1f}%   fixed ramp r=12: {100*o[:,5].mean():.1f}%   converged INTERP r=6 >= ramp r=12 on {100*(o[:,1]>=o[:,5]).mean():.0f}% of instances"
          f" | extra nfev mean {o[:,6].mean():.0f} (stored nfev {o[:,7].mean():.0f}) | min beta after convergence {o[:,8].min():.3f}")
    sys.stdout.flush()
