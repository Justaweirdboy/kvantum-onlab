"""Feasibility check 5: how much coefficient precision does each formulation of the SAME instance need?
Model of an analog annealer's control error: Ising coefficients are auto-scaled to h in [-4, 4], J in [-1, 1] and each
programmed h_i, J_ij gets independent Gaussian noise of standard deviation sigma. We ask how often the ground state
of the PERTURBED problem is still a true optimum of the channel assignment (brute force, no annealer dynamics).
Formulations: one-hot + penalty (the starting paper), domain-wall + chain penalty, and 'cost only' (constraints kept
by the mixer, as in the constraint-preserving QAOA: only the objective is programmed)."""
from lib import *
import itertools
t0 = time.time()

def fwht(a):
    a = a.copy(); n = a.size; h = 1
    while h < n:
        a = a.reshape(-1, 2, h); a = np.stack([a[:, 0] + a[:, 1], a[:, 0] - a[:, 1]], 1).reshape(-1); h *= 2
    return a

def paper_instance(p, m, seed):
    """Starting-paper style: channel-independent beta = P f^2 / d^3.5, linearly quantised to 1..5, gamma = 15."""
    rng = np.random.default_rng([seed, p, m, 99])
    pts = rng.uniform(0, 500, (p, 2)); P = rng.uniform(1, 10, p); f = np.clip(rng.rayleigh(1.0, p), 0, 1000)
    d = np.linalg.norm(pts[:, None] - pts[None], axis=2) + np.eye(p)
    raw = P[:, None] * f[:, None] ** 2 / d ** 3.5
    off = ~np.eye(p, dtype=bool)
    lo, hi = raw[off].min(), raw[off].max()
    q = np.rint(1 + 4 * (raw - lo) / (hi - lo)) * off
    return dict(p=p, m=m, seed=seed, beta=np.repeat(q[:, :, None], m, 2), gamma=np.full(p, 15.0))

def onehot_table(inst, lam):
    """Energy of every bit string of the p*(m+1) one-hot QUBO with penalty lam; also the decoded assignment index or -1."""
    p, m = inst["p"], inst["m"]; s = m + 1; n = p * s
    bits = ((np.arange(2 ** n)[:, None] >> np.arange(n)) & 1).astype(np.float64)
    E = np.zeros(2 ** n)
    for k in range(p):
        E += inst["gamma"][k] * bits[:, k * s + m]
        E += lam * (bits[:, k * s:(k + 1) * s].sum(1) - 1) ** 2
        for l in range(p):
            if l != k:
                for j in range(m):
                    E += inst["beta"][k, l, j] * bits[:, k * s + j] * bits[:, l * s + j]
    valid = np.all([bits[:, k * s:(k + 1) * s].sum(1) == 1 for k in range(p)], 0)
    a = np.stack([bits[:, k * s:(k + 1) * s].argmax(1) for k in range(p)], 1)
    idx = np.where(valid, np.ravel_multi_index(a.T, (s,) * p), -1)
    return E, idx

def dw_table(inst, kappa):
    """Domain-wall encoding: m spins per pair, virtual spins -1 / +1 at the ends; x_j = (s_j - s_{j-1}) / 2."""
    p, m = inst["p"], inst["m"]; s = m + 1; n = p * m
    sp = 1.0 - 2.0 * ((np.arange(2 ** n)[:, None] >> np.arange(n)) & 1)       # spins +-1
    x = np.zeros((2 ** n, p, s)); walls = np.zeros((2 ** n, p))
    for k in range(p):
        ch = np.concatenate([-np.ones((2 ** n, 1)), sp[:, k * m:(k + 1) * m], np.ones((2 ** n, 1))], 1)
        x[:, k, :] = (ch[:, 1:] - ch[:, :-1]) / 2
        walls[:, k] = (1 - ch[:, 1:] * ch[:, :-1]).sum(1) / 2
    E = kappa * (walls - 1).sum(1)
    for k in range(p):
        E += inst["gamma"][k] * x[:, k, m]
        for l in range(p):
            if l != k:
                for j in range(m):
                    E += inst["beta"][k, l, j] * x[:, k, j] * x[:, l, j]
    valid = (walls == 1).all(1)
    idx = np.where(valid, np.ravel_multi_index(x.argmax(2).T, (s,) * p), -1)
    return E, idx

def resilience(E, idx, c, sigmas, ndraw, rng, restrict=None):
    """restrict: boolean mask of the states the device can reach (None = all bit strings)."""
    n = int(round(math.log2(E.size)))
    w = fwht(E) / E.size
    wt = np.array([bin(i).count("1") for i in range(E.size)])
    assert np.abs(w[wt > 2]).max() < 1e-8 * max(1, np.abs(w).max()), "not quadratic"
    hmask = (wt == 1) & (np.abs(w) > 1e-12); jmask = (wt == 2) & (np.abs(w) > 1e-12)
    scale = max(np.abs(w[wt == 1]).max() / 4, np.abs(w[wt == 2]).max())
    opt = c.min(); out = {}
    # dynamic range diagnostics: smallest energy gap that separates optimum from the next feasible cost, in scaled units
    feas_costs = np.unique(c); gap = (feas_costs[1] - feas_costs[0]) / scale if len(feas_costs) > 1 else float("nan")
    for sg in sigmas:
        hits = feas = 0; exc = []
        for _ in range(ndraw):
            w2 = w / scale
            noise = np.zeros_like(w2)
            noise[hmask] = rng.normal(0, sg, hmask.sum()); noise[jmask] = rng.normal(0, sg, jmask.sum())
            E2 = fwht(w2 + noise)
            if restrict is not None:
                E2 = np.where(restrict, E2, np.inf)
            g = int(E2.argmin())
            if idx[g] >= 0:
                feas += 1; hits += c[idx[g]] == opt; exc.append((c[idx[g]] - opt) / opt if opt > 0 else 0.0)
        out[sg] = (hits / ndraw, feas / ndraw, float(np.mean(exc)) if exc else float("nan"))
    return out, gap, int(hmask.sum() + jmask.sum())

def min_strength(table_fn, inst, c, lo, hi):
    """Smallest penalty strength (bisection) for which the unperturbed ground state is feasible and optimal."""
    for _ in range(14):
        mid = (lo + hi) / 2
        E, idx = table_fn(inst, mid); g = int(E.argmin())
        ok = idx[g] >= 0 and c[idx[g]] == c.min()
        lo, hi = (lo, mid) if ok else (mid, hi)
    return hi

SIG = [0.005, 0.01, 0.02, 0.05]
ND, NI = 100, 8
rng = np.random.default_rng(5)
res = []
for fam, (p, m) in (("paper-quantised", (5, 2)), ("v2", (5, 2)), ("paper-quantised", (4, 3)), ("v2", (4, 3))):
    acc = {}
    for seed in range(1000, 1000 + NI):
        inst = paper_instance(p, m, seed) if fam.startswith("paper") else V.make_instance_v2(p, m, seed)
        C = cost_tensor(inst); c = C.ravel(); gmax = float(inst["gamma"].max())
        if c.min() == 0:
            continue      # trivial instance (everything fits without interference)
        forms = {}
        lam_min = min_strength(onehot_table, inst, c, 0.0, 4 * gmax); kap_min = min_strength(dw_table, inst, c, 0.0, 8 * gmax)
        forms[f"one-hot, lambda = {'16 (paper)' if fam.startswith('paper') else 'gmax+1'}"] = onehot_table(inst, 16.0 if fam.startswith("paper") else gmax + 1) + (None,)
        forms["one-hot, lambda = 1.1 x minimal"] = onehot_table(inst, 1.1 * lam_min) + (None,)
        forms["one-hot, lambda = 3 gmax"] = onehot_table(inst, 3 * gmax) + (None,)
        forms["domain-wall, kappa = 1.1 x minimal"] = dw_table(inst, 1.1 * kap_min) + (None,)
        forms["domain-wall, kappa = 2 x minimal"] = dw_table(inst, 2 * kap_min) + (None,)
        E0, idx0 = onehot_table(inst, 0.0)
        forms["cost only (constraint kept by mixer)"] = (E0, idx0, idx0 >= 0)
        for name, (E, idx, restrict) in forms.items():
            o, gap, nco = resilience(E, idx, c, SIG, ND, rng, restrict)
            a = acc.setdefault(name, {"gap": [], "nco": [], **{sg: [] for sg in SIG}})
            a["gap"].append(gap); a["nco"].append(nco)
            for sg in SIG: a[sg].append(o[sg])
        acc.setdefault("_lam", []).append((lam_min, kap_min, gmax))
    lm = np.array(acc.pop("_lam"))
    print(f"\n{fam}, p={p}, m={m}: {len(lm)} non-trivial instances; minimal lambda / gmax = {np.mean(lm[:,0]/lm[:,2]):.2f}, minimal kappa / gmax = {np.mean(lm[:,1]/lm[:,2]):.2f}   [{time.time()-t0:.0f}s]")
    print(f"  {'formulation':40s} coeffs  opt-gap/scale | P(ground state optimal) [P(feasible)] at sigma = " + ", ".join(map(str, SIG)))
    for name, a in acc.items():
        cells = "  ".join(f"{100*np.mean([x[0] for x in a[sg]]):5.1f} [{100*np.mean([x[1] for x in a[sg]]):5.1f}]" for sg in SIG)
        print(f"  {name:40s} {np.mean(a['nco']):5.0f}  {np.mean(a['gap']):8.4f}     | {cells}")
        res.append(dict(family=fam, p=p, m=m, formulation=name, gap=float(np.mean(a["gap"])), **{str(sg): [float(np.mean([x[0] for x in a[sg]])), float(np.mean([x[1] for x in a[sg]]))] for sg in SIG}))
json.dump(res, open(os.path.join(HERE, "exp5_precision.json"), "w"))
