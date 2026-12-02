"""Klasszikus es QAOA-mintavetelezo mercek (varhato kiertekelesszam az optimumig)."""
from mcmc_core import *
import json

RAMPS = json.load(open(os.path.join(ROOT, "results_scale", "scale_m2.json")))["ramps"]


def sa_first_hit(inst, c, rng, R, L, T0, T1, budget):
    """Masolat a hullam1/merokeret/mk_base.sa_chain logikajarol (csak olvasott referencia): R fuggetlen lanc, L hosszu
    ujrainditasok; visszaadja az elso talalat kiertekelesi sorszamat (inf, ha nincs). 1 kiertekeles = 1 beolvasas."""
    p, m = inst["p"], inst["m"]
    w = np.array([(m + 1) ** (p - 1 - k) for k in range(p)])
    opt = c.min()
    is_opt = np.abs(c - opt) < 1e-9
    first = np.full(R, np.inf)
    ar = np.arange(R)
    ratio = T1 / T0
    for t in range(budget):
        ph = t % L
        if ph == 0:
            a = rng.integers(0, m + 1, (R, p))
            idx = a @ w
            cc = c[idx]
            hit = is_opt[idx]
        else:
            k = rng.integers(0, p, R)
            j = rng.integers(0, m, R)
            old = a[ar, k]
            j = j + (j >= old)
            nidx = idx + (j - old) * w[k]
            cn = c[nidx]
            Temp = T0 * ratio ** ((ph - 1) / max(L - 2, 1))
            acc = (cn <= cc) | (rng.random(R) < np.exp(-(cn - cc) / Temp))
            a[ar[acc], k[acc]] = j[acc]
            idx = np.where(acc, nidx, idx)
            cc = np.where(acc, cn, cc)
            hit = is_opt[nidx]
        newly = hit & np.isinf(first)
        first[newly] = t + 1
        if not np.isinf(first).any():
            break
    return first


def classical_benchmarks(inst, C, seed):
    p, m = inst["p"], inst["m"]
    sim = S.Sim(inst, C.reshape((3,) * p))
    is_opt = sim.is_opt
    final, steps = S.ls_table(C.reshape((3,) * p))
    hit = is_opt[final]
    ev = S.ls_evals(steps, p, m)
    q1 = float(hit.mean())
    out = dict(n_opt=int(is_opt.sum()), N=int(is_opt.size), uniform_evals=is_opt.size / is_opt.sum())
    out["opt1_q"] = q1
    out["opt1_evals_per_restart"] = float(ev.mean())
    out["opt1_evals_to_hit"] = float(ev.mean() / q1) if q1 > 0 else None
    rng = np.random.default_rng([seed, p, 91])
    gmax = float(np.max(inst["gamma"]))
    for name, (L, T0, T1, R, bud) in dict(sa_tuned=(10, 0.05, 0.005, 400, 4000),
                                           sa_proj=(3001, gmax, 0.1, 100, 40000)).items():
        f = sa_first_hit(inst, C, rng, R, L, T0, T1, bud)
        fin = np.isfinite(f)
        out[name + "_evals_to_hit"] = float(f[fin].mean()) if fin.any() else None
        out[name + "_hit_frac"] = float(fin.mean())
    for r in (3, 12):
        pr = sim.probs(RAMPS[str(r)]["dg"], RAMPS[str(r)]["db"], r)
        out[f"qaoa_r{r}_p_opt"] = float(pr[is_opt].sum())
        out[f"qaoa_r{r}_shots_to_hit"] = float(1 / pr[is_opt].sum())
    return out
