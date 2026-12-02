"""Feasibility check 1: how do per-sample P(opt) of (a) the fixed-ramp CP-QAOA, (b) random-start 1-opt local search and
(c) QAOA sample -> 1-opt (hybrid) scale with the number of pairs p, for m = 2 and m = 3 channels?
Ideal simulation in the feasible subspace ((m+1)^p amplitudes), unfiltered v2 instances (seeds 1000..)."""
from lib import *
t0 = time.time()
NI = int(sys.argv[1]) if len(sys.argv) > 1 else 16
RS = [4, 8, 12, 24]
PAR = {4: RAMP_SEQ[4], 8: RAMP_SEQ[8], 12: RAMP_SEQ[12], 24: RAMP_SEQ[12]}   # r=24: r=12 parameters reused (exploratory)
rows = []
for m, ps in ((2, range(4, 13)), (3, range(4, 10))):
    for p in ps:
        for seed in range(1000, 1000 + NI):
            inst = V.make_instance_v2(p, m, seed)
            C = cost_tensor(inst); c = C.ravel(); opt = c.min(); is_opt = c == opt
            final, steps = ls_table(C)
            hit = is_opt[final]
            row = dict(p=p, m=m, seed=seed, N=c.size, n_opt=int(is_opt.sum()), p_rand=float(is_opt.mean()),
                       greedy_opt=bool(greedy_opt(inst, opt)), ls=float(hit.mean()),
                       ls_evals=float((steps.mean() + 1) * p * m), n_locmin=int((final == np.arange(c.size)).sum()),
                       opt_refuses=bool(((np.argwhere(C == opt) == m).any(1)).all()))
            sc = scale_of(inst)
            for r in RS:
                g, b = ramp(*PAR[r], r)
                pr = qaoa_probs(C, sc, g, b, "seq")
                row[f"q{r}"] = float(pr[is_opt].sum())
                row[f"h{r}"] = float(pr[hit].sum())
                row[f"ex{r}"] = float(pr @ (c - opt) / opt) if opt > 0 else None
            rows.append(row)
        sub = [x for x in rows if x["p"] == p and x["m"] == m]
        f = lambda k: 100 * np.mean([x[k] for x in sub])
        print(f"m={m} p={p:2d} N={sub[0]['N']:7d} rand {f('p_rand'):6.3f} | LS {f('ls'):5.1f} (evals {np.mean([x['ls_evals'] for x in sub]):5.0f}, locmin {np.mean([x['n_locmin'] for x in sub]):6.1f}) | "
              + " ".join(f"r{r}: Q {f(f'q{r}'):5.1f} H {f(f'h{r}'):5.1f}" for r in RS) + f" | {time.time()-t0:5.0f}s", flush=True)
json.dump(rows, open(os.path.join(HERE, "exp1_scaling.json"), "w"))
print("\nexponents: slope of mean log2 P(opt) vs p (bits per added pair; more negative = decays faster)")
for m in (2, 3):
    sub = [x for x in rows if x["m"] == m]
    ps = sorted({x["p"] for x in sub})
    for k in ["p_rand", "ls"] + [f"q{r}" for r in RS] + [f"h{r}" for r in RS]:
        y = [np.mean(np.log2([max(x[k], 1e-300) for x in sub if x["p"] == p])) for p in ps]
        a, b = np.polyfit(ps, y, 1)
        ya = [np.log2(np.mean([x[k] for x in sub if x["p"] == p])) for p in ps]
        a2, _ = np.polyfit(ps, ya, 1)
        print(f"  m={m} {k:7s} geo-mean slope {a:+.3f}  arith-mean slope {a2:+.3f}")
