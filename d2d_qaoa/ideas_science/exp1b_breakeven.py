"""Feasibility check 1b: break-even depth r*(p): the smallest ramp depth at which ideal fixed-ramp CP-QAOA has the
same mean per-sample P(opt) as ONE random-start 1-opt restart. Ramp (dg, db) = the r=12 choice for every r >= 12."""
from lib import *
t0 = time.time()
RS = [12, 16, 24, 32, 48, 64, 96]
rows = []
for m, ps, ni in ((2, range(4, 12), 12), (3, range(4, 9), 12)):
    for p in ps:
        n_i = ni if (m + 1) ** p < 150000 else 6
        for seed in range(1000, 1000 + n_i):
            inst = V.make_instance_v2(p, m, seed)
            C = cost_tensor(inst); c = C.ravel(); is_opt = c == c.min()
            final, _ = ls_table(C); hit = is_opt[final]
            sc = scale_of(inst)
            row = dict(p=p, m=m, seed=seed, ls=float(hit.mean()))
            for r in RS:
                g, b = ramp(*RAMP_SEQ[12], r)
                pr = qaoa_probs(C, sc, g, b, "seq")
                row[f"q{r}"] = float(pr[is_opt].sum()); row[f"h{r}"] = float(pr[hit].sum())
            rows.append(row)
        sub = [x for x in rows if x["p"] == p and x["m"] == m]
        mean = lambda k: np.mean([x[k] for x in sub])
        q = [mean(f"q{r}") for r in RS]
        rstar = next((RS[i] for i in range(len(RS)) if q[i] >= mean("ls")), None)
        if rstar and rstar != RS[0]:
            i = RS.index(rstar); rstar = RS[i-1] + (RS[i]-RS[i-1]) * (mean("ls")-q[i-1]) / (q[i]-q[i-1])
        wins = {r: int(sum(x[f"q{r}"] > x["ls"] for x in sub)) for r in RS}
        print(f"m={m} p={p:2d} n={len(sub):2d} LS {100*mean('ls'):5.1f} | Q: " + " ".join(f"r{r} {100*v:5.1f}" for r, v in zip(RS, q))
              + f" | r* ~ {rstar if rstar is None else round(rstar,1)} | QAOA>LS instances {wins} | {time.time()-t0:4.0f}s", flush=True)
json.dump(rows, open(os.path.join(HERE, "exp1b_breakeven.json"), "w"))
