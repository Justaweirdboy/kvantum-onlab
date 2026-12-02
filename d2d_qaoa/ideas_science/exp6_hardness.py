"""Feasibility check 6 (analysis of exp1/exp1b output only): is QAOA relatively better on the instances where 1-opt is bad?"""
from lib import *
from scipy.stats import spearmanr
rows = json.load(open(os.path.join(HERE, "exp1_scaling.json")))
print("per (m, p): Spearman rho between LS P(opt) and QAOA r=12 P(opt) across the 16 instances; QAOA/LS ratio in the LS-hard half vs LS-easy half")
for m in (2, 3):
    for p in sorted({x["p"] for x in rows if x["m"] == m}):
        sub = [x for x in rows if x["m"] == m and x["p"] == p]
        ls = np.array([x["ls"] for x in sub]); q = np.array([x["q12"] for x in sub]); q24 = np.array([x["q24"] for x in sub])
        o = np.argsort(ls); hard, easy = o[:8], o[8:]
        print(f"  m={m} p={p:2d} rho={spearmanr(ls, q).statistic:+.2f} | LS hard/easy half {100*ls[hard].mean():5.1f}/{100*ls[easy].mean():5.1f} | r12 QAOA {100*q[hard].mean():5.1f}/{100*q[easy].mean():5.1f} | r24 QAOA {100*q24[hard].mean():5.1f}/{100*q24[easy].mean():5.1f} | min LS {100*ls.min():.1f}, instances with QAOA r24 > LS: {int((q24>ls).sum())}/16, opt refuses: {sum(x['opt_refuses'] for x in sub)}/16")
rows = json.load(open(os.path.join(HERE, "exp1b_breakeven.json")))
print("\nratio mean QAOA / mean LS (ideal, per sample) vs p")
for m in (2, 3):
    for p in sorted({x["p"] for x in rows if x["m"] == m}):
        sub = [x for x in rows if x["m"] == m and x["p"] == p]
        l = np.mean([x["ls"] for x in sub])
        print(f"  m={m} p={p:2d} " + " ".join(f"r{r}: {np.mean([x[f'q{r}'] for x in sub])/l:4.2f}" for r in (12, 24, 48, 96)) + "   hybrid(QAOA->1opt)/LS " + " ".join(f"r{r}: {np.mean([x[f'h{r}'] for x in sub])/l:4.2f}" for r in (12, 24, 48, 96)))
