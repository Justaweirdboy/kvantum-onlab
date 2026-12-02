"""Feasibility check 3: re-use the EXISTING ibm_kingston counts (no new QPU time). Push every measured sample through
a classical decoder (invalid register -> uniformly random option, or greedy-free 'keep if valid') and then 1-opt, and
compare P(opt) per sample with uniform-random-start 1-opt on the same instances."""
from lib import *
RUN = os.path.join(os.path.dirname(HERE), "results_v3", "hw", "runs", "submit_20261118_162738")
rng = np.random.default_rng(0)
out = {}
for fn in sorted(os.listdir(RUN)):
    if not fn.startswith("result_"):
        continue
    d = json.load(open(os.path.join(RUN, fn)))
    for circ in d["circuits"]:
        p, m, seed = 4, 2, circ["seed"]; s = m + 1
        inst = V.make_instance_v2(p, m, seed)
        C = cost_tensor(inst); c = C.ravel(); is_opt = c == c.min()
        final, _ = ls_table(C); hit = is_opt[final]
        S = n_valid = raw = ls_valid = 0.0; rep = 0.0
        for key, n in circ["counts"].items():
            bits = [int(ch) for ch in key.replace(" ", "")[::-1]]
            regs = [bits[k * s:(k + 1) * s] for k in range(p)]
            S += n
            valid = all(sum(rg) == 1 for rg in regs)
            if valid:
                a = [rg.index(1) for rg in regs]
                idx = int(np.ravel_multi_index(a, C.shape))
                n_valid += n; raw += n * is_opt[idx]; ls_valid += n * hit[idx]; rep += n * hit[idx]
            else:
                # repair: valid registers kept, each invalid register replaced by a uniform option (expectation, exact)
                opts = [[rg.index(1)] if sum(rg) == 1 else list(range(s)) for rg in regs]
                import itertools
                combos = list(itertools.product(*opts))
                rep += n * np.mean([hit[np.ravel_multi_index(a, C.shape)] for a in combos])
        key = (circ["config"], circ["r"], d["dd"])
        out.setdefault(key, []).append(dict(seed=seed, valid=n_valid / S, raw=raw / S, post=raw / max(n_valid, 1),
                                            ls_post=ls_valid / max(n_valid, 1), ls_repair=rep / S, ls_uniform=float(hit.mean())))
print("mean over the 5 instances, % ; LS-uniform = random start + 1-opt on the same 5 instances")
print(f"{'config':15s} r dd | valid | P(opt) raw | post-sel | valid->1opt | all samples repaired->1opt | LS-uniform | repaired>LS-uniform")
res = {}
for key in sorted(out):
    v = out[key]; f = lambda k: 100 * np.mean([x[k] for x in v])
    wins = sum(x["ls_repair"] > x["ls_uniform"] for x in v)
    print(f"{key[0]:15s} {key[1]} {int(key[2])} | {f('valid'):5.1f} | {f('raw'):5.2f} | {f('post'):5.1f} | {f('ls_post'):5.1f} | {f('ls_repair'):5.1f} | {f('ls_uniform'):5.1f} | {wins}/5")
    res["|".join(map(str, key))] = v
json.dump(res, open(os.path.join(HERE, "exp3_hw_ls.json"), "w"))
# ideal reference for the same instances
for r in (3, 4):
    q = []; h = []
    for seed in (1013, 1016, 1019, 1020, 1021):
        inst = V.make_instance_v2(4, 2, seed); C = cost_tensor(inst); c = C.ravel(); is_opt = c == c.min()
        final, _ = ls_table(C); hit = is_opt[final]
        g, b = ramp(*RAMP_SEQ[r], r); pr = qaoa_probs(C, scale_of(inst), g, b, "seq")
        q.append(pr[is_opt].sum()); h.append(pr[hit].sum())
    print(f"ideal r={r}: P(opt) {100*np.mean(q):.1f}  QAOA->1opt {100*np.mean(h):.1f}")
