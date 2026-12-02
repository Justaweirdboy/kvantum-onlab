"""Feasibility check 4: does a 3-parameter noise model explain the existing ibm_kingston data?
  valid(N)        = A * exp(-e_leak * N_cz)                      (W-only gives A: readout + state prep)
  P(opt | valid)  = f * P_ideal + (1 - f) * P_uniform,  f = exp(-e_in * N_cz)
Fit on some circuits, check on the others, then extrapolate raw P(opt) = valid * P(opt|valid) to other depths."""
from lib import *
RUN = os.path.join(os.path.dirname(HERE), "results_v3", "hw", "runs", "submit_20261118_162738")
sub = json.load(open(os.path.join(RUN, "submission.json")))
cz = {t["name"]: t["cz"] for t in sub["transpile"]}
data = {}
for fn in sorted(os.listdir(RUN)):
    if fn.startswith("result_"):
        d = json.load(open(os.path.join(RUN, fn)))
        for c in d["circuits"]:
            data.setdefault((c["config"], c["r"]), []).append((cz[c["name"]], c["metrics"]["feasible_raw"], c["metrics"]["p_opt_post"], c["seed"], d["dd"]))
ideal = {}
for seed in (1013, 1016, 1019, 1020, 1021):
    inst = V.make_instance_v2(4, 2, seed); C = cost_tensor(inst); c = C.ravel(); is_opt = c == c.min(); sc = scale_of(inst)
    for r in range(1, 13):
        par = RAMP_SEQ.get(r) or RAMP_SEQ[min(RAMP_SEQ, key=lambda k: abs(k - r))]
        g, b = ramp(*par, r); ideal[(seed, r)] = float(qaoa_probs(C, sc, g, b, "seq")[is_opt].sum())
    ideal[(seed, "u")] = float(is_opt.mean())
m = lambda key, i: float(np.mean([x[i] for x in data[key]]))
print("config, r, mean CZ, valid %, post-selected P(opt) %")
for k in sorted(data): print("  ", k, round(m(k, 0)), round(100 * m(k, 1), 1), round(100 * m(k, 2), 2))
# leak: fit on w_only (N=40) and cp_seq r=3; predict cp_seq r=4, gamma0 r=1, wrong r=3
N0, v0 = m(("w_only", 0), 0), m(("w_only", 0), 1)
N3, v3 = m(("cp_seq", 3), 0), m(("cp_seq", 3), 1)
e_leak = math.log(v0 / v3) / (N3 - N0); A = v0 * math.exp(e_leak * N0)
print(f"\nfit on W-only + CP r=3:  A = {A:.3f}, e_leak = {100*e_leak:.3f} % per CZ")
for k in (("cp_seq", 4), ("gamma0_cp_seq", 1), ("wrong_cp_seq", 3)):
    print(f"  held-out {k}: valid predicted {100*A*math.exp(-e_leak*m(k,0)):5.1f} %  measured {100*m(k,1):5.1f} %")
# in-subspace: f from cp_seq r=3, predict r=4
def f_of(key):
    r = key[1]
    fs = [(x[2] - ideal[(x[3], "u")]) / (ideal[(x[3], r)] - ideal[(x[3], "u")]) for x in data[key]]
    return float(np.mean(fs))
f3 = f_of(("cp_seq", 3)); e_in = -math.log(f3) / N3
print(f"fit on CP r=3: f = {f3:.3f}, e_in = {100*e_in:.3f} % per CZ")
f4p = math.exp(-e_in * m(("cp_seq", 4), 0))
pid4 = np.mean([ideal[(s, 4)] for s in (1013, 1016, 1019, 1020, 1021)]); pu = np.mean([ideal[(s, "u")] for s in (1013, 1016, 1019, 1020, 1021)])
print(f"  held-out CP r=4: post-selected P(opt) predicted {100*(f4p*pid4+(1-f4p)*pu):5.2f} %  measured {100*m(('cp_seq',4),2):5.2f} %   (f measured {f_of(('cp_seq',4)):.3f}, predicted {f4p:.3f})")
print(f"calibration: mean CZ error on the ring {100*sub['region']['used_detail']['mean_cz_err']:.3f} %, mean readout error {100*sub['region']['used_detail']['mean_readout_err']:.2f} %")
# extrapolation in depth at 12 qubits: CZ(r) = 40 + r * (N3 - 40) / 3
per_layer = (N3 - N0) / 3
print(f"\n12 qubits, CZ per layer = {per_layer:.0f}; predicted raw P(opt) vs depth (trivial no-refusal sampler: 6.25 %, 1-opt restart: 35.8 %)")
for r in range(1, 13):
    N = N0 + r * per_layer; v = A * math.exp(-e_leak * N); f = math.exp(-e_in * N)
    pid = np.mean([ideal[(s, r)] for s in (1013, 1016, 1019, 1020, 1021)])
    post = f * pid + (1 - f) * pu
    print(f"  r={r:2d} CZ {N:5.0f} valid {100*v:5.1f}  ideal {100*pid:5.1f}  post {100*post:5.1f}  raw {100*v*post:5.2f}")
# what CZ error would be needed? scale both rates by a common factor x and ask when raw P(opt) at the best depth beats 6.25 % / 35.8 %
print("\nrequired improvement: all error rates (incl. the readout/prep factor's deficit) scaled by x")
for x in (1, 0.5, 0.25, 0.1, 0.05, 0.02):
    best = max(((A ** x) * math.exp(-x * e_leak * (N0 + r * per_layer)) * (math.exp(-x * e_in * (N0 + r * per_layer)) * np.mean([ideal[(s, r)] for s in (1013, 1016, 1019, 1020, 1021)]) + (1 - math.exp(-x * e_in * (N0 + r * per_layer))) * pu), r) for r in range(1, 13))
    print(f"  x = {x:5.2f}: best raw P(opt) {100*best[0]:5.1f} % at r = {best[1]}")
