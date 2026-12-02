"""Error budget of the 2026-11-18 ibm_kingston run from the saved raw counts + the calibration stored with the job.
Read-only on the project; no network, no account. Output: error_budget.txt / error_budget.json next to this file.
"""
import json, math, os, sys, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(HERE, "..", "results_v3", "hw", "runs", "submit_20261118_162738")
JOBS = {"dd1": "dbus7qff8rhs73bmt1rg", "dd0": "dbus7qlarooc73fki3fg"}
out_lines = []
def P(*a):
    s = " ".join(str(x) for x in a); out_lines.append(s); print(s)

from qiskit import qpy
sub = json.load(open(os.path.join(RUN, "submission.json"), encoding="utf-8"))
res = {t: json.load(open(os.path.join(RUN, f"result_{j}.json"), encoding="utf-8")) for t, j in JOBS.items()}
isa = qpy.load(open(os.path.join(RUN, "isa_circuits.qpy"), "rb"))
names = sub["circuit_names"]
cal = res["dd0"]["calibration_at_job_time"]
qcal = {i: {p["name"]: p["value"] for p in q} for i, q in enumerate(cal["qubits"])}
qdate = {i: {p["name"]: p["date"] for p in q} for i, q in enumerate(cal["qubits"])}
gerr = {}
for g in cal["gates"]:
    for p in g["parameters"]:
        if p["name"] == "gate_error":
            gerr[(g["gate"], tuple(g["qubits"]))] = p["value"]
ring = sub["region"]["used_ring"]
P("calibration 'last_update_date':", cal["last_update_date"], "| job created:", res["dd0"]["job_creation_date"])
P("dates of the ring's calibration entries:", dict(collections.Counter(qdate[q][k][:10] for q in ring for k in ("T1", "readout_error"))))

# ---- per-circuit structure from the ISA circuits: measured physical qubit per clbit, CZ per edge, 1q gates, idle time
def structure(c):
    meas, cz, n1 = {}, collections.Counter(), collections.Counter()
    for ci in c.data:
        qs = tuple(c.find_bit(q).index for q in ci.qubits)
        if ci.operation.name == "measure":
            meas[c.find_bit(ci.clbits[0]).index] = qs[0]
        elif ci.operation.name == "cz":
            cz[tuple(sorted(qs))] += 1
        elif ci.operation.name in ("sx", "x"):
            n1[qs[0]] += 1
    return meas, cz, n1
S = [structure(c) for c in isa]

def cal_fidelity(k):
    """product of (1-e) over CZ and sx/x gates (calibration at job time); readout handled separately"""
    meas, cz, n1 = S[k]
    lf = 0.0
    for e, n in cz.items():
        v = gerr.get(("cz", e), gerr.get(("cz", e[::-1])))
        lf += n * math.log(1 - v)
    f_cz = math.exp(lf)
    l1 = sum(n * math.log(1 - gerr[("sx", (q,))]) for q, n in n1.items())
    return f_cz, math.exp(l1)

# ---- tensored readout model from prob_meas0_prep1 / prob_meas1_prep0
def A_of(q):
    p01 = qcal[q]["prob_meas1_prep0"]; p10 = qcal[q]["prob_meas0_prep1"]
    return np.array([[1 - p01, p10], [p01, 1 - p10]])          # column = prepared, row = measured
def apply_axes(vec, mats):                                      # mats[i] acts on bit i (little-endian index)
    n = len(mats); t = vec.reshape((2,) * n)
    for i, M in enumerate(mats):
        ax = n - 1 - i
        t = np.moveaxis(np.tensordot(M, t, axes=([1], [ax])), 0, ax)
    return t.reshape(-1)

meta = json.load(open(os.path.join(HERE, "..", "results_v3", "hw", "package_meta.json"), encoding="utf-8"))
n = 12
idx = np.arange(1 << n)
bits = (idx[:, None] >> np.arange(n)[None, :]) & 1
regw = np.stack([bits[:, 3 * k:3 * k + 3].sum(1) for k in range(4)], 1)       # hamming weight per register
feas = (regw == 1).all(1)
def cost_vec(inst):
    p, m = inst["p"], inst["m"]; beta, gamma = np.array(inst["beta"]), np.array(inst["gamma"])
    c = np.full(1 << n, np.nan)
    for i in np.where(feas)[0]:
        a = [int(np.argmax(bits[i, 3 * k:3 * k + 3])) for k in range(p)]
        v = 0.0
        for k in range(p):
            if a[k] == m: v += gamma[k]; continue
            for l in range(p):
                if l != k and a[l] == a[k]: v += beta[k, l, a[k]]
        c[i] = v
    return c
optmask = {}
for s, inst in meta["instances"].items():
    c = cost_vec(inst); optmask[int(s)] = feas & (np.abs(c - inst["opt"]) < 1e-9)

def vec_of(counts):
    v = np.zeros(1 << n)
    for k, c in counts.items(): v[int(k.replace(" ", ""), 2)] += c
    return v / v.sum()
def mets(v, seed):
    f = v[feas].sum(); o = v[optmask[seed]].sum()
    return f, o, o / f

rows = []
for tag in ("dd0", "dd1"):
    for k, c in enumerate(res[tag]["circuits"]):
        assert c["name"] == names[k]
        meas = S[k][0]
        Ainv = [np.linalg.inv(A_of(meas[i])) for i in range(n)]
        v = vec_of(c["counts"])
        vm = apply_axes(v, Ainv)                    # quasi-probabilities (readout-corrected with CALIBRATION values)
        f, o, po = mets(v, c["seed"]); fm, om, pom = mets(vm, c["seed"])
        f_cz, f_1q = cal_fidelity(k)
        w = [[float(v[regw[:, r] == h].sum()) for h in range(4)] for r in range(4)]
        wm = [[float(vm[regw[:, r] == h].sum()) for h in range(4)] for r in range(4)]
        rows.append(dict(tag=tag, name=c["name"], config=c["config"], r=c["r"], seed=c["seed"], cz=sum(S[k][1].values()),
                         n1q=sum(S[k][2].values()), feas=f, popt=o, post=po, feas_m=fm, popt_m=om, post_m=pom,
                         neg_mass=float(-vm[vm < 0].sum()), f_cz=f_cz, f_1q=f_1q, w=w, wm=wm,
                         meas_phys=[meas[i] for i in range(n)]))
CONF = [("w_only", 0), ("gamma0_cp_seq", 1), ("cp_seq", 3), ("wrong_cp_seq", 3), ("cp_seq", 4), ("pen", 6)]
def sel(tag, cfg, r): return [x for x in rows if x["tag"] == tag and x["config"] == cfg and x["r"] == r]
def mean(xs, k): return float(np.mean([x[k] for x in xs]))

P("\n=== 1. readout mitigation with the calibration's tensored assignment matrices (mean over 5 instances, %) ===")
P(f"{'config':15s} r  job | CZ  | feasible raw->mitig | P(opt) raw->mitig | P(opt|feas) raw->mitig | calib. prod(1-e): CZ, 1q")
summ = {}
for cfg, r in CONF:
    for tag in ("dd0", "dd1"):
        xs = sel(tag, cfg, r)
        d = {k: mean(xs, k) for k in ("cz", "feas", "feas_m", "popt", "popt_m", "post", "post_m", "f_cz", "f_1q", "neg_mass", "n1q")}
        summ[(cfg, r, tag)] = d
        P(f"{cfg:15s} {r}  {tag} | {d['cz']:.0f} | {100*d['feas']:6.2f} -> {100*d['feas_m']:6.2f}     | {100*d['popt']:5.2f} -> {100*d['popt_m']:5.2f}   | "
          f"{100*d['post']:5.2f} -> {100*d['post_m']:5.2f}        | {d['f_cz']:.3f}, {d['f_1q']:.3f}")

P("\n=== 2. readout share: what the calibration's readout errors alone do to an ideal W state / to a feasible state ===")
for k, nme in enumerate(names):
    if nme.startswith("w_only") and nme.endswith("1013"):
        meas = S[k][0]
        ideal = feas / feas.sum()
        v = apply_axes(ideal.astype(float), [A_of(meas[i]) for i in range(n)])
        P(f"ideal W states read out through the calibrated assignment errors: feasible = {100*v[feas].sum():.2f}%  "
          f"(observed {100*summ[('w_only',0,'dd0')]['feas']:.2f}% DD off / {100*summ[('w_only',0,'dd1')]['feas']:.2f}% DD on)")
        P("  per measured qubit p(1->0), p(0->1) %:", [(meas[i], round(100*qcal[meas[i]]['prob_meas0_prep1'], 2), round(100*qcal[meas[i]]['prob_meas1_prep0'], 2)) for i in range(n)])
w = summ[("w_only", 0, "dd0")]
P(f"W-state preparation: 40 CZ; calibration product CZ {w['f_cz']:.3f} x 1q {w['f_1q']:.3f}; observed feasible after readout correction {100*w['feas_m']:.1f}%")

P("\n=== 3. per-register Hamming weight (mean over instances and registers), raw counts, % ===")
P(f"{'config':15s} r  job |  w=0    w=1    w=2    w=3  | prod over registers of P(w=1) vs joint feasible")
for cfg, r in CONF:
    for tag in ("dd0", "dd1"):
        xs = sel(tag, cfg, r)
        W = np.mean([x["w"] for x in xs], axis=(0, 1))
        prod = float(np.mean([np.prod([x["w"][k][1] for k in range(4)]) for x in xs]))
        P(f"{cfg:15s} {r}  {tag} | {100*W[0]:5.2f}  {100*W[1]:5.2f}  {100*W[2]:5.2f}  {100*W[3]:5.2f} | {100*prod:5.2f} vs {100*mean(xs,'feas'):5.2f}")
P("per-register P(w=1) for cp_seq r=3 (DD off), mean over instances; registers = pairs 0..3:")
xs = sel("dd0", "cp_seq", 3); P("  ", [round(100*float(np.mean([x['w'][k][1] for x in xs])), 1) for k in range(4)], " DD on:", [round(100*float(np.mean([x['w'][k][1] for x in sel('dd1','cp_seq',3)])), 1) for k in range(4)])
P("per-register P(w=1) for w_only (DD off):", [round(100*float(np.mean([x['w'][k][1] for x in sel('dd0','w_only',0)])), 1) for k in range(4)])

P("\n=== 4. feasibility decay with CZ count (CP family, DD off; a fully scrambled 12-bit string is feasible with 81/4096 = 1.98%) ===")
pts = [(summ[(c, r, 'dd0')]['cz'], summ[(c, r, 'dd0')]['feas'], summ[(c, r, 'dd0')]['feas_m'], c, r) for c, r in CONF if c != "pen"]
for czn, f, fm, c, r in pts: P(f"  {c:15s} r={r}  CZ={czn:.0f}  feasible raw {100*f:.2f}%  readout-corrected {100*fm:.2f}%")
floor = 81 / 4096
for key, col in (("raw", 1), ("readout-corrected", 2)):
    x = np.array([p[0] for p in pts]); y = np.log(np.array([p[col] for p in pts]) - floor)
    sl, ic = np.polyfit(x, y, 1)
    P(f"  fit ln(feasible - floor) = a + b*CZ on {key}: b = {sl:.5f} per CZ (effective loss {100*(1-math.exp(sl)):.3f}% per CZ), exp(a) = {100*math.exp(ic):.1f}%")
    summ["fit_" + key] = dict(slope=float(sl), icpt=float(ic))
for tag in ("dd1",):
    x = np.array([summ[(c, r, tag)]['cz'] for c, r in CONF if c != 'pen']); y = np.log(np.array([summ[(c, r, tag)]['feas'] for c, r in CONF if c != 'pen']) - floor)
    sl, ic = np.polyfit(x, y, 1); P(f"  DD on, raw: b = {sl:.5f} per CZ ({100*(1-math.exp(sl)):.3f}% per CZ), exp(a) = {100*math.exp(ic):.1f}%")
    summ["fit_raw_dd1"] = dict(slope=float(sl), icpt=float(ic))
# calibration-predicted per-CZ error on the edges actually used
k3 = names.index("cp_seq_r3_seed1013"); meas, cz, n1 = S[k3]
tot = sum(cz.values()); wavg = sum(nn * gerr.get(("cz", e), gerr.get(("cz", e[::-1]))) for e, nn in cz.items()) / tot
P(f"  cp_seq r=3: CZ per edge {dict(cz)}; usage-weighted calibrated CZ error {100*wavg:.3f}%; 1q gates (sx/x) {sum(n1.values())}, "
  f"mean sx error {100*np.mean([gerr[('sx',(q,))] for q in ring]):.3f}%")
d3 = summ[("cp_seq", 3, "dd0")]
P(f"  cp_seq r=3 calibration products: CZ {d3['f_cz']:.3f}, 1q {d3['f_1q']:.3f}, product {d3['f_cz']*d3['f_1q']:.3f}; observed readout-corrected feasible {d3['feas_m']:.3f}")
sim = {}
import glob
for f in glob.glob(os.path.join(HERE, "..", "results_v3", "hw_noisy_part*.json")):
    for r_ in json.load(open(f, encoding="utf-8"))["rows"]:
        if r_["ring_tag"] == "pinned": sim[("dd%d" % int(r_["dd"]), r_["config"], r_["r"], r_["seed"])] = r_
seeds = sorted({x["seed"] for x in rows})
xs_ = []; ys_ = []
for c, r in CONF:
    if c == "pen": continue
    xs_.append(summ[(c, r, 'dd0')]['cz']); ys_.append(np.mean([sim[('dd0', c, r, s)]['feasible_raw'] for s in seeds]))
sl, ic = np.polyfit(np.array(xs_), np.log(np.array(ys_) - floor), 1)
P(f"  same fit on the FakeKingston scheduled simulation (DD off, raw): b = {sl:.5f} per CZ ({100*(1-math.exp(sl)):.3f}% per CZ), exp(a) = {100*math.exp(ic):.1f}%")
summ["fit_sim"] = dict(slope=float(sl), icpt=float(ic))

P("\n=== 5. DD on vs off: size of the effect against shot noise ===")
for cfg, r in CONF:
    a = sel("dd0", cfg, r); b = sel("dd1", cfg, r)
    d = np.array([x["feas"] - y["feas"] for x, y in zip(a, b)])
    se = math.sqrt(sum(x["feas"] * (1 - x["feas"]) / 2048 + y["feas"] * (1 - y["feas"]) / 2048 for x, y in zip(a, b))) / len(a)
    dp = np.array([x["post"] - y["post"] for x, y in zip(a, b)])
    sep = math.sqrt(sum(x["post"] * (1 - x["post"]) / (2048 * x["feas"]) + y["post"] * (1 - y["post"]) / (2048 * y["feas"]) for x, y in zip(a, b))) / len(a)
    P(f"  {cfg:15s} r={r}: feasible(DD off) - feasible(DD on) = {100*d.mean():+.2f} pp (shot-noise SE {100*se:.2f}); post-selected P(opt) diff {100*dp.mean():+.2f} pp (SE {100*sep:.2f})")

json.dump(dict(rows=rows, summary={"|".join(map(str, k)) if isinstance(k, tuple) else k: v for k, v in summ.items()}),
          open(os.path.join(HERE, "error_budget.json"), "w"), indent=1)
open(os.path.join(HERE, "error_budget.txt"), "w", encoding="utf-8").write("\n".join(out_lines) + "\n")
