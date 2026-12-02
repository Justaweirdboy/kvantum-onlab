"""Numbers behind the plan: (1) QPU-time model calibrated on the measured job, (2) DD pulse / idle-time counts of the
submitted ISA circuits, (3) predicted feasibility / P(opt) for the depth sweep and for 15/18 qubits from the hardware
decay fit of error_budget.py. Local only."""
import json, math, os, sys, warnings
os.environ["OMP_NUM_THREADS"] = "4"
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); OUT = os.path.join(ROOT, "results_v3")
sys.path.insert(0, ROOT)
import numpy as np
import d2d_hw as H
from qiskit import qpy
warnings.simplefilter("ignore")
L = []
def P(*a):
    s = " ".join(str(x) for x in a); L.append(s); print(s)
RUN = os.path.join(OUT, "hw", "runs", "submit_20261118_162738")
sub = json.load(open(os.path.join(RUN, "submission.json"), encoding="utf-8"))
res = json.load(open(os.path.join(RUN, "result_dbus7qlarooc73fki3fg.json"), encoding="utf-8"))
eb = json.load(open(os.path.join(HERE, "error_budget.json")))["summary"]
REP = 250e-6
dur = {t["name"]: t["duration_s"] for t in sub["transpile"]}
est = sum((d + REP) * 2048 for d in dur.values())
exe = res["job_metrics"]["circuits_execution_time_ns"] * 1e-9; billed = res["job_metrics"]["usage"]["qpu_charge_time_seconds"]
P("=== 1. timing model ===")
P(f"package model (shots x (duration + 250 us)), real-calibration durations: {est:.2f} s per job; job metrics: circuits_execution_time {exe:.2f} s, billed {billed} s")
P(f"  billed/model = {billed/est:.3f}; billed - model = {billed-est:.2f} s; execution/model = {exe/est:.3f}")
P("  IBM's documented formula: ~2 s per sub-job + (rep_delay + circuit length) x executions -> the 4.7 s excess = about two sub-job overheads (30 circuits x 32 twirl randomizations)")
def bill(e):   # two calibrations of the single data point: fixed overhead vs proportional; plan with the larger
    return max(exe / est * e + (billed - exe), billed / est * e)
P("  planning rule used below: billed = max(1.047*model + 3.95 s, 1.290*model)")
P("  NOTE: result_dbus7qff8rhs73bmt1rg.json (DD on) recorded usage 0 s / finished=None at fetch time; only the DD-off job's 21 s is in the files.")
D = dict(r3=15.86e-6, r4=20.97e-6, pen6=27.4e-6, w=3.51e-6, g0=5.75e-6, r1=6.0e-6, r2=10.9e-6, r6=31.0e-6, pen3=14.0e-6, spam=0.3e-6, wdelay=20e-6)
def job(spec, shots=2048):   # spec: list of (key or seconds, n_circuits)
    return sum(n * shots * ((D[k] if isinstance(k, str) else k) + REP) for k, n in spec)
plans = {
 "E1 replicate package + 5 SPAM + 2 W+delay (per day)": job([("r3", 10), ("r4", 5), ("pen6", 5), ("w", 5), ("g0", 5), ("spam", 5), ("wdelay", 2)]),
 "E2 one arm: 5 x {cp r3, gamma0, w_only}": job([("r3", 5), ("g0", 5), ("w", 5)]),
 "E3 depth sweep: 5 x cp r={1,2,3,4,6} + 5 x pen r=3 + 5 SPAM": job([("r1", 5), ("r2", 5), ("r3", 5), ("r4", 5), ("r6", 5), ("pen3", 5), ("spam", 5)]),
 "E4 15 qubits: 5 x {cp r2, cp r3, wrong r3, w_only} @4096": job([(21e-6, 5), (25e-6, 10), (4e-6, 5)], 4096),
 "E5 one arm: 5 x {cp r3, pen r6}, twirling off": job([("r3", 5), ("pen6", 5)]),
}
tot = 0
mult = {"E1": 4, "E2": 7, "E3": 1, "E4": 1, "E5": 2}
for k, e in plans.items():
    n = mult[k[:2]]; tot += n * bill(e)
    P(f"  {k}: model {e:.1f} s -> billed ~{bill(e):.0f} s per job; x{n} jobs = ~{n*bill(e):.0f} s")
P(f"  total ~{tot:.0f} s of the ~558 s left")

P("\n=== 2. DD pulses / idle time in the submitted ISA circuits (local PadDynamicalDecoupling XX, FakeKingston durations; the server-side pass may differ) ===")
isa = qpy.load(open(os.path.join(RUN, "isa_circuits.qpy"), "rb")); names = sub["circuit_names"]
tgt = H.get_fake().target
ring = sub["region"]["used_ring"]
cal = res["calibration_at_job_time"]; qc_ = {q: {p["name"]: p["value"] for p in cal["qubits"][q]} for q in ring}
for nme in ("w_only_r0_seed1013", "gamma0_cp_seq_r1_seed1013", "cp_seq_r3_seed1013", "cp_seq_r4_seed1013", "pen_r6_seed1013"):
    c = isa[names.index(nme)]
    s0 = H.schedule(c, dd=False); s1 = H.schedule(c, dd=True)
    idle = {}
    for ci in s0.data:
        if ci.operation.name == "delay":
            q = s0.find_bit(ci.qubits[0]).index; idle[q] = idle.get(q, 0) + ci.operation.duration * tgt.dt
    nx = sum(1 for ci in s1.data if ci.operation.name == "x") - sum(1 for ci in c.data if ci.operation.name == "x")
    tot_idle = sum(idle.values()); T = dur[nme]
    deph = sum(t * 0.5 * (1 / (qc_[q]["T1"] * 1e-6) + 1 / (qc_[q]["T2"] * 1e-6)) for q, t in idle.items())
    cfg = nme.rsplit("_seed", 1)[0]; cfgk = {"w_only_r0": "w_only|0", "gamma0_cp_seq_r1": "gamma0_cp_seq|1", "cp_seq_r3": "cp_seq|3", "cp_seq_r4": "cp_seq|4", "pen_r6": "pen|6"}[cfg]
    f0, f1 = eb[cfgk + "|dd0"]["feas"], eb[cfgk + "|dd1"]["feas"]
    P(f"  {nme:28s} duration {T*1e6:5.1f} us, idle {tot_idle*1e6:6.1f} qubit-us ({100*tot_idle/(12*T):.0f}% of 12 x duration), idle T1/T2 exponent {deph:.3f}, "
      f"DD X pulses {nx}; hardware feasible DD on/off ratio {f1/f0:.3f} -> {-100*math.log(f1/f0)/max(nx,1):.3f}% loss per pulse (calibrated sx error ~0.024%)")
zz = [g["value"] * 1e9 for g in cal["general"] if g["name"].startswith("zz_")]
P(f"  static ZZ in the calibration: median {np.median(zz)/1e3:.1f} kHz over the device -> a pair idle together for 1 us accumulates {2*math.pi*np.median(zz)*1e-6:.3f} rad of ZZ phase (not in the Aer noise model; XX-type DD on both qubits simultaneously does not cancel it)")

P("\n=== 3. predictions from the hardware decay fit (feasible = floor + A exp(b CZ); DD off, raw) ===")
fit = eb["fit_raw"]; A, b = math.exp(fit["icpt"]), fit["slope"]
cost = json.load(open(os.path.join(OUT, "hw_cost.json"), encoding="utf-8"))
tab = cost["meta"]["choice"]["table"]
rows = [r for r in cost["rows"]] if "rows" in cost else []
czr = {}
for r_ in rows:
    if r_.get("config", r_.get("method")) == "cp_seq": czr.setdefault(r_["r"], []).append(r_.get("cz", r_.get("cz_min")))
ratio_post = eb["cp_seq|3|dd0"]["post"] / 0.1609
P(f"  A = {100*A:.1f}%, b = {b:.5f}/CZ; post-selected/ideal at r=3 on hardware = {ratio_post:.2f} (r=4: {eb['cp_seq|4|dd0']['post']/0.1945:.2f})")
P("   r   CZ   pred. feasible   ideal P(opt) (30 test inst.)   pred. raw P(opt) if post/ideal = 0.69 .. 0.60")
for r in (1, 2, 3, 4, 6, 8):
    if r not in czr: continue
    cz = float(np.median(czr[r])); f = 81 / 4096 + A * math.exp(b * cz); pi = tab[f"cp_seq|{r}"]["p_ideal"]
    P(f"   {r}  {cz:4.0f}   {100*f:5.1f}%          {100*pi:5.1f}%                        {100*f*pi*0.69:.2f}% .. {100*f*pi*0.60:.2f}%")
cc = json.load(open(os.path.join(HERE, "cost_counts.json")))
P("  larger sizes on Kingston (free layout CZ counts from cost_counts.py; intercept scaled as A^(n/12); per-CZ loss of the pinned ring assumed):")
for size, n, nfeas in (("(5, 2)", 15, 243), ("(6, 2)", 18, 729)):
    for r in (2, 3):
        cz = cc[f"b|{size}|cp_seq|{r}"]["cz_min"]; f = nfeas / 2 ** n + A ** (n / 12) * math.exp(b * cz)
        P(f"   n={n} r={r}: CZ {cz}, predicted feasible {100*f:.1f}% -> {4096*f:.0f} feasible of 4096 shots")
open(os.path.join(HERE, "plan_numbers.txt"), "w", encoding="utf-8").write("\n".join(L) + "\n")
