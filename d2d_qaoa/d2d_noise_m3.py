#!/usr/bin/env python
"""Noise model M3 for the constraint-preserving (XY-mixer) QAOA hardware runs: a per-register Hamming-weight Markov
chain with gate-driven bit flips, time-driven amplitude damping and MEASURED readout confusion. LOCAL ONLY: no network,
no account, nothing is submitted or fetched.

MODEL (one register = m+1 = 3 qubits, state = Hamming weight w in 0..3; a circuit has N CZ gates on n qubits, p = n/3
registers, gate time tau = duration - measurement length)

  start      w = 1 (the W state); SPAM product states are predicted from the readout matrices alone.
  (F) flips  every CZ flips each of its two qubits with probability eps_f (X/Y-type Pauli error). Uniform approximation:
             a register sees lam_f = eps_f * 2 N (m+1) / n flip events (Poisson), each one moving
             w -> w-1 with probability w/(m+1) and w -> w+1 with probability (m+1-w)/(m+1).
  (D) decay  every excited qubit decays at rate Gamma: w -> w-1 at rate w * Gamma over tau. (Optional heating Gamma_up.)
             Flips and decay are spread uniformly over the circuit in K discrete steps:
             T = [ I + X + X^2/2 ]^K,  X = (lam_f (F - I) + Gamma tau G) / K,  true weight distribution t = T[:, 1].
  (R) readout per-qubit confusion (p01, p10) from the SPAM |0..0>, |1..1> circuits of the same job (not fitted), uniform
             occupancy inside a weight sector:  measured distribution = R_k t,  R_k[w_meas, w_true].
  valid      = prod_k P_k(measured weight = 1); the joint weight pattern is the product of the register distributions.
  (C) M3c    one extra number sigma: the GATE-error rates (lam_f, lam_z) of a shot are multiplied by a common log-normal
             factor g (mean 1, log-sd sigma), the same for all registers; pattern = E_g[prod_k ...]. sigma = 0 is the
             independent-register model M3. Added because the data show positively correlated registers (see fit_m3.md).
  P(opt | valid): a register is CLEAN if it had no flip, no decay, no in-subspace error (rate lam_z = eps_z * 2 N (m+1)/n)
             and all three of its bits were read correctly:  A_k = exp(-g (lam_f + lam_z) - Gamma tau) * c_k,
             c_k = mean over the 3 one-hot positions of prod(1 - readout error). Among the shots where register k is
             measured one-hot (probability V_k) the fraction q_k = 1 - A_k / V_k is DIRTY (flip out and back, decay +
             flip, in-subspace error, or a readout error that lands in the valid subspace: 0->1 on an empty register,
             1->0 on a doubly excited one, a 1->0 + 0->1 pair). A dirty register is replaced by a uniformly random
             one-hot value (M2's local scrambling), independently per register:
             P(opt | valid) = E_g[ prod_k V_k * sum_S c_S prod_{k in S} q_k prod_{k not in S} (1 - q_k) ] / E_g[ prod_k V_k ],
             c_S = ideal P(opt) after the registers in S are replaced by uniform ones.
  twirling   separate (eps_f, eps_z) for twirling on / off; Gamma shared (hypothesis H_tw), tested against Gamma free.

FREE PARAMETERS (M3c): eps_f_on, eps_f_off, eps_z_on, eps_z_off, Gamma, sigma = 6.  M3: sigma = 0 -> 5.

Usage:
    python d2d_noise_m3.py --selftest
    python d2d_noise_m3.py --fit [--n-boot 200]     # -> results_m3/fit_m3.json, fit_m3.md
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import argparse  # noqa: E402
import glob  # noqa: E402
import itertools  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
import d2d_noise_model as NM  # noqa: E402
from d2d_noise_model import load_json, save_json, set_low_priority, sha256_file  # noqa: E402,F401

OUT = os.path.join(ROOT, "results_m3")
RUN2 = os.path.join(ROOT, "results_hw2", "hw", "runs", "submit_20261119_161757")
RUN3 = os.path.join(ROOT, "results_hw3", "hw", "runs", "submit_20261119_163012")
RUN1 = os.path.join(ROOT, "results_v3", "hw", "runs", "submit_20261118_162738")
RUN1B = os.path.join(ROOT, "results_v3", "hw", "runs", "submit_20261119_004507")
S = 3                       # qubits per register (m + 1)
K_STEPS = 1024              # discrete steps of the chain (power of two; convergence is checked in --fit and --selftest)
T_MEAS_S = 2.18e-6          # measurement length (duration of the SPAM |0..0> circuit) when a job has no SPAM circuit
CZ_W = {4: 40.0, 5: 35.0}   # CZ count of the W preparation (12 / 15 qubits, pinned regions; same on FakeKingston and on the device)
N_GH = 15                   # Gauss-Hermite nodes for the common factor g
FIT_ARMS = [(RUN2, "J1_main12"), (RUN2, "J2_A1"), (RUN2, "J2_A2"), (RUN2, "J2_notwirl"), (RUN3, "J4_notwirl12"), (RUN3, "J4_ref12")]
BOOT_SEED = 20261120


# ----------------------------------------------------------------------------
# Markov chain on the register weight
# ----------------------------------------------------------------------------
def flip_matrix(s=S):
    """Column-stochastic F[w', w]: one uniformly placed bit flip on a register of weight w."""
    F = np.zeros((s + 1, s + 1))
    for w in range(s + 1):
        if w > 0:
            F[w - 1, w] = w / s
        if w < s:
            F[w + 1, w] = (s - w) / s
    return F


def decay_generator(s=S):
    """Generators (per unit rate): Gd for w -> w-1 at rate w, Gu for w -> w+1 at rate (s - w)."""
    Gd, Gu = np.zeros((s + 1, s + 1)), np.zeros((s + 1, s + 1))
    for w in range(s + 1):
        if w > 0:
            Gd[w - 1, w] += w
            Gd[w, w] -= w
        if w < s:
            Gu[w + 1, w] += s - w
            Gu[w, w] -= s - w
    return Gd, Gu


_F, (_GD, _GU), _I = flip_matrix(), decay_generator(), np.eye(S + 1)


def chain(lam, gt, gupt=0.0, K=K_STEPS):
    """Transition matrices T[..., w_end, w_start] for flip intensity lam (expected number of flip events on the
    register), decay exponent gt = Gamma * tau and heating exponent gupt, spread over K steps (K a power of two)."""
    lam, gt, gupt = np.broadcast_arrays(np.asarray(lam, float), np.asarray(gt, float), np.asarray(gupt, float))
    lam, gt, gupt = np.minimum(lam, 80.0), np.minimum(gt, 80.0), np.minimum(gupt, 80.0)      # beyond this the chain is stationary
    X = (lam[..., None, None] * (_F - _I) + gt[..., None, None] * _GD + gupt[..., None, None] * _GU) / K
    T = _I + X + 0.5 * (X @ X)                      # one step, second order in 1/K
    k = K
    while k > 1:
        assert k % 2 == 0, "K must be a power of two"
        T = T @ T
        k //= 2
    return T


def chain_expm(lam, gt, gupt=0.0):
    """K -> infinity limit (continuous-time chain), scalar arguments."""
    from scipy.linalg import expm
    return expm(lam * (_F - _I) + gt * _GD + gupt * _GU)


# ----------------------------------------------------------------------------
# Readout
# ----------------------------------------------------------------------------
_CFG = np.array(list(itertools.product((0, 1), repeat=S)))          # the 8 bit configurations of a register
_CFG_W = _CFG.sum(1)


def _bit_probs(r3, bits):
    """P(measured configuration | true bits) over the 8 configurations; r3 = [(p01, p10)] * 3."""
    out = np.ones(len(_CFG))
    for j, (p01, p10) in enumerate(r3):
        p1 = (1 - p10) if bits[j] else p01
        out *= np.where(_CFG[:, j] == 1, p1, 1 - p1)
    return out


def readout_bits(r3, bits):
    """Measured weight distribution of a product state with the given true bits."""
    pr = _bit_probs(r3, bits)
    return np.array([pr[_CFG_W == w].sum() for w in range(S + 1)])


def readout_matrix(r3):
    """R[w_meas, w_true]: uniform occupancy inside the true weight sector."""
    R = np.zeros((S + 1, S + 1))
    for wt in range(S + 1):
        cfgs = _CFG[_CFG_W == wt]
        for c in cfgs:
            R[:, wt] += readout_bits(r3, c) / len(cfgs)
    return R


def clean_prob(r3):
    """P(all three bits read correctly | one-hot), averaged over the three positions."""
    tot = 0.0
    for j in range(S):
        t = 1.0
        for i, (p01, p10) in enumerate(r3):
            t *= (1 - p10) if i == j else (1 - p01)
        tot += t / S
    return tot


# ----------------------------------------------------------------------------
# Records: one per measured circuit
# ----------------------------------------------------------------------------
def pattern_counts(counts, p):
    """Counts over the joint weight pattern (w_0, ..., w_{p-1}); flat index with register 0 most significant."""
    H = np.zeros((S + 1,) * p)
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]
        H[tuple(b[k * S:(k + 1) * S].count("1") for k in range(p))] += n
    return H.reshape(-1)


def position_counts(counts, p):
    """pos[k, j] = shots in which register k is measured one-hot with the excitation on its bit j."""
    pos = np.zeros((p, S))
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]
        for k in range(p):
            rg = b[k * S:(k + 1) * S]
            if rg.count("1") == 1:
                pos[k, rg.index("1")] += n
    return pos


def subset_coefs(pr, is_opt, p):
    """c_S for the 2^p register subsets S (bit k of the index, register 0 most significant, set = register k scrambled)."""
    s = round(len(pr) ** (1.0 / p))
    t = pr.reshape((s,) * p)
    out = np.zeros(2 ** p)
    for idx in range(2 ** p):
        axes = tuple(k for k in range(p) if (idx >> (p - 1 - k)) & 1)
        u = np.broadcast_to(t.mean(axis=axes, keepdims=True), t.shape) if axes else t
        out[idx] = float(u.reshape(-1)[is_opt].sum())
    return out


def make_record(c, arm, twirl, dd, rates, t_meas, ideal=None, cz=None, duration=None, meas_phys=None, run=""):
    """c: a result circuit dict (name, config, r, seed, p, counts, metrics, ...). rates[str(phys)] = dict(p01, p10)."""
    p = c.get("p", 4)
    n = p * S
    kind = c.get("kind") or ("qaoa")
    mp = meas_phys if meas_phys is not None else c["meas_phys"]
    r3s = [[(rates[str(int(mp[k * S + j]))]["p01"], rates[str(int(mp[k * S + j]))]["p10"]) for j in range(S)] for k in range(p)]
    dur = duration if duration is not None else c["duration_s"]
    rec = dict(name=c["name"], arm=arm, run=run, twirl=bool(twirl), dd=dd, kind=kind, config=c["config"], r=c["r"], seed=c.get("seed"), p=p, n=n,
               cz=float(cz if cz is not None else c["cz"]), tau_us=max(dur - t_meas, 0.0) * 1e6, r3s=r3s,
               pat=pattern_counts(c["counts"], p), pos=position_counts(c["counts"], p))
    layers = 0 if (kind != "qaoa" or c["config"] == "w_only") else int(c["r"])
    rec["cz_nc"] = min(rec["cz"], CZ_W[p] + 3 * S * p * layers)       # CZ of the W preparation and of the mixer layers
    rec["shots"] = float(rec["pat"].sum())
    rec["nv"] = float(rec["pat"][valid_index(p)])
    if kind == "spam":
        bits = c["spam_bits"]
        rec["R"] = np.stack([np.repeat(readout_bits(r3s[k], bits[k * S:(k + 1) * S])[:, None], S + 1, axis=1) for k in range(p)])
        rec["cz"], rec["tau_us"], rec["cz_nc"] = 0.0, 0.0, 0.0
    else:
        rec["R"] = np.stack([readout_matrix(r3) for r3 in r3s])
    rec["rclean"] = np.array([clean_prob(r3) for r3 in r3s])
    rec["no"], rec["cS"] = None, None
    if kind == "qaoa" and c["config"] != "pen" and ideal is not None:
        pr, is_opt, _ = ideal.dist(c["name"])
        rec["cS"] = subset_coefs(pr, is_opt, p)
        rec["no"] = float(c["metrics"]["n_opt"] if "n_opt" in c["metrics"] else round(c["metrics"]["p_opt_raw"] * c["metrics"]["shots"]))
    return rec


def valid_index(p):
    return int(sum((S + 1) ** (p - 1 - k) for k in range(p)))


def load_hw_arm(run_dir, arm, ideal, spam_from=None):
    """Records of one results_hw2-format job. Jobs without SPAM circuits take the rates of `spam_from` (another arm of
    the same run directory, submitted seconds apart)."""
    f = glob.glob(os.path.join(run_dir, f"result_{arm}__*.json"))
    assert len(f) == 1, (run_dir, arm)
    d = load_json(f[0])
    rates, src = d.get("spam_rates"), arm
    t_meas = next((c["duration_s"] for c in d["circuits"] if c["config"] == "spam_zeros"), None)
    if not rates:
        f2 = glob.glob(os.path.join(run_dir, f"result_{spam_from}__*.json"))
        d2 = load_json(f2[0])
        rates, src = d2["spam_rates"], spam_from
        t_meas = next((c["duration_s"] for c in d2["circuits"] if c["config"] == "spam_zeros"), None)
    t_meas = t_meas or T_MEAS_S
    recs = []
    for c in d["circuits"]:
        if c["config"] == "pen":
            continue
        r = make_record(c, arm, d["options"]["twirling"], d["options"]["dd_sequence"] if d["options"]["dd"] else None, rates, t_meas,
                        ideal, run=os.path.basename(run_dir))
        r["spam_src"] = src
        recs.append(r)
    set_idle(recs)
    return recs, d


def set_idle(recs, base_of=None):
    """idle_us = explicit delay time of a derived circuit = its gate time minus that of its base circuit in the same job.
    'W + delay' of the run-2 package: base = the W-only circuit of the first instance (seed 1013)."""
    by = {r["name"]: r for r in recs}
    for r in recs:
        b = (base_of or {}).get(r["name"]) or ("w_only_r0_seed1013" if r["kind"] == "w_delay" else None)
        r["idle_us"] = max(r["tau_us"] - by[b]["tau_us"], 0.0) if b and b in by else 0.0


def cal_rates(cal):
    """Readout rates from a saved backend.properties() dict (calibration values, not job-time SPAM)."""
    out = {}
    for q, props in enumerate(cal["qubits"]):
        P = {x["name"]: x["value"] for x in props}
        if "prob_meas1_prep0" in P:
            out[str(q)] = dict(p01=P["prob_meas1_prep0"], p10=P["prob_meas0_prep1"])
    return out


def load_v3_run(run_dir, ideal):
    """Records of a results_v3-format run (runs 1 and repeat): no SPAM circuits, readout from the saved calibration,
    measured qubits from the saved ISA circuits. Returns {"dd_off": recs, "dd_on": recs}."""
    from qiskit import qpy
    R = NM.load_runner()
    sub = load_json(os.path.join(run_dir, "submission.json"))
    with open(os.path.join(run_dir, "isa_circuits.qpy"), "rb") as fh:
        isa = qpy.load(fh)
    assert len(isa) == len(sub["circuit_names"])
    mp = {nme: R.measured_qubits(q) for nme, q in zip(sub["circuit_names"], isa)}
    tr = {t["name"]: t for t in sub["transpile"]}
    out = {}
    for f in glob.glob(os.path.join(run_dir, "result_*.json")):
        d = load_json(f)
        dd = bool(d["dd_from_job_options"])
        rates = cal_rates(d["calibration_at_job_time"])
        recs = []
        for c in d["circuits"]:
            if c["config"] == "pen":
                continue
            c2 = dict(c, p=4, kind="qaoa")
            recs.append(make_record(c2, "run_dd_on" if dd else "run_dd_off", True, "XpXm" if dd else None, rates, T_MEAS_S, ideal,
                                    cz=tr[c["name"]]["cz"], duration=tr[c["name"]]["duration_s"], meas_phys=mp[c["name"]],
                                    run=os.path.basename(run_dir)))
        out["dd_on" if dd else "dd_off"] = recs
    return out


# ----------------------------------------------------------------------------
# Model evaluation
# ----------------------------------------------------------------------------
PNAMES = ("ef_on", "ef_off", "ez_on", "ez_off", "G_idle", "Gg_on", "Gg_off", "sigma", "pi_bad", "rho_bad", "Gup", "kc")


def mix_nodes(th):
    """Nodes / weights of the common gate-error factor g (mean one). 'pi_bad' > 0: two-point mixture, a fraction pi_bad
    of the shots carries the share rho_bad of all gate errors. Otherwise log-normal with log-sd sigma."""
    if th.get("pi_bad", 0.0) > 0:
        pi, rho = th["pi_bad"], th["rho_bad"]
        return np.array([(1 - rho) / (1 - pi), rho / pi]), np.array([1 - pi, pi])
    return gh_nodes(th.get("sigma", 0.0))


def gh_nodes(sigma, n=N_GH):
    """Nodes / weights of the mean-one log-normal factor g = exp(sigma z - sigma^2 / 2), z ~ N(0, 1)."""
    if sigma <= 0:
        return np.array([1.0]), np.array([1.0])
    x, w = np.polynomial.hermite_e.hermegauss(n)
    return np.exp(sigma * x - 0.5 * sigma ** 2), w / w.sum()


def stack(recs):
    """Arrays of a list of records with the same p."""
    p = recs[0]["p"]
    assert all(r["p"] == p for r in recs)
    tw = np.array([r["twirl"] for r in recs])
    return dict(p=p, n=p * S, tw=tw, cz=np.array([r["cz"] for r in recs]), tau=np.array([r["tau_us"] for r in recs]),
                idle=np.array([r.get("idle_us", 0.0) for r in recs]), cz_nc=np.array([r["cz_nc"] for r in recs]),
                R=np.stack([r["R"] for r in recs]), rclean=np.stack([r["rclean"] for r in recs]),
                pat=np.stack([r["pat"] for r in recs]), shots=np.array([r["shots"] for r in recs]), nv=np.array([r["nv"] for r in recs]),
                has_opt=np.array([r["cS"] is not None for r in recs]),
                cS=np.stack([r["cS"] if r["cS"] is not None else np.zeros(2 ** p) for r in recs]),
                no=np.array([r["no"] if r["no"] is not None else 0.0 for r in recs]),
                marg_cnt=np.stack([marginal_counts(r["pat"], p) for r in recs]))


def marginal_counts(pat, p):
    H = pat.reshape((S + 1,) * p)
    return np.stack([H.sum(axis=tuple(a for a in range(p) if a != k)) for k in range(p)])


def predict(th, st, K=K_STEPS):
    """th: dict over PNAMES (rates per CZ-qubit and per microsecond). st: stack(). Returns dict of arrays:
    joint (C, 4^p), marg (C, p, 4), valid (C,), post (C,) (nan where the circuit has no optimum statistic)."""
    p, n = st["p"], st["n"]
    tw = st["tw"]
    opp = 2.0 * st["cz"] * S / n                                   # flip opportunities per register
    kc = th.get("kc", 1.0) or 1.0                                  # flip rate of a cost / routing CZ relative to a W / mixer CZ
    lam_f = np.where(tw, th["ef_on"], th["ef_off"]) * (2.0 * S / n) * (st["cz_nc"] + kc * (st["cz"] - st["cz_nc"]))
    lam_z = np.where(tw, th["ez_on"], th["ez_off"]) * opp
    gt = np.where(tw, th["Gg_on"], th["Gg_off"]) * (st["tau"] - st["idle"]) + th["G_idle"] * st["idle"]
    gupt = th.get("Gup", 0.0) * (st["tau"] - st["idle"])
    g, wq = mix_nodes(th)
    T = chain(lam_f[:, None] * g[None, :], gt[:, None], gupt[:, None], K)          # (C, Q, 4, 4)
    true = T[..., :, 1]                                                            # start in w = 1
    meas = np.einsum("cpmt,cqt->cqpm", st["R"], true)                              # (C, Q, p, 4)
    J = meas[:, :, 0, :]
    for k in range(1, p):
        J = (J[..., :, None] * meas[:, :, k, None, :]).reshape(J.shape[0], J.shape[1], -1)
    joint = np.einsum("q,cqx->cx", wq, J)
    marg = np.einsum("q,cqpm->cpm", wq, meas)
    V = meas[..., 1]                                                               # (C, Q, p)
    A = np.exp(-(lam_f + lam_z)[:, None, None] * g[None, :, None] - gt[:, None, None]) * st["rclean"][:, None, :]
    q = np.clip(1.0 - A / np.maximum(V, 1e-300), 0.0, 1.0)
    co = np.ones(q.shape[:2] + (1,))
    for k in range(p):
        co = (co[..., :, None] * np.stack([1 - q[..., k], q[..., k]], axis=-1)[..., None, :]).reshape(q.shape[0], q.shape[1], -1)
    pg = np.einsum("cqs,cs->cq", co, st["cS"])
    Vall = V.prod(-1)
    valid = Vall @ wq
    post = (Vall * pg) @ wq / np.maximum(valid, 1e-300)
    post = np.where(st["has_opt"], post, np.nan)
    return dict(joint=joint, marg=marg, valid=valid, post=post)


def loglik(pr, st, mode="joint"):
    """Log-likelihood terms (multinomial constants dropped). mode 'joint': joint weight pattern; 'marg': the p register
    marginals (the registers are then treated as independent data)."""
    if mode == "joint":
        lw = float((st["pat"] * np.log(np.maximum(pr["joint"], 1e-12))).sum())
    else:
        lw = float((st["marg_cnt"] * np.log(np.maximum(pr["marg"], 1e-12))).sum())
    h = st["has_opt"]
    po = np.clip(pr["post"][h], 1e-9, 1 - 1e-9)
    lp = float((st["no"][h] * np.log(po) + (st["nv"][h] - st["no"][h]) * np.log(1 - po)).sum())
    return lw, lp


def binom_ll(k, n, pr):
    pr = np.clip(pr, 1e-9, 1 - 1e-9)
    return float((k * np.log(pr) + (n - k) * np.log(1 - pr)).sum())


# ----------------------------------------------------------------------------
# Fitting
# ----------------------------------------------------------------------------
TIES = {                # variant -> {tied parameter: source}
    "A": {"Gg_on": "G_idle", "Gg_off": "G_idle"},        # one Gamma everywhere (the model as first specified)
    "B": {"Gg_off": "Gg_on"},                            # idle Gamma + one gate-time Gamma shared by both twirl settings (H_tw)
    "C": {},                                             # idle Gamma + gate-time Gamma per twirl setting
}
BASE = ("ef_on", "ef_off", "ez_on", "ez_off", "G_idle", "Gg_on", "Gg_off")
MIX = {"": (), "c": ("sigma",), "m": ("pi_bad", "rho_bad")}
X0 = dict(ef_on=1.2e-3, ef_off=7e-4, ez_on=1.5e-3, ez_off=1e-3, G_idle=6e-3, Gg_on=2e-3, Gg_off=3e-3, sigma=0.5, pi_bad=0.2, rho_bad=0.5, Gup=1e-4, kc=1.3)
BOUNDS = dict(kc=(0.05, 20.0), sigma=(0.02, 2.0), pi_bad=(0.005, 0.9), rho_bad=(0.01, 0.99))


def variant_free(variant):
    """'M3A', 'M3Bc', 'M3Cm', ...: gamma structure A/B/C + register correlation '' (independent) / 'c' (log-normal) / 'm'
    (two-point mixture); suffix '+up' adds the gate-time heating rate."""
    v = variant.replace("M3", "")
    up, sp = "+up" in v, "+s" in v.replace("+up", "")
    v = v.replace("+up", "").replace("+s", "")
    g, mix = v[0], v[1:]
    free = tuple(k for k in BASE if k not in TIES[g]) + MIX[mix] + (("Gup",) if up else ()) + (("kc",) if sp else ())
    return free, TIES[g]


def unpack(x, free, ties=None):
    th = {k: float(v) for k, v in zip(free, np.exp(np.clip(x, -16.0, math.log(20.0 if "kc" in free else 2.0))))}
    for k, src in (ties or {}).items():
        th[k] = th[src]
    for k in PNAMES:
        th.setdefault(k, 1.0 if k == "kc" else 0.0)
    return th


def fit(stacks, variant="M3Cc", mode=None, x0=None, K=K_STEPS):
    """Maximum likelihood over the stacks (list of stack() dicts). Returns (theta, dict(ll_weights, ll_post, ll, k))."""
    from scipy.optimize import minimize
    free, ties = variant_free(variant)
    mode = mode or ("joint" if ("sigma" in free or "pi_bad" in free) else "marg")

    def nll(x):
        th = unpack(x, free, ties)
        tot = 0.0
        for st in stacks:
            lw, lp = loglik(predict(th, st, K), st, mode)
            tot -= lw + lp
        return tot if np.isfinite(tot) else 1e18
    bounds = [tuple(math.log(v) for v in BOUNDS[k]) if k in BOUNDS else (-16.0, math.log(0.05)) for k in free]
    start = np.clip(np.log([(x0 or X0).get(k) or X0[k] for k in free]), [b_[0] for b_ in bounds], [b_[1] for b_ in bounds])
    res = minimize(nll, start, method="L-BFGS-B", bounds=bounds)
    res2 = minimize(nll, res.x, method="Nelder-Mead", bounds=bounds, options=dict(xatol=1e-4, fatol=1e-3, maxiter=400 * len(free)))
    best = res2 if res2.fun < res.fun else res
    th = unpack(best.x, free, ties)
    lw = lp = 0.0
    for st in stacks:
        a, b = loglik(predict(th, st, K), st, mode)
        lw, lp = lw + a, lp + b
    return th, dict(ll_weights=lw, ll_post=lp, ll=lw + lp, k=len(free), mode=mode, free=list(free), variant=variant)


def resample_records(recs, rng, how):
    """how = 'shots': multinomial resampling of every circuit's weight pattern and binomial of its optimum count;
    how = 'instances': the instance seeds are resampled with replacement (the same draw in every job); single circuits
    (SPAM, W + delay) are kept."""
    if how == "shots":
        out = []
        for r in recs:
            pat = rng.multinomial(int(r["shots"]), r["pat"] / r["shots"]).astype(float)
            nv = float(pat[valid_index(r["p"])])
            r2 = dict(r, pat=pat, nv=nv)
            if r["no"] is not None:
                r2["no"] = float(rng.binomial(int(nv), r["no"] / r["nv"])) if r["nv"] > 0 and nv > 0 else 0.0
            out.append(r2)
        return out
    seeds = sorted({r["seed"] for r in recs if r["seed"] is not None})
    pick = rng.choice(seeds, size=len(seeds), replace=True)
    by = {}
    for r in recs:
        by.setdefault(r["seed"], []).append(r)
    out = list(by.get(None, []))
    for s in pick:
        out += by[int(s)]
    return out


def split_stacks(recs):
    by = {}
    for r in recs:
        by.setdefault(r["p"], []).append(r)
    return [stack(v) for _, v in sorted(by.items())]


def bootstrap(recs, variant, th0, n_boot, how, seed=BOOT_SEED, mode=None):
    rng = np.random.default_rng(seed + (0 if how == "shots" else 1))
    free, _ = variant_free(variant)
    draws = []
    for _ in range(n_boot):
        th, _i = fit(split_stacks(resample_records(recs, rng, how)), variant, mode=mode, x0={k: max(th0[k], 1e-7) for k in free})
        draws.append(th)
    return draws


def summarise(th0, draws, free):
    out = {}
    for k in free:
        a = np.array([d[k] for d in draws])
        out[k] = dict(value=float(th0[k]), lo=float(np.percentile(a, 2.5)), hi=float(np.percentile(a, 97.5)), sd=float(a.std()))
    return out


# ----------------------------------------------------------------------------
# Group tables
# ----------------------------------------------------------------------------
def group_key(r):
    return (r["run"], r["arm"], r["config"], r["r"])


def group_table(recs, th, K=K_STEPS):
    """Measured vs model per (run, arm, config, r): valid, weight-0 and weight-2 fractions (mean over registers), post."""
    by = {}
    for r in recs:
        by.setdefault(group_key(r), []).append(r)
    rows = []
    for key, lst in by.items():
        st = stack(lst)
        pr = predict(th, st, K)
        mm = st["marg_cnt"] / st["shots"][:, None, None]
        row = dict(run=key[0], arm=key[1], config=key[2], r=key[3], n=len(lst), twirl=bool(lst[0]["twirl"]), dd=lst[0]["dd"],
                   cz=float(st["cz"].mean()), tau_us=float(st["tau"].mean()), shots=float(st["shots"].mean()),
                   valid=dict(meas=float((st["nv"] / st["shots"]).mean()), model=float(pr["valid"].mean())),
                   w0=dict(meas=float(mm[:, :, 0].mean()), model=float(pr["marg"][:, :, 0].mean())),
                   w1=dict(meas=float(mm[:, :, 1].mean()), model=float(pr["marg"][:, :, 1].mean())),
                   w2=dict(meas=float(mm[:, :, 2].mean()), model=float(pr["marg"][:, :, 2].mean())),
                   prod_marg=dict(meas=float(mm[:, :, 1].prod(1).mean()), model=float(pr["marg"][:, :, 1].prod(1).mean())))
        v = st["nv"] / st["shots"]
        row["valid"]["se"] = float(math.sqrt((v * (1 - v) / st["shots"]).sum()) / len(lst))
        if st["has_opt"].all():
            po = np.where(st["nv"] > 0, st["no"] / np.maximum(st["nv"], 1), np.nan)
            row["post"] = dict(meas=float(np.nanmean(po)), model=float(np.nanmean(pr["post"])),
                               se=float(math.sqrt(np.nansum(po * (1 - po) / np.maximum(st["nv"], 1))) / len(lst)))
        rows.append(row)
    return rows


def uniform_occupancy_test(recs):
    """Among the shots where a register is measured one-hot: the share of each of its three bit positions, for the
    circuits whose ideal state is uniform inside the register (W-only, W + delay). chi2 against the readout-weighted
    uniform expectation is not attempted; the raw shares and the largest deviation from 1/3 are reported."""
    out = []
    for cfg in ("w_only", "w_delay_r3", "w_delay_r4"):
        for tw in (True, False):
            lst = [r for r in recs if r["config"] == cfg and r["twirl"] == tw]
            if not lst:
                continue
            pos = sum(r["pos"] for r in lst)
            sh = pos / pos.sum(1, keepdims=True)
            out.append(dict(config=cfg, twirl=tw, n_circuits=len(lst), shares=sh.tolist(), max_dev_from_third=float(np.abs(sh - 1 / 3).max()),
                            se_typical=float(math.sqrt((1 / 3) * (2 / 3) / pos.sum(1).mean()))))
    return out


# ----------------------------------------------------------------------------
# M1 / M2 refitted by maximum likelihood on the same circuits (valid count and optimum count binomials)
# ----------------------------------------------------------------------------
def m12_predict(model, th, d, ideal):
    """(valid, post or None). W + delay: the CZ-count models see a W-only circuit."""
    if d["family"] == "w_delay":
        d = dict(d, family="cp", mix_layers=0)
        f = NM.predict_M1 if model == "M1" else NM.predict_M2
        v = f(th, dict(d, name=d["base"]), ideal)[0]
        return v, None
    out = (NM.predict_M1 if model == "M1" else NM.predict_M2)(th, d, ideal)
    return out


def m12_fit(model, recs, meta, ideal):
    """ML fit of M1 (A, e_leak, e_in) or M2 (A, e_nc, e_c, e_loc) on the records of ONE twirl setting."""
    from scipy.optimize import minimize
    names = ("A", "e_leak", "e_in") if model == "M1" else ("A", "e_nc", "e_c", "e_loc")
    items = []
    for r in recs:
        if r["config"] in ("spam_zeros", "spam_ones"):
            continue
        d = NM.describe(meta, r["name"], r["cz"])
        if d["family"] == "w_delay":
            d["base"] = meta["circuits"][r["name"]]["base"]
        items.append((r, d))

    def preds(th):
        return [m12_predict(model, th, d, ideal) for _, d in items]

    def nll(x):
        th = dict(zip(names, np.concatenate([[1 / (1 + math.exp(-x[0]))], np.exp(x[1:])])))
        tot = 0.0
        for (r, d), (v, po) in zip(items, preds(th)):
            tot -= binom_ll(r["nv"], r["shots"], v)
            if po is not None and r["no"] is not None:
                tot -= binom_ll(r["no"], r["nv"], po)
        return tot
    x0 = np.array([1.5, math.log(3e-3), math.log(1.2e-3)] if model == "M1" else [1.8, math.log(4e-3), math.log(2e-3), math.log(1.5e-3)])
    res = minimize(nll, x0, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-4, maxiter=4000))
    res = minimize(nll, res.x, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-5, maxiter=4000))
    th = dict(zip(names, np.concatenate([[1 / (1 + math.exp(-res.x[0]))], np.exp(res.x[1:])])))
    out = []
    for (r, d), (v, po) in zip(items, preds(th)):
        out.append(dict(rec=r, valid=v, post=po))
    return th, out


def common_ll(rows):
    """rows: list of dict(rec, valid, post) -> (ll_valid, ll_post) binomial log-likelihoods."""
    lv = sum(binom_ll(x["rec"]["nv"], x["rec"]["shots"], x["valid"]) for x in rows)
    lp = sum(binom_ll(x["rec"]["no"], x["rec"]["nv"], x["post"]) for x in rows if x["post"] is not None and x["rec"]["no"] is not None
             and not (isinstance(x["post"], float) and math.isnan(x["post"])))
    return lv, lp


def m3_rows(recs, th):
    out = []
    for st, lst in ((stack(v), v) for v in _by_p(recs).values()):
        pr = predict(th, st)
        for i, r in enumerate(lst):
            if r["config"] in ("spam_zeros", "spam_ones"):
                continue
            po = float(pr["post"][i])
            out.append(dict(rec=r, valid=float(pr["valid"][i]), post=None if math.isnan(po) else po))
    return out


def _by_p(recs):
    by = {}
    for r in recs:
        by.setdefault(r["p"], []).append(r)
    return by


def depth_residuals(rows):
    """Mean (model - measured) valid fraction and post-selected P(opt) per (twirl, config, r)."""
    by = {}
    for x in rows:
        r = x["rec"]
        by.setdefault((r["twirl"], r["config"], r["r"]), []).append(x)
    out = []
    for (tw, cfg, rr), lst in sorted(by.items(), key=lambda kv: (not kv[0][0], np.mean([x["rec"]["cz"] for x in kv[1]]), kv[0][1])):
        dv = float(np.mean([x["valid"] - x["rec"]["nv"] / x["rec"]["shots"] for x in lst]))
        pp = [x["post"] - x["rec"]["no"] / x["rec"]["nv"] for x in lst if x["post"] is not None and x["rec"]["no"] is not None and x["rec"]["nv"] > 0]
        out.append(dict(twirl=tw, config=cfg, r=rr, cz=float(np.mean([x["rec"]["cz"] for x in lst])), n=len(lst), d_valid=dv,
                        d_post=float(np.mean(pp)) if pp else None))
    return out


# ----------------------------------------------------------------------------
# Data sets
# ----------------------------------------------------------------------------
def fit_records(ideal):
    recs = []
    for run, arm in FIT_ARMS:
        r, _ = load_hw_arm(run, arm, ideal, spam_from="J4_notwirl12" if arm == "J4_ref12" else None)
        recs += r
    return recs


def region_cal(cal, qubits):
    """Mean CZ error and mean 1/T1 (per us) of a qubit set from a saved backend.properties() dict."""
    qs = set(qubits)
    cz = [next(p["value"] for p in g["parameters"] if p["name"] == "gate_error") for g in cal["gates"]
          if g["gate"] == "cz" and all(q in qs for q in g["qubits"])]
    cz = [e for e in cz if e < 0.5]
    t1 = [next(p["value"] for p in cal["qubits"][q] if p["name"] == "T1") for q in qubits]
    return dict(mean_cz_err=float(np.mean(cz)), mean_inv_t1=float(np.mean([1.0 / t for t in t1])), n_cz=len(cz))


# ----------------------------------------------------------------------------
# Prediction intervals for groups of circuits
# ----------------------------------------------------------------------------
QUANT = ("valid", "w0", "post")


def group_stats(lst, pats, nos):
    """Group statistics as the runner computes them: mean valid fraction, mean weight-0 fraction (registers and
    circuits), mean of the per-circuit post-selected P(opt). pats: (C, 4^p) counts, nos: (C,) optimum counts."""
    p = lst[0]["p"]
    vi = valid_index(p)
    shots = pats.sum(1)
    nv = pats[:, vi]
    H = pats.reshape((len(lst),) + (S + 1,) * p)
    w0 = np.mean([H.sum(axis=tuple(a + 1 for a in range(p) if a != k))[:, 0] / shots for k in range(p)])
    out = dict(valid=float((nv / shots).mean()), w0=float(w0))
    if all(r["cS"] is not None for r in lst):
        with np.errstate(invalid="ignore", divide="ignore"):
            out["post"] = float(np.nanmean(np.where(nv > 0, nos / np.maximum(nv, 1), np.nan)))
    return out


def predict_groups(groups, th0, draws, shots=None, seed=BOOT_SEED + 7, th_map=None):
    """groups: {key: [records]}. Point prediction with th0 and a 95% prediction interval: for every parameter draw one
    simulated measurement (multinomial weight pattern, binomial optimum count) at `shots` (default: the records' own).
    th_map: optional function applied to every parameter set (e.g. calibration scaling)."""
    rng = np.random.default_rng(seed)
    th_map = th_map or (lambda t: t)
    out = {}
    for key, lst in groups.items():
        st = stack(lst)
        n = np.full(len(lst), int(shots)) if shots else st["shots"].astype(int)
        pr0 = predict(th_map(th0), st)
        point = dict(valid=float(pr0["valid"].mean()), w0=float(pr0["marg"][:, :, 0].mean()))
        if st["has_opt"].all():
            point["post"] = float(pr0["post"].mean())
        sims = {q: [] for q in point}
        for th in draws:
            pr = predict(th_map(th), st)
            pats = np.stack([rng.multinomial(n[i], pr["joint"][i] / pr["joint"][i].sum()) for i in range(len(lst))]).astype(float)
            nos = rng.binomial(pats[:, valid_index(st["p"])].astype(int), np.clip(np.nan_to_num(pr["post"]), 0, 1)).astype(float)
            gs = group_stats(lst, pats, nos)
            for q in sims:
                sims[q].append(gs[q])
        meas = group_stats(lst, st["pat"], st["no"]) if st["shots"].sum() > 0 else {}
        row = {}
        for q in point:
            lo, hi = (float(v) for v in np.nanpercentile(sims[q], [2.5, 97.5]))
            row[q] = dict(pred=point[q], lo=lo, hi=hi)
            if q in meas and not (isinstance(meas[q], float) and math.isnan(meas[q])):
                row[q].update(measured=meas[q], inside=bool(lo <= meas[q] <= hi))
        out[key] = dict(n=len(lst), cz=float(st["cz"].mean()), tau_us=float(st["tau"].mean()), idle_us=float(st["idle"].mean()), q=row)
    return out


# ----------------------------------------------------------------------------
# --selftest
# ----------------------------------------------------------------------------
def selftest():
    rng = np.random.default_rng(7)
    # 1. no errors: the weight is conserved
    T = chain(0.0, 0.0, 0.0)
    assert np.allclose(T, np.eye(4)), T
    print("selftest 1 OK: no errors -> identity (the weight is conserved)")
    # 2. pure decay: binomial thinning in closed form; K-step chain vs closed form vs expm
    gt = 0.37
    s = math.exp(-gt)
    closed = np.zeros((4, 4))
    for w in range(4):
        for w2 in range(w + 1):
            closed[w2, w] = math.comb(w, w2) * s ** w2 * (1 - s) ** (w - w2)
    assert np.allclose(chain_expm(0.0, gt), closed, atol=1e-12)
    errs = {K: float(np.abs(chain(0.0, gt, 0.0, K) - closed).max()) for K in (64, 256, 1024, 4096)}
    assert errs[1024] < 1e-6 and errs[1024] < errs[256] < errs[64], errs
    print("selftest 2 OK: pure decay == binomial thinning (expm exact); K-step error", {k: f"{v:.1e}" for k, v in errs.items()})
    # 3. flip chain: stationary distribution Binomial(3, 1/2); also columns stay normalised with all channels on
    T = chain(60.0, 0.0, 0.0, 4096)
    assert np.allclose(T[:, 1], [1 / 8, 3 / 8, 3 / 8, 1 / 8], atol=1e-6), T[:, 1]
    T = chain(2.3, 0.4, 0.05)
    assert np.allclose(T.sum(0), 1.0) and (T >= 0).all()
    e = float(np.abs(T - chain_expm(2.3, 0.4, 0.05)).max())
    assert e < 1e-5, e
    print(f"selftest 3 OK: flip chain -> Binomial(3, 1/2); mixed chain normalised; K = {K_STEPS} vs expm max diff {e:.1e}")
    # 4. readout mapping vs brute force over the full 2^6 confusion matrix of two registers
    r3a = [(0.01, 0.03), (0.02, 0.015), (0.005, 0.04)]
    r3b = [(0.03, 0.01), (0.001, 0.02), (0.012, 0.022)]

    def conf(p01, p10):
        return np.array([[1 - p01, p10], [p01, 1 - p10]])
    M = np.array([[1.0]])
    for p01, p10 in r3a + r3b:                      # qubit 0 = most significant factor
        M = np.kron(M, conf(p01, p10))
    idx = np.arange(64)
    bits = (idx[:, None] >> (5 - np.arange(6))) & 1
    wa, wb = bits[:, :3].sum(1), bits[:, 3:].sum(1)
    Ra, Rb = readout_matrix(r3a), readout_matrix(r3b)
    assert np.allclose(Ra.sum(0), 1) and np.allclose(Rb.sum(0), 1)
    for ta in range(4):
        for tb in range(4):
            v = ((wa == ta) & (wb == tb)).astype(float)
            v /= v.sum()
            mv = M @ v
            brute = np.array([[mv[(wa == a) & (wb == b)].sum() for b in range(4)] for a in range(4)])
            assert np.allclose(brute, np.outer(Ra[:, ta], Rb[:, tb]), atol=1e-12)
    v = np.zeros(8)
    v[int("010", 2)] = 1.0
    Ma = np.kron(np.kron(conf(*r3a[0]), conf(*r3a[1])), conf(*r3a[2]))
    w3 = np.array([bin(i).count("1") for i in range(8)])
    assert np.allclose(readout_bits(r3a, [0, 1, 0]), [(Ma @ v)[w3 == w].sum() for w in range(4)])
    c = np.mean([(Ma @ np.eye(8)[i])[i] for i in (1, 2, 4)])
    assert abs(clean_prob(r3a) - c) < 1e-12
    print("selftest 4 OK: readout matrices == brute force over the 2^6 confusion matrix (all 16 true weight pairs); product-state and clean probabilities")
    # 5. pattern bookkeeping and the scrambling coefficients on a real package circuit
    meta = NM.load_package_meta()
    ideal = NM.Ideal(meta)
    name = "cp_seq_r3_seed1013"
    pr, is_opt, p = ideal.dist(name)
    cS = subset_coefs(pr, is_opt, p)
    for q in (0.0, 0.3, 1.0):
        co = np.array([q ** bin(i).count("1") * (1 - q) ** (p - bin(i).count("1")) for i in range(2 ** p)])
        assert abs(co @ cS - NM.local_popt(pr, is_opt, p, q)) < 1e-12
    inst = meta["instances"][meta["circuits"][name]["inst"]]
    opt_idx = np.where(is_opt)[0]
    dec = [list(np.unravel_index(i, (3,) * p)) for i in opt_idx]
    assert sorted(dec) == sorted([list(a) for a in inst["opt_assignments"]]), (dec, inst["opt_assignments"])
    cnt = {"001010100001": 5, "001010100011": 2, "000010100001": 1}
    pat = pattern_counts(cnt, 4)
    H = pat.reshape(4, 4, 4, 4)
    assert pat[valid_index(4)] == 5 and H[2, 1, 1, 1] == 2 and H[1, 1, 1, 0] == 1
    print("selftest 5 OK: subset coefficients == M2 local scrambling at equal q; axis k of the ideal distribution == pair k; pattern indexing")
    # 6. synthetic data from M3c with known parameters -> the fit recovers them
    recs = fit_records(ideal)
    truth = dict(ef_on=1.3e-3, ef_off=6e-4, ez_on=1.1e-3, ez_off=8e-4, G_idle=5.5e-3, Gg_on=1.5e-3, Gg_off=3.5e-3, sigma=0.6, pi_bad=0.0,
                 rho_bad=0.0, Gup=0.0, kc=1.0)
    syn = []
    for st, lst in ((stack(v), v) for v in _by_p(recs).values()):
        prd = predict(truth, st)
        for i, r in enumerate(lst):
            pat = rng.multinomial(200000, prd["joint"][i] / prd["joint"][i].sum()).astype(float)
            nv = float(pat[valid_index(r["p"])])
            r2 = dict(r, pat=pat, shots=200000.0, nv=nv)
            if r["cS"] is not None:
                r2["no"] = float(rng.binomial(int(nv), prd["post"][i]))
            syn.append(r2)
    th, info = fit(split_stacks(syn), "M3Cc")
    for k in variant_free("M3Cc")[0]:
        assert abs(th[k] - truth[k]) < 0.06 * truth[k], (k, th[k], truth[k])
    print("selftest 6 OK: synthetic data generated from M3Cc (2e5 shots per circuit): the fit recovers all 8 parameters within 6%")
    # 7. no IBM account code path in this module
    src = open(os.path.abspath(__file__), encoding="utf-8").read()
    assert ("QiskitRuntime" + "Service") not in src
    print("ALL SELF-TESTS PASSED")


def main():
    for _st in (sys.stdout, sys.stderr):
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--fit", action="store_true")
    ap.add_argument("--n-boot", type=int, default=200)
    args = ap.parse_args()
    warnings.simplefilter("ignore")
    set_low_priority()
    if args.selftest:
        selftest()
    if args.fit:
        import d2d_noise_m3_fit as FITMOD
        FITMOD.do_fit(args.n_boot)
    if not (args.selftest or args.fit):
        ap.print_help()


if __name__ == "__main__":
    main()
