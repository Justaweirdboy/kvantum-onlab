#!/usr/bin/env python
"""Noise models for the constraint-preserving (CP) QAOA hardware runs, fitted on the FIRST ibm_kingston run
(results_v3/hw/runs/submit_20261118_162738) and used to write down predictions for the SECOND run's package
(results_hw2/hw/) BEFORE it is run. Local only: no network, no account, nothing is submitted.

MODELS (N = CZ count of the transpiled circuit, n = qubits, p = n/3 registers, valid = one-hot in every register)

 M1  "two-rate" model (ideas_science/exp4_leak_model.py, unchanged):
        valid(N)      = A^(n/12) * exp(-e_leak * N)
        P(opt|valid)  = f * P_ideal + (1 - f) * P_uniform,      f = exp(-e_in * N)
        raw P(opt)    = valid * P(opt|valid)
     FIT (3 numbers, per DD setting): W-only and CP r=3 mean valid fraction -> A, e_leak; CP r=3 post-selected P(opt) -> e_in
     (f = mean over instances of (post - P_uniform) / (P_ideal - P_uniform), as in exp4).
     HELD OUT: CP r=4, wrong-sign r=3, gamma=0.

 M2  "split-leak + local scrambling" variant (added here because M1 misses two held-out run-1 quantities, see --fit):
        valid         = A^(n/12) * exp(-e_nc * N_nc - e_c * N_c)
                        N_nc = CZ of the W preparation + 9p per mixer layer (3 CZ per XX+YY edge; gates that are number
                        conserving only as a whole, so EVERY mid-gate Pauli error, also Z, leaves the one-hot subspace),
                        N_c  = N - N_nc (cost layer and routing; Z errors do not leak there)
        P(opt|valid)  = P(opt) of the ideal distribution after each register is independently replaced by a uniformly
                        random one with probability q = 1 - exp(-e_loc * N / p)          (q=0: ideal, q=1: uniform)
     FIT (4 numbers, per DD setting): W-only, gamma=0 and CP r=3 mean valid -> A, e_nc, e_c; CP r=3 post-selected P(opt) -> e_loc.
     HELD OUT: CP r=4, wrong-sign r=3 (valid and post), gamma=0 (post only).

 PEN penalty QAOA has no one-hot protection, so the leak picture does not apply. Empirical two-rate depolarising form
        valid = Fv * valid_ideal + (1 - Fv) * n_valid / 2^n,    raw P(opt) = Fo * P_ideal + (1 - Fo) * n_opt / 2^n,
        Fv = exp(-e_v * N), Fo = exp(-e_o * N)
     fitted on the ONLY penalty configuration of run 1 (r=6). There is no held-out penalty data: every penalty
     prediction is OUT-OF-MODEL (r=6: replication of the fitted point; r=3: extrapolation with a different lambda).

 AER second model: AerSimulator noise model built from the calibration saved with the run-1 job (CZ/sx/x errors, T1, T2,
     asymmetric readout; ideas_hw/sim_realcal.py), ALAP-scheduled ISA circuits. 12 qubits: density matrix; 15 qubits:
     statevector trajectories. Markovian: it has no meaningful DD / twirling prediction. On run 1 it closed about half
     of the hardware - FakeKingston gap and still OVERESTIMATED the valid fraction.

UNCERTAINTY: bootstrap over the 5 instances (resampled with replacement, paired across configurations) and over shot
noise (binomial resampling of the valid and optimal counts) for the parameters; prediction intervals add the binomial
shot noise of the future measurement. They do NOT contain calibration drift between days.

Usage:
    python d2d_noise_model.py --selftest
    python d2d_noise_model.py --fit            # fit on run 1, held-out table -> results_hw2/fit_run1.json / .txt
    python d2d_noise_model.py --aer            # Aer predictions for the package (resumable) -> results_hw2/aer_realcal.json
    python d2d_noise_model.py --coverage       # false-alarm rate of the falsification rule -> results_hw2/coverage.json
    python d2d_noise_model.py --predict        # results_hw2/predictions.json + predictions.md (with SHA-256)
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import argparse  # noqa: E402
import hashlib  # noqa: E402
import importlib.util  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
V3OUT = os.path.join(ROOT, "results_v3")
OUT = os.path.join(ROOT, "results_hw2")
HW = os.path.join(OUT, "hw")
RUN1 = os.path.join(V3OUT, "hw", "runs", "submit_20261118_162738")
RUN1_JOBS = {"dd_off": "dbus7qlarooc73fki3fg", "dd_on": "dbus7qff8rhs73bmt1rg"}
N_BOOT = 4000
BOOT_SEED = 20261118
FIT_M1 = [("w_only", 0), ("cp_seq", 3)]
FIT_M2 = [("w_only", 0), ("gamma0_cp_seq", 1), ("cp_seq", 3)]
FIT_PEN = [("pen", 6)]
HELD_OUT_J1 = [("cp_seq", 1), ("cp_seq", 2), ("cp_seq", 4), ("cp_seq", 6), ("wrong_cp_seq", 3), ("gamma0_cp_seq", 1)]
MAX_OUTSIDE = 2                 # falsification: more than this many held-out (config, quantity) pairs outside the 95% interval
QUANT = ("valid", "raw", "post")


# ----------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------
def set_low_priority():
    """BelowNormal priority on Windows (shared machine). The process handle is 64-bit: without argtypes ctypes truncates
    it and the call fails silently."""
    try:
        if os.name == "nt":
            import ctypes
            k = ctypes.windll.kernel32
            k.GetCurrentProcess.restype = ctypes.c_void_p
            k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
            k.SetPriorityClass.restype = ctypes.c_int
            return bool(k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000))
        os.nice(10)
        return True
    except Exception:
        return False


def load_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def save_json(path, data):
    def default(o):
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.floating):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        return str(o)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1, default=default)
    os.replace(tmp, path)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_runner():
    """The run-2 runner (results_hw2/hw/run_ibm_hw2.py): metric code, transpilation, regions. Never touches the account
    unless called with --submit / --real-dryrun / --fetch, which this module never does."""
    path = os.path.join(HW, "run_ibm_hw2.py")
    spec = importlib.util.spec_from_file_location("run_ibm_hw2", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_package_meta():
    return load_json(os.path.join(HW, "package_meta.json"))


def calibrated_fake(cal, qubits=None):
    """FakeKingston whose target carries the values of a saved backend.properties() dict `cal` (T1, T2, readout error,
    CZ / sx / x gate errors) on the given qubits (default: all). Durations stay those of the fake backend.
    Returns (backend, readout, n_updated_gates) with readout[q] = (P(meas 1 | prep 0), P(meas 0 | prep 1))."""
    from qiskit.transpiler import InstructionProperties
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    fake = FakeKingston()
    tgt = fake.target
    qs = set(range(tgt.num_qubits) if qubits is None else qubits)
    ro = {}
    for q in sorted(qs):
        P = {p["name"]: p["value"] for p in cal["qubits"][q]}
        if "T1" in P and "T2" in P:
            qp = tgt.qubit_properties[q]
            qp.t1 = P["T1"] * 1e-6
            qp.t2 = min(P["T2"] * 1e-6, 2 * P["T1"] * 1e-6)
        if "readout_error" in P and (q,) in tgt["measure"]:
            tgt.update_instruction_properties("measure", (q,), InstructionProperties(duration=tgt["measure"][(q,)].duration,
                                                                                    error=P["readout_error"]))
        if "prob_meas1_prep0" in P and "prob_meas0_prep1" in P:
            ro[q] = (P["prob_meas1_prep0"], P["prob_meas0_prep1"])
    n_upd = 0
    for g in cal["gates"]:
        gq = tuple(g["qubits"])
        if g["gate"] not in ("cz", "sx", "x") or not all(q in qs for q in gq) or gq not in tgt[g["gate"]]:
            continue
        e = next((p["value"] for p in g["parameters"] if p["name"] == "gate_error"), None)
        if e is None:
            continue
        tgt.update_instruction_properties(g["gate"], gq, InstructionProperties(duration=tgt[g["gate"]][gq].duration, error=e))
        n_upd += 1
    return fake, ro, n_upd


def run1_calibration():
    return load_json(os.path.join(RUN1, f"result_{RUN1_JOBS['dd_off']}.json"))["calibration_at_job_time"]


# ----------------------------------------------------------------------------
# Circuit descriptors and ideal distributions
# ----------------------------------------------------------------------------
class Ideal:
    """Exact noiseless distribution over the valid assignments for the CP circuits of the package (d2d_v3.CP3)."""

    def __init__(self, meta):
        self.meta = meta
        self._sims, self._dist, self._poly = {}, {}, {}

    def sim(self, p, seed):
        if (p, seed) not in self._sims:
            sys.path.insert(0, ROOT) if ROOT not in sys.path else None
            import d2d_v2 as V
            import d2d_v3 as V3
            if not hasattr(self, "_idata"):
                self._idata = V3.load_instances(V3OUT)
            idict = next(i for i in self._idata["instances"] if i["p"] == p and i["m"] == 2 and i["seed"] == seed)
            self._sims[(p, seed)] = V3.CP3(V.inst_from_json(idict), idict["exact"])
        return self._sims[(p, seed)]

    def dist(self, name):
        """(probabilities over the 3^p valid assignments, optimum mask) of a CP-family circuit."""
        if name not in self._dist:
            c = self.meta["circuits"][name]
            sim = self.sim(c["p"], c["seed"])
            if c["config"] == "w_only":
                pr = np.full(sim.N, 1.0 / sim.N)
            else:
                pr = sim.probs(np.array(c["angles"]), "seq", -1 if c["config"].startswith("wrong_") else 1)
            assert abs(float(pr[sim.is_opt].sum()) - c["ideal"]["p_opt"]) < 1e-9, name
            self._dist[name] = (pr, sim.is_opt, sim.p)
        return self._dist[name]

    def local_poly(self, name):
        """Polynomial (np.polyval coefficients, degree p) of q -> P(opt) after per-register depolarisation with probability q."""
        if name not in self._poly:
            pr, is_opt, p = self.dist(name)
            qs = 0.5 - 0.5 * np.cos(np.pi * (np.arange(p + 1) + 0.5) / (p + 1))
            ys = [local_popt(pr, is_opt, p, q) for q in qs]
            self._poly[name] = np.polyfit(qs, ys, p)
        return self._poly[name]


def local_popt(pr, is_opt, p, q):
    """P(opt) after every register (axis) is independently replaced by a uniform one with probability q."""
    s = round(len(pr) ** (1.0 / p))
    M = (1 - q) * np.eye(s) + q * np.ones((s, s)) / s
    t = pr.reshape((s,) * p)
    for ax in range(p):
        t = np.moveaxis(np.tensordot(M, t, axes=([1], [ax])), 0, ax)
    return float(t.reshape(-1)[is_opt].sum())


def describe(meta, name, cz=None):
    """Model-facing descriptor of a package circuit."""
    c = meta["circuits"][name]
    cfg = c["config"]
    fam = ("pen" if cfg == "pen" else "spam" if c["kind"] == "spam" else "w_delay" if c["kind"] == "w_delay" else "cp")
    layers = 0 if cfg == "w_only" or fam in ("spam", "w_delay") else c["r"]
    d = dict(name=name, family=fam, config=cfg, r=c["r"], seed=c.get("seed"), p=c["p"], n=c["p"] * (c["m"] + 1),
             cz=float(c["fake"]["cz"] if cz is None else cz), mix_layers=layers)
    if fam in ("cp", "w_delay"):
        wn = [x for x in meta["circuits"].values() if x["config"] == "w_only" and x["p"] == c["p"]]
        d["cz_w"] = float(np.mean([x["fake"]["cz"] for x in wn]))
    if fam == "pen":
        inst = meta["instances"][c["inst"]]
        n = d["n"]
        d.update(ideal_valid=c["ideal"]["feasible"], ideal_popt=c["ideal"]["p_opt"], floor_valid=inst["n_feasible"] / 2 ** n,
                 floor_opt=inst["n_opt"] / 2 ** n)
    return d


# ----------------------------------------------------------------------------
# The models: prediction for one circuit
# ----------------------------------------------------------------------------
def predict_M1(th, d, ideal):
    """th = dict(A, e_leak, e_in). Returns (valid, post) or None when the model does not cover the circuit."""
    if d["family"] == "spam":
        if not d["config"].startswith("spam_onehot"):
            return None
        return th["A"] ** (d["n"] / 12.0), None
    if d["family"] != "cp":
        return None
    v = th["A"] ** (d["n"] / 12.0) * math.exp(-th["e_leak"] * d["cz"])
    pr, is_opt, _ = ideal.dist(d["name"])
    f = math.exp(-th["e_in"] * d["cz"])
    return v, f * float(pr[is_opt].sum()) + (1 - f) * float(is_opt.mean())


def split_counts(d):
    n_nc = d["cz_w"] + 9 * d["p"] * d["mix_layers"]
    return n_nc, max(d["cz"] - n_nc, 0.0)


def predict_M2(th, d, ideal):
    """th = dict(A, e_nc, e_c, e_loc)."""
    if d["family"] == "spam":
        if not d["config"].startswith("spam_onehot"):
            return None
        return th["A"] ** (d["n"] / 12.0), None
    if d["family"] != "cp":
        return None
    n_nc, n_c = split_counts(d)
    v = th["A"] ** (d["n"] / 12.0) * math.exp(-th["e_nc"] * n_nc - th["e_c"] * n_c)
    q = 1 - math.exp(-th["e_loc"] * d["cz"] / d["p"])
    return v, float(np.polyval(ideal.local_poly(d["name"]), q))


def predict_PEN(th, d, ideal=None):
    """th = dict(e_v, e_o). Returns (valid, post)."""
    if d["family"] != "pen":
        return None
    fv, fo = math.exp(-th["e_v"] * d["cz"]), math.exp(-th["e_o"] * d["cz"])
    v = fv * d["ideal_valid"] + (1 - fv) * d["floor_valid"]
    raw = fo * d["ideal_popt"] + (1 - fo) * d["floor_opt"]
    return v, raw / v


PREDICT = dict(M1=predict_M1, M2=predict_M2, PEN=predict_PEN)


# ----------------------------------------------------------------------------
# Fitting. obs[(config, r)] = list of dict(d=descriptor, shots, nv, no) (one per instance, sorted by seed)
# ----------------------------------------------------------------------------
def _mean_valid(lst):
    return float(np.mean([o["nv"] / o["shots"] for o in lst]))


def _mean_cz(lst):
    return float(np.mean([o["d"]["cz"] for o in lst]))


def _mean_post(lst):
    return float(np.mean([o["no"] / o["nv"] for o in lst if o["nv"] > 0]))


def fit_M1(obs, ideal):
    w, c3 = obs[FIT_M1[0]], obs[FIT_M1[1]]
    vw, v3, nw, n3 = _mean_valid(w), _mean_valid(c3), _mean_cz(w), _mean_cz(c3)
    e_leak = math.log(vw / v3) / (n3 - nw)
    A = (vw * math.exp(e_leak * nw)) ** (12.0 / w[0]["d"]["n"])
    fs = []
    for o in c3:
        pr, is_opt, _ = ideal.dist(o["d"]["name"])
        u = float(is_opt.mean())
        fs.append((o["no"] / o["nv"] - u) / (float(pr[is_opt].sum()) - u))
    f = min(max(float(np.mean(fs)), 1e-6), 1.0)
    return dict(A=A, e_leak=e_leak, e_in=-math.log(f) / n3, f_r3=f)


def fit_M2(obs, ideal):
    w, g0, c3 = obs[FIT_M2[0]], obs[FIT_M2[1]], obs[FIT_M2[2]]
    vw, vg, v3 = _mean_valid(w), _mean_valid(g0), _mean_valid(c3)
    nw = _mean_cz(w)
    ncg = float(np.mean([split_counts(o["d"])[0] for o in g0]))
    ccg = float(np.mean([split_counts(o["d"])[1] for o in g0]))
    nc3 = float(np.mean([split_counts(o["d"])[0] for o in c3]))
    cc3 = float(np.mean([split_counts(o["d"])[1] for o in c3]))
    # ln v = ln A' - e_nc N_nc - e_c N_c  with A' = A^(n/12); three equations, three unknowns
    M = np.array([[1.0, -nw, 0.0], [1.0, -ncg, -ccg], [1.0, -nc3, -cc3]])
    lnA, e_nc, e_c = np.linalg.solve(M, np.log([vw, vg, v3]))
    A = math.exp(lnA * 12.0 / w[0]["d"]["n"])
    target = _mean_post(c3)
    polys = [(ideal.local_poly(o["d"]["name"]), o["d"]["cz"] / o["d"]["p"]) for o in c3]

    def g(e):
        return float(np.mean([np.polyval(pl, 1 - math.exp(-e * k)) for pl, k in polys])) - target
    lo, hi = 0.0, 0.2
    if g(lo) <= 0:                       # measured above the ideal: no scrambling
        e_loc = 0.0
    elif g(hi) >= 0:                     # measured below the fully scrambled value
        e_loc = hi
    else:
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if g(mid) > 0:
                lo = mid
            else:
                hi = mid
        e_loc = 0.5 * (lo + hi)
    return dict(A=A, e_nc=float(e_nc), e_c=float(e_c), e_loc=e_loc)


def fit_PEN(obs, ideal=None):
    lst = obs[FIT_PEN[0]]
    n = _mean_cz(lst)
    v = _mean_valid(lst)
    raw = float(np.mean([o["no"] / o["shots"] for o in lst]))
    vi, pi = (float(np.mean([o["d"][k] for o in lst])) for k in ("ideal_valid", "ideal_popt"))
    fv_, fo_ = (float(np.mean([o["d"][k] for o in lst])) for k in ("floor_valid", "floor_opt"))
    Fv = min(max((v - fv_) / (vi - fv_), 1e-6), 1.0)
    Fo = min(max((raw - fo_) / (pi - fo_), 1e-6), 1.0)
    return dict(e_v=-math.log(Fv) / n, e_o=-math.log(Fo) / n, F_valid_r6=Fv, F_opt_r6=Fo)


FIT = dict(M1=(fit_M1, FIT_M1), M2=(fit_M2, FIT_M2), PEN=(fit_PEN, FIT_PEN))


def build_obs(meta, rows):
    """rows: list of dict(name, config, r, seed, cz, shots, n_valid, n_opt) -> obs dict (lists sorted by seed)."""
    obs = {}
    for r in rows:
        if r.get("seed") is None or r["name"] not in meta["circuits"]:
            continue
        obs.setdefault((r["config"], r["r"]), []).append(dict(d=describe(meta, r["name"], r["cz"]), shots=float(r["shots"]),
                                                              nv=float(r["n_valid"]), no=float(r["n_opt"]), seed=r["seed"]))
    for k in obs:
        obs[k].sort(key=lambda o: o["seed"])
    return obs


def resample_obs(obs, rng, instances=True, shots=True):
    """One bootstrap replicate: instances resampled with replacement (the same draw for every configuration), then the
    valid count ~ Binomial(shots, valid), the optimal count ~ Binomial(valid count, post)."""
    seeds = sorted({o["seed"] for lst in obs.values() for o in lst})
    pick = list(rng.choice(seeds, size=len(seeds), replace=True)) if instances else seeds
    out = {}
    for k, lst in obs.items():
        by = {o["seed"]: o for o in lst}
        new = []
        for s in pick:
            if s not in by:
                continue
            o = by[s]
            if shots:
                nv = float(rng.binomial(int(o["shots"]), o["nv"] / o["shots"]))
                no = float(rng.binomial(int(nv), o["no"] / o["nv"])) if nv > 0 and o["nv"] > 0 else 0.0
                o = dict(o, nv=max(nv, 1.0), no=no)
            new.append(o)
        out[k] = new
    return out


def bootstrap_params(model, obs, ideal, n_boot=N_BOOT, seed=BOOT_SEED):
    fit, need = FIT[model]
    rng = np.random.default_rng(seed)
    sub = {k: obs[k] for k in need}
    draws = []
    for _ in range(n_boot):
        try:
            th = fit(resample_obs(sub, rng), ideal)
        except (ValueError, ZeroDivisionError, np.linalg.LinAlgError):
            continue
        if all(np.isfinite(v) for v in th.values()):
            draws.append(th)
    return draws


def param_summary(point, draws):
    out = {}
    for k, v in point.items():
        a = np.array([d[k] for d in draws])
        out[k] = dict(value=v, lo=float(np.percentile(a, 2.5)), hi=float(np.percentile(a, 97.5)), sd=float(a.std()))
    return out


def predict_group(model, point, draws, descs, ideal, shots, seed=BOOT_SEED + 1, has_opt=True):
    """Prediction for the MEAN over a group of circuits (one configuration, the package instances) and for each circuit.
    Interval = 2.5 .. 97.5 percentile over the parameter bootstrap, each draw followed by a simulated measurement
    (valid count ~ Binomial(shots, valid), optimal count ~ Binomial(valid count, post)); the group statistics are
    computed as the runner does (post = mean of the per-instance ratios). None if the model does not cover the circuits."""
    f = PREDICT[model]
    pt = [f(point, d, ideal) for d in descs]
    if any(x is None for x in pt):
        return None
    rng = np.random.default_rng(seed)
    nb = len(draws)
    V = np.zeros((nb, len(descs)))
    Pm = np.zeros((nb, len(descs)))
    for b, th in enumerate(draws):
        for i, d in enumerate(descs):
            v, po = f(th, d, ideal)
            V[b, i] = min(max(v, 0.0), 1.0)
            Pm[b, i] = min(max(po if po is not None else 0.0, 0.0), 1.0)
    nv = rng.binomial(int(shots), V)
    no = rng.binomial(nv, Pm)
    sim = dict(valid=nv / shots, raw=no / shots, post=np.where(nv > 0, no / np.maximum(nv, 1), np.nan))

    def cell(point_v, arr):
        return dict(pred=float(point_v), lo=float(np.nanpercentile(arr, 2.5)), hi=float(np.nanpercentile(arr, 97.5)))
    pv = np.array([x[0] for x in pt])
    pp = np.array([x[1] if x[1] is not None else np.nan for x in pt])
    group = dict(valid=cell(pv.mean(), sim["valid"].mean(1)))
    per = [dict(name=d["name"], valid=cell(pv[i], sim["valid"][:, i])) for i, d in enumerate(descs)]
    if has_opt and not np.isnan(pp).any():
        group.update(raw=cell((pv * pp).mean(), sim["raw"].mean(1)), post=cell(pp.mean(), np.nanmean(sim["post"], axis=1)))
        for i in range(len(descs)):
            per[i].update(raw=cell(pv[i] * pp[i], sim["raw"][:, i]), post=cell(pp[i], sim["post"][:, i]))
    return dict(group=group, circuits=per)


# ----------------------------------------------------------------------------
# Data: run 1, run 2
# ----------------------------------------------------------------------------
def run1_rows():
    """{"dd_off": rows, "dd_on": rows}; names of run 1 == names of the same configurations in the run-2 package."""
    sub = load_json(os.path.join(RUN1, "submission.json"))
    cz = {t["name"]: t["cz"] for t in sub["transpile"]}
    out = {}
    for tag, jid in RUN1_JOBS.items():
        d = load_json(os.path.join(RUN1, f"result_{jid}.json"))
        assert bool(d["dd_from_job_options"]) == (tag == "dd_on")
        rows = []
        for c in d["circuits"]:
            S = c["metrics"]["shots"]
            rows.append(dict(name=c["name"], config=c["config"], r=c["r"], seed=c["seed"], cz=cz[c["name"]], shots=S,
                             n_valid=round(c["metrics"]["feasible_raw"] * S), n_opt=round(c["metrics"]["p_opt_raw"] * S)))
        out[tag] = rows
    return out


def hw2_rows(result):
    """Rows from one results_hw2 result_<arm>__<job>.json (the runner's format)."""
    return [dict(name=c["name"], config=c["config"], r=c["r"], seed=c.get("seed"), cz=c["cz"], shots=c["metrics"]["shots"],
                 n_valid=c["metrics"]["n_feasible"], n_opt=c["metrics"].get("n_opt", 0.0)) for c in result["circuits"]]


def measured_group(lst):
    """Measured group statistics with binomial SEs, computed like the runner's summary."""
    v = np.array([o["nv"] / o["shots"] for o in lst])
    raw = np.array([o["no"] / o["shots"] for o in lst])
    post = np.array([o["no"] / o["nv"] if o["nv"] > 0 else np.nan for o in lst])
    n = len(lst)
    return dict(valid=float(v.mean()), raw=float(raw.mean()), post=float(np.nanmean(post)),
                valid_se=math.sqrt(sum(x * (1 - x) / o["shots"] for x, o in zip(v, lst))) / n,
                raw_se=math.sqrt(sum(x * (1 - x) / o["shots"] for x, o in zip(raw, lst))) / n,
                post_se=math.sqrt(sum(x * (1 - x) / max(o["nv"], 1) for x, o in zip(post, lst) if not np.isnan(x))) / n,
                cz=_mean_cz(lst), n=n)


def fit_and_check(meta, rows, ideal, n_boot=N_BOOT, models=("M1", "M2", "PEN")):
    """The frozen protocol on one data set (one job): fit every model on its fit set, bootstrap, and compare every other
    configuration present in the data with its 95% prediction interval. Used on run 1 (--fit) and, unchanged, on run 2
    (compare_hw2.py). Returns dict(params, checks)."""
    obs = build_obs(meta, rows)
    out = dict(params={}, checks=[], skipped={})
    for model in models:
        fit, need = FIT[model]
        if any(k not in obs for k in need):
            out["skipped"][model] = f"fit set incomplete: needs {need}"
            continue
        point = fit(obs, ideal)
        draws = bootstrap_params(model, obs, ideal, n_boot)
        out["params"][model] = dict(point=point, summary=param_summary(point, draws), n_boot=len(draws), fit_set=[list(k) for k in need])
        for k, lst in sorted(obs.items()):
            descs = [o["d"] for o in lst]
            pr = predict_group(model, point, draws, descs, ideal, lst[0]["shots"])
            if pr is None:
                continue
            ms = measured_group(lst)
            role = "fitted" if k in need else "held-out"
            if model == "M2" and k == ("gamma0_cp_seq", 1):
                role = "fitted (valid) / held-out (post)"
            if model == "PEN":
                role = "fitted (single point)" if k in need else "out-of-model extrapolation"
            row = dict(model=model, config=k[0], r=k[1], role=role, cz=ms["cz"], n=ms["n"])
            for q in QUANT:
                c = pr["group"][q]
                row[q] = dict(measured=ms[q], measured_se=ms[q + "_se"], pred=c["pred"], lo=c["lo"], hi=c["hi"],
                              inside=bool(c["lo"] <= ms[q] <= c["hi"]))
            out["checks"].append(row)
    return out


def held_out_verdict(checks, model, configs=HELD_OUT_J1, quantities=("valid", "post"), max_outside=MAX_OUTSIDE):
    """Counts the held-out (configuration, quantity) pairs outside the 95% interval. For M2 gamma=0 valid is a fitted
    quantity and is not counted."""
    used, outside = [], []
    for row in checks:
        if row["model"] != model or (row["config"], row["r"]) not in configs:
            continue
        for q in quantities:
            if model == "M2" and row["config"] == "gamma0_cp_seq" and q == "valid":
                continue
            used.append((row["config"], row["r"], q))
            if not row[q]["inside"]:
                outside.append((row["config"], row["r"], q))
    return dict(model=model, n_compared=len(used), n_outside=len(outside), outside=outside, max_outside=max_outside,
                falsified=len(outside) > max_outside, compared=used)


def format_checks(res, title):
    L = [title]
    for m, p in res["params"].items():
        L.append(f"  {m} parameters (95% bootstrap interval; fit set {p['fit_set']}):")
        for k, s in p["summary"].items():
            sc = 100.0 if k.startswith("e_") else 1.0
            unit = " %/CZ" if k.startswith("e_") else ""
            L.append(f"      {k:10s} = {sc * s['value']:.4f}{unit}   [{sc * s['lo']:.4f}, {sc * s['hi']:.4f}]")
    L.append(f"  {'model':5s} {'config':15s} r {'role':34s} {'CZ':>4s} | {'valid % meas / pred [95% PI]':34s} | "
             f"{'post-sel. P(opt) % meas / pred [PI]':38s} | raw P(opt) % meas / pred [PI]")
    for r in res["checks"]:
        cells = []
        for q in ("valid", "post", "raw"):
            c = r[q]
            cells.append(f"{100 * c['measured']:6.2f} / {100 * c['pred']:6.2f} [{100 * c['lo']:5.2f}, {100 * c['hi']:5.2f}] {'ok ' if c['inside'] else 'OUT'}")
        L.append(f"  {r['model']:5s} {r['config']:15s} {r['r']} {r['role']:34s} {r['cz']:4.0f} | " + " | ".join(cells))
    return "\n".join(L)


# ----------------------------------------------------------------------------
# --fit
# ----------------------------------------------------------------------------
def do_fit(n_boot=N_BOOT, quiet=False):
    meta = load_package_meta()
    ideal = Ideal(meta)
    rows = run1_rows()
    out, txt = {}, []
    for tag in ("dd_off", "dd_on"):
        res = fit_and_check(meta, rows[tag], ideal, n_boot)
        res["verdict"] = {m: held_out_verdict(res["checks"], m) for m in ("M1", "M2")}
        out[tag] = res
        txt.append(format_checks(res, f"=== run 1 ({'DD off' if tag == 'dd_off' else 'DD on, XpXm'}; twirling on), job {RUN1_JOBS[tag]} ==="))
        for m in ("M1", "M2"):
            v = res["verdict"][m]
            txt.append(f"  {m}: held-out (valid, post) pairs outside the 95% interval: {v['n_outside']} of {v['n_compared']} {v['outside']}")
        txt.append("")
    text = "\n".join(txt)
    save_json(os.path.join(OUT, "fit_run1.json"), dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), n_boot=n_boot,
                                                      protocol=dict(M1=FIT_M1, M2=FIT_M2, PEN=FIT_PEN), runs=out))
    with open(os.path.join(OUT, "fit_run1.txt"), "w", encoding="utf-8") as f:
        f.write(text + "\n")
    if not quiet:
        print(text)
    return out


# ----------------------------------------------------------------------------
# --aer : second model, Aer noise simulation from the run-1 job-time calibration
# ----------------------------------------------------------------------------
def aer_jobs(meta):
    """(arm label, dd) -> circuit names. The no-DD arms share one simulation; XpXm is simulated with the local X-X
    PadDynamicalDecoupling pass (the server-side pass may differ); XY4 and 'no twirling' have no Aer counterpart."""
    jobs = {a["arm"]: a for a in meta["jobs"]}
    return [("J1_main12", False, jobs["J1_main12"]["circuits"]), ("J2_xpxm", True, jobs["J2_xpxm"]["circuits"]),
            ("J3_q15", False, jobs["J3_q15"]["circuits"])]


def do_aer(shots12=50000, shots15=2048, only=None):
    sys.path.insert(0, ROOT)
    import d2d_hw as H
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, ReadoutError
    R = load_runner()
    meta, logical = R.load_package(HW)
    cal = run1_calibration()
    fake, ro, n_upd = calibrated_fake(cal)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nm = NoiseModel.from_backend(fake)
        for q, (p01, p10) in ro.items():
            nm.add_readout_error(ReadoutError([[1 - p01, p01], [p10, 1 - p10]]), [q], warnings=False)
    path = os.path.join(OUT, "aer_realcal.json")
    data = load_json(path) if os.path.exists(path) else dict(rows=[])
    data["meta"] = dict(noise="NoiseModel.from_backend(FakeKingston with the calibration saved with run-1 job "
                              f"{RUN1_JOBS['dd_off']}: T1, T2, CZ/sx/x errors on all qubits; {n_upd} gate entries) + asymmetric readout errors",
                        calibration_last_update=cal["last_update_date"], scheduling="ALAP (d2d_hw.schedule); dd: X-X PadDynamicalDecoupling",
                        method_12q=f"density_matrix, {shots12} shots sampled from the exact noisy state",
                        method_15q=f"statevector trajectories, {shots15} shots (one trajectory per shot; about 25 ms per shot at 4 threads, "
                                   "hence the small shot count; rows computed earlier with more shots are kept)", threads=4)
    done = {(r["label"], r["name"]) for r in data["rows"]}
    sims = {12: AerSimulator(method="density_matrix", noise_model=nm, max_parallel_threads=4),
            15: AerSimulator(method="statevector", noise_model=nm, max_parallel_threads=4)}
    arms = {a["arm"]: a for a in meta["jobs"]}
    isa, stats, infos = R.build_isa(fake, meta, logical, [arms["J1_main12"], arms["J3_q15"]])
    t00 = time.time()
    for label, dd, names in aer_jobs(meta):
        if only and label not in only:
            continue
        for nme in names:
            if (label, nme) in done:
                continue
            c = meta["circuits"][nme]
            n = c["p"] * (c["m"] + 1)
            circ = H.schedule(isa[nme], dd=dd)
            t0 = time.time()
            shots = shots12 if n == 12 else shots15
            counts = sims[n].run(circ, shots=shots, seed_simulator=11).result().get_counts()
            inst = meta["instances"][c["inst"]] if c.get("inst") else None
            mt = R.metrics_from_counts(inst, counts, c["p"], c["m"])
            row = dict(label=label, dd=dd, name=nme, config=c["config"], r=c["r"], seed=c.get("seed"), n=n, cz=stats[nme]["cz"], shots=shots,
                       valid=mt["feasible_raw"], n_valid=mt["n_feasible"], raw=mt.get("p_opt_raw"), n_opt=mt.get("n_opt"),
                       post=mt.get("p_opt_post"), sim_time=time.time() - t0)
            data["rows"].append(row)
            done.add((label, nme))
            save_json(path, data)
            print(f"[{time.time() - t00:6.0f}s] {label:10s} {nme:32s} valid {row['valid']:.4f} raw {row['raw'] if row['raw'] is None else round(row['raw'], 4)} "
                  f"[{row['sim_time']:.1f}s]", flush=True)
    data["meta"]["time_s"] = data["meta"].get("time_s", 0.0) + time.time() - t00
    save_json(path, data)


def aer_group(rows, shots, seed=BOOT_SEED + 2, n_sim=4000):
    """Group prediction from Aer rows (one configuration): point = simulated probabilities; interval = binomial shot
    noise of the future measurement at the package shot count PLUS the sampling error of the simulation itself
    (parametric bootstrap of the simulated counts). No parameter uncertainty: the calibration is taken as exact."""
    rng = np.random.default_rng(seed)
    k = len(rows)
    has_opt = all(r["raw"] is not None for r in rows)
    v = np.array([r["valid"] for r in rows])
    S = np.array([r["shots"] for r in rows])
    vs = rng.binomial(S.astype(int), v, size=(n_sim, k)) / S
    nv = rng.binomial(int(shots), np.clip(vs, 0, 1))

    def cell(pt, arr):
        return dict(pred=float(pt), lo=float(np.nanpercentile(arr, 2.5)), hi=float(np.nanpercentile(arr, 97.5)))
    group = dict(valid=cell(v.mean(), (nv / shots).mean(1)))
    per = [dict(name=r["name"], valid=cell(v[i], nv[:, i] / shots)) for i, r in enumerate(rows)]
    if has_opt:
        post = np.array([r["post"] if r["post"] is not None else 0.0 for r in rows])
        nvs = np.array([max(r["n_valid"], 1) for r in rows])
        ps = rng.binomial(nvs.astype(int), post, size=(n_sim, k)) / nvs
        no = rng.binomial(nv, np.clip(ps, 0, 1))
        pp = np.where(nv > 0, no / np.maximum(nv, 1), np.nan)
        group.update(raw=cell((v * post).mean(), (no / shots).mean(1)), post=cell(post.mean(), np.nanmean(pp, axis=1)))
        for i in range(k):
            per[i].update(raw=cell(v[i] * post[i], no[:, i] / shots), post=cell(post[i], pp[:, i]))
    return dict(group=group, circuits=per)


# ----------------------------------------------------------------------------
# --predict
# ----------------------------------------------------------------------------
ARM_FIT = {"J1_main12": "dd_off", "J2_A1": "dd_off", "J2_A2": "dd_off", "J2_notwirl": "dd_off", "J2_xpxm": "dd_on", "J2_xy4": None,
           "J3_q15": "dd_off"}
ARM_AER = {"J1_main12": "J1_main12", "J2_A1": "J1_main12", "J2_A2": "J1_main12", "J2_notwirl": "J1_main12", "J2_xpxm": "J2_xpxm",
           "J2_xy4": None, "J3_q15": "J3_q15"}
ARM_NOTE = {"J2_notwirl": "the models have no twirling term: same numbers as the twirled arm (run 1 was twirled; without twirling coherent "
                          "errors are not averaged, so a deviation here is not a model failure)",
            "J2_xy4": "no run-1 data with XY4 and no Aer counterpart: NO prediction",
            "J2_xpxm": "fitted on the run-1 DD-on (XpXm) job",
            "J3_q15": "EXTRAPOLATION in size and to another region: A scales as A^(15/12), per-CZ rates of the run-1 ring assumed"}


def status_of(arm, cfg, r, model):
    if arm == "J3_q15":
        return "extrapolation (15 qubits, other region)"
    if model == "PEN":
        return "out-of-model: replication of the single fitted point" if (cfg, r) in FIT_PEN else "out-of-model: extrapolation"
    if cfg.startswith("spam_onehot"):
        return "held-out (new kind of circuit: N = 0)"
    need = FIT[model][1]
    if (cfg, r) in need:
        return "replication of a fitted configuration"
    return "held-out"


def t1_only_wdelay(meta, cal, name, valid_w):
    """Out-of-model reference for 'W + delay': the measured W-only valid fraction times the probability that no excitation
    decays during the extra delay (T1 of the run-1 calibration; each register holds one excitation, uniformly on its
    3 qubits; pure dephasing does not change the valid fraction)."""
    c = meta["circuits"][name]
    phys = meta["regions"]["ring12"]["physical_layout"]
    delay = c["match_duration_fake_s"] - c["base_duration_fake_s"]
    surv = 1.0
    for k in range(c["p"]):
        t1 = [next(p["value"] for p in cal["qubits"][phys[3 * k + j]] if p["name"] == "T1") * 1e-6 for j in range(3)]
        surv *= float(np.mean([math.exp(-delay / t) for t in t1]))
    return valid_w * surv, delay


def do_predict(n_boot=N_BOOT):
    meta = load_package_meta()
    ideal = Ideal(meta)
    rows1 = run1_rows()
    cal = run1_calibration()
    aer_path = os.path.join(OUT, "aer_realcal.json")
    aer = load_json(aer_path) if os.path.exists(aer_path) else dict(rows=[], meta=None)
    aer_by = {}
    for r in aer["rows"]:
        aer_by.setdefault(r["label"], {})[r["name"]] = r
    fits = {}
    for tag in ("dd_off", "dd_on"):
        obs = build_obs(meta, rows1[tag])
        fits[tag] = {}
        for model in ("M1", "M2", "PEN"):
            point = FIT[model][0](obs, ideal)
            draws = bootstrap_params(model, obs, ideal, n_boot)
            fits[tag][model] = dict(point=point, draws=draws, summary=param_summary(point, draws))
    heldout = do_fit(n_boot, quiet=True)
    arms = {a["arm"]: a for a in meta["jobs"]}
    # calibration ratio between the 15-qubit region and the run-1 ring (run-1 job-time calibration), for the scaled variant
    R = load_runner()
    calfake, _, _ = calibrated_fake(cal)
    det12 = R.region_score(calfake.target, meta["regions"]["ring12"]["qubits"])[1]
    det15 = R.region_score(calfake.target, meta["regions"]["reg15"]["candidates"][0]["qubits"])[1]
    s_cz, s_ro = det15["mean_cz_err"] / det12["mean_cz_err"], det15["mean_readout_err"] / det12["mean_readout_err"]

    def scaled(model, th):
        t = dict(th)
        t["A"] = math.exp(math.log(th["A"]) * s_ro)
        for k in ("e_leak", "e_in", "e_nc", "e_c", "e_loc"):
            if k in t:
                t[k] = th[k] * s_cz
        return t
    config_rows, circuit_rows = [], []
    for arm, a in arms.items():
        tag = ARM_FIT[arm]
        groups = {}
        for nme in a["circuits"]:
            c = meta["circuits"][nme]
            groups.setdefault((c["kind"], c["config"], c["r"]), []).append(nme)
        for (kind, cfg, r), names in groups.items():
            descs = [describe(meta, n_) for n_ in names]
            c0 = meta["circuits"][names[0]]
            row = dict(arm=arm, kind=kind, config=cfg, r=r, n_qubits=descs[0]["n"], n_circuits=len(names), shots=a["shots"],
                       options=a["options"], cz=float(np.mean([d["cz"] for d in descs])), note=ARM_NOTE.get(arm),
                       ideal_p_opt=(float(np.mean([meta["circuits"][n_]["ideal"]["p_opt"] for n_ in names])) if c0.get("ideal") else None),
                       models={})
            per = {n_: dict(arm=arm, name=n_, config=cfg, r=r, seed=meta["circuits"][n_].get("seed"), shots=a["shots"],
                            cz=meta["circuits"][n_]["fake"]["cz"], models={}) for n_ in names}
            has_opt = kind == "qaoa"
            if tag is not None:
                for model in ("M1", "M2", "PEN"):
                    ft = fits[tag][model]
                    pr = predict_group(model, ft["point"], ft["draws"], descs, ideal, a["shots"], has_opt=has_opt)
                    if pr is None:
                        continue
                    key = "LEAK_" + model if model != "PEN" else "PEN"
                    row["models"][key] = dict(pr["group"], status=status_of(arm, cfg, r, model), fit=tag)
                    for cc in pr["circuits"]:
                        per[cc["name"]]["models"][key] = {q: cc[q] for q in QUANT if q in cc}
                    if arm == "J3_q15" and model != "PEN":
                        ps = predict_group(model, scaled(model, ft["point"]), [scaled(model, d_) for d_ in ft["draws"]], descs, ideal,
                                           a["shots"], has_opt=has_opt)
                        row["models"][key + "_calscaled"] = dict(ps["group"], status="extrapolation, rates scaled by the calibration ratio "
                                                                 f"(CZ error x{s_cz:.2f}, readout error x{s_ro:.2f})", fit=tag)
            if kind == "w_delay" and tag is not None:
                vw = float(np.mean([r_["n_valid"] / r_["shots"] for r_ in rows1[tag] if r_["config"] == "w_only"]))
                v, delay = t1_only_wdelay(meta, cal, names[0], vw)
                se = math.sqrt(v * (1 - v) / a["shots"])
                row["models"]["T1_ONLY"] = dict(valid=dict(pred=v, lo=v - 2 * se, hi=v + 2 * se), delay_s=delay,
                                                status="out-of-model reference: run-1 W-only valid x T1 survival over the extra delay; "
                                                       "interval = shot noise only. M1 / M2 depend only on the CZ count, i.e. they "
                                                       f"predict NO change from W-only ({100 * vw:.1f}%)")
                row["models"]["LEAK_M1_M2_no_time_dependence"] = dict(valid=dict(pred=vw, lo=vw - 2 * math.sqrt(vw * (1 - vw) / a["shots"]),
                                                                                 hi=vw + 2 * math.sqrt(vw * (1 - vw) / a["shots"])),
                                                                      status="what a purely CZ-count-driven model implies")
            lab = ARM_AER[arm]
            if lab and all(n_ in aer_by.get(lab, {}) for n_ in names):
                pr = aer_group([aer_by[lab][n_] for n_ in names], a["shots"])
                row["models"]["AER"] = dict(pr["group"], status="second model (run-1 calibration); interval = shot noise only"
                                            + ("; trajectories" if arm == "J3_q15" else ""))
                for cc in pr["circuits"]:
                    per[cc["name"]]["models"]["AER"] = {q: cc[q] for q in QUANT if q in cc}
            config_rows.append(row)
            circuit_rows += list(per.values())
    falsification = dict(
        interval="95% prediction interval: parameter bootstrap (instances + shot noise of the fit data) + binomial shot noise of the new measurement",
        S_structure=dict(
            what="frozen protocol refitted on run 2's OWN J1 data (fit sets as in run 1), then the held-out J1 configurations",
            arm="J1_main12", held_out=[list(k) for k in HELD_OUT_J1], quantities=["valid", "post"],
            n_pairs=dict(M1=2 * len(HELD_OUT_J1), M2=2 * len(HELD_OUT_J1) - 1), max_outside=MAX_OUTSIDE,
            rule=f"a model is FALSIFIED if more than {MAX_OUTSIDE} held-out (configuration, quantity) pairs fall outside their 95% interval",
            chance="with 12 independent 95% intervals the probability of 3 or more misses by chance is about 2%"),
        D_day_to_day=dict(
            what="the numbers in this file (parameters from run 1) against run 2, same pairs",
            rule=f"more than {MAX_OUTSIDE} pairs outside while criterion S passes = the PARAMETERS drifted between the two calibration days, "
                 "the model form survived; both failing = the model is falsified"),
        false_alarm_simulation=(load_json(os.path.join(OUT, "coverage.json")) if os.path.exists(os.path.join(OUT, "coverage.json")) else None),
        discriminating=["SPAM one-hot product states (N = 0): M1 predicts valid = A(M1), M2 predicts A(M2)",
                        "gamma=0 valid fraction: M1 predicts it from the common per-CZ rate, M2 uses it in the fit (run 1: M1 was 3.3 / 6.4 pp too high)",
                        "wrong-sign r=3 post-selected P(opt): M1 (uniform scrambling) predicts ~0.45%, M2 (local scrambling) ~0.1%",
                        "W + delay: M1 and M2 predict no change from W-only; a clear drop means time (T1), not CZ count, drives part of the leak"],
        not_counted=["penalty QAOA (out-of-model)", "15 qubits (extrapolation)", "J2 arms (DD / twirling are not in the model)", "W + delay, SPAM"])
    out = dict(
        created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), created_local=time.strftime("%Y-%m-%d %H:%M:%S %z"),
        written_before_run2=True,
        package=dict(built_utc=meta.get("built_utc"), package_meta_sha256=sha256_file(os.path.join(HW, "package_meta.json")),
                     runner_sha256=sha256_file(os.path.join(HW, "run_ibm_hw2.py"))),
        noise_model_sha256=sha256_file(os.path.abspath(__file__)),
        fitted_on=dict(run="results_v3/hw/runs/submit_20261118_162738 (ibm_kingston, 2026-11-18)", jobs=RUN1_JOBS, n_boot=n_boot,
                       fit_sets=dict(M1=FIT_M1, M2=FIT_M2, PEN=FIT_PEN)),
        models=dict(doc=__doc__, parameters={tag: {m: fits[tag][m]["summary"] for m in fits[tag]} for tag in fits},
                    arm_uses_fit=ARM_FIT, arm_uses_aer=ARM_AER, aer=aer.get("meta"),
                    calibration_ratio_reg15_vs_ring12=dict(cz_error=s_cz, readout_error=s_ro, ring12=det12, reg15=det15)),
        held_out_run1={tag: dict(checks=heldout[tag]["checks"], verdict=heldout[tag]["verdict"]) for tag in heldout},
        falsification=falsification, config_level=config_rows, circuit_level=circuit_rows)
    path = os.path.join(OUT, "predictions.json")
    save_json(path, out)
    sha = sha256_file(path)
    write_md(out, sha)
    print("predictions:", path)
    print("sha256:", sha)
    return out, sha


# ---- Hungarian summary ----
CFG_HU = {"cp_seq": "KM", "pen": "büntetőtagos", "w_only": "csak W", "gamma0_cp_seq": "γ = 0", "wrong_cp_seq": "fordított előjel",
          "spam_zeros": "SPAM |0…0⟩", "spam_ones": "SPAM |1…1⟩", "spam_onehot0": "SPAM egy-forró (0)", "spam_onehot1": "SPAM egy-forró (1)",
          "spam_onehot2": "SPAM egy-forró (2)", "w_delay_r3": "W + várakozás (r = 3 hossz)", "w_delay_r4": "W + várakozás (r = 4 hossz)"}


def _hu(x, d=1):
    return ("%.*f" % (d, x)).replace(".", ",")


def _cell(c, d=1):
    if c is None:
        return "–"
    return f"{_hu(100 * c['pred'], d)} [{_hu(100 * c['lo'], d)}; {_hu(100 * c['hi'], d)}]"


def _row_label(r):
    lab = CFG_HU.get(r["config"], r["config"])
    return lab + (f" r = {r['r']}" if r["kind"] == "qaoa" and r["config"] not in ("w_only",) else "")


def write_md(pred, sha):
    L = []
    A = L.append
    par = pred["models"]["parameters"]
    A("# Jóslatok a második hardveres futásra (ibm_kingston)")
    A("")
    A(f"- **Készült:** {pred['created_local']} (UTC: {pred['created_utc']}), a második futás **előtt**. Semmi nem lett beküldve.")
    A(f"- **`predictions.json` SHA-256:** `{sha}`")
    A(f"- **`d2d_noise_model.py` SHA-256:** `{pred['noise_model_sha256']}` (az illesztési protokoll kódja; a futás után ugyanez fut le újra)")
    A(f"- **`hw/package_meta.json` SHA-256:** `{pred['package']['package_meta_sha256']}`")
    A("- A fájl időbélyege önmagában nem bizonyíték. Ha számít, hogy a jóslat tényleg a futás előtt készült, a fenti hash-t a "
      "beküldés előtt érdemes elküldeni valakinek vagy commitolni.")
    A("- Ellenőrzés a futás után: `python results_hw2/compare_hw2.py` (a hash-t is ellenőrzi).")
    A("")
    A("## A modellek")
    A("")
    A("N az áramkör CZ-kapuinak száma, „érvényes” az a minta, amelyben minden regiszter egy-forró.")
    A("")
    A("- **M1, kétrátás modell** (az `exp4_leak_model.py` modellje, változatlanul): érvényes = A·exp(−e_szivárgás·N); "
      "P(opt | érvényes) = f·P_ideális + (1−f)·P_egyenletes, f = exp(−e_belső·N). Három szám.")
    A("- **M2, változat** (itt került be, mert az M1 az első futás kihagyott adatainak egy részén elbukik, lásd lent): a szivárgás két rátára "
      "bontva (e_nc: a W-előkészítés és a keverő CZ-kapui, e_c: a költségréteg és az útválasztás CZ-kapui), és a „belső” hiba nem "
      "egyenletes szétkenés, hanem regiszterenként független újrasorsolás q = 1 − exp(−e_lok·N/p) valószínűséggel. Négy szám.")
    A("- **Büntetőtagos QAOA:** nincs egy-forró védelem, a szivárgási kép nem érvényes rá. Két empirikus ráta egyetlen pontra (r = 6) "
      "illesztve; **minden büntetőtagos jóslat modellen kívüli**.")
    A("- **Aer:** zajszimuláció az első futás jobjához mentett kalibrációból (a bejegyzések nagy része 2026-11-12-i). Az első futáson "
      "a rés felét zárta, és **felülbecsülte** az érvényes arányt; DD-re és twirlingre nincs érdemi jóslata.")
    A("")
    A("**Illesztési protokoll** (DD nélkül és DD-vel külön, mindkettő az első futás saját jobjából):")
    A("")
    A("| Modell | Amire illesztve | Kihagyva (ellenőrzésre) |")
    A("|---|---|---|")
    A("| M1 | csak W, KM r = 3 érvényes aránya → A, e_szivárgás; KM r = 3 utószűrt P(opt) → e_belső | KM r = 4, γ = 0, fordított előjel |")
    A("| M2 | csak W, γ = 0, KM r = 3 érvényes aránya → A, e_nc, e_c; KM r = 3 utószűrt P(opt) → e_lok | KM r = 4, fordított előjel; γ = 0 utószűrt |")
    A("| Büntetőtagos | büntetőtagos r = 6 (érvényes és nyers P(opt)) | nincs mit kihagyni |")
    A("")
    A("Illesztett paraméterek (95%-os bootstrap intervallum: 5 példány visszatevéses újramintázása + mintavételi zaj):")
    A("")
    A("| Paraméter | DD nélkül | DD-vel (XpXm) |")
    A("|---|---|---|")
    names = [("M1", "A", "M1: A", 1, 3), ("M1", "e_leak", "M1: e_szivárgás, %/CZ", 100, 3), ("M1", "e_in", "M1: e_belső, %/CZ", 100, 3),
             ("M2", "A", "M2: A", 1, 3), ("M2", "e_nc", "M2: e_nc, %/CZ", 100, 3), ("M2", "e_c", "M2: e_c, %/CZ", 100, 3),
             ("M2", "e_loc", "M2: e_lok, %/CZ", 100, 3), ("PEN", "e_v", "büntetőtagos: e_érvényes, %/CZ", 100, 3),
             ("PEN", "e_o", "büntetőtagos: e_opt, %/CZ", 100, 3)]
    for m, k, lab, sc, d in names:
        cells = []
        for tag in ("dd_off", "dd_on"):
            s = par[tag][m][k]
            cells.append(f"{_hu(sc * s['value'], d)} [{_hu(sc * s['lo'], d)}; {_hu(sc * s['hi'], d)}]")
        A(f"| {lab} | {cells[0]} | {cells[1]} |")
    A("")
    A("## Hogyan teljesítettek a modellek az első futás kihagyott adatain")
    A("")
    A("Mért érték / jóslat [95%-os intervallum], %-ban; **KINT** = a mért érték az intervallumon kívül van.")
    A("")
    for tag, lab in (("dd_off", "DD nélkül"), ("dd_on", "DD-vel")):
        A(f"**{lab}:**")
        A("")
        A("| Modell | Konfiguráció | Szerep | Érvényes | P(opt) utószűrve |")
        A("|---|---|---|---|---|")
        for r in pred["held_out_run1"][tag]["checks"]:
            if r["role"].startswith("fitted") and "held-out" not in r["role"]:
                continue
            cells = []
            for q, d in (("valid", 1), ("post", 2)):
                c = r[q]
                fitted_valid = r["model"] == "M2" and r["config"] == "gamma0_cp_seq" and q == "valid"
                cells.append(f"{_hu(100 * c['measured'], d)} / {_hu(100 * c['pred'], d)} [{_hu(100 * c['lo'], d)}; {_hu(100 * c['hi'], d)}]"
                             + (" (illesztett)" if fitted_valid else "" if c["inside"] else " **KINT**"))
            role = {"held-out": "kihagyott", "fitted (valid) / held-out (post)": "érvényes: illesztett, utószűrt: kihagyott",
                    "out-of-model extrapolation": "modellen kívül"}.get(r["role"], r["role"])
            A(f"| {'büntetőtagos' if r['model'] == 'PEN' else r['model']} | {CFG_HU.get(r['config'], r['config'])} r = {r['r']} | {role} | {cells[0]} | {cells[1]} |")
        A("")
        for m in ("M1", "M2"):
            v = pred["held_out_run1"][tag]["verdict"][m]
            A(f"- {m}: a kihagyott (konfiguráció, mennyiség) párok közül kint van {v['n_outside']}, összesen {v['n_compared']} pár.")
        A("")
    def out_list(tag, m):
        v = pred["held_out_run1"][tag]["verdict"][m]
        names = ", ".join(f"{CFG_HU.get(c, c)} r = {r} ({'érvényes' if q == 'valid' else 'utószűrt'})" for c, r, q in v["outside"])
        return f"{v['n_outside']} / {v['n_compared']}" + (f" ({names})" if names else "")
    A("**Amit ez mutat:**")
    A("- **A KM r = 4-et mindkét modell eltalálja,** érvényes arányban és utószűrt P(opt)-ban is, mindkét jobban.")
    A(f"- **Az M1 a lent rögzített szabály szerint már az első futáson megbukik** ({MAX_OUTSIDE}-nél több kihagyott pár van kint). "
      f"DD nélkül: {out_list('dd_off', 'M1')}; DD-vel: {out_list('dd_on', 'M1')}. A γ = 0 kontroll érvényes arányát felülbecsüli, a "
      "fordított előjelű áramkör utószűrt P(opt)-jára pedig túl nagy értéket ad: az érvényes altéren belüli hiba nem egyenletes "
      "szétkenés. A KM-rámpa áramköreire (r = 3, 4) viszont jól működik.")
    A(f"- **Az M2-nél egy-egy pár van kint.** DD nélkül: {out_list('dd_off', 'M2')}; DD-vel: {out_list('dd_on', 'M2')}. A γ = 0 "
      "érvényes arányát az M2 illesztésre használja, így ott nincs próbája.")
    A("- **Az M2-t az első futás adatainak ismeretében írtam fel,** ezért az első futáson mért egyezése nem független megerősítés. "
      "Az igazi próbája a második futás.")
    A("- **A γ = 0 utószűrt P(opt)-ja mindkét modellnél a jóslat fölött van** (kb. 2,0% a jósolt 1,7% helyett); ezt egyik modell sem "
      "magyarázza.")
    A("")
    A("## Jóslatok a csomag áramköreire")
    A("")
    A("Minden cella: jóslat [95%-os intervallum], %-ban, a konfiguráció példányaira átlagolva. Az intervallum a paraméterek "
      "bizonytalanságát és az új mérés mintavételi zaját tartalmazza, a napok közti kalibrációs driftet **nem**. Az Aer-oszlop "
      "intervalluma csak mintavételi zaj. Az áramkörönkénti jóslatok a `predictions.json` `circuit_level` listájában vannak.")
    A("")
    for arm in [a for a in dict.fromkeys(r["arm"] for r in pred["config_level"])]:
        rows = [r for r in pred["config_level"] if r["arm"] == arm]
        o = rows[0]["options"]
        dd = f"DD {o['dd_sequence']}" if o["dd"] else "DD nélkül"
        A(f"### {arm} ({rows[0]['n_qubits']} qubit, {dd}, twirling {'be' if o['twirling'] else 'ki'}, {rows[0]['shots']} minta)")
        A("")
        if rows[0].get("note"):
            note = {"J2_notwirl": "A modellekben nincs twirling-tag: a számok megegyeznek a twirlinges karéval. Az eltérés itt nem a modell hibája.",
                    "J2_xy4": "XY4-gyel nincs első futásbeli adat és Aer-megfelelő sem: **nincs jóslat**.",
                    "J2_xpxm": "Az első futás DD-s (XpXm) jobjára illesztett paraméterekkel.",
                    "J3_q15": "**Extrapoláció** méretben és másik régióra: A → A^(15/12), a CZ-nkénti ráták az első futás gyűrűjéé. "
                              "A „kal.” sorok a rátákat a két régió kalibrációs hányadosával skálázzák."}[arm]
            A(note)
            A("")
        if arm == "J2_xy4":
            continue
        if arm in ("J2_A2", "J2_notwirl"):
            A("A számok megegyeznek a J2_A1 kar táblázatával (ugyanazok az áramkörök, ugyanaz az illesztés).")
            A("")
            continue
        A("| Konfiguráció | CZ | Modell | Érvényes | P(opt) nyers | P(opt) utószűrve | Státusz |")
        A("|---|---|---|---|---|---|---|")
        for r in rows:
            if r["config"] in ("spam_zeros", "spam_ones"):
                continue
            first = True
            for key, lab in (("LEAK_M1", "M1"), ("LEAK_M2", "M2"), ("LEAK_M1_calscaled", "M1 kal."), ("LEAK_M2_calscaled", "M2 kal."),
                             ("PEN", "bünt."), ("T1_ONLY", "csak T1"), ("LEAK_M1_M2_no_time_dependence", "M1 = M2"), ("AER", "Aer")):
                m = r["models"].get(key)
                if m is None:
                    continue
                st = m.get("status", "")
                st_hu = ("illesztett konfiguráció ismétlése" if st.startswith("replication") else "kihagyott" if st.startswith("held-out")
                         else "extrapoláció" if st.startswith("extrapolation") else "modellen kívül" if st.startswith("out-of-model")
                         else "második modell" if st.startswith("second") else "CZ-szám alapú modell: nincs változás")
                A(f"| {_row_label(r) if first else ''} | {_hu(r['cz'], 0) if first else ''} | {lab} | {_cell(m.get('valid'))} | "
                  f"{_cell(m.get('raw'), 2)} | {_cell(m.get('post'), 2)} | {st_hu} |")
                first = False
        A("")
    f = pred["falsification"]
    A("## Mi cáfolná a modellt")
    A("")
    A("Két, előre rögzített próba. Mindkettő a **J1** (12 qubit, DD nélkül) kihagyott konfigurációit nézi: KM r = 1, 2, 4, 6, "
      "fordított előjel r = 3, γ = 0; mennyiségek: érvényes arány és utószűrt P(opt). Ez M1-nél 12 pár, M2-nél 11 (ott a γ = 0 "
      "érvényes aránya illesztett).")
    A("")
    A(f"1. **S, szerkezeti próba (ez a fő).** A fenti protokoll változatlanul lefut a második futás saját J1 adatain (illesztés: csak "
      f"W, KM r = 3, M2-nél γ = 0 is), és ebből jósol a kihagyott konfigurációkra. **A modell megbukott, ha {f['S_structure']['max_outside']}-nél "
      "több pár esik a 95%-os intervallumán kívülre.** (12 független 95%-os intervallumnál 3 vagy több véletlen tévedés esélye kb. 2%.)")
    A(f"2. **D, napok közti próba.** Ugyanezek a párok az ebben a fájlban leírt, első futásból származó számokkal. Ha itt "
      f"{f['S_structure']['max_outside']}-nél több pár van kint, de az S próba átmegy, akkor a **paraméterek** változtak a két kalibrációs "
      "nap között, a modell alakja megmaradt. Ha mindkettő elbukik, a modell megbukott.")
    A("")
    A("**Várakozás:** az M1 ezt a szabályt már az első futás kihagyott adatain sem teljesíti (lásd fent), ezért a második futáson is "
      "bukás várható tőle, a γ = 0 és a fordított előjelű áramkör miatt. Az érdemi kérdés az, hogy az M2 átmegy-e, és hogy a "
      "KM-rámpa új mélységein (r = 1, 2, 6) a két modell közös jóslata tartja-e magát.")
    cov = pred["falsification"].get("false_alarm_simulation")
    if cov:
        A("")
        A(f"**A szabály téves riasztási aránya:** szintetikus adatokon, ahol a modell igaz ({cov['M1']['n_sets']} adatkészlet modellenként, "
          f"2048 minta), a szabály az esetek {_hu(100 * cov['M1']['false_alarm_rate'], 1)}%-ában (M1), illetve "
          f"{_hu(100 * cov['M2']['false_alarm_rate'], 1)}%-ában (M2) jelzett tévesen bukást.")
    A("")
    A("**Ahol M1 és M2 mást jósol** (ezek döntenek a kettő között):")
    j1 = {(r["config"], r["r"]): r for r in pred["config_level"] if r["arm"] == "J1_main12"}

    def two(cfg, r, q, d=1):
        m = j1[(cfg, r)]["models"]
        return f"M1 {_cell(m['LEAK_M1'][q], d)}%, M2 {_cell(m['LEAK_M2'][q], d)}%"
    A(f"- **SPAM egy-forró szorzatállapotok** (N = 0), érvényes arány: {two('spam_onehot0', 0, 'valid')}.")
    A(f"- **γ = 0**, érvényes arány: {two('gamma0_cp_seq', 1, 'valid')}.")
    A(f"- **Fordított előjel r = 3**, utószűrt P(opt): {two('wrong_cp_seq', 3, 'post', 2)}.")
    wd = j1[("w_delay_r3", 0)]["models"]
    A(f"- **W + várakozás** (r = 3 hosszúságig): M1 és M2 szerint nincs változás a „csak W”-hez képest "
      f"({_cell(wd['LEAK_M1_M2_no_time_dependence']['valid'])}%); a kalibráció T1-értékeiből számolva {_cell(wd['T1_ONLY']['valid'])}%"
      + (f", az Aer szerint {_cell(wd['AER']['valid'])}%" if "AER" in wd else "")
      + ". Ha a mért érték a T1-es becslés közelében van, a szivárgás egy részét az idő hajtja, nem a CZ-szám, és mindkét modell "
        "hiányos.")
    A("")
    A("**Ami nem számít bele a próbába:** a büntetőtagos QAOA (modellen kívüli), a 15 qubites kar (extrapoláció méretben és másik "
      "régióra), a J2 karok (a DD és a twirling nincs a modellben), a SPAM- és a W + várakozás áramkörök.")
    A("")
    A("## Korlátok")
    A("")
    A("- **Egyetlen futásra illesztve, 5 példányon.** A bootstrap 5 példányból durva.")
    A("- **A drift nincs az intervallumokban.** Ezért van külön S és D próba.")
    A("- **A CZ-számok a FakeKingston-fordításból jönnek.** A rögzített gyűrűn az első futásban a valódi gépen ugyanezek adódtak "
      "(393 / 522 / 682); a 15 qubites régióban a valódi fordítás eltérhet.")
    A("- **A 15 qubites kar másik régión fut,** mint amire a rátákat illesztettem.")
    A("- **Az M2-t az első futás adatainak ismeretében választottam.**")
    with open(os.path.join(OUT, "predictions.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


# ----------------------------------------------------------------------------
# --selftest
# ----------------------------------------------------------------------------
def selftest():
    meta = load_package_meta()
    ideal = Ideal(meta)
    rng = np.random.default_rng(3)
    # 1. local scrambling: limits and a brute-force check
    name = next(n for n, c in meta["circuits"].items() if c["config"] == "cp_seq" and c["r"] == 3 and c["p"] == 4)
    pr, is_opt, p = ideal.dist(name)
    assert abs(local_popt(pr, is_opt, p, 0.0) - pr[is_opt].sum()) < 1e-12
    assert abs(local_popt(pr, is_opt, p, 1.0) - is_opt.mean()) < 1e-12
    q = 0.3
    t = pr.reshape((3,) * p)
    brute = np.zeros_like(t)
    for mask in range(1 << p):
        S = [k for k in range(p) if (mask >> k) & 1]
        w = q ** len(S) * (1 - q) ** (p - len(S))
        m = t.sum(axis=tuple(S), keepdims=True) / 3 ** len(S) if S else t
        brute += w * np.broadcast_to(m, t.shape)
    assert abs(local_popt(pr, is_opt, p, q) - brute.reshape(-1)[is_opt].sum()) < 1e-12
    assert abs(np.polyval(ideal.local_poly(name), q) - local_popt(pr, is_opt, p, q)) < 1e-10
    print("selftest 1 OK: local scrambling: q=0 -> ideal, q=1 -> uniform, q=0.3 == brute-force sum over register subsets; polynomial cache exact")
    # 2. synthetic data from each model with known parameters -> the fit recovers them, held-out checks pass
    truth = dict(M1=dict(A=0.8, e_leak=0.003, e_in=0.0011), M2=dict(A=0.86, e_nc=0.0045, e_c=0.0021, e_loc=0.0017),
                 PEN=dict(e_v=0.0024, e_o=0.0031))
    j1 = next(a for a in meta["jobs"] if a["arm"] == "J1_main12")
    for model, th in truth.items():
        for shots, tol in ((10 ** 9, 2e-3), (2048, None)):
            rows = []
            for nme in j1["circuits"]:
                c = meta["circuits"][nme]
                if c["kind"] != "qaoa":
                    continue
                d = describe(meta, nme)
                pr_ = (PREDICT[model](th, d, ideal) or PREDICT["PEN" if d["family"] == "pen" else "M1"](truth["PEN" if d["family"] == "pen" else "M1"], d, ideal))
                nv = rng.binomial(shots, pr_[0])
                rows.append(dict(name=nme, config=c["config"], r=c["r"], seed=c["seed"], cz=d["cz"], shots=shots, n_valid=nv,
                                 n_opt=rng.binomial(nv, pr_[1])))
            obs = build_obs(meta, rows)
            fit = FIT[model][0](obs, ideal)
            if tol is not None:
                for k, v in th.items():
                    assert abs(fit[k] - v) < tol * max(abs(v), 1e-3) + 1e-6, (model, k, fit[k], v)
            else:
                res = fit_and_check(meta, rows, ideal, n_boot=300, models=(model,))
                if model != "PEN":
                    v = held_out_verdict(res["checks"], model)
                    assert v["n_compared"] == (12 if model == "M1" else 11) and not v["falsified"], (model, v)
                    for k, val in th.items():
                        s = res["params"][model]["summary"][k]
                        assert s["lo"] - 3 * s["sd"] <= val <= s["hi"] + 3 * s["sd"], (model, k, val, s)
    print("selftest 2 OK: synthetic data generated from M1 / M2 / PEN with known parameters: the fit recovers them (1e9 shots), and "
          "at 2048 shots the held-out criterion is not triggered (M1: 12 pairs, M2: 11 pairs)")
    # 3. a wrong model IS caught: data from M2, judged with M1 (fixed seed; under the true model the criterion still
    #    fires in about 1-2% of synthetic data sets, see --coverage)
    rng = np.random.default_rng(31)
    rows = []
    for nme in j1["circuits"]:
        c = meta["circuits"][nme]
        if c["kind"] != "qaoa" or c["config"] == "pen":
            continue
        d = describe(meta, nme)
        v, po = predict_M2(dict(A=0.86, e_nc=0.0060, e_c=0.0018, e_loc=0.0019), d, ideal)
        nv = rng.binomial(2048, v)
        rows.append(dict(name=nme, config=c["config"], r=c["r"], seed=c["seed"], cz=d["cz"], shots=2048, n_valid=nv, n_opt=rng.binomial(nv, po)))
    res = fit_and_check(meta, rows, ideal, n_boot=300, models=("M1", "M2"))
    v1, v2 = held_out_verdict(res["checks"], "M1"), held_out_verdict(res["checks"], "M2")
    assert v1["n_outside"] >= 2 and ("gamma0_cp_seq", 1, "valid") in v1["outside"] and not v2["falsified"], (v1, v2)
    print(f"selftest 3 OK: data generated from M2 and judged with M1: {v1['n_outside']} held-out pairs outside (gamma=0 valid among them); "
          f"judged with M2: {v2['n_outside']} outside")
    # 4. run-1 numbers of exp4 reproduced (pooled over the two jobs: A = 0.801, e_leak = 0.295 %/CZ, e_in = 0.113 %/CZ)
    r1 = run1_rows()
    pooled = build_obs(meta, r1["dd_off"] + r1["dd_on"])
    f = fit_M1(pooled, ideal)
    assert abs(f["A"] - 0.801) < 2e-3 and abs(100 * f["e_leak"] - 0.295) < 2e-3 and abs(100 * f["e_in"] - 0.113) < 3e-3, f
    print(f"selftest 4 OK: M1 on the pooled run-1 data reproduces exp4_leak_model: A = {f['A']:.3f}, e_leak = {100 * f['e_leak']:.3f} %/CZ, "
          f"e_in = {100 * f['e_in']:.3f} %/CZ")
    print("ALL SELF-TESTS PASSED")


def do_coverage(n_sets=150, n_boot=400, seed=5):
    """False-alarm rate of the falsification rule: synthetic J1 data sets generated FROM each model (run-1 DD-off
    parameters, 2048 shots), judged with the same model through the frozen protocol. -> results_hw2/coverage.json"""
    import collections
    meta = load_package_meta()
    ideal = Ideal(meta)
    rng = np.random.default_rng(seed)
    obs1 = build_obs(meta, run1_rows()["dd_off"])
    j1 = next(a for a in meta["jobs"] if a["arm"] == "J1_main12")
    out = {}
    for model in ("M1", "M2"):
        th = FIT[model][0](obs1, ideal)
        dist, per = collections.Counter(), collections.Counter()
        for _ in range(n_sets):
            rows = []
            for nme in j1["circuits"]:
                c = meta["circuits"][nme]
                if c["kind"] != "qaoa" or c["config"] == "pen":
                    continue
                d = describe(meta, nme)
                v, po = PREDICT[model](th, d, ideal)
                nv = rng.binomial(2048, v)
                rows.append(dict(name=nme, config=c["config"], r=c["r"], seed=c["seed"], cz=d["cz"], shots=2048, n_valid=nv, n_opt=rng.binomial(nv, po)))
            vd = held_out_verdict(fit_and_check(meta, rows, ideal, n_boot, models=(model,))["checks"], model)
            dist[vd["n_outside"]] += 1
            for o in vd["outside"]:
                per["|".join(map(str, o))] += 1
        out[model] = dict(n_sets=n_sets, n_boot=n_boot, n_outside_distribution={str(k): v for k, v in sorted(dist.items())},
                          false_alarm_rate=sum(v for k, v in dist.items() if k > MAX_OUTSIDE) / n_sets,
                          per_pair_miss_rate={k: v / n_sets for k, v in sorted(per.items())})
        print(model, out[model]["n_outside_distribution"], "false-alarm rate", out[model]["false_alarm_rate"], flush=True)
    save_json(os.path.join(OUT, "coverage.json"), out)
    return out


def main():
    for _st in (sys.stdout, sys.stderr):
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--fit", action="store_true")
    ap.add_argument("--aer", action="store_true")
    ap.add_argument("--aer-only", default=None, help="comma-separated Aer labels (J1_main12, J2_xpxm, J3_q15)")
    ap.add_argument("--aer-shots15", type=int, default=2048, help="trajectories per 15-qubit circuit")
    ap.add_argument("--predict", action="store_true")
    ap.add_argument("--coverage", action="store_true", help="false-alarm rate of the falsification rule on synthetic data")
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args()
    warnings.simplefilter("ignore")
    set_low_priority()
    if args.selftest:
        selftest()
    if args.fit:
        do_fit(args.n_boot)
    if args.aer:
        do_aer(shots15=args.aer_shots15, only=args.aer_only.split(",") if args.aer_only else None)
    if args.predict:
        do_predict(args.n_boot)
    if args.coverage:
        do_coverage()
    if not (args.selftest or args.fit or args.aer or args.predict or args.coverage):
        ap.print_help()


if __name__ == "__main__":
    main()
