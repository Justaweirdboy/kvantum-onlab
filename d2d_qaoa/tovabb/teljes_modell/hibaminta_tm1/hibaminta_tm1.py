#!/usr/bin/env python
"""hibaminta_tm1.py: post-hoc DESCRIPTIVE error-pattern analysis of the 14th Kingston run (tm1): KM (c_r4) vs penalty (d_r4), hardware vs M1 vs ideal.

No QPU time, no IBM call, no credentials. Reads the package read-only (csomag_tm1/), writes only hibaminta_tm1.json next to this file
(plus a throw-away cache of the ideal distributions in the system temp dir). Single process, single thread.

Usage: python -B hibaminta_tm1.py [--nboot 300] [--cache PATH]

Convention (manifest clbit_convention / decoders / eval_tm1.py): count-key character j from the right = clbit j; users = clbits 0..3,
pair k = clbits (4+2k, 5+2k) with code (a,b)=(bit 4+2k, bit 5+2k): (1,0)->channel 0, (0,1)->channel 1, (0,0)->refusal(2), (1,1)->invalid.
"""
import argparse
import json
import math
import os
import sys
import tempfile

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "AER_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402
from scipy import stats as sps  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.abspath(os.path.join(HERE, ".."))
PKG = os.path.join(TM, "csomag_tm1")
COUNTS = os.path.join(PKG, "runs", "fetch_dc6nopeq4uuc73abt9b0", "counts_tm1.json")
sys.path.insert(0, TM)
import tm_core as C  # noqa: E402

ARMS = ["c_r4", "d_r4"]
NQ, NS = 12, 4096
NU, NP = 4, 4
SEED = 20261130
Q_EDGES = [1e-9, 0.05, 0.10, 0.20, 0.35, 0.50, 1.0 + 1e-9]            # q = (c-opt)/(worst-opt); bin 0 = optimal
Q_LABELS = ["optimum", "q<=0,05", "0,05<q<=0,10", "0,10<q<=0,20", "0,20<q<=0,35", "0,35<q<=0,50", "q>0,50", "érvénytelen"]


# ----------------------------------------------------------------------------- loading
def load_all():
    man = json.load(open(os.path.join(PKG, "circuits_manifest_tm1.json"), encoding="utf-8"))
    pred = json.load(open(os.path.join(PKG, "predictions_tm1.json"), encoding="utf-8"))
    inst = json.load(open(os.path.join(PKG, "instances_tm1.json"), encoding="utf-8"))
    cj = json.load(open(COUNTS, encoding="utf-8"))
    dz = np.load(os.path.join(PKG, "distributions_tm1.npz"))
    return man, pred, inst, cj, dz


def counts_vec(counts):
    v = np.zeros(NS)
    for k, c in counts.items():
        v[int(k.replace(" ", ""), 2)] += c
    return v


def ideal_dist(name, man_c):
    """statevector of the ISA circuit restricted to its 12 active qubits; probabilities re-indexed to the clbit order."""
    from qiskit import QuantumCircuit, qpy
    from qiskit.quantum_info import Statevector
    with open(os.path.join(PKG, man_c["qpy_file"]), "rb") as f:
        c = qpy.load(f)[0]
    meas, used = {}, set()
    for ins in c.data:
        n = ins.operation.name
        qs = [c.find_bit(q).index for q in ins.qubits]
        if n == "measure":
            meas[c.find_bit(ins.clbits[0]).index] = qs[0]
        elif n not in ("delay", "barrier"):
            used.update(qs)
    phys = sorted(used)
    assert phys == sorted(meas.values()) and len(phys) == NQ, name
    assert [meas[j] for j in range(NQ)] == man_c["measured_physical_qubits"], name
    mp = {q: i for i, q in enumerate(phys)}
    qc = QuantumCircuit(NQ)
    for ins in c.data:
        if ins.operation.name in ("delay", "barrier", "measure"):
            continue
        qc.append(ins.operation, [mp[c.find_bit(q).index] for q in ins.qubits])
    p = Statevector(qc).probabilities()
    cq = [mp[meas[j]] for j in range(NQ)]
    T = p.reshape((2,) * NQ).transpose([NQ - 1 - cq[NQ - 1 - o] for o in range(NQ)]).reshape(-1)
    return T / T.sum()


def get_ideal(man, cache):
    names = [c["name"] for c in man["circuits"] if c["arm"] in ARMS]
    if os.path.exists(cache):
        z = np.load(cache)
        if set(z.files) == set(names):
            return {n: z[n] for n in names}
    cm = {c["name"]: c for c in man["circuits"]}
    out = {}
    for i, n in enumerate(names):
        out[n] = ideal_dist(n, cm[n])
        if i % 20 == 0:
            print(f"ideal statevector {i}/{len(names)}", flush=True)
    np.savez(cache, **out)
    return out


# ----------------------------------------------------------------------------- decoding tables
def make_table(pool_entry, opt_idx):
    """per-instance tables over the 4096 clbit strings"""
    inst = C.inst_from_json(pool_entry)
    idx = np.arange(NS)
    code2v = np.array([2, 0, 1, -1])
    sym = np.zeros((NS, NU + NP), dtype=np.int64)
    for i in range(NU):
        sym[:, i] = (idx >> i) & 1
    for k in range(NP):
        sym[:, NU + k] = code2v[(idx >> (NU + 2 * k)) & 3]
    valid = (sym[:, NU:] >= 0).all(1)
    cost = np.full(NS, np.nan)
    cost[valid] = C.all_costs_full(inst, sym[valid])
    ex = pool_entry["exact"]
    opt, worst = ex["opt"], ex["worst"]
    assert abs(np.nanmin(cost) - opt) < 1e-9 and abs(np.nanmax(cost) - worst) < 1e-9
    opts = np.where(valid & (np.abs(cost - opt) < 1e-9))[0]
    assert sorted(opts.tolist()) == sorted(opt_idx), (opts, opt_idx)
    # distance to nearest optimum (invalid pair code counts as a mismatch at that device)
    mism = np.stack([(sym != sym[o][None, :]) for o in opts], 0)            # (nopt, NS, 8)
    dall = mism.sum(2)
    best = dall.argmin(0)
    d = dall.min(0)
    mm = mism[best, np.arange(NS)]
    d_users, d_pairs = mm[:, :NU].sum(1), mm[:, NU:].sum(1)
    q = np.where(valid, (cost - opt) / (worst - opt), np.nan)
    qbin = np.full(NS, 7)
    for s in np.where(valid)[0]:
        qbin[s] = int(np.searchsorted(Q_EDGES, q[s], side="left"))
    qbin = np.minimum(qbin, 7)
    qbin[valid] = np.minimum(qbin[valid], 6)
    r = np.where(valid, opt / cost, np.nan)
    return dict(valid=valid, d=d, d_users=d_users, d_pairs=d_pairs, q=q, r=r, qbin=qbin, optmask=np.isin(idx, opts), opts=opts, sym=sym,
                Dm=np.eye(9)[d], Qm=np.eye(8)[qbin], rand_q=float(np.nanmean(q)), n_feas=int(valid.sum()))


BITS = ((np.arange(NS)[:, None] >> np.arange(NQ)[None, :]) & 1).astype(float)          # (4096, 12): bit j of each state
PCODE = [((np.arange(NS) >> (NU + 2 * k)) & 3) for k in range(NP)]
PMAT = [np.eye(4)[PCODE[k]] for k in range(NP)]                                         # (4096,4) one-hot of the pair register
UNIF = np.full(NS, 1 / NS)


def stats(P, TB):
    """P: (N, 4096) distributions; TB: list of N tables. Returns per-instance statistics."""
    N = len(P)
    o = dict(p_opt=np.zeros(N), valid=np.zeros(N), inv_pair=np.zeros((N, NP)), d_hist=np.zeros((N, 9)), q_hist=np.zeros((N, 8)),
             mean_d=np.zeros(N), mean_du=np.zeros(N), mean_dp=np.zeros(N), mean_q=np.zeros(N), mean_r=np.zeros(N), p1=np.zeros((N, NQ)),
             pmarg=np.zeros((N, NP, 4)))
    for i in range(N):
        p, t = P[i], TB[i]
        o["p_opt"][i] = p[t["optmask"]].sum()
        v = p[t["valid"]].sum()
        o["valid"][i] = v
        o["d_hist"][i] = p @ t["Dm"]
        o["q_hist"][i] = p @ t["Qm"]
        o["mean_d"][i] = p @ t["d"]
        o["mean_du"][i] = p @ t["d_users"]
        o["mean_dp"][i] = p @ t["d_pairs"]
        o["mean_q"][i] = np.nansum(p * np.nan_to_num(t["q"])) / v if v > 0 else np.nan
        o["mean_r"][i] = np.nansum(p * np.nan_to_num(t["r"])) / v if v > 0 else np.nan
        o["p1"][i] = p @ BITS
        for k in range(NP):
            o["pmarg"][i, k] = p @ PMAT[k]
            o["inv_pair"][i, k] = o["pmarg"][i, k, 3]
    return o


def dev(Ph, Pr, TB):
    """deviation measures between two sets of distributions (per instance)"""
    N = len(Ph)
    sh, sr = stats(Ph, TB), stats(Pr, TB)
    return dict(tvd_full=0.5 * np.abs(Ph - Pr).sum(1),
                tvd_reg=0.5 * np.abs(sh["pmarg"] - sr["pmarg"]).sum(2),                      # (N,4) pair registers
                tvd_bit=np.abs(sh["p1"] - sr["p1"]),                                         # (N,12) 1-bit marginals
                tvd_dhist=0.5 * np.abs(sh["d_hist"] - sr["d_hist"]).sum(1),
                dp1=sh["p1"] - sr["p1"],
                bias_loss=np.abs(sr["p1"] - 0.5) - np.abs(sh["p1"] - 0.5),
                inv_excess=sh["inv_pair"] - sr["inv_pair"])


# ----------------------------------------------------------------------------- helpers
def ms(x, axis=0):
    x = np.asarray(x, float)
    n = x.shape[axis]
    return dict(mean=np.mean(x, axis), se=np.std(x, axis, ddof=1) / math.sqrt(n))


def paired(a, b):
    d = np.asarray(a, float) - np.asarray(b, float)
    n = len(d)
    m, sd = float(d.mean()), float(d.std(ddof=1))
    se = sd / math.sqrt(n)
    tc = float(sps.t.ppf(0.975, n - 1))
    t = m / se if se > 0 else float("nan")
    return dict(mean=m, se=se, ci95=[m - tc * se, m + tc * se], t=t, p=float(2 * sps.t.sf(abs(t), n - 1)) if se > 0 else float("nan"), n=n)


def L(x):
    return np.asarray(x).tolist()


# ----------------------------------------------------------------------------- mixture fits
def sparse_pub(counts_v, comps):
    idx = np.nonzero(counts_v)[0]
    return dict(n=counts_v[idx], F=np.stack([c[idx] for c in comps], 0))


def ll_w(w, n, m_at, u_at):
    return float((n * np.log(np.clip(w * m_at + (1 - w) * u_at, 1e-300, None))).sum())


def fit_w(pubs):
    """2-component: w*ref + (1-w)*uniform; pubs: list of sparse_pub with F rows (ref, uniform). Returns (w, LL)"""
    n = np.concatenate([p["n"] for p in pubs])
    m = np.concatenate([p["F"][0] for p in pubs])
    u = np.concatenate([p["F"][1] for p in pubs])
    # reference density 0 at an observed state forces w<1: handled by the clip
    r = minimize_scalar(lambda w: -ll_w(w, n, m, u), bounds=(0, 1), method="bounded", options=dict(xatol=1e-9))
    w = float(r.x)
    cand = [(ll_w(x, n, m, u), x) for x in (0.0, w, 1.0)]
    best = max(cand)
    return float(best[1]), float(best[0])


def fit_em(pubs, iters=4000, tol=1e-12):
    """3-component EM: pi = (ref, uniform on valid, uniform on invalid); common pi over the given pubs. Returns (pi, LL)"""
    n = np.concatenate([p["n"] for p in pubs])
    F = np.concatenate([p["F"] for p in pubs], 1)
    N = n.sum()
    pi = np.array([0.5, 0.25, 0.25])
    for _ in range(iters):
        mix = np.clip(pi @ F, 1e-300, None)
        new = (pi[:, None] * F / mix * n).sum(1) / N
        if np.abs(new - pi).max() < tol:
            pi = new
            break
        pi = new
    return pi, float((n * np.log(np.clip(pi @ F, 1e-300, None))).sum())


def mix_fits(Hc, Mref, TB, uvalid_dens, label):
    """Hc: (N,4096) counts; Mref: (N,4096) reference model. Returns per-pub w, pooled w (+ bootstrap), 3-comp fits"""
    N = len(Hc)
    pubs2, pubs3 = [], []
    for i in range(N):
        v = TB[i]["valid"]
        u_all = UNIF
        u_v = np.where(v, 1.0 / v.sum(), 0.0)
        u_i = np.where(v, 0.0, 1.0 / (NS - v.sum()))
        pubs2.append(sparse_pub(Hc[i], [Mref[i], u_all]))
        pubs3.append(sparse_pub(Hc[i], [Mref[i], u_v, u_i]))
    w_pub = np.array([fit_w([p])[0] for p in pubs2])
    pi_pub = np.array([fit_em([p], iters=1500)[0] for p in pubs3])
    wp, ll2 = fit_w(pubs2)
    pip, ll3 = fit_em(pubs3)
    ll_ref = sum(float((p["n"] * np.log(np.clip(p["F"][0], 1e-300, None))).sum()) for p in pubs2)
    return dict(w_pub=w_pub, pi_pub=pi_pub, w_pooled=wp, ll2=ll2, pi_pooled=pip, ll3=ll3, ll_ref=ll_ref, pubs2=pubs2, pubs3=pubs3)


# ----------------------------------------------------------------------------- SPAM
def spam_rates(cj, man):
    by = {p["circuit"]: {k: int(v) for k, v in p["counts"].items()} for p in cj["pubs"]}
    phys = {s["name"]: s["measured_physical_qubits"] for s in man["spam"]}
    out = {}
    for nm, want in (("spam12_zeros", "0"), ("spam12_ones", "1")):
        n = sum(by[nm].values())
        fl = np.zeros(NQ)
        for key, c in by[nm].items():
            s = key.replace(" ", "")
            for j in range(NQ):
                if s[len(s) - 1 - j] != want:
                    fl[j] += c
        out[nm] = dict(phys=phys[nm], flips=fl, n=n)
    assert out["spam12_zeros"]["phys"] == out["spam12_ones"]["phys"]
    ph = out["spam12_zeros"]["phys"]
    e0 = {ph[j]: out["spam12_zeros"]["flips"][j] / out["spam12_zeros"]["n"] for j in range(NQ)}
    e1 = {ph[j]: out["spam12_ones"]["flips"][j] / out["spam12_ones"]["n"] for j in range(NQ)}
    return e0, e1, out["spam12_zeros"]["n"], out["spam12_ones"]["n"]


def correct(P, phys, e0, e1):
    """tensor-product inverse of the single-qubit assignment matrices; P: (N,4096); clbit j sits on phys[j]. Returns quasi-probabilities"""
    X = P.reshape((len(P),) + (2,) * NQ).copy()
    for j in range(NQ):
        A = np.array([[1 - e0[phys[j]], e1[phys[j]]], [e0[phys[j]], 1 - e1[phys[j]]]])
        Ai = np.linalg.inv(A)
        ax = 1 + (NQ - 1 - j)
        X = np.moveaxis(np.tensordot(Ai, X, axes=([1], [ax])), 0, ax)
    return X.reshape(len(P), NS)


def clip_norm(Q):
    Q = np.clip(Q, 0, None)
    return Q / Q.sum(1, keepdims=True)


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=300)
    ap.add_argument("--nnull", type=int, default=20)
    ap.add_argument("--cache", default=os.path.join(tempfile.gettempdir(), "hibaminta_tm1_ideal_cache.npz"))
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)
    man, pred, inst, cj, dz = load_all()
    insts = man["instances"]
    N = len(insts)
    pool = {int(e["seed"]): e for e in inst["pool"]}
    cm = {c["name"]: c for c in man["circuits"]}
    cnt = {p["circuit"]: counts_vec({k: int(v) for k, v in p["counts"].items()}) for p in cj["pubs"]}
    ideal = get_ideal(man, a.cache)

    res = dict(meta=dict(n_instances=N, shots=624, seed=SEED, nboot=a.nboot, nnull=a.nnull,
                         note="post-hoc descriptive analysis; one run, one day; no causal claims"))
    D = {}                      # arm -> dict of arrays
    TBs = [make_table(pool[s], cm[f"c_r4__i{s}"]["opt_clbit_indices"]) for s in insts]
    for s in insts:
        assert cm[f"c_r4__i{s}"]["opt_clbit_indices"] == cm[f"d_r4__i{s}"]["opt_clbit_indices"]
    res["meta"]["mean_n_opt"] = float(np.mean([len(t["opts"]) for t in TBs]))
    phys = {}
    for arm in ARMS:
        ph = {tuple(cm[f"{arm}__i{s}"]["measured_physical_qubits"]) for s in insts}
        assert len(ph) == 1
        phys[arm] = list(next(iter(ph)))
        H = np.stack([cnt[f"{arm}__i{s}"] for s in insts])
        assert (H.sum(1) == 624).all()
        M = np.stack([dz[f"{arm}__i{s}"] for s in insts])
        I = np.stack([ideal[f"{arm}__i{s}"] for s in insts])
        assert np.allclose(M.sum(1), 1, atol=1e-6) and np.allclose(I.sum(1), 1, atol=1e-6)
        D[arm] = dict(H=H, P=H / 624.0, M=M / M.sum(1, keepdims=True), I=I)
    # sanity: P(opt) against predictions_tm1.json and the manifest numbers
    chk = {}
    for arm in ARMS:
        d = D[arm]
        sM, sI, sH = stats(d["M"], TBs), stats(d["I"], TBs), stats(d["P"], TBs)
        pm = np.array([pred["per_circuit"][f"{arm}__i{s}"]["M1"]["p_opt_raw"] for s in insts])
        pi_ = np.array([pred["per_circuit"][f"{arm}__i{s}"]["ideal"]["p_opt_raw"] for s in insts])
        pv = np.array([pred["per_circuit"][f"{arm}__i{s}"]["M1"]["valid"] for s in insts])
        chk[arm] = dict(max_abs_M1_popt=float(np.abs(sM["p_opt"] - pm).max()), max_abs_ideal_popt=float(np.abs(sI["p_opt"] - pi_).max()),
                        max_abs_M1_valid=float(np.abs(sM["valid"] - pv).max()), mean_popt_hw=float(sH["p_opt"].mean()),
                        mean_popt_M1=float(sM["p_opt"].mean()), mean_popt_ideal=float(sI["p_opt"].mean()),
                        mean_valid_hw=float(sH["valid"].mean()))
        assert chk[arm]["max_abs_ideal_popt"] < 1e-6 and chk[arm]["max_abs_M1_popt"] < 1e-6, chk[arm]
    res["sanity"] = chk
    print("sanity ok", json.dumps(chk), flush=True)

    # ------------------------------------------------------------------ sources
    SRC = {}
    for arm in ARMS:
        d = D[arm]
        unif = np.tile(UNIF, (N, 1))
        unifv = np.stack([np.where(t["valid"], 1.0 / t["valid"].sum(), 0.0) for t in TBs])
        SRC[arm] = dict(hw=stats(d["P"], TBs), m1=stats(d["M"], TBs), ideal=stats(d["I"], TBs), unif_bits=stats(unif, TBs),
                        unif_feasible=stats(unifv, TBs))
        # shot-noise null: multinomial(624) draws from M1
        nulls = []
        for _ in range(a.nnull):
            S = np.stack([rng.multinomial(624, d["M"][i]) / 624.0 for i in range(N)])
            nulls.append(dev(S, d["M"], TBs))
        d["null"] = {k: np.mean([x[k] for x in nulls], 0) for k in nulls[0]}
        d["dev_m1"] = dev(d["P"], d["M"], TBs)
        d["dev_id"] = dev(d["P"], d["I"], TBs)
        d["dev_m1_id"] = dev(d["M"], d["I"], TBs)

    # ------------------------------------------------------------------ 1. registers
    r1 = {}
    for arm in ARMS:
        s, d = SRC[arm], D[arm]
        pair = {}
        for k in range(NP):
            pair[f"pair{k}"] = dict(
                clbits=[NU + 2 * k, NU + 2 * k + 1], phys=[phys[arm][NU + 2 * k], phys[arm][NU + 2 * k + 1]],
                invalid_rate={x: ms(s[x]["inv_pair"][:, k])["mean"] for x in ("hw", "m1", "ideal")},
                invalid_rate_se_hw=ms(s["hw"]["inv_pair"][:, k])["se"],
                marginal_hw=L(s["hw"]["pmarg"][:, k].mean(0)), marginal_m1=L(s["m1"]["pmarg"][:, k].mean(0)),
                marginal_ideal=L(s["ideal"]["pmarg"][:, k].mean(0)),
                tvd_hw_m1=float(d["dev_m1"]["tvd_reg"][:, k].mean()), tvd_null=float(d["null"]["tvd_reg"][:, k].mean()),
                tvd_excess=float((d["dev_m1"]["tvd_reg"][:, k] - d["null"]["tvd_reg"][:, k]).mean()),
                tvd_excess_se=ms(d["dev_m1"]["tvd_reg"][:, k] - d["null"]["tvd_reg"][:, k])["se"],
                tvd_hw_ideal=float(d["dev_id"]["tvd_reg"][:, k].mean()), tvd_m1_ideal=float(d["dev_m1_id"]["tvd_reg"][:, k].mean()))
        users = {}
        for i in range(NU):
            e = d["dev_m1"]["tvd_bit"][:, i] - d["null"]["tvd_bit"][:, i]
            users[f"user{i}"] = dict(clbit=i, phys=phys[arm][i], p1={x: float(s[x]["p1"][:, i].mean()) for x in ("hw", "m1", "ideal")},
                                     dp1_hw_m1=float(d["dev_m1"]["dp1"][:, i].mean()), tvd_hw_m1=float(d["dev_m1"]["tvd_bit"][:, i].mean()),
                                     tvd_null=float(d["null"]["tvd_bit"][:, i].mean()), tvd_excess=float(e.mean()), tvd_excess_se=ms(e)["se"],
                                     tvd_hw_ideal=float(d["dev_id"]["tvd_bit"][:, i].mean()))
        # physical qubits: one row per clbit
        e0, e1, _, _ = spam_rates(cj, man)
        qubits = []
        for j in range(NQ):
            e = d["dev_m1"]["tvd_bit"][:, j] - d["null"]["tvd_bit"][:, j]
            role = f"user{j}" if j < NU else f"pair{(j - NU) // 2}.{'a' if (j - NU) % 2 == 0 else 'b'}"
            qubits.append(dict(clbit=j, role=role, phys=phys[arm][j], p1_hw=float(s["hw"]["p1"][:, j].mean()), p1_m1=float(s["m1"]["p1"][:, j].mean()),
                               p1_ideal=float(s["ideal"]["p1"][:, j].mean()), dp1_hw_m1=float(d["dev_m1"]["dp1"][:, j].mean()),
                               dp1_hw_m1_se=ms(d["dev_m1"]["dp1"][:, j])["se"], tvd_excess=float(e.mean()), tvd_excess_se=ms(e)["se"],
                               bias_loss_hw_vs_m1=float(d["dev_m1"]["bias_loss"][:, j].mean()),
                               spam_e0=float(e0[phys[arm][j]]), spam_e1=float(e1[phys[arm][j]])))
        r1[arm] = dict(pairs=pair, users=users, qubits=qubits, tvd_full_hw_m1=float(d["dev_m1"]["tvd_full"].mean()))
    # same physical qubit, the two arms (different logical roles / layouts): is the excess a property of the qubit?
    byq = {}
    for arm in ARMS:
        for q in r1[arm]["qubits"]:
            byq.setdefault(q["phys"], {})[arm] = q
    rows = [dict(phys=p, role_c=v["c_r4"]["role"], excess_c=v["c_r4"]["tvd_excess"], dp1_c=v["c_r4"]["dp1_hw_m1"], role_d=v["d_r4"]["role"],
                 excess_d=v["d_r4"]["tvd_excess"], dp1_d=v["d_r4"]["dp1_hw_m1"], spam_mean=0.5 * (v["c_r4"]["spam_e0"] + v["c_r4"]["spam_e1"]))
            for p, v in sorted(byq.items())]
    sp = sps.spearmanr([x["excess_c"] for x in rows], [x["excess_d"] for x in rows])
    allx = [x["excess_c"] for x in rows] + [x["excess_d"] for x in rows]
    alls = [x["spam_mean"] for x in rows] * 2
    sp2 = sps.spearmanr(allx, alls)
    r1["phys_cross_arm"] = dict(rows=rows, spearman_excess_c_vs_d=dict(rho=float(sp.statistic), p=float(sp.pvalue), n=len(rows)),
                                spearman_excess_vs_spam=dict(rho=float(sp2.statistic), p=float(sp2.pvalue), n=len(allx)))
    res["t1_registers"] = r1

    # ------------------------------------------------------------------ 2. distance to optimum + normalised cost
    r2 = {}
    for arm in ARMS:
        r2[arm] = {}
        for src, st in SRC[arm].items():
            r2[arm][src] = dict(d_hist=L(st["d_hist"].mean(0)), mean_d=float(st["mean_d"].mean()), mean_d_users=float(st["mean_du"].mean()),
                                mean_d_pairs=float(st["mean_dp"].mean()), valid=float(st["valid"].mean()),
                                q_hist=L(st["q_hist"].mean(0)), mean_q_valid=float(np.nanmean(st["mean_q"])), mean_r_valid=float(np.nanmean(st["mean_r"])),
                                p_opt=float(st["p_opt"].mean()), p_d_le1=float(st["d_hist"][:, :2].sum(1).mean()),
                                p_d_le2=float(st["d_hist"][:, :3].sum(1).mean()), p_d_le3=float(st["d_hist"][:, :4].sum(1).mean()))
        r2[arm]["tvd_dhist_hw_m1"] = float(D[arm]["dev_m1"]["tvd_dhist"].mean())
        r2[arm]["tvd_dhist_null"] = float(D[arm]["null"]["tvd_dhist"].mean())
        r2[arm]["tvd_dhist_hw_ideal"] = float(D[arm]["dev_id"]["tvd_dhist"].mean())
    r2["q_labels"] = Q_LABELS
    r2["mean_q_random_feasible"] = float(np.mean([t["rand_q"] for t in TBs]))
    # paired arm differences (hw), per instance
    hc, hd = SRC["c_r4"]["hw"], SRC["d_r4"]["hw"]
    mc, md = SRC["c_r4"]["m1"], SRC["d_r4"]["m1"]
    r2["paired_c_minus_d_hw"] = dict(mean_d=paired(hc["mean_d"], hd["mean_d"]), valid=paired(hc["valid"], hd["valid"]),
                                     p_d_le1=paired(hc["d_hist"][:, :2].sum(1), hd["d_hist"][:, :2].sum(1)),
                                     p_d_le2=paired(hc["d_hist"][:, :3].sum(1), hd["d_hist"][:, :3].sum(1)),
                                     mean_q_valid=paired(hc["mean_q"], hd["mean_q"]), mean_r_valid=paired(hc["mean_r"], hd["mean_r"]))
    r2["paired_c_minus_d_m1"] = dict(mean_d=paired(mc["mean_d"], md["mean_d"]), valid=paired(mc["valid"], md["valid"]),
                                     p_d_le1=paired(mc["d_hist"][:, :2].sum(1), md["d_hist"][:, :2].sum(1)),
                                     mean_q_valid=paired(mc["mean_q"], md["mean_q"]))
    # hw-minus-M1 loss per arm, paired across arms
    r2["loss_hw_minus_m1"] = {}
    for key, f in (("mean_d", lambda s: s["mean_d"]), ("valid", lambda s: s["valid"]), ("p_d_le1", lambda s: s["d_hist"][:, :2].sum(1)),
                   ("p_opt", lambda s: s["p_opt"])):
        lc = f(hc) - f(mc)
        ld = f(hd) - f(md)
        r2["loss_hw_minus_m1"][key] = dict(c=ms(lc), d=ms(ld), c_minus_d=paired(lc, ld))
    res["t2_distance"] = r2

    # ------------------------------------------------------------------ 3. mixtures
    r3 = {}
    FITS = {}
    for arm in ARMS:
        d = D[arm]
        fm = mix_fits(d["H"], d["M"], TBs, None, "M1")
        FITS[arm] = fm
        fi = mix_fits(d["H"], d["I"], TBs, None, "ideal")
        sh = SRC[arm]["hw"]
        # pooled bootstrap over instances (same resample for both arms below)
        r3[arm] = dict(
            w_pub=dict(mean=float(fm["w_pub"].mean()), se=ms(fm["w_pub"])["se"], median=float(np.median(fm["w_pub"])), sd=float(fm["w_pub"].std(ddof=1)),
                       q10=float(np.quantile(fm["w_pub"], .1)), q90=float(np.quantile(fm["w_pub"], .9)), frac_at_1=float((fm["w_pub"] > 0.999).mean())),
            w_pooled_m1=fm["w_pooled"], ll_m1_only=fm["ll_ref"], ll_2comp=fm["ll2"], ll_3comp=fm["ll3"],
            lr_3_vs_2=float(2 * (fm["ll3"] - fm["ll2"])), lr_p=float(sps.chi2.sf(2 * (fm["ll3"] - fm["ll2"]), 1)),
            pi3_pooled=dict(w_m1=fm["pi_pooled"][0], a_uniform_valid=fm["pi_pooled"][1], b_uniform_invalid=fm["pi_pooled"][2]),
            pi3_pub_mean=dict(w_m1=float(fm["pi_pub"][:, 0].mean()), a=float(fm["pi_pub"][:, 1].mean()), b=float(fm["pi_pub"][:, 2].mean())),
            w_pooled_ideal=fi["w_pooled"], ll_ideal_only=fi["ll_ref"], ll_ideal_2comp=fi["ll2"],
            pi3_pooled_ideal=dict(w=fi["pi_pooled"][0], a=fi["pi_pooled"][1], b=fi["pi_pooled"][2]), ll_ideal_3comp=fi["ll3"],
            observed_over_m1_mean_popt=float(sh["p_opt"].mean() / SRC[arm]["m1"]["p_opt"].mean()))
        # fit predictions (pooled parameters) vs observed coarse features
        w = fm["w_pooled"]
        Pmix2 = w * d["M"] + (1 - w) * UNIF[None, :]
        pi3 = fm["pi_pooled"]
        U_v = np.stack([np.where(t["valid"], 1.0 / t["valid"].sum(), 0.0) for t in TBs])
        U_i = np.stack([np.where(t["valid"], 0.0, 1.0 / (NS - t["valid"].sum())) for t in TBs])
        Pmix3 = pi3[0] * d["M"] + pi3[1] * U_v + pi3[2] * U_i
        sm2, sm3 = stats(Pmix2, TBs), stats(Pmix3, TBs)
        r3[arm]["fit_vs_obs"] = {k: dict(obs=float(np.nanmean(sh[k])), m1=float(np.nanmean(SRC[arm]["m1"][k])), mix2=float(np.nanmean(sm2[k])),
                                         mix3=float(np.nanmean(sm3[k]))) for k in ("p_opt", "valid", "mean_d", "mean_q", "mean_r")}
        # register-level check of the single-w mixture: per-register marginal TVD (hw vs mix2) minus shot-noise null, and per-register effective w
        sh_pm, sm_pm, m1_pm = sh["pmarg"], sm2["pmarg"], SRC[arm]["m1"]["pmarg"]
        reg = {}
        for k in range(NP):
            tv = 0.5 * np.abs(sh_pm[:, k] - sm_pm[:, k]).sum(1)
            nulltv = d["null"]["tvd_reg"][:, k]
            cnt = np.stack([d["H"][i] @ PMAT[k] for i in range(N)])                      # (N,4) register counts
            ps = [dict(n=cnt[i], F=np.stack([m1_pm[i, k], np.full(4, 0.25)], 0)) for i in range(N)]
            wk = fit_w(ps)[0]
            bk = np.array([fit_w([ps[j] for j in rng.integers(0, N, N)])[0] for _ in range(a.nboot)])
            reg[f"pair{k}"] = dict(tvd_hw_mix2=float(tv.mean()), tvd_null=float(nulltv.mean()), tvd_excess_vs_mix2=float((tv - nulltv).mean()),
                                   tvd_excess_vs_mix2_se=ms(tv - nulltv)["se"], w_register=wk, w_register_boot95=[float(np.quantile(bk, .025)), float(np.quantile(bk, .975))],
                                   invalid_obs=float(sh_pm[:, k, 3].mean()), invalid_mix2=float(sm_pm[:, k, 3].mean()))
        for i_ in range(NU):
            tv = np.abs(sh["p1"][:, i_] - sm2["p1"][:, i_])
            nulltv = d["null"]["tvd_bit"][:, i_]
            ps = [dict(n=np.array([d["H"][i] @ (1 - BITS[:, i_]), d["H"][i] @ BITS[:, i_]]),
                       F=np.stack([[1 - SRC[arm]["m1"]["p1"][i, i_], SRC[arm]["m1"]["p1"][i, i_]], [0.5, 0.5]], 0)) for i in range(N)]
            wk = fit_w(ps)[0]
            bk = np.array([fit_w([ps[j] for j in rng.integers(0, N, N)])[0] for _ in range(a.nboot)])
            reg[f"user{i_}"] = dict(tvd_hw_mix2=float(tv.mean()), tvd_null=float(nulltv.mean()), tvd_excess_vs_mix2=float((tv - nulltv).mean()),
                                    tvd_excess_vs_mix2_se=ms(tv - nulltv)["se"], w_register=wk, w_register_boot95=[float(np.quantile(bk, .025)), float(np.quantile(bk, .975))])
        r3[arm]["register_level"] = reg
        r3[arm]["fit_vs_obs"]["p_opt_resid_obs_minus_mix2"] = paired(sh["p_opt"], sm2["p_opt"])
        r3[arm]["fit_vs_obs"]["p_opt_resid_obs_minus_mix3"] = paired(sh["p_opt"], sm3["p_opt"])
        r3[arm]["fit_vs_obs"]["valid_resid_obs_minus_mix2"] = paired(sh["valid"], sm2["valid"])
        r3[arm]["ll_gain_per_shot_2comp_vs_m1"] = (fm["ll2"] - fm["ll_ref"]) / (N * 624)
        r3[arm]["fit_vs_obs"]["d_hist"] = dict(obs=L(sh["d_hist"].mean(0)), m1=L(SRC[arm]["m1"]["d_hist"].mean(0)), mix2=L(sm2["d_hist"].mean(0)),
                                               mix3=L(sm3["d_hist"].mean(0)))
        r3[arm]["fit_vs_obs"]["inv_pair"] = dict(obs=L(sh["inv_pair"].mean(0)), m1=L(SRC[arm]["m1"]["inv_pair"].mean(0)),
                                                 mix2=L(sm2["inv_pair"].mean(0)), mix3=L(sm3["inv_pair"].mean(0)))
        r3[arm]["fit_vs_obs"]["tvd_dhist_obs_vs_mix2"] = float(0.5 * np.abs(sh["d_hist"] - sm2["d_hist"]).sum(1).mean())
        r3[arm]["fit_vs_obs"]["tvd_dhist_obs_vs_m1"] = float(D[arm]["dev_m1"]["tvd_dhist"].mean())
        r3[arm]["fit_vs_obs"]["tvd_dhist_obs_vs_mix3"] = float(0.5 * np.abs(sh["d_hist"] - sm3["d_hist"]).sum(1).mean())
        # TVD hw-M1 (full), with shot-noise null and with the fitted mixture
        r3[arm]["tvd_full"] = dict(hw_m1=float(d["dev_m1"]["tvd_full"].mean()), hw_m1_se=ms(d["dev_m1"]["tvd_full"])["se"],
                                   null_shotnoise=float(d["null"]["tvd_full"].mean()), hw_ideal=float(d["dev_id"]["tvd_full"].mean()),
                                   m1_ideal=float(d["dev_m1_id"]["tvd_full"].mean()),
                                   hw_mix2=float((0.5 * np.abs(d["P"] - Pmix2).sum(1)).mean()), hw_mix3=float((0.5 * np.abs(d["P"] - Pmix3).sum(1)).mean()),
                                   hw_uniform=float((0.5 * np.abs(d["P"] - UNIF[None, :]).sum(1)).mean()))
        r3[arm]["_w_pub"] = fm["w_pub"]
    # pooled bootstrap over instances (paired resample)
    bw = {arm: [] for arm in ARMS}
    b3 = {arm: [] for arm in ARMS}
    for _ in range(a.nboot):
        ix = rng.integers(0, N, N)
        for arm in ARMS:
            bw[arm].append(fit_w([FITS[arm]["pubs2"][i] for i in ix])[0])
    bw = {k: np.array(v) for k, v in bw.items()}
    for arm in ARMS:
        r3[arm]["w_pooled_m1_boot95"] = [float(np.quantile(bw[arm], .025)), float(np.quantile(bw[arm], .975))]
    dd = bw["c_r4"] - bw["d_r4"]
    r3["pooled_w_c_minus_d"] = dict(est=r3["c_r4"]["w_pooled_m1"] - r3["d_r4"]["w_pooled_m1"], boot95=[float(np.quantile(dd, .025)), float(np.quantile(dd, .975))])
    r3["perpub_w_c_minus_d"] = paired(r3["c_r4"]["_w_pub"], r3["d_r4"]["_w_pub"])
    for arm in ARMS:
        r3[arm]["w_pub_all"] = L(r3[arm].pop("_w_pub"))
    res["t3_mixture"] = r3

    # ------------------------------------------------------------------ 4. readout correction
    e0, e1, n0, n1 = spam_rates(cj, man)
    r4 = dict(spam_shots=[n0, n1], e0={str(k): v for k, v in e0.items()}, e1={str(k): v for k, v in e1.items()})
    corr = {}
    for arm in ARMS:
        Q = correct(D[arm]["P"], phys[arm], e0, e1)
        Qc = clip_norm(Q)
        sq = dict(p_opt=np.array([Q[i][TBs[i]["optmask"]].sum() for i in range(N)]),
                  valid=np.array([Q[i][TBs[i]["valid"]].sum() for i in range(N)]))
        sc = stats(Qc, TBs)
        corr[arm] = dict(Q=Q, Qc=Qc, p_opt_quasi=sq["p_opt"], valid_quasi=sq["valid"], sc=sc,
                         neg_mass=np.clip(-np.minimum(Q, 0).sum(1), 0, None))
    # parametric bootstrap of the SPAM rates (binomial, 512 shots each)
    pq = {arm: [] for arm in ARMS}
    for _ in range(a.nboot):
        E0 = {q: rng.binomial(n0, v) / n0 for q, v in e0.items()}
        E1 = {q: rng.binomial(n1, v) / n1 for q, v in e1.items()}
        row = {}
        for arm in ARMS:
            Q = correct(D[arm]["P"], phys[arm], E0, E1)
            row[arm] = np.array([Q[i][TBs[i]["optmask"]].sum() for i in range(N)])
        pq["c_r4"].append(row["c_r4"].mean())
        pq["d_r4"].append(row["d_r4"].mean())
        pq.setdefault("ratio", []).append(row["c_r4"].mean() / row["d_r4"].mean())
        pq.setdefault("diff", []).append(row["c_r4"].mean() - row["d_r4"].mean())
    for arm in ARMS:
        raw = SRC[arm]["hw"]["p_opt"]
        c = corr[arm]
        r4[arm] = dict(p_opt_raw=float(raw.mean()), p_opt_corrected_quasi=float(c["p_opt_quasi"].mean()), p_opt_corrected_quasi_se=ms(c["p_opt_quasi"])["se"],
                       p_opt_corrected_clipped=float(c["sc"]["p_opt"].mean()), valid_raw=float(SRC[arm]["hw"]["valid"].mean()),
                       valid_corrected_quasi=float(c["valid_quasi"].mean()), valid_corrected_clipped=float(c["sc"]["valid"].mean()),
                       mean_neg_mass=float(c["neg_mass"].mean()),
                       gain_factor=float(c["p_opt_quasi"].mean() / raw.mean()),
                       boot95_param_spam=[float(np.quantile(pq[arm], .025)), float(np.quantile(pq[arm], .975))],
                       ideal=float(SRC[arm]["ideal"]["p_opt"].mean()), m1=float(SRC[arm]["m1"]["p_opt"].mean()),
                       corrected_over_ideal=float(c["p_opt_quasi"].mean() / SRC[arm]["ideal"]["p_opt"].mean()),
                       raw_over_ideal=float(raw.mean() / SRC[arm]["ideal"]["p_opt"].mean()),
                       corrected_over_m1=float(c["p_opt_quasi"].mean() / SRC[arm]["m1"]["p_opt"].mean()),
                       raw_over_m1=float(raw.mean() / SRC[arm]["m1"]["p_opt"].mean()),
                       mean_d_corrected_clipped=float(c["sc"]["mean_d"].mean()), mean_d_raw=float(SRC[arm]["hw"]["mean_d"].mean()))
    rc, rd = SRC["c_r4"]["hw"]["p_opt"], SRC["d_r4"]["hw"]["p_opt"]
    r4["raw_diff_c_minus_d"] = paired(rc, rd)
    r4["raw_ratio_c_over_d"] = float(rc.mean() / rd.mean())
    r4["corrected_quasi_diff_c_minus_d"] = paired(corr["c_r4"]["p_opt_quasi"], corr["d_r4"]["p_opt_quasi"])
    r4["corrected_quasi_ratio_c_over_d"] = float(corr["c_r4"]["p_opt_quasi"].mean() / corr["d_r4"]["p_opt_quasi"].mean())
    r4["corrected_clipped_diff_c_minus_d"] = paired(corr["c_r4"]["sc"]["p_opt"], corr["d_r4"]["sc"]["p_opt"])
    r4["corrected_clipped_ratio_c_over_d"] = float(corr["c_r4"]["sc"]["p_opt"].mean() / corr["d_r4"]["sc"]["p_opt"].mean())
    r4["spam_boot_ratio95"] = [float(np.quantile(pq["ratio"], .025)), float(np.quantile(pq["ratio"], .975))]
    r4["spam_boot_diff95"] = [float(np.quantile(pq["diff"], .025)), float(np.quantile(pq["diff"], .975))]
    r4["spam_mean_flip"] = dict(zeros=float(np.mean(list(e0.values()))), ones=float(np.mean(list(e1.values()))))
    res["t4_spam"] = r4

    # ------------------------------------------------------------------ headline paired comparisons (hw loss relative to M1), for the summary
    bt = {"c_r4": [], "d_r4": []}
    for _ in range(a.nboot):
        ix = rng.integers(0, N, N)
        for arm in ARMS:
            bt[arm].append(SRC[arm]["hw"]["p_opt"][ix].mean() / SRC[arm]["m1"]["p_opt"][ix].mean())
    bt = {k: np.array(v) for k, v in bt.items()}
    res["hw_over_m1_popt_boot"] = {arm: dict(est=float(SRC[arm]["hw"]["p_opt"].mean() / SRC[arm]["m1"]["p_opt"].mean()),
                                             ci95=[float(np.quantile(bt[arm], .025)), float(np.quantile(bt[arm], .975))]) for arm in ARMS}
    res["hw_over_m1_popt_boot"]["c_minus_d_ci95"] = [float(np.quantile(bt["c_r4"] - bt["d_r4"], .025)), float(np.quantile(bt["c_r4"] - bt["d_r4"], .975))]
    res["t0_overview"] = {arm: dict(p_opt_hw=float(SRC[arm]["hw"]["p_opt"].mean()), p_opt_m1=float(SRC[arm]["m1"]["p_opt"].mean()),
                                    p_opt_ideal=float(SRC[arm]["ideal"]["p_opt"].mean()), valid_hw=float(SRC[arm]["hw"]["valid"].mean()),
                                    valid_m1=float(SRC[arm]["m1"]["valid"].mean()), valid_ideal=float(SRC[arm]["ideal"]["valid"].mean()),
                                    n_cz=int(cm[f"{arm}__i{insts[0]}"]["n_cz"]), dur_us=float(cm[f"{arm}__i{insts[0]}"]["duration_us"]),
                                    phys=phys[arm]) for arm in ARMS}
    out = os.path.join(HERE, "hibaminta_tm1.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print("wrote", out)


if __name__ == "__main__":
    main()
