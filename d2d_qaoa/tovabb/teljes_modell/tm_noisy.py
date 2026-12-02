"""Zajos M1 (terv.md 8.): T2_3 es L4 binaris, c (KM) es d (bunteto) csalad, r-karok; M1 (q1) a rogzitett 12 qubites gyuruben.

Csak a kodolas_8q/noisy8.py tiszta fuggvenyeit hasznalja (local_ops, marginal, sim_m1, m1_params, ideal_local); minden ide, a mappaba ir.
  python tm_noisy.py --model T2_3 --select | --test [--n-sel 10 --n-test 30]
  python tm_noisy.py --smoke
Kimenet: noisy_{model}.json (sorok + valasztott melysegek), noisy/ (layouts.json, isa/, smoke.json).
"""
import sys

sys.dont_write_bytecode = True
import argparse  # noqa: E402
import os  # noqa: E402
import time  # noqa: E402

os.environ.setdefault("AER_THREADS", "4")
import numpy as np  # noqa: E402

import tm_core as C  # noqa: E402
from tm_core import E, V3, tlog, load_json, save_json  # noqa: E402

import noisy8 as N8  # noqa: E402  (a tm_core mar a sys.path-ra tette a kodolas_8q-t)

H = V3.H
OUT = C.HERE
ND = os.path.join(OUT, "noisy")
ISA = os.path.join(ND, "isa")
SEEDS = list(range(10))
ARMS = {"c": [2, 3, 4], "d": [2, 4, 6]}
ANCHOR = ("c", 3)
_T = {}


def ring():
    return load_json(os.path.join(C.ROOT, "results_v3", "hw_layout.json"))["ring"]


def tgt12():
    if "t" not in _T:
        _T["t"] = V3.ring_target(H.get_fake().target, ring())
    return _T["t"]


def sels():
    if "s" not in _T:
        _T["s"] = (load_json(os.path.join(OUT, "sel_km.json"))["entries"],
                   load_json(os.path.join(OUT, "sel_penbin.json"))["entries"])
    return _T["s"]


def logical(inst, model, fam, r):
    """a mereses nelkuli logikai aramkor es a mereses valtozat"""
    km, pb = sels()
    if fam == "c":
        e = km[f"{model}|{r}"]
        qc = C.circ_c(inst, C.ramp(e["dg"], e["db"], r))
    else:
        e = pb[f"{model}|{r}"]
        qc = C.circ_d(inst, C.ramp(e["dg"], e["db"], r), E.lam_value(inst, e["lam_f"]))
    return qc, V3.with_measure(qc)


def get_layout(model, fam):
    p = os.path.join(ND, "layouts.json")
    d = load_json(p) if os.path.exists(p) else {}
    k = f"{model}|{fam}"
    if k not in d:
        s0 = C.get_set(OUT, model, "selection", 1)[0][0]
        t0 = time.time()
        L, info = V3.choose_layout(tgt12(), [logical(s0, model, fam, 2)[1]], seeds=range(12))
        d[k] = dict(layout=[int(v) for v in L], info=info, ref_seed=s0["seed"], time_s=time.time() - t0)
        save_json(p, d)
        tlog(f"layout {k}: {d[k]['layout']} [{time.time()-t0:.0f}s]")
    return d[k]["layout"]


def get_isa(model, fam, r, inst):
    """(t12, meta, mcirc_logical_nomeasure); gyorsitotar noisy/isa/"""
    from qiskit import qpy
    name = f"{model}_{fam}_r{r}_i{inst['seed']}"
    pq, pj = os.path.join(ISA, name + ".qpy"), os.path.join(ISA, name + ".json")
    if os.path.exists(pq) and os.path.exists(pj):
        with open(pq, "rb") as f:
            return qpy.load(f)[0], load_json(pj), None
    lay = get_layout(model, fam)
    qc, qcm = logical(inst, model, fam, r)
    t0 = time.time()
    t, bs, czs = V3.transpile_pinned_all(qcm, tgt12(), lay, SEEDS)
    tt = time.time() - t0
    meta = dict(name=name, model=model, fam=fam, r=r, seed=inst["seed"], cz=int(min(czs)), cz_all=[int(c) for c in czs],
                best_tseed=int(bs), layout=lay, transpile_s=tt)
    try:
        t1 = time.time()
        meta["duration_us"] = float(H.circuit_duration_s(V3.embed(t, ring(), H.get_fake().target.num_qubits)) * 1e6)
        meta["duration_s_compute"] = time.time() - t1
    except Exception as ex:  # noqa: BLE001
        meta["duration_us"] = None
        meta["duration_err"] = repr(ex)
    os.makedirs(ISA, exist_ok=True)
    with open(pq, "wb") as f:
        qpy.dump(t, f)
    save_json(pj, meta)
    return t, meta, qc


def ideal_vec(qc):
    from qiskit.quantum_info import Statevector
    return np.abs(Statevector(qc).data) ** 2


def one(model, fam, r, inst, st, base, pr, P):
    """egy sor: (model, fam, r, seed) -> metrikak"""
    t12, meta, qc = get_isa(model, fam, r, inst)
    if qc is None:
        qc = logical(inst, model, fam, r)[0]
    ops, perm = N8.local_ops(t12)
    pid = ideal_vec(qc)
    dev = float(np.abs(N8.ideal_local(ops, perm) - pid).max())
    assert dev < 1e-6, f"ideal check: {model} {fam} r={r} seed={inst['seed']} dev={dev:.2e}"
    t0 = time.time()
    q, info = N8.sim_m1(ops, perm, "q1", P)
    pv8 = N8.marginal(q, perm)
    sim_s = time.time() - t0
    feas, opt = base.feas, pr
    valid = float(pv8[feas].sum())
    raw = float(pv8[opt].sum())
    return dict(model=model, fam=fam, r=r, seed=inst["seed"], cz=meta["cz"], dur_us=meta.get("duration_us"),
                dur_m1_us=float(info.get("dur_us", float("nan"))), valid=valid, p_opt_raw=raw,
                p_opt_post=raw / valid if valid > 0 else float("nan"), ideal_p_opt=float(pid[opt].sum()),
                ideal_valid=float(pid[feas].sum()), ideal_dev=dev, sim_s=sim_s, transpile_s=meta.get("transpile_s"),
                p_opt_ideal_ok=True)


def prep(model, inst, st):
    base = C.BinBase(inst)
    opt = np.unique(C.bin_index(inst, np.array(st["opt_assignments"])))
    return base, opt


def run_rows(model, role, n, jobs, path, smoke=False):
    """jobs: [(fam, r)]; a role peldanyain; folytathato"""
    d = load_json(path) if os.path.exists(path) else dict(meta=dict(note="terv 8., M1 q1, c/d binaris"), rows=[], chosen={})
    done = {(x["fam"], x["r"], x["seed"]) for x in d["rows"] if x["model"] == model}
    P = N8.m1_params()
    for inst, st in C.get_set(OUT, model, role, n):
        base, opt = None, None
        for fam, r in jobs:
            if (fam, r, inst["seed"]) in done:
                continue
            if base is None:
                base, opt = prep(model, inst, st)
            t0 = time.time()
            row = one(model, fam, r, inst, st, base, opt, P)
            row["role"] = role
            d["rows"].append(row)
            save_json(path, d)
            done.add((fam, r, inst["seed"]))
            tlog(f"{model} {fam} r={r} i{inst['seed']} cz={row['cz']} valid={row['valid']:.4f} raw={row['p_opt_raw']:.4f} "
                 f"post={row['p_opt_post']:.4f} ideal={row['ideal_p_opt']:.4f} dev={row['ideal_dev']:.1e} "
                 f"tr={row['transpile_s']} sim={row['sim_s']:.1f}s [{time.time()-t0:.0f}s]")
    return d


def choose(d, model):
    ch = {}
    for fam, rs in ARMS.items():
        m = {r: np.mean([x["p_opt_raw"] for x in d["rows"] if x["model"] == model and x["fam"] == fam and x["r"] == r
                         and x["role"] == "selection"]) for r in rs}
        ch[fam] = dict(r=max(m, key=m.get), mean_raw={str(r): float(v) for r, v in m.items()})
    return ch


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=["T2_3", "L4"])
    ap.add_argument("--select", action="store_true")
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--n-sel", type=int, default=10)
    ap.add_argument("--n-test", type=int, default=30)
    a = ap.parse_args()
    os.makedirs(ISA, exist_ok=True)
    if a.smoke:
        path = os.path.join(ND, "smoke.json")
        for model in ("T2_3", "L4"):
            run_rows(model, "selection", 1, [("c", 2), ("d", 2)], path, smoke=True)
        return
    path = os.path.join(OUT, f"noisy_{a.model}.json")
    if a.select:
        jobs = [(f, r) for f, rs in ARMS.items() for r in rs]
        d = run_rows(a.model, "selection", a.n_sel, jobs, path)
        d["chosen"] = choose(d, a.model)
        save_json(path, d)
        tlog("chosen", {f: v["r"] for f, v in d["chosen"].items()})
    if a.test:
        d = load_json(path)
        ch = d["chosen"]
        jobs = [(f, ch[f]["r"]) for f in ARMS]
        if ANCHOR not in jobs:
            jobs.append(ANCHOR)
        run_rows(a.model, "test", a.n_test, jobs, path)


if __name__ == "__main__":
    main()
