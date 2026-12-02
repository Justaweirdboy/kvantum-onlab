"""Validacios kapu V1-V5 (terv.md 9. pont) -> validacio.json.   python tm_selftest.py [--skip-v1] [--out DIR]"""
import sys

sys.dont_write_bytecode = True
import argparse  # noqa: E402
import os  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import tm_core as C  # noqa: E402
from tm_core import D, E, V, V3, tlog  # noqa: E402

RES = {}
RV3 = os.path.join(C.ROOT, "results_v3")
K8 = os.path.join(C.ROOT, "tovabb", "kodolas_8q")


def rec(name, dev, tol, detail=None, ok=None):
    ok = bool(dev <= tol) if ok is None else bool(ok)
    RES[name] = dict(passed=ok, max_dev=float(dev), tol=tol, detail=detail)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<46s} max dev {dev:.3e} (tol {tol:g})" + (f"  {detail}" if detail else ""), flush=True)
    return ok


def rand_x(rng, r):
    return np.concatenate([rng.uniform(0.1, 3.0, r), rng.uniform(0.05, 1.0, r)])


# ----------------------------------------------------------------------------------------------
def v1(out):
    idata = V3.load_instances(RV3)
    for p in (4, 5, 6):
        t0 = time.time()
        insts, fl = C.select_instances_full(0, p, 2, 10, 30, size=f"L{p}")
        ref = [f for f in idata["filter_log"] if (f["p"], f["m"]) == (p, 2)][0]
        same_sel = fl["seeds_selection"] == ref["seeds_selection"]
        same_test = fl["seeds_test"] == ref["seeds_test"]
        same_cnt = all(fl[k] == ref[k] for k in ("tried", "rej_greedy_optimal", "rej_p_rand", "rej_both", "scanned_opt_refuses"))
        dev = 0.0
        refi = {i["seed"]: i for i in idata["instances"] if (i["p"], i["m"]) == (p, 2)}
        for d in insts:
            r = refi[d["seed"]]
            dev = max(dev, np.abs(np.array(d["beta"]) - np.array(r["beta"])).max(), np.abs(np.array(d["gamma"]) - np.array(r["gamma"])).max())
            ex, rx = d["exact"], r["exact"]
            if ex["opt"] != rx["opt"] or ex["n_opt"] != rx["n_opt"] or ex["opt_assignments"] != rx["opt_assignments"]:
                dev = max(dev, 1.0)
        rec(f"V1 L({p}) = v3 ({p},2): seeds, beta, gamma, exact", dev, 0.0,
            f"sel seeds {same_sel}, test seeds {same_test}, filter counts {same_cnt} [{time.time()-t0:.0f}s]",
            ok=(dev == 0.0 and same_sel and same_test and same_cnt))


# ----------------------------------------------------------------------------------------------
def v2(out):
    idata = V3.load_instances(RV3)
    rows = [i for i in idata["instances"] if (i["p"], i["m"]) == (4, 2) and i["role"] == "selection"][:3]
    rng = np.random.default_rng(5)
    d_km = d_oh1 = d_oh2 = d_bin = 0.0
    for d in rows:
        i2 = V.inst_from_json(d)
        st = d["exact"]
        inst = C.make_instance_full(0, 4, 2, d["seed"])
        x = rand_x(rng, 3)
        d_km = max(d_km, np.abs(C.KMSim(inst, st).probs(x, "seq") - V3.CP3(i2, st).probs(x, "seq")).max())
        g = float(np.max(i2["gamma"]))
        for lam, nm in ((g + 1, "oh1"), (0.5 * g, "oh2")):
            a = C.OHBase(inst).sim(None, lam, st).probs(x)
            b = V3.Pen3(i2, st, lam).probs(x)
            dd = np.abs(a - b).max()
            if nm == "oh1":
                d_oh1 = max(d_oh1, dd)
            else:
                d_oh2 = max(d_oh2, dd)
        lam = 0.75 * g
        d_bin = max(d_bin, np.abs(C.BinBase(inst).sim(lam, st).probs(x) - E.Pen8(i2, st, "bin", lam).probs(x)).max())
    rec("V2 KMSim == CP3 (n=0, r=3)", d_km, 1e-10)
    rec("V2 PenSim one-hot == Pen3 (lam=gmax+1)", d_oh1, 1e-10)
    rec("V2 PenSim one-hot == Pen3 (lam=0.5gmax)", d_oh2, 1e-10)
    rec("V2 PenSim binary == Pen8 (n=0,p=4, 0.75gmax)", d_bin, 1e-10)


# ----------------------------------------------------------------------------------------------
def v3(out):
    C.ensure_instances(out, ["L4"])
    sel = C.get_set(out, "L4", "selection", 10)
    test = C.get_set(out, "L4", "test", 30)
    t0 = time.time()
    sims = [C.KMSim(i, st) for i, st in sel]
    e = V3.select_ramp_full(sims, "cp_seq", 3)
    ref = V3.ramp_entry(RV3, "cp_seq", 3)
    rec("V3 KM L4 r=3 ramp == results_v3 cp_seq|4,2|3", max(abs(e["dg"] - ref["dg"]), abs(e["db"] - ref["db"])), 1e-9,
        f"mine ({e['dg']:.3f},{e['db']:.3f}) ref ({ref['dg']:.3f},{ref['db']:.3f}) [{time.time()-t0:.0f}s]")
    ev = C.load_json(os.path.join(K8, "ramps8_eval.json"))["summary"]
    km = np.mean([(lambda s: s.metrics(s.probs(C.ramp(e["dg"], e["db"], 3), "seq"))["p_opt"])(C.KMSim(i, st)) for i, st in test])
    rec("V3 KM L4 r=3 test mean == ramps8 a12_c8|3", abs(km - ev["a12_c8|3"]["p_opt"]), 1e-6,
        f"mine {km:.4f} ref {ev['a12_c8|3']['p_opt']:.4f}")
    s8 = C.load_json(os.path.join(K8, "ramps8_selection.json"))["entries"]["bin|3|0.75gmax"]
    pd = []
    for i, st in test:
        sim = C.BinBase(i).sim(0.75 * float(np.max(i["gamma"])), st)
        pd.append(sim.metrics(sim.probs(C.ramp(s8["dg"], s8["db"], 3)))["p_opt"])
    rec("V3 (d) L4 r=3 lam=0.75gmax test mean == ramps8", abs(np.mean(pd) - ev["bin|3|nyers"]["p_opt"]), 1e-6,
        f"mine {np.mean(pd):.4f} ref {ev['bin|3|nyers']['p_opt']:.4f}")


# ----------------------------------------------------------------------------------------------
def probs_of(qc):
    from qiskit.quantum_info import Statevector
    return Statevector(qc).probabilities()


def v4():
    insts, _ = C.select_instances_full(2, 3, 2, 1, 0, size="T2_3")
    inst = C.inst_from_json(insts[0])
    st = insts[0]["exact"]
    rng = np.random.default_rng(11)
    x = rand_x(rng, 2)
    g = float(np.max(inst["gamma"]))
    km = C.KMSim(inst, st)
    pk = km.probs(x, "seq")
    # (a)
    pa = probs_of(C.circ_a(inst, x))
    ea = np.zeros(2 ** C.oh_qubits(2, 3, 2))
    ea[km.bit_index_oh] = pk
    rec("V4 (a) circuit == KMSim (T2_3, r=2)", np.abs(pa - ea).max(), 1e-8)
    # (b)
    sb = C.OHBase(inst).sim(g, g, st)
    rec("V4 (b) circuit == PenSim one-hot (lam1=lam2=gmax)", np.abs(probs_of(C.circ_b(inst, x, g, g)) - sb.probs(x)).max(), 1e-8)
    # (c)
    pc = probs_of(C.circ_c(inst, x))
    ec = np.zeros(2 ** C.bin_qubits(2, 3))
    ec[km.bit_index_bin] = pk
    rec("V4 (c) circuit == KMSim (binary embedding)", np.abs(pc - ec).max(), 1e-8)
    inv = 1.0 - pc[km.bit_index_bin].sum()
    rec("V4 (c) weight on invalid states", abs(inv), 1e-8)
    rec("V4 (a) == (c) on valid states", np.abs(pa[km.bit_index_oh] - pc[km.bit_index_bin]).max(), 1e-8)
    # (d)
    sd = C.BinBase(inst).sim(g, st)
    rec("V4 (d) circuit == PenSim binary (lam=gmax)", np.abs(probs_of(C.circ_d(inst, x, g)) - sd.probs(x)).max(), 1e-8)


# ----------------------------------------------------------------------------------------------
def v5():
    insts, _ = C.select_instances_full(2, 3, 2, 1, 0, size="T2_3")
    cases = [C.inst_from_json(insts[0])]
    il, _ = C.select_instances_full(0, 4, 2, 1, 0, size="L4")
    cases.append(C.inst_from_json(il[0]))
    d_cost_oh = d_cost_bin = d_qubo_oh = d_qubo_bin = 0.0
    pen_feas_oh = pen_feas_bin = 0.0
    min_inf_oh = min_inf_bin = np.inf
    for inst in cases:
        n, p, m = inst["n"], inst["p"], inst["m"]
        A = C.all_assignments_full(n, p, m)
        c = C.all_costs_full(inst, A)
        g = float(np.max(inst["gamma"]))
        l1, l2 = 0.7 * g + 1.3, 1.1 * g
        ob, bb = C.OHBase(inst), C.BinBase(inst)
        ix_o, ix_b = C.oh_index(inst, A), C.bin_index(inst, A)
        assert ob.feas.sum() == len(A) and bb.feas.sum() == len(A) and ob.feas[ix_o].all() and bb.feas[ix_b].all()
        d_cost_oh = max(d_cost_oh, np.abs(ob.cost[ix_o] - c).max())
        d_cost_bin = max(d_cost_bin, np.abs(bb.cost[ix_b] - c).max())
        mo, mb = ob.model(l1, l2), bb.model(l2)
        d_qubo_oh = max(d_qubo_oh, np.abs(C.qubo_diag_chunked(*mo["qubo"], ob.nq) - mo["diag"]).max())
        d_qubo_bin = max(d_qubo_bin, np.abs(C.qubo_diag_chunked(*mb["qubo"], bb.nq) - mb["diag"]).max())
        pen_o, pen_b = mo["diag"] - mo["truecost"], mb["diag"] - mb["truecost"]
        pen_feas_oh = max(pen_feas_oh, np.abs(pen_o[mo["feas"]]).max())
        pen_feas_bin = max(pen_feas_bin, np.abs(pen_b[mb["feas"]]).max())
        min_inf_oh = min(min_inf_oh, pen_o[~mo["feas"]].min())
        min_inf_bin = min(min_inf_bin, pen_b[~mb["feas"]].min())
        if n == 0:
            d_n0 = max(np.abs(C.qubo_oh(inst, None, l2)[1] - D.build_qubo(inst, True, l2)[1]).max(),
                       np.abs(C.qubo_oh(inst, None, l2)[2] - D.build_qubo(inst, True, l2)[2]).max(),
                       abs(C.qubo_oh(inst, None, l2)[0] - D.build_qubo(inst, True, l2)[0]),
                       np.abs(C.qubo_bin(inst, l2)[1] - E.qubo8(inst, "bin", l2)[1]).max(),
                       np.abs(C.qubo_bin(inst, l2)[2] - E.qubo8(inst, "bin", l2)[2]).max(),
                       abs(C.qubo_bin(inst, l2)[0] - E.qubo8(inst, "bin", l2)[0]))
            rec("V5 n=0 QUBO == D.build_qubo / E.qubo8", d_n0, 1e-12)
            dv = np.abs(C.all_costs_full(inst) - V.all_costs(inst)).max()
            rec("V5 n=0 all_costs_full == V.all_costs", dv, 0.0)
            ga = C.greedy_assign_full(inst) == D.greedy_assign(inst)
            rec("V5 n=0 greedy == D.greedy_assign", 0.0 if ga else 1.0, 0.0)
    rec("V5 one-hot QUBO diag on feasible == all_costs_full", d_cost_oh, 1e-9)
    rec("V5 binary QUBO diag on feasible == all_costs_full", d_cost_bin, 1e-9)
    rec("V5 one-hot penalised diag == QUBO route", d_qubo_oh, 1e-9)
    rec("V5 binary penalised diag == QUBO route", d_qubo_bin, 1e-9)
    rec("V5 one-hot penalty = 0 on feasible", pen_feas_oh, 1e-12)
    rec("V5 binary penalty = 0 on feasible", pen_feas_bin, 1e-12)
    rec("V5 one-hot penalty > 0 on infeasible (min)", 0.0, 0.0, f"min {min_inf_oh:.3g}", ok=min_inf_oh > 0)
    rec("V5 binary penalty > 0 on infeasible (min)", 0.0, 0.0, f"min {min_inf_bin:.3g}", ok=min_inf_bin > 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-v1", action="store_true")
    ap.add_argument("--out", default=C.HERE)
    a = ap.parse_args()
    t0 = time.time()
    if not a.skip_v1:
        v1(a.out)
    v2(a.out)
    v5()
    v4()
    v3(a.out)
    C.save_json(os.path.join(a.out, "validacio.json"), dict(checks=RES, all_pass=all(v["passed"] for v in RES.values()),
                                                           wall_s=time.time() - t0))
    n_fail = sum(not v["passed"] for v in RES.values())
    tlog(f"selftest: {len(RES) - n_fail} PASS, {n_fail} FAIL [{time.time()-t0:.0f}s]")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
