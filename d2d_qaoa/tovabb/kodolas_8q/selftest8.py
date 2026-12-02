"""Önteszt a 8 qubites kódolásokhoz (enc8.py). Kimenet: selftest8.json + stdout."""
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import enc8 as E  # noqa: E402


def main():
    from qiskit.quantum_info import Statevector
    res = {}
    insts = E.instances("selection") + E.instances("test")
    # 1-2: költség a 81 érvényes állapoton = V.all_costs; Ising = QUBO-diagonális; büntetett diag = valódi költség az érvényeseken
    err_cost, err_ising, err_pen = 0.0, 0.0, 0.0
    nzz = {}
    for idict in insts:
        inst = E.V.inst_from_json(idict)
        Aall = E.V.all_assignments(4, 2)
        call = E.V.all_costs(inst, Aall)
        for enc in E.ENC:
            for lam in (None, E.lam_value(inst, 1.5)):
                m = E.model8(inst, enc, lam)
                idx = np.array([E.code_index(enc, a) for a in Aall])
                assert m["feas"][idx].all() and m["feas"].sum() == 81
                err_cost = max(err_cost, float(np.abs(m["truecost"][idx] - call).max()))
                if lam is not None:
                    err_pen = max(err_pen, float(np.abs(m["diag"][idx] - call).max()))
                ic, hz, J = m["ising"]
                Z = 1 - 2 * E.D.all_bits(8).astype(float)
                Ei = ic + Z @ hz + sum(v * Z[:, a] * Z[:, b] for (a, b), v in J.items())
                err_ising = max(err_ising, float(np.abs(Ei - m["diag"]).max()))
                nzz.setdefault((enc, lam is not None), set()).add(len(J))
    res["max_err_cost_valid"] = err_cost
    res["max_err_penalised_diag_valid"] = err_pen
    res["max_err_ising_vs_qubo"] = err_ising
    res["n_zz_terms"] = {f"{e}|{'pen' if p else 'nopen'}": sorted(v) for (e, p), v in nzz.items()}
    assert err_cost < 1e-9 and err_ising < 1e-9 and err_pen < 1e-9
    # 3: a tiltott állapot affin költsége és a büntetett minimum érvényessége
    # 4: dw == binB az a-qubitek X-tükrözésével (diagonális és Pen8-eloszlás)
    mask = sum(1 << (2 * k) for k in range(4))
    perm = np.arange(256) ^ mask
    rng = np.random.default_rng(5)
    err_dw = 0.0
    for idict in insts[:12]:
        inst = E.V.inst_from_json(idict)
        for lam in (None, E.lam_value(inst, 2.0)):
            a, b = E.model8(inst, "dw", lam), E.model8(inst, "binB", lam)
            err_dw = max(err_dw, float(np.abs(a["diag"] - b["diag"][perm]).max()), abs(a["scale"] - b["scale"]))
        st = idict["exact"]
        pa, pb = E.Pen8(inst, st, "dw", E.lam_value(inst, 2.0)), E.Pen8(inst, st, "binB", E.lam_value(inst, 2.0))
        x = np.concatenate([rng.uniform(0, 2, 3), rng.uniform(0, 1, 3)])
        err_dw = max(err_dw, float(np.abs(pa.probs(x) - pb.probs(x)[perm]).max()))
        ma, mb = pa.metrics(pa.probs(x)), pb.metrics(pb.probs(x))
        err_dw = max(err_dw, abs(ma["p_opt"] - mb["p_opt"]), abs(ma["feasible"] - mb["feasible"]))
    res["max_err_dw_vs_binB_xflip"] = err_dw
    assert err_dw < 1e-12
    # 5: (c) áramkör == CP3 (seq) a 81 dimenziós altéren, a projekt cp_seq rámpájával
    err_c, leak_c = 0.0, 0.0
    for idict in E.instances("test", 3):
        inst = E.V.inst_from_json(idict)
        st = idict["exact"]
        cp3 = E.V3.CP3(inst, st)
        m = E.model8(inst, "bin", None)
        idx = np.array([E.code_index("bin", a) for a in cp3.A])
        for r in (1, 3):
            e = E.cp_ramp(r)
            x = E.V3.ramp(e["dg"], e["db"], r)
            for ph in (0.0, 1.3):
                qc = E.cp8_circuit(m, x, cp3.scale, "seq", ph, cp3)
                pv = Statevector(qc).probabilities()
                p81 = cp3.probs(x, "seq")
                err_c = max(err_c, float(np.abs(pv[idx] - p81).max()))
                leak_c = max(leak_c, float(1 - pv[idx].sum()))
    res["max_err_c_circuit_vs_CP3"] = err_c
    res["max_leak_c_circuit"] = leak_c
    assert err_c < 1e-10 and leak_c < 1e-10
    # 6: Pen8 == áramkör statevector
    err_p = 0.0
    for idict in E.instances("test", 3):
        inst = E.V.inst_from_json(idict)
        st = idict["exact"]
        for enc in ("bin", "dw"):
            ps = E.Pen8(inst, st, enc, E.lam_value(inst, 1.5))
            x = np.concatenate([rng.uniform(0, 2, 3), rng.uniform(0, 1, 3)])
            pv = Statevector(E.pen8_circuit(ps.model, x)).probabilities()
            err_p = max(err_p, float(np.abs(pv - ps.probs(x)).max()))
    res["max_err_pen8_circuit_vs_sim"] = err_p
    assert err_p < 1e-10
    # 7: alapvonalak a tesztpéldányokon
    tt = E.instances("test")
    res["test_n"] = len(tt)
    res["test_mean_p_rand_norefuse"] = float(np.mean([i["exact"]["p_rand_norefuse"] for i in tt]))
    res["test_mean_p_rand_feasible"] = float(np.mean([i["exact"]["p_rand_feasible"] for i in tt]))
    res["test_n_opt"] = sorted({i["exact"]["n_opt"] for i in tt})
    res["test_opt_refuses"] = int(sum(i["exact"]["opt_refuses"] for i in tt))
    sel = E.instances("selection")
    res["sel_mean_p_rand_norefuse"] = float(np.mean([i["exact"]["p_rand_norefuse"] for i in sel]))
    res["sel_opt_refuses"] = int(sum(i["exact"]["opt_refuses"] for i in sel))
    res["floor_8q_uniform_bitstring"] = dict(valid=81 / 256, p_opt_raw=1 / 256)
    res["floor_12q_uniform_bitstring"] = dict(valid=81 / 4096, p_opt_raw=1 / 4096)
    for k, v in res.items():
        print(k, v)
    E.save_json(os.path.join(HERE, "selftest8.json"), res)
    print("SELFTEST OK")


if __name__ == "__main__":
    main()
