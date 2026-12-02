"""1. Felbontas: a 393 CZ es a teljes ido reszekre bontasa (W, koltseg, keverő, utvalasztas/SWAP, 1q kapuk, mérés, ures jarat)."""
import json, time
from cz_lib import *
HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 1013

def intrinsic(qc):
    """Teljes osszekotottsegu fordítás (nincs csatolasi terkep; cz, sx, rz, x) -> a 'tiszta' CZ-szam, ut nelkul."""
    from qiskit import transpile as qt
    best = None
    for s in SEEDS:
        t = qt(qc, basis_gates=["cz", "sx", "rz", "x"], optimization_level=3, seed_transpiler=s)
        c = t.count_ops().get("cz", 0)
        if best is None or c < best[0]:
            best = (c, t)
    t = best[1]
    return dict(cz=int(best[0]), sx_x=int(t.count_ops().get("sx", 0) + t.count_ops().get("x", 0)), depth=int(t.depth()))

def part_row(qc, measure=False):
    t, bs, czs = best_of(qc, LAYOUT)
    d = summarize(t)
    d.update(best_seed=bs, cz_min=min(czs), cz_mean=float(np.mean(czs)), cz_max=max(czs))
    return d

def main():
    mdl = model_of(SEED); x = xr(3)
    out = dict(instance=SEED, ramp=dict(dg=FR["dg"], db=FR["db"], r=3), layout=LAYOUT, ring=RING)
    # --- teljes aramkor mérésse
    full_nm = logical(mdl, x, parts="WCM")
    full = logical(mdl, x, parts="WCM", measure=True)
    t, bs, czs = best_of(full, LAYOUT)
    out["total_with_measure"] = summarize(t); out["total_with_measure"].update(best_seed=bs, cz_all_seeds=czs)
    tm = timing(t)
    out["total_timing_per_ring_position"] = tm["qubits"]
    # --- ido-koltsegvetes: qubit-ido (12 x T)
    T = tm["total_us"]
    acc = dict(cz=0.0, q1=0.0, meas=0.0, idle_lead=0.0, idle_inner=0.0)
    for q, e in tm["qubits"].items():
        acc["cz"] += e["cz_us"]; acc["q1"] += e["q1_us"]; acc["meas"] += e["meas_us"]
        acc["idle_lead"] += e["idle_lead_us"]; acc["idle_inner"] += e["idle_inner_us"]
    out["qubit_time_budget_us"] = dict(total_qubit_us=12 * T, **acc, shares={k: v / (12 * T) for k, v in acc.items()})
    # --- intrinsic (all-to-all)
    out["intrinsic_all_to_all"] = {nm: intrinsic(logical(mdl, x, parts=p)) for nm, p in
                                   [("W", "W"), ("C", "C"), ("M", "M"), ("WCM", "WCM")]}
    # --- izolalt reszek a rogzitett elrendezeson
    out["isolated_pinned"] = {nm: part_row(logical(mdl, x, parts=p)) for nm, p in [("W", "W"), ("C", "C"), ("M", "M")]}
    # --- kumulativ prefixek (CZ- es idonovekmeny)
    r = 3
    pref = []
    def build(upto):
        # upto: ('W',), ('C',l), ('M',l)
        qc = QuantumCircuit(12)
        for k in range(4):
            D.w_state(qc, [3 * k + j for j in range(3)])
        terms = zz_terms(mdl)
        steps = [("W", None)]
        for l in range(r):
            steps += [("C", l), ("M", l)]
        out_ = []
        for si, (nm, l) in enumerate(steps):
            if nm == "C":
                g = float(x[l])
                for i, c in enumerate(mdl["hz_n"]):
                    if abs(c) > 1e-12: qc.rz(2 * g * c, i)
                for (a, b, c) in terms: qc.rzz(2 * g * c, a, b)
            elif nm == "M":
                b_ = float(x[r + l])
                for k in range(4):
                    for (a, c) in RING_EDGES:
                        qc.rxx(-2 * b_, 3 * k + a, 3 * k + c); qc.ryy(-2 * b_, 3 * k + a, 3 * k + c)
            out_.append((nm, l, qc.copy()))
        return out_
    prev = dict(cz=0, t=0.0)
    for nm, l, qc in build(None):
        t_, bs_, czs_ = best_of(qc, LAYOUT)
        sm = summarize(t_)
        row = dict(step=nm + ("" if l is None else str(l + 1)), cz=sm["cz"], d_cz=sm["cz"] - prev["cz"], total_us=sm["total_us"],
                   d_us=sm["total_us"] - prev["t"])
        pref.append(row); prev = dict(cz=sm["cz"], t=sm["total_us"])
    out["prefix_increments_no_measure"] = pref
    # --- szektoregyezes ellenorzes (alap): CM resz
    bi = sector_states()
    qcm = logical(mdl, x, parts="CM")
    tcm = transpile(qcm, LAYOUT, 6)
    out["sector_check_baseline_CM_maxdiff"] = compare_sector(sector_unitary_logical(qcm, bi), sector_unitary_transpiled(tcm, bi))
    # --- peldanyok kozti szoras: CZ es ido (10 peldany)
    rows = []
    for d in TESTS[:10]:
        m_ = model_of(d["seed"])
        tt, bs_, czs_ = best_of(logical(m_, x, parts="WCM", measure=True), LAYOUT)
        s_ = summarize(tt)
        rows.append(dict(seed=d["seed"], cz=s_["cz"], total_us=s_["total_us"], idle_inner_mean_us=s_["idle_inner_mean_us"]))
    out["baseline_over_10_instances"] = rows
    json.dump(out, open(os.path.join(HERE, "decomp.json"), "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ("total_timing_per_ring_position", "baseline_over_10_instances")}, indent=1, default=float)[:6000])
    print(rows)

if __name__ == "__main__":
    main()
