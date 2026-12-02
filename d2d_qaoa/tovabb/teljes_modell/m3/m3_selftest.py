"""m3 selftest: koltseg, Walsh, aramkor = szimulator (mindket kar), L(p)-n KM = X-keverős kar. Kimenet: m3/selftest_m3.json"""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m3_core as M  # noqa: E402
from m3_core import C, np  # noqa: E402

SEEDS = [900001, 900002]          # pilot/selftest seedek, a vizsgalat seedjeitol (1000-tol) tavol


def sv_probs(qc):
    from qiskit.quantum_info import Statevector
    return np.abs(Statevector(qc).data) ** 2


def main():
    out, ok = [], True
    rng = np.random.default_rng(7)
    for size in ("T2_2", "T3_2", "L4", "T2_3", "T3_3", "T2_4"):
        n, p = M.SIZES3[size]
        for seed in SEEDS:
            inst = C.make_instance_full(n, p, 3, seed)
            st = C.exact_stats_full(inst)
            A = C.all_assignments_full(n, p, 3)
            c_ref = C.all_costs_full(inst, A)
            c3 = M.cost_diag3(inst)
            idx = M.bin3_index(inst, A)
            base = M.Bin3Base(inst)
            r1 = float(np.abs(c3[idx] - c_ref).max())
            r2 = int(base.feas.sum()) == len(A) and len(np.unique(idx)) == len(A) and bool(base.feas[idx].all())
            terms, const = M.terms_of(c3, base.nq)
            rec = np.full(2 ** base.nq, const)
            z = 1 - 2 * M.decode(n, p)[0]
            for S, c in terms:
                rec += c * np.prod(z[:, list(S)], axis=1)
            r3 = float(np.abs(rec - c3).max())
            deg = max(len(S) for S, _ in terms)
            r = 2
            x = C.ramp(rng.uniform(0.5, 2.5), rng.uniform(0.1, 0.6), r)
            km = M.KM3Sim(inst, st)
            pk = km.probs(x)
            full = np.zeros(2 ** base.nq)
            full[km.bit_index_bin3] = pk
            r4 = float(np.abs(sv_probs(M.circ_c3(inst, x)) - full).max())
            lam = 0.75 * float(np.max(inst["gamma"]))
            ps = base.sim(lam, st)
            r5 = float(np.abs(sv_probs(M.circ_d3(inst, x, lam)) - ps.probs(x)).max())
            row = dict(size=size, seed=seed, cost_vs_all_costs_full=r1, feas_bijection=r2, walsh_rec=r3, max_degree=deg,
                       n_terms=len(terms), km_circ_vs_sim=r4, pen_circ_vs_sim=r5,
                       km_opt_mass_ok=bool(abs(km.metrics(pk)["p_opt"] - full[np.unique(M.bin3_index(inst, st["opt_assignments"]))].sum()) < 1e-12))
            if n == 0:
                ps0 = base.sim(None, st)
                g2 = x[:r] * ps0.model["scale"] / km.scale
                x2 = np.concatenate([g2, 2 * x[r:]])
                row["L_km_vs_xmixer"] = float(np.abs(ps0.probs(x2)[km.bit_index_bin3] - pk).max())
            good = r1 < 1e-9 and r2 and r3 < 1e-9 and r4 < 1e-9 and r5 < 1e-9 and row["km_opt_mass_ok"] and \
                row.get("L_km_vs_xmixer", 0.0) < 1e-9
            row["PASS"] = bool(good)
            ok &= good
            out.append(row)
            print(row, flush=True)
    import m3_o3 as O
    for seed in SEEDS:
        inst = C.make_instance_full(0, 4, 3, seed)
        st = C.exact_stats_full(inst)
        A = C.all_assignments_full(0, 4, 3)
        b = O.O3Base(inst)
        idx = O.o3_index(inst, A)
        r1 = float(np.abs(b.cost[idx] - C.all_costs_full(inst, A)).max())
        r2 = int(b.feas.sum()) == len(A) and len(np.unique(idx)) == len(A) and bool(b.feas[idx].all())
        deg = max(len(S) for S, _ in M.terms_of(b.cost, 12)[0])
        x = C.ramp(rng.uniform(0.5, 2.5), rng.uniform(0.1, 0.6), 2)
        pk = M.KM3Sim(inst, st).probs(x)
        sv = sv_probs(O.circ_o3km(inst, x))
        r3 = float(np.abs(sv[idx] - pk).max())
        lam = 0.75 * float(np.max(inst["gamma"]))
        r4 = float(np.abs(sv_probs(O.circ_o3pen(inst, x, lam)) - b.sim(lam, st).probs(x)).max())
        good = r1 < 1e-9 and r2 and deg == 2 and r3 < 1e-9 and r4 < 1e-9
        row = dict(size="L4_O3", seed=seed, cost_vs_all_costs_full=r1, feas_bijection=r2, max_degree=deg, o3km_circ_vs_c3_sim=r3,
                   o3pen_circ_vs_sim=r4, PASS=bool(good))
        ok &= good
        out.append(row)
        print(row, flush=True)
    M.save_json(os.path.join(M.HERE, "selftest_m3.json"), dict(all_pass=bool(ok), rows=out))
    print("ALL PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()
