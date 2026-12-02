#!/usr/bin/env python
"""Hardware preparation for the 12-qubit v2 instances (4,2), seeds [0,2,3,5,7]. Everything here is LOCAL
simulation (FakeKingston) plus preparing files; nothing is authenticated or submitted anywhere.

Usage:
    python d2d_hw.py --selftest
    python d2d_hw.py --h1                      # best config in ideal simulation (CVaR 0.1 + INTERP, r=1..4, 2 mixers)
    python d2d_hw.py --h2                      # transpiled cost on FakeKingston
    python d2d_hw.py --h3 [--part seq|exact|pen]   # noisy simulation: unscheduled / ALAP / ALAP+DD
    python d2d_hw.py --h4                      # QPY package + run_ibm.py + QPU time estimate (not submitted)
    python d2d_hw.py --report
    python d2d_hw.py --quick                   # all stages on 2 instances, r=1,2 -> results_hw_quick
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_train as T  # noqa: E402
from d2d_qaoa import log, save_json  # noqa: E402

SIZE = (4, 2)
RS = [1, 2, 3, 4]
PEN_RS = [1, 2, 3]
SEEDS_TRANSPILE = [0, 1, 2, 3, 4]
SHOTS = 4096
MIXERS = ["seq", "exact"]
MIX_LBL = {"seq": "sorozatos gyűrű (rxx·ryy)", "exact": "pontos W-invariáns gyűrű"}
REP_DELAY_S = 250e-6   # default IBM repetition delay (assumption used only in the QPU-time estimate)


# ----------------------------------------------------------------------------
# Circuits
# ----------------------------------------------------------------------------
def ring_hamiltonian():
    """sum over ring edges (0,1),(1,2),(2,0) of XX+YY on 3 qubits, little-endian (qubit q = char 2-q)."""
    from qiskit.quantum_info import SparsePauliOp
    terms = []
    for a, b in [(0, 1), (1, 2), (2, 0)]:
        for pl in "XY":
            lab = ["I"] * 3
            lab[2 - a] = pl
            lab[2 - b] = pl
            terms.append("".join(lab))
    return SparsePauliOp(terms).to_matrix()


_H3 = None


def ring_unitary(beta):
    global _H3
    if _H3 is None:
        _H3 = ring_hamiltonian()
    return expm(-1j * beta * _H3)


def cp_circuit(model, x, mixer):
    """CP-QAOA circuit with numeric angles x=[gammas, betas]; mixer 'seq' (rxx*ryy per edge) or 'exact' (UnitaryGate)."""
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import UnitaryGate
    p, m, n = model["p"], model["m"], model["n"]
    assert m == 2, "exact mixer implemented for registers of 3 qubits"
    r = len(x) // 2
    qc = QuantumCircuit(n)
    for k in range(p):
        D.w_state(qc, [D.qidx(m, k, j) for j in range(m + 1)])
    for l in range(r):
        D.cost_layer(qc, model, float(x[l]))
        b = float(x[r + l])
        for k in range(p):
            qs = [D.qidx(m, k, j) for j in range(m + 1)]
            if mixer == "seq":
                for (a, c) in D.ring_edges(m + 1):
                    qc.rxx(2 * b, qs[a], qs[c])
                    qc.ryy(2 * b, qs[a], qs[c])
            else:
                qc.append(UnitaryGate(ring_unitary(b), label="ringXY"), qs)
    return qc


def penalty_circuit(model, x):
    r = len(x) // 2
    qc, params = D.build_circuit(model, r)
    return qc.assign_parameters(dict(zip(params, [float(v) for v in x])))


def with_measure(qc):
    q = qc.copy()
    q.measure_all()
    return q


# ----------------------------------------------------------------------------
# Backend, transpilation, schedule, success proxy
# ----------------------------------------------------------------------------
_FAKE = None


def get_fake():
    global _FAKE
    if _FAKE is None:
        from qiskit_ibm_runtime.fake_provider import FakeKingston
        _FAKE = FakeKingston()
    return _FAKE


def transpile_seed(qc, seed):
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    return generate_preset_pass_manager(optimization_level=3, backend=get_fake(), seed_transpiler=seed).run(qc)


def transpile_best(qc, seeds=SEEDS_TRANSPILE):
    """Transpile with several seeds, keep the one with the fewest CZ (ties: smaller depth)."""
    best, czs = None, []
    for s in seeds:
        t = transpile_seed(qc, s)
        cz = int(t.count_ops().get("cz", 0))
        czs.append(cz)
        if best is None or (cz, t.depth()) < (best[1], best[2]):
            best = (t, cz, t.depth(), s)
    return best[0], best[1], best[2], best[3], czs


def success_proxy(tqc):
    """Product of (1 - error) over all gates and measurements using the backend's reported error rates.
    Ignores decoherence during idle times (that is what scheduling adds)."""
    tgt = get_fake().target
    prod, n_g = 1.0, 0
    for ci in tqc.data:
        name = ci.operation.name
        if name in ("barrier", "delay") or name not in tgt.operation_names:
            continue
        qs = tuple(tqc.find_bit(q).index for q in ci.qubits)
        props = tgt[name].get(qs)
        if props is not None and props.error is not None:
            prod *= 1.0 - props.error
            n_g += 1
    return prod, n_g


def schedule(tqc, dd):
    """ALAP scheduling (delays on idle qubits); optional dynamical decoupling (X-X). Idle qubits that never get
    a gate are dropped from the delays so that the simulator keeps only the ~12 active qubits."""
    from qiskit.circuit.library import XGate
    from qiskit.converters import circuit_to_dag, dag_to_circuit
    from qiskit.transpiler import PassManager
    from qiskit.transpiler.passes import ALAPScheduleAnalysis, PadDelay, PadDynamicalDecoupling
    tgt = get_fake().target
    passes = [ALAPScheduleAnalysis(target=tgt)]
    passes.append(PadDynamicalDecoupling(target=tgt, dd_sequence=[XGate(), XGate()]) if dd else PadDelay(target=tgt))
    s = PassManager(passes).run(tqc)
    dag = circuit_to_dag(s)
    active = {q for nd in dag.op_nodes() if nd.op.name not in ("delay", "barrier") for q in nd.qargs}
    for nd in list(dag.op_nodes()):
        if nd.op.name == "delay" and nd.qargs[0] not in active:
            dag.remove_op_node(nd)
    out = dag_to_circuit(dag)
    out.metadata = tqc.metadata
    return out


def circuit_duration_s(tqc):
    """ALAP-scheduled duration (seconds) of a transpiled circuit (padded circuit duration, in dt units)."""
    s = schedule(tqc, dd=False)
    dur = s.duration
    if dur is None:
        dur = s.estimate_duration(get_fake().target, unit="dt")
    return float(dur) * get_fake().target.dt


def counts_metrics(model, st, counts):
    idx = np.array([int(k, 2) for k in counts])
    cnt = np.array(list(counts.values()), dtype=float)
    S = cnt.sum()
    feas = model["feas"][idx]
    c = model["truecost"][idx]
    opt = st["opt"]
    nf = cnt[feas].sum()
    nopt = cnt[feas & np.isclose(c, opt)].sum()
    return dict(feasible_raw=float(nf / S), p_opt_raw=float(nopt / S),
                p_opt_post=float(nopt / nf) if nf > 0 else None,
                rel_excess_post=float((cnt[feas] * (c[feas] - opt) / opt).sum() / nf) if nf > 0 else None,
                shots_per_feasible=float(S / nf) if nf > 0 else None)


# ----------------------------------------------------------------------------
# Data helpers
# ----------------------------------------------------------------------------
def load_instances(n=None):
    idata, cdata, qdata = T.load_v2()
    insts = T.instances_of(idata, SIZE, n)
    return idata, cdata, insts


def baselines(idata, cdata, seeds):
    ex = [i["exact"] for i in idata["instances"] if (i["p"], i["m"]) == SIZE and i["seed"] in seeds]
    cc = [c for c in cdata["runs"] if (c["p"], c["m"]) == SIZE and c["seed"] in seeds]
    return dict(rand=float(np.mean([e["p_rand_feasible"] for e in ex])),
                norefuse=float(np.mean([e["p_rand_norefuse"] for e in ex])),
                greedy=float(np.mean([c["greedy_optimal"] for c in cc])),
                g1=float(np.mean([c["greedy_1opt_optimal"] for c in cc])),
                sa=float(np.mean([c["sa_restart_hit_rate"] for c in cc])), n=len(ex))


def rows_of(path):
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as f:
        return json.load(f)["rows"]


# ----------------------------------------------------------------------------
# H1: ideal training (CVaR 0.1, INTERP), both mixers
# ----------------------------------------------------------------------------
def run_h1(out, n_inst, rs):
    idata, _, insts = load_instances(n_inst)
    store = T.Store(os.path.join(out, "h1.json"), dict(objective="cvar0.1", rule="INTERP, maxiter 100*2r, interp(prev)+1 random "
                                                      "(r=1: 2 random)", rs=rs))
    t0 = time.time()
    for idict in insts:
        inst = V.inst_from_json(idict)
        p, m, seed = inst["p"], inst["m"], inst["seed"]
        sim = T.CPSim(inst, idict["exact"])
        f = sim.objective("cvar0.1")
        for mixer in MIXERS:
            exact = mixer == "exact"
            prev = None
            for r in rs:
                rng = np.random.default_rng([seed, p, m, r, 404])
                x0s = ([rng.uniform(0, math.pi, 2 * r) for _ in range(2)] if prev is None
                       else [T.interp_params(prev, r - 1), rng.uniform(0, math.pi, 2 * r)])
                ts = time.time()
                x, fv, nfev, hit = T.cobyla_multi(lambda z: f(sim.probs(z, exact)), x0s, 100 * 2 * r)
                prev = x
                if store.has(p=p, m=m, seed=seed, strategy="cp_" + mixer, objective="cvar0.1", r=r):
                    continue
                row = dict(p=p, m=m, seed=seed, strategy="cp_" + mixer, objective="cvar0.1", r=r, params=list(x),
                           train_obj=fv, nfev=nfev, hit_maxiter=hit, maxiter=100 * 2 * r, train_time=time.time() - ts)
                row.update(sim.metrics(sim.probs(x, exact), (p, m, seed, "h1", mixer, r)))
                store.add(row)
                log(f"[{time.time()-t0:6.1f}s] " + T.fmt_row(row))
    log(f"H1 done in {time.time()-t0:.1f}s")


def h1_params(out, seed, mixer, r):
    for row in rows_of(os.path.join(out, "h1.json")):
        if row["seed"] == seed and row["strategy"] == "cp_" + mixer and row["r"] == r:
            return np.array(row["params"])
    raise KeyError((seed, mixer, r))


def penalty_params(seed, r):
    for row in rows_of(os.path.join(T.HERE, "results_train", "e1_penalty.json")):
        if (row["p"], row["m"]) == SIZE and row["seed"] == seed and row["strategy"] == "pen_full" and row["r"] == r:
            return np.array(row["params"]), row["lam_name"]
    raise KeyError((seed, r))


def penalty_model(inst, lam_name):
    fac = dict(V.LAMBDA_FACTORS)[lam_name]
    gmax = float(inst["gamma"].max())
    return D.build_model(inst, "penalty", lam=gmax + 1 if fac is None else fac * gmax)


# ----------------------------------------------------------------------------
# H2: hardware cost on FakeKingston
# ----------------------------------------------------------------------------
def run_h2(out, n_inst, rs):
    _, _, insts = load_instances(n_inst)
    store = T.Store(os.path.join(out, "h2.json"), dict(backend="FakeKingston", transpile="preset level 3, 5 seeds, fewest CZ",
                                                      seeds=SEEDS_TRANSPILE))
    t0 = time.time()
    for idict in insts:
        inst = V.inst_from_json(idict)
        p, m, seed = inst["p"], inst["m"], inst["seed"]
        model = D.build_model(inst, "cp")
        for mixer in MIXERS:
            for r in rs:
                if store.has(p=p, m=m, seed=seed, strategy="cp_" + mixer, objective="transpile", r=r):
                    continue
                x = h1_params(out, seed, mixer, r)
                qc = with_measure(cp_circuit(model, x, mixer))
                ts = time.time()
                t, cz, depth, bs, czs = transpile_best(qc)
                sp, ng = success_proxy(t)
                row = dict(p=p, m=m, seed=seed, strategy="cp_" + mixer, objective="transpile", r=r, cz=cz, depth=depth,
                           best_seed=bs, cz_all_seeds=czs, success_proxy=sp, n_gates_counted=ng,
                           duration_s=circuit_duration_s(t), transpile_time=time.time() - ts)
                store.add(row)
                log(f"[{time.time()-t0:6.1f}s] seed {seed} {mixer:5s} r={r} CZ={cz} (all {czs}) depth={depth} "
                    f"success~{sp:.3g} dur={row['duration_s']*1e6:.1f}us [{row['transpile_time']:.1f}s]")
    log(f"H2 done in {time.time()-t0:.1f}s")


# ----------------------------------------------------------------------------
# H3: scheduled noise simulation
# ----------------------------------------------------------------------------
def ideal_row(out, strat, seed, r):
    """Ideal (noiseless, exact) result of the same trained parameters."""
    if strat == "pen":
        src, name = os.path.join(T.HERE, "results_train", "e1_penalty.json"), "pen_full"
    else:
        src, name = os.path.join(out, "h1.json"), strat
    for q in rows_of(src):
        if (q["p"], q["m"]) == SIZE and q["seed"] == seed and q["r"] == r and q["strategy"] == name:
            return q
    return None


def run_h3(out, n_inst, rs, pen_rs, part, only_seeds=None):
    from qiskit_aer import AerSimulator
    idata, cdata, insts = load_instances(n_inst)
    if only_seeds:
        insts = [i for i in insts if i["seed"] in only_seeds]
    noisy = AerSimulator.from_backend(get_fake(), method="statevector")
    store = T.Store(os.path.join(out, f"h3_{part}" + ("_s" + "-".join(map(str, only_seeds)) if only_seeds else "") + ".json"), dict(backend="FakeKingston", shots=SHOTS,
                                                              dd="PadDynamicalDecoupling X-X", part=part))
    jobs = []
    if part == "seq":
        jobs = [("cp_seq", r, mode) for r in rs for mode in ("unsched", "alap", "alap_dd")]
    elif part == "exact":
        jobs = [("cp_exact", r, "alap_dd") for r in rs]
    else:
        jobs = [("pen", r, "alap_dd") for r in pen_rs]
    t0 = time.time()
    for idict in insts:
        inst = V.inst_from_json(idict)
        p, m, seed = inst["p"], inst["m"], inst["seed"]
        st = idict["exact"]
        model_cp = D.build_model(inst, "cp")
        cache = {}
        for strat, r, mode in jobs:
            if store.has(p=p, m=m, seed=seed, strategy=strat, objective=mode, r=r):
                continue
            if (strat, r) not in cache:
                if strat == "pen":
                    x, lam_name = penalty_params(seed, r)
                    model = penalty_model(inst, lam_name)
                    qc = penalty_circuit(model, x)
                else:
                    x = h1_params(out, seed, strat[3:], r)
                    qc = cp_circuit(model_cp, x, strat[3:])
                cache[(strat, r)] = transpile_best(with_measure(qc)) + (x,)
            t, cz, depth, bs, czs, x = cache[(strat, r)]
            circ = t if mode == "unsched" else schedule(t, dd=(mode == "alap_dd"))
            ts = time.time()
            counts = noisy.run(circ, shots=SHOTS, seed_simulator=T.seed_of("h3", p, m, seed, strat, mode, r)).result().get_counts()
            mt = counts_metrics(model_cp, st, counts)
            row = dict(p=p, m=m, seed=seed, strategy=strat, objective=mode, r=r, cz=cz, depth=depth, best_seed=bs,
                       sim_time=time.time() - ts, nfev=0, hit_maxiter=False, train_time=0.0,
                       duration_s=circuit_duration_s(t))
            row.update(mt)
            ideal = ideal_row(out, strat, seed, r)
            if ideal:
                row["ideal_p_opt_exact"] = ideal["p_opt_exact"]
                row["ideal_feasible_exact"] = ideal.get("feasible_exact")
            store.add(row)
            log(f"[{time.time()-t0:6.1f}s] seed {seed} {strat:8s} {mode:7s} r={r} CZ={cz} feas={mt['feasible_raw']:.3f} "
                f"Popt={mt['p_opt_raw']:.4f} post={mt['p_opt_post'] if mt['p_opt_post'] is None else round(mt['p_opt_post'], 4)} "
                f"[{row['sim_time']:.1f}s]")
    log(f"H3 ({part}) done in {time.time()-t0:.1f}s")


# ----------------------------------------------------------------------------
# H4: package
# ----------------------------------------------------------------------------
def best_config(out):
    """Best CP configuration by noisy post-selected P(opt | feasible), scheduled + DD, mean over instances."""
    import glob
    rows = [r for f in sorted(glob.glob(os.path.join(out, "h3_*.json"))) for r in rows_of(f) if r["strategy"] != "pen"
            if r["objective"] == "alap_dd" and r["p_opt_post"] is not None]
    sc = {}
    for r in rows:
        sc.setdefault((r["strategy"], r["r"]), []).append(r["p_opt_post"])
    ranked = sorted(((np.mean(v), k) for k, v in sc.items()), reverse=True)
    return ranked


RUN_IBM = r'''#!/usr/bin/env python
"""run_ibm.py: a d2d_hw.py által előkészített áramkörök beküldése az IBM valódi ibm_kingston gépére, majd az
eredmények kiértékelése. EZT A FÁJLT TE FUTTATOD; a d2d_hw.py semmit nem küldött be és nem is jelentkezett be sehova.

=== Az IBM-fiók egyszeri elmentése (a token NEM kerül ebbe a fájlba) ===
1) Az IBM Quantum Platformon (https://quantum.cloud.ibm.com) másold ki az API-kulcsodat és a példányod (instance)
   CRN-jét.
2) Egyszer futtasd le egy Python-konzolban (a kulcs a ~/.qiskit/qiskit-ibm.json fájlba kerül):
       from qiskit_ibm_runtime import QiskitRuntimeService
       QiskitRuntimeService.save_account(channel="ibm_quantum_platform", token="<API-KULCS>",
                                         instance="<CRN>", set_as_default=True, overwrite=True)
   Ezután ez a szkript a QiskitRuntimeService() hívással automatikusan betölti. Alternatíva: az
   QISKIT_IBM_TOKEN és QISKIT_IBM_INSTANCE környezeti változók beállítása.
3) A hívások költségeket / QPU-időt használnak a példányod keretéből; előbb nézd meg a keretedet.

=== Használat ===
    python run_ibm.py                 # csak az átfordítás és a statisztika, NEM küld be semmit (alapértelmezés)
    python run_ibm.py --submit        # átfordítás a valódi ibm_kingston-ra és EGY SamplerV2 job beküldése (QPU-időt használ!)
    python run_ibm.py --fetch JOB_ID  # a counts letöltése és a mérőszámok (mint a d2d_hw.py H3 részében)

Beállítások a küldéskor: dinamikus szétcsatolás (DD, XpXm) és kapu-twirling bekapcsolva, 4096 minta áramköronként.
"""
import argparse
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BACKEND = "ibm_kingston"
SHOTS = 4096
SEED_TRANSPILER = 42


def load_package():
    from qiskit import qpy
    with open(os.path.join(HERE, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    circuits = []
    for c in meta["circuits"]:
        with open(os.path.join(HERE, "qpy", c["logical_file"]), "rb") as fh:
            circuits.append(qpy.load(fh)[0])
    return meta, circuits


def assignment_cost(inst, a):
    p, m = inst["p"], inst["m"]
    beta, gamma = np.array(inst["beta"]), np.array(inst["gamma"])
    c = 0.0
    for k in range(p):
        if a[k] == m:
            c += gamma[k]
            continue
        for l in range(p):
            if l != k and a[l] == a[k]:
                c += beta[k, l, a[k]]
    return c


def metrics_from_counts(inst, counts):
    """Bitstring (Qiskit little-endian: rightmost char = qubit 0); qubit k*(m+1)+j is 'pair k uses option j'."""
    p, m = inst["p"], inst["m"]
    opt = inst["opt"]
    S = nf = nopt = 0.0
    excess = 0.0
    for key, n in counts.items():
        bits = [int(ch) for ch in key.replace(" ", "")[::-1]]
        S += n
        regs = [bits[k * (m + 1):(k + 1) * (m + 1)] for k in range(p)]
        if all(sum(rg) == 1 for rg in regs):
            a = [rg.index(1) for rg in regs]
            c = assignment_cost(inst, a)
            nf += n
            nopt += n * (abs(c - opt) < 1e-9)
            excess += n * (c - opt) / opt
    return dict(feasible_raw=nf / S, p_opt_raw=nopt / S, p_opt_post=(nopt / nf) if nf else None,
                rel_excess_post=(excess / nf) if nf else None, shots_per_feasible=(S / nf) if nf else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", metavar="JOB_ID")
    ap.add_argument("--submit", action="store_true", help="tényleges beküldés; enélkül csak átfordít")
    args = ap.parse_args()
    from qiskit_ibm_runtime import QiskitRuntimeService
    meta, circuits = load_package()
    service = QiskitRuntimeService()          # a mentett fiókból / környezeti változókból tölt, token nincs a fájlban
    if args.fetch:
        result = service.job(args.fetch).result()
        by_key = {}
        for c, pub in zip(meta["circuits"], result):
            counts = pub.data.meas.get_counts()
            mt = metrics_from_counts(meta["instances"][str(c["seed"])], counts)
            by_key.setdefault((c["variant"], c["r"]), []).append(mt)
            print(c["name"], {k: (round(v, 4) if v is not None else None) for k, v in mt.items()})
        print("\n=== átlag a példányokon (változat, r) ===")
        for (variant, r), lst in sorted(by_key.items()):
            avg = {k: np.mean([x[k] for x in lst if x[k] is not None]) for k in lst[0]}
            print(variant, "r =", r, {k: round(float(v), 4) for k, v in avg.items()})
        return
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    backend = service.backend(BACKEND)
    pm = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=SEED_TRANSPILER)
    isa = pm.run(circuits)        # újrafordítás a VALÓDI ibm_kingston aktuális kalibrációjára
    for c, t in zip(meta["circuits"], isa):
        print(c["name"], "CZ:", t.count_ops().get("cz", 0), "mélység:", t.depth())
    if not args.submit:
        print("\nNem küldtem be semmit. A tényleges beküldéshez: python run_ibm.py --submit")
        return
    from qiskit_ibm_runtime import SamplerV2
    # Job mód: egyetlen job mind a 15 áramkörrel; minden csomagban (az ingyenes Open Planben is) elérhető.
    sampler = SamplerV2(mode=backend)
    sampler.options.default_shots = SHOTS
    sampler.options.dynamical_decoupling.enable = True
    sampler.options.dynamical_decoupling.sequence_type = "XpXm"
    sampler.options.twirling.enable_gates = True
    sampler.options.twirling.num_randomizations = "auto"
    job = sampler.run([(t,) for t in isa], shots=SHOTS)
    print("JOB ID:", job.job_id())
    print("A counts letöltése később:  python run_ibm.py --fetch", job.job_id())


if __name__ == "__main__":
    main()
'''


def run_h4(out, n_inst):
    from qiskit import qpy
    idata, cdata, insts = load_instances(n_inst)
    ranked = best_config(out)
    assert ranked, "run --h3 first (seq and exact)"
    (score, (strat, r_best)) = ranked[0]
    log("ranking by noisy post-selected P(opt|feasible), ALAP+DD:", [(round(s, 4), k) for s, k in ranked])
    rmax = max(r for _, (_, r) in ranked)
    r_nb = r_best + 1 if r_best < rmax else r_best - 1
    cp_rs = sorted({r_best, r_nb})
    pen_rs = sorted({min(r, 3) for r in cp_rs})
    mixer = strat[3:]
    qdir = os.path.join(out, "qpy")
    os.makedirs(qdir, exist_ok=True)
    circuits_meta, inst_meta, durs = [], {}, []
    for idict in insts:
        inst = V.inst_from_json(idict)
        seed = inst["seed"]
        inst_meta[str(seed)] = dict(p=inst["p"], m=inst["m"], beta=inst["beta"].tolist(), gamma=inst["gamma"].tolist(),
                                    opt=idict["exact"]["opt"])
        model = D.build_model(inst, "cp")
        for variant, rs in (("cp_" + mixer, cp_rs), ("pen", pen_rs)):
            for r in rs:
                if variant == "pen":
                    x, lam_name = penalty_params(seed, r)
                    qc = with_measure(penalty_circuit(penalty_model(inst, lam_name), x))
                else:
                    x = h1_params(out, seed, mixer, r)
                    qc = with_measure(cp_circuit(model, x, mixer))
                t, cz, depth, bs, czs = transpile_best(qc)
                name = f"{variant}_r{r}_seed{seed}"
                with open(os.path.join(qdir, f"logical_{name}.qpy"), "wb") as fh:
                    qpy.dump(qc, fh)
                with open(os.path.join(qdir, f"isa_kingston_fake_{name}.qpy"), "wb") as fh:
                    qpy.dump(t, fh)
                d = circuit_duration_s(t)
                durs.append(d)
                circuits_meta.append(dict(name=name, variant=variant, r=r, seed=seed, cz=cz, depth=depth,
                                          duration_s=d, logical_file=f"logical_{name}.qpy",
                                          isa_file=f"isa_kingston_fake_{name}.qpy"))
    shot_time = sum((d + REP_DELAY_S) * SHOTS for d in durs)
    est = dict(n_circuits=len(durs), shots=SHOTS, rep_delay_s=REP_DELAY_S,
               mean_circuit_duration_us=float(np.mean(durs) * 1e6), max_circuit_duration_us=float(np.max(durs) * 1e6),
               pure_shot_time_s=shot_time, jobs_in_10min_pure_shot_time=float(600.0 / shot_time),
               note="ESTIMATE: shots x (scheduled circuit duration + 250 us rep delay), summed over circuits. Excludes "
                    "per-circuit loading/compilation overhead, twirling randomization overhead and the real device's "
                    "different (usually longer) durations; the real billed QPU time is typically higher.")
    meta = dict(backend_target="ibm_kingston", chosen=dict(strategy=strat, r=r_best, neighbour_r=r_nb,
                                                           score_p_opt_post=float(score)),
                ranking=[(float(s), k) for s, k in ranked], circuits=circuits_meta, instances=inst_meta,
                qpu_time_estimate=est)
    save_json(os.path.join(out, "package_meta.json"), meta)
    with open(os.path.join(out, "run_ibm.py"), "w", encoding="utf-8") as fh:
        fh.write(RUN_IBM)
    compile(RUN_IBM, "run_ibm.py", "exec")   # syntax check only (no import, no network, no account)
    log(f"H4 package: {len(circuits_meta)} circuits, chosen {strat} r={r_best} (neighbour r={r_nb}); QPU time estimate "
        f"{shot_time:.1f} s per job (pure shots), {600/shot_time:.1f} jobs per 10 min")
    return meta


# ----------------------------------------------------------------------------
# Self-test
# ----------------------------------------------------------------------------
def tv_distance(counts, probs_by_key):
    S = sum(counts.values())
    keys = set(counts) | set(probs_by_key)
    return 0.5 * sum(abs(counts.get(k, 0) / S - probs_by_key.get(k, 0.0)) for k in keys)


def selftest():
    from qiskit_aer import AerSimulator
    from qiskit import qpy
    import io
    idata, cdata, insts = load_instances(1)
    idict = insts[0]
    inst = V.inst_from_json(idict)
    sim = T.CPSim(inst, idict["exact"])
    model = D.build_model(inst, "cp")
    aer = AerSimulator(method="statevector")
    rng = np.random.default_rng(11)
    x = rng.uniform(0, 2 * math.pi, 4)           # r = 2
    # 1) exact-mixer UnitaryGate circuit == CPSim(exact); sequential circuit == CPSim(seq)
    for mixer in MIXERS:
        qc = cp_circuit(model, x, mixer)
        qc.save_probabilities()
        from qiskit import transpile
        pr = np.asarray(aer.run(transpile(qc, aer)).result().data(0)["probabilities"])
        ref = sim.probs(x, exact=(mixer == "exact"))
        assert abs(pr[~model["feas"]].sum()) < 1e-9
        assert np.abs(pr[sim.bit_index] - ref).max() < 1e-9, (mixer, np.abs(pr[sim.bit_index] - ref).max())
    log("selftest 1 OK: UnitaryGate (exact) and rxx*ryy (sequential) circuits == CPSim, max diff < 1e-9")
    # 2) scheduling does not change the noiseless result (ALAP and ALAP+DD), transpiled for FakeKingston
    clean = AerSimulator()
    for mixer in MIXERS:
        qc = with_measure(cp_circuit(model, x, mixer))
        t = transpile_seed(qc, 0)
        ref = sim.probs(x, exact=(mixer == "exact"))
        ref_by_key = {format(int(sim.bit_index[i]), f"0{model['n']}b"): float(ref[i]) for i in range(len(ref))}
        for dd in (False, True):
            s = schedule(t, dd=dd)
            assert any(ci.operation.name == "delay" for ci in s.data)
            if dd:
                assert s.count_ops().get("x", 0) > t.count_ops().get("x", 0), "DD pulses expected"
            counts = clean.run(s, shots=100000, seed_simulator=1).result().get_counts()
            tv = tv_distance(counts, ref_by_key)
            assert tv < 0.03, (mixer, dd, tv)
        log(f"selftest 2 OK ({mixer}): noiseless ALAP / ALAP+DD circuits match the ideal distribution (TV < 0.03, 1e5 shots)")
    # 3) QPY round trip (logical circuit with UnitaryGate, transpiled circuit)
    for qc0 in (with_measure(cp_circuit(model, x, "exact")), transpile_seed(with_measure(cp_circuit(model, x, "seq")), 0)):
        buf = io.BytesIO()
        qpy.dump(qc0, buf)
        buf.seek(0)
        back = qpy.load(buf)[0]
        assert back.count_ops() == qc0.count_ops() and back.num_qubits == qc0.num_qubits
        if "unitary" not in qc0.count_ops():
            assert back == qc0
        else:
            ua = [ci.operation.to_matrix() for ci in qc0.data if ci.operation.name == "unitary"]
            ub = [ci.operation.to_matrix() for ci in back.data if ci.operation.name == "unitary"]
            assert all(np.allclose(a, b) for a, b in zip(ua, ub))
    log("selftest 3 OK: QPY round trip (UnitaryGate circuit and transpiled circuit)")
    # 4) SamplerV2 options used by run_ibm.py exist (local objects only, no network, no account)
    from qiskit_ibm_runtime.options import SamplerOptions
    o = SamplerOptions()
    o.default_shots = SHOTS
    o.dynamical_decoupling.enable = True
    o.dynamical_decoupling.sequence_type = "XpXm"
    o.twirling.enable_gates = True
    o.twirling.num_randomizations = "auto"
    log("selftest 4 OK: SamplerV2 options (DD XpXm, gate twirling) accepted locally")
    log("HW SELFTESTS PASSED")


# ----------------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------------
H3_LBL = {("cp_seq", "unsched"): "KM sorozatos, ütemezetlen", ("cp_seq", "alap"): "KM sorozatos, ALAP",
          ("cp_seq", "alap_dd"): "KM sorozatos, ALAP+DD", ("cp_exact", "alap_dd"): "KM pontos keverő, ALAP+DD",
          ("pen", "alap_dd"): "Büntetőtagos CVaR 0,1, ALAP+DD"}
H3_STYLE = {("cp_seq", "unsched"): ("#2a78d6", ":", "o"), ("cp_seq", "alap"): ("#2a78d6", "--", "s"),
            ("cp_seq", "alap_dd"): ("#2a78d6", "-", "^"), ("cp_exact", "alap_dd"): ("#eb6834", "-", "D"),
            ("pen", "alap_dd"): ("#008300", "-", "x")}


def ms(v):
    v = np.asarray([x for x in v if x is not None], dtype=float)
    if len(v) == 0:
        return "n/a"
    return f"{v.mean():.4f} ± {v.std(ddof=1) if len(v) > 1 else 0:.4f}"


def msi(v):
    v = np.asarray(v, dtype=float)
    return f"{v.mean():.1f} ± {v.std(ddof=1) if len(v) > 1 else 0:.1f}"


def make_report(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    idata, cdata, _ = T.load_v2()
    h1 = rows_of(os.path.join(out, "h1.json"))
    h2 = rows_of(os.path.join(out, "h2.json"))
    import glob
    h3 = sum((rows_of(f) for f in sorted(glob.glob(os.path.join(out, "h3_*.json")))), [])
    seeds = sorted({r["seed"] for r in h1})
    b = baselines(idata, cdata, seeds)
    L = ["# Hardverelőkészítés: 12 qubites v2 példányok, (4,2), seedek " + str(seeds) + "\n",
         "Minden itt helyi szimuláció (FakeKingston, 156 qubit, heavy-hex); semmit nem küldtünk be IBM-hez. "
         "Átlag ± szórás (ddof=1) a példányokon. KM = kényszermegőrző.\n", "## Alapvonalak\n",
         "| véletlen érvényes P(opt) | véletlen elutasítás nélkül P(opt) | mohó megoldott | mohó+1-opt megoldott | SA találati arány |",
         "|---|---|---|---|---|",
         f"| {b['rand']:.4f} | {b['norefuse']:.4f} | {b['greedy']:.2f} | {b['g1']:.2f} | {b['sa']:.2f} |"]
    L.append("\n## H1: ideális szimuláció (CVaR 0,1 + INTERP)\n")
    L.append("| keverő | r | P(opt) pontos | érvényes | P(opt ∣ érvényes) | átl. rel. többletköltség | nfev | maxiter elérve |")
    L.append("|---|---|---|---|---|---|---|---|")
    for mixer in MIXERS:
        for r in sorted({x["r"] for x in h1}):
            g = [x for x in h1 if x["strategy"] == "cp_" + mixer and x["r"] == r]
            if g:
                L.append(f"| {MIX_LBL[mixer]} | {r} | {ms([x['p_opt_exact'] for x in g])} | {ms([x['feasible_exact'] for x in g])} | "
                         f"{ms([x['p_opt_given_feasible_exact'] for x in g])} | {ms([x['mean_rel_excess_exact'] for x in g])} | "
                         f"{np.mean([x['nfev'] for x in g]):.0f} | {sum(x['hit_maxiter'] for x in g)}/{len(g)} |")
    if h2:
        L.append("\n## H2: FakeKingston-ra fordított áramkörök (5 transzpiler-seed közül a legkevesebb CZ)\n")
        L.append("| keverő | r | CZ | mélység | időtartam [µs] | sikervalószínűség-becslés (kapuk+kiolvasás) |")
        L.append("|---|---|---|---|---|---|")
        for mixer in MIXERS:
            for r in sorted({x["r"] for x in h2}):
                g = [x for x in h2 if x["strategy"] == "cp_" + mixer and x["r"] == r]
                if g:
                    L.append(f"| {MIX_LBL[mixer]} | {r} | {msi([x['cz'] for x in g])} | "
                             f"{msi([x['depth'] for x in g])} | "
                             f"{ms([x['duration_s']*1e6 for x in g])} | {ms([x['success_proxy'] for x in g])} |")
        L.append("\nA sikerbecslés a kapuhibák és a kiolvasási hibák szorzata a backend jelentett értékeiből; "
                 "az üresjárati dekoherenciát nem tartalmazza (az az ütemezett H3 szimulációban jelenik meg).")
    if h3:
        L.append("\n## H3: zajos szimuláció, FakeKingston (4096 minta)\n")
        L.append("Nyers = az összes mintára; utószűrt = csak érvényes mintákon. 1/érvényes = a szűrés várható mintaköltsége.\n")
        L.append("| stratégia | mód | r | érvényes (nyers) | P(opt) nyers | P(opt ∣ érvényes) utószűrt | átl. rel. többletköltség utószűrt | 1/érvényes | ideális P(opt) | CZ |")
        L.append("|---|---|---|---|---|---|---|---|---|---|")
        for key in H3_LBL:
            for r in sorted({x["r"] for x in h3 if (x["strategy"], x["objective"]) == key}):
                g = [x for x in h3 if (x["strategy"], x["objective"]) == key and x["r"] == r]
                L.append(f"| {H3_LBL[key]} | {key[1]} | {r} | {ms([x['feasible_raw'] for x in g])} | {ms([x['p_opt_raw'] for x in g])} | "
                         f"{ms([x['p_opt_post'] for x in g])} | {ms([x['rel_excess_post'] for x in g])} | "
                         f"{ms([x['shots_per_feasible'] for x in g])} | {ms([x.get('ideal_p_opt_exact') for x in g])} | "
                         f"{np.mean([x['cz'] for x in g]):.0f} |")
    meta_path = os.path.join(out, "package_meta.json")
    if os.path.exists(meta_path):
        with open(meta_path, encoding="utf-8") as f:
            meta = json.load(f)
        e = meta["qpu_time_estimate"]
        L.append("\n## H4: beküldésre kész csomag (NEM küldtük be)\n")
        L.append(f"Választott konfiguráció: **{meta['chosen']['strategy']}**, r = {meta['chosen']['r']} (szomszéd r = "
                 f"{meta['chosen']['neighbour_r']}), zajos utószűrt P(opt ∣ érvényes) = {meta['chosen']['score_p_opt_post']:.4f} "
                 "(ALAP+DD szimuláció). A rangsor: " + ", ".join(f"{k[0]} r={k[1]}: {s:.4f}" for s, k in meta["ranking"]) + ".\n")
        L.append(f"{e['n_circuits']} áramkör, {e['shots']} minta/áramkör. **BECSLÉS** a QPU-időre: {e['pure_shot_time_s']:.1f} s "
                 f"tiszta mintavételi idő egy jobra (átlagos áramköridő {e['mean_circuit_duration_us']:.1f} µs, "
                 f"+{e['rep_delay_s']*1e6:.0f} µs ismétlési késleltetés), azaz kb. {e['jobs_in_10min_pure_shot_time']:.1f} ilyen job fér 10 percbe. "
                 "Nem tartalmazza az áramkörönkénti betöltési/fordítási többletet, a twirling többletét és a valódi gép eltérő "
                 "időzítését; a számlázott QPU-idő jellemzően nagyobb.")
    with open(os.path.join(out, "eredmenyek_hw.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")

    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": D.GRID, "text.color": D.INK,
                         "axes.labelcolor": D.INK2, "xtick.color": D.INK2, "ytick.color": D.INK2})
    if h3:
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), facecolor=D.SURF)
        for ax, (key, title) in zip(axes, [("p_opt_raw", "P(opt), nyers (minden minta)"),
                                           ("p_opt_post", "P(opt ∣ érvényes), utószűrt")]):
            ax.set_facecolor(D.SURF)
            for k, (col, ls, mk) in H3_STYLE.items():
                rr = sorted({x["r"] for x in h3 if (x["strategy"], x["objective"]) == k})
                if rr:
                    mu = [np.mean([x[key] for x in h3 if (x["strategy"], x["objective"]) == k and x["r"] == r and x[key] is not None]) for r in rr]
                    ax.plot(rr, np.maximum(mu, 1e-5), color=col, ls=ls, marker=mk, lw=1.6, ms=5)
            for mixer, col in (("seq", "#6a6a66"), ("exact", "#c98500")):
                rr = sorted({x["r"] for x in h1})
                ax.plot(rr, [np.mean([x["p_opt_exact"] for x in h1 if x["strategy"] == "cp_" + mixer and x["r"] == r]) for r in rr],
                        color=col, ls="-.", lw=1.0, marker=".")
            ax.axhline(b["rand"], color=D.INK, ls="--", lw=1.3)
            ax.axhline(b["norefuse"], color=D.INK, ls=":", lw=1.3)
            ax.set_yscale("log")
            ax.set_xlabel("rétegszám r")
            ax.set_title(title, fontsize=10, color=D.INK)
            ax.grid(color=D.GRID, lw=0.8)
            ax.set_axisbelow(True)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
        hs = [Line2D([], [], color=c, ls=l, marker=m, label=H3_LBL[k]) for k, (c, l, m) in H3_STYLE.items()]
        hs += [Line2D([], [], color="#6a6a66", ls="-.", label="ideális, sorozatos keverő"),
               Line2D([], [], color="#c98500", ls="-.", label="ideális, pontos keverő"),
               Line2D([], [], color=D.INK, ls="--", label="véletlen érvényes"),
               Line2D([], [], color=D.INK, ls=":", label="véletlen elutasítás nélkül")]
        fig.legend(handles=hs, loc="upper center", ncol=3, frameon=False, fontsize=8)
        fig.tight_layout(rect=(0, 0, 1, 0.78))
        fig.savefig(os.path.join(out, "zajos_utemezes.png"), dpi=160, facecolor=D.SURF)
        plt.close(fig)
    if h2:
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), facecolor=D.SURF)
        for ax, (key, title, log_) in zip(axes, [("cz", "CZ-kapuk száma (FakeKingston)", False),
                                                  ("success_proxy", "Sikervalószínűség-becslés (kapu+kiolvasás hibák)", True)]):
            ax.set_facecolor(D.SURF)
            for mixer, col in (("seq", "#2a78d6"), ("exact", "#eb6834")):
                rr = sorted({x["r"] for x in h2})
                mu = [np.mean([x[key] for x in h2 if x["strategy"] == "cp_" + mixer and x["r"] == r]) for r in rr]
                sd = [np.std([x[key] for x in h2 if x["strategy"] == "cp_" + mixer and x["r"] == r], ddof=1) if len(h2) > 1 else 0 for r in rr]
                ax.errorbar(rr, mu, yerr=sd, color=col, marker="o", lw=1.6, capsize=3, label=MIX_LBL[mixer])
            if log_:
                ax.set_yscale("log")
            ax.set_xlabel("rétegszám r")
            ax.set_title(title, fontsize=10, color=D.INK)
            ax.grid(color=D.GRID, lw=0.8)
            ax.set_axisbelow(True)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
        axes[0].legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(out, "hardver_koltseg.png"), dpi=160, facecolor=D.SURF)
        plt.close(fig)
    log("hw report written to", out)


def main():
    ap = argparse.ArgumentParser()
    for a in ("selftest", "h1", "h2", "h3", "h4", "report", "quick"):
        ap.add_argument("--" + a, action="store_true")
    ap.add_argument("--part", default="all", help="h3: seq|exact|pen|all")
    ap.add_argument("--seeds", default=None, help="h3: comma separated instance seeds (parallel workers)")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = args.out or os.path.join(HERE, "results_hw_quick" if args.quick else "results_hw")
    os.makedirs(out, exist_ok=True)
    if args.selftest:
        selftest()
        return
    if args.quick:
        selftest()
        n, rs, prs = 2, [1, 2], [1, 2]
        run_h1(out, n, rs)
        run_h2(out, n, rs)
        for part in ("seq", "exact", "pen"):
            run_h3(out, n, rs, prs, part)
        run_h4(out, n)
        make_report(out)
        return
    if args.h1:
        run_h1(out, 5, RS)
    if args.h2:
        run_h2(out, 5, RS)
    if args.h3:
        for part in (("seq", "exact", "pen") if args.part == "all" else (args.part,)):
            run_h3(out, 5, RS, PEN_RS, part, [int(v) for v in args.seeds.split(',')] if args.seeds else None)
    if args.h4:
        run_h4(out, 5)
    if args.report:
        make_report(out)
    if not any([args.h1, args.h2, args.h3, args.h4, args.report]):
        ap.error("choose --selftest --h1 --h2 --h3 --h4 --report or --quick")


if __name__ == "__main__":
    main()
