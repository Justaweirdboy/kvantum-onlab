#!/usr/bin/env python
"""calib_hw5_noisy.py: a zajos szimuláció kalibrálása a 6. kingstoni futás (hw5) mért értékeihez.

Ugyanaz a zajos módszer, mint a results_lambda/lambda_noisy.py-ban (az onnan IMPORTÁLT függvényekkel; a lambda_noisy.py nem módosul,
a naplója/JSON-ja nem érintett): FakeKingston density_matrix, ALAP, DD nélkül, 4096 minta, ugyanaz a gyűrű, elrendezés és fordítási szabály
(10 fordítómag, a legkevesebb CZ). A seed-szabály ugyanaz (crc32 a T.seed_of-fal), de a címke "calibhw5".
Példányok: a hw5 10 új példánya (1022, 1026, 1029, 1031, 1032, 1033, 1035, 1036, 1037, 1038). Áramkörök: KM r = 3 (projekt-rámpa) és
pen r = 3, lambda = 2 gmax (projekt-rámpa); a logikai áramkörök egyeznek a results_hw5/hw/qpy fájlokkal (ellenőrzi).
Mért oldal: results_hw5/hw/runs/submit_20261124_150528/result_J6_newinst12__dc2pj9ts2omc738cdalg.json, nyers countsból.
Korrekciós szorzó: c = a hw5 mért 10-példányos átlag / a szimulált 10-példányos átlag; mennyiségenként (érvényes arány, utószűrt P(opt))
és módszerenként (KM, pen). Nem használ hardvert, hálózatot, hitelesítést. Checkpoint: calib_hw5_noisy.json (folytatható).

    python results_hw6/calib_hw5_noisy.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "results_lambda"))
sys.dont_write_bytecode = True
import json  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import lambda_noisy as LN  # noqa: E402  (csak importálás: semmit nem ír, a main() nem fut)

V3, T, H = LN.V3, LN.T, LN.H
JSON, MD, LOG = (os.path.join(HERE, f"calib_hw5_noisy.{e}") for e in ("json", "md", "log"))
SEEDS = [1022, 1026, 1029, 1031, 1032, 1033, 1035, 1036, 1037, 1038]
HW5_RESULT = os.path.join(ROOT, "results_hw5", "hw", "runs", "submit_20261124_150528", "result_J6_newinst12__dc2pj9ts2omc738cdalg.json")
HW5_QPY = os.path.join(ROOT, "results_hw5", "hw", "qpy")
LABEL = "calibhw5"
METHODS = {"KM": ("cp_seq", "KM r3"), "pen": ("pen", "pen r3 λ=2γmax")}


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(s + "\n")


def run_one(ctx, cfg, idict):
    inst = LN.make_inst(idict)
    st = idict["exact"]
    qc, x = LN.logical(cfg, inst)
    t12, bs, czs = V3.transpile_pinned_all(qc, ctx.tgt12, ctx.lay["layout"])
    ideal = LN.ideal_metrics(cfg, inst, st, x)
    full = V3.embed(t12, ctx.lay["ring"], ctx.tgt.num_qubits)
    circ = H.schedule(full, dd=False)
    sd = T.seed_of(LABEL, inst["seed"], cfg["label"], cfg["r"], "dd0")
    ts = time.time()
    counts = ctx.noisy.run(circ, shots=LN.SHOTS, seed_simulator=sd).result().get_counts()
    mt = LN.metrics_from_counts(inst, counts)
    return dict(seed=inst["seed"], label=cfg["label"], cz=min(czs), best_seed=bs, depth=int(t12.depth()), seed_simulator=sd,
                feasible=mt["feasible"], p_opt_raw=mt["p_opt_raw"], p_opt_post=mt["p_opt_post"], n_feasible=mt["n_feasible"], n_opt=mt["n_opt"],
                ideal_feasible=ideal["feasible"], ideal_p_opt=ideal["p_opt"], ideal_post=ideal["p_opt_given_feasible"], sim_time=time.time() - ts)


def check_qpy(cfgs, insts):
    """A logikai áramkörök egyeznek a hw5 csomag QPY-ival (QuantumCircuit ==)."""
    from qiskit import qpy
    out = []
    for idict in insts:
        for key, (method, label) in METHODS.items():
            cfg = cfgs[label]
            qc, _ = LN.logical(cfg, LN.make_inst(idict))
            with open(os.path.join(HW5_QPY, f"logical_{method}_r3_seed{idict['seed']}.qpy"), "rb") as fh:
                ref = qpy.load(fh)[0]
            ok = qc == ref
            out.append(dict(seed=idict["seed"], method=key, equal=bool(ok)))
            assert ok, f"a {method} r3 seed {idict['seed']} logikai áramkör NEM egyezik a hw5 QPY-val"
    return out


def hw5_measured():
    sys.path.insert(0, os.path.join(HERE, "hw"))
    import importlib.util
    spec = importlib.util.spec_from_file_location("rh6_calib", os.path.join(HERE, "hw", "run_ibm_hw6.py"))
    R = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(R)
    meta5 = json.load(open(os.path.join(ROOT, "results_hw5", "hw", "package_meta.json"), encoding="utf-8"))
    d = json.load(open(HW5_RESULT, encoding="utf-8"))
    out = {}
    for c in d["circuits"]:
        cm = meta5["circuits"][c["name"]]
        if cm["kind"] != "qaoa" or cm["seed"] not in SEEDS:
            continue
        m = R.metrics_from_counts(meta5["instances"][cm["inst"]], c["counts"], cm["p"], cm["m"])
        out[(cm["config"], cm["seed"])] = dict(feasible=m["feasible_raw"], p_opt_raw=m["p_opt_raw"], p_opt_post=m["p_opt_post"])
    return out, d.get("job_id")


def main():
    V3.set_low_priority()
    allcfg = {c["label"]: c for c in LN.build_configs()}
    cfgs = {label: allcfg[label] for _, label in METHODS.values()}
    idata = V3.load_instances(LN.DATA)
    by = {i["seed"]: i for i in V3.insts_of(idata, LN.SIZE, "test")}
    insts = [by[s] for s in SEEDS]
    log(f"=== calib_hw5_noisy: {len(SEEDS)} példány x {len(cfgs)} áramkör, {LN.SHOTS} minta ===")
    qchk = check_qpy(cfgs, insts)
    log(f"a logikai áramkörök egyeznek a results_hw5/hw/qpy fájlokkal ({len(qchk)}/{len(qchk)}, QuantumCircuit ==)")
    meas, job = hw5_measured()
    assert len(meas) == 20, len(meas)
    ctx = LN.Ctx()
    rows = []
    if os.path.exists(JSON):
        rows = json.load(open(JSON, encoding="utf-8"))["rows"]
    done = {(r["seed"], r["label"]) for r in rows}
    t0 = time.time()
    for idict in insts:
        for _, label in METHODS.values():
            if (idict["seed"], label) in done:
                continue
            row = run_one(ctx, cfgs[label], idict)
            rows.append(row)
            done.add((idict["seed"], label))
            V3.save_json(JSON, dict(rows=rows))
            log(f"[{time.time() - t0:6.0f}s] {len(done)}/20 seed {row['seed']} {label:16s} CZ={row['cz']} feas={row['feasible']:.3f} "
                f"post={row['p_opt_post']:.4f} [{row['sim_time']:.0f}s]")
    z0 = lambda v: 0.0 if v is None else float(v)   # noqa: E731
    mult = {}
    for key, (method, label) in METHODS.items():
        sim = {q: np.array([z0(next(r[q] for r in rows if r["seed"] == s and r["label"] == label)) for s in SEEDS]) for q in ("feasible", "p_opt_raw", "p_opt_post")}
        hw = {q: np.array([z0(meas[(method, s)][q]) for s in SEEDS]) for q in sim}
        mult[key] = {q: dict(hw5_measured_mean=float(hw[q].mean()), sim_mean=float(sim[q].mean()), c=float(hw[q].mean() / sim[q].mean()),
                             sim_sd=float(sim[q].std(ddof=1)), hw_sd=float(hw[q].std(ddof=1))) for q in sim}
    meta = dict(backend="FakeKingston density_matrix, ALAP, DD off", shots=LN.SHOTS, seeds=SEEDS, label=LABEL, hw5_result=os.path.relpath(HW5_RESULT, ROOT),
                hw5_job_id=job, qpy_checks=qchk, ring=ctx.lay["ring"], layout=ctx.lay["layout"], time_s=time.time() - t0,
                seed_rule="seed_simulator = T.seed_of('calibhw5'|seed|label|r|dd0)",
                convention="c = hw5 mért 10-példányos átlag / szimulált 10-példányos átlag; mennyiségek: feasible (érvényes arány), p_opt_post (utószűrt P(opt)); utószűrt: példányonkénti arány átlaga",
                lambda_noisy_py_sha256=LN_sha())
    V3.save_json(JSON, dict(meta=meta, rows=rows, multipliers=mult, hw5_measured={f"{m}|{s}": v for (m, s), v in meas.items()}))
    pc = lambda x: f"{100 * x:.2f}".replace(".", ",") + "%"   # noqa: E731
    L = ["# A zajos szimuláció kalibrálása a hw5 mért értékeihez", "",
         f"- Módszer: `results_lambda/lambda_noisy.py` (importálva, nem módosítva): FakeKingston density_matrix, ALAP, DD nélkül, {LN.SHOTS} minta, rögzített gyűrű és elrendezés, 10 fordítómag. Seed-címke: `{LABEL}`.",
         f"- Példányok: {', '.join(map(str, SEEDS))} (a hw5 10 új példánya). Áramkörök: KM r = 3 és pen r = 3 (λ = 2γmax), a projekt rámpájával; egyeznek a `results_hw5/hw/qpy` logikai QPY-kkal ({len(qchk)}/{len(qchk)}).",
         f"- Mért oldal: `{meta['hw5_result']}` (job {job}), nyers countsból újraszámolva.", "",
         "| Módszer | mennyiség | hw5 mért átlag | szimulált átlag | korrekciós szorzó c |", "|---|---|---|---|---|"]
    for key in METHODS:
        for q, lab in (("feasible", "érvényes arány"), ("p_opt_post", "utószűrt P(opt)"), ("p_opt_raw", "(tájékoztató) nyers P(opt)")):
            m = mult[key][q]
            L.append(f"| {key} | {lab} | {pc(m['hw5_measured_mean'])} | {pc(m['sim_mean'])} | {('%.4f' % m['c']).replace('.', ',')} |")
    L += ["", "A döntéshez csak az érvényes arány és az utószűrt P(opt) szorzója számít; a nyers P(opt) csak tájékoztató.", ""]
    open(MD, "w", encoding="utf-8").write("\n".join(L) + "\n")
    log("\n".join(L))
    log(f"KÉSZ {time.time() - t0:.0f}s")


def LN_sha():
    import hashlib
    return hashlib.sha256(open(os.path.join(ROOT, "results_lambda", "lambda_noisy.py"), "rb").read()).hexdigest()


if __name__ == "__main__":
    main()
