"""A hatodik futás csomagja (results_hw6/hw/): a büntetőtagos QAOA λ- és mélységváltozatai a KM r = 3 ellen, 15 ÚJ példányon.
Csak helyi művelet: nem jelentkezik be sehova és nem küld be semmit.

Egy job (J7_pen_lam12): 12 qubit, a hw5-ös rögzített gyűrű és elrendezés, twirling KI, DD ki, 2048 minta áramkörönként.
  példányok  a results_v3 12 qubites (4,2)-es teszt-példányai közül a még fel nem használt 15 (1039, 1040, 1041, 1044, 1045, 1047,
             1048, 1050, 1051, 1057, 1060-1064)
  karok      cp_seq_r3           ramp_entry(results_v3, "cp_seq", 3)                          (dg 2,01, db 0,235)
             pen_r3_lam0.5gmax   results_lambda/lambda_penfair.json, per_lambda["0.5gmax"]["utószűrt"], r = 3 (dg 2,6, db 0,85)
             pen_r6_lam0.5gmax   ugyanonnan, r = 6                                            (dg 3,2, db 0,9)
             pen_r3_lamgmax+1    results_lambda/lambda_sens.json, entries["3|gmax+1"] (energiaszabály)   (dg 1,94, db 0,58)
  horgonyok  cp_seq_r3_seed1013, pen_r3_seed1013 (lambda = 2 gmax, a projekt rámpája): a results_hw5/hw/qpy-ból betöltve, és
             ellenőrizve, hogy ugyanaz, mint a hw5 módszerével frissen épített áramkör
  SPAM       a hw5 ugyanazon 5 áramköre
  sorrend    SPAM |0..0>, |1..1> az elején; a 15 példány egymás után, példányonként a 4 kar áramköre ciklikusan eltolt sorrendben
             (az eltolás példányonként 1, 4 példányonként a sorrend megfordul), a két horgony a 8. példány után egymás mellett;
             a három egy-forró SPAM a végén. Összesen 67 áramkör. Teljesen determinisztikus.
A futtató: hw/run_ibm_hw6.py = hw/run_ibm_hw5.py két változtatással (jóslat-ellenőrzés + job-tagek).

    python results_hw6/build_hw6_package.py
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import warnings

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
HW5 = os.path.join(ROOT, "results_hw5", "hw")
HW2 = os.path.join(ROOT, "results_hw2", "hw")
DST = os.path.join(HERE, "hw")
V3OUT = os.path.join(ROOT, "results_v3")
LAMDIR = os.path.join(ROOT, "results_lambda")
sys.path.insert(0, ROOT)
import importlib.util  # noqa: E402

NEW = [1039, 1040, 1041, 1044, 1045, 1047, 1048, 1050, 1051, 1057, 1060, 1061, 1062, 1063, 1064]
ANCHOR_SEED = 1013
SHOTS = 2048
JOB = "J7_pen_lam12"
ANCHOR_AFTER = 8                  # a két horgony a 8. példány után
EXTRA_LAMBDAS = [("1gmax", 1.0), ("0.75gmax", 0.75), ("0.5gmax", 0.5)]    # mint a results_lambda/lambda_sens.py (csak futásidőben)
# (kar, config, r, lambda-név, forrás) - a rámpát lent a JSON-okból olvassuk; a "check" csak ellenőrzés
ARM_ORDER = ["cp_seq_r3", "pen_r3_lam0.5gmax", "pen_r6_lam0.5gmax", "pen_r3_lamgmax+1"]
CHECK = {"cp_seq_r3": (2.01, 0.235), "pen_r3_lam0.5gmax": (2.6, 0.85), "pen_r6_lam0.5gmax": (3.2, 0.9), "pen_r3_lamgmax+1": (1.94, 0.58)}


def load_runner(path):
    spec = importlib.util.spec_from_file_location("run_ibm_hw6_build", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_json(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def order_for(i):
    """A 4 kar sorrendje az i. példányon: ciklikus eltolás i mod 4-gyel, minden 4. példány-blokk megfordítva."""
    k = i % 4
    o = ARM_ORDER[k:] + ARM_ORDER[:k]
    return o[::-1] if (i // 4) % 2 else o


def main():
    warnings.simplefilter("ignore")
    import d2d_qaoa as D
    import d2d_v2 as V
    import d2d_v3 as V3
    from qiskit import qpy
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    t0 = time.time()
    for n, f in EXTRA_LAMBDAS:                                 # mint results_lambda/lambda_sens.py: csak futásidőben, fájl nem módosul
        if n not in dict(V.LAMBDA_FACTORS):
            V.LAMBDA_FACTORS.append((n, f))
    os.makedirs(DST, exist_ok=True)
    qdir = os.path.join(DST, "qpy")
    if os.path.isdir(qdir):
        shutil.rmtree(qdir)
    os.makedirs(qdir)
    runner_path = os.path.join(DST, "run_ibm_hw6.py")
    assert os.path.isfile(runner_path), "a hw/run_ibm_hw6.py a hw5 futtató két változtatással (nem ez a szkript hozza létre)"
    R = load_runner(runner_path)
    R.set_low_priority()
    src = read_json(os.path.join(HW5, "package_meta.json"))
    fake = FakeKingston()
    circuits, logical, instances = {}, {}, {}

    # ---- rámpák a JSON-okból
    pf, sens = read_json(os.path.join(LAMDIR, "lambda_penfair.json")), read_json(os.path.join(LAMDIR, "lambda_sens.json"))
    e_km = V3.ramp_entry(V3OUT, "cp_seq", 3)
    ramps = {"cp_seq_r3": dict(config="cp_seq", r=3, lam=None, dg=e_km["dg"], db=e_km["db"], source="results_v3 ramp_entry(cp_seq, 3)"),
             "pen_r3_lam0.5gmax": dict(config="pen_lam0.5gmax", r=3, lam="0.5gmax", source="lambda_penfair.json pen|r3 per_lambda[0.5gmax][utószűrt]",
                                       **{k: pf["pen|r3"]["per_lambda"]["0.5gmax"]["utószűrt"][k] for k in ("dg", "db")}),
             "pen_r6_lam0.5gmax": dict(config="pen_lam0.5gmax", r=6, lam="0.5gmax", source="lambda_penfair.json pen|r6 per_lambda[0.5gmax][utószűrt]",
                                       **{k: pf["pen|r6"]["per_lambda"]["0.5gmax"]["utószűrt"][k] for k in ("dg", "db")}),
             "pen_r3_lamgmax+1": dict(config="pen_lamgmax+1", r=3, lam="gmax+1", source="lambda_sens.json entries[3|gmax+1] (energiaszabály)",
                                      **{k: sens["entries"]["3|gmax+1"][k] for k in ("dg", "db")})}
    assert pf["pen|r3"]["r"] == 3 and pf["pen|r6"]["r"] == 6 and sens["entries"]["3|gmax+1"]["r"] == 3 and sens["entries"]["3|gmax+1"]["lam_name"] == "gmax+1"
    for a, (dg, db) in CHECK.items():
        assert abs(ramps[a]["dg"] - dg) < 1e-9 and abs(ramps[a]["db"] - db) < 1e-9, (a, ramps[a], dg, db)
    print("rámpák (JSON-ból; a megadott számokkal egyeznek):", {a: (v["dg"], v["db"], v["r"], v["lam"]) for a, v in ramps.items()})

    def add(name, qc, **kw):
        fn = f"logical_{name}.qpy"
        with open(os.path.join(qdir, fn), "wb") as fh:
            qpy.dump(qc, fh)
        logical[name] = qc
        circuits[name] = dict(name=name, logical_file=fn, **kw)
        return name

    def reuse(name):
        c = dict(src["circuits"][name])
        shutil.copyfile(os.path.join(HW5, "qpy", c["logical_file"]), os.path.join(qdir, c["logical_file"]))
        with open(os.path.join(qdir, c["logical_file"]), "rb") as fh:
            logical[name] = qpy.load(fh)[0]
        c.pop("fake", None)
        circuits[name] = c
        return name

    def inst_entry(idict):
        inst = V.inst_from_json(idict)
        st = idict["exact"]
        ikey = f"{inst['p'] * (inst['m'] + 1)}q_{inst['seed']}"
        instances[ikey] = dict(p=inst["p"], m=inst["m"], seed=inst["seed"], beta=inst["beta"].tolist(), gamma=inst["gamma"].tolist(),
                               opt=st["opt"], opt_assignments=st["opt_assignments"], n_opt=st["n_opt"], n_feasible=st["n_feas"])
        return inst, st, ikey

    def build_arm(idict, arm):
        rp = ramps[arm]
        inst, st, ikey = inst_entry(idict)
        seed = inst["seed"]
        if arm == "cp_seq_r3":
            qc, x = V3.hw_circuit(V3OUT, dict(cp=D.build_model(inst, "cp")), "cp_seq", 3, seed)
            assert abs(x[0] - rp["dg"] * 0.5 / 3) < 1e-12              # a ramp(dg, db, r) első gamma-ja: dg (l-0,5)/r, l = 1
            ideal = V3.ideal_of("cp_seq", x, inst, st)
        else:
            x = V3.ramp(rp["dg"], rp["db"], rp["r"])
            qc = V3.with_measure(V3.v3_circuit(D.build_model(inst, "penalty", lam=V3.lam_value(inst, rp["lam"])), x, "pen"))
            ideal = V3.ideal_of("pen", x, inst, st, rp["lam"])
        return add(f"{arm}_seed{seed}", qc, kind="qaoa", config=rp["config"], r=rp["r"], seed=seed, inst=ikey, p=inst["p"], m=inst["m"], lam_name=rp["lam"],
                   arm=arm, angles=[float(v) for v in x], dg=rp["dg"], db=rp["db"],
                   ideal=dict(p_opt=ideal["p_opt"], feasible=ideal["feasible"], p_opt_given_feasible=ideal["p_opt_given_feasible"]))

    idata = V3.load_instances(V3OUT)
    tests = V3.insts_of(idata, (4, 2), "test")
    by_seed = {i["seed"]: i for i in tests}
    hw5roles = src["hw5"]["roles"]
    used = set(hw5roles["old_seeds"]) | set(hw5roles["new_seeds"])
    assert not (set(NEW) & used) and all(s in by_seed for s in NEW)
    assert sorted(set(by_seed) - used) == sorted(NEW), sorted(set(by_seed) - used)      # pontosan a megmaradt 15
    # ---- horgonyok: a hw5 qpy-ból, és egyezés a hw5 módszerével frissen épített áramkörrel
    anchors = {}
    idict = by_seed[ANCHOR_SEED]
    inst, st, ikey = inst_entry(idict)
    assert ikey in src["instances"] and src["instances"][ikey]["opt"] == instances[ikey]["opt"]
    models = dict(cp=D.build_model(inst, "cp"), pen=D.build_model(inst, "penalty", lam=V3.lam_value(inst, V3.ramp_entry(V3OUT, "pen", 3)["lam_name"])))
    assert V3.ramp_entry(V3OUT, "pen", 3)["lam_name"] == "2gmax"
    for cfg in ("cp_seq", "pen"):
        nme = reuse(f"{cfg}_r3_seed{ANCHOR_SEED}")
        fresh, _ = V3.hw_circuit(V3OUT, models, cfg, 3, ANCHOR_SEED)
        assert fresh == logical[nme], f"a horgony ({nme}) NEM egyezik a hw5 módszerével frissen épített áramkörrel"
        with open(os.path.join(HW5, "qpy", circuits[nme]["logical_file"]), "rb") as a, open(os.path.join(qdir, circuits[nme]["logical_file"]), "rb") as b:
            assert a.read() == b.read()
        anchors[cfg] = nme
        print(f"horgony {nme}: a hw5 qpy-jából betöltve, megegyezik a frissen épített áramkörrel (QuantumCircuit ==), a QPY-fájl bájtra azonos")
    spam = [reuse(f"spam12_{t}") for t in ("zeros", "ones", "onehot0", "onehot1", "onehot2")]
    new_by = {s: {arm: build_arm(by_seed[s], arm) for arm in ARM_ORDER} for s in NEW}
    # ---- sorrend
    names = spam[:2]
    for i, s in enumerate(NEW):
        names += [new_by[s][a] for a in order_for(i)]
        if i + 1 == ANCHOR_AFTER:
            names += [anchors["cp_seq"], anchors["pen"]]
    names += spam[2:]
    assert len(names) == 67 and len(set(names)) == 67, len(names)
    new_names = [n for s in NEW for n in new_by[s].values()]
    assert sorted(new_names + spam + list(anchors.values())) == sorted(names)
    jobs = [dict(arm=JOB, region="ring12", shots=SHOTS, options=dict(dd=False, dd_sequence=None, twirling=False), circuits=names,
                 purpose="KM r=3 vs 3 pen arms (lambda 0.5gmax r=3 / r=6, lambda gmax+1 energy rule r=3) on 15 NEW (4,2) test instances + 2 anchors (twirling off)")]
    meta = {k: v for k, v in src.items() if k != "hw5"}
    meta.update(built_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), circuits=circuits, jobs=jobs, instances=instances,
                regions=dict(ring12=src["regions"]["ring12"]),
                derived_from="results_hw5/hw/package_meta.json (run 5): same ring, layout, SPAM and anchor circuits (loaded from results_hw5/hw/qpy), new job list; "
                             "runner = results_hw5/hw/run_ibm_hw5.py + prediction check + job tags",
                lambda_factors_added_at_runtime=dict(EXTRA_LAMBDAS),
                hw6=dict(roles=dict(anchors=list(anchors.values()), new=new_names, new_seeds=NEW, anchor_seed=ANCHOR_SEED, spam=spam),
                         arms={a: dict(config=v["config"], r=v["r"], lam_name=v["lam"], dg=v["dg"], db=v["db"], source=v["source"]) for a, v in ramps.items()},
                         arm_order=ARM_ORDER, anchor_after_instance=ANCHOR_AFTER, order=names, hw5_result_dir="results_hw5/hw/runs/submit_20261124_150528"))
    isa, stats, infos = R.build_isa(fake, meta, logical, jobs)
    for n, s in stats.items():
        circuits[n]["fake"] = {k: s[k] for k in ("cz", "cz_all_seeds", "depth", "best_seed", "duration_s", "meas_phys")}
    for cfg in ("cp_seq", "pen"):                                   # a horgonyok fordítása is ugyanaz, mint a hw5-ben
        a, b = circuits[anchors[cfg]]["fake"], src["circuits"][anchors[cfg]]["fake"]
        assert a["cz"] == b["cz"] and a["cz_all_seeds"] == b["cz_all_seeds"] and a["depth"] == b["depth"], (cfg, a, b)
    plan = R.make_plan(meta, jobs, stats)
    meta["qpu_time_estimate"] = dict(
        rule=f"billed ~ max({R.BILL_SLOPE} x model + {R.BILL_FIXED} s, {R.BILL_PROP} x model) per job; model = shots x (circuit duration + 250 us)",
        note="ESTIMATE; FakeKingston durations",
        per_arm=[dict(arm=p["arm"], n_circuits=p["n_circuits"], shots=p["shots"], model_s=p["model_s"], billed_est_s=p["billed_est_s"],
                      max_exec_s=p["max_exec_s"]) for p in plan],
        total_billed_est_s=sum(p["billed_est_s"] for p in plan), total_model_s=sum(p["model_s"] for p in plan), budget_s=R.BUDGET_S)
    R.save_json(os.path.join(DST, "package_meta.json"), meta)
    q = meta["qpu_time_estimate"]
    print(f"csomag: {len(names)} áramkör, becsült elszámolt idő {q['total_billed_est_s']:.1f} s (modellidő {q['total_model_s']:.1f} s; keret {R.BUDGET_S:.0f} s) "
          f"[{time.time() - t0:.0f}s]")
    print(f"a hw5 mért aránya (23 s elszámolt / 20,0 s modell = 1,15) szerint: {q['total_model_s'] * 23 / 20.0:.1f} s")
    import numpy as np
    print("\nCZ és áramkörhossz karonként (a 15 új példányon; legjobb a 10 fordítómagból, FakeKingston):")
    for arm in ARM_ORDER:
        cz = [circuits[new_by[s][arm]]["fake"]["cz"] for s in NEW]
        du = [circuits[new_by[s][arm]]["fake"]["duration_s"] * 1e6 for s in NEW]
        dp = [circuits[new_by[s][arm]]["fake"]["depth"] for s in NEW]
        print(f"  {arm:20s} CZ min/med/max {min(cz)}/{int(np.median(cz))}/{max(cz)}   hossz [us] min/med/max {min(du):.1f}/{np.median(du):.1f}/{max(du):.1f}   "
              f"mélység min/med/max {min(dp)}/{int(np.median(dp))}/{max(dp)}")
    for cfg, nme in anchors.items():
        c = circuits[nme]["fake"]
        print(f"  horgony {nme}: CZ {c['cz']}, hossz {c['duration_s'] * 1e6:.1f} us, mélység {c['depth']}")
    for i, n in enumerate(names, 1):
        c = circuits[n]
        idl = c.get("ideal") or {}
        print(f"  {i:2d} {n:28s} CZ {c['fake']['cz']:4d}  hossz {c['fake']['duration_s'] * 1e6:5.1f} us  "
              f"ideális P(opt) {idl.get('p_opt', float('nan')):.4f} valid {idl.get('feasible', float('nan')):.3f} utószűrt {idl.get('p_opt_given_feasible', float('nan')):.4f}")
    # ---- száraz futás + selftest (a hw2 csomagon, ideiglenes mappában, mint a hw5-nél). A --local-sim hosszú: külön indítandó.
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    tmp = tempfile.mkdtemp(prefix="hw6_selftest_")
    shutil.copyfile(runner_path, os.path.join(tmp, "run_ibm_hw6.py"))
    shutil.copyfile(os.path.join(HW2, "package_meta.json"), os.path.join(tmp, "package_meta.json"))
    shutil.copytree(os.path.join(HW2, "qpy"), os.path.join(tmp, "qpy"))
    for script, flag, fn in ((runner_path, ["--budget-s", str(int(R.BUDGET_S))], "dry_run.txt"),
                             (os.path.join(tmp, "run_ibm_hw6.py"), ["--selftest"], "selftest_on_hw2_package.txt")):
        res = subprocess.run([sys.executable, "-W", "ignore", script] + flag, capture_output=True, text=True, encoding="utf-8", env=env)
        with open(os.path.join(DST, fn), "w", encoding="utf-8") as f:
            f.write(res.stdout + ("\n[stderr]\n" + res.stderr if res.returncode else ""))
        print(f"{os.path.basename(script)} {' '.join(flag)}: exit {res.returncode} -> {fn} [{time.time() - t0:.0f}s]", flush=True)
        print("\n".join(res.stdout.strip().splitlines()[-6:]), flush=True)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
