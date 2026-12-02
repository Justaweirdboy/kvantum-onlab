"""Az ötödik futás csomagja (results_hw5/hw/): ÚJ példányok a KM r = 3 és a büntetőtagos r = 3 összevetéséhez. Csak helyi
művelet: nem jelentkezik be sehova és nem küld be semmit.

Egy job (J6_newinst12): 12 qubit, a rögzített gyűrű, twirling KI, DD ki, 2048 minta.
  horgonyok   a 2. futás csomagjának áramkörei VÁLTOZATLANUL: KM r = 3 és büntetőtagos r = 3 az 5 régi példányon, 2 csak-W,
              5 SPAM áramkör (|0..0>, |1..1>, 3 egy-forró). A 3. futás twirling nélküli értékeihez (drift-ellenőrzés).
  új          a results_v3 példányfájl következő 10 (4,2)-es teszt-példánya (V3.insts_of(...)[5:15]; magok: 1022, 1026, 1029,
              1031, 1032, 1033, 1035, 1036, 1037, 1038): KM r = 3 és büntetőtagos r = 3, pontosan úgy, ahogy a
              build_hw2_package.py add_qaoa-ja építi (ugyanaz a rögzített rámpa és lambda-szabály).
  sorrend     a régi és az új példányok váltakozva, egy példány két áramköre egymás mellett (a sorrend példányonként
              váltakozik), hogy a drift szétoszoljon; a SPAM |0..0>, |1..1> az elején, a két csak-W középen és a végén, az
              egy-forró SPAM-ok a végén. Összesen 37 áramkör.
A futtató nem módosul: hw/run_ibm_hw5.py = results_hw2/hw/run_ibm_hw2.py, bájtra azonosan.

    python results_hw5/build_hw5_package.py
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
SRC = os.path.join(ROOT, "results_hw2", "hw")
DST = os.path.join(HERE, "hw")
V3OUT = os.path.join(ROOT, "results_v3")
RUN3 = os.path.join(ROOT, "results_hw3", "hw", "runs", "submit_20261119_163012")
sys.path.insert(0, ROOT)
import importlib.util  # noqa: E402

OLD = [1013, 1016, 1019, 1020, 1021]
NEW = [1022, 1026, 1029, 1031, 1032, 1033, 1035, 1036, 1037, 1038]
SHOTS = 2048
BUDGET_S = 45.0
# run-3 reference (J4_notwirl12, twirling off, same ring, same 5 old instances; analysis.json arms.J4_notwirl12.summary)
RUN3_REF = dict(source="results_hw3/hw/runs/submit_20261119_163012/analysis.json, arms.J4_notwirl12.summary",
                cp_seq_r3=dict(feasible_raw=0.37880859375, p_opt_raw=0.04833984375, p_opt_post=0.12743410178024503),
                pen_r3=dict(feasible_raw=0.31376953125, p_opt_raw=0.00546875, p_opt_post=0.017500086506902605))


def load_runner(path):
    spec = importlib.util.spec_from_file_location("run_ibm_hw5_build", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    warnings.simplefilter("ignore")
    import d2d_qaoa as D
    import d2d_v2 as V
    import d2d_v3 as V3
    from qiskit import qpy
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    t0 = time.time()
    os.makedirs(DST, exist_ok=True)
    qdir = os.path.join(DST, "qpy")
    if os.path.isdir(qdir):
        shutil.rmtree(qdir)
    os.makedirs(qdir)
    runner_path = os.path.join(DST, "run_ibm_hw5.py")
    shutil.copyfile(os.path.join(SRC, "run_ibm_hw2.py"), runner_path)          # bájtra azonos másolat
    R = load_runner(runner_path)
    R.set_low_priority()
    with open(os.path.join(SRC, "package_meta.json"), encoding="utf-8") as f:
        src = json.load(f)
    fake = FakeKingston()
    circuits, logical, instances = {}, {}, {k: v for k, v in src["instances"].items() if k.startswith("12q_")}

    def reuse(name):
        c = dict(src["circuits"][name])
        shutil.copyfile(os.path.join(SRC, "qpy", c["logical_file"]), os.path.join(qdir, c["logical_file"]))
        with open(os.path.join(qdir, c["logical_file"]), "rb") as fh:
            logical[name] = qpy.load(fh)[0]
        c.pop("fake", None)
        circuits[name] = c
        return name

    def add(name, qc, **kw):
        fn = f"logical_{name}.qpy"
        with open(os.path.join(qdir, fn), "wb") as fh:
            qpy.dump(qc, fh)
        logical[name] = qc
        circuits[name] = dict(name=name, logical_file=fn, **kw)
        return name

    def add_qaoa(idict, config, r):
        """Mint a build_hw2_package.add_qaoa: ugyanaz a modell, rámpa, lambda-szabály és ideális érték."""
        inst = V.inst_from_json(idict)
        seed, st = inst["seed"], idict["exact"]
        ikey = f"{inst['p'] * (inst['m'] + 1)}q_{seed}"
        instances[ikey] = dict(p=inst["p"], m=inst["m"], seed=seed, beta=inst["beta"].tolist(), gamma=inst["gamma"].tolist(),
                               opt=st["opt"], opt_assignments=st["opt_assignments"], n_opt=st["n_opt"], n_feasible=st["n_feas"])
        lam = V3.ramp_entry(V3OUT, "pen", r)["lam_name"] if config == "pen" else None
        models = dict(cp=D.build_model(inst, "cp"))
        if config == "pen":
            models["pen"] = D.build_model(inst, "penalty", lam=V3.lam_value(inst, lam))
        qc, x = V3.hw_circuit(V3OUT, models, config, r, seed)
        ideal = V3.ideal_of(config, x, inst, st, lam)
        return add(f"{config}_r{r}_seed{seed}", qc, kind="qaoa", config=config, r=r, seed=seed, inst=ikey, p=inst["p"], m=inst["m"], lam_name=lam,
                   angles=None if x is None else [float(v) for v in x],
                   ideal=dict(p_opt=ideal["p_opt"], feasible=ideal["feasible"], p_opt_given_feasible=ideal["p_opt_given_feasible"]))

    idata = V3.load_instances(V3OUT)
    new_insts = V3.insts_of(idata, (4, 2), "test")[5:15]
    assert [i["seed"] for i in new_insts] == NEW, [i["seed"] for i in new_insts]
    assert [i["seed"] for i in V3.insts_of(idata, (4, 2), "test")[:5]] == OLD
    spam = [reuse(f"spam12_{t}") for t in ("zeros", "ones", "onehot0", "onehot1", "onehot2")]
    w_only = [reuse(f"w_only_r0_seed{s}") for s in OLD[:2]]
    old_pair = {s: (reuse(f"cp_seq_r3_seed{s}"), reuse(f"pen_r3_seed{s}")) for s in OLD}
    new_pair = {i["seed"]: (add_qaoa(i, "cp_seq", 3), add_qaoa(i, "pen", 3)) for i in new_insts}
    # ---- sorrend: régi/új váltakozva, a két áramkör példányonként egymás mellett
    groups = [("N", NEW[0]), ("O", OLD[0]), ("N", NEW[1]), ("N", NEW[2]), ("O", OLD[1]), ("N", NEW[3]), ("N", NEW[4]), ("W", 0), ("O", OLD[2]),
              ("N", NEW[5]), ("N", NEW[6]), ("O", OLD[3]), ("N", NEW[7]), ("N", NEW[8]), ("O", OLD[4]), ("N", NEW[9]), ("W", 1)]
    names = spam[:2]
    flip = False
    for kind, s in groups:
        if kind == "W":
            names.append(w_only[s])
            continue
        a, b = (old_pair if kind == "O" else new_pair)[s]
        names += [b, a] if flip else [a, b]
        flip = not flip
    names += spam[2:]
    assert len(names) == 37 and len(set(names)) == 37
    new_names = [n for s in NEW for n in new_pair[s]]
    anchor_names = spam + w_only + [n for s in OLD for n in old_pair[s]]
    assert sorted(new_names + anchor_names) == sorted(names)
    jobs = [dict(arm="J6_newinst12", region="ring12", shots=SHOTS, options=dict(dd=False, dd_sequence=None, twirling=False), circuits=names,
                 purpose="KM r=3 vs pen r=3 on 10 NEW (4,2) test instances + the 5 old ones as anchors (twirling off)")]
    meta = dict(src)
    meta.update(built_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), circuits=circuits, jobs=jobs, instances=instances,
                regions=dict(ring12=src["regions"]["ring12"]),
                derived_from="results_hw2/hw/package_meta.json (run 2): same ring, layout, runner (byte-identical copy) and old circuits; 20 new circuits, new job list",
                hw5=dict(roles=dict(anchors=anchor_names, new=new_names, new_seeds=NEW, old_seeds=OLD), new_seeds=NEW,
                         run3_reference=RUN3_REF, order=names))
    isa, stats, infos = R.build_isa(fake, meta, logical, jobs)
    for n, s in stats.items():
        circuits[n]["fake"] = {k: s[k] for k in ("cz", "cz_all_seeds", "depth", "best_seed", "duration_s", "meas_phys")}
    plan = R.make_plan(meta, jobs, stats)
    meta["qpu_time_estimate"] = dict(
        rule=f"billed ~ max({R.BILL_SLOPE} x model + {R.BILL_FIXED} s, {R.BILL_PROP} x model) per job; model = shots x (circuit duration + 250 us)",
        note="ESTIMATE; FakeKingston durations",
        per_arm=[dict(arm=p["arm"], n_circuits=p["n_circuits"], shots=p["shots"], model_s=p["model_s"], billed_est_s=p["billed_est_s"],
                      max_exec_s=p["max_exec_s"]) for p in plan],
        total_billed_est_s=sum(p["billed_est_s"] for p in plan), total_model_s=sum(p["model_s"] for p in plan), budget_s=BUDGET_S)
    R.save_json(os.path.join(DST, "package_meta.json"), meta)
    print(f"csomag: {len(names)} áramkör, becsült elszámolt idő {meta['qpu_time_estimate']['total_billed_est_s']:.1f} s "
          f"(modellidő {meta['qpu_time_estimate']['total_model_s']:.1f} s; keret {BUDGET_S:.0f} s) [{time.time() - t0:.0f}s]")
    for i, n in enumerate(names, 1):
        c = circuits[n]
        idl = c.get("ideal") or {}
        print(f"  {i:2d} {n:24s} CZ {c['fake']['cz']:4d}  hossz {c['fake']['duration_s'] * 1e6:5.1f} us  "
              f"ideális P(opt) {idl.get('p_opt', float('nan')):.4f} valid {idl.get('feasible', float('nan')):.3f} utószűrt {idl.get('p_opt_given_feasible', float('nan')):.4f}")
    assert meta["qpu_time_estimate"]["total_billed_est_s"] <= BUDGET_S
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    tmp = tempfile.mkdtemp(prefix="hw5_selftest_")
    shutil.copyfile(runner_path, os.path.join(tmp, "run_ibm_hw2.py"))
    shutil.copyfile(os.path.join(SRC, "package_meta.json"), os.path.join(tmp, "package_meta.json"))
    shutil.copytree(os.path.join(SRC, "qpy"), os.path.join(tmp, "qpy"))
    for script, flag, fn in ((runner_path, ["--budget-s", str(int(BUDGET_S))], "dry_run.txt"), (runner_path, ["--local-sim"], "local_sim.txt"),
                             (os.path.join(tmp, "run_ibm_hw2.py"), ["--selftest"], "selftest_on_hw2_package.txt")):
        res = subprocess.run([sys.executable, "-W", "ignore", script] + flag, capture_output=True, text=True, encoding="utf-8", env=env)
        with open(os.path.join(DST, fn), "w", encoding="utf-8") as f:
            f.write(res.stdout + ("\n[stderr]\n" + res.stderr if res.returncode else ""))
        print(f"{os.path.basename(script)} {' '.join(flag)}: exit {res.returncode} -> {fn} [{time.time() - t0:.0f}s]", flush=True)
        print("\n".join(res.stdout.strip().splitlines()[-6:]), flush=True)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
