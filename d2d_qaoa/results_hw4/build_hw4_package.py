"""A negyedik futás csomagja (results_hw4/hw/): az M3 zajmodell összetevőit szétválasztó áramkörök. Csak helyi művelet:
nem jelentkezik be sehova és nem küld be semmit.

Egy job (J5_m3test): 12 qubit, a rögzített gyűrű, twirling KI, DD ki, 2048 minta.
  horgonyok        KM r = 3 és csak W, 5-5 példány (a 2. futás csomagjának áramkörei változatlanul); SPAM |0..0>, |1..1>
                   és a három egy-forró szorzatállapot.
  KM r = 6         5 példány (a 2. futás áramkörei): napi drift-ellenőrzés és a mélységfüggés alappontja.
  KM r = 8         5 példány, ÚJ mélység; ugyanaz a rögzített lineáris rámpa (results_v3/ramp_selection.json, cp_seq|4,2|8),
                   ideális P(opt) a projekt egzakt szimulátorából (d2d_v3.CP3).
  nyújtott KM r=3  a KM r = 3 LEFORDÍTOTT (ISA) áramköre, a mélységének 1/4, 2/4 és 3/4 részénél minden qubiten
                   várakozással: "stretch2" összesen kb. + egy r = 3 kapuidő (a hossz kb. kétszeres), "stretch3" kb. + két
                   kapuidő (kb. háromszoros). A kapuk ugyanazok, mint az alap-áramkörben, a CZ-szám így biztosan azonos.
  W + várakozás    a W-állapot után, a mérés előtt 8 / 16 / 32 / 48 us várakozás minden qubiten, hosszonként 3 azonos
                   áramkör.

A várakozás NEM tehető a logikai áramkörbe: a 3-as optimalizálási szintű fordító a Delay utasítást áthelyezi (a W-állapot
elé is), ezt a szkript első változata kimérte. Ezért a várakozások a fordítás UTÁN kerülnek be, ahogy a 2. csomag
"W + várakozás" áramkörénél. Ehhez a futtatót bővíteni kellett: hw/run_ibm_hw4.py = results_hw2/hw/run_ibm_hw2.py + a
lenti RUNNER_PATCH (egy új "derive" áramkörtípus a build_isa-ban; minden más bájtra azonos). A bővített futtató
--selftest-je a 2. futás csomagjának másolatán fut le (az önellenőrzés ahhoz a csomaghoz kötött), a kimenete:
hw/selftest_on_hw2_package.txt.

    python results_hw4/build_hw4_package.py
"""
import json
import os
import shutil
import subprocess
import sys
import time
import warnings

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "results_hw2", "hw")
DST = os.path.join(HERE, "hw")
V3OUT = os.path.join(ROOT, "results_v3")
sys.path.insert(0, ROOT)
import importlib.util  # noqa: E402

import numpy as np  # noqa: E402

SEEDS = [1013, 1016, 1019, 1020, 1021]
SHOTS = 2048
ALIGN = 16                              # dt
IDLE_US = (8, 16, 32, 48)
N_REP = 3
STRETCH = {"stretch2": 1.0, "stretch3": 2.0}      # added idle time in units of the r = 3 gate time
BUDGET_S = 45.0


def load_runner(path):
    spec = importlib.util.spec_from_file_location("run_ibm_hw4_build", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


RUNNER_PATCH = [
    # 1. derived circuits are not transpiled from a logical circuit
    ("""        for nme in [n for n in names if meta["circuits"][n]["kind"] != "w_delay"]:
            best, czs = None, []""",
     """        for nme in [n for n in names if meta["circuits"][n]["kind"] != "w_delay" and not meta["circuits"][n].get("derive")]:
            best, czs = None, []"""),
    # 2. ... they are built from the transpiled base circuit of the same arm
    ("""                              delay_dt=d_dt, delay_s=d_dt * tgt.dt, matched_duration_s=target_s, matched_from=src)
    return isa, stats, infos
""",
     """                              delay_dt=d_dt, delay_s=d_dt * tgt.dt, matched_duration_s=target_s, matched_from=src)
        # hw4: "derive" = az alap-áramkör LEFORDÍTOTT változata + rögzített várakozások (a CZ-szám így biztosan azonos)
        for nme in [n for n in names if meta["circuits"][n].get("derive")]:
            dv = meta["circuits"][nme]["derive"]
            base = dv["base"]
            if base not in local or base not in stats:
                raise RuntimeError(f"{nme}: az alap-áramkör ({base}) nincs ugyanabban a karban")
            t = with_idle_delays(local[base], int(dv["delay_dt"]), dv.get("cuts"))
            full = embed(t, qubits, tgt.num_qubits)
            n_gaps = len(dv["cuts"]) if dv.get("cuts") else 1
            dur = circuit_duration_s(full, tgt)
            stats[nme] = dict(name=nme, region=rname, cz=int(t.count_ops().get("cz", 0)), cz_all_seeds=None, depth=int(t.depth()),
                              best_seed=stats[base]["best_seed"], duration_s=dur if dur is not None else stats[base]["duration_s"] + n_gaps * dv["delay_dt"] * tgt.dt,
                              meas_phys=measured_qubits(full), delay_dt=int(dv["delay_dt"]), n_gaps=n_gaps,
                              delay_s=n_gaps * dv["delay_dt"] * tgt.dt, derived_from=base)
            isa[nme] = full
    return isa, stats, infos
"""),
    # 3. the helper
    ("""def calibration_snapshot(backend, region_infos):""",
     """def with_idle_delays(t_r, delay_dt, cuts=None):
    \"\"\"hw4: a lefordított t_r áramkör rögzített várakozásokkal. cuts=None: delay_dt minden mért qubiten a mérés előtt.
    cuts=[f1, f2, ...] (0 < f < 1): a kapurétegek (DAG-rétegek, mérés nélkül) f-ed részénél minden mért qubiten delay_dt.
    A kapuk és a sorrendjük változatlan.\"\"\"
    if not cuts:
        return with_delay_before_measure(t_r, delay_dt)
    from qiskit.converters import circuit_to_dag
    qs = [ci.qubits[0] for ci in t_r.data if ci.operation.name == "measure"]
    layers = [[nd for nd in lay["graph"].op_nodes()] for lay in circuit_to_dag(t_r).layers()]
    gate_layers = [i for i, nds in enumerate(layers) if any(nd.op.name not in ("measure", "barrier") for nd in nds)]
    at = sorted({gate_layers[min(max(int(round(f * len(gate_layers))), 1), len(gate_layers) - 1) - 1] for f in cuts})
    if len(at) != len(cuts):
        raise RuntimeError("a várakozások helye egybeesik")
    out = t_r.copy_empty_like()
    for i, nds in enumerate(layers):
        for nd in nds:
            out.append(nd.op, nd.qargs, nd.cargs)
        if i in at:
            for q in qs:
                out.delay(int(delay_dt), q, unit="dt")
    return out


def calibration_snapshot(backend, region_infos):"""),
]


def write_runner(dst):
    with open(os.path.join(SRC, "run_ibm_hw2.py"), encoding="utf-8", newline="") as f:
        text = f.read()
    for a, b in RUNNER_PATCH:
        a2, b2 = (a.replace("\n", "\r\n"), b.replace("\n", "\r\n")) if "\r\n" in text else (a, b)
        assert text.count(a2) == 1, a[:60]
        text = text.replace(a2, b2)
    with open(dst, "w", encoding="utf-8", newline="") as f:
        f.write(text)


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
    runner_path = os.path.join(DST, "run_ibm_hw4.py")
    write_runner(runner_path)
    R = load_runner(runner_path)
    R.set_low_priority()
    with open(os.path.join(SRC, "package_meta.json"), encoding="utf-8") as f:
        src = json.load(f)
    fake = FakeKingston()
    dt = fake.target.dt
    circuits, logical = {}, {}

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

    spam = [reuse(f"spam12_{t}") for t in ("zeros", "ones", "onehot0", "onehot1", "onehot2")]
    w_only = [reuse(f"w_only_r0_seed{s}") for s in SEEDS]
    r3 = [reuse(f"cp_seq_r3_seed{s}") for s in SEEDS]
    r6 = [reuse(f"cp_seq_r6_seed{s}") for s in SEEDS]
    # gate time of r = 3 on FakeKingston (package value) -> gap lengths
    t_meas = src["circuits"]["spam12_zeros"]["fake"]["duration_s"]
    t_r3 = float(np.mean([src["circuits"][n]["fake"]["duration_s"] for n in r3])) - t_meas
    r_layers = 3
    gaps = {tag: int(round(f * t_r3 / r_layers / dt / ALIGN)) * ALIGN for tag, f in STRETCH.items()}
    idata = V3.load_instances(V3OUT)
    i12 = {i["seed"]: i for i in V3.insts_of(idata, (4, 2), "test")}
    e3, e8 = V3.ramp_entry(V3OUT, "cp_seq", 3), V3.ramp_entry(V3OUT, "cp_seq", 8)
    r8, stretch = [], {tag: [] for tag in STRETCH}
    for s in SEEDS:
        inst = V.inst_from_json(i12[s])
        st = i12[s]["exact"]
        ikey = f"12q_{s}"
        models = dict(cp=D.build_model(inst, "cp"))
        # ---- r = 8, the package's own builder
        qc, x = V3.hw_circuit(V3OUT, models, "cp_seq", 8, s)
        ideal = V3.ideal_of("cp_seq", x, inst, st, None)
        r8.append(add(f"cp_seq_r8_seed{s}", qc, kind="qaoa", config="cp_seq", r=8, seed=s, inst=ikey, p=inst["p"], m=inst["m"], lam_name=None,
                      angles=[float(v) for v in x], ideal=dict(p_opt=ideal["p_opt"], feasible=ideal["feasible"], p_opt_given_feasible=ideal["p_opt_given_feasible"])))
        # ---- stretched r = 3: derived from the TRANSPILED base circuit
        base = f"cp_seq_r3_seed{s}"
        for tag in STRETCH:
            nme = f"cp_seq_{tag}_r3_seed{s}"
            circuits[nme] = dict(name=nme, logical_file=None, kind="qaoa", config=f"cp_seq_{tag}", r=3, seed=s, inst=ikey, p=inst["p"], m=inst["m"],
                                 lam_name=None, angles=list(src["circuits"][base]["angles"]), ideal=dict(src["circuits"][base]["ideal"]), base=base,
                                 derive=dict(base=base, delay_dt=gaps[tag], cuts=[0.25, 0.5, 0.75]), gap_dt=gaps[tag], n_gaps=r_layers,
                                 idle_s=gaps[tag] * r_layers * dt)
            stretch[tag].append(nme)
    # ---- W + idle delay of fixed length before the measurement
    widle = {}
    for us in IDLE_US:
        d_dt = int(round(us * 1e-6 / dt / ALIGN)) * ALIGN
        widle[us] = []
        for rep in range(1, N_REP + 1):
            nme = f"widle12_{us}us_rep{rep}"
            circuits[nme] = dict(name=nme, logical_file=None, kind="w_idle", config=f"w_idle_{us}us", r=0, seed=None, inst=None, p=4, m=2,
                                 base=w_only[0], derive=dict(base=w_only[0], delay_dt=d_dt, cuts=None), delay_dt=d_dt, idle_s=d_dt * dt, rep=rep)
            widle[us].append(nme)
    names = spam[:2] + w_only + r3 + widle[16] + stretch["stretch2"] + widle[8] + r6 + widle[32] + stretch["stretch3"] + widle[48] + r8 + spam[2:]
    jobs = [dict(arm="J5_m3test", region="ring12", shots=SHOTS, options=dict(dd=False, dd_sequence=None, twirling=False), circuits=names,
                 purpose="M3 discriminators: anchors (KM r=3, W-only, SPAM), stretched KM r=3, W + idle delay of 8/16/32/48 us, KM r=6, KM r=8")]
    meta = dict(src)
    meta.update(built_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), circuits=circuits, jobs=jobs,
                instances={k: v for k, v in src["instances"].items() if k.startswith("12q_")},
                regions=dict(ring12=src["regions"]["ring12"]),
                derived_from="results_hw2/hw/package_meta.json (run 2): same ring, layout, instances and runner; new circuits and job list",
                hw4=dict(dt_s=dt, gaps_dt=gaps, r3_gate_time_fake_s=t_r3, t_meas_fake_s=t_meas, idle_us=list(IDLE_US), n_rep=N_REP,
                         roles=dict(anchors=spam[:2] + w_only + r3 + widle[16], held_out=stretch["stretch2"] + stretch["stretch3"] + widle[8] + widle[32]
                                    + widle[48] + r6 + r8, checks=spam[2:])))
    isa, stats, infos = R.build_isa(fake, meta, logical, jobs)
    for n, s in stats.items():
        circuits[n]["fake"] = {k: s[k] for k in ("cz", "cz_all_seeds", "depth", "best_seed", "duration_s", "meas_phys")}
    # ---- checks: the delays survive transpilation; CZ count unchanged; durations as intended
    checks = []
    for n in names:
        c = circuits[n]
        if "base" not in c:
            continue
        b = c["base"]
        n_delay_dt = sum(ci.operation.duration for ci in isa[n].data if ci.operation.name == "delay")
        want = c["derive"]["delay_dt"] * (len(c["derive"]["cuts"]) if c["derive"]["cuts"] else 1) * 12
        row = dict(name=n, base=b, cz=stats[n]["cz"], cz_base=stats[b]["cz"], cz_all_seeds=stats[n]["cz_all_seeds"], duration_us=stats[n]["duration_s"] * 1e6,
                   duration_base_us=stats[b]["duration_s"] * 1e6, added_us=(stats[n]["duration_s"] - stats[b]["duration_s"]) * 1e6,
                   intended_idle_us=c["idle_s"] * 1e6, delay_dt_in_isa=int(n_delay_dt), delay_dt_expected=int(want))
        row["ok"] = bool(row["cz"] == row["cz_base"] and row["delay_dt_in_isa"] == row["delay_dt_expected"]
                         and abs(row["added_us"] - row["intended_idle_us"]) < 0.5)
        checks.append(row)
        c["fake"]["delay_check"] = row
    meta["hw4"]["delay_checks_ok"] = all(r["ok"] for r in checks)
    plan = R.make_plan(meta, jobs, stats)
    meta["qpu_time_estimate"] = dict(
        rule=f"billed ~ max({R.BILL_SLOPE} x model + {R.BILL_FIXED} s, {R.BILL_PROP} x model) per job; model = shots x (circuit duration + 250 us)",
        note="ESTIMATE; FakeKingston durations",
        per_arm=[dict(arm=p["arm"], n_circuits=p["n_circuits"], shots=p["shots"], model_s=p["model_s"], billed_est_s=p["billed_est_s"],
                      max_exec_s=p["max_exec_s"]) for p in plan],
        total_billed_est_s=sum(p["billed_est_s"] for p in plan), total_model_s=sum(p["model_s"] for p in plan), budget_s=BUDGET_S)
    R.save_json(os.path.join(DST, "package_meta.json"), meta)
    print(f"csomag: {len(names)} áramkör, becsült elszámolt idő {meta['qpu_time_estimate']['total_billed_est_s']:.1f} s (keret {BUDGET_S:.0f} s) [{time.time() - t0:.0f}s]")
    print(f"dt = {dt * 1e9:.2f} ns; rések: {gaps} dt rétegenként; r = 3 kapuidő {t_r3 * 1e6:.2f} us")
    for r in checks:
        print(f"  {r['name']:30s} CZ {r['cz']} (alap {r['cz_base']})  hossz {r['duration_us']:.2f} us "
              f"(alap {r['duration_base_us']:.2f}, +{r['added_us']:.2f}, szándék +{r['intended_idle_us']:.2f})  delay az ISA-ban {r['delay_dt_in_isa']} dt "
              f"(várt {r['delay_dt_expected']})  {'OK' if r['ok'] else 'ELTÉR'}")
    assert meta["qpu_time_estimate"]["total_billed_est_s"] <= BUDGET_S
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    # the extended runner's self-test is tied to the run-2 package: run it on a temporary copy of that package
    import tempfile
    tmp = tempfile.mkdtemp(prefix="hw4_selftest_")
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
