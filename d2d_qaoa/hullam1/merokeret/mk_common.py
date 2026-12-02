"""Kozos segedek a merokeret-szkriptekhez: betoltok, metrikak, Wilson, bootstrap, TTS.
Csak olvas a projektbol; semmit nem kuld hardverre, nem hiv IBM Runtime-ot."""
import sys
sys.dont_write_bytecode = True   # ne irjunk __pycache__-t a projektbe
import glob
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, PROJ)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402

SEED = 20261126
N_BOOT = 4000
LN01 = math.log(0.01)

RUNS = {
    1: dict(dir="results_v3/hw/runs/submit_20261118_162738", qpu_s=42, note="két job: DD be / DD ki, twirling igen"),
    2: dict(dir="results_v3/hw/runs/submit_20261119_004507", qpu_s=42, note="az 1. futás megismétlése"),
    3: dict(dir="results_hw2/hw/runs/submit_20261119_161757", qpu_s=131, note="7 job; J2_notwirl twirling nélkül"),
    4: dict(dir="results_hw3/hw/runs/submit_20261119_163012", qpu_s=42, note="J4_notwirl12 mélységsor, J4_ref12 twirllel"),
    5: dict(dir="results_hw4/hw/runs/submit_20261120_140428", qpu_s=30, note="twirling nélkül, r=3,6,8"),
    6: dict(dir="results_hw5/hw/runs/submit_20261124_150528", qpu_s=23, note="twirling nélkül, 15 példány"),
    7: dict(dir="results_hw6/hw/runs/submit_20261125_180758", qpu_s=40, note="twirling nélkül, erős büntetőtagos"),
}
LOCAL_SIM = {   # helyi FakeKingston-szimulaciok (counts-tal), a hardveres csomagok szimulalt megfeleloi
    "1-2": ["results_v3/hw/runs/local_20261118_153109/result_local-dd0.json",
            "results_v3/hw/runs/local_20261118_153109/result_local-dd1.json"],
    3: ["results_hw2/hw/runs/local_20261119_153349/result_*.json"],
    5: ["results_hw4/hw/runs/local_20261120_133025/result_*.json"],
    6: ["results_hw5/hw/runs/local_20261124_143348/result_*.json"],
    7: ["results_hw6/hw/runs/local_20261125_162447/result_*.json"],
}


def P(*a):
    return os.path.join(PROJ, *a)


# ---------------------------------------------------------------- peldanyok
def load_instances():
    """(p, seed) -> peldany. Forras: a csomagok package_meta.json-ja; keresztellenorzes a V.exact_stats-szal es az instances.json-nal."""
    out = {}
    for f in ["results_hw2/hw/package_meta.json", "results_hw5/hw/package_meta.json", "results_hw6/hw/package_meta.json"]:
        for k, v in json.load(open(P(f)))["instances"].items():
            key = (int(v["p"]), int(v["seed"]))
            inst = dict(p=int(v["p"]), m=int(v["m"]), seed=int(v["seed"]), beta=np.array(v["beta"], float),
                        gamma=np.array(v["gamma"], float))
            if key in out:
                assert np.array_equal(out[key]["beta"], inst["beta"]) and np.array_equal(out[key]["gamma"], inst["gamma"]), key
            else:
                out[key] = inst
            inst["pkg_opt"] = v["opt"]
            inst["pkg_n_opt"] = v["n_opt"]
    for inst in out.values():
        st = V.exact_stats(inst)
        assert abs(st["opt"] - inst["pkg_opt"]) < 1e-9 and st["n_opt"] == inst["pkg_n_opt"], inst["seed"]
        inst["st"] = st
        inst["opt"] = st["opt"]
        p, m = inst["p"], inst["m"]
        inst["n_valid"] = (m + 1) ** p
        inst["n_bits"] = p * (m + 1)
        inst["n_opt"] = st["n_opt"]
        inst["n_opt_norefuse"] = st["n_opt_norefuse"]
        inst["_cache"] = {}
    # keresztellenorzes az instances.json-nal (ahol a seed szerepel)
    ij = json.load(open(P("results_v3/instances.json")))["instances"]
    for d in ij:
        key = (d["p"], d["seed"])
        if key in out:
            assert np.array_equal(np.array(d["beta"]), out[key]["beta"]), ("instances.json eltérés", key)
    return out


def classify(inst, key):
    """(ervenyes, optimalis) egy bitsorra; Qiskit little-endian, a k*(m+1)+j qubit = k. par j. opcioja."""
    c = inst["_cache"].get(key)
    if c is not None:
        return c
    p, m = inst["p"], inst["m"]
    s = m + 1
    b = key.replace(" ", "")[::-1]
    regs = [b[k * s:(k + 1) * s] for k in range(p)]
    if all(rg.count("1") == 1 for rg in regs):
        a = [rg.index("1") for rg in regs]
        c = (True, abs(D.assign_cost(inst, a) - inst["opt"]) < 1e-9)
    else:
        c = (False, False)
    inst["_cache"][key] = c
    return c


def counts_metrics(inst, counts):
    S = nv = no = 0
    for key, n in counts.items():
        v, o = classify(inst, key)
        S += n
        nv += n * v
        no += n * o
    return dict(shots=int(S), n_valid=int(nv), n_opt=int(no))


def w_valid(p, m, counts):
    s = m + 1
    S = nv = 0
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]
        S += n
        nv += n * all(b[k * s:(k + 1) * s].count("1") == 1 for k in range(p))
    return dict(shots=int(S), n_valid=int(nv))


# ---------------------------------------------------------------- futasok betoltese
def load_run(rid):
    """Visszaad: [job], job = dict(job_id, arm, dd, twirl, shots, usage_s, circuits=[dict(...)])."""
    return load_files(sorted(glob.glob(P(RUNS[rid]["dir"], "result_*.json"))))


def load_files(files):
    jobs = []
    for f in files:
        d = json.load(open(f))
        jo = d.get("job_options") or {}
        dd = bool((jo.get("dynamical_decoupling") or {}).get("enable", d.get("dd", False)))
        ddseq = (jo.get("dynamical_decoupling") or {}).get("sequence_type")
        tw = bool((jo.get("twirling") or {}).get("enable_gates", False))
        shots = d.get("shots") or jo.get("default_shots")
        if not shots:   # regi (v3) helyi szimulaciok: a counts osszege
            shots = sum(next(iter(d["circuits"]))["counts"].values())
        arm = d.get("arm") or ("job_DD_be" if dd else "job_DD_ki")
        if "local-dd" in os.path.basename(f):
            dd = os.path.basename(f).endswith("dd1.json")
            arm = "job_DD_be" if dd else "job_DD_ki"
        circs = []
        for c in d["circuits"]:
            kind = c.get("kind", "qaoa")
            cfg = c["config"]
            r = int(c["r"])
            seed = int(c["seed"]) if c.get("seed") not in (None, "") else None
            if "p" in c:
                p, m = c["p"], c["m"]
            else:
                p, m = 4, 2
            circs.append(dict(name=c["name"], kind=kind, config=cfg, r=r, seed=seed, p=p, m=m,
                              counts={k: int(v) for k, v in c["counts"].items()}, stored=c.get("metrics"),
                              ideal=c.get("ideal"), cz=c.get("cz")))
        jobs.append(dict(job_id=d["job_id"], arm=arm, dd=dd, ddseq=ddseq, twirl=tw, shots=int(shots),
                         usage_s=d.get("job_usage_s"), circuits=circs, file=os.path.basename(f)))
    return jobs


def qpu_seconds_check():
    """A futasonkenti elszamolt QPU-ido: a megadott osszeg, es az ellenorzes a job_usage_s / usage_query.json ellen."""
    res = {}
    for rid, info in RUNS.items():
        jobs = load_run(rid)
        got = sum((j["usage_s"] or 0) for j in jobs)
        uq = P(info["dir"], "usage_query.json")
        src = "job_usage_s"
        if os.path.exists(uq):
            got = json.load(open(uq))["usage"]["qpu_charge_time_seconds"]
            src = "usage_query.json"
        nshots = sum(j["shots"] * len(j["circuits"]) for j in jobs)
        res[rid] = dict(qpu_s=info["qpu_s"], source_sum=got, source=src, n_jobs=len(jobs), n_circuits=sum(len(j["circuits"]) for j in jobs),
                        total_shots=nshots, t_shot_ms=1000.0 * info["qpu_s"] / nshots,
                        job_usage_s=[j["usage_s"] for j in jobs])
    return res


# ---------------------------------------------------------------- statisztika
def wilson(k, n, z=1.959964):
    if n <= 0:
        return (float("nan"), float("nan"))
    ph = k / n
    den = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den
    h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def tts_shots(p):
    """Lovesek szama 99%-os sikerhez: ln(0.01)/ln(1-p); p=0 -> inf; p>=1 -> 1 (egy loves)."""
    if p <= 0:
        return float("inf")
    if p >= 1:
        return 1.0
    return LN01 / math.log1p(-p)


def tts_sec(p, t_shot):
    return tts_shots(p) * t_shot


def ci(vals, lo=2.5, hi=97.5):
    v = np.asarray(vals, float)
    return (float(np.percentile(v, lo)), float(np.percentile(v, hi)))


def fmt_tts(x, d=0):
    if x is None:
        return "–"
    if math.isinf(x):
        return "∞"
    return f"{x:.{d}f}"
