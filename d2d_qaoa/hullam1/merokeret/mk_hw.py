"""1. lepes: egyseges tabla minden hardveres (es helyi szimulalt) QAOA-aramkorre.
Kimenet: adatok/hw_cells.json. Rogzitett mag: mk_common.SEED. Nem kuld semmit hardverre."""
import sys
sys.dont_write_bytecode = True
import json
import math
import os
import time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mk_common as C  # noqa: E402

OUT = os.path.join(C.HERE, "adatok")
os.makedirs(OUT, exist_ok=True)

# a hw_noisy sorokbol az idealis ertekek (a regi, 1-2. futas aramkoreihez nincs 'ideal' mezo)
IDEAL_LOOKUP = {}
for part in (0, 1):
    for r in json.load(open(C.P("results_v3", f"hw_noisy_part{part}.json")))["rows"]:
        IDEAL_LOOKUP[(4, r["seed"], r["config"], r["r"])] = dict(p_opt=r["ideal_p_opt"], feasible=r["ideal_feasible"])


def build_units(jobs, run_label, insts, t_shot_run, source):
    """job -> (config, r) -> unit; unit = egy job egy konfiguracioja a peldanyokon."""
    units = []
    for j in jobs:
        by = defaultdict(list)
        for c in j["circuits"]:
            if c["kind"] != "qaoa" or c["seed"] is None:
                continue
            by[(c["config"], c["r"], c["p"])].append(c)
        for (cfg, r, p), cs in by.items():
            seeds, nv, no, S, ideal_po, ideal_f = [], [], [], [], [], []
            ok_ideal = True
            for c in sorted(cs, key=lambda x: x["seed"]):
                inst = insts[(c["p"], c["seed"])]
                m = C.counts_metrics(inst, c["counts"])
                seeds.append(c["seed"]); nv.append(m["n_valid"]); no.append(m["n_opt"]); S.append(m["shots"])
                idl = c["ideal"] or IDEAL_LOOKUP.get((c["p"], c["seed"], cfg, r))
                if idl:
                    ideal_po.append(idl["p_opt"]); ideal_f.append(idl["feasible"])
                else:
                    ok_ideal = False
            units.append(dict(run=run_label, source=source, arm=j["arm"], job_id=j["job_id"], dd=j["dd"], ddseq=j["ddseq"],
                              twirl=j["twirl"], config=cfg, r=r, p=p, m=2, seeds=seeds,
                              nv=np.array(nv, float), no=np.array(no, float), S=np.array(S, float),
                              ideal_po=np.array(ideal_po) if ok_ideal else None,
                              ideal_f=np.array(ideal_f) if ok_ideal else None,
                              t_shot=t_shot_run, usage_s=j["usage_s"], job_shots_per_circ=j["shots"],
                              job_ncirc=len(j["circuits"])))
    return units


def stats_of_units(units, rng, B=C.N_BOOT):
    """Egy cella (vagy csoport) osszes mutatoja. units: 1 elem = egy job; tobb elem = replikatumok (ketszintu bootstrap:
    job, majd a jobon belul a peldany)."""
    U = units
    nv = sum(u["nv"].sum() for u in U); no = sum(u["no"].sum() for u in U); S = sum(u["S"].sum() for u in U)
    shots_w = np.array([u["S"].sum() for u in U])
    t_shot = float(np.sum([u["t_shot"] * u["S"].sum() for u in U if u["t_shot"]]) / shots_w.sum()) if all(u["t_shot"] for u in U) else None
    res = dict(n_jobs=len(U), n_inst=len({s for u in U for s in u["seeds"]}), n_circuits=int(sum(len(u["seeds"]) for u in U)),
               shots_total=int(S), shots_per_circuit=sorted({int(x) for u in U for x in u["S"]}))
    p_valid, p_cond, p_shot = nv / S, (no / nv if nv else float("nan")), no / S
    res.update(n_valid=int(nv), n_opt=int(no), p_valid=p_valid, p_opt_given_valid=p_cond, p_shot=p_shot,
               wilson_p_valid=C.wilson(nv, S), wilson_p_opt_given_valid=C.wilson(no, nv), wilson_p_shot=C.wilson(no, S))

    # klaszteres bootstrap (peldany; tobb job eseten job -> peldany)
    pv, pc, ps = np.empty(B), np.empty(B), np.empty(B)
    if len(U) == 1:
        u = U[0]
        n = len(u["S"])
        idx = rng.integers(0, n, (B, n))
        bnv, bno, bS = u["nv"][idx].sum(1), u["no"][idx].sum(1), u["S"][idx].sum(1)
        pv, ps = bnv / bS, bno / bS
        pc = np.where(bnv > 0, bno / np.maximum(bnv, 1), np.nan)
    else:
        for b in range(B):
            sn = sv = ss = 0.0
            for ji in rng.integers(0, len(U), len(U)):
                u = U[ji]
                n = len(u["S"])
                ii = rng.integers(0, n, n)
                sn += u["no"][ii].sum(); sv += u["nv"][ii].sum(); ss += u["S"][ii].sum()
            pv[b], ps[b] = sv / ss, sn / ss
            pc[b] = sn / sv if sv > 0 else np.nan
    res["boot_p_valid"] = C.ci(pv); res["boot_p_shot"] = C.ci(ps)
    res["boot_p_opt_given_valid"] = C.ci(pc[~np.isnan(pc)]) if (~np.isnan(pc)).any() else (float("nan"),) * 2

    # peldanyonkenti (jobokon osszevont) p
    per = defaultdict(lambda: [0.0, 0.0, 0.0])
    for u in U:
        for s, a, b, c_ in zip(u["seeds"], u["no"], u["nv"], u["S"]):
            per[s][0] += a; per[s][1] += b; per[s][2] += c_
    pi = np.array([v[0] / v[2] for v in per.values()])
    res["per_instance_p_shot"] = {int(s): v[0] / v[2] for s, v in per.items()}
    res["frac_instances_zero_opt"] = float(np.mean(pi == 0))

    # TTS (loves) -- a mintaatlag p-bol; a nemlinearitas miatt a peldanyonkenti medianok/legrosszabb is
    res["tts_shots"] = C.tts_shots(p_shot)
    res["tts_shots_ci"] = (C.tts_shots(res["boot_p_shot"][1]), C.tts_shots(res["boot_p_shot"][0]))
    res["tts_shots_wilson_ci"] = (C.tts_shots(res["wilson_p_shot"][1]), C.tts_shots(res["wilson_p_shot"][0]))
    res["tts_shots_lower_bound_if_zero"] = C.tts_shots(res["wilson_p_shot"][1]) if no == 0 else None
    tpi = np.array([C.tts_shots(x) for x in pi])
    res["tts_shots_inst_median"] = float(np.median(tpi)); res["tts_shots_inst_worst"] = float(np.max(tpi))
    res["tts_shots_inst_mean"] = float(np.mean(tpi)) if np.isfinite(tpi).all() else float("inf")
    # 'erveyes TTS': feltetes alak, ervenyes mintakra szamolva, majd /P_valid lovesre
    # (az optimum mindig ervenyes, ezert elso rendben egybeesik a fentivel: lasd merokeret.md)
    if nv > 0 and 0 < p_valid:
        res["tts_valid_shots"] = C.tts_shots(p_cond) / p_valid
        lo_hi = res["boot_p_opt_given_valid"]
        res["tts_valid_shots_ci"] = (C.tts_shots(lo_hi[1]) / res["boot_p_valid"][1], C.tts_shots(lo_hi[0]) / res["boot_p_valid"][0]) \
            if not math.isnan(lo_hi[0]) else (float("nan"),) * 2
    else:
        res["tts_valid_shots"] = float("inf"); res["tts_valid_shots_ci"] = (float("nan"),) * 2
    res["t_shot_s"] = t_shot
    if t_shot:
        res["tts_qpu_s"] = res["tts_shots"] * t_shot
        res["tts_qpu_s_ci"] = tuple(x * t_shot for x in res["tts_shots_ci"])
        res["tts_valid_qpu_s"] = res["tts_valid_shots"] * t_shot
        res["tts_qpu_s_per_job_tshot"] = None
        # erzekenyseg: a job sajat t_shot-javal (ahol a job ideje ismert)
        uj = [u for u in U if u["usage_s"]]
        if len(U) == 1 and uj:
            res["t_shot_job_s"] = uj[0]["usage_s"] / (uj[0]["job_shots_per_circ"] * uj[0]["job_ncirc"])
            res["tts_qpu_s_per_job_tshot"] = res["tts_shots"] * res["t_shot_job_s"]
    # ideal
    if all(u["ideal_po"] is not None for u in U):
        ip = np.concatenate([u["ideal_po"] for u in U]); ifp = np.concatenate([u["ideal_f"] for u in U])
        res["ideal_p_shot"] = float(ip.mean()); res["ideal_p_valid"] = float(ifp.mean())
        res["ideal_p_opt_given_valid"] = float(ip.sum() / ifp.sum())
        n = len(ip)
        idx = rng.integers(0, n, (B, n))
        res["ideal_boot_p_shot"] = C.ci(ip[idx].mean(1))
        res["ideal_tts_shots"] = C.tts_shots(res["ideal_p_shot"])
    return res


def label_of(u):
    o = []
    o.append("tw" if u["twirl"] else "tw-")
    o.append(("DD:" + (u["ddseq"] or "x")) if u["dd"] else "DD-")
    return " ".join(o)


def main():
    t0 = time.time()
    insts = C.load_instances()
    qpu = C.qpu_seconds_check()
    rng = np.random.default_rng(C.SEED)
    rows, all_units = [], []
    for rid in C.RUNS:
        jobs = C.load_run(rid)
        ts = qpu[rid]["t_shot_ms"] / 1000.0
        units = build_units(jobs, rid, insts, ts, "hw")
        all_units += units
    # helyi FakeKingston-szimulaciok
    import glob
    for key, pats in C.LOCAL_SIM.items():
        files = []
        for pt in pats:
            files += sorted(glob.glob(C.P(pt)))
        jobs = C.load_files(files)
        all_units += build_units(jobs, key, insts, None, "fake")
    # cellak
    for u in all_units:
        st = stats_of_units([u], rng)
        row = dict(run=u["run"], source=u["source"], arm=u["arm"], job_id=u["job_id"], options=label_of(u), config=u["config"], r=u["r"],
                   p=u["p"], seeds=u["seeds"], t_shot_run_s=u["t_shot"])
        row.update(st)
        rows.append(row)
        if u["ideal_po"] is not None and u["source"] == "hw":
            pass
    # replikatum-csoportok (ketszintu bootstrap)
    def pick(source, run, arm_pred, cfg, r):
        return [u for u in all_units if u["source"] == source and u["run"] == run and arm_pred(u) and u["config"] == cfg and u["r"] == r and u["p"] == 4]
    groups = {
        "G1: cp_seq r=3, twirling be, DD ki (valódi replikátumok)": (
            pick("hw", 1, lambda u: not u["dd"], "cp_seq", 3) + pick("hw", 2, lambda u: not u["dd"], "cp_seq", 3)
            + pick("hw", 3, lambda u: u["arm"] in ("J1_main12", "J2_A1", "J2_A2"), "cp_seq", 3)
            + pick("hw", 4, lambda u: u["arm"] == "J4_ref12", "cp_seq", 3)),
        "G2: cp_seq r=3, twirling be, DD XpXm": (
            pick("hw", 1, lambda u: u["dd"], "cp_seq", 3) + pick("hw", 2, lambda u: u["dd"], "cp_seq", 3)
            + pick("hw", 3, lambda u: u["arm"] == "J2_xpxm", "cp_seq", 3)),
        "G3: cp_seq r=3, twirling ki, DD ki (5.–7. futás is, 30 példány)": (
            pick("hw", 3, lambda u: u["arm"] == "J2_notwirl", "cp_seq", 3) + pick("hw", 4, lambda u: u["arm"] == "J4_notwirl12", "cp_seq", 3)
            + pick("hw", 5, lambda u: True, "cp_seq", 3) + pick("hw", 6, lambda u: True, "cp_seq", 3) + pick("hw", 7, lambda u: True, "cp_seq", 3)),
        "G4: pen r=3 (λ=2γmax), twirling ki": (
            pick("hw", 4, lambda u: u["arm"] == "J4_notwirl12", "pen", 3) + pick("hw", 6, lambda u: True, "pen", 3)),
    }
    grows = []
    for name, us in groups.items():
        assert us, name
        st = stats_of_units(us, rng)
        grows.append(dict(group=name, members=[f"{u['run']}:{u['arm']}" for u in us], **st))
    # 7. futas: a 15 uj peldany (az 1013-as horgony nelkul) -- ez a 3,98% / 0,68-1,26% osszevetes alapja
    def drop_seed(u, seed):
        keep = [i for i, s in enumerate(u["seeds"]) if s != seed]
        v = dict(u)
        for k in ("seeds",):
            v[k] = [u[k][i] for i in keep]
        for k in ("nv", "no", "S", "ideal_po", "ideal_f"):
            v[k] = u[k][keep] if u[k] is not None else None
        return v
    j7 = [u for u in all_units if u["source"] == "hw" and u["run"] == 7 and u["p"] == 4]
    j6 = [u for u in all_units if u["source"] == "hw" and u["run"] == 6 and u["p"] == 4]
    km7 = drop_seed([u for u in j7 if u["config"] == "cp_seq"][0], 1013)
    st = stats_of_units([km7], rng)
    rows.append(dict(run=7, source="hw", arm="J7_pen_lam12 [15 új]", job_id=km7["job_id"], options=label_of(km7),
                     config="cp_seq", r=3, p=4, seeds=km7["seeds"], t_shot_run_s=km7["t_shot"], **st))
    # parositott osszevetesek (peldany-bootstrap, ugyanazokon a peldanyokon)
    def paired_ratio(a, b):
        sa = dict(zip(a["seeds"], a["no"] / a["S"])); sb = dict(zip(b["seeds"], b["no"] / b["S"]))
        common = sorted(set(sa) & set(sb))
        x = np.array([sa[s] for s in common]); y = np.array([sb[s] for s in common])
        n = len(common)
        idx = rng.integers(0, n, (C.N_BOOT, n))
        ratio = x[idx].mean(1) / np.maximum(y[idx].mean(1), 1e-12)
        return dict(n=n, mean_a=float(x.mean()), mean_b=float(y.mean()), ratio=float(x.mean() / y.mean()),
                    ratio_ci=C.ci(ratio), a_wins=int((x > y).sum()))
    paired = []
    for u in j7:
        if u["config"].startswith("pen"):
            if len(u["seeds"]) < 15:
                continue
            paired.append(dict(run=7, a="cp_seq r=3 (15 új)", b=f"{u['config']} r={u['r']}", **paired_ratio(km7, u)))
    km6 = [u for u in j6 if u["config"] == "cp_seq"][0]
    for u in j6:
        if u["config"] == "pen":
            paired.append(dict(run=6, a="cp_seq r=3 (15)", b="pen r=3 (λ=2γmax)", **paired_ratio(km6, u)))
    json.dump(dict(rows=rows, groups=grows, paired=paired, qpu=qpu, ideal_lookup_n=len(IDEAL_LOOKUP), elapsed_s=time.time() - t0),
              open(os.path.join(OUT, "hw_cells.json"), "w"), default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o), indent=1)
    print("cells", len(rows), "groups", len(grows), "elapsed", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
