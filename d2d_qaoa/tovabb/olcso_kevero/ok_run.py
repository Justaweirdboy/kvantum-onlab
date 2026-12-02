"""2-3. lepes a terv_ok.md (hash: terv_ok.sha256) szerint: rampa (alt1, star2), idealis P(opt) a 30 tesztpeldanyon, M1 az alt1-re,
gepi korrekcio es itelet.
  python ok_run.py --all          (rampa -> idealis -> M1 -> ertekeles; folytathato)
  python ok_run.py --eval         (csak ertekeles)
Kimenet: ramps.json, ideal.json, m1_alt1.json, eredmeny.json, ok_run.log
"""
import argparse
import math
import time

import numpy as np

import ok_core as K
from ok_core import C, V3, TN, load_json, save_json, os

import noisy8 as N8  # noqa: E402

LOG = os.path.join(K.HERE, "ok_run.log")
VARS = ("alt1", "star2")


def log(*a):
    s = time.strftime("[%H:%M:%S] ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(s + "\n")


def P(name):
    return os.path.join(K.HERE, name)


def tm1_ramp_c():
    e = TN.sels()[0][f"{K.MODEL}|4"]
    return e["dg"], e["db"]


def stage_ramp():
    p = P("ramps.json")
    d = load_json(p) if os.path.exists(p) else {}
    sel = C.get_set(C.HERE, K.MODEL, "selection", 10)
    for kind in VARS:
        if kind in d:
            continue
        t0 = time.time()
        sims = [K.KMSimK(i, st, kind) for i, st in sel]
        res = C.strip_profile(V3.select_ramp_full(sims, "cp_seq", 4))
        res["time_s"] = time.time() - t0
        d[kind] = res
        save_json(p, d)
        log(f"ramp {kind}: dg={res['dg']:.3f} db={res['db']:.3f} e_rel={res['e_rel']:.4f} interior={res['interior']} [{res['time_s']:.0f}s]")
    return d


def stage_ideal(ramps):
    p = P("ideal.json")
    if os.path.exists(p):
        return load_json(p)
    rows_ref = load_json(os.path.join(C.HERE, "noisy2_T4_4.json"))["rows"]
    cref = {x["seed"]: x for x in rows_ref if x["role"] == "test" and x["r"] == 4 and x["fam"] == "c"}
    rows = []
    for inst, st in C.get_set(C.HERE, K.MODEL, "test", 30):
        row = dict(seed=inst["seed"])
        for kind, (dg, db) in [("seq", tm1_ramp_c())] + [(k, (ramps[k]["dg"], ramps[k]["db"])) for k in VARS]:
            sim = K.KMSimK(inst, st, kind)
            x = C.ramp(dg, db, 4)
            pr = sim.evolve(np.array(x[:4])[None, :], list(x[4:]))[0]
            row[kind] = float(pr[sim.is_opt].sum())
        row["seq_vs_noisy2"] = abs(row["seq"] - cref[inst["seed"]]["ideal_p_opt"])
        rows.append(row)
    out = dict(rows=rows, mean={k: float(np.mean([r[k] for r in rows])) for k in ("seq", *VARS)},
               max_seq_dev=float(max(r["seq_vs_noisy2"] for r in rows)))
    save_json(p, out)
    log("ideal mean:", {k: round(v, 5) for k, v in out["mean"].items()}, "max seq dev vs noisy2:", f"{out['max_seq_dev']:.1e}")
    return out


def m1_row(inst, st, kind, dg, db, Pm):
    from qiskit.quantum_info import Statevector
    x = C.ramp(dg, db, 4)
    qc = K.circ(inst, x, kind)
    t12, cz, czs, bs = K.cz_ring(qc, K.layout_c())
    try:
        dur = float(V3.H.circuit_duration_s(V3.embed(t12, TN.ring(), V3.H.get_fake().target.num_qubits)) * 1e6)
    except Exception:  # noqa: BLE001
        dur = None
    base = C.BinBase(inst)
    opt = np.unique(C.bin_index(inst, np.array(st["opt_assignments"])))
    ops, perm = N8.local_ops(t12)
    pid = np.abs(Statevector(qc).data) ** 2
    dev = float(np.abs(N8.ideal_local(ops, perm) - pid).max())
    assert dev < 1e-6, dev
    t0 = time.time()
    q, info = N8.sim_m1(ops, perm, "q1", Pm)
    pv = N8.marginal(q, perm)
    valid = float(pv[base.feas].sum())
    raw = float(pv[opt].sum())
    return dict(seed=inst["seed"], kind=kind, dg=dg, db=db, cz=cz, cz_all=[int(c) for c in czs], dur_us=dur, valid=valid,
                p_opt_raw=raw, ideal_p_opt=float(pid[opt].sum()), ideal_valid=float(pid[base.feas].sum()), ideal_dev=dev,
                sim_s=time.time() - t0)


def stage_m1(ramps, kind="alt1", seeds=None, part=None):
    """seeds/part: parhuzamos munkas (a reszfajlokat a --merge fesuli az m1_{kind}.json-ba)"""
    p = P(f"m1_{kind}.json" if part is None else f"m1_{kind}_part{part}.json")
    d = load_json(p) if os.path.exists(p) else dict(meta=dict(m1="fit_M1.json, q1 kalibracio (mint tm_noisy2.one)", kind=kind), rows=[])
    done = {r["seed"] for r in d["rows"]}
    Pm = N8.m1_params()
    dg, db = ramps[kind]["dg"], ramps[kind]["db"]
    for inst, st in C.get_set(C.HERE, K.MODEL, "test", 30):
        if inst["seed"] in done or (seeds is not None and inst["seed"] not in seeds):
            continue
        t0 = time.time()
        row = m1_row(inst, st, kind, dg, db, Pm)
        d["rows"].append(row)
        save_json(p, d)
        log(f"M1 {kind} i{row['seed']} cz={row['cz']} dur={row['dur_us']} raw={row['p_opt_raw']:.4f} ideal={row['ideal_p_opt']:.4f} "
            f"valid={row['valid']:.3f} dev={row['ideal_dev']:.1e} [{time.time()-t0:.0f}s]")
    return d


# ----------------------------------------------------------------------------------------------
# ertekeles (terv_ok.md, Dontesi szabaly)
# ----------------------------------------------------------------------------------------------
def h_exp(cz, h282, h840):
    return math.exp(math.log(h282) + (math.log(h840) - math.log(h282)) * (cz - 282) / (840 - 282))


def h_loglin(cz, h282, h840):
    return h282 + (h840 - h282) * (math.log(cz) - math.log(282)) / (math.log(840) - math.log(282))


KM = {"alacsony": lambda cz: h_exp(cz, 0.82, 0.62), "kozepso": lambda cz: h_exp(cz, 0.88, 0.68),
      "magas": lambda cz: h_exp(cz, 0.91, 0.74), "ln CZ-ben linearis": lambda cz: h_loglin(cz, 0.88, 0.68),
      "lapos 0,68": lambda cz: 0.68}
HD = (0.85, 0.89, 0.93)


def tci(v):
    from scipy import stats
    v = np.asarray(v, float)
    m, se = float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(v)))
    q = float(stats.t.ppf(0.975, len(v) - 1))
    return dict(mean=m, lo=m - q * se, hi=m + q * se, se=se, n=len(v))


def verdict(ci):
    if ci["lo"] > 0:
        return "varhatoan a d_r4 elott"
    if ci["mean"] > 0:
        return "nem dontheto"
    return "nem kerul ele"


def judge(Pv, Pd, cz):
    sc, npos = {}, 0
    for kn, f in KM.items():
        for hd in HD:
            ci = tci(f(cz) * Pv - hd * Pd)
            sc[f"KM {kn} | pen {hd}"] = ci
            npos += ci["mean"] > 0
    mid = sc["KM kozepso | pen 0.89"]
    return dict(cz=cz, h_c_mid=KM["kozepso"](cz), h_c_star={str(hd): hd * float(Pd.mean()) / float(Pv.mean()) for hd in HD},
                middle=mid, verdict=verdict(mid), n_positive_of_15=int(npos), scenarios=sc)


def stage_eval():
    rows = load_json(os.path.join(C.HERE, "noisy2_T4_4.json"))["rows"]
    d4 = {x["seed"]: x for x in rows if x["role"] == "test" and x["fam"] == "d" and x.get("lam") == "0.25gmax" and x["r"] == 4}
    c4 = {x["seed"]: x for x in rows if x["role"] == "test" and x["fam"] == "c" and x["r"] == 4}
    m1 = load_json(P("m1_alt1.json"))["rows"]
    ideal = {r["seed"]: r for r in load_json(P("ideal.json"))["rows"]}
    seeds = [r["seed"] for r in m1]
    assert len(seeds) == 30 and set(seeds) == set(d4) == set(c4), (len(seeds), len(d4), len(c4))
    Pa = np.array([r["p_opt_raw"] for r in m1])
    Pd = np.array([d4[s]["p_opt_raw"] for s in seeds])
    Pc = np.array([c4[s]["p_opt_raw"] for s in seeds])
    ida = np.array([ideal[s]["alt1"] for s in seeds])
    ids = np.array([ideal[s]["star2"] for s in seeds])
    idq = np.array([ideal[s]["seq"] for s in seeds])
    czA = float(np.mean([r["cz"] for r in m1]))
    out = dict(plan_sha256=open(P("terv_ok.sha256")).read().split()[0], seeds=seeds,
               m1_mean=dict(alt1=float(Pa.mean()), c_r4=float(Pc.mean()), d_r4=float(Pd.mean())),
               ideal_mean=dict(alt1=float(ida.mean()), star2=float(ids.mean()), seq_c_r4=float(idq.mean()),
                               d_r4=float(np.mean([d4[s]["ideal_p_opt"] for s in seeds]))),
               cz=dict(alt1=czA, c_r4=float(np.mean([c4[s]["cz"] for s in seeds])), d_r4=float(np.mean([d4[s]["cz"] for s in seeds]))),
               dur_us=dict(alt1=float(np.mean([r["dur_us"] for r in m1 if r["dur_us"]])),
                           c_r4=float(np.mean([c4[s]["dur_us"] for s in seeds if c4[s].get("dur_us")])),
                           d_r4=float(np.mean([d4[s]["dur_us"] for s in seeds if d4[s].get("dur_us")]))),
               m1_over_ideal=dict(alt1=float(Pa.mean() / ida.mean()), c_r4=float(Pc.mean() / idq.mean())),
               m1_diff_alt1_minus_d=tci(Pa - Pd), m1_diff_alt1_minus_c=tci(Pa - Pc), m1_diff_c_minus_d=tci(Pc - Pd))
    out["alt1"] = judge(Pa, Pd, czA)
    Ps = ids * (Pa / ida)                         # star2 helyettesito (terv 5.)
    out["star2_proxy"] = judge(Ps, Pd, 825.0)
    out["star2_proxy"]["m1_proxy_mean"] = float(Ps.mean())
    out["c_r4_reference"] = judge(Pc, Pd, 840.0)
    Ps2 = ids * (Pc / idq)                        # erzekenyseg (utolagos): a c_r4 M1/idealis aranyaval
    out["star2_proxy_c_ratio_posthoc"] = judge(Ps2, Pd, 825.0)
    out["star2_proxy_c_ratio_posthoc"]["m1_proxy_mean"] = float(Ps2.mean())
    if os.path.exists(P("m1_star2.json")):        # utolagos (terv_ok_kieg2.md): a star2 valodi M1-e
        m2 = {r["seed"]: r for r in load_json(P("m1_star2.json"))["rows"]}
        if set(m2) == set(seeds):
            Pr = np.array([m2[s]["p_opt_raw"] for s in seeds])
            out["star2_m1_posthoc"] = judge(Pr, Pd, float(np.mean([m2[s]["cz"] for s in seeds])))
            out["star2_m1_posthoc"]["m1_mean"] = float(Pr.mean())
            out["star2_m1_posthoc"]["dur_us"] = float(np.mean([m2[s]["dur_us"] for s in seeds if m2[s]["dur_us"]]))
            out["star2_m1_posthoc"]["m1_diff_minus_c"] = tci(Pr - Pc)
            out["star2_m1_posthoc"]["m1_diff_minus_d"] = tci(Pr - Pd)
    save_json(P("eredmeny.json"), out)
    log("EVAL alt1:", out["alt1"]["verdict"], {k: round(v, 4) for k, v in out["alt1"]["middle"].items() if k != "n"},
        "npos", out["alt1"]["n_positive_of_15"], "| star2 proxy:", out["star2_proxy"]["verdict"],
        "| M1 means", {k: round(v, 5) for k, v in out["m1_mean"].items()})
    return out


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--all", action="store_true")
    g.add_argument("--eval", action="store_true")
    g.add_argument("--m1-seeds", help="vesszovel elvalasztott seedek (parhuzamos munkas), --part kell")
    g.add_argument("--merge", action="store_true", help="a reszfajlok fesulese az m1_alt1.json-ba, majd ertekeles")
    ap.add_argument("--part")
    ap.add_argument("--kind", default="alt1", choices=VARS)
    a = ap.parse_args()
    if a.m1_seeds:
        stage_m1(load_json(P("ramps.json")), a.kind, {int(s) for s in a.m1_seeds.split(",")}, a.part)
        return
    if a.merge:
        import glob
        p = P(f"m1_{a.kind}.json")
        d = load_json(p) if os.path.exists(p) else dict(meta=dict(m1="fit_M1.json, q1 kalibracio (mint tm_noisy2.one)", kind=a.kind), rows=[])
        have = {r["seed"] for r in d["rows"]}
        for f in sorted(glob.glob(P(f"m1_{a.kind}_part*.json"))):
            for r in load_json(f)["rows"]:
                if r["seed"] not in have:
                    d["rows"].append(r)
                    have.add(r["seed"])
        order = [i["seed"] for i, _ in C.get_set(C.HERE, K.MODEL, "test", 30)]
        d["rows"].sort(key=lambda r: order.index(r["seed"]))
        save_json(p, d)
        log(f"merge: {len(d['rows'])} sor")
    if a.all:
        ramps = stage_ramp()
        stage_ideal(ramps)
        stage_m1(ramps, "alt1")
    stage_eval()


if __name__ == "__main__":
    main()
