"""m3 gépi kapu (terv_m3.md 7. pont), mechanikus. Bemenet: m3/noisy/cz_table.json, m3/noisy/m1_*.json.
  python m3_gate.py --depth            jelöltenként a mélység (CZ <= 900 mindkét karon; max_r min_kar átlagos M1 nyers P(opt), kiválasztó 10)
  python m3_gate.py --gate QPU_S [--usage PCT] [--tm4-lezarva]     a kapu a 30 tesztpéldány M1-sorain -> m3/gate_m3.json
Erőmodell (a tm4 gate_compute-jával azonos szerkezet, egy modell): Var(Z_i) = Var_i(Z_i^M1) + binomiális lövészaj (480 lövés,
M1 P-k, / M̄^2) + σ_extra^2; SE = sqrt(Var/N); df = N - J (Welch-közelítés job-blokkokra); nemcentrális t, kétoldali α = 5%.
Minden jelölt elsődleges kontrasztja Z (arány-kontraszt, a második kar az alap); a nyers Δ leíró (a kapuban nem szerepel).
QPU-modell (tm4_config): számlázott = max(1,047·m + 3,95; 1,29·m), m = Σ lövés·(időtartam + 250 µs); job ≤ 28,5 s számlázott,
jobonként SPAM 2 × 512 (3 µs) és horgony 512 lövés (a tm3 horgony-időtartamával, 15 µs-mal közelítve); ≤ 175 pub/job."""
import sys

sys.dont_write_bytecode = True
import json  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ND = os.path.join(HERE, "noisy")
CAND = {"K1": ("T2_3", "c3", "d3", "Z"), "K2": ("T3_3", "c3", "d3", "Z"), "K3": ("L4", "c3", "o3km", "Z"), "K4": ("L4", "c3", "o3pen", "Z")}
CZ_MAX = 900
SHOTS = 480
SIG = 0.645                      # tm3 T(4,4) nyers (csomag_tm4/logs/z_szoras_kalibracio.out)
SIG_SENS = [0.34, 0.0]
JOB_S, REP, SPAM_US, ANCH_US, MAXPUB = 28.5, 250e-6, 3.0, 15.0, 175
ALPHA = 0.05
P_FLOOR, RAND_MULT = 0.005, 3.0


def load(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def m1_rows(model, arm, r, role):
    out = []
    for fn in os.listdir(ND):
        if fn.startswith(f"m1_{model}_{arm}_r{r}_{role}_p"):
            out += load(os.path.join(ND, fn))["rows"]
    return {x["seed"]: x for x in out}


def mean_cz(model, arm, r):
    rows = [x for x in load(os.path.join(ND, "cz_table.json"))["rows"] if x["model"] == model and x["arm"] == arm and x["r"] == r]
    return (float(np.mean([x["cz"] for x in rows])), float(np.mean([x["dur_us"] for x in rows]))) if rows else (None, None)


def depth(k):
    model, a, b, _ = CAND[k]
    cands = []
    for r in (1, 2, 3):
        ca, cb = mean_cz(model, a, r)[0], mean_cz(model, b, r)[0]
        if ca is None or cb is None or max(ca, cb) > CZ_MAX:
            continue
        ra, rb = m1_rows(model, a, r, "selection"), m1_rows(model, b, r, "selection")
        if len(ra) < 10 or len(rb) < 10:
            cands.append(dict(r=r, cz=[ca, cb], missing=True))
            continue
        ma = float(np.mean([x["p_opt_raw"] for x in ra.values()]))
        mb = float(np.mean([x["p_opt_raw"] for x in rb.values()]))
        cands.append(dict(r=r, cz=[ca, cb], m1_sel=[ma, mb], score=min(ma, mb)))
    ok = [c for c in cands if "score" in c]
    best = max(ok, key=lambda c: c["score"])["r"] if ok and len(ok) == len(cands) else None
    return dict(candidates=cands, r=best)


def power_at(est, se, df):
    from scipy import stats
    if not se > 0:
        return 1.0
    tc = stats.t.ppf(1 - ALPHA / 2, df)
    v = float(stats.nct.sf(tc, df, est / se) + stats.nct.cdf(-tc, df, est / se))
    return 1.0 if math.isnan(v) else v


def n_instances(qpu_s, dur_a_us, dur_b_us):
    per_inst = SHOTS * ((dur_a_us + dur_b_us) * 1e-6 + 2 * REP)
    fixed = 2 * 512 * (SPAM_US * 1e-6 + REP) + 512 * (ANCH_US * 1e-6 + REP)

    def billed(m):
        return max(1.047 * m + 3.95, 1.29 * m)
    n_job = 0
    while 2 * (n_job + 1) + 3 <= MAXPUB and billed(fixed + (n_job + 1) * per_inst) <= JOB_S:
        n_job += 1
    J = int(qpu_s // JOB_S)
    return dict(n_per_job=n_job, jobs=J, N=n_job * J, job_billed_s=billed(fixed + n_job * per_inst))


def gate_one(k, r, qpu_s):
    model, a, b, kind = CAND[k]
    ra, rb = m1_rows(model, a, r, "test"), m1_rows(model, b, r, "test")
    seeds = sorted(set(ra) & set(rb))
    if len(seeds) < 30:
        return dict(model=model, r=r, missing_test_rows=30 - len(seeds), GO=False)
    Pa = np.array([ra[s]["p_opt_raw"] for s in seeds])
    Pb = np.array([rb[s]["p_opt_raw"] for s in seeds])
    randa = float(np.mean([ra[s]["rand_p_opt"] for s in seeds]))
    randb = float(np.mean([rb[s]["rand_p_opt"] for s in seeds]))
    Ma, Mb = float(Pa.mean()), float(Pb.mean())
    floor_ok = bool(Ma >= P_FLOOR and Mb >= P_FLOOR and Ma >= RAND_MULT * randa and Mb >= RAND_MULT * randb)
    da, db = mean_cz(model, a, r)[1], mean_cz(model, b, r)[1]
    q = n_instances(qpu_s, da, db)
    N, J = q["N"], q["jobs"]
    out = dict(model=model, arms=[a, b], r=r, n_test=len(seeds), M1_mean=[Ma, Mb], rand_mean=[randa, randb], floor_ok=floor_ok,
               cz=[mean_cz(model, a, r)[0], mean_cz(model, b, r)[0]], dur_us=[da, db], qpu=q)
    if N < 2 or J < 1:
        out.update(GO=False, reason="QPU-keret nem elég")
        return out
    df = max(N - J, 1)
    shot = float(np.mean(Pa * (1 - Pa) / SHOTS / (Ma ** 2 if kind == "Z" else 1) + Pb * (1 - Pb) / SHOTS / (Mb ** 2 if kind == "Z" else 1)))
    if kind == "Z":
        z = Pa / Ma - Pb / Mb
        vb = float(z.var(ddof=1))
        pw = {}
        for s in [SIG] + SIG_SENS:
            se = math.sqrt((vb + shot + s * s) / N)
            pw[f"sigma_{s}"] = {"-0.20": power_at(-0.20, se, df), "-0.10": power_at(-0.10, se, df), "se": se}
        main = pw[f"sigma_{SIG}"]
        power_ok = bool(main["-0.20"] >= 0.80 and main["-0.10"] >= 0.50)
        out.update(var_between_M1=vb, shot_var=shot, mean_Z_M1=float(z.mean()), power=pw, power_ok=power_ok)
    else:
        d = Pa - Pb
        vb = float(d.var(ddof=1))
        dm = float(d.mean())
        pw = {}
        for s in [SIG] + SIG_SENS:
            se = math.sqrt((vb + shot + (s * 0.5 * (Ma + Mb)) ** 2) / N)
            pw[f"sigma_{s}"] = {"pred": power_at(dm, se, df), "half": power_at(dm / 2, se, df), "se": se}
        main = pw[f"sigma_{SIG}"]
        power_ok = bool(main["pred"] >= 0.80 and main["half"] >= 0.50)
        out.update(var_between_M1=vb, shot_var=shot, Delta_M1=dm, power=pw, power_ok=power_ok)
    out["GO_sim"] = bool(floor_ok and power_ok)
    return out


def main():
    a = sys.argv[1:]
    if a and a[0] == "--depth":
        res = {k: depth(k) for k in CAND}
        print(json.dumps(res, indent=1))
        with open(os.path.join(HERE, "depth_m3.json"), "w", encoding="utf-8") as f:
            json.dump(res, f, indent=1)
        return
    if a and a[0] == "--gate":
        qpu = float(a[1])
        usage = float(a[a.index("--usage") + 1]) if "--usage" in a else None
        tm4 = "--tm4-lezarva" in a
        dep = load(os.path.join(HERE, "depth_m3.json"))
        res = {k: (gate_one(k, dep[k]["r"], qpu) if dep[k]["r"] else dict(GO_sim=False, reason="nincs 900 CZ alatti mélység")) for k in CAND}
        pick = None
        for grp in (("K1", "K2"), ("K3", "K4")):
            z = [k for k in grp if res[k].get("GO_sim")]
            if z:
                pick = max(z, key=lambda k: res[k]["power"][f"sigma_{SIG}"]["-0.20"])
                break
        resources_ok = bool(tm4 and usage is not None and usage < 45 and qpu <= 150)
        out = dict(qpu_s=qpu, usage_pct=usage, tm4_lezarva=tm4, sigma_extra=SIG, sigma_sens=SIG_SENS, candidates=res,
                   pick=pick, resources_ok=resources_ok, GO=bool(pick and resources_ok))
        with open(os.path.join(HERE, "gate_m3.json"), "w", encoding="utf-8") as f:
            json.dump(out, f, indent=1, ensure_ascii=False)
        print(json.dumps(out, indent=1, ensure_ascii=False))
        return
    print(__doc__)


if __name__ == "__main__":
    main()
