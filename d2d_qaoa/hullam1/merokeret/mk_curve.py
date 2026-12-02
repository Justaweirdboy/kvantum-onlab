"""3. lepes: 'megkulonbozteheto-e a veletlentol' gorbe a twirling nelkuli melysegsorbol (4. futas J4_notwirl12: r=1,2,3,4,6;
5. futas J5_m3test: r=3,6,8). Kimenet: adatok/curve.json. Nem kuld semmit hardverre."""
import sys
sys.dont_write_bytecode = True
import json
import os

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mk_common as C  # noqa: E402

OUT = os.path.join(C.HERE, "adatok")
NULL_VALID = 81 / 4096
NULL_OPT_FULL = 1 / 4096
NULL_OPT_VALID = 1 / 81


def cell(jobs_arm, cfg, r, insts):
    cs = [c for j in jobs_arm for c in j["circuits"] if c["kind"] == "qaoa" and c["config"] == cfg and c["r"] == r and c["p"] == 4]
    cs.sort(key=lambda c: c["seed"])
    nv, no, S = [], [], []
    for c in cs:
        m = C.counts_metrics(insts[(4, c["seed"])], c["counts"])
        nv.append(m["n_valid"]); no.append(m["n_opt"]); S.append(m["shots"])
    cz = [c["cz"] for c in cs if c.get("cz")]
    return dict(nv=np.array(nv, float), no=np.array(no, float), S=np.array(S, float), seeds=[c["seed"] for c in cs],
                cz_mean=float(np.mean(cz)) if cz else None)


def analyse(u, rng):
    nv, no, S = u["nv"].sum(), u["no"].sum(), u["S"].sum()
    n = len(u["S"])
    idx = rng.integers(0, n, (C.N_BOOT, n))
    bv = u["nv"][idx].sum(1) / u["S"][idx].sum(1)
    bo = u["no"][idx].sum(1) / u["S"][idx].sum(1)
    wv, wo = C.wilson(nv, S), C.wilson(no, S)
    cv, co = C.ci(bv), C.ci(bo)
    d = dict(n_inst=n, shots=int(S), cz_mean=u["cz_mean"], p_valid=nv / S, p_valid_wilson=wv, p_valid_boot=cv, p_shot=no / S,
             p_shot_wilson=wo, p_shot_boot=co, n_opt=int(no),
             per_inst_p_valid=(u["nv"] / u["S"]).tolist(), per_inst_p_shot=(u["no"] / u["S"]).tolist())
    inside = lambda x, ci_: ci_[0] <= x <= ci_[1]  # noqa: E731
    d["valid_vs_81_4096"] = dict(null=NULL_VALID, in_wilson=inside(NULL_VALID, wv), in_boot=inside(NULL_VALID, cv),
                                 indistinguishable=inside(NULL_VALID, wv) and inside(NULL_VALID, cv))
    d["opt_vs_1_4096"] = dict(null=NULL_OPT_FULL, in_wilson=inside(NULL_OPT_FULL, wo), in_boot=inside(NULL_OPT_FULL, co),
                              indistinguishable=inside(NULL_OPT_FULL, wo) and inside(NULL_OPT_FULL, co),
                              expected_counts=NULL_OPT_FULL * S)
    d["opt_vs_1_81"] = dict(null=NULL_OPT_VALID, in_wilson=inside(NULL_OPT_VALID, wo), in_boot=inside(NULL_OPT_VALID, co),
                            indistinguishable=inside(NULL_OPT_VALID, wo) and inside(NULL_OPT_VALID, co))
    wc = C.wilson(no, nv)
    bc = idx = None
    d["p_opt_given_valid"] = no / nv if nv else None
    d["p_opt_given_valid_wilson"] = wc
    d["cond_vs_1_81"] = dict(null=NULL_OPT_VALID, in_wilson=wc[0] <= NULL_OPT_VALID <= wc[1])
    return d


def binom_two_sided(k, n, p0):
    """Ketoldali pontos binomialis p-ertek (a 'kisebb valoszinusegu vagy egyenlo' modszer), logaritmikus szamolassal."""
    from math import lgamma, log, exp
    def lpmf(i):
        return lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1) + i * log(p0) + (n - i) * log(1 - p0)
    lk = lpmf(k)
    tot = 0.0
    lo = max(0, int(n * p0 - 12 * (n * p0 * (1 - p0)) ** 0.5) - 5)
    hi = min(n, int(n * p0 + 12 * (n * p0 * (1 - p0)) ** 0.5) + 5)
    for i in range(lo, hi + 1):
        li = lpmf(i)
        if li <= lk + 1e-12:
            tot += exp(li)
    if k < lo or k > hi:
        return 0.0 if k > hi else 1.0
    return min(1.0, tot)


def main():
    insts = C.load_instances()
    rng = np.random.default_rng(C.SEED + 3)
    j4 = [j for j in C.load_run(4) if j["arm"] == "J4_notwirl12"]
    j5 = C.load_run(5)
    j6 = C.load_run(6)
    j7 = C.load_run(7)
    curve = []
    for r, src, name in [(1, j4, "J4"), (2, j4, "J4"), (3, j4, "J4"), (4, j4, "J4"), (6, j4, "J4"),
                         (3, j5, "J5"), (6, j5, "J5"), (8, j5, "J5")]:
        u = cell(src, "cp_seq", r, insts)
        d = analyse(u, rng)
        d.update(run=name, r=r)
        for key, (null, nn) in dict(p_valid_binom=(NULL_VALID, "nv"), p_opt_1_4096_binom=(NULL_OPT_FULL, "no"), p_opt_1_81_binom=(NULL_OPT_VALID, "no")).items():
            k = int(u[nn].sum())
            n = int(u["S"].sum())
            d[key] = binom_two_sided(k, n, null)
        curve.append(d)
    # sodras-ellenorzes: ugyanaz a konfig (r=3, r=6) a 4. es az 5. futasban, ugyanazokon az 5 peldanyon; plusz a 15 peldanyos r=3 futasok
    drift = {}
    for r in (3, 6):
        a = [c for c in curve if c["run"] == "J4" and c["r"] == r][0]
        b = [c for c in curve if c["run"] == "J5" and c["r"] == r][0]
        drift[f"r={r}"] = dict(J4_p_shot=a["p_shot"], J5_p_shot=b["p_shot"], J4_p_valid=a["p_valid"], J5_p_valid=b["p_valid"],
                               diff_p_shot_boot=None)
        # peldanyonkenti parositott kulonbseg bootstrap
        x = np.array(a["per_inst_p_shot"]); y = np.array(b["per_inst_p_shot"])
        idx = rng.integers(0, len(x), (C.N_BOOT, len(x)))
        drift[f"r={r}"]["diff_p_shot_boot"] = C.ci((y[idx] - x[idx]).mean(1))
        drift[f"r={r}"]["diff_p_shot"] = float((y - x).mean())
        xv = np.array(a["per_inst_p_valid"]); yv = np.array(b["per_inst_p_valid"])
        drift[f"r={r}"]["diff_p_valid"] = float((yv - xv).mean())
        drift[f"r={r}"]["diff_p_valid_boot"] = C.ci((yv[idx] - xv[idx]).mean(1))
    extra = {}
    for name, src in (("J6_r3_15inst", j6), ("J7_r3_16inst", j7)):
        u = cell(src, "cp_seq", 3, insts)
        extra[name] = analyse(u, rng)
    json.dump(dict(curve=curve, drift=drift, extra=extra, nulls=dict(valid=NULL_VALID, opt_full=NULL_OPT_FULL, opt_valid=NULL_OPT_VALID)),
              open(os.path.join(OUT, "curve.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    for d in curve:
        print(d["run"], "r=", d["r"], "CZ", d["cz_mean"], "Pv %.4f [%.4f,%.4f] boot[%.4f,%.4f]" % ((d["p_valid"],) + tuple(d["p_valid_wilson"]) + tuple(d["p_valid_boot"])),
              "| pshot %.5f W[%.5f,%.5f] B[%.5f,%.5f] nopt=%d" % ((d["p_shot"],) + tuple(d["p_shot_wilson"]) + tuple(d["p_shot_boot"]) + (d["n_opt"],)),
              "| indist valid:%s opt4096:%s opt81:%s" % (d["valid_vs_81_4096"]["indistinguishable"], d["opt_vs_1_4096"]["indistinguishable"], d["opt_vs_1_81"]["indistinguishable"]),
              "p_binom v=%.2g o4096=%.2g o81=%.2g" % (d["p_valid_binom"], d["p_opt_1_4096_binom"], d["p_opt_1_81_binom"]))
    print(json.dumps(drift, indent=0))


if __name__ == "__main__":
    main()
