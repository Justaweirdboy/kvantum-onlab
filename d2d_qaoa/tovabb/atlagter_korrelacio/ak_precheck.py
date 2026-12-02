"""Elo-ellenorzesek a terv rogzitese elott (a fo futasok elott):
  1. csatolas nelkul az atlagter = pontos (teljes eloszlas, tobb rampa/melyseg), keverő-azonossag;
  2. a korabbi proba (mf_test/mf2/cl) szamainak reprodukalasa ugyanazzal a beallitassal (projektrampa, ugyanazok a peldanyok);
  3. hardver: dekodolas es a tarolt p_opt_post / ideal p_opt visszaadasa; az idealis pontos/szorzat/fa hanyados p = 4, r = 3-on;
  4. IWS-peldanyok (v2, p = 12): optimumszam es a clamp-plafon (1-eps)^p.
Kimenet: precheck.json, precheck.log (stdout)."""
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ak_lib as A  # noqa: E402
import json  # noqa: E402
import numpy as np  # noqa: E402

S, V = A.S, A.V
out = {}

# ---------------------------------------------------------------- 1. csatolas nelkul
ramps = A.load(os.path.join(A.PROJ, "results_scale", "scale_m2.json"))["ramps"]
worst = 0.0
rows = []
for p in (4, 6):
    inst = A.load_hard(p, 0)
    inst["beta"] = inst["beta"] * 0.0
    pr = A.Prob(inst)
    M1 = pr.sim.mixer(0.3)
    M2 = A.mixer_batch([0.3], 3, pr.sim.edges)[0]
    mix_err = float(np.abs(M1 - M2).max())
    for (dg, db, r) in [(2.37, 0.175, 12), (1.0, 0.5, 3), (4.0, 0.1, 32), (0.7, 0.33, 64)]:
        pe = pr.exact_probs(dg, db, r)
        n = A.mf_qaoa([pr], [dg], [db], r)[0, 0]
        prod = n[0]
        for k in range(1, p):
            prod = np.multiply.outer(prod, n[k])
        d = float(np.abs(pe - prod.ravel()).max())
        dq = abs(float(pe[pr.sim.is_opt].sum()) - float(pr.popt_prod(n)))
        de = abs(float(pe @ pr.c) - float(pr.energy_prod(n)))
        worst = max(worst, d, dq, de / max(1.0, abs(float(pe @ pr.c))))
        rows.append(dict(p=p, dg=dg, db=db, r=r, max_abs_dist=d, popt_diff=dq, energy_diff=de, mixer_err=mix_err))
        print(f"[1] W=0 p={p} r={r:2d} (dg,db)=({dg},{db}): max|P_pontos - P_atlagter| = {d:.2e}, |dP(opt)| = {dq:.2e}, |d<C>| = {de:.2e}, keverő {mix_err:.1e}", flush=True)
out["zero_coupling"] = dict(rows=rows, worst=worst)

# ---------------------------------------------------------------- 2. a korabbi proba reprodukalasa
dg12, db12 = ramps["12"]["dg"], ramps["12"]["db"]
probs8 = [A.Prob(A.load_hard(8, i)) for i in range(20)]
qe = [float(pr.exact_probs(dg12, db12, 12)[pr.sim.is_opt].sum()) for pr in probs8]
n = A.mf_qaoa(probs8, [dg12], [db12], 12)
qm = [float(probs8[i].popt_prod(n[i, 0])) for i in range(20)]
print(f"[2] p=8, projektrampa r=12, i00-i19: pontos {100*np.mean(qe):.2f}%  atlagter {100*np.mean(qm):.2f}%  (korabbi: 3,46 / 0,88)", flush=True)
out["pilot_mf_p8"] = dict(exact=float(np.mean(qe)), mf=float(np.mean(qm)), pilot=(0.0346, 0.0088))

corr = {}
for p, idx in ((8, range(10, 20)), (10, range(10, 18))):
    rr = []
    for i in idx:
        pr = probs8[i] if p == 8 else A.Prob(A.load_hard(p, i))
        P = pr.exact_probs(dg12, db12, 12)
        m1 = A.marginals(P, p)
        m2 = A.pair_tables(P, p)
        edges, _ = A.chow_liu_edges(m1, m2, p)
        rr.append((float(P[pr.sim.is_opt].sum()), float(pr.popt_prod(m1)), A.popt_tree(m1, m2, edges, pr.opt_dig)))
    a = np.array(rr)
    corr[str(p)] = a.mean(0).tolist()
    print(f"[2] p={p}, r=12 projektrampa, {len(rr)} teszt: pontos {100*a[:,0].mean():.2f}%  szorzat {100*a[:,1].mean():.2f}%  Chow-Liu {100*a[:,2].mean():.2f}%", flush=True)
out["pilot_corr"] = dict(ours=corr, pilot={"8": (0.0334, 0.0024, 0.0118), "10": (0.0082, 0.0006, 0.0026)})

# ---------------------------------------------------------------- 3. hardver
RUNS = {"run6": os.path.join(A.PROJ, "results_hw5", "hw", "runs", "submit_20261124_150528", "result_J6_newinst12__dc2pj9ts2omc738cdalg.json"),
        "run7": os.path.join(A.PROJ, "results_hw6", "hw", "runs", "submit_20261125_180758", "result_J7_pen_lam12__dc3hbr2nj2vs73dibgh0.json")}
META = {"run6": os.path.join(A.PROJ, "results_hw5", "hw", "package_meta.json"), "run7": os.path.join(A.PROJ, "results_hw6", "hw", "package_meta.json")}
v3r = A.load(os.path.join(A.PROJ, "results_v3", "ramp_selection.json"))["entries"]["cp_seq|4,2|3"]
dg3, db3 = v3r["dg"], v3r["db"]
print(f"[3] hardveres rampa (v3, cp_seq|4,2|3): dg={dg3}, db={db3}", flush=True)
hw = []
for run in RUNS:
    d = A.load(RUNS[run])
    meta = A.load(META[run])
    for c in d["circuits"]:
        if c["kind"] != "qaoa" or c["config"] != "cp_seq":
            continue
        cm = meta["circuits"][c["name"]]
        im = meta["instances"][cm["inst"]]
        inst = dict(p=int(im["p"]), m=int(im["m"]), beta=np.array(im["beta"], float), gamma=np.array(im["gamma"], float))
        pr = A.Prob(inst)
        p, s = 4, 3
        cnt = np.zeros(3 ** p)
        for key, nn in c["counts"].items():
            b = key.replace(" ", "")[::-1]
            regs = [b[k * s:(k + 1) * s] for k in range(p)]
            if all(rg.count("1") == 1 for rg in regs):
                idx = 0
                for rg in regs:
                    idx = idx * 3 + rg.index("1")
                cnt[idx] += nn
        nf = cnt.sum()
        post = float(cnt[pr.sim.is_opt].sum() / nf)
        Pid = pr.exact_probs(dg3, db3, 3)
        m1 = A.marginals(Pid, p)
        m2 = A.pair_tables(Pid, p)
        e, _ = A.chow_liu_edges(m1, m2, p)
        row = dict(run=run, name=c["name"], seed=int(c["seed"]), n_valid=int(nf), post=post, post_stored=c["metrics"]["p_opt_post"],
                   ideal=float(Pid[pr.sim.is_opt].sum()), ideal_stored=c["ideal"]["p_opt"], ideal_prod=float(pr.popt_prod(m1)),
                   ideal_tree=A.popt_tree(m1, m2, e, pr.opt_dig), n_opt=int(pr.sim.is_opt.sum()))
        hw.append(row)
dpost = max(abs(r["post"] - r["post_stored"]) for r in hw)
dideal = max(abs(r["ideal"] - r["ideal_stored"]) for r in hw)
rat = np.array([r["ideal"] / r["ideal_prod"] for r in hw])
rat_t = np.array([r["ideal"] / r["ideal_tree"] for r in hw])
print(f"[3] {len(hw)} KM r=3 aramkor; max|post - tarolt| = {dpost:.2e}, max|ideal - tarolt| = {dideal:.2e}", flush=True)
print(f"[3] idealis pontos/szorzat hanyados p=4 r=3: median {np.median(rat):.3f}, tartomany {rat.min():.3f}-{rat.max():.3f}; "
      f"pontos/fa: median {np.median(rat_t):.3f}; atl. ervenyes minta {np.mean([r['n_valid'] for r in hw]):.0f}", flush=True)
out["hw"] = dict(rows=hw, max_post_diff=dpost, max_ideal_diff=dideal, ramp=(dg3, db3))

# ---------------------------------------------------------------- 4. IWS-peldanyok: clamp-plafon
sys.path.insert(0, os.path.join(A.PROJ, "hullam2", "iws_qaoa"))
import iws_run as R  # noqa: E402
cap = {}
for p in (4, 6, 8, 10, 12):
    insts = R.instances_for(p, 20)
    nopt = []
    for inst in insts:
        C = S.cost_table(inst).ravel()
        nopt.append(int((C == C.min()).sum()))
    cap[str(p)] = dict(n_opt=nopt, cap_eps02=[k * 0.8 ** p for k in nopt], cap_eps002=[min(1.0, k * 0.98 ** p) for k in nopt], M=R.M_OF_P[p])
    print(f"[4] IWS p={p}: optimumszam {nopt}; plafon e=0,2: atl. {100*np.mean(cap[str(p)]['cap_eps02']):.1f}% (egy optimumra {100*0.8**p:.1f}%)", flush=True)
out["iws_cap"] = cap
A.save(os.path.join(HERE, "precheck.json"), out)
print("KESZ", flush=True)
