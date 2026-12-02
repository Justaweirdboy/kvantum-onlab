"""Terven kivuli: (1) sima KM r = 12 mintavetel TTS99 az IWS-konvencio szerint (peldanyonkenti q_plain, s(N) = atl_i [1-(1-q_i)^N],
koltseg N*(w+1) es N*(w+2)), a v2-peldanyokon; (2) a nehez csaladon a pontos QAOA(r) mintavetel es az 1-opt ujrainditasok TTS99-e,
es a w* lovesar, ahol egyenlok (w kiertekelesben; egy loves w + 1, egy ujrainditas a peldanyfajl oneopt_evals_mean-je).
    python ak_breakeven.py -> breakeven.json"""
import json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = r"C:\Users\Laszlo\kvantum-onlab\d2d_qaoa"
LN = math.log(0.01)
NS = np.unique(np.round(np.logspace(0, 6, 600)).astype(int))

def tts_curve(q, unit):
    q = np.clip(np.asarray(q, float), 0, 1 - 1e-15)
    best = (math.inf, None)
    for N in NS:
        s = float(np.mean(1 - (1 - q) ** N))
        if s <= 0:
            continue
        v = N * unit if s >= 1 - 1e-12 else N * unit * LN / math.log1p(-s)
        if v < best[0]:
            best = (v, int(N))
    return best

out = {}
# (1) v2 / IWS-peldanyok
for p in (4, 6, 8, 10, 12):
    d = json.load(open(os.path.join(PROJ, "hullam2", "iws_qaoa", "res", f"res_p{p}_eps0.2_sc1.json")))
    q = [e["q_plain"]["12"] for e in d["inst"].values()]
    out[f"plain|{p}"] = dict(w1_unit2=tts_curve(q, 2)[0], w1_unit3=tts_curve(q, 3)[0], w100_unit101=tts_curve(q, 101)[0], w100_unit102=tts_curve(q, 102)[0])
    print("v2 p", p, "plain KM r=12 TTS: (w+1) w=1", round(out[f"plain|{p}"]["w1_unit2"]), "(w+2) w=1", round(out[f"plain|{p}"]["w1_unit3"]),
          "| w=100:", round(out[f"plain|{p}"]["w100_unit101"]), round(out[f"plain|{p}"]["w100_unit102"]))
# (2) nehez csalad: pontos QAOA vs 1-opt
for p in (6, 8, 10, 12):
    ex = json.load(open(os.path.join(HERE, f"part1_exact_p{p}.json"), encoding="utf-8"))
    basin = np.array(ex["meta"]["test_basin_1opt"])
    evals = np.mean([json.load(open(os.path.join(PROJ, "hullam2", "nehezseg", "peldanykeszlet", f"d2d_p{p:02d}_i{i:02d}.json")))["difficulty"]["oneopt_evals_mean"] for i in range(10, 30)])
    tl = tts_curve(basin, evals)
    sa = np.array([json.load(open(os.path.join(PROJ, "hullam2", "nehezseg", "peldanykeszlet", f"d2d_p{p:02d}_i{i:02d}.json")))["difficulty"]["sa_success_per_run_250evals"] for i in range(10, 30)])
    tsa = tts_curve(sa, 250)        # SA: 250 kiertekeles/futas, a peldanyfajl hangolt beallitasa (200 futasbol becsult siker)
    out[f"hard|{p}|sa"] = dict(sa_tts=tsa[0], sa_mean=float(sa.mean()))
    print(f"hard p={p}: SA (250 kiért./futás) siker/futás átl. {100*sa.mean():.1f}%, TTS99 {tsa[0]:.0f} kiért.")
    for r in (12, 32, 64):
        q = ex["depth"][str(r)]["test_E"]["Q"]
        t1 = tts_curve(q, 2)            # w = 1
        # w*: TTS_qaoa(w) = TTS_1opt ; TTS_qaoa(w) = (w+1) * min_N N*LN/ln(1-s) (a minimalo N w-tol fuggetlen)
        n_eff = tts_curve(q, 1)[0]
        wstar = tl[0] / n_eff - 1
        wsa = tsa[0] / n_eff - 1
        out[f"hard|{p}|{r}"] = dict(qaoa_tts_w1=t1[0], qaoa_shots99=n_eff, ls_tts=tl[0], ls_evals=evals, wstar=wstar, wstar_sa=wsa)
        print(f"hard p={p} r={r}: QAOA lövés-TTS99 {n_eff:.0f} lövés (w=1: {t1[0]:.0f}) | 1-opt TTS99 {tl[0]:.0f} kiért. ({evals:.0f}/újraind.) | w* 1-opt = {wstar:.1f}, w* SA = {wsa:.1f}")
json.dump(out, open(os.path.join(HERE, "breakeven.json"), "w"))
