"""Zajmodell-diagnózis a 8 qubites futásokon és vak holdout-jóslat a 8q4-re. Gépidő nélkül; a csomagokat csak olvassa.

VAKSÁG: a 8q4 mért adatait (kodolas_8q/csomag4/runs/, HARDVER_EREDMENY_8q4.md) ez a fájl a holdout-jóslat rögzítése előtt NEM olvassa;
a --evaluate lépés csak a visszaigazolás után fut.

Lépések:
  python zm8.py --attrib     # M1-abláció (egy csatorna kikapcsolása egyszerre) c8_r3, a12_r3 (8q2) és b8_r6 (8q3), 10-10 példányon
  python zm8.py --fit        # M1+ illesztése a 8q2 és 8q3 hardveradataira (k_cz, t1_scale rács)
  python zm8.py --holdout    # M1+ (és M1) jóslat a 8q4 43 példányára -> holdout_jóslat.json + .sha256
  python zm8.py --evaluate   # (a visszaigazolás után) a rögzített mérték a 8q4 mért adatain
"""
import hashlib
import json
import math
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
K8 = os.path.abspath(os.path.join(HERE, "..", "kodolas_8q"))
sys.path.insert(0, K8)
import numpy as np  # noqa: E402

import enc8 as E  # noqa: E402

PKG2, PKG3, PKG4 = (os.path.join(K8, d) for d in ("csomag2", "csomag3", "csomag4"))
HW2 = os.path.join(PKG2, "runs", "fetch_dc68dbqnj2vs73dmemlg", "eredmeny_8q2.json")
HW3 = os.path.join(PKG3, "runs", "fetch_dc69eklhdvas73bs4npg", "eredmeny_8q3.json")
N_SUB = 10
ABL = {"teljes M1": None, "kiolvasás nélkül": "RO", "CZ-hiba nélkül": "CZ", "1q-hiba nélkül": "G1", "T1/T2 nélkül": ("T1", "T2"),
       "ZZ nélkül": "ZZ", "SX-túlforgatás nélkül": "SX"}


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def pc(x, d=1):
    return f"{100 * x:.{d}f}".replace(".", ",")


def cal_for(run):
    if run == "run11":
        import pkg8q3 as P3
        return P3.m1_run11()
    if run == "run12":
        import pkg8q4 as P4
        return P4.m1_run12()
    raise ValueError(run)


def params(**over):
    import noisy8 as N
    P0 = N.m1_params()
    d = dict(P0.__dict__)
    d.update(over)
    return N.C.Params(**d)


def sim(pkg, c, run, P):
    """Egy manifest-áramkör (156 qubites qpy) zajos M1-szimulációja a megadott paraméterekkel; a kiolvasás csak akkor, ha 'RO' be van kapcsolva."""
    from qiskit import qpy
    import pkg8
    N = cal_for(run)
    cl = N.cal(run)
    with open(os.path.join(pkg, c["qpy_file"]), "rb") as f:
        full = qpy.load(f)[0]
    ops, perm = N.extract_full(full)
    sch = N.C.to_sched(ops, cl)
    pv, info = N.C.simulate_sched(sch, cl, P)
    if P.on("RO"):
        pv = N.C.apply_readout(pv, cl.ro, P.ro_scale)
    m = pkg8._m(N.marginal(pv, perm), dict(decoder=c["decoder"], opt_assignment=c["opt_assignment"]))
    return m, pv


def arm_circuits():
    """(csomag, manifest-áramkör, kalibráció, hardveres eredmény) a három karra, az első N_SUB példányon."""
    m2 = E.load_json(os.path.join(PKG2, "circuits_manifest_8q2.json"))
    m3 = E.load_json(os.path.join(PKG3, "circuits_manifest_8q3.json"))
    h2 = E.load_json(HW2)["per_circuit"]
    h3 = E.load_json(HW3)["per_circuit"]
    out = []
    for s in m2["instances"][:N_SUB]:
        for arm in ("c8_r3", "a12_r3"):
            c = [x for x in m2["circuits"] if x["name"] == f"{arm}__i{s}"][0]
            out.append(("8q2", arm, PKG2, c, "run11", h2[c["name"]]))
    b = m3["b8_arm"]
    for s in m3["instances"][:N_SUB]:
        for arm in ("c8_r3", b):
            c = [x for x in m3["circuits"] if x["name"] == f"{arm}__i{s}"][0]
            out.append(("8q3", arm, PKG3, c, "run12", h3[c["name"]]))
    return out


# ----------------------------------------------------------------------------------------------
# 1. Attribúció
# ----------------------------------------------------------------------------------------------
def _attrib_one(args):
    run_tag, arm, pkg, c, run, tag, off, base = args
    import noisy8 as N
    if off is None:
        P = params(**base)
    else:
        offs = (off,) if isinstance(off, str) else off
        P = params(chan=tuple(x for x in N.C.ALL_CHANS if x not in offs), **base)
    m, _ = sim(pkg, c, run, P)
    return run_tag, arm, c["name"], tag, m


def run_attrib(workers=6, base=None, out_name="attrib.json"):
    base = base or {}
    from concurrent.futures import ProcessPoolExecutor
    circs = arm_circuits()
    jobs = [(rt, arm, pkg, c, run, tag, off, base) for (rt, arm, pkg, c, run, hw) in circs for tag, off in ABL.items()]
    t0 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, (rt, arm, name, tag, m) in enumerate(ex.map(_attrib_one, jobs)):
            res.setdefault(f"{rt}|{arm}", {}).setdefault(tag, {})[name] = m
            if k % 30 == 0:
                print(f"[{time.time()-t0:6.0f}s] {k+1}/{len(jobs)}", flush=True)
    ideal = {}
    for f, pkg in (("predictions_8q2.json", PKG2), ("predictions_8q3.json", PKG3)):
        ideal.update({k: v["ideal"] for k, v in E.load_json(os.path.join(pkg, f))["per_circuit"].items()})
    hw = {c["name"]: h for (_, _, _, c, _, h) in circs}
    meta = {c["name"]: dict(n_cz=c["n_cz"], duration_us=c["duration_us"], n_meas=c["n_clbits"]) for (_, _, _, c, _, _) in circs}
    tab = {}
    for key, d in res.items():
        names = sorted(d["teljes M1"])
        mean = lambda tag, k: float(np.mean([d[tag][n][k] for n in names]))     # noqa: E731
        full_raw, full_val = mean("teljes M1", "p_opt_raw"), mean("teljes M1", "valid")
        id_raw = float(np.mean([ideal[n]["p_opt_raw"] for n in names]))
        id_val = float(np.mean([ideal[n]["valid"] for n in names]))
        row = dict(ideal_raw=id_raw, ideal_valid=id_val, m1_raw=full_raw, m1_valid=full_val,
                   hw_raw=float(np.mean([hw[n]["p_opt_raw"] for n in names])), hw_valid=float(np.mean([hw[n]["valid"] for n in names])),
                   n_cz=meta[names[0]]["n_cz"], duration_us=float(np.mean([meta[n]["duration_us"] for n in names])), n_meas=meta[names[0]]["n_meas"],
                   loss_total_raw=id_raw - full_raw, contrib={})
        for tag in ABL:
            if tag == "teljes M1":
                continue
            row["contrib"][tag] = dict(raw=mean(tag, "p_opt_raw") - full_raw, valid=mean(tag, "valid") - full_val,
                                       rel_raw=(mean(tag, "p_opt_raw") / full_raw))
        tab[key] = row
    E.save_json(os.path.join(HERE, out_name), dict(base_params=base, method="egyszerre egy csatorna KIKAPCSOLÁSA a teljes modellből (leave-one-out); "
                                                         "hozzájárulás = P(opt)(a csatorna nélkül) − P(opt)(teljes M1)",
                                                         n_instances=N_SUB, table=tab, per_circuit=res, time_s=time.time() - t0))
    for key, row in tab.items():
        print(key, f"ideális {100*row['ideal_raw']:.2f} -> M1 {100*row['m1_raw']:.2f} (hw {100*row['hw_raw']:.2f}); érvényes M1 {100*row['m1_valid']:.1f} hw {100*row['hw_valid']:.1f}")
        for tag, v in row["contrib"].items():
            print(f"    {tag:24s} nyers +{100*v['raw']:.2f} pont (×{v['rel_raw']:.2f}), érvényes +{100*v['valid']:.1f} pont")


# ----------------------------------------------------------------------------------------------
# 2. M1+ illesztés
# ----------------------------------------------------------------------------------------------
KCZ_GRID = (0.54, 0.8, 1.1, 1.4, 1.7, 2.0)
T1_GRID = (0.53, 0.75, 1.0)


def _fit_one(args):
    run_tag, arm, pkg, c, run, kcz, t1 = args
    m, _ = sim(pkg, c, run, params(k_cz=kcz, t1_scale=t1))
    return run_tag, arm, c["name"], kcz, t1, m


def fit_targets():
    circs = arm_circuits()
    tg = {}
    for (rt, arm, pkg, c, run, hw) in circs:
        tg.setdefault(f"{rt}|{arm}", []).append((c["name"], hw))
    return circs, tg


def chi2_of(model, tg):
    """model: {kar: {név: metrikák}}. Párosított: a modell és a hardver ugyanazon a 10 példányon; SE = a párosított különbség szórása / sqrt(n)."""
    chi, det = 0.0, {}
    for key, lst in tg.items():
        d_raw = np.array([model[key][n]["p_opt_raw"] - h["p_opt_raw"] for n, h in lst])
        d_val = np.array([model[key][n]["valid"] - h["valid"] for n, h in lst])
        se_r = max(d_raw.std(ddof=1) / math.sqrt(len(lst)), 1e-4)
        se_v = max(d_val.std(ddof=1) / math.sqrt(len(lst)), 1e-4)
        chi += (d_raw.mean() / se_r) ** 2 + (d_val.mean() / se_v) ** 2
        det[key] = dict(d_raw=float(d_raw.mean()), d_valid=float(d_val.mean()), se_raw=float(se_r), se_valid=float(se_v))
    return float(chi), det


def run_fit(workers=6):
    from concurrent.futures import ProcessPoolExecutor
    circs, tg = fit_targets()
    jobs = [(rt, arm, pkg, c, run, k, t) for k in KCZ_GRID for t in T1_GRID for (rt, arm, pkg, c, run, hw) in circs]
    t0 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for i, (rt, arm, name, k, t, m) in enumerate(ex.map(_fit_one, jobs)):
            res.setdefault(f"{k}|{t}", {}).setdefault(f"{rt}|{arm}", {})[name] = m
            if i % 40 == 0:
                print(f"[{time.time()-t0:6.0f}s] {i+1}/{len(jobs)}", flush=True)
    grid = []
    for key, model in res.items():
        k, t = map(float, key.split("|"))
        chi, det = chi2_of(model, tg)
        grid.append(dict(k_cz=k, t1_scale=t, chi2=chi, det=det))
    grid.sort(key=lambda g: g["chi2"])
    best = grid[0]
    m1 = [g for g in grid if abs(g["k_cz"] - 0.54) < 1e-9 and abs(g["t1_scale"] - 0.53) < 1e-9][0]
    E.save_json(os.path.join(HERE, "fit.json"), dict(method="rács (k_cz x t1_scale), a többi M1-paraméter változatlan; cél: karonként a példányátlagos nyers P(opt) "
                                                       "és érvényes arány, párosítva a hardverrel ugyanazon a 10 példányon (8q2: c8, a12; 8q3: c8, b8_r6); "
                                                       "χ² = Σ (átlagos különbség / párosított SE)²", grid=grid, best=best, m1=m1,
                                                 per_point=res, time_s=time.time() - t0))
    for g in grid[:8]:
        print(f"k_cz={g['k_cz']:.2f} t1={g['t1_scale']:.2f} χ²={g['chi2']:.1f} " +
              " ".join(f"{k}: Δnyers {100*v['d_raw']:+.2f} Δérv {100*v['d_valid']:+.1f}" for k, v in g["det"].items()))
    print("M1:", f"χ²={m1['chi2']:.1f}", {k: (round(100 * v["d_raw"], 2), round(100 * v["d_valid"], 1)) for k, v in m1["det"].items()})


# ----------------------------------------------------------------------------------------------
# 3. Vak holdout-jóslat a 8q4-re (a csomag4 qpy-i, manifestje és predictions_8q4.json-ja; a runs/ mappát NEM olvassa)
# ----------------------------------------------------------------------------------------------
HOLD = os.path.join(HERE, "holdout_jóslat.json")
ARMS4 = ["c8_r3", "b8_r6", "b8_r8", "b8_r10"]
RS4 = (6, 8, 10)
MAE_MARGIN = 0.003          # 0,3 pont: kb. a 43 példányos átlag SE-je; ennél kisebb MAE-különbség nem számít


def _hold_one(args):
    c, kcz, t1 = args
    m, _ = sim(PKG4, c, "run12", params(k_cz=kcz, t1_scale=t1))
    return c["name"], m


def profile(vals):
    """vals: {r: nyers P(opt)} -> argmax és a legkisebb négyzetes meredekség (pont / réteg)."""
    rs = np.array(RS4, float)
    y = np.array([vals[r] for r in RS4])
    slope = float(np.polyfit(rs, y, 1)[0])
    return dict(argmax=int(RS4[int(np.argmax(y))]), slope_per_layer=slope)


def run_holdout(workers=6):
    from concurrent.futures import ProcessPoolExecutor
    if os.path.exists(HOLD):
        raise SystemExit("a holdout-jóslat már rögzítve van")
    fit = E.load_json(os.path.join(HERE, "fit.json"))
    tf = E.load_json(os.path.join(HERE, "transfer_fit.json"))
    kcz, t1 = tf["best"]["k_cz"], tf["best"]["t1_scale"]
    flat = tf["flat"]
    man = E.load_json(os.path.join(PKG4, "circuits_manifest_8q4.json"))
    p4 = E.load_json(os.path.join(PKG4, "predictions_8q4.json"))
    insts = man["instances"]
    circs = [c for c in man["circuits"] if c["arm"] in ARMS4]
    t0 = time.time()
    plus = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, (name, m) in enumerate(ex.map(_hold_one, [(c, kcz, t1) for c in circs])):
            plus[name] = m
            if k % 20 == 0:
                print(f"[{time.time()-t0:6.0f}s] {k+1}/{len(circs)}", flush=True)
    m1 = {c["name"]: p4["per_circuit"][c["name"]]["M1"] for c in circs}
    lap = {}
    for c in circs:
        f = flat["c8"] if c["arm"] == "c8_r3" else flat["b8"]
        lap[c["name"]] = dict(p_opt_raw=m1[c["name"]]["p_opt_raw"] * f["ratio_raw"], valid=m1[c["name"]]["valid"] + f["dvalid"])
    pred = {}
    for tag, src in (("M1", m1), ("M1+", plus), ("lapos", lap)):
        arms = {a: dict(raw=float(np.mean([src[f"{a}__i{s}"]["p_opt_raw"] for s in insts])),
                        valid=float(np.mean([src[f"{a}__i{s}"]["valid"] for s in insts]))) for a in ARMS4}
        deltas = {f"b8_r{r}": float(np.mean([src[f"c8_r3__i{s}"]["p_opt_raw"] - src[f"b8_r{r}__i{s}"]["p_opt_raw"] for s in insts])) for r in RS4}
        pred[tag] = dict(arms=arms, deltas=deltas, profile=profile({r: arms[f"b8_r{r}"]["raw"] for r in RS4}))
    data = dict(
        title="Vak holdout-jóslat a 8q4-re (M1 és M1+), a 8q4 mért adatainak megnézése ELŐTT",
        blind="a kodolas_8q/csomag4/runs/ mappát, a HARDVER_EREDMENY_8q4.md-t és a 8q4 mért számait idéző fájlokat a jóslat előtt nem nyitottam meg",
        models=dict(M1=dict(source="predictions_8q4.json per_circuit M1 (fit_M1.json, a 12. futás kalibrációja); a zm8.sim ugyanezt adja (3 áramkörön 0 eltérés)",
                            params=dict(k_cz=0.54, t1_scale=0.53)),
                    **{"M1+": dict(source="zm8.py, a 12. futás kalibrációja (a 13. futásé a vak mappában van, nem használtam)",
                                   params=dict(k_cz=kcz, t1_scale=t1),
                                   physics="kalibrált T1 (az M1 t1_scale = 0,53-as, kb. kétszeres T1-gyorsítása helyett) és erősebb, szimmetrikus "
                                           "CZ-depolarizáció (k_cz = 0,54 helyett 1,25): a többlethiba szimmetrikus, nem amplitúdócsillapítás",
                                   fit=dict(selection=("rács k_cz ∈ {0,54; 0,8; 1,1; 1,25; 1,4; 1,55; 1,7; 2,0} × t1_scale ∈ {0,53; 0,75; 1,0}; a 10 példányos "
                                                       "szimulációk korrekciója (nyers arány, érvényes különbség) a 8q2/8q3 86 példányos, előző futás "
                                                       "kalibrációjával készült M1-jóslatára alkalmazva, a 86 példányos hardveres átlaggal összevetve"),
                                            chi2_transfer=tf["best"]["chi2"], chi2_transfer_m1=tf["m1"]["chi2"],
                                            chi2_own_cal_10inst_best=fit["best"]["chi2"], own_cal_best=dict(k_cz=fit["best"]["k_cz"], t1_scale=fit["best"]["t1_scale"]),
                                            transfer_assumption="a 10 példányon, a saját futás kalibrációjával mért relatív korrekció (nyers arány, érvényes "
                                                                "különbség) kalibrációtól és példánytól független"))},
                    lapos=dict(source="fizika nélküli összehasonlító: M1 × a kódonkénti hardver/M1 nyers arány, és M1 + a kódonkénti érvényes-különbség "
                                      "(a 8q2/8q3 86 példányos adataiból: c8 a két futás összevonva, b8 a 8q3 b8_r6-ból; minden b8-mélységre ugyanaz)",
                               params=flat)),
        disclosures=["a t1_scale a rács szélén van (1,0 = a kalibrált T1); afölé nem terjesztettem ki",
                     "az illesztés karonként csak 10 példányt szimulált; a 86 példányos átvitel egy feltevés (lásd fent)",
                     "a kalibráció egy futással késik (a 8q4-hez a 12. futásé); ugyanígy készült a 8q2/8q3 86 példányos M1-jóslata is",
                     "az M1+ az illesztés után is kb. 2–4 ponttal túlbecsüli a c8 érvényes arányát (lásd transfer_fit.json)",
                     "a b8_r8 és b8_r10 mélységen egyik modell sem látott hardveradatot"],
        instances=insts, n_instances=len(insts), arms=ARMS4, predictions=pred,
        evaluation=dict(
            primary="MAE_nyers: a 4 kar példányátlagos nyers P(opt)-jának abszolút hibája (pont) átlagolva. „Az M1+ jobb”, ha MAE_nyers(M1+) ≤ "
                    "MAE_nyers(M1) − 0,3 pont; „az M1 jobb”, ha MAE_nyers(M1+) ≥ MAE_nyers(M1) + 0,3 pont; különben „nem különböztethető meg”. "
                    "(0,3 pont ≈ a 43 példányos átlag SE-je.)",
            informative=("Mivel az M1 kb. 1 ponttal felülbecsül, szinte bármely lefelé korrekció veri; a tájékoztató összevetés ezért az M1+ a lapos "
                         "skálázással szemben, a b8_r8 és b8_r10 nyers P(opt)-ján és a mélységprofil meredekségén (ott tér el egy CZ-vezérelt modell "
                         "egy állandó szorzótól). „Az M1+ jobb a laposnál”, ha a két karon vett átlagos abszolút hibája legalább 0,3 ponttal kisebb, "
                         "„a lapos jobb”, ha legalább 0,3 ponttal nagyobb, különben „nem különböztethető meg”; a meredekség hibáját mindkettőre közöljük."),
            secondary=["karonként az abszolút hiba nyers P(opt)-ban és érvényes arányban (pont), mindkét modellre; MAE_érvényes ugyanígy",
                       "a mélységprofil: az argmax (r ∈ {6, 8, 10}) egyezik-e a mérttel; a meredekség (pont / réteg, legkisebb négyzetes, a 3 pontra) "
                       "előjele egyezik-e, és mekkora az eltérés",
                       "a Δ_r = c8_r3 − b8_r példányátlaga: az előjel egyezik-e r-enként, és az abszolút hiba (pont), MAE_Δ a 3 r-re"],
            margin_pp=100 * MAE_MARGIN,
            measured_source="kodolas_8q/csomag4/runs/fetch_dc6aj6mq4uuc73abamk0/ (a visszaigazolás után; a counts_8q4.json-ból újraszámolva, "
                            "a manifest dekódolásával, korrekció nélkül, ugyanazokon a 43 példányon)"),
        time_s=time.time() - t0)
    E.save_json(HOLD, data)
    h = sha(HOLD)
    with open(os.path.join(HERE, "holdout_jóslat.sha256"), "w", encoding="utf-8", newline="\n") as f:
        f.write(f"{h}  holdout_jóslat.json\n")
    print("holdout_jóslat.json", h)
    for tag, p in pred.items():
        print(tag, {a: (round(100 * v["raw"], 2), round(100 * v["valid"], 1)) for a, v in p["arms"].items()},
              {k: round(100 * v, 2) for k, v in p["deltas"].items()}, p["profile"])


# ----------------------------------------------------------------------------------------------
# 4. Értékelés (CSAK a holdout-hash visszaigazolása után futtatható)
# ----------------------------------------------------------------------------------------------
FETCH13 = os.path.join(PKG4, "runs", "fetch_dc6aj6mq4uuc73abamk0")


def run_evaluate():
    want = open(os.path.join(HERE, "holdout_jóslat.sha256"), encoding="utf-8").read().split()[0]
    assert sha(HOLD) == want, "a holdout-jóslat megváltozott"
    hold = E.load_json(HOLD)
    sys.path.insert(0, PKG4)
    import eval8q4 as EV
    man = E.load_json(os.path.join(PKG4, "circuits_manifest_8q4.json"))
    cj = E.load_json(os.path.join(FETCH13, "counts_8q4.json"))
    assert not cj.get("problems"), cj.get("problems")
    by = {p["circuit"]: p["counts"] for p in cj["pubs"]}
    insts = hold["instances"]
    per = {c["name"]: EV.circuit_metrics({k: int(v) for k, v in by[c["name"]].items()}, c["decoder"], c["opt_clbit_index"])
           for c in man["circuits"] if c["arm"] in ARMS4}
    meas_arms = {a: dict(raw=float(np.mean([per[f"{a}__i{s}"]["p_opt_raw"] for s in insts])),
                         valid=float(np.mean([per[f"{a}__i{s}"]["valid"] for s in insts])),
                         se_raw=float(np.std([per[f"{a}__i{s}"]["p_opt_raw"] for s in insts], ddof=1) / math.sqrt(len(insts)))) for a in ARMS4}
    meas_d = {f"b8_r{r}": float(np.mean([per[f"c8_r3__i{s}"]["p_opt_raw"] - per[f"b8_r{r}__i{s}"]["p_opt_raw"] for s in insts])) for r in RS4}
    meas_prof = profile({r: meas_arms[f"b8_r{r}"]["raw"] for r in RS4})
    ev = {}
    for tag in ("M1", "M1+", "lapos"):
        p = hold["predictions"][tag]
        err = {a: dict(raw=p["arms"][a]["raw"] - meas_arms[a]["raw"], valid=p["arms"][a]["valid"] - meas_arms[a]["valid"]) for a in ARMS4}
        derr = {k: dict(pred=p["deltas"][k], meas=meas_d[k], err=p["deltas"][k] - meas_d[k],
                        sign_ok=bool(np.sign(p["deltas"][k]) == np.sign(meas_d[k]))) for k in meas_d}
        ev[tag] = dict(arm_errors=err, mae_raw=float(np.mean([abs(v["raw"]) for v in err.values()])),
                       mae_valid=float(np.mean([abs(v["valid"]) for v in err.values()])),
                       deltas=derr, mae_delta=float(np.mean([abs(v["err"]) for v in derr.values()])),
                       profile=dict(pred=p["profile"], meas=meas_prof, argmax_ok=p["profile"]["argmax"] == meas_prof["argmax"],
                                    slope_err=p["profile"]["slope_per_layer"] - meas_prof["slope_per_layer"],
                                    slope_sign_ok=bool(np.sign(p["profile"]["slope_per_layer"]) == np.sign(meas_prof["slope_per_layer"]))))
    dm = ev["M1+"]["mae_raw"] - ev["M1"]["mae_raw"]
    verdict = "az M1+ jobb" if dm <= -MAE_MARGIN else ("az M1 jobb" if dm >= MAE_MARGIN else "nem különböztethető meg")
    deep = {t: float(np.mean([abs(ev[t]["arm_errors"][a]["raw"]) for a in ("b8_r8", "b8_r10")])) for t in ("M1+", "lapos")}
    di = deep["M1+"] - deep["lapos"]
    inf_verdict = "az M1+ jobb a laposnál" if di <= -MAE_MARGIN else ("a lapos jobb" if di >= MAE_MARGIN else "nem különböztethető meg")
    out = dict(holdout_sha256=want, measured=dict(arms=meas_arms, deltas=meas_d, profile=meas_prof), evaluation=ev,
               primary=dict(mae_raw_m1=ev["M1"]["mae_raw"], mae_raw_m1plus=ev["M1+"]["mae_raw"], diff=dm, verdict=verdict),
               informative=dict(mae_deep_m1plus=deep["M1+"], mae_deep_flat=deep["lapos"], diff=di, verdict=inf_verdict,
                                slope_err=dict(M1=ev["M1"]["profile"]["slope_err"], **{"M1+": ev["M1+"]["profile"]["slope_err"]},
                                               lapos=ev["lapos"]["profile"]["slope_err"])))
    E.save_json(os.path.join(HERE, "holdout_ertekeles.json"), out)
    print(json.dumps(out["primary"], ensure_ascii=False))
    for a in ARMS4:
        print(a, "mért", round(100 * meas_arms[a]["raw"], 2), round(100 * meas_arms[a]["valid"], 1), "| M1",
              round(100 * hold["predictions"]["M1"]["arms"][a]["raw"], 2), "| M1+", round(100 * hold["predictions"]["M1+"]["arms"][a]["raw"], 2))
    print("Δ mért", {k: round(100 * v, 2) for k, v in meas_d.items()}, "profil", meas_prof)


def run_refine(points=((1.25, 1.0), (1.55, 1.0)), workers=6):
    """A rács finomítása a minimum körül; a pontok a fit.json-hoz adódnak, és a legjobb újra kiválasztódik (ugyanazzal a χ²-tel)."""
    from concurrent.futures import ProcessPoolExecutor
    if os.path.exists(HOLD):
        raise SystemExit("a holdout már rögzítve van; az illesztés nem módosítható")
    circs, tg = fit_targets()
    fit = E.load_json(os.path.join(HERE, "fit.json"))
    jobs = [(rt, arm, pkg, c, run, k, t) for (k, t) in points for (rt, arm, pkg, c, run, hw) in circs]
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for (rt, arm, name, k, t, m) in ex.map(_fit_one, jobs):
            res.setdefault(f"{k}|{t}", {}).setdefault(f"{rt}|{arm}", {})[name] = m
    for key, model in res.items():
        k, t = map(float, key.split("|"))
        chi, det = chi2_of(model, tg)
        fit["grid"].append(dict(k_cz=k, t1_scale=t, chi2=chi, det=det, refine=True))
        fit["per_point"][key] = model
    fit["grid"].sort(key=lambda g: g["chi2"])
    fit["best"] = fit["grid"][0]
    fit["method"] += "; finomítás a minimum körül: " + ", ".join(f"({k}, {t})" for k, t in points)
    E.save_json(os.path.join(HERE, "fit.json"), fit)
    for g in fit["grid"][:5]:
        print(f"k_cz={g['k_cz']:.2f} t1={g['t1_scale']:.2f} χ²={g['chi2']:.1f} " +
              " ".join(f"{k}: Δnyers {100*v['d_raw']:+.2f} Δérv {100*v['d_valid']:+.1f}" for k, v in g["det"].items()))


def full86():
    """A 8q2/8q3 teljes 86 példányos, ELŐRE RÖGZÍTETT M1-jóslata (az előző futás kalibrációjával, mint a holdoutnál) és a hardveres átlag karonként,
    plusz a párosított (M1 − hardver) példányonkénti különbségek SE-je."""
    out = {}
    for rt, pkg, predf, hwf, arms in (("8q2", PKG2, "predictions_8q2.json", HW2, ("c8_r3", "a12_r3")),
                                      ("8q3", PKG3, "predictions_8q3.json", HW3, ("c8_r3", "b8_r6_gmaxp1"))):
        pr = E.load_json(os.path.join(pkg, predf))["per_circuit"]
        hw = E.load_json(hwf)["per_circuit"]
        man = E.load_json(os.path.join(pkg, "circuits_manifest_8q2.json" if rt == "8q2" else "circuits_manifest_8q3.json"))
        for arm in arms:
            names = [f"{arm}__i{s}" for s in man["instances"]]
            m_r = np.array([pr[n]["M1"]["p_opt_raw"] for n in names])
            m_v = np.array([pr[n]["M1"]["valid"] for n in names])
            h_r = np.array([hw[n]["p_opt_raw"] for n in names])
            h_v = np.array([hw[n]["valid"] for n in names])
            out[f"{rt}|{arm}"] = dict(m1_raw=float(m_r.mean()), m1_valid=float(m_v.mean()), hw_raw=float(h_r.mean()), hw_valid=float(h_v.mean()),
                                      se_raw=float((m_r - h_r).std(ddof=1) / math.sqrt(len(names))),
                                      se_valid=float((m_v - h_v).std(ddof=1) / math.sqrt(len(names))), n=len(names))
    return out


def run_transfer():
    """Újraválasztás az átviteli feltevéssel: a rácspont korrekciója (a 10 példányos M1-futáshoz képest: nyers arány, érvényes különbség, karonként)
    a teljes 86 példányos, előző futás kalibrációjával készült M1-jóslatra alkalmazva, a 86 példányos hardveres átlaggal összevetve."""
    if os.path.exists(HOLD):
        raise SystemExit("a holdout már rögzítve van")
    fit = E.load_json(os.path.join(HERE, "fit.json"))
    pp = fit["per_point"]
    base = pp["0.54|0.53"]
    f86 = full86()
    grid = []
    for key, model in pp.items():
        k, t = map(float, key.split("|"))
        chi, det = 0.0, {}
        for arm, d in f86.items():
            names = sorted(model[arm])
            ratio = np.mean([model[arm][n]["p_opt_raw"] for n in names]) / np.mean([base[arm][n]["p_opt_raw"] for n in names])
            dv = np.mean([model[arm][n]["valid"] for n in names]) - np.mean([base[arm][n]["valid"] for n in names])
            pr_r, pr_v = d["m1_raw"] * ratio, d["m1_valid"] + dv
            chi += ((pr_r - d["hw_raw"]) / d["se_raw"]) ** 2 + ((pr_v - d["hw_valid"]) / d["se_valid"]) ** 2
            det[arm] = dict(ratio=float(ratio), dvalid=float(dv), pred_raw=float(pr_r), pred_valid=float(pr_v),
                            d_raw=float(pr_r - d["hw_raw"]), d_valid=float(pr_v - d["hw_valid"]))
        grid.append(dict(k_cz=k, t1_scale=t, chi2=float(chi), det=det))
    grid.sort(key=lambda g: g["chi2"])
    # a fizika nélküli összehasonlító: kódonkénti hardver/M1 arány (nyers) és különbség (érvényes) a 86 példányos adatokból
    c8r = (f86["8q2|c8_r3"]["hw_raw"] + f86["8q3|c8_r3"]["hw_raw"]) / (f86["8q2|c8_r3"]["m1_raw"] + f86["8q3|c8_r3"]["m1_raw"])
    c8v = np.mean([f86["8q2|c8_r3"]["hw_valid"] - f86["8q2|c8_r3"]["m1_valid"], f86["8q3|c8_r3"]["hw_valid"] - f86["8q3|c8_r3"]["m1_valid"]])
    b8r = f86["8q3|b8_r6_gmaxp1"]["hw_raw"] / f86["8q3|b8_r6_gmaxp1"]["m1_raw"]
    b8v = f86["8q3|b8_r6_gmaxp1"]["hw_valid"] - f86["8q3|b8_r6_gmaxp1"]["m1_valid"]
    flat = dict(c8=dict(ratio_raw=float(c8r), dvalid=float(c8v)), b8=dict(ratio_raw=float(b8r), dvalid=float(b8v)))
    E.save_json(os.path.join(HERE, "transfer_fit.json"), dict(method=run_transfer.__doc__, full86=f86, grid=grid, best=grid[0], flat=flat,
                                                                m1=[g for g in grid if g["k_cz"] == 0.54 and g["t1_scale"] == 0.53][0]))
    for g in grid[:6]:
        print(f"k_cz={g['k_cz']:.2f} t1={g['t1_scale']:.2f} χ²={g['chi2']:.1f} " +
              " ".join(f"{k}: Δnyers {100*v['d_raw']:+.2f} Δérv {100*v['d_valid']:+.1f}" for k, v in g["det"].items()))
    m1 = [g for g in grid if g["k_cz"] == 0.54 and g["t1_scale"] == 0.53][0]
    print("M1:", round(m1["chi2"], 1), {k: (round(100 * v["d_raw"], 2), round(100 * v["d_valid"], 1)) for k, v in m1["det"].items()})
    print("lapos skálázás:", flat)


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--transfer" in a:
        run_transfer()
    if "--refine" in a:
        run_refine()
    if "--evaluate" in a:
        if "--confirmed" not in a:
            raise SystemExit("az értékelés csak a holdout-hash visszaigazolása után futhat: --evaluate --confirmed")
        run_evaluate()
    if "--holdout" in a:
        run_holdout()
    if "--attrib" in a:
        run_attrib()
    if "--attrib-plus" in a:
        tf = E.load_json(os.path.join(HERE, "transfer_fit.json"))["best"]
        run_attrib(base=dict(k_cz=tf["k_cz"], t1_scale=tf["t1_scale"]), out_name="attrib_plus.json")
    if "--fit" in a:
        run_fit()
