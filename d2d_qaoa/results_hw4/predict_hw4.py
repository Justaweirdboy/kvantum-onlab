"""Negyedik hardveres futás (results_hw4/hw/, J5_m3test: twirling KI, DD ki): az M3 zajmodell ELŐRE RÖGZÍTETT jóslata
és a kiértékelés. Csak helyi számolás; a beküldést a hw/run_ibm_hw4.py végzi, ez a szkript soha nem nyúl az IBM-fiókhoz.

A modell: d2d_noise_m3.py (végső változat: M3Cm+s), a paraméterek: results_m3/fit_m3.json (a 2. és 3. futásra illesztve).

Két próba, mindkettő ugyanazokra a KIHAGYOTT csoportokra és mennyiségekre:
  kihagyott csoportok   nyújtott KM r = 3 (stretch2, stretch3), W + 8 / 32 / 48 us várakozás, KM r = 6, KM r = 8
  mennyiségek           érvényes arány, 0-súlyú regiszterek aránya, utószűrt P(opt) (ez utóbbi csak a KM-áramköröknél)
                        -> 4 x 3 + 3 x 2 = 18 (csoport, mennyiség) pár
  D próba (napok közti) a paraméterek a fit_m3.json-ból, változatlanul. Csak a kiolvasási mátrix jön a 4. futás saját
                        SPAM-áramköreiből (az a modellben mért bemenet, nem paraméter), a CZ-szám és a hossz a 4. futás
                        fordításából.
  S próba (szerkezeti)  az M3 twirling nélküli paramétereit (eps_f, k_c, eps_z, Gamma_kapu, Gamma_várakozás) újraillesztjük
                        a 4. futás HORGONYAIRA (KM r = 3, csak W, W + 16 us), a keverék két paramétere (pi, rho) rögzített;
                        ebből jósolunk a kihagyott csoportokra.
  intervallum           95%: paraméter-bootstrap (D: a fit_m3.json mintavételi bootstrapja; S: a horgonyok mintáinak
                        újramintázása, N_BOOT_S újraillesztés) + az új mérés mintavételi zaja. A napok közti drift a D
                        próba intervallumaiban NINCS benne.
  szabály               egy próba MEGBUKIK, ha MAX_OUT-nál több pár esik az intervallumon kívülre. Ha a D megbukik, de az S
                        átmegy: a paraméterek változtak, az alak megmaradt. Ha az S megbukik: a modell alakja hibás.
                        A téves riasztás arányát a --coverage méri szintetikus adaton (ahol az M3 igaz).

    python results_hw4/predict_hw4.py --coverage            # a szabály téves riasztási aránya -> coverage_hw4.json
    python results_hw4/predict_hw4.py --predict             # predictions_hw4.json / .md, a futás ELŐTT
    python results_hw4/predict_hw4.py --evaluate RUN_DIR    # a futás után (RUN_DIR: hw/runs/submit_...)
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import argparse  # noqa: E402
import glob  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import d2d_noise_m3 as M  # noqa: E402
import d2d_noise_model as NM  # noqa: E402

HW = os.path.join(HERE, "hw")
FIT = os.path.join(ROOT, "results_m3", "fit_m3.json")
ARM = "J5_m3test"
SHOTS = 2048
ANCHORS = [("cp_seq", 3), ("w_only", 0), ("w_idle_16us", 0)]
HELD_OUT = [("cp_seq_stretch2", 3), ("cp_seq_stretch3", 3), ("w_idle_8us", 0), ("w_idle_32us", 0), ("w_idle_48us", 0), ("cp_seq", 6), ("cp_seq", 8)]
S_FREE = ("ef_off", "kc", "ez_off", "Gg_off", "G_idle")
MAX_OUT = 3              # falsified if MORE than this many of the 18 held-out pairs are outside (fixed after --coverage, before --predict)
N_BOOT_S = 100
SEED = 20261120
SPAM_REF = (M.RUN3, "J4_notwirl12")       # readout used for the numbers listed BEFORE the run (the latest twirl-off job)
HU = {"cp_seq": "KM", "w_only": "csak W", "cp_seq_stretch2": "nyújtott KM (kb. 2× hossz)", "cp_seq_stretch3": "nyújtott KM (kb. 3× hossz)",
      "w_idle_8us": "W + 8 µs", "w_idle_16us": "W + 16 µs", "w_idle_32us": "W + 32 µs", "w_idle_48us": "W + 48 µs",
      "w_delay_r3": "W + 12,4 µs", "w_delay_r4": "W + 17,5 µs", "spam_onehot0": "SPAM egy-forró (0)", "spam_onehot1": "SPAM egy-forró (1)", "spam_onehot2": "SPAM egy-forró (2)"}
Q_HU = {"valid": "érvényes", "w0": "0-súly", "post": "P(opt) utószűrve"}


def hu(x, d=1):
    return ("%.*f" % (d, x)).replace(".", ",")


def pc(x, d=1):
    return hu(100 * x, d)


def label(k):
    return HU.get(k[0], k[0]) + (f" r = {k[1]}" if k[0].startswith("cp_seq") else "")


def load_fit():
    f = M.load_json(FIT)
    return f, f["params"]["point"], f["draws_shots"]


def load_meta():
    return M.load_json(os.path.join(HW, "package_meta.json"))


def base_of(meta):
    return {n: c["base"] for n, c in meta["circuits"].items() if c.get("base")}


def ref_rates():
    f = glob.glob(os.path.join(SPAM_REF[0], f"result_{SPAM_REF[1]}__*.json"))[0]
    d = M.load_json(f)
    return d["spam_rates"], next(c["duration_s"] for c in d["circuits"] if c["config"] == "spam_zeros")


def planned_records(meta, ideal):
    """Records without data, from the FakeKingston transpile stored in the package (CZ count, duration, measured qubits)
    and the reference readout rates."""
    rates, t_meas = ref_rates()
    arm = next(a for a in meta["jobs"] if a["arm"] == ARM)
    recs = []
    for n in arm["circuits"]:
        c = meta["circuits"][n]
        c2 = dict(c, counts={}, metrics=dict(n_opt=0.0, shots=0.0), cz=c["fake"]["cz"], duration_s=c["fake"]["duration_s"], meas_phys=c["fake"]["meas_phys"])
        recs.append(M.make_record(c2, ARM, False, None, rates, t_meas, ideal, run="planned"))
    M.set_idle(recs, base_of(meta))
    return recs


def run_records(run_dir, meta, ideal):
    recs, d = M.load_hw_arm(run_dir, ARM, ideal)
    M.set_idle(recs, base_of(meta))
    return recs, d


def groups(recs):
    g = {}
    for r in recs:
        if r["config"] in ("spam_zeros", "spam_ones"):
            continue
        g.setdefault((r["config"], r["r"]), []).append(r)
    return g


def fit_anchors(recs, th_fixed, x0=None, polish=False):
    """S protocol: maximum likelihood of S_FREE on the anchor circuits (joint weight pattern + optimum counts), all other
    parameters fixed at th_fixed."""
    from scipy.optimize import minimize
    st = M.stack(recs)
    lo, hi = math.log(1e-7), math.log(0.05)
    bounds = [(math.log(0.05), math.log(20.0)) if k == "kc" else (lo, hi) for k in S_FREE]

    def th_of(x):
        return dict(th_fixed, **{k: float(math.exp(v)) for k, v in zip(S_FREE, x)})

    def nll(x):
        v = -sum(M.loglik(M.predict(th_of(x), st), st, "joint"))
        return v if np.isfinite(v) else 1e18
    start = np.clip(np.log([max((x0 or th_fixed)[k], 1e-6) for k in S_FREE]), [b[0] for b in bounds], [b[1] for b in bounds])
    res = minimize(nll, start, method="L-BFGS-B", bounds=bounds)
    if polish:                                           # point fit: guard against a stalled quasi-Newton run
        res2 = minimize(nll, res.x, method="Nelder-Mead", bounds=bounds, options=dict(xatol=1e-4, fatol=1e-3, maxiter=3000))
        res3 = minimize(nll, res2.x, method="L-BFGS-B", bounds=bounds)
        res = min((res, res2, res3), key=lambda r_: r_.fun)
    return th_of(res.x)


def s_protocol(anchor_recs, th_fixed, n_boot, rng):
    th = fit_anchors(anchor_recs, th_fixed, polish=True)
    draws = [fit_anchors(M.resample_records(anchor_recs, rng, "shots"), th_fixed, x0=th) for _ in range(n_boot)]
    return th, draws


def count_outside(pg, keys=HELD_OUT):
    tot, out = 0, []
    for k in keys:
        for q, c in pg[k]["q"].items():
            if "inside" not in c:
                continue
            tot += 1
            if not c["inside"]:
                out.append([k[0], k[1], q])
    return tot, out


def rehearsal(ideal, th0, n_boot=N_BOOT_S):
    """The S protocol replayed on run 3 (J4_notwirl12, twirling off), whose data the Part-1 fit HAS seen: anchors KM r = 3,
    W-only, W + 12.4 us; 'held-out' KM r = 1, 2, 4, 6 and W + 17.5 us. Not an independent test; it shows what to expect."""
    recs, _ = M.load_hw_arm(M.RUN3, "J4_notwirl12", NM.Ideal(NM.load_package_meta()))       # the run-2 / run-3 package
    anchors = [("cp_seq", 3), ("w_only", 0), ("w_delay_r3", 0)]
    held = [("cp_seq", 1), ("cp_seq", 2), ("cp_seq", 4), ("cp_seq", 6), ("w_delay_r4", 0)]
    rng = np.random.default_rng(SEED + 9)
    th, dr = s_protocol([r for r in recs if (r["config"], r["r"]) in anchors], th0, n_boot, rng)
    g = groups(recs)
    pg = M.predict_groups({k: g[k] for k in held}, th, dr, seed=SEED + 10)
    tot, out = count_outside(pg, held)
    return dict(run="results_hw3 J4_notwirl12", anchors=[list(k) for k in anchors], held_out=[list(k) for k in held], n_pairs=tot, n_outside=len(out),
                outside=out, refit={k: th[k] for k in S_FREE}, rows=[dict(config=k[0], r=k[1], **v) for k, v in pg.items()])


def is_anchor(r):
    return (r["config"], r["r"]) in ANCHORS


def do_coverage(n_sets=120, n_boot=N_BOOT_S):
    """False-alarm rate of both tests when M3 with the fitted parameters is exactly true (planned circuits, 2048 shots,
    readout rates known). S: refit on the synthetic anchors + bootstrap; D: frozen parameters and the frozen bootstrap."""
    import collections
    M.set_low_priority()
    meta = load_meta()
    ideal = NM.Ideal(meta)
    _, th0, draws = load_fit()
    recs = planned_records(meta, ideal)
    st = M.stack(recs)
    pr = M.predict(th0, st)
    rng = np.random.default_rng(SEED + 5)
    dist = dict(S=collections.Counter(), D=collections.Counter())
    miss = dict(S=collections.Counter(), D=collections.Counter())
    t0 = time.time()
    for i in range(n_sets):
        syn = []
        for j, r in enumerate(recs):
            pat = rng.multinomial(SHOTS, pr["joint"][j] / pr["joint"][j].sum()).astype(float)
            nv = float(pat[M.valid_index(r["p"])])
            r2 = dict(r, pat=pat, shots=float(SHOTS), nv=nv)
            if r["cS"] is not None:
                r2["no"] = float(rng.binomial(int(nv), pr["post"][j]))
            syn.append(r2)
        g = groups(syn)
        pgD = M.predict_groups({k: g[k] for k in HELD_OUT}, th0, draws, seed=SEED + 100 + i)
        thS, drS = s_protocol([r for r in syn if is_anchor(r)], th0, n_boot, rng)
        pgS = M.predict_groups({k: g[k] for k in HELD_OUT}, thS, drS, seed=SEED + 200 + i)
        for tag, pg in (("D", pgD), ("S", pgS)):
            tot, out = count_outside(pg)
            dist[tag][len(out)] += 1
            for o in out:
                miss[tag]["|".join(map(str, o))] += 1
        if (i + 1) % 10 == 0:
            print(f"[{time.time() - t0:5.0f}s] {i + 1}/{n_sets}  S {dict(sorted(dist['S'].items()))}  D {dict(sorted(dist['D'].items()))}", flush=True)
    out = dict(n_sets=n_sets, n_boot_S=n_boot, n_pairs=18, shots=SHOTS, created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    for tag in ("S", "D"):
        out[tag] = dict(n_outside_distribution={str(k): v for k, v in sorted(dist[tag].items())},
                        false_alarm_rate_by_threshold={str(t): sum(v for k, v in dist[tag].items() if k > t) / n_sets for t in range(0, 7)},
                        per_pair_miss_rate={k: v / n_sets for k, v in sorted(miss[tag].items())})
    M.save_json(os.path.join(HERE, "coverage_hw4.json"), out)
    print({t: out[t]["false_alarm_rate_by_threshold"] for t in ("S", "D")})
    return out


def do_predict():
    M.set_low_priority()
    meta = load_meta()
    ideal = NM.Ideal(meta)
    fit, th0, draws = load_fit()
    recs = planned_records(meta, ideal)
    g = groups(recs)
    pg = M.predict_groups(g, th0, draws, shots=SHOTS, seed=SEED)
    # reference alternatives (not part of the verdict)
    th_alt = dict(th0, G_idle=th0["Gg_off"])            # "idle inside a circuit decays like gate time"
    th_nodecay = dict(th0, G_idle=0.0)                  # "inserted idle time costs nothing" (what a CZ-count model implies)
    alt = {}
    for k, lst in g.items():
        st = M.stack(lst)
        a, b = M.predict(th_alt, st), M.predict(th_nodecay, st)
        alt[k] = dict(idle_as_gate=dict(valid=float(a["valid"].mean()), w0=float(a["marg"][:, :, 0].mean()), post=float(np.nanmean(a["post"])) if st["has_opt"].all() else None),
                      no_idle_decay=dict(valid=float(b["valid"].mean()), w0=float(b["marg"][:, :, 0].mean()), post=float(np.nanmean(b["post"])) if st["has_opt"].all() else None))
    cov_path = os.path.join(HERE, "coverage_hw4.json")
    cov = M.load_json(cov_path) if os.path.exists(cov_path) else None
    reh = rehearsal(ideal, th0)
    rows = []
    for k, v in pg.items():
        role = "anchor (S: fitted; D: reported)" if k in ANCHORS else "held-out (counted)" if k in HELD_OUT else "check (not counted)"
        c0 = meta["circuits"][g[k][0]["name"]]
        rows.append(dict(config=k[0], r=k[1], role=role, n_circuits=v["n"], cz=v["cz"], gate_time_us=v["tau_us"], idle_us=v["idle_us"],
                         duration_us=float(np.mean([meta["circuits"][r["name"]]["fake"]["duration_s"] for r in g[k]]) * 1e6),
                         ideal_p_opt=(float(np.mean([meta["circuits"][r["name"]]["ideal"]["p_opt"] for r in g[k]])) if c0.get("ideal") else None),
                         pred=v["q"], alternatives=alt[k]))
    n_pairs = sum(len(r["pred"]) for r in rows if (r["config"], r["r"]) in HELD_OUT)
    out = dict(
        created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), created_local=time.strftime("%Y-%m-%d %H:%M:%S %z"), written_before_run4=True,
        sha256=dict(predict_hw4_py=M.sha256_file(os.path.abspath(__file__)), d2d_noise_m3_py=M.sha256_file(os.path.abspath(M.__file__)),
                    fit_m3_json=M.sha256_file(FIT), package_meta_json=M.sha256_file(os.path.join(HW, "package_meta.json")),
                    run_ibm_hw4_py=M.sha256_file(os.path.join(HW, "run_ibm_hw4.py")),
                    coverage_hw4_json=M.sha256_file(cov_path) if cov else None),
        model=dict(variant=fit["final_variant"], params=th0, param_ci_shots=fit["params"]["ci_shots"], doc=M.__doc__),
        job=dict(arm=ARM, shots=SHOTS, options=dict(dd=False, twirling=False), n_circuits=len(recs),
                 billed_est_s=meta["qpu_time_estimate"]["total_billed_est_s"], model_s=meta["qpu_time_estimate"]["total_model_s"]),
        inputs_for_listed_numbers=dict(cz_duration_meas_qubits="FakeKingston transpile stored in the package", readout=f"SPAM rates of {SPAM_REF[1]} (run 3)",
                                       note="the verdict (--evaluate) recomputes every prediction with run 4's own CZ counts, durations and SPAM rates"),
        rule=dict(anchors=[list(k) for k in ANCHORS], held_out=[list(k) for k in HELD_OUT], quantities=list(M.QUANT), n_pairs=n_pairs,
                  max_outside=MAX_OUT, falsified_if=f"more than {MAX_OUT} of the {n_pairs} held-out (group, quantity) pairs outside their 95% interval",
                  S=dict(refit=list(S_FREE), frozen=["pi_bad", "rho_bad", "twirl-on parameters"], n_boot=N_BOOT_S,
                         meaning="S fails -> the model form is wrong"),
                  D=dict(params="results_m3/fit_m3.json, frozen", meaning="D fails while S passes -> the parameters drifted, the form survived",
                         note="day-to-day drift is NOT in the D intervals"),
                  interval="95%: parameter bootstrap + multinomial / binomial shot noise of the new measurement at 2048 shots",
                  false_alarm_simulation=cov),
        rehearsal_on_run3=reh, rows=rows)
    path = os.path.join(HERE, "predictions_hw4.json")
    M.save_json(path, out)
    sha = M.sha256_file(path)
    write_md(out, sha, meta)
    print("predictions_hw4.json sha256:", sha)
    print("predict_hw4.py sha256:      ", out["sha256"]["predict_hw4_py"])
    return out, sha


def cell(c, d=1):
    return f"{pc(c['pred'], d)} [{pc(c['lo'], d)}; {pc(c['hi'], d)}]"


def write_md(o, sha, meta):
    L = []
    A = L.append
    th = o["model"]["params"]
    rule = o["rule"]
    A("# Jóslat a negyedik hardveres futásra (M3 zajmodell)")
    A("")
    A(f"- **Készült:** {o['created_local']} (UTC {o['created_utc']}), a futás **előtt**. Semmi nem lett beküldve.")
    A(f"- **`predictions_hw4.json` SHA-256:** `{sha}`")
    A(f"- **`predict_hw4.py` SHA-256:** `{o['sha256']['predict_hw4_py']}`")
    A(f"- **`d2d_noise_m3.py` SHA-256:** `{o['sha256']['d2d_noise_m3_py']}`")
    A(f"- **`results_m3/fit_m3.json` SHA-256:** `{o['sha256']['fit_m3_json']}`")
    A(f"- **`hw/package_meta.json` SHA-256:** `{o['sha256']['package_meta_json']}`; **`hw/run_ibm_hw4.py`:** `{o['sha256']['run_ibm_hw4_py']}`")
    A("- A fájl időbélyege önmagában nem bizonyíték. Ha számít, hogy a jóslat a futás előtt készült, a fenti hash-t a beküldés előtt érdemes elküldeni valakinek vagy commitolni.")
    A("- Kiértékelés a futás után: `python results_hw4/predict_hw4.py --evaluate hw/runs/submit_...` (a hash-eket is ellenőrzi).")
    A("")
    A("## A futás")
    A("")
    A(f"- **Egy job** ({o['job']['arm']}): {o['job']['n_circuits']} áramkör × {o['job']['shots']} minta, 12 qubit, a rögzített gyűrű, **twirling ki, DD ki**.")
    A(f"- **Becsült elszámolt idő:** {hu(o['job']['billed_est_s'], 1)} s (modellidő {hu(o['job']['model_s'], 1)} s; keret 45 s).")
    A("")
    A("| Csoport | Szerep | Áramkör | CZ | Hossz (µs) | Ebből beszúrt várakozás (µs) |")
    A("|---|---|---|---|---|---|")
    for r in o["rows"]:
        role = "horgony" if r["role"].startswith("anchor") else "kihagyott (számít)" if r["role"].startswith("held") else "ellenőrzés (nem számít)"
        A(f"| {label((r['config'], r['r']))} | {role} | {r['n_circuits']} | {r['cz']:.0f} | {hu(r['duration_us'], 1)} | {hu(r['idle_us'], 1)} |")
    A("| SPAM \\|0…0⟩, \\|1…1⟩ | kiolvasási mátrix | 2 | 0 | 2,3 | 0 |")
    A("")
    A("## A modell és a paraméterei")
    A("")
    A("Az M3 végső változata (`d2d_noise_m3.py`, a 2. és 3. futásra illesztve, lásd `results_m3/fit_m3.md`). Ebben a futásban a twirling nélküli paraméterek számítanak:")
    A("")
    ci = o["model"]["param_ci_shots"]
    for k, lab, sc, d in (("ef_off", "ε_f (bitbillenés, %/CZ·qubit)", 100, 3), ("kc", "k_c (költségréteg-szorzó)", 1, 2), ("ez_off", "ε_z (altéren belüli hiba, %/CZ·qubit)", 100, 3),
                          ("Gg_off", "Γ_kapu (1/ms)", 1000, 2), ("G_idle", "Γ_várakozás (1/ms)", 1000, 2), ("pi_bad", "π (%)", 100, 1), ("rho_bad", "ρ (%)", 100, 1)):
        A(f"- {lab}: {hu(sc * th[k], d)} [{hu(sc * ci[k]['lo'], d)}; {hu(sc * ci[k]['hi'], d)}]")
    A("")
    A("## Jóslatok")
    A("")
    A("Jóslat [95%-os intervallum], %-ban, a csoport áramköreire átlagolva. Az itt felsorolt számok a csomag FakeKingston-fordításának CZ-számaival és hosszaival, "
      "valamint a 3. futás twirling nélküli jobjának kiolvasási hibáival készültek. **Az ítélet a 4. futás saját fordításával és saját SPAM-mérésével számol újra** "
      "(a kiolvasás a modellben mért bemenet), a paraméterek változatlanok.")
    A("")
    A("| Csoport | Szerep | Érvényes | 0-súly | P(opt) utószűrve | Ideális P(opt) |")
    A("|---|---|---|---|---|---|")
    for r in o["rows"]:
        role = "horgony" if r["role"].startswith("anchor") else "**kihagyott**" if r["role"].startswith("held") else "ellenőrzés"
        p = r["pred"]
        A(f"| {label((r['config'], r['r']))} | {role} | {cell(p['valid'])} | {cell(p['w0'])} | {cell(p['post'], 2) if 'post' in p else '–'} | "
          f"{pc(r['ideal_p_opt'], 1) if r['ideal_p_opt'] is not None else '–'} |")
    A("")
    A("## Mit választ szét a futás")
    A("")
    by = {(r["config"], r["r"]): r for r in o["rows"]}
    A("| Csoport | Mennyiség | M3 | Ha a beszúrt várakozás nem számítana (CZ-szám alapú modell, M1/M2) | Ha a beszúrt várakozás úgy bomlana, mint a kapuidő |")
    A("|---|---|---|---|---|")
    for k in (("cp_seq_stretch2", 3), ("cp_seq_stretch3", 3), ("w_idle_32us", 0), ("w_idle_48us", 0)):
        r = by[k]
        for q in ("valid", "w0"):
            A(f"| {label(k)} | {Q_HU[q]} | {cell(r['pred'][q])} | {pc(r['alternatives']['no_idle_decay'][q])} | {pc(r['alternatives']['idle_as_gate'][q])} |")
    A("")
    A("- **Nyújtott KM r = 3:** a horgony lefordított áramköre, a mélységének 1/4, 2/4 és 3/4 részénél minden qubiten várakozással; a kapuk és a CZ-szám azonosak. Az M1/M2 szerint semmi nem változik. Az M3 a várakozásra a W + várakozás áramkörökön mért Γ_várakozás-t használja; "
      "ha az áramkör közepén a várakozás lassabban bont (a kapuidő rátájával), a harmadik oszlop értéke jön ki.")
    A("- **Az M3-ban nincs fázisvesztés.** A beszúrt várakozás az utószűrt P(opt)-ot csak a bomláson keresztül rontja. Ha a nyújtott áramkörök P(opt)-ja ennél jobban esik, az a hiányzó defázisos tag jele.")
    A("- **W + 8 / 32 / 48 µs:** a bomlási törvény alakja (egy exponenciális Γ_várakozás-sal) a 12–17 µs-os illesztett tartományon kívül.")
    A("- **KM r = 8 (és r = 6):** extrapoláció mélységben; r = 8-at egyik eddigi futás sem mérte.")
    A("")
    A("## Mi cáfolná a modellt")
    A("")
    A(f"A **kihagyott** csoportok {rule['n_pairs']} (csoport, mennyiség) párját számoljuk: nyújtott KM (2 csoport), KM r = 6, KM r = 8 (érvényes, 0-súly, utószűrt P(opt)), "
      "W + 8 / 32 / 48 µs (érvényes, 0-súly).")
    A("")
    A(f"1. **S, szerkezeti próba (ez a fő).** A twirling nélküli öt paramétert (ε_f, k_c, ε_z, Γ_kapu, Γ_várakozás) újraillesztjük a 4. futás horgonyaira (KM r = 3, csak W, W + 16 µs); π és ρ rögzített. "
      f"**A modell megbukott, ha {rule['max_outside']}-nál több pár esik a 95%-os intervallumán kívülre.**")
    A(f"2. **D, napok közti próba.** Ugyanezek a párok a `fit_m3.json` változatlan paramétereivel. Ha a D megbukik ({rule['max_outside']}-nál több pár kint), de az S átmegy, a paraméterek változtak, a modell alakja megmaradt. "
      "**A napok közti drift nincs benne a D intervallumaiban.**")
    cov = rule.get("false_alarm_simulation")
    if cov:
        t = str(rule["max_outside"])
        A("")
        A(f"**Téves riasztás:** {cov['n_sets']} szintetikus futáson, ahol az M3 pontosan igaz (2048 minta), a szabály az S próbán az esetek "
          f"{pc(cov['S']['false_alarm_rate_by_threshold'][t], 1)}%-ában, a D próbán {pc(cov['D']['false_alarm_rate_by_threshold'][t], 1)}%-ában jelzett tévesen bukást. "
          f"A kint lévő párok számának eloszlása: S {cov['S']['n_outside_distribution']}, D {cov['D']['n_outside_distribution']}. "
          "A párok nem függetlenek (az érvényes arány és a 0-súly ugyanabból a mintából jön), ezért a küszöb szimulációból van, nem binomiális képletből.")
    A("")
    reh = o["rehearsal_on_run3"]
    A("")
    A(f"**Főpróba a 3. futáson (nem független, az illesztés látta ezt az adatot):** ugyanez az S eljárás a J4_notwirl12 jobon "
      f"(horgony: KM r = 3, csak W, W + 12,4 µs; „kihagyott”: KM r = 1, 2, 4, 6 és W + 17,5 µs) **{reh['n_outside']} / {reh['n_pairs']}** párt hagy kint"
      + (": " + ", ".join(f"{label((c, r))} ({Q_HU[q]})" for c, r, q in reh["outside"]) if reh["outside"] else "") + ". "
      "Ez mutatja, mire lehet számítani: a modell szisztematikus hibája nagyobb a mintavételi zajnál, ezért az S próba bukása a 4. futáson valószínű kimenet; "
      "a bukás helye (melyik csoport, melyik mennyiség) mondja meg, melyik összetevő hibás.")
    A("")
    A("**Ami nem számít bele:** a horgonyok (az S próbán illesztettek), a SPAM egy-forró állapotok (paramétermentes kiolvasási ellenőrzés).")
    A("")
    A("## Korlátok")
    A("")
    A("- **Az M3 az illesztett adaton sem pontos a mintavételi hibán belül** (lásd `fit_m3.md`); a 95%-os intervallumok csak mintavételi zajt és paraméter-bizonytalanságot tartalmaznak. Az S próba bukása ezért előre nem kizárt.")
    A("- **A szimulált téves riasztási arány azt feltételezi, hogy a modell pontosan igaz.**")
    A("- **A CZ-számok és hosszak itt a FakeKingston-fordításból valók;** a rögzített gyűrűn eddig a valódi gépen ugyanezek adódtak.")
    with open(os.path.join(HERE, "predictions_hw4.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")


def do_evaluate(run_dir):
    M.set_low_priority()
    meta = load_meta()
    ideal = NM.Ideal(meta)
    fit, th0, draws = load_fit()
    pred_path = os.path.join(HERE, "predictions_hw4.json")
    pred = M.load_json(pred_path)
    md = open(os.path.join(HERE, "predictions_hw4.md"), encoding="utf-8").read()
    h = M.sha256_file(pred_path)
    now = dict(predict_hw4_py=M.sha256_file(os.path.abspath(__file__)), d2d_noise_m3_py=M.sha256_file(os.path.abspath(M.__file__)), fit_m3_json=M.sha256_file(FIT),
               package_meta_json=M.sha256_file(os.path.join(HW, "package_meta.json")))
    integ = dict(predictions_sha256=h, recorded_in_md=(h in md), unchanged={k: now[k] == pred["sha256"][k] for k in now})
    recs, d = run_records(run_dir, meta, ideal)
    assert d["options"]["twirling"] is False and not d["options"]["dd"], d["options"]
    g = groups(recs)
    rng = np.random.default_rng(SEED + 1)
    pgD = M.predict_groups(g, th0, draws, seed=SEED + 2)
    thS, drS = s_protocol([r for r in recs if is_anchor(r)], th0, N_BOOT_S, rng)
    pgS = M.predict_groups(g, thS, drS, seed=SEED + 3)
    res = {}
    for tag, pg in (("S", pgS), ("D", pgD)):
        tot, out = count_outside(pg)
        res[tag] = dict(n_pairs=tot, n_outside=len(out), outside=out, falsified=len(out) > MAX_OUT,
                        rows=[dict(config=k[0], r=k[1], **v) for k, v in pg.items()])
    out = dict(run=os.path.basename(run_dir), integrity=integ, max_outside=MAX_OUT, S=res["S"], D=res["D"],
               S_params={k: thS[k] for k in S_FREE}, S_params_ci={k: [float(np.percentile([x[k] for x in drS], 2.5)), float(np.percentile([x[k] for x in drS], 97.5))] for k in S_FREE},
               D_params={k: th0[k] for k in S_FREE},
               verdict=("model form falsified (S failed)" if res["S"]["falsified"] else "form survived, parameters drifted (D failed, S passed)"
                        if res["D"]["falsified"] else "both tests passed"))
    M.save_json(os.path.join(run_dir, "eval_hw4.json"), out)
    L = ["# A negyedik futás kiértékelése (M3 zajmodell)", "",
         f"- **Futás:** `{out['run']}`.",
         f"- **Jóslatfájl SHA-256:** `{h}`, a md-ben rögzítettel {'egyezik' if integ['recorded_in_md'] else 'NEM egyezik'}; változatlan fájlok: "
         + ", ".join(f"{k}: {'igen' if v else 'NEM'}" for k, v in integ["unchanged"].items()) + ".",
         f"- **S próba:** {res['S']['n_outside']} / {res['S']['n_pairs']} pár kint → {'**MEGBUKOTT**' if res['S']['falsified'] else 'átment'} (küszöb: {MAX_OUT}-nál több).",
         f"- **D próba:** {res['D']['n_outside']} / {res['D']['n_pairs']} pár kint → {'**MEGBUKOTT**' if res['D']['falsified'] else 'átment'}.", ""]
    for tag in ("S", "D"):
        L += [f"## {tag} próba", "", "| Csoport | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] | Számít |", "|---|---|---|---|---|"]
        for r in res[tag]["rows"]:
            cells = []
            for q, dd in (("valid", 1), ("w0", 1), ("post", 2)):
                c = r["q"].get(q)
                cells.append("–" if c is None or "measured" not in c else
                             f"{pc(c['measured'], dd)} / {pc(c['pred'], dd)} [{pc(c['lo'], dd)}; {pc(c['hi'], dd)}]" + ("" if c["inside"] else " **KINT**"))
            L.append(f"| {label((r['config'], r['r']))} | " + " | ".join(cells) + f" | {'igen' if (r['config'], r['r']) in HELD_OUT else 'nem'} |")
        L.append("")
    with open(os.path.join(run_dir, "eval_hw4.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))
    return out


if __name__ == "__main__":
    for _st in (sys.stdout, sys.stderr):
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    warnings.simplefilter("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--predict", action="store_true")
    ap.add_argument("--coverage", action="store_true")
    ap.add_argument("--evaluate", metavar="RUN_DIR")
    ap.add_argument("--n-sets", type=int, default=120)
    a = ap.parse_args()
    if a.coverage:
        do_coverage(a.n_sets)
    elif a.predict:
        do_predict()
    elif a.evaluate:
        do_evaluate(a.evaluate if os.path.isabs(a.evaluate) else os.path.join(HERE, a.evaluate))
    else:
        ap.print_help()
        sys.exit(1)
