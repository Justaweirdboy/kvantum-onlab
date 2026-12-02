#!/usr/bin/env python
"""Fit of the M3 noise model (d2d_noise_m3.py) on the run-2 / run-3 ibm_kingston data, comparison with M1 / M2 refitted
on the same circuits, the Gamma-sharing test, and out-of-sample checks (runs 1 / repeat, 15 qubits) with frozen
parameters. LOCAL ONLY. Output: results_m3/fit_m3.json, results_m3/fit_m3.md.

    python d2d_noise_m3.py --fit [--n-boot 200]
"""
import math
import os
import time

import numpy as np

import d2d_noise_m3 as M
import d2d_noise_model as NM

FINAL = "M3Cm+s"
LADDER = ["M3A", "M3C", "M3C+s", "M3Am+s", "M3Bm+s", "M3Cm", "M3Cc+s", "M3Cm+s", "M3Cm+s+up"]
LABEL = {"M3A": "kiírás szerinti M3: egy Γ, független regiszterek", "M3C": "Γ külön várakozásra és kapuidőre (twirlingenként), független regiszterek",
         "M3C+s": "ugyanez + költségréteg-szorzó", "M3Am+s": "végső szerkezet, de egyetlen Γ", "M3Bm+s": "végső szerkezet, a kapuidő Γ-ja közös (H_tw)",
         "M3Cm": "végső, költségréteg-szorzó nélkül", "M3Cc+s": "végső, de lognormális közös szorzóval", "M3Cm+s": "VÉGSŐ M3",
         "M3Cm+s+up": "végső + fűtési ráta"}


def hu(x, d=1):
    return ("%.*f" % (d, x)).replace(".", ",")


def pc(x, d=1):
    return hu(100 * x, d)


def groups_of(recs, skip_spam=True):
    g = {}
    for r in recs:
        if skip_spam and r["config"] in ("spam_zeros", "spam_ones"):
            continue
        g.setdefault(M.group_key(r), []).append(r)
    return g


def verdict(pg, quantities=M.QUANT):
    tot = out = 0
    lst = []
    for key, row in pg.items():
        for q in quantities:
            c = row["q"].get(q)
            if c is None or "inside" not in c:
                continue
            tot += 1
            if not c["inside"]:
                out += 1
                lst.append([list(key), q])
    return dict(n_pairs=tot, n_outside=out, outside=lst)


def scaled_map(s_cz, s_t1):
    def f(th):
        t = dict(th)
        for k in ("ef_on", "ef_off", "ez_on", "ez_off"):
            t[k] = th[k] * s_cz
        for k in ("G_idle", "Gg_on", "Gg_off", "Gup"):
            t[k] = th[k] * s_t1
        return t
    return f


def do_fit(n_boot=200):
    t00 = time.time()
    os.makedirs(M.OUT, exist_ok=True)
    meta = NM.load_package_meta()
    ideal = NM.Ideal(meta)
    recs = M.fit_records(ideal)
    stacks = M.split_stacks(recs)
    n_obs_shots = float(sum(r["shots"] for r in recs))
    out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), model_doc=M.__doc__, final_variant=FINAL,
               fit_arms=[[os.path.basename(a), b] for a, b in M.FIT_ARMS], n_circuits=len(recs), n_shots=n_obs_shots, K=M.K_STEPS,
               module_sha256=M.sha256_file(os.path.abspath(M.__file__)), fit_sha256=M.sha256_file(os.path.abspath(__file__)))
    # ---- 1. model ladder
    ladder, ths = [], {}
    for v in LADDER:
        th, info = M.fit(stacks, v)
        ths[v] = th
        jl = sum(M.loglik(M.predict(th, st), st, "joint")[0] for st in stacks)
        ml = sum(M.loglik(M.predict(th, st), st, "marg")[0] for st in stacks)
        lv, lp = M.common_ll(M.m3_rows(recs, th))
        ladder.append(dict(variant=v, label=LABEL[v], k=info["k"], fitted_on=info["mode"], theta=th, ll_joint=jl, ll_marg=ml, ll_post=info["ll_post"],
                           aic_joint=2 * info["k"] - 2 * (jl + info["ll_post"]), ll_valid_binom=lv, ll_post_binom=lp))
        print(f"{v:10s} k={info['k']:2d} joint {jl:11.1f} marg {ml:11.1f} post {info['ll_post']:9.1f} | valid-binom {lv:10.1f}  [{time.time() - t00:.0f}s]", flush=True)
    out["ladder"] = ladder
    L = {x["variant"]: x for x in ladder}
    th0 = ths[FINAL]
    free, _ = M.variant_free(FINAL)
    # ---- 2. Gamma sharing (likelihood ratio, joint + post)
    def tot(v):
        return L[v]["ll_joint"] + L[v]["ll_post"]
    from scipy.stats import chi2
    out["gamma_sharing"] = dict(
        single_vs_idle_gate=dict(d_ll=tot("M3Bm+s") - tot("M3Am+s"), df=1, p=float(chi2.sf(2 * (tot("M3Bm+s") - tot("M3Am+s")), 1))),
        shared_gate_vs_per_twirl=dict(d_ll=tot("M3Cm+s") - tot("M3Bm+s"), df=1, p=float(chi2.sf(2 * (tot("M3Cm+s") - tot("M3Bm+s")), 1))),
        d_aic_B_minus_C=L["M3Bm+s"]["aic_joint"] - L["M3Cm+s"]["aic_joint"], d_aic_A_minus_C=L["M3Am+s"]["aic_joint"] - L["M3Cm+s"]["aic_joint"],
        note="the shot-level likelihood treats shots as independent and the model as exact; with visible systematic residuals the "
             "p-values are only indicative. The sign and size of the parameter change are the robust part.")
    # ---- 3. K convergence
    out["K_convergence"] = {str(K): sum(sum(M.loglik(M.predict(th0, st, K), st, "joint")) for st in stacks) for K in (64, 256, 1024, 4096)}
    # ---- 4. bootstrap
    draws = {}
    for how in ("shots", "instances"):
        draws[how] = M.bootstrap(recs, FINAL, th0, n_boot, how)
        print(f"bootstrap {how}: {n_boot} refits [{time.time() - t00:.0f}s]", flush=True)
    out["params"] = dict(free=list(free), point=th0, ci_shots=M.summarise(th0, draws["shots"], free), ci_instances=M.summarise(th0, draws["instances"], free),
                         n_boot=n_boot, units="ef, ez: per CZ and qubit; G_*: per microsecond; kc: ratio; pi_bad, rho_bad: fractions")
    out["draws_shots"] = [{k: d[k] for k in M.PNAMES} for d in draws["shots"]]
    out["draws_instances"] = [{k: d[k] for k in M.PNAMES} for d in draws["instances"]]
    # ---- 5. goodness of fit per group (final model and the model as first specified)
    out["groups_final"] = M.group_table(recs, th0)
    out["groups_M3A"] = M.group_table(recs, ths["M3A"])
    # ---- 6. M1 / M2 by maximum likelihood on the same circuits
    cmp_rows = {}
    m12 = {}
    for model in ("M1", "M2"):
        rows, pars = [], {}
        for tw in (True, False):
            th, rr = M.m12_fit(model, [r for r in recs if r["twirl"] == tw], meta, ideal)
            pars["twirl_on" if tw else "twirl_off"] = th
            rows += rr
        cmp_rows[model] = rows
        m12[model] = pars
    cmp_rows["M3"] = M.m3_rows(recs, th0)
    cmp_rows["M3A"] = M.m3_rows(recs, ths["M3A"])
    kk = dict(M1=6, M2=8, M3=len(free), M3A=L["M3A"]["k"])
    comp = {}
    for subset, flt in (("all", lambda r: True), ("km_family", lambda r: r["kind"] == "qaoa"), ("w_delay", lambda r: r["kind"] == "w_delay"),
                        ("spam_onehot", lambda r: r["kind"] == "spam")):
        comp[subset] = {}
        for m, rows in cmp_rows.items():
            sel = [x for x in rows if flt(x["rec"])]
            lv, lp = M.common_ll(sel)
            comp[subset][m] = dict(n_circuits=len(sel), ll_valid=lv, ll_post=lp, ll=lv + lp, k=kk[m], aic=2 * kk[m] - 2 * (lv + lp))
    # saturated reference: every circuit predicted by its own measured frequencies
    sat_v = sum(M.binom_ll(r["nv"], r["shots"], r["nv"] / r["shots"]) for r in recs if r["config"] not in ("spam_zeros", "spam_ones"))
    sat_p = sum(M.binom_ll(r["no"], r["nv"], r["no"] / r["nv"]) for r in recs if r["no"] is not None and r["nv"] > 0)
    out["compare_M1_M2"] = dict(params=m12, loglik=comp, saturated=dict(ll_valid=sat_v, ll_post=sat_p),
                                residuals={m: M.depth_residuals(rows) for m, rows in cmp_rows.items()},
                                note="binomial log-likelihood of the valid count and of the optimum count given valid, same circuits for all models; "
                                     "M1 / M2 are fitted by maximum likelihood on exactly these two terms, M3 on the weight patterns (it is not tuned to "
                                     "the valid count). M1 / M2 for W + delay: the value of a W-only circuit (no time dependence).")
    # ---- 7. assumption checks
    out["independence"] = [dict(run=r["run"], arm=r["arm"], config=r["config"], r=r["r"], valid=r["valid"]["meas"], prod_marg=r["prod_marg"]["meas"],
                                ratio=r["valid"]["meas"] / r["prod_marg"]["meas"] if r["prod_marg"]["meas"] > 0 else None,
                                ratio_model=r["valid"]["model"] / r["prod_marg"]["model"] if r["prod_marg"]["model"] > 0 else None)
                           for r in out["groups_final"] if r["config"] not in ("spam_zeros", "spam_ones")]
    out["uniform_occupancy"] = M.uniform_occupancy_test(recs)
    # ---- 8. in-sample interval coverage (sanity) and out-of-sample checks with frozen parameters
    dr = draws["shots"]
    ins = M.predict_groups(groups_of(recs), th0, dr)
    out["in_sample_PI"] = dict(verdict=verdict(ins), rows=[dict(key=list(k), **v) for k, v in ins.items()])
    oos = {}
    for tag, run in (("run1_20261118", M.RUN1), ("repeat_20261119_0045", M.RUN1B)):
        v3 = M.load_v3_run(run, ideal)
        for dd in ("dd_off", "dd_on"):
            pg = M.predict_groups(groups_of(v3[dd]), th0, dr)
            oos[f"{tag}_{dd}"] = dict(verdict=verdict(pg), rows=[dict(key=list(k), **v) for k, v in pg.items()],
                                      note="twirling on; readout from the calibration saved with the job (entries dated 2026-11-12), not job-time SPAM"
                                           + ("; DD (XpXm) is NOT in the model: reported only" if dd == "dd_on" else ""))
    q15, d15 = M.load_hw_arm(M.RUN2, "J3_q15", ideal)
    cal = d15["calibration_at_job_time"]
    c12 = M.region_cal(cal, meta["regions"]["ring12"]["qubits"])
    c15 = M.region_cal(cal, d15["physical_qubits_used"])
    s_cz, s_t1 = c15["mean_cz_err"] / c12["mean_cz_err"], c15["mean_inv_t1"] / c12["mean_inv_t1"]
    pg = M.predict_groups(groups_of(q15), th0, dr)
    oos["q15_plain"] = dict(verdict=verdict(pg), rows=[dict(key=list(k), **v) for k, v in pg.items()], note="12-qubit parameters unchanged; readout from the job's own SPAM")
    pg = M.predict_groups(groups_of(q15), th0, dr, th_map=scaled_map(s_cz, s_t1))
    oos["q15_calscaled"] = dict(verdict=verdict(pg), rows=[dict(key=list(k), **v) for k, v in pg.items()],
                                note=f"gate rates x{s_cz:.3f} (mean CZ error ratio), decay rates x{s_t1:.3f} (mean 1/T1 ratio), calibration saved with the job",
                                scale=dict(cz=s_cz, t1=s_t1, ring12=c12, reg15=c15))
    for arm in ("J2_xpxm", "J2_xy4"):
        rr, _ = M.load_hw_arm(M.RUN2, arm, ideal)
        pg = M.predict_groups(groups_of(rr), th0, dr)
        oos[arm] = dict(verdict=verdict(pg), rows=[dict(key=list(k), **v) for k, v in pg.items()], note="DD arm: DD is NOT in the model; twirl-on parameters; reported only")
    out["out_of_sample"] = oos
    out["time_s"] = time.time() - t00
    M.save_json(os.path.join(M.OUT, "fit_m3.json"), out)
    write_md(out)
    print("written:", os.path.join(M.OUT, "fit_m3.json"), f"[{time.time() - t00:.0f}s]")
    return out


CFG_HU = dict(NM.CFG_HU, w_delay_r3="W + 12,4 µs várakozás", w_delay_r4="W + 17,5 µs várakozás")
PAR_HU = [("ef_on", "ε_f, twirlinggel (%/CZ·qubit)", 100, 3), ("ef_off", "ε_f, twirling nélkül (%/CZ·qubit)", 100, 3),
          ("kc", "k_c: költség-/útválasztó CZ billenési rátája a W-/keverő-CZ-hez képest", 1, 2),
          ("ez_on", "ε_z, twirlinggel (%/CZ·qubit)", 100, 3), ("ez_off", "ε_z, twirling nélkül (%/CZ·qubit)", 100, 3),
          ("G_idle", "Γ_várakozás (1/ms)", 1000, 2), ("Gg_on", "Γ_kapu, twirlinggel (1/ms)", 1000, 2), ("Gg_off", "Γ_kapu, twirling nélkül (1/ms)", 1000, 2),
          ("pi_bad", "π: a „rossz” lövések aránya (%)", 100, 1), ("rho_bad", "ρ: a kapuhibák ekkora része esik rájuk (%)", 100, 1)]


def cfg_label(cfg, r):
    lab = CFG_HU.get(cfg, cfg)
    return lab + (f" r = {r}" if cfg in ("cp_seq", "wrong_cp_seq") else "")


def oos_table(A, rows, fit=False):
    A("| Job | Konfiguráció | CZ | Érvényes: mért / jósolt [95%] | 0-súly: mért / jósolt [95%] | P(opt) utószűrve: mért / jósolt [95%] |")
    A("|---|---|---|---|---|---|")
    for r in sorted(rows, key=lambda r: (r["key"][1], r["cz"], r["tau_us"], r["key"][2])):
        cells = []
        for q, d in (("valid", 1), ("w0", 1), ("post", 2)):
            c = r["q"].get(q)
            if c is None or "measured" not in c:
                cells.append("–")
                continue
            cells.append(f"{pc(c['measured'], d)} / {pc(c['pred'], d)} [{pc(c['lo'], d)}; {pc(c['hi'], d)}]" + ("" if c["inside"] else " **KINT**"))
        A(f"| {r['key'][1]} | {cfg_label(r['key'][2], r['key'][3])} | {r['cz']:.0f} | " + " | ".join(cells) + " |")
    A("")


def write_md(o):
    L = []
    A = L.append
    P = o["params"]
    lad = {x["variant"]: x for x in o["ladder"]}
    A("# M3 zajmodell: illesztés a 2. és 3. hardveres futásra")
    A("")
    A(f"- **Készült:** {o['created_utc']} (UTC). Csak helyi számolás, semmi nem ment az IBM-hez.")
    A(f"- **Adat:** {o['n_circuits']} áramkör, {o['n_shots']:.0f} minta (2. futás: J1_main12, J2_A1, J2_A2, J2_notwirl; 3. futás: J4_notwirl12, J4_ref12). "
      "A büntetőtagos QAOA nincs benne (X-keverő, a modell nem érvényes rá).")
    A("- **Kód:** `d2d_noise_m3.py` (modell, önellenőrzés), `d2d_noise_m3_fit.py` (ez az illesztés). Minden szám: `fit_m3.json`.")
    A("")
    A("## Röviden")
    A("")
    g = o["gamma_sharing"]
    c = o["compare_M1_M2"]["loglik"]
    A("- **A kiírás szerinti modell (egy Γ, független regiszterek) nem írja le az adatot.** Három helyen kellett bővíteni; mindhármat az adat kényszerítette ki, és mindhárom utólagos.")
    A("  - **A várakozás alatti bomlás gyorsabb, mint a kapuk alattié.** Várakozás közben "
      f"{hu(1000 * P['point']['G_idle'], 1)}/ms (≈ {hu(1 / P['point']['G_idle'], 0)} µs), a twirling nélküli áramkör kapuideje alatt {hu(1000 * P['point']['Gg_off'], 1)}/ms, twirlinggel {hu(1000 * P['point']['Gg_on'], 2)}/ms.")
    A("  - **A regiszterek nem függetlenek.** Az érvényes arány 4–30%-kal nagyobb, mint a regiszterenkénti arányok szorzata; a kiolvasási szorzatállapotokon viszont pontosan a szorzat. "
      f"Ezt egy kétkomponensű keverék írja le: a lövések {pc(P['point']['pi_bad'], 0)}%-ára esik a kapuhibák {pc(P['point']['rho_bad'], 0)}%-a.")
    A(f"  - **A költségréteg és az útválasztás CZ-kapui {hu(P['point']['kc'], 1)}-szer annyi bitbillenést okoznak, mint a W-előkészítés és a keverő CZ-i.**")
    A(f"- **A Γ megosztása a twirling két beállítása között (H_tw) nem tartható.** A közös kapuidő-Γ-val a log-likelihood {hu(g['shared_gate_vs_per_twirl']['d_ll'], 0)} egységgel rosszabb (1 paraméter). "
      "Twirlinggel a kapuidő alatti irányított bomlás szinte eltűnik, és bitbillenésként jelenik meg (a twirling véletlen Pauli-kerete a |1⟩→|0⟩ bomlást szimmetrikus billenéssé alakítja; ez értelmezés, nem mérés).")
    A(f"- **Az érvényes arányon az M3 jobb, mint az M1 és az M2** (binomiális log-likelihood a közös áramkörökön: M3 {hu(c['all']['M3']['ll_valid'], 0)}, M2 {hu(c['all']['M2']['ll_valid'], 0)}, "
      f"M1 {hu(c['all']['M1']['ll_valid'], 0)}; telített határ {hu(o['compare_M1_M2']['saturated']['ll_valid'], 0)}). A különbség a W + várakozás áramkörökből jön, amelyeket az M1/M2 nem tud leírni. "
      f"**Csak a KM-család áramkörein az M3 nem jobb:** M3 {hu(c['km_family']['M3']['ll_valid'], 0)}, M2 {hu(c['km_family']['M2']['ll_valid'], 0)}, M1 {hu(c['km_family']['M1']['ll_valid'], 0)}, több paraméterrel.")
    A("- **Az M3 sem illeszkedik a mintavételi hibán belül.** A maradék eltérés az érvényes arányban jellemzően 1–3, legfeljebb kb. 5 százalékpont (részletek lent).")
    v1 = o["out_of_sample"]["run1_20261118_dd_off"]["verdict"]
    v2 = o["out_of_sample"]["repeat_20261119_0045_dd_off"]["verdict"]
    v15, v15s = o["out_of_sample"]["q15_plain"]["verdict"], o["out_of_sample"]["q15_calscaled"]["verdict"]
    A(f"- **Mintán kívül, rögzített paraméterekkel:** 1. futás (DD nélkül) {v1['n_outside']}/{v1['n_pairs']} pár kint, a 19-i éjszakai ismétlés {v2['n_outside']}/{v2['n_pairs']} kint; "
      f"15 qubit: {v15['n_outside']}/{v15['n_pairs']} kint, kalibrációval skálázva {v15s['n_outside']}/{v15s['n_pairs']}.")
    A("")
    A("## A modell")
    A("")
    A("Egy regiszter 3 qubit, az állapota a Hamming-súlya (w = 0…3). Az ideális áramkör a súlyt megőrzi. Feltevés: egy súlyszektoron belül a gerjesztés egyenletesen oszlik el a regiszter qubitjein.")
    A("")
    A("- **Kezdet:** w = 1. A W-előkészítés része az áramkörnek (a CZ-i és az ideje számít), nincs külön előtényező.")
    A("- **Bitbillenés (kapuk):** egy regiszterre λ = ε_f · (2/n)·3 · (N_nc + k_c·N_c) billenés jut (Poisson); N_nc a W-előkészítés és a keverő CZ-száma (40 + 36·r), N_c a többi. "
      "Egy billenés w → w−1 (w/3 eséllyel) vagy w → w+1. Az egy regiszterre jutó CZ-szám egyenletes közelítés (2N/n qubitenként), nem az ISA-ból számolt.")
    A("- **Bomlás (idő):** w → w−1, w·Γ rátával. Γ_várakozás a beszúrt várakozásra, Γ_kapu a többi időre (τ = áramkörhossz − mérés hossza); a Γ_kapu twirlingenként külön.")
    A(f"- **Lépések:** a billenés és a bomlás K = {o['K']} lépésre egyenletesen elosztva; a K-függés elhanyagolható "
      f"(log-likelihood K = 64 / 256 / 1024 / 4096: {' / '.join(hu(o['K_convergence'][k], 2) for k in ('64', '256', '1024', '4096'))}).")
    A("- **Kiolvasás:** qubitenkénti (p01, p10) ugyanannak a jobnak a |0…0⟩ és |1…1⟩ áramköréből; mért, nem illesztett. A J4_ref12 jobban nincs SPAM-áramkör, ott a 2 másodperccel később indult J4_notwirl12 értékei.")
    A("- **Regiszterek közti korreláció:** egy lövés kapuhibarátái (λ és az altéren belüli hiba) közös szorzót kapnak: π eséllyel ρ/π, különben (1−ρ)/(1−π). A bomlás és a kiolvasás független marad. "
      "Érvényes arány = E[∏ P_k(mért súly = 1)].")
    A("- **P(opt) utószűrve:** egy regiszter „tiszta”, ha nem érte billenés, bomlás, altéren belüli hiba (ε_z), és mindhárom bitje jól olvasódott ki. Az érvényesnek mért, de nem tiszta regisztert egyenletes véletlen értékre cseréljük "
      "(az M2 lokális újrasorsolása). Ide tartoznak azok a kiolvasási hibák is, amelyek az érvényes altérbe esnek (üres regiszter 0→1, kétszeres gerjesztés 1→0, 1→0 + 0→1 pár).")
    A("")
    A("## Illesztett paraméterek (végső M3)")
    A("")
    A(f"95%-os bootstrap intervallum, {P['n_boot']} újraillesztés: a minták újramintázása, illetve külön az 5 példányé.")
    A("")
    A("| Paraméter | Érték | 95% (minták) | 95% (példányok) |")
    A("|---|---|---|---|")
    for k, lab, sc, d in PAR_HU:
        a, b = P["ci_shots"][k], P["ci_instances"][k]
        A(f"| {lab} | {hu(sc * a['value'], d)} | [{hu(sc * a['lo'], d)}; {hu(sc * a['hi'], d)}] | [{hu(sc * b['lo'], d)}; {hu(sc * b['hi'], d)}] |")
    A("")
    A("Az intervallumok csak a mintavételi zajt mérik. A modell szisztematikus hibája (lásd a maradékokat) nincs bennük, ezért a paraméterek valódi bizonytalansága ennél nagyobb.")
    A("")
    A("## Modellváltozatok")
    A("")
    A("| Változat | Szabad paraméter | log-L (súlyminták, együttes) | log-L (regiszterenkénti) | log-L P(opt) | AIC (együttes + P(opt)) | log-L érvényes (binomiális) |")
    A("|---|---|---|---|---|---|---|")
    for x in o["ladder"]:
        A(f"| {x['variant']}: {x['label']} | {x['k']} | {hu(x['ll_joint'], 0)} | {hu(x['ll_marg'], 0)} | {hu(x['ll_post'], 0)} | {hu(x['aic_joint'], 0)} | {hu(x['ll_valid_binom'], 0)} |")
    A("")
    A("A független regiszteres változatokat a regiszterenkénti súlyhisztogramokra illesztettem (a kiírás szerint), a keverékes változatokat az együttes súlymintára (4⁴ = 256 kimenet áramkörönként).")
    A("")
    A("## A Γ megosztása (H_tw)")
    A("")
    A("| Összevetés | Δ log-L | Szabadsági fok | p |")
    A("|---|---|---|---|")
    A(f"| egy Γ → külön Γ_várakozás és közös Γ_kapu | {hu(g['single_vs_idle_gate']['d_ll'], 1)} | 1 | {g['single_vs_idle_gate']['p']:.1e} |")
    A(f"| közös Γ_kapu → twirlingenként külön | {hu(g['shared_gate_vs_per_twirl']['d_ll'], 1)} | 1 | {g['shared_gate_vs_per_twirl']['p']:.1e} |")
    A("")
    A(f"- ΔAIC a végső modellhez képest: egy Γ {hu(g['d_aic_A_minus_C'], 0)}, közös Γ_kapu {hu(g['d_aic_B_minus_C'], 0)}.")
    A("- A p-értékek tájékoztatók: a likelihood pontosnak veszi a modellt, pedig látható szisztematikus maradék van. A robusztus rész az irány: twirlinggel a mély áramkörökben a 0-súly aránya kisebb (r = 6: 12,9% a 15,4% helyett), a 2-súlyé nagyobb (27,7% a 19,8% helyett).")
    A("- A W + várakozás áramkörökön a twirling nem változtat a bomláson (a 0-súly aránya 11,2 / 10,9% és 14,1 / 13,5%), tehát a Γ_várakozás közös.")
    A("")
    A("## Illeszkedés áramkörcsoportonként (végső M3)")
    A("")
    A("Mért / illesztett, %-ban; a 0- és 2-súly a regiszterek átlaga.")
    A("")
    A("| Job | Twirling | Konfiguráció | CZ | τ (µs) | Érvényes | 0-súly | 2-súly | P(opt) utószűrve |")
    A("|---|---|---|---|---|---|---|---|---|")
    for r in sorted(o["groups_final"], key=lambda r: (not r["twirl"], r["arm"], r["cz"], r["tau_us"], r["config"])):
        if r["config"] in ("spam_zeros", "spam_ones"):
            continue
        po = r.get("post")
        A(f"| {r['arm']} | {'be' if r['twirl'] else 'ki'} | {cfg_label(r['config'], r['r'])} | {r['cz']:.0f} | {hu(r['tau_us'], 1)} | {pc(r['valid']['meas'])} / {pc(r['valid']['model'])} | "
          f"{pc(r['w0']['meas'])} / {pc(r['w0']['model'])} | {pc(r['w2']['meas'])} / {pc(r['w2']['model'])} | " + (f"{pc(po['meas'], 2)} / {pc(po['model'], 2)}" if po else "–") + " |")
    A("")
    iv = o["in_sample_PI"]["verdict"]
    A(f"A 95%-os jóslati intervallumon (paraméter-bootstrap + mintavételi zaj) az illesztett csoportok {iv['n_pairs']} (csoport, mennyiség) párjából {iv['n_outside']} van kint. "
      "Egy pontos modellnél kb. 5% lenne; a modell tehát a mintavételi hibánál rosszabbul illeszkedik.")
    A("")
    A("## Összevetés az M1 és M2 modellel")
    A("")
    A("Az M1-et és az M2-t ugyanezekre az áramkörökre illesztettem újra, twirlingenként külön, maximum likelihooddal (érvényes darabszám + optimum darabszám). "
      "W + várakozásra az M1/M2 a „csak W” értékét adja. Az M3-at a súlymintákra illesztettem, nem az érvényes arányra hangoltam.")
    A("")
    A("| Áramkörök | Modell | Paraméter | log-L érvényes | log-L P(opt) | AIC |")
    A("|---|---|---|---|---|---|")
    for subset, lab in (("all", "mind"), ("km_family", "KM-család (KM, γ = 0, fordított előjel, csak W)"), ("w_delay", "W + várakozás"), ("spam_onehot", "SPAM egy-forró")):
        for m in ("M1", "M2", "M3A", "M3"):
            x = c[subset][m]
            A(f"| {lab} ({x['n_circuits']}) | {'M3 (végső)' if m == 'M3' else 'M3 a kiírás szerint' if m == 'M3A' else m} | {x['k']} | {hu(x['ll_valid'], 0)} | {hu(x['ll_post'], 0)} | {hu(x['aic'], 0)} |")
    sat = o["compare_M1_M2"]["saturated"]
    A("")
    A(f"Telített határ (minden áramkör a saját mért arányával): érvényes {hu(sat['ll_valid'], 0)}, P(opt) {hu(sat['ll_post'], 0)}.")
    A("")
    A("**Maradék a mélység szerint** (modell − mért, százalékpont; KM-rámpa):")
    A("")
    A("| Twirling | r | CZ | Érvényes: M1 | M2 | M3 | P(opt) utószűrve: M1 | M2 | M3 |")
    A("|---|---|---|---|---|---|---|---|---|")
    res = o["compare_M1_M2"]["residuals"]
    idx = {m: {(x["twirl"], x["config"], x["r"]): x for x in res[m]} for m in res}
    for tw in (True, False):
        for cfg, r in (("w_only", 0), ("gamma0_cp_seq", 1), ("cp_seq", 1), ("cp_seq", 2), ("cp_seq", 3), ("cp_seq", 4), ("cp_seq", 6), ("wrong_cp_seq", 3)):
            k = (tw, cfg, r)
            if k not in idx["M3"]:
                continue
            A(f"| {'be' if tw else 'ki'} | {cfg_label(cfg, r)} | {idx['M3'][k]['cz']:.0f} | " + " | ".join(
                f"{100 * idx[m][k][q]:+.1f}".replace(".", ",") for q in ("d_valid", "d_post") for m in ("M1", "M2", "M3")) + " |")
    A("")
    A("## A feltevések ellenőrzése")
    A("")
    A("**Regiszterek függetlensége** (érvényes arány / a regiszterenkénti egy-forró arányok szorzata; 1 = független):")
    A("")
    A("| Job | Konfiguráció | Mért hányados | A végső M3 hányadosa |")
    A("|---|---|---|---|")
    for r in sorted(o["independence"], key=lambda r: (r["arm"], r["config"], r["r"])):
        if r["arm"] not in ("J1_main12", "J4_notwirl12") or r["ratio"] is None:
            continue
        A(f"| {r['arm']} | {cfg_label(r['config'], r['r'])} | {hu(r['ratio'], 3)} | {hu(r['ratio_model'], 3)} |")
    A("")
    A("- A kiolvasási szorzatállapotokon a hányados 1,00: a kiolvasás regiszterenként független. Az áramkörökön 1,03–1,30, és a mélységgel nő.")
    A("- A „csak W” áramkörön a korreláció két regiszterpárra (0–3 és 1–2) korlátozódik (páronként 1,018, a többi 1,00). Ezt a közös szorzós keverék nem tudja visszaadni; ott a modell átlagosan jó, páronként nem.")
    A("")
    A("**Egyenletes eloszlás a szektoron belül** (az egy-forrónak mért regiszterekben a gerjesztés helye; elvárt 1/3–1/3–1/3):")
    A("")
    A("| Konfiguráció | Twirling | Legnagyobb eltérés 1/3-tól | Jellemző mintavételi hiba |")
    A("|---|---|---|---|")
    for u in o["uniform_occupancy"]:
        A(f"| {CFG_HU.get(u['config'], u['config'])} | {'be' if u['twirl'] else 'ki'} | {pc(u['max_dev_from_third'], 1)} pont | {pc(u['se_typical'], 1)} pont |")
    A("")
    A("- A W-állapoton az egyenletesség teljesül-e, azt a fenti eltérés mutatja; a várakozás után a gerjesztés helye a qubitenkénti T1 különbségei miatt eltolódhat. "
      "A QAOA-áramkörökben az ideális eloszlás sem egyenletes a regiszteren belül; ott a feltevés csak a kiolvasási hibák qubitenkénti különbségén keresztül számít (másodrendű).")
    A("")
    A("## Mintán kívüli ellenőrzés, rögzített paraméterekkel")
    A("")
    A("A paraméterek a fenti illesztésből valók, semmi nincs újraillesztve. Az intervallum a paraméter-bootstrapot és az új mérés mintavételi zaját tartalmazza, a napok közti driftet **nem**.")
    A("")
    names = [("run1_20261118_dd_off", "1. futás (2026-11-18), DD nélkül, twirlinggel"), ("repeat_20261119_0045_dd_off", "Ismétlés (2026-11-19 00:45), DD nélkül, twirlinggel"),
             ("run1_20261118_dd_on", "1. futás, DD-vel (XpXm): a DD nincs a modellben, csak tájékoztatás"),
             ("repeat_20261119_0045_dd_on", "Ismétlés, DD-vel (XpXm): csak tájékoztatás"),
             ("q15_plain", "15 qubit (J3_q15), a 12 qubites paraméterekkel"), ("q15_calscaled", "15 qubit, a régió kalibrációs hányadosával skálázva"),
             ("J2_xpxm", "2. futás, XpXm DD-kar: csak tájékoztatás"), ("J2_xy4", "2. futás, XY4 DD-kar: csak tájékoztatás")]
    for key, lab in names:
        x = o["out_of_sample"][key]
        v = x["verdict"]
        A(f"### {lab}")
        A("")
        A(f"Kint: **{v['n_outside']} / {v['n_pairs']}** pár. " + ("Az 1. futás és az ismétlés kiolvasási hibái a jobhoz mentett kalibrációból valók (2026-11-12-i bejegyzések), nem a job saját SPAM-méréséből." if key.startswith(("run1", "repeat")) and key.endswith("off") else "")
          + (f"Skálázás: kapuhibák ×{hu(x['scale']['cz'], 2)} (átlagos CZ-hiba hányadosa), bomlás ×{hu(x['scale']['t1'], 2)} (átlagos 1/T1 hányadosa)." if key == "q15_calscaled" else ""))
        A("")
        oos_table(A, x["rows"])
    A("## Korlátok")
    A("")
    A("- **A három bővítés utólagos.** A külön Γ-kat, a keveréket és a költségréteg-szorzót az adat láttán vezettem be; az illesztett futásokon mért egyezés nem független megerősítés. A próba a 4. futás.")
    A("- **A „rossz lövések” keveréke leíró.** Azt mondja, hogy a hibák lövésenként csomósodnak, de az okát nem (pl. regiszterek közti kétqubites hibák, időben ingadozó hibaráta). Páronkénti szerkezetet nem ad vissza.")
    A("- **Egyenletes CZ-elosztás.** A regiszterenkénti billenési lehetőségek száma nem az ISA-ból, hanem a 2N/n közelítésből jön.")
    A("- **Egy nap, egy régió.** Minden illesztett adat 2026-11-19 16:18–16:31 közötti, ugyanazon a 12 qubiten.")
    with open(os.path.join(M.OUT, "fit_m3.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
