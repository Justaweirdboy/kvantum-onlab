"""Hetedik kingstoni futás (results_hw6/hw/, J7_pen_lam12): ELŐRE RÖGZÍTETT jóslat és döntési szabályok, pontosan a terv_hw6.md R4-eljárásával.
Csak helyi számolás; a beküldést a hw/run_ibm_hw6.py végzi, ez a szkript soha nem nyúl az IBM-fiókhoz.

Bemenet: results_lambda/lambda_noisy.json (zajos szimuláció a 15 új példányon), results_hw6/calib_hw5_noisy.json (korrekciós szorzók: a hw5 mért
10-példányos átlaga / ugyanezen szimulációs módszer 10-példányos átlaga, mennyiségenként és módszerenként).
Jóslat karonként a 15 példány átlagára: szimulált átlag x c (A: KM-szorzó; B, C, D: pen-szorzó), az érvényes arányra és az utószűrt P(opt)-ra.
Sáv = jóslat ± max(2 x a szimuláció példányszintű SE-je (sd/sqrt(15)), 0,2 x jóslat, 0,01).

    python results_hw6/predict_hw6.py      # predictions_hw6.json / .md / .sha256, a futás ELŐTT
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
HW = os.path.join(HERE, "hw")
LAM = os.path.join(ROOT, "results_lambda", "lambda_noisy.json")
CALIB = os.path.join(HERE, "calib_hw5_noisy.json")
TERV = os.path.join(HERE, "terv_hw6.md")
SIMLABEL = {"cp_seq_r3": "KM r3", "pen_r3_lam0.5gmax": "pen r3 λ=0.5γmax", "pen_r6_lam0.5gmax": "pen r6 λ=0.5γmax", "pen_r3_lamgmax+1": "pen r3 λ=γmax+1"}
METHOD = {"cp_seq_r3": "KM", "pen_r3_lam0.5gmax": "pen", "pen_r6_lam0.5gmax": "pen", "pen_r3_lamgmax+1": "pen"}
A, B, C, D = "cp_seq_r3", "pen_r3_lam0.5gmax", "pen_r6_lam0.5gmax", "pen_r3_lamgmax+1"
QSIM = {"valid": "feasible", "post": "p_opt_post", "raw": "p_opt_raw"}
SE_MULT, REL, ABS = 2.0, 0.2, 0.01


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def pc(x, d=2):
    return ("%.*f" % (d, 100 * x)).replace(".", ",")


def t_ci(v):
    from scipy import stats
    v = np.asarray(v, float)
    n = len(v)
    mu, h = float(v.mean()), float(stats.t.ppf(0.975, n - 1) * v.std(ddof=1) / np.sqrt(n))
    return mu, mu - h, mu + h


def main():
    meta = json.load(open(os.path.join(HW, "package_meta.json"), encoding="utf-8"))
    seeds = meta["hw6"]["roles"]["new_seeds"]
    n = len(seeds)
    sim = json.load(open(LAM, encoding="utf-8"))
    cal = json.load(open(CALIB, encoding="utf-8"))
    mult = cal["multipliers"]
    terv_sha = sha(TERV)
    assert terv_sha == open(os.path.join(HERE, "terv_hw6.sha256"), encoding="utf-8").read().split()[0].lower(), "a terv_hw6.md hash-e nem egyezik a terv_hw6.sha256-tal"
    assert sim["meta"]["seeds"] == seeds and len(sim["rows"]) == 120, (sim["meta"]["seeds"], len(sim["rows"]))
    z0 = lambda v: 0.0 if v is None else float(v)   # noqa: E731
    S = {arm: {q: np.array([z0(next(r[QSIM[q]] for r in sim["rows"] if r["seed"] == s and r["label"] == SIMLABEL[arm])) for s in seeds])
               for q in QSIM} for arm in SIMLABEL}
    c = {arm: {q: mult[METHOD[arm]][("feasible" if q == "valid" else "p_opt_post")]["c"] for q in ("valid", "post")} for arm in SIMLABEL}
    arms = {}
    for arm in SIMLABEL:
        arms[arm] = {}
        for q in ("valid", "post"):
            sm, se = float(S[arm][q].mean()), float(S[arm][q].std(ddof=1) / np.sqrt(n))
            p = sm * c[arm][q]
            half = max(SE_MULT * se, REL * p, ABS)
            arms[arm][q] = dict(sim_mean=sm, sim_se=se, c=c[arm][q], pred=p, half_width=half, lo=p - half, hi=p + half,
                                half_from=("2*SE" if SE_MULT * se >= max(REL * p, ABS) else ("20%" if REL * p >= ABS else "1 pp")))
        arms[arm]["raw_sim_mean"] = float(S[arm]["raw"].mean())          # tájékoztató, nincs sávja
    # ---- leíró jóslatok (nem döntenek): példányszintű korrigált különbségek
    corr = {arm: {q: S[arm][q] * c[arm][q] for q in ("valid", "post")} for arm in SIMLABEL}
    desc = {}
    for rk, pen in (("R1", B), ("R2", C)):
        dv = corr[A]["post"] - corr[pen]["post"]
        mu, lo, hi = t_ci(dv)
        dsim = S[A]["post"] - S[pen]["post"]
        smu, slo, shi = t_ci(dsim)
        desc[rk] = dict(comparison=f"{A} - {pen}, utószűrt P(opt)", pred_mean_diff=mu, pred_t_ci95=[lo, hi], expected_wins=int((dv > 0).sum()),
                        expected_ci_above_zero=bool(lo > 0), uncorrected_sim_mean_diff=smu, uncorrected_sim_t_ci95=[slo, shi],
                        uncorrected_expected_wins=int((dsim > 0).sum()),
                        note="a korrigált különbség példányonként c_KM x sim_A - c_pen x sim_pen; a CI a példányok közti szórásból (páros t), a mintavételi zaj nélkül")
    raw_wins = {}
    for pen in (B, C, D):
        # nyers P(opt) = érvényes x utószűrt: a korrigált nyers = sim nyers x c_valid x c_post
        ra = S[A]["raw"] * c[A]["valid"] * c[A]["post"]
        rp = S[pen]["raw"] * c[pen]["valid"] * c[pen]["post"]
        raw_wins[pen] = dict(expected_wins_corrected=int((ra > rp).sum()), expected_wins_uncorrected=int((S[A]["raw"] > S[pen]["raw"]).sum()))
    desc["R3"] = dict(comparison="nyers P(opt): A > pen, várt győzelemszám a 15-ből", per_arm=raw_wins)
    rows = {}
    for arm in SIMLABEL:
        for i, s in enumerate(seeds):
            pv, pp_ = corr[arm]["valid"][i], corr[arm]["post"][i]
            rows[f"{arm}_seed{s}"] = dict(pred_valid=float(pv), pred_post=float(pp_), pred_raw=float(S[arm]["raw"][i] * c[arm]["valid"] * c[arm]["post"]),
                                          sim_valid=float(S[arm]["valid"][i]), sim_post=float(S[arm]["post"][i]), sim_raw=float(S[arm]["raw"][i]))
    now = time.gmtime()
    rules = dict(
        source="results_hw6/terv_hw6.md (szó szerint átvéve; a terv hash-e: terv_sha256)",
        R1=dict(text="az A − B utószűrt P(opt)-különbség átlagának példányszintű (páros t, n = 15, 95%) CI-je 0 fölött van. Ha 0 alatt van, a B jobb. Ha átfedi a 0-t, döntetlen.",
                arm_km=A, arm_pen=B, metric="post", ci="paired_t_95", primary=True),
        R2=dict(text="ugyanez A − C-re.", arm_km=A, arm_pen=C, metric="post", ci="paired_t_95"),
        R3=dict(text="a nyers P(opt)-ban A > B, A > C és A > D, mindegyik legalább 12/15 példányon.", metric="raw", arm_km=A, arms_pen=[B, C, D], min_wins=12, n=n),
        R4=dict(text="a négy karra az érvényes arány és az utószűrt P(opt) 15 példányos átlaga a jósolt sávban van. Jóslat = a zajos szimuláció átlaga × korrekciós szorzó "
                     "(mennyiségenként külön: a hw5 mért értéke / ugyanezen módszerrel a hw5-áramkörökön kapott szimulált érték; A a KM-szorzót kapja, B, C, D a pen (2γmax) szorzóját). "
                     "Sáv = jóslat ± max(2 · a szimuláció példányszintű SE-je, a jóslat 20%-a, 1 százalékpont). Az R4 megbukik, ha a 8 (kar, mennyiség) párból 2-nél több a sávon kívül esik.",
                arms=[A, B, C, D], quantities=["valid", "post"], max_outside=2, band=dict(se_mult=SE_MULT, rel=REL, abs=ABS)),
        R5=dict(text="a KM-horgony érvényes aránya a hw5-ös 39,7%-tól legfeljebb 5 pontra van.", anchor="cp_seq_r3_seed1013", quantity="valid", ref=0.397, tol=0.05))
    out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", now), created_local=time.strftime("%Y-%m-%d %H:%M:%S %z"), written_before_run7=True,
               script_sha256=sha(os.path.abspath(__file__)), package_meta_sha256=sha(os.path.join(HW, "package_meta.json")),
               runner_sha256=sha(os.path.join(HW, "run_ibm_hw6.py")), eval_sha256=sha(os.path.join(HERE, "eval_hw6.py")), terv_sha256=terv_sha,
               lambda_noisy_sha256=sha(LAM), lambda_noisy_py_sha256=sha(os.path.join(ROOT, "results_lambda", "lambda_noisy.py")), calib_sha256=sha(CALIB),
               calib_py_sha256=sha(os.path.join(HERE, "calib_hw5_noisy.py")),
               arm_names=dict(A=A, B=B, C=C, D=D), sim_labels=SIMLABEL, multipliers=mult, seeds=seeds,
               rules=rules, pred=dict(arms=arms, descriptive=desc, rows=rows))
    path = os.path.join(HERE, "predictions_hw6.json")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    h = sha(path)
    L = ["# Jóslat és döntési szabályok a hetedik kingstoni futásra (hw6)", "",
         f"- **Készült:** {out['created_local']} (UTC {out['created_utc']}), a futás **előtt**. Semmi nem lett beküldve.",
         f"- **`predictions_hw6.json` SHA-256:** `{h}`; ez kerül a job tagjeibe (`psha_a_…`, `psha_b_…`), így az IBM szerver rögzíti, hogy a jóslat a job létrehozásakor már létezett.",
         f"- Rögzített hash-ek a JSON-ban: `predict_hw6.py`, `hw/package_meta.json`, `hw/run_ibm_hw6.py`, `eval_hw6.py`, `terv_hw6.md` (`{terv_sha}`), `lambda_noisy.json`, `calib_hw5_noisy.json`.", "",
         "## Szabályok (a terv_hw6.md-ből)", "",
         f"- **R1 (elsődleges):** A ({A}) − B ({B}) utószűrt P(opt)-különbség, páros t 95% CI: > 0 teljesül; < 0 a pen jobb; átfedi a 0-t: döntetlen.",
         f"- **R2:** ugyanez A − C ({C}).",
         f"- **R3:** nyers P(opt): A > B, A > C, A > D, mindegyik ≥ 12/15 példányon.",
         "- **R4:** a 4 kar érvényes aránya és utószűrt P(opt)-ja (15 példányos átlag) a sávban; a 8 párból legfeljebb 2 lehet kívül. Sáv = jóslat ± max(2·SE, 20%, 1 pp).",
         "- **R5:** a KM-horgony érvényes aránya 39,7% ± 5 pont.", "",
         "## Korrekciós szorzók (hw5 mért / szimulált, 10 példány)", "", "| Módszer | mennyiség | hw5 mért | szimulált | c |", "|---|---|---|---|---|"]
    for m in ("KM", "pen"):
        for q, lab in (("feasible", "érvényes"), ("p_opt_post", "utószűrt P(opt)")):
            v = mult[m][q]
            L.append(f"| {m} | {lab} | {pc(v['hw5_measured_mean'])}% | {pc(v['sim_mean'])}% | {('%.4f' % v['c']).replace('.', ',')} |")
    L += ["", "## Jóslat és sáv karonként (15 példányos átlag, százalék)", "",
          "| Kar | mennyiség | korrekció nélküli szimuláció | c | jóslat | sáv |", "|---|---|---|---|---|---|"]
    for arm in SIMLABEL:
        for q, lab in (("valid", "érvényes"), ("post", "utószűrt P(opt)")):
            a = arms[arm][q]
            L.append(f"| {arm} | {lab} | {pc(a['sim_mean'])} (SE {pc(a['sim_se'])}) | {('%.4f' % a['c']).replace('.', ',')} | {pc(a['pred'])} | [{pc(a['lo'])}; {pc(a['hi'])}] ({a['half_from']}) |")
    L += ["", "## Leíró jóslatok (nem döntenek)", ""]
    for rk in ("R1", "R2"):
        x = desc[rk]
        L.append(f"- **{rk}** ({x['comparison']}): várt átlagkülönbség {pc(x['pred_mean_diff'])} pp, várt páros-t CI [{pc(x['pred_t_ci95'][0])}; {pc(x['pred_t_ci95'][1])}], "
                 f"várt győzelem {x['expected_wins']}/{n}; a CI 0 fölött várható: {'igen' if x['expected_ci_above_zero'] else 'nem'}. "
                 f"(Korrekció nélkül: {pc(x['uncorrected_sim_mean_diff'])} pp, [{pc(x['uncorrected_sim_t_ci95'][0])}; {pc(x['uncorrected_sim_t_ci95'][1])}], {x['uncorrected_expected_wins']}/{n}.)")
    L.append("- **R3** várt nyers győzelemszám (korrigált / korrekció nélkül): " + ", ".join(f"A>{k}: {v['expected_wins_corrected']}/{n} / {v['expected_wins_uncorrected']}/{n}" for k, v in raw_wins.items()) + ".")
    with open(os.path.join(HERE, "predictions_hw6.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    with open(os.path.join(HERE, "predictions_hw6.sha256"), "w", encoding="utf-8", newline="\n") as f:
        f.write(h + "  predictions_hw6.json\n")
    print("predictions_hw6.json sha256:", h)
    print("\n".join(L))


if __name__ == "__main__":
    main()
