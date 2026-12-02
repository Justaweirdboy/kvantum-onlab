"""utolagos_hw5.py: UTÓLAGOS (nem előre rögzített) kiegészítő számítások az ötödik futáshoz, a kritikai review
(d2d_qaoa/kritikai_review_20261124.md, F-2, K-1) nyomán. Az előre rögzített H1–H3 ítéletet nem változtatja meg.

  1. A KM − pen utószűrt különbség 95%-os intervalluma háromféleképpen:
     a) csak shotzaj, rögzített példányok (= az előre rögzített eval_hw5.py módszere),
     b) példány + shot bootstrap (a 10 új példányt is újramintázza),
     c) párosított t-intervallum a 10 példányon; mellé előjelpróba.
  2. Hány előre jósolt utószűrt érték esik a ±1,96 SE sávon kívül (a mért és a jósolt arány SE-jével), és milyen irányban.
  3. --usage: az IBM job elszámolt gépideje és a példány (instance) keretének állása, fájlba mentve (csak olvasó hívás).

    python results_hw5/utolagos_hw5.py hw/runs/submit_20261124_150528 [--usage]
"""
import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261124
NB = 10000


def load(run_dir):
    res = next(f for f in os.listdir(run_dir) if f.startswith("result_J6_newinst12__") and f.endswith(".json"))
    with open(os.path.join(run_dir, res), encoding="utf-8") as f:
        r = json.load(f)
    with open(os.path.join(HERE, "predictions_hw5.json"), encoding="utf-8") as f:
        pred = json.load(f)
    return r, pred


def per_circuit(r):
    out = {}
    for row in r["circuits"]:
        m = row.get("metrics") or {}
        if row.get("kind") != "qaoa" or row.get("config") not in ("cp_seq", "pen"):
            continue
        out[(row["config"], row["seed"])] = dict(n=m["shots"], nf=m["n_feasible"], nopt=m["n_opt"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--usage", action="store_true")
    a = ap.parse_args()
    run_dir = a.run_dir if os.path.isabs(a.run_dir) else os.path.join(HERE, a.run_dir)
    r, pred = load(run_dir)
    pc = per_circuit(r)
    new = list(pred.get("new_seeds") or [1022, 1026, 1029, 1031, 1032, 1033, 1035, 1036, 1037, 1038])
    post = {k: v["nopt"] / v["nf"] for k, v in pc.items()}
    d = np.array([post[("cp_seq", s)] - post[("pen", s)] for s in new])
    rng = np.random.default_rng(SEED)

    def boot_shot(seeds, idx=None):
        """Áramkörönként: érvényes minták száma rögzítve, az optimumtalálat binomiális újrahúzása (a post arány shotzaja)."""
        km = np.array([rng.binomial(pc[("cp_seq", s)]["nf"], post[("cp_seq", s)], NB) / pc[("cp_seq", s)]["nf"] for s in seeds])
        pn = np.array([rng.binomial(pc[("pen", s)]["nf"], post[("pen", s)], NB) / pc[("pen", s)]["nf"] for s in seeds])
        return km - pn                                                   # (n_inst, NB)

    shot = boot_shot(new).mean(0)
    ci_a = np.percentile(shot, [2.5, 97.5])
    diffs = boot_shot(new)                                              # példány + shot: a példányokat is visszatevéssel húzzuk
    pick = rng.integers(0, len(new), (NB, len(new)))
    both = diffs[pick, np.arange(NB)[:, None]].mean(1)
    ci_b = np.percentile(both, [2.5, 97.5])
    from scipy import stats
    tq = stats.t.ppf(0.975, len(d) - 1)
    se = d.std(ddof=1) / math.sqrt(len(d))
    ci_c = (d.mean() - tq * se, d.mean() + tq * se)
    sign_p = stats.binomtest(int((d > 0).sum()), len(d), 0.5).pvalue

    # jóslatok a ±1,96 SE sávon kívül
    rows = []
    for ent in pred["rows"]:
        cfg, s, pp = ent.get("config"), ent.get("seed"), ent.get("pred_post")
        key = (cfg, s)
        if key not in pc or pp is None:
            continue
        nf, obs = pc[key]["nf"], post[key]
        z_obs = (obs - pp) / math.sqrt(max(obs * (1 - obs), 1e-12) / nf)
        z_pred = (obs - pp) / math.sqrt(max(pp * (1 - pp), 1e-12) / nf)
        rows.append(dict(config=cfg, seed=s, pred=pp, obs=obs, z_obs=z_obs, z_pred=z_pred))
    out_obs = [x for x in rows if abs(x["z_obs"]) > 1.96]
    out_pred = [x for x in rows if abs(x["z_pred"]) > 1.96]

    res = dict(
        note="UTÓLAGOS számítás, nem előre rögzített; az előre rögzített H1–H3 ítéletet nem változtatja meg.",
        mean_diff=float(d.mean()), inst_sd=float(d.std(ddof=1)),
        ci_shot_only=[float(x) for x in ci_a], ci_instance_and_shot=[float(x) for x in ci_b], ci_paired_t=[float(x) for x in ci_c],
        sign_test_p=float(sign_p), n_pred=len(rows),
        outside_obs_se=[(x["config"], x["seed"], round(x["z_obs"], 2)) for x in out_obs],
        outside_pred_se=[(x["config"], x["seed"], round(x["z_pred"], 2)) for x in out_pred])

    if a.usage:
        from qiskit_ibm_runtime import QiskitRuntimeService
        svc = QiskitRuntimeService()
        sub = json.load(open(os.path.join(run_dir, "submission.json"), encoding="utf-8"))
        jid = next(iter(j["job_id"] for j in sub.get("jobs", []) if j.get("job_id")), None) or "dc2pj9ts2omc738cdalg"
        job = svc.job(jid)
        m = job.metrics()
        usage = dict(job_id=jid, status=str(job.status()), usage=m.get("usage"), timestamps=m.get("timestamps"))
        try:
            iu = dict(svc.usage())
            for k in ("instance_id", "plan_id"):                      # fiókazonosító: nem kerül a (később nyilvános) projektbe
                iu.pop(k, None)
            usage["instance_usage"] = iu
        except Exception as e:                                          # noqa: BLE001
            usage["instance_usage_error"] = f"{type(e).__name__}: {e}"
        with open(os.path.join(run_dir, "usage_query.json"), "w", encoding="utf-8") as f:
            json.dump(usage, f, ensure_ascii=False, indent=1, default=str)
        res["usage_file"] = "usage_query.json"

    with open(os.path.join(run_dir, "utolagos_hw5.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    pct = lambda v: f"{100 * v:.2f}".replace(".", ",")           # noqa: E731
    md = ["# Ötödik futás: utólagos kiegészítő számítások (nem előre rögzített)", "",
          "A kritikai review (F-2, K-1) nyomán. Az előre rögzített H1–H3 ítéletet nem változtatja meg.", "",
          "| A KM − pen utószűrt átlagkülönbség (10 új példány) 95%-os intervalluma | érték |", "|---|---|",
          f"| átlagkülönbség | {pct(d.mean())} pont (példányok közti SD {pct(d.std(ddof=1))} pont) |",
          f"| csak shotzaj, rögzített példányok (az előre rögzített módszer) | [{pct(ci_a[0])}; {pct(ci_a[1])}] |",
          f"| példány + shot bootstrap | [{pct(ci_b[0])}; {pct(ci_b[1])}] |",
          f"| párosított t (n = 10) | [{pct(ci_c[0])}; {pct(ci_c[1])}] |",
          f"| előjelpróba (KM > pen {int((d > 0).sum())}/10) | p = {sign_p:.4f} |", "",
          f"**Jóslatok a ±1,96 SE sávon kívül** ({len(rows)} utószűrt jóslatból): a mért arány SE-jével {len(out_obs)}, "
          f"a jósolt arány SE-jével {len(out_pred)} (várható kb. {0.05 * len(rows):.1f}).", ""]
    for lab, lst in (("mért SE", out_obs), ("jósolt SE", out_pred)):
        if lst:
            md.append(f"- {lab}: " + ", ".join(f"{c} {s} (z = {z:+.2f})".replace(".", ",") for c, s, z in
                                               [(x["config"], x["seed"], x["z_obs"] if lab == "mért SE" else x["z_pred"]) for x in lst]))
    if a.usage:
        u = json.load(open(os.path.join(run_dir, "usage_query.json"), encoding="utf-8"))
        md += ["", f"**Gépidő (IBM lekérdezés, `usage_query.json`):** job {u['job_id']}: {u.get('usage')}; keret: {u.get('instance_usage')}."]
    with open(os.path.join(run_dir, "utolagos_hw5.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
