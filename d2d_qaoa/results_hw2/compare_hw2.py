#!/usr/bin/env python
"""Predicted vs measured for the second hardware run. Local only (no account, no network).

    python compare_hw2.py                 # the latest hw/runs/submit_* (if none: the latest hw/runs/local_*)
    python compare_hw2.py RUN_DIR

Reads the fetched results of a run (hw/runs/<run>/result_<arm>__<job>.json, written by run_ibm_hw2.py --fetch or
--local-sim) and results_hw2/predictions.json (written BEFORE the run by d2d_noise_model.py --predict), and writes
predicted_vs_measured.md / .json into the run folder:
  1. integrity: SHA-256 of predictions.json against the hash recorded in predictions.md; package and model-code hashes;
  2. D test (day to day): every predicted configuration against its 95% interval (numbers written before the run);
  3. S test (structure): the frozen protocol of d2d_noise_model.py refitted on this run's own J1 data, held-out
     configurations against the refitted intervals;
  4. the verdict by the falsification rule stored in predictions.json;
  5. the predictions on which the models M1 and M2 differ; refitted parameters next to the run-1 ones.
"""
import glob
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
HW = os.path.join(HERE, "hw")
sys.path.insert(0, ROOT)
import d2d_noise_model as NM  # noqa: E402

CFG_HU = NM.CFG_HU
MODELS = [("LEAK_M1", "M1"), ("LEAK_M2", "M2"), ("PEN", "bünt."), ("LEAK_M1_calscaled", "M1 kal."), ("LEAK_M2_calscaled", "M2 kal."),
          ("T1_ONLY", "csak T1"), ("LEAK_M1_M2_no_time_dependence", "M1 = M2"), ("AER", "Aer")]
Q_HU = dict(valid="érvényes", raw="P(opt) nyers", post="P(opt) utószűrve")


def hu(x, d=2):
    return "–" if x is None or (isinstance(x, float) and np.isnan(x)) else ("%.*f" % (d, x)).replace(".", ",")


def pick_run(arg):
    if arg:
        return arg if os.path.isabs(arg) else (arg if os.path.isdir(arg) else os.path.join(HW, arg))
    for prefix in ("submit_", "local_"):
        runs = sorted(d for d in glob.glob(os.path.join(HW, "runs", prefix + "*")) if glob.glob(os.path.join(d, "result_*.json")))
        if runs:
            return runs[-1]
    raise SystemExit("nincs kiértékelhető futás a hw/runs mappában (előbb: run_ibm_hw2.py --fetch vagy --local-sim)")


def measured_groups(result):
    """{(kind, config, r): dict(valid, raw, post, *_se, n)} of one arm, computed like the runner's summary."""
    groups = {}
    for c in result["circuits"]:
        groups.setdefault((c["kind"], c["config"], c["r"]), []).append(c)
    out = {}
    for k, lst in groups.items():
        obs = [dict(shots=c["metrics"]["shots"], nv=c["metrics"]["n_feasible"], no=c["metrics"].get("n_opt", 0.0), d=dict(cz=c["cz"])) for c in lst]
        m = NM.measured_group(obs)
        if k[0] != "qaoa":
            m.update(raw=None, post=None, raw_se=None, post_se=None)
        m["per_circuit"] = {c["name"]: dict(valid=c["metrics"]["feasible_raw"], raw=c["metrics"].get("p_opt_raw"),
                                            post=c["metrics"].get("p_opt_post")) for c in lst}
        out[k] = m
    return out


def main(arg=None):
    run_dir = pick_run(arg)
    L, J = [], dict(run_dir=run_dir)
    A = L.append
    pred_path = os.path.join(HERE, "predictions.json")
    pred = NM.load_json(pred_path)
    sha = NM.sha256_file(pred_path)
    md_path = os.path.join(HERE, "predictions.md")
    md = open(md_path, encoding="utf-8").read() if os.path.exists(md_path) else ""
    m = re.search(r"`predictions\.json` SHA-256:\*\* `([0-9a-f]{64})`", md)
    recorded = m.group(1) if m else None
    meta = NM.load_package_meta()
    results = {}
    for f in sorted(glob.glob(os.path.join(run_dir, "result_*.json"))):
        d = NM.load_json(f)
        results[d["arm"]] = d
    if not results:
        raise SystemExit(f"nincs result_*.json ebben a mappában: {run_dir}")
    is_local = all(str(d["job_id"]).startswith("local-") for d in results.values())
    sub = NM.load_json(os.path.join(run_dir, "submission.json")) if os.path.exists(os.path.join(run_dir, "submission.json")) else {}
    integ = dict(predictions_sha256=sha, recorded_in_md=recorded, predictions_match=bool(recorded == sha),
                 package_meta_match=NM.sha256_file(os.path.join(HW, "package_meta.json")) == pred["package"]["package_meta_sha256"],
                 noise_model_match=NM.sha256_file(os.path.join(ROOT, "d2d_noise_model.py")) == pred["noise_model_sha256"],
                 predictions_created_utc=pred["created_utc"], run_created_utc=sub.get("created_utc"),
                 predictions_older_than_run=(pred["created_utc"] < sub["created_utc"]) if sub.get("created_utc") else None)
    J["integrity"] = integ
    A("# Jóslat és mérés összevetése – második hardveres futás")
    A("")
    A(f"- **Futás:** `{os.path.basename(run_dir)}`, gép: {sub.get('backend', '?')}, karok: {', '.join(results)}.")
    if is_local:
        A("- **Ez HELYI SZIMULÁCIÓ (FakeKingston zajmodell), nem a valódi gép.** A DD és a twirling nincs szimulálva. A jóslatok a "
          "valódi gép első futására illesztett számok, ezért az alábbi eltérések itt csak a szkript működését mutatják, a modellről "
          "semmit nem mondanak.")
    A(f"- **`predictions.json` SHA-256:** `{sha}` – a `predictions.md`-ben rögzített hash-sel "
      + ("**egyezik**." if integ["predictions_match"] else f"**NEM EGYEZIK** (rögzített: `{recorded}`)! A jóslatok a rögzítés óta megváltoztak."))
    A(f"- A jóslat időbélyege (UTC): {pred['created_utc']}; a beküldésé: {sub.get('created_utc', '?')}"
      + ("" if integ["predictions_older_than_run"] is None else
         (" – a jóslat a korábbi." if integ["predictions_older_than_run"] else " – **a jóslat NEM korábbi a futásnál!**")))
    if not integ["package_meta_match"]:
        A("- **Figyelem:** a `hw/package_meta.json` megváltozott a jóslatok készítése óta.")
    if not integ["noise_model_match"]:
        A("- **Figyelem:** a `d2d_noise_model.py` megváltozott a jóslatok készítése óta; az S próba így nem a rögzített protokollal fut.")
    A("")

    # ---- CZ counts: package (used for the predictions) vs submitted
    diff = []
    for arm, d in results.items():
        for c in d["circuits"]:
            pk = meta["circuits"][c["name"]]["fake"]["cz"]
            if c["cz"] != pk:
                diff.append((arm, c["name"], pk, c["cz"]))
    J["cz_differences"] = diff
    if diff:
        A(f"- **A beküldött áramkörök CZ-száma {len(diff)} esetben eltér a csomagbelitől** (amivel a jóslat számolt), pl. "
          + "; ".join(f"{n}: {a} → {b}" for _, n, a, b in diff[:4]) + ". Az S próba a beküldött CZ-számokkal számol, a D próba nem.")
        A("")

    # ---- D: every predicted configuration against its interval
    A("## D próba: a futás előtt leírt jóslatok")
    A("")
    A("Mért érték (zárójelben a binomiális SE) és jóslat [95%-os intervallum], %-ban. **KINT** = a mért érték az intervallumon kívül.")
    A("")
    D_rows = []
    meas = {arm: measured_groups(d) for arm, d in results.items()}
    for arm in results:
        rows = [r for r in pred["config_level"] if r["arm"] == arm]
        if not rows:
            continue
        A(f"### {arm}")
        A("")
        if all(not r["models"] for r in rows):
            A("Erre a karra nincs jóslat (a mért értékek a futás `analysis.json` fájljában vannak).")
            A("")
            continue
        mism = [r for r in rows if (r["kind"], r["config"], r["r"]) in meas[arm]
                and (meas[arm][(r["kind"], r["config"], r["r"])]["n"] != r["n_circuits"] or results[arm]["shots"] != r["shots"])]
        if mism:
            A(f"**Figyelem:** ebben a karban a mért példányszám vagy mintaszám ({results[arm]['shots']} minta) eltér attól, amire a "
              f"jóslat intervalluma készült ({rows[0]['shots']} minta, konfigurációnként {rows[0]['n_circuits']} áramkör); az intervallumok "
              "ezért itt túl szűkek vagy túl tágak.")
            A("")
        cols = [(key, lab) for key, lab in MODELS if any(key in r["models"] for r in rows)]
        A("| Konfiguráció | Mennyiség | Mért | " + " | ".join(lab for _, lab in cols) + " |")
        A("|---|---|---|" + "---|" * len(cols))
        for r in rows:
            k = (r["kind"], r["config"], r["r"])
            if k not in meas[arm] or r["config"] in ("spam_zeros", "spam_ones"):
                continue
            ms = meas[arm][k]
            label = CFG_HU.get(r["config"], r["config"]) + (f" r = {r['r']}" if r["kind"] == "qaoa" and r["config"] != "w_only" else "")
            for q in NM.QUANT:
                if ms.get(q) is None:
                    continue
                cells = []
                for key, lab in cols:
                    c = (r["models"].get(key) or {}).get(q)
                    if c is None:
                        cells.append("")
                        continue
                    inside = bool(c["lo"] <= ms[q] <= c["hi"])
                    cells.append(f"{hu(100 * c['pred'])} [{hu(100 * c['lo'])}; {hu(100 * c['hi'])}]" + ("" if inside else " **KINT**"))
                    D_rows.append(dict(arm=arm, config=r["config"], r=r["r"], quantity=q, model=key, measured=ms[q], measured_se=ms[q + "_se"],
                                       pred=c["pred"], lo=c["lo"], hi=c["hi"], inside=inside, status=r["models"][key].get("status")))
                A(f"| {label if q == 'valid' else ''} | {Q_HU[q]} | {hu(100 * ms[q])} ({hu(100 * ms[q + '_se'])}) | " + " | ".join(cells) + " |")
        A("")
    J["D_rows"] = D_rows

    # circuit level: how many single circuits fall inside their own interval
    cl = {}
    for c in pred["circuit_level"]:
        if c["arm"] not in results:
            continue
        got = next((mm["per_circuit"][c["name"]] for mm in meas[c["arm"]].values() if c["name"] in mm["per_circuit"]), None)
        if got is None:
            continue
        for key, mdl in c["models"].items():
            for q, cell in mdl.items():
                if got.get(q) is None:
                    continue
                t = cl.setdefault((key, q), [0, 0])
                t[1] += 1
                t[0] += bool(cell["lo"] <= got[q] <= cell["hi"])
    J["circuit_level_inside"] = {f"{k[0]}|{k[1]}": v for k, v in cl.items()}
    if cl:
        A("**Áramkörönként** (az intervallumon belül / összes; 95%-os intervallumnál kb. 95% a várt):")
        A("")
        A("| Modell | érvényes | P(opt) nyers | P(opt) utószűrve |")
        A("|---|---|---|---|")
        for key, lab in MODELS:
            if any((key, q) in cl for q in NM.QUANT):
                A(f"| {lab} | " + " | ".join(f"{cl[(key, q)][0]} / {cl[(key, q)][1]}" if (key, q) in cl else "–" for q in NM.QUANT) + " |")
        A("")

    # ---- verdicts
    fz = pred["falsification"]
    held = [tuple(k) for k in fz["S_structure"]["held_out"]]
    max_out = fz["S_structure"]["max_outside"]
    verdict = {}
    arm = fz["S_structure"]["arm"]
    A("## A cáfolási szabály kiértékelése")
    A("")
    if arm not in results:
        A(f"A(z) {arm} kar nincs a futásban, a próbák nem értékelhetők ki.")
    else:
        ideal = NM.Ideal(meta)
        refit = NM.fit_and_check(meta, NM.hw2_rows(results[arm]), ideal)
        J["S_refit"] = dict(params={m_: p["summary"] for m_, p in refit["params"].items()}, checks=refit["checks"], skipped=refit["skipped"])
        A(f"Kihagyott konfigurációk ({arm}): " + ", ".join(CFG_HU.get(c, c) + (f" r = {r}" if c != "w_only" else "") for c, r in held)
          + f"; mennyiségek: érvényes arány, utószűrt P(opt). Szabály: a modell megbukott, ha {max_out}-nél több pár van kint.")
        A("")
        A("| Modell | S próba (újraillesztve ezen a futáson): kint / összes | D próba (az első futás számaival): kint / összes | Ítélet |")
        A("|---|---|---|---|")
        for model, key in (("M1", "LEAK_M1"), ("M2", "LEAK_M2")):
            if model in refit["skipped"]:
                A(f"| {model} | nem értékelhető: {refit['skipped'][model]} | | |")
                continue
            s = NM.held_out_verdict(refit["checks"], model, held, ("valid", "post"), max_out)
            d_used = [x for x in D_rows if x["arm"] == arm and x["model"] == key and (x["config"], x["r"]) in held and x["quantity"] in ("valid", "post")
                      and not (model == "M2" and x["config"] == "gamma0_cp_seq" and x["quantity"] == "valid")]
            d_out = [(x["config"], x["r"], x["quantity"]) for x in d_used if not x["inside"]]
            s_fail, d_fail = s["falsified"], len(d_out) > max_out
            text = ("a modell alakja megmaradt, a paraméterek sem változtak kimutathatóan" if not s_fail and not d_fail else
                    "a modell alakja megmaradt, de a PARAMÉTEREK megváltoztak a két nap között" if not s_fail else
                    "**a modell MEGBUKOTT**" + ("" if d_fail else " (az S próbán; a D próbán nem)"))
            verdict[model] = dict(S=s, D=dict(n_compared=len(d_used), n_outside=len(d_out), outside=d_out, falsified=d_fail), text=text)
            A(f"| {model} | {s['n_outside']} / {s['n_compared']} | {len(d_out)} / {len(d_used)} | {text} |")
        A("")
        for model in verdict:
            v = verdict[model]
            if v["S"]["outside"] or v["D"]["outside"]:
                f_ = lambda lst: ", ".join(f"{CFG_HU.get(c, c)} r = {r} ({Q_HU[q]})" for c, r, q in lst) or "–"  # noqa: E731
                A(f"- {model}: S próbán kint: {f_(v['S']['outside'])}; D próbán kint: {f_(v['D']['outside'])}.")
        A("")
        A("**S próba részletei** (mért / újraillesztett jóslat [95%-os intervallum], %):")
        A("")
        A("| Modell | Konfiguráció | Szerep | Érvényes | P(opt) utószűrve |")
        A("|---|---|---|---|---|")
        for r in refit["checks"]:
            if r["model"] == "PEN":
                continue
            cells = [f"{hu(100 * r[q]['measured'])} / {hu(100 * r[q]['pred'])} [{hu(100 * r[q]['lo'])}; {hu(100 * r[q]['hi'])}]"
                     + ("" if r[q]["inside"] else " **KINT**") for q in ("valid", "post")]
            role = "illesztett" if r["role"] == "fitted" else "kihagyott" if r["role"] == "held-out" else "érvényes: illesztett, utószűrt: kihagyott"
            A(f"| {r['model']} | {CFG_HU.get(r['config'], r['config'])} r = {r['r']} | {role} | {cells[0]} | {cells[1]} |")
        A("")
        A("**Paraméterek: első futás (jóslat alapja) és ez a futás (újraillesztve)**, 95%-os bootstrap intervallummal:")
        A("")
        A("| Paraméter | Első futás (DD nélkül) | Ez a futás |")
        A("|---|---|---|")
        p1 = pred["models"]["parameters"]["dd_off"]
        for model in ("M1", "M2", "PEN"):
            if model not in refit["params"]:
                continue
            for k, s2 in refit["params"][model]["summary"].items():
                if k not in p1[model] or k.startswith("F_") or k == "f_r3":
                    continue
                sc = 100 if k.startswith("e_") else 1
                s1 = p1[model][k]
                A(f"| {model}: {k}{' (%/CZ)' if sc == 100 else ''} | {hu(sc * s1['value'], 3)} [{hu(sc * s1['lo'], 3)}; {hu(sc * s1['hi'], 3)}] | "
                  f"{hu(sc * s2['value'], 3)} [{hu(sc * s2['lo'], 3)}; {hu(sc * s2['hi'], 3)}] |")
        A("")
    J["verdict"] = verdict

    # ---- discriminating predictions
    if arm in results:
        A("## Ahol M1 és M2 mást jósolt")
        A("")
        A("| Mennyiség | Mért | M1 | M2 | Melyikkel fér össze |")
        A("|---|---|---|---|---|")
        for cfg, r, q in (("spam_onehot0", 0, "valid"), ("spam_onehot1", 0, "valid"), ("spam_onehot2", 0, "valid"), ("gamma0_cp_seq", 1, "valid"),
                          ("wrong_cp_seq", 3, "post")):
            xs = {x["model"]: x for x in D_rows if x["arm"] == arm and (x["config"], x["r"], x["quantity"]) == (cfg, r, q)}
            if "LEAK_M1" not in xs or "LEAK_M2" not in xs:
                continue
            a, b = xs["LEAK_M1"], xs["LEAK_M2"]
            who = "mindkettő" if a["inside"] and b["inside"] else "M1" if a["inside"] else "M2" if b["inside"] else "egyik sem"
            A(f"| {CFG_HU.get(cfg, cfg)}{f' r = {r}' if r else ''}, {Q_HU[q]} | {hu(100 * a['measured'])} ({hu(100 * a['measured_se'])}) | "
              f"{hu(100 * a['pred'])} [{hu(100 * a['lo'])}; {hu(100 * a['hi'])}] | {hu(100 * b['pred'])} [{hu(100 * b['lo'])}; {hu(100 * b['hi'])}] | {who} |")
        wd = [x for x in D_rows if x["arm"] == arm and x["config"].startswith("w_delay") and x["model"] in ("T1_ONLY", "LEAK_M1_M2_no_time_dependence")]
        for cfg in sorted({x["config"] for x in wd}):
            xs = {x["model"]: x for x in wd if x["config"] == cfg}
            a, b = xs["LEAK_M1_M2_no_time_dependence"], xs["T1_ONLY"]
            who = "CZ-szám (M1, M2)" if a["inside"] and not b["inside"] else "idő (T1)" if b["inside"] and not a["inside"] else \
                "mindkettő" if a["inside"] else "egyik sem"
            A(f"| {CFG_HU.get(cfg, cfg)}, érvényes | {hu(100 * a['measured'])} ({hu(100 * a['measured_se'])}) | M1 = M2 (nincs változás): "
              f"{hu(100 * a['pred'])} [{hu(100 * a['lo'])}; {hu(100 * a['hi'])}] | csak T1: {hu(100 * b['pred'])} [{hu(100 * b['lo'])}; {hu(100 * b['hi'])}] | {who} |")
        A("")
    A("Nem számít bele az ítéletbe: büntetőtagos QAOA (modellen kívüli), 15 qubit (extrapoláció), J2 karok (a DD és a twirling nincs a "
      "modellben), SPAM, W + várakozás. A karok egymáshoz mérése (A/A különbséggel) a futás `analysis.json` fájljában van.")
    text = "\n".join(L) + "\n"
    with open(os.path.join(run_dir, "predicted_vs_measured.md"), "w", encoding="utf-8") as fh:
        fh.write(text)
    NM.save_json(os.path.join(run_dir, "predicted_vs_measured.json"), J)
    print(text)
    print("mentve:", os.path.join(run_dir, "predicted_vs_measured.md"))
    return J


if __name__ == "__main__":
    for _st in (sys.stdout, sys.stderr):
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    main(sys.argv[1] if len(sys.argv) > 1 else None)
