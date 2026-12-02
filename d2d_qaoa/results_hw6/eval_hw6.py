"""Hatodik futás kiértékelése (J7_pen_lam12): pontosan a results_hw6/terv_hw6.md R1-R5 szabályai, a predictions_hw6.json `rules` és `pred` mezőjéből.
Bemenet: a hw/run_ibm_hw6.py --fetch által készített futásmappa (hw/runs/submit_*/, benne result_J7_pen_lam12__*.json), vagy a --local-sim
futásmappája (csak a kódút próbájára). Csak helyi számolás.

    python results_hw6/eval_hw6.py hw/runs/submit_... [--pred-sha HASH] [--pred-dir DIR] [--out-dir DIR] [--skip-file-hashes]

Ellenőrzések (eltérésnél leáll): a jóslatfájl SHA-256-ja a .sha256 fájllal (vagy --pred-sha); a jóslatban rögzített script_sha256 (predict_hw6.py),
package_meta_sha256, runner_sha256, eval_sha256 (ez a fájl önmaga), terv_sha256, lambda_noisy_sha256 (results_lambda/lambda_noisy.json),
calib_sha256 (calib_hw5_noisy.json). A --skip-file-hashes CSAK tesztre való (a fájl-hash ellenőrzést kihagyja).
A szabályok a `rules` mezőből jönnek:
  rules.R1 / R2: dict(arm_km, arm_pen, metric="post")                      a páros t 95%-os CI előjele dönt
  rules.R3:      dict(metric="raw", arm_km, arms_pen=[...], min_wins=12)   mindegyik pen-karral szemben legalább min_wins/15
  rules.R4:      dict(arms=[...], quantities=["valid","post"], max_outside=2)  a sávokat a pred.arms[kar][mennyiség] = dict(pred, lo, hi) adja
  rules.R5:      dict(anchor="cp_seq_r3_seed1013", quantity="valid", ref=0.397, tol=0.05)
Kimenet a --out-dir mappába (alapértelmezés: a futásmappa): eval_hw6.md, eval_hw6.json.
"""
import argparse
import glob
import hashlib
import importlib.util
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HW = os.path.join(HERE, "hw")
ROOT = os.path.dirname(HERE)
HW5_RUN = os.path.join(ROOT, "results_hw5", "hw", "runs", "submit_20261124_150528")
ARM = "J7_pen_lam12"
KM = "cp_seq_r3"
PENS = ["pen_r3_lam0.5gmax", "pen_r6_lam0.5gmax", "pen_r3_lamgmax+1"]
ALL = [KM] + PENS
N_BOOT, BOOT_SEED = 10000, 20261125            # a leíró bootstrapre; a döntés a páros t-re épül (R1, R2)
HASH_FILES = dict(script_sha256="predict_hw6.py", package_meta_sha256="hw/package_meta.json", runner_sha256="hw/run_ibm_hw6.py",
                  eval_sha256="eval_hw6.py", terv_sha256="terv_hw6.md", lambda_noisy_sha256="../results_lambda/lambda_noisy.json",
                  calib_sha256="calib_hw5_noisy.json")


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def pc(x, d=2):
    return "n/a" if x is None else ("%.*f" % (d, 100 * x)).replace(".", ",")


def load_runner():
    spec = importlib.util.spec_from_file_location("run_ibm_hw6_eval", os.path.join(HW, "run_ibm_hw6.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def metrics_table(R, meta, result_path):
    with open(result_path, encoding="utf-8") as f:
        d = json.load(f)
    out = {}
    for c in d["circuits"]:
        cm = meta["circuits"][c["name"]]
        inst = meta["instances"][cm["inst"]] if cm.get("inst") else None
        out[c["name"]] = dict(meta=cm, counts=c["counts"], m=R.metrics_from_counts(inst, c["counts"], cm["p"], cm["m"]))
    return d, out


def cat_probs(m):
    S = m["shots"]
    po, pf = m["n_opt"] / S, m["n_feasible"] / S
    return np.array([po, pf - po, 1 - pf]), int(S)


def val(m, metric):
    v = {"raw": m["p_opt_raw"], "post": m["p_opt_post"], "valid": m["feasible_raw"]}[metric]
    return 0.0 if v is None else float(v)          # utószűrt: ha nincs érvényes minta, 0


def draw_metric(draw, S, metric):
    if metric == "raw":
        return draw[:, 0] / S
    nf = draw[:, 0] + draw[:, 1]
    return np.where(nf > 0, draw[:, 0] / np.maximum(nf, 1), 0.0)


def boot_instance_shot(pk, pp, metric, rng, n_boot):
    """Példány + shot bootstrap (leíró): példányok visszatevéses húzása, minden húzott példány két áramkörének multinomiális újramintázása."""
    n = len(pk)
    idx = rng.integers(0, n, (n_boot, n))
    out = np.zeros((n_boot, n))
    for t in range(n):
        for j in range(n):
            sel = np.where(idx[:, t] == j)[0]
            if sel.size == 0:
                continue
            (a, sa), (b, sb) = pk[j], pp[j]
            dk, dp = rng.multinomial(sa, a / a.sum(), sel.size), rng.multinomial(sb, b / b.sum(), sel.size)
            out[sel, t] = draw_metric(dk, sa, metric) - draw_metric(dp, sb, metric)
    return out.mean(axis=1)


def t_ci(d):
    from scipy import stats
    n = len(d)
    mu, sd = float(np.mean(d)), float(np.std(d, ddof=1))
    h = float(stats.t.ppf(0.975, n - 1)) * sd / np.sqrt(n)
    return mu - h, mu + h


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--pred-sha", default=None)
    ap.add_argument("--pred-dir", default=HERE, help="a predictions_hw6.json / .sha256 mappája (alapértelmezés: results_hw6/)")
    ap.add_argument("--out-dir", default=None, help="a kimenet mappája (alapértelmezés: a futásmappa)")
    ap.add_argument("--skip-file-hashes", action="store_true", help="CSAK teszthez: a jóslatban rögzített fájl-hash-ek ellenőrzése kimarad")
    a = ap.parse_args()
    run_dir = a.run_dir if os.path.isabs(a.run_dir) else os.path.join(HERE, a.run_dir)
    out_dir = a.out_dir or run_dir
    os.makedirs(out_dir, exist_ok=True)
    pj = os.path.join(a.pred_dir, "predictions_hw6.json")
    if not os.path.isfile(pj):
        sys.exit(f"nincs rögzített jóslat ({pj}); a kiértékelés leáll.")
    h = sha(pj)
    if a.pred_sha:
        want = a.pred_sha
    else:
        ps = os.path.join(a.pred_dir, "predictions_hw6.sha256")
        if not os.path.isfile(ps):
            sys.exit(f"nincs {ps}; adj meg --pred-sha értéket. A kiértékelés leáll.")
        want = open(ps, encoding="utf-8").read().split()[0]
    if h != want.lower():
        sys.exit(f"A jóslatfájl SHA-256-ja ({h}) NEM egyezik a rögzítettel ({want}); a kiértékelés leáll.")
    pred = json.load(open(pj, encoding="utf-8"))
    hash_checks = {}
    for key, rel in HASH_FILES.items():
        path = os.path.normpath(os.path.join(HERE, rel))
        rec = pred.get(key)
        cur = sha(path) if os.path.isfile(path) else None
        hash_checks[key] = dict(file=rel, recorded=rec, current=cur, ok=bool(rec and cur and rec.lower() == cur))
    if os.path.isfile(os.path.join(HERE, "terv_hw6.sha256")):
        tv = open(os.path.join(HERE, "terv_hw6.sha256"), encoding="utf-8").read().split()[0].lower()
        hash_checks["terv_sha256"]["matches_terv_hw6_sha256_file"] = bool(hash_checks["terv_sha256"]["current"] == tv)
        hash_checks["terv_sha256"]["ok"] = bool(hash_checks["terv_sha256"]["ok"] and hash_checks["terv_sha256"]["matches_terv_hw6_sha256_file"])
    bad = [k for k, v in hash_checks.items() if not v["ok"]]
    if bad and not a.skip_file_hashes:
        sys.exit("A jóslatban rögzített fájl-hash(ek) NEM egyeznek a mostani fájlokkal: " + ", ".join(f"{k} ({hash_checks[k]['file']})" for k in bad)
                 + "; a kiértékelés leáll.")
    rules = pred.get("rules") or {}
    miss = [k for k in ("R1", "R2", "R3", "R4", "R5") if k not in rules]
    if miss:
        sys.exit(f"a jóslatfájl `rules` mezőjéből hiányzik: {', '.join(miss)}; a kiértékelés leáll.")
    R = load_runner()
    with open(os.path.join(HW, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    f = glob.glob(os.path.join(run_dir, f"result_{ARM}__*.json"))
    assert len(f) == 1, (run_dir, f)
    d, T = metrics_table(R, meta, f[0])
    seeds, aseed = meta["hw6"]["roles"]["new_seeds"], meta["hw6"]["roles"]["anchor_seed"]
    assert len(T) == len(meta["hw6"]["order"]) == 67, len(T)
    name = lambda arm, s: f"{arm}_seed{s}"
    n = len(seeds)
    rng = np.random.default_rng(BOOT_SEED)
    # ---- példányonként és karonként
    per = {arm: [] for arm in ALL}
    for arm in ALL:
        for s in seeds:
            m = T[name(arm, s)]["m"]
            per[arm].append(dict(seed=s, valid=m["feasible_raw"], valid_se=m["feasible_se"], raw=m["p_opt_raw"], raw_se=m["p_opt_raw_se"],
                                 post=m["p_opt_post"], post_se=m["p_opt_post_se"], n_feasible=m["n_feasible"], n_opt=m["n_opt"],
                                 ideal_post=T[name(arm, s)]["meta"]["ideal"]["p_opt_given_feasible"], cz=T[name(arm, s)]["meta"]["fake"]["cz"]))
    z0 = lambda x: 0.0 if x is None else x
    means = {}
    for arm in ALL:
        r = per[arm]
        means[arm] = {}
        for k in ("valid", "raw", "post"):
            v = [z0(x[k]) for x in r]
            means[arm][k] = dict(mean=float(np.mean(v)), se_binom=float(np.sqrt(sum(z0(x[k + "_se"]) ** 2 for x in r)) / n),
                                 se_between=float(np.std(v, ddof=1) / np.sqrt(n)), n_zero_feasible=int(sum(x[k] is None for x in r)))
    # ---- páros különbségek KM - pen (leíró + R1/R2/R3 bemenete)
    comps = {}
    for pen in PENS:
        for metric in ("raw", "post"):
            dv = np.array([val(T[name(KM, s)]["m"], metric) - val(T[name(pen, s)]["m"], metric) for s in seeds])
            pk = [cat_probs(T[name(KM, s)]["m"]) for s in seeds]
            pp = [cat_probs(T[name(pen, s)]["m"]) for s in seeds]
            tlo, thi = t_ci(dv)
            bd = boot_instance_shot(pk, pp, metric, rng, N_BOOT)
            blo, bhi = (float(x) for x in np.percentile(bd, [2.5, 97.5]))
            wins, losses = int(np.sum(dv > 0)), int(np.sum(dv < 0))
            comps[f"{pen}|{metric}"] = dict(pen=pen, metric=metric, mean_diff=float(dv.mean()), diffs=dv.tolist(), t_ci95=[tlo, thi], boot_ci95=[blo, bhi],
                                            wins=wins, losses=losses, ties=int(n - wins - losses))
    # ---- horgonyok a hw5-höz képest
    anch = []
    r5 = glob.glob(os.path.join(HW5_RUN, "result_J6_newinst12__*.json"))
    if r5:
        c5 = {c["name"]: c["metrics"] for c in json.load(open(r5[0], encoding="utf-8"))["circuits"]}
        for cfg in ("cp_seq", "pen"):
            nm = f"{cfg}_r3_seed{aseed}"
            now, old = T[nm]["m"], c5[nm]
            row = dict(name=nm)
            for k, kse, key in (("valid", "feasible", "feasible_raw"), ("raw", "p_opt_raw", "p_opt_raw"), ("post", "p_opt_post", "p_opt_post")):
                se_now, se_old = now[kse + "_se"], old[kse + "_se"]
                dd = None if now[key] is None or old[key] is None else now[key] - old[key]
                z = None if dd is None or not (se_now or se_old) else dd / float(np.hypot(se_now or 0, se_old or 0))
                row[k] = dict(hw5=old[key], now=now[key], diff=dd, z=z)
            anch.append(row)
    # ================= az R1-R5 szabályok =================
    verdict = {}
    for rk in ("R1", "R2"):
        ru = rules[rk]
        c = comps[f"{ru['arm_pen']}|{ru['metric']}"]
        lo, hi = c["t_ci95"]
        res = "teljesül (KM jobb)" if lo > 0 else ("a pen jobb" if hi < 0 else "döntetlen (a CI átfedi a 0-t)")
        verdict[rk] = dict(result=res, passed=bool(lo > 0), pen_better=bool(hi < 0), tie=bool(lo <= 0 <= hi), mean_diff=c["mean_diff"], t_ci95=c["t_ci95"],
                           boot_ci95=c["boot_ci95"], wins=c["wins"], losses=c["losses"], arm_pen=ru["arm_pen"], metric=ru["metric"],
                           statement=f"{ru['arm_km']} − {ru['arm_pen']} utószűrt P(opt)-különbség átlagának páros-t 95%-os CI-je")
    ru = rules["R3"]
    r3 = {}
    for pen in ru["arms_pen"]:
        c = comps[f"{pen}|{ru['metric']}"]
        r3[pen] = dict(wins=c["wins"], ok=bool(c["wins"] >= ru["min_wins"]))
    verdict["R3"] = dict(result="teljesül" if all(v["ok"] for v in r3.values()) else "NEM teljesül", passed=bool(all(v["ok"] for v in r3.values())), per_arm=r3,
                         min_wins=ru["min_wins"])
    ru = rules["R4"]
    r4 = []
    for arm in ru["arms"]:
        for q in ru["quantities"]:
            b = pred["pred"]["arms"][arm][q]
            mv = means[arm][q]["mean"]
            r4.append(dict(arm=arm, quantity=q, measured=mv, pred=b["pred"], lo=b["lo"], hi=b["hi"], inside=bool(b["lo"] <= mv <= b["hi"])))
    outside = sum(not x["inside"] for x in r4)
    verdict["R4"] = dict(result="teljesül" if outside <= ru["max_outside"] else "NEM teljesül (a sávon kívül > %d)" % ru["max_outside"],
                         passed=bool(outside <= ru["max_outside"]), n_pairs=len(r4), n_outside=int(outside), max_outside=ru["max_outside"], pairs=r4)
    ru = rules["R5"]
    now_v = T[ru["anchor"]]["m"]["feasible_raw"]
    dev = abs(now_v - ru["ref"])
    verdict["R5"] = dict(result="teljesül (nincs drift)" if dev <= ru["tol"] + 1e-12 else "NEM teljesül (driftgyanú)", passed=bool(dev <= ru["tol"] + 1e-12),
                         measured=now_v, ref=ru["ref"], tol=ru["tol"], deviation=dev, anchor=ru["anchor"])
    desc = (pred.get("pred") or {}).get("descriptive")
    tags_got = d.get("job_tags_from_server")
    tags_want = R.job_tags_for(h)
    out = dict(run=os.path.basename(run_dir), job_id=d.get("job_id"), predictions_sha256=h, hash_checks=hash_checks, file_hashes_skipped=bool(a.skip_file_hashes),
               job_tags_from_server=tags_got, job_tags_expected=tags_want, job_tags_match=(None if tags_got is None else sorted(tags_got) == sorted(tags_want)),
               verdict=verdict, means=means, per_instance=per, comparisons=comps, anchors_vs_hw5=anch, descriptive_pred=desc,
               pred_rows={nm: dict(pred=v, measured={k: val(T[nm]["m"], k) for k in ("valid", "raw", "post")}) for nm, v in ((pred.get("pred") or {}).get("rows") or {}).items() if nm in T})
    with open(os.path.join(out_dir, "eval_hw6.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    se = lambda x, s: f"{pc(x)} ± {pc(s)}"
    yn = lambda b: "n/a" if b is None else ("igen" if b else "NEM")
    L = ["# A hatodik futás kiértékelése (KM r = 3 és három büntetőtagos kar, 15 új példány, twirling nélkül)", "",
         f"- **Futás:** `{out['run']}` ({d.get('backend', '?')}; job {d.get('job_id')}).",
         f"- **Jóslatfájl SHA-256:** `{h}` (a rögzítettel egyezik).",
         "- **Rögzített fájl-hash-ek:** " + ("KIHAGYVA (--skip-file-hashes, csak teszt)" if a.skip_file_hashes else "mind egyezik")
         + " (" + ", ".join(f"{k}: {yn(v['ok'])}" for k, v in hash_checks.items()) + ").",
         f"- **Job-tagek a szerveren:** {tags_got if tags_got is not None else 'nincs az eredményfájlban'}; a jóslat hash-éből várt: {tags_want}; egyezés: {yn(out['job_tags_match'])}.", ""]
    L += ["## Karok átlaga a 15 példányon (százalék; ± binomiális SE az átlagra / példányok közti SE)", "",
          "| Kar | érvényes | nyers P(opt) | utószűrt P(opt) |", "|---|---|---|---|"]
    for arm in ALL:
        m = means[arm]
        L.append(f"| {arm} | " + " | ".join(f"{pc(m[k]['mean'])} ± {pc(m[k]['se_binom'])} / {pc(m[k]['se_between'])}" for k in ("valid", "raw", "post")) + " |")
    L += ["", "## Páros különbségek (KM − pen, százalékpont)", "",
          "| pen-kar | mérőszám | átlag | 95% CI (páros t) | 95% CI (példány + shot bootstrap) | győzelem / vereség / döntetlen |", "|---|---|---|---|---|---|"]
    for pen in PENS:
        for metric, lab in (("raw", "nyers"), ("post", "utószűrt")):
            c = comps[f"{pen}|{metric}"]
            L.append(f"| {pen} | {lab} | {pc(c['mean_diff'])} | [{pc(c['t_ci95'][0])}; {pc(c['t_ci95'][1])}] | [{pc(c['boot_ci95'][0])}; {pc(c['boot_ci95'][1])}] | "
                     f"{c['wins']} / {c['losses']} / {c['ties']} |")
    L += ["", f"(Bootstrap: {N_BOOT} replikáció, mag {BOOT_SEED}; leíró. Utószűrt: ha egy áramkörben nincs érvényes minta, értéke 0.)", "",
          "## R4 részletei: mért 15 példányos átlag a jósolt sávban (százalék)", "", "| Kar | mennyiség | jóslat | sáv | mért | sávban |", "|---|---|---|---|---|---|"]
    for x in r4:
        L.append(f"| {x['arm']} | {'érvényes' if x['quantity'] == 'valid' else 'utószűrt P(opt)'} | {pc(x['pred'])} | [{pc(x['lo'])}; {pc(x['hi'])}] | {pc(x['measured'])} | {yn(x['inside'])} |")
    L += ["", "## Példányonként (százalék; ± binomiális SE)", "",
          "| Mag | Kar | érvényes | nyers P(opt) | utószűrt P(opt) | ideális utószűrt | CZ |", "|---|---|---|---|---|---|---|"]
    for i, s in enumerate(seeds):
        for arm in ALL:
            x = per[arm][i]
            L.append(f"| {s} | {arm} | {se(x['valid'], x['valid_se'])} | {se(x['raw'], x['raw_se'])} | "
                     f"{se(x['post'], x['post_se']) if x['post'] is not None else 'n/a'} | {pc(x['ideal_post'])} | {x['cz']} |")
    L += ["", f"## Horgonyok (mag {aseed}) a hw5-höz képest", ""]
    if anch:
        L += ["| Áramkör | mérőszám | hw5 | most | különbség (z) |", "|---|---|---|---|---|"]
        for x in anch:
            for k, lab in (("valid", "érvényes"), ("raw", "nyers P(opt)"), ("post", "utószűrt P(opt)")):
                v = x[k]
                L.append(f"| {x['name']} | {lab} | {pc(v['hw5'])} | {pc(v['now'])} | {pc(v['diff'])} ({'n/a' if v['z'] is None else ('%+.1f' % v['z']).replace('.', ',')}) |")
    else:
        L.append("A hw5 eredményfájlja nem található.")
    if desc:
        L += ["", "## Leíró jóslatok (nem döntenek)", "", "```json", json.dumps(desc, ensure_ascii=False, indent=1), "```"]
    v1, v2, v3, v4, v5 = (verdict[k] for k in ("R1", "R2", "R3", "R4", "R5"))
    L += ["", "## Ítélet", "", "| Szabály | Mit mér | Eredmény | Ítélet |", "|---|---|---|---|",
          f"| R1 (elsődleges) | A − B utószűrt, páros t 95% CI | átlag {pc(v1['mean_diff'])} pp, CI [{pc(v1['t_ci95'][0])}; {pc(v1['t_ci95'][1])}], {v1['wins']}/{n} győzelem | **{v1['result']}** |",
          f"| R2 | A − C utószűrt, páros t 95% CI | átlag {pc(v2['mean_diff'])} pp, CI [{pc(v2['t_ci95'][0])}; {pc(v2['t_ci95'][1])}], {v2['wins']}/{n} győzelem | **{v2['result']}** |",
          f"| R3 | nyers P(opt): A > B, C, D, mind ≥ {v3['min_wins']}/{n} | " + "; ".join(f"{k}: {v['wins']}/{n}" for k, v in v3["per_arm"].items()) + f" | **{v3['result']}** |",
          f"| R4 | érvényes és utószűrt átlag a sávban; kell: legfeljebb {v4['max_outside']} kívül a {v4['n_pairs']} párból | {v4['n_outside']} kívül | **{v4['result']}** |",
          f"| R5 | KM-horgony érvényes aránya {pc(v5['ref'], 1)}% ± {pc(v5['tol'], 1)} pp | {pc(v5['measured'])}% (eltérés {pc(v5['deviation'])} pp) | **{v5['result']}** |"]
    with open(os.path.join(out_dir, "eval_hw6.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
