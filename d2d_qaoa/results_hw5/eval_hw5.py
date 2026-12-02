"""Ötödik futás kiértékelése (J6_newinst12). Bemenet: a hw/run_ibm_hw5.py --fetch által készített futásmappa
(hw/runs/submit_*/, benne result_J6_newinst12__*.json). A döntési szabályok (H1-H3) a predictions_hw5.md-ben rögzítettek.
Csak helyi számolás.

    python results_hw5/eval_hw5.py hw/runs/submit_... [--pred-sha HASH]
A jóslatfájl SHA-256-ját ellenőrzi (a --pred-sha értékével, ennek híján a predictions_hw5.sha256 fájllal); eltérésnél leáll.
Kimenet a futásmappába: eval_hw5.md, eval_hw5.json.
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
RUN3_DIR = os.path.join(os.path.dirname(HERE), "results_hw3", "hw", "runs", "submit_20261119_163012")
ARM = "J6_newinst12"
V_REF, V_TOL, MIN_WIN, N_BOOT, BOOT_SEED, BASELINE = 0.379, 0.05, 8, 10000, 20261124, 0.0625   # = predictions_hw5.md


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def pc(x, d=2):
    return "n/a" if x is None else ("%.*f" % (d, 100 * x)).replace(".", ",")


def load_runner():
    spec = importlib.util.spec_from_file_location("run_ibm_hw5_eval", os.path.join(HW, "run_ibm_hw5.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def metrics_table(R, meta, result_path):
    """név -> (metrikák a counts-ból, a runner metrics_from_counts-jával)."""
    with open(result_path, encoding="utf-8") as f:
        d = json.load(f)
    out = {}
    for c in d["circuits"]:
        cm = meta["circuits"][c["name"]]
        inst = meta["instances"][cm["inst"]] if cm.get("inst") else None
        out[c["name"]] = dict(meta=cm, counts=c["counts"], m=R.metrics_from_counts(inst, c["counts"], cm["p"], cm["m"]))
    return d, out


def cat_probs(m):
    """(P(opt), P(érvényes, nem opt), P(érvénytelen)) egy áramkörre; a bootstrap multinomiális húzásához."""
    S = m["shots"]
    po, pf = m["n_opt"] / S, m["n_feasible"] / S
    return np.array([po, pf - po, 1 - pf]), int(S)


def post_of(draw):
    nf = draw[0] + draw[1]
    return draw[0] / nf if nf else 0.0


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--pred-sha", default=None)
    a = ap.parse_args()
    run_dir = a.run_dir if os.path.isabs(a.run_dir) else os.path.join(HERE, a.run_dir)
    pj = os.path.join(HERE, "predictions_hw5.json")
    h = sha(pj)
    want = a.pred_sha or open(os.path.join(HERE, "predictions_hw5.sha256"), encoding="utf-8").read().split()[0]
    in_md = h in open(os.path.join(HERE, "predictions_hw5.md"), encoding="utf-8").read()
    if h != want.lower():
        sys.exit(f"A jóslatfájl SHA-256-ja ({h}) NEM egyezik a rögzítettel ({want}); a kiértékelés leáll.")
    pred = json.load(open(pj, encoding="utf-8"))
    pr = {r["name"]: r for r in pred["rows"]}
    R = load_runner()
    with open(os.path.join(HW, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    f = glob.glob(os.path.join(run_dir, f"result_{ARM}__*.json"))
    assert len(f) == 1, (run_dir, f)
    d, T = metrics_table(R, meta, f[0])
    old, new = pred["old_seeds"], pred["new_seeds"]
    assert len(T) == 37, len(T)
    rng = np.random.default_rng(BOOT_SEED)

    def row(s, grp):
        k, p = T[f"cp_seq_r3_seed{s}"]["m"], T[f"pen_r3_seed{s}"]["m"]
        return dict(seed=s, group=grp, km=dict(valid=k["feasible_raw"], raw=k["p_opt_raw"], raw_se=k["p_opt_raw_se"], post=k["p_opt_post"], post_se=k["p_opt_post_se"],
                                               n_feasible=k["n_feasible"], n_opt=k["n_opt"], ideal_post=pr[f"cp_seq_r3_seed{s}"]["ideal_post"]),
                    pen=dict(valid=p["feasible_raw"], raw=p["p_opt_raw"], raw_se=p["p_opt_raw_se"], post=p["p_opt_post"], post_se=p["p_opt_post_se"],
                             n_feasible=p["n_feasible"], n_opt=p["n_opt"], ideal_post=pr[f"pen_r3_seed{s}"]["ideal_post"]))

    rows_new, rows_old = [row(s, "új") for s in new], [row(s, "horgony") for s in old]
    z = lambda x: x if x is not None else 0.0
    # ---- H1 / H2
    win_post = [r["km"]["post"] is not None and r["km"]["post"] > z(r["pen"]["post"]) for r in rows_new]
    win_raw = [r["km"]["raw"] > r["pen"]["raw"] for r in rows_new]
    pa = [(cat_probs(T[f"cp_seq_r3_seed{s}"]["m"]), cat_probs(T[f"pen_r3_seed{s}"]["m"])) for s in new]
    diffs = np.zeros((N_BOOT, len(new)))
    for j, ((pk, sk), (pp, sp)) in enumerate(pa):
        dk, dp = rng.multinomial(sk, pk / pk.sum(), N_BOOT), rng.multinomial(sp, pp / pp.sum(), N_BOOT)
        nk, npn = dk[:, 0] + dk[:, 1], dp[:, 0] + dp[:, 1]
        diffs[:, j] = np.where(nk > 0, dk[:, 0] / np.maximum(nk, 1), 0) - np.where(npn > 0, dp[:, 0] / np.maximum(npn, 1), 0)
    md = diffs.mean(axis=1)
    lo, hi = (float(x) for x in np.percentile(md, [2.5, 97.5]))
    mean_diff = float(np.mean([z(r["km"]["post"]) - z(r["pen"]["post"]) for r in rows_new]))
    h1_count, h1_ci = sum(win_post) >= MIN_WIN, lo > 0
    h2 = sum(win_raw) >= MIN_WIN
    kv_new = float(np.mean([r["km"]["valid"] for r in rows_new]))
    kv_old = float(np.mean([r["km"]["valid"] for r in rows_old]))
    h3_new, h3_old = abs(kv_new - V_REF) <= V_TOL, abs(kv_old - V_REF) <= V_TOL
    # ---- horgonyok a 3. futáshoz képest
    r3 = glob.glob(os.path.join(RUN3_DIR, "result_J4_notwirl12__*.json"))
    anch = []
    if r3:
        d3 = json.load(open(r3[0], encoding="utf-8"))
        c3 = {c["name"]: c["metrics"] for c in d3["circuits"]}
        for r in rows_old:
            for cfg, key in (("cp_seq", "km"), ("pen", "pen")):
                m3 = c3.get(f"{cfg}_r3_seed{r['seed']}")
                if m3:
                    now = r[key]
                    anch.append(dict(seed=r["seed"], config=cfg, run3=dict(valid=m3["feasible_raw"], raw=m3["p_opt_raw"], post=m3["p_opt_post"]),
                                     now=dict(valid=now["valid"], raw=now["raw"], post=now["post"])))
    out = dict(run=os.path.basename(run_dir), predictions_sha256=h, sha_matches_given=True, sha_recorded_in_md=in_md,
               prediction_script_unchanged=(sha(os.path.join(HERE, "predict_hw5.py")) == pred["script_sha256"]),
               package_meta_matches=(sha(os.path.join(HW, "package_meta.json")) == pred["package_meta_sha256"]),
               H1=dict(wins_post=int(sum(win_post)), count_ok=bool(h1_count), mean_diff_post=mean_diff, boot_ci95=[lo, hi], ci_ok=bool(h1_ci), passed=bool(h1_count and h1_ci)),
               H2=dict(wins_raw=int(sum(win_raw)), passed=bool(h2)),
               H3=dict(km_valid_new_mean=kv_new, new_ok=bool(h3_new), km_valid_anchor_mean=kv_old, anchors_ok=bool(h3_old), passed=bool(h3_new and h3_old)),
               drift_warning=bool(not h3_old), rows_new=rows_new, rows_anchor=rows_old, anchors_vs_run3=anch,
               pred_rows=[dict(name=n, **{k: v for k, v in r.items() if k.startswith("pred_")}) for n, r in pr.items()])
    with open(os.path.join(run_dir, "eval_hw5.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    se = lambda x, s: f"{pc(x)}% ± {pc(s)}"
    L = ["# Az ötödik futás kiértékelése (új példányok, KM r = 3 és pen r = 3, twirling nélkül)", "",
         f"- **Futás:** `{out['run']}` ({d.get('backend', '?')}; job {d.get('job_id')}).",
         f"- **Jóslatfájl SHA-256:** `{h}` — a megadott/rögzített értékkel egyezik; a md-ben {'szerepel' if in_md else 'NEM szerepel'}; a jóslat-szkript {'változatlan' if out['prediction_script_unchanged'] else 'MEGVÁLTOZOTT'}; "
         f"a csomag-meta {'változatlan' if out['package_meta_matches'] else 'MEGVÁLTOZOTT'}.", ""]
    if out["drift_warning"]:
        L += ["> **DRIFTFIGYELMEZTETÉS:** a horgonyok KM érvényes aránya kívül esik a 37,9% ± 5 százalékponton; H1-H3 ezzel a fenntartással értendő.", ""]
    L += ["## Döntések", "",
          f"- **H1 (elsődleges):** KM > pen utószűrt P(opt)-ban {sum(win_post)}/10 új példányon (kell ≥ {MIN_WIN}: {'megvan' if h1_count else 'NINCS meg'}); "
          f"az átlagkülönbség (KM − pen) {pc(mean_diff)} százalékpont, 95%-os bootstrap-CI [{pc(lo)}; {pc(hi)}] (alsó határ > 0: {'igen' if h1_ci else 'NEM'}). "
          f"→ **{'KM jobb az új példányokon is' if out['H1']['passed'] else 'H1 NEM teljesült: ' + ', '.join(x for x, ok in (('a darabszám-feltétel', h1_count), ('a CI-feltétel', h1_ci)) if not ok) + ' bukott'}**.",
          f"- **H2:** KM nyers P(opt) > pen nyers P(opt) {sum(win_raw)}/10 új példányon (kell ≥ {MIN_WIN}) → **{'teljesült' if h2 else 'NEM teljesült'}**.",
          f"- **H3:** KM érvényes arány: új példányok átlaga {pc(kv_new, 1)}% ({'sávban' if h3_new else 'KÍVÜL'}; sáv {pc(V_REF, 1)}% ± {pc(V_TOL, 1)}), horgonyok átlaga {pc(kv_old, 1)}% "
          f"({'sávban' if h3_old else 'KÍVÜL: driftfigyelmeztetés'}) → **{'teljesült' if out['H3']['passed'] else 'NEM teljesült'}**.", "",
          "## Új példányok: KM r = 3 és pen r = 3", "",
          "| Mag | KM utószűrt (± SE) | pen utószűrt (± SE) | KM−pen | KM nyers (± SE) | pen nyers (± SE) | KM nyers vs 6,25% (z) | KM utószűrt / ideális | pen utószűrt / ideális | KM érvényes | pen érvényes | jósolt utószűrt KM / pen |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows_new + rows_old:
        k, p = r["km"], r["pen"]
        zz = (k["raw"] - BASELINE) / k["raw_se"] if k["raw_se"] else float("nan")
        pk, pp = pr[f"cp_seq_r3_seed{r['seed']}"], pr[f"pen_r3_seed{r['seed']}"]
        L.append(f"| {r['seed']}{'' if r['group'] == 'új' else ' (horgony)'} | {se(k['post'], k['post_se'] or 0)} | {se(p['post'], p['post_se'] or 0) if p['post'] is not None else 'n/a'} | "
                 f"{pc(z(k['post']) - z(p['post']))} | {se(k['raw'], k['raw_se'])} | {se(p['raw'], p['raw_se'])} | {('%+.1f' % zz).replace('.', ',')} | "
                 f"{('%.2f' % (k['post'] / k['ideal_post'])).replace('.', ',') if k['post'] is not None else 'n/a'} | {('%.2f' % (p['post'] / p['ideal_post'])).replace('.', ',') if p['post'] is not None else 'n/a'} | "
                 f"{pc(k['valid'], 1)}% | {pc(p['valid'], 1)}% | {pc(pk['pred_post'])}% / {pc(pp['pred_post'])}% |")
    L += ["", "(A SE binomiális, áramkörönként; a nyers P(opt) SE-je a mintaszámra, az utószűrté az érvényes minták számára vonatkozik.)", "",
          "## Horgonyok a 3. futáshoz (twirling nélkül, ugyanaz a gyűrű és példány) képest", ""]
    if anch:
        L += ["| Mag | Konfig | érvényes: 3. futás → most | nyers P(opt): 3. futás → most | utószűrt: 3. futás → most |", "|---|---|---|---|---|"]
        for x in anch:
            L.append(f"| {x['seed']} | {x['config']} | {pc(x['run3']['valid'], 1)}% → {pc(x['now']['valid'], 1)}% | {pc(x['run3']['raw'])}% → {pc(x['now']['raw'])}% | "
                     f"{pc(x['run3']['post'])}% → {pc(x['now']['post'])}% |")
    else:
        L.append("A 3. futás eredményfájlja nem található.")
    with open(os.path.join(run_dir, "eval_hw5.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
