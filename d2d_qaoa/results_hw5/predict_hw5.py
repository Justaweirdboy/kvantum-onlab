"""Ötödik hardveres futás (results_hw5/hw/, J6_newinst12: twirling KI, DD ki): ELŐRE RÖGZÍTETT jóslatok és döntési szabályok.
Csak helyi számolás; a beküldést a hw/run_ibm_hw5.py végzi, ez a szkript soha nem nyúl az IBM-fiókhoz.

A kérdés: a KM (kényszer-megőrző, cp_seq) r = 3 utószűrt P(opt)-ja nagyobb-e a büntetőtagos (pen) r = 3-énál ÚJ példányokon is
(a 3. futás 5 régi példányán így volt). A hardveres jóslat NYERS, ARÁNYOSÍTÁSON alapuló becslés a 3. futás (twirling ki) átlagaiból;
a döntési szabályok (H1-H3) nem a jóslatra, hanem a mért adatra vonatkoznak, és az eval_hw5.py változtatás nélkül ezeket számolja.

    python results_hw5/predict_hw5.py      # predictions_hw5.json / .md / .sha256, a futás ELŐTT
"""
import hashlib
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HW = os.path.join(HERE, "hw")
# 3. futás, J4_notwirl12 (twirling ki), a 5 régi példány átlaga (results_hw3/hw/runs/submit_20261119_163012/analysis.json)
RUN3 = dict(cp_seq=dict(valid=0.37880859375, raw=0.04833984375, post=0.12743410178024503),
            pen=dict(valid=0.31376953125, raw=0.00546875, post=0.017500086506902605))
V_REF, V_TOL = 0.379, 0.05      # H3
BASELINE = 0.0625                # triviális nyers P(opt)
MIN_WIN = 8
N_BOOT, BOOT_SEED = 10000, 20261124


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def pc(x, d=2):
    return ("%.*f" % (d, 100 * x)).replace(".", ",")


def main():
    with open(os.path.join(HW, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    C = meta["circuits"]
    roles = meta["hw5"]["roles"]
    old_seeds, new_seeds = roles["old_seeds"], roles["new_seeds"]
    ideal_post = lambda n: C[n]["ideal"]["p_opt_given_feasible"]
    ratio = {}
    for cfg in ("cp_seq", "pen"):
        base = float(np.mean([ideal_post(f"{cfg}_r3_seed{s}") for s in old_seeds]))
        ratio[cfg] = dict(ideal_post_old_mean=base, run3_post=RUN3[cfg]["post"], ratio=RUN3[cfg]["post"] / base)
    rows = []
    for grp, seeds in (("anchor", old_seeds), ("new", new_seeds)):
        for s in seeds:
            for cfg in ("cp_seq", "pen"):
                n = f"{cfg}_r3_seed{s}"
                idl = C[n]["ideal"]
                v = RUN3[cfg]["valid"]
                post = idl["p_opt_given_feasible"] * ratio[cfg]["ratio"]
                rows.append(dict(name=n, group=grp, seed=s, config=cfg, cz_fake=C[n]["fake"]["cz"], ideal_p_opt=idl["p_opt"], ideal_feasible=idl["feasible"],
                                 ideal_post=idl["p_opt_given_feasible"], pred_valid=v, pred_post=post, pred_raw=v * post))
    pred = {(r["seed"], r["config"]): r for r in rows}
    out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), created_local=time.strftime("%Y-%m-%d %H:%M:%S %z"),
               written_before_run5=True, script_sha256=sha(os.path.abspath(__file__)), package_meta_sha256=sha(os.path.join(HW, "package_meta.json")),
               runner_sha256=sha(os.path.join(HW, "run_ibm_hw5.py")), run3_reference=RUN3, scaling=ratio,
               rules=dict(H1=dict(min_wins=MIN_WIN, n_boot=N_BOOT, boot_seed=BOOT_SEED, ci="95% percentile, shots resampled within each circuit (multinomial)"),
                          H2=dict(min_wins=MIN_WIN), H3=dict(valid_ref=V_REF, tol=V_TOL), baseline_raw=BASELINE),
               new_seeds=new_seeds, old_seeds=old_seeds, rows=rows)
    path = os.path.join(HERE, "predictions_hw5.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    h = sha(path)
    L = ["# Jóslat és döntési szabályok az ötödik hardveres futásra (új példányok, KM r = 3 és büntetőtagos r = 3)", "",
         f"- **Készült:** {out['created_local']} (UTC {out['created_utc']}), a futás **előtt**. Semmi nem lett beküldve.",
         f"- **`predictions_hw5.json` SHA-256:** `{h}`",
         f"- **`predict_hw5.py` SHA-256:** `{out['script_sha256']}`",
         f"- **`hw/package_meta.json` SHA-256:** `{out['package_meta_sha256']}`; **`hw/run_ibm_hw5.py`:** `{out['runner_sha256']}` (bájtra azonos a `results_hw2/hw/run_ibm_hw2.py`-val).",
         "- A fájl időbélyege önmagában nem bizonyíték; a fenti hash-t a beküldés előtt érdemes commitolni vagy elküldeni valakinek.",
         "- Kiértékelés a futás után: `python results_hw5/eval_hw5.py RUN_DIR [--pred-sha HASH]` (a hash-t ellenőrzi).", "",
         "## A futás", "",
         "- **Egy job** (J6_newinst12): 37 áramkör × 2048 minta, 12 qubit, a rögzített gyűrű, **twirling ki, DD ki**.",
         f"- **Horgonyok:** a 2. futás csomagjának KM r = 3 és pen r = 3 áramkörei az 5 régi példányon ({', '.join(map(str, old_seeds))}), 2 csak-W, 5 SPAM.",
         f"- **Új példányok:** a results_v3 példányfájl következő 10 (4,2)-es teszt-példánya, magok: {', '.join(map(str, new_seeds))}; KM r = 3 és pen r = 3 ugyanazzal a rögzített rámpával és lambda-szabállyal.",
         f"- **Becsült elszámolt idő:** {meta['qpu_time_estimate']['total_billed_est_s']:.1f} s (keret {meta['qpu_time_estimate']['budget_s']:.0f} s).", "",
         "## Döntési szabályok (pontosan ezek)", "",
         f"- **H1 (elsődleges).** A 10 ÚJ példányon a KM r = 3 utószűrt P(opt)-ja nagyobb a pen r = 3 utószűrt P(opt)-jánál **legalább {MIN_WIN} példányon a 10-ből**, ÉS a páronkénti átlagkülönbség "
         f"(KM − pen, utószűrt) 95%-os bootstrap-konfidenciaintervallumának alsó határa > 0 (újramintázás: áramkörönként a minták, multinomiális húzás az áramkör saját számlálásaiból, {N_BOOT} újramintázás, rögzített mag {BOOT_SEED}; "
         "percentilis-intervallum). Mindkettő teljesül → „KM jobb az új példányokon is”; különben jelentjük, melyik rész bukott.",
         f"- **H2.** A KM r = 3 nyers P(opt)-ja nagyobb a pen r = 3 nyers P(opt)-jánál legalább {MIN_WIN} példányon a 10 újból.",
         f"- **H3 (a zajszint általánosul).** A KM r = 3 érvényes aránya az új 10 példányon átlagosan {pc(V_REF, 1)}% ± {pc(V_TOL, 1)} százalékpont belül van; és a drift-ellenőrzés: "
         f"a KM r = 3 érvényes aránya az 5 horgony-példányon átlagosan szintén {pc(V_REF, 1)}% ± {pc(V_TOL, 1)} százalékpont. Ha a horgonyok megbuknak, H1-H3 driftfigyelmeztetéssel együtt kerül jelentésre.",
         "- **Döntés nélkül jelentjük:** a KM nyers P(opt) a 6,25%-os triviális alaphoz képest példányonként; az utószűrt / ideális arány; a horgonyok a 3. futáshoz képest példányonként.", "",
         "## A hardveres jóslat (NYERS ARÁNYOSÍTÁS, nem modell)", "",
         "A 3. futás (twirling ki) 5 régi példányra átlagolt értékeiből: az érvényes arány minden KM áramkörre ugyanaz (37,88%), minden pen áramkörre ugyanaz (31,38%). "
         "Az utószűrt P(opt) = az ideális utószűrt P(opt) × (a 3. futás átlagos utószűrt P(opt)-ja / az 5 régi példány átlagos ideális utószűrt P(opt)-ja), külön a KM-re és a pen-re. "
         "A nyers P(opt) = jósolt érvényes × jósolt utószűrt. **Ezek durva skálázások**: nem veszik figyelembe a példányfüggő zajt, a pen érvényes arányának példányfüggését, a driftet. A döntési szabályok nem rájuk épülnek.", "",
         "| | KM r = 3 | pen r = 3 |", "|---|---|---|",
         f"| 3. futás utószűrt P(opt) (átlag) | {pc(RUN3['cp_seq']['post'])}% | {pc(RUN3['pen']['post'])}% |",
         f"| a 5 régi példány átlagos ideális utószűrt P(opt)-ja | {pc(ratio['cp_seq']['ideal_post_old_mean'])}% | {pc(ratio['pen']['ideal_post_old_mean'])}% |",
         f"| skálázási arány | {ratio['cp_seq']['ratio']:.3f} | {ratio['pen']['ratio']:.3f} |".replace(".", ","), "",
         "| Példány | Csoport | CZ (KM / pen) | Ideális P(opt) KM / pen | Ideális érvényes pen | Ideális utószűrt KM / pen | Jósolt utószűrt KM / pen | Jósolt nyers KM / pen |",
         "|---|---|---|---|---|---|---|---|"]
    for grp, seeds in (("horgony", old_seeds), ("új", new_seeds)):
        for s in seeds:
            k, p = pred[(s, "cp_seq")], pred[(s, "pen")]
            L.append(f"| {s} | {grp} | {k['cz_fake']} / {p['cz_fake']} | {pc(k['ideal_p_opt'])}% / {pc(p['ideal_p_opt'])}% | {pc(p['ideal_feasible'], 1)}% | "
                     f"{pc(k['ideal_post'])}% / {pc(p['ideal_post'])}% | {pc(k['pred_post'])}% / {pc(p['pred_post'])}% | {pc(k['pred_raw'])}% / {pc(p['pred_raw'])}% |")
    km_new = [pred[(s, 'cp_seq')]['pred_post'] for s in new_seeds]
    pe_new = [pred[(s, 'pen')]['pred_post'] for s in new_seeds]
    L += ["", f"A jóslat szerint az új példányokon a KM utószűrt P(opt) átlaga {pc(np.mean(km_new))}%, a pen-é {pc(np.mean(pe_new))}% "
              f"(KM > pen {sum(a > b for a, b in zip(km_new, pe_new))} példányon a 10-ből).", ""]
    with open(os.path.join(HERE, "predictions_hw5.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    with open(os.path.join(HERE, "predictions_hw5.sha256"), "w", encoding="utf-8") as f:
        f.write(h + "  predictions_hw5.json\n")
    print("predictions_hw5.json sha256:", h)
    for r in rows:
        print(f"{r['name']:22s} {r['group']:6s} ideal post {100 * r['ideal_post']:6.2f}  pred valid {100 * r['pred_valid']:.2f} post {100 * r['pred_post']:6.2f} raw {100 * r['pred_raw']:5.2f}")


if __name__ == "__main__":
    main()
