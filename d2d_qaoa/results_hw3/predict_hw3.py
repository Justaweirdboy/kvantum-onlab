"""Harmadik hardveres futás: a 12 qubites mélység-sorozat TWIRLING NÉLKÜL. Előre rögzített jóslat és kiértékelés.
Csak helyi számolás; a beküldést a hw/run_ibm_hw3.py végzi.

Bemenet: a második futás (results_hw2/hw/runs/submit_20261119_161757) J1_main12 (twirling be, DD ki), J2_A1 (twirling be)
és J2_notwirl (twirling ki) karja.

Jóslat (P1, az érvényes arányra). A twirling elhagyása CZ-nként állandó szorzóval javít:
    érvényes_ki(k) = érvényes_be_1618(k) * exp(delta * N_k) * D(N_k)
  - N_k a konfiguráció CZ-száma.
  - delta = ln(érvényes_notwirl / érvényes_A1) / 393, a második futás KM r = 3 párjából.
  - D(N) = exp(a + b N) a napi drift. Az új futás twirlinges referenciájából (KM r = 3, N = 393 és csak W, N = 40)
    számoljuk, a 16:18-as J1 ugyanezen konfigurációihoz mérve; két pont, két paraméter.
  A kiértékelés a KM öt mélységét (r = 1, 2, 3, 4, 6) számolja. A P1 megbukik, ha az ötből 2 vagy több a 95%-os
  intervallumon kívül van (5 független 95%-os intervallumnál ennek véletlen esélye kb. 2,3%).
Jóslat (P2, az utószűrt P(opt)-ra): a twirling elhagyása az utószűrt P(opt)-ot nem változtatja, vagyis
    utószűrt_ki(k) = utószűrt_be_1618(k).
  Ugyanez a szabály: 2 vagy több kint lévő mélység esetén megbukik.
A büntetőtagos, a csak W, a γ = 0 és a fordított előjelű áramkör értékét kiírjuk, de nem számít bele az ítéletbe.
Az intervallum parametrikus bootstrap: binomiális mintavétel minden bemenetre és az új mérésre. A példányok mindenütt
ugyanazok, ezért a példányok szórása kiesik. A napi drift az a, b szabad paraméterein túl nincs az intervallumban.

    python results_hw3/predict_hw3.py --predict             # predictions_hw3.json/.md, a futás ELŐTT
    python results_hw3/predict_hw3.py --evaluate RUN_DIR    # a futás után
"""
import argparse
import glob
import hashlib
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RUN2 = os.path.join(ROOT, "results_hw2", "hw", "runs", "submit_20261119_161757")
KM_R = (1, 2, 3, 4, 6)
B = 4000
SEED = 20261119
MAX_OUT = 1     # megbukik, ha ennél több mélység van kint


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def load_arm(run_dir, arm):
    f = glob.glob(os.path.join(run_dir, f"result_{arm}__*.json"))
    assert len(f) == 1, (run_dir, arm, f)
    with open(f[0], encoding="utf-8") as fh:
        d = json.load(fh)
    rows = {}
    for c in d["circuits"]:
        if c["kind"] != "qaoa":
            continue
        m = c["metrics"]
        rows.setdefault((c["config"], c["r"]), []).append(dict(seed=c["seed"], cz=c["cz"], S=m["shots"], nv=m["n_feasible"], no=m.get("n_opt", 0)))
    for k in rows:
        rows[k].sort(key=lambda x: x["seed"])
    return d, rows


def draw(lst, rng):
    """Egy bootstrap-húzás: (érvényes arány, utószűrt P(opt)) az 5 példány átlagaként, binomiális újramintázással."""
    v, p = [], []
    for o in lst:
        nv = rng.binomial(o["S"], o["nv"] / o["S"])
        no = rng.binomial(nv, o["no"] / o["nv"]) if o["nv"] > 0 and nv > 0 else 0
        v.append(nv / o["S"])
        p.append(no / nv if nv > 0 else np.nan)
    return float(np.mean(v)), float(np.nanmean(p))


def point(lst):
    return float(np.mean([o["nv"] / o["S"] for o in lst])), float(np.nanmean([o["no"] / o["nv"] if o["nv"] else np.nan for o in lst]))


def model(on, A1r3, offr3, ref, N, N_r3=393.0, N_w=40.0):
    """on: (érvényes, utószűrt) a 16:18-as J1-ben; ref: dict(r3=..., w=...) az új referencia és a 16:18-as J1 aránya
    (None: nincs drift, D = 1)."""
    delta = math.log(offr3 / A1r3) / N_r3
    if ref is None:
        lnD = 0.0
    else:
        b = (math.log(ref["r3"]) - math.log(ref["w"])) / (N_r3 - N_w)
        a = math.log(ref["w"]) - b * N_w
        lnD = a + b * N
    return on[0] * math.exp(delta * N + lnD), on[1], delta


def inputs():
    _, j1 = load_arm(RUN2, "J1_main12")
    _, a1 = load_arm(RUN2, "J2_A1")
    _, nt = load_arm(RUN2, "J2_notwirl")
    return j1, a1, nt


def do_predict():
    j1, a1, nt = inputs()
    A1r3, offr3 = point(a1[("cp_seq", 3)])[0], point(nt[("cp_seq", 3)])[0]
    rows = []
    for k, lst in sorted(j1.items()):
        N = float(np.mean([o["cz"] for o in lst]))
        v, p, delta = model(point(lst), A1r3, offr3, None, N)
        rows.append(dict(config=k[0], r=k[1], cz=N, on_valid=point(lst)[0], on_post=point(lst)[1], pred_valid_nodrift=v, pred_post=p,
                         counted=(k[0] == "cp_seq" and k[1] in KM_R)))
    w_on, w_off = point(a1[("w_only", 0)])[0], point(nt[("w_only", 0)])[0]
    g_on, g_off = point(a1[("gamma0_cp_seq", 1)])[0], point(nt[("gamma0_cp_seq", 1)])[0]
    out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), created_local=time.strftime("%Y-%m-%d %H:%M:%S %z"),
               written_before_run3=True, source_run="results_hw2/hw/runs/submit_20261119_161757",
               script_sha256=sha(os.path.abspath(__file__)), delta_per_cz=delta,
               delta_check=dict(w_only=math.log(w_off / w_on) / 40.0, gamma0_r1=math.log(g_off / g_on) / 76.0),
               rule=dict(P1="valid_off(k) = valid_on_1618(k) * exp(delta*N_k) * D(N_k), D from the run-3 twirled reference (KM r=3, W-only)",
                         P2="post_off(k) = post_on_1618(k)", counted=[["cp_seq", r] for r in KM_R], falsified_if_outside_more_than=MAX_OUT,
                         interval="95%, parametric binomial bootstrap of all inputs and of the new measurement", n_boot=B, seed=SEED),
               rows=rows)
    path = os.path.join(HERE, "predictions_hw3.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    h = sha(path)
    L = ["# Jóslat a harmadik hardveres futásra: mélység-sorozat twirling nélkül", "",
         f"- **Készült:** {out['created_local']} (UTC {out['created_utc']}), a futás **előtt**.",
         f"- **`predictions_hw3.json` SHA-256:** `{h}`",
         f"- **`predict_hw3.py` SHA-256:** `{out['script_sha256']}`",
         "- **Alap:** a második futás (2026-11-19 16:18) twirlinges mélység-sorozata (J1) és a KM r = 3-as twirling-pár (J2_A1, J2_notwirl).", "",
         "## A jóslat", "",
         f"- **P1, érvényes arány:** a twirling elhagyása CZ-nként állandó szorzóval javít. delta = {100 * delta:.4f} %/CZ, a KM r = 3 párból. "
         f"Ellenőrzésként ugyanez a csak W párból {100 * out['delta_check']['w_only']:.4f} %/CZ, a γ = 0 párból {100 * out['delta_check']['gamma0_r1']:.4f} %/CZ.",
         "  A napi driftet az új futás twirlinges referenciája (KM r = 3 és csak W) méri, D(N) = exp(a + bN) alakban.",
         "- **P2, utószűrt P(opt):** a twirling elhagyása nem változtat rajta.",
         f"- **Szabály:** a KM öt mélységét (r = 1, 2, 3, 4, 6) számoljuk. Egy jóslat megbukik, ha ebből {MAX_OUT + 1} vagy több esik a 95%-os intervallumon kívül.",
         "- **Ami nem számít bele:** a büntetőtagos, a csak W, a γ = 0 és a fordított előjelű áramkör (ezeket kiírjuk).", "",
         "## Várt értékek drift nélkül (D = 1)", "",
         "| Konfiguráció | r | CZ | Twirlinggel (16:18) érvényes | Jóslat twirling nélkül, érvényes | Utószűrt P(opt) (16:18 = jóslat) | Számít |",
         "|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['config']} | {r['r']} | {r['cz']:.0f} | {100 * r['on_valid']:.1f}% | {100 * r['pred_valid_nodrift']:.1f}% | "
                 f"{100 * r['pred_post']:.2f}% | {'igen' if r['counted'] else 'nem'} |".replace(".", ","))
    L += ["", "Az intervallumok a kiértékeléskor készülnek, mert a drift-tag az új futás referenciájából jön; a számolás módja itt és a szkriptben rögzítve van.", ""]
    with open(os.path.join(HERE, "predictions_hw3.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print("predictions_hw3.json sha256:", h)
    for r in rows:
        print(f"{r['config']:14s} r={r['r']} N={r['cz']:.0f} on {100 * r['on_valid']:.2f} -> off {100 * r['pred_valid_nodrift']:.2f}  post {100 * r['pred_post']:.2f}")


def do_evaluate(run_dir):
    pred_path = os.path.join(HERE, "predictions_hw3.json")
    with open(pred_path, encoding="utf-8") as f:
        pred = json.load(f)
    md = open(os.path.join(HERE, "predictions_hw3.md"), encoding="utf-8").read()
    h = sha(pred_path)
    integ = dict(predictions_sha256=h, recorded_in_md=(h in md), script_sha256_now=sha(os.path.abspath(__file__)),
                 script_unchanged=(sha(os.path.abspath(__file__)) == pred["script_sha256"]))
    j1, a1, nt = inputs()
    _, off = load_arm(run_dir, "J4_notwirl12")
    _, ref = load_arm(run_dir, "J4_ref12")
    rng = np.random.default_rng(SEED)
    keys = sorted(off.keys())
    sims = {k: [] for k in keys}
    meas = {k: point(off[k]) for k in keys}
    for _ in range(B):
        A1r3, offr3 = draw(a1[("cp_seq", 3)], rng)[0], draw(nt[("cp_seq", 3)], rng)[0]
        on = {k: draw(j1[k], rng) for k in keys}
        rr = {"r3": draw(ref[("cp_seq", 3)], rng)[0] / on[("cp_seq", 3)][0], "w": draw(ref[("w_only", 0)], rng)[0] / on[("w_only", 0)][0]}
        for k in keys:
            N = float(np.mean([o["cz"] for o in off[k]]))
            v, p, _ = model(on[k], A1r3, offr3, rr, N)
            mv, mp = draw(off[k], rng)
            sims[k].append((v - mv, p - mp, v, p))
    A1r3, offr3 = point(a1[("cp_seq", 3)])[0], point(nt[("cp_seq", 3)])[0]
    rr0 = {"r3": point(ref[("cp_seq", 3)])[0] / point(j1[("cp_seq", 3)])[0], "w": point(ref[("w_only", 0)])[0] / point(j1[("w_only", 0)])[0]}
    rows = []
    for k in keys:
        arr = np.array(sims[k])
        N = float(np.mean([o["cz"] for o in off[k]]))
        v0, p0, _ = model(point(j1[k]), A1r3, offr3, rr0, N)
        dv = np.nanpercentile(arr[:, 0], [2.5, 97.5])
        dp = np.nanpercentile(arr[:, 1], [2.5, 97.5])
        # a mért értékhez tartozó jóslati intervallum: jóslat - (különbség intervalluma) középpontosan
        rows.append(dict(config=k[0], r=k[1], cz=N, measured_valid=meas[k][0], pred_valid=v0, valid_inside=bool(dv[0] <= 0 <= dv[1]),
                         valid_diff_ci=[float(dv[0]), float(dv[1])], measured_post=meas[k][1], pred_post=p0,
                         post_inside=bool(dp[0] <= 0 <= dp[1]), post_diff_ci=[float(dp[0]), float(dp[1])],
                         on_1618_valid=point(j1[k])[0], on_1618_post=point(j1[k])[1],
                         raw_off=float(np.mean([o["no"] / o["S"] for o in off[k]])), raw_on_1618=float(np.mean([o["no"] / o["S"] for o in j1[k]])),
                         counted=(k[0] == "cp_seq" and k[1] in KM_R)))
    cnt = [r for r in rows if r["counted"]]
    v_out = [r["r"] for r in cnt if not r["valid_inside"]]
    p_out = [r["r"] for r in cnt if not r["post_inside"]]
    out = dict(run=os.path.basename(run_dir), integrity=integ, drift=rr0,
               P1=dict(outside_depths=v_out, falsified=len(v_out) > MAX_OUT), P2=dict(outside_depths=p_out, falsified=len(p_out) > MAX_OUT),
               rows=rows)
    with open(os.path.join(run_dir, "eval_hw3.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    pc = lambda x, d=1: f"{100 * x:.{d}f}".replace(".", ",")
    L = ["# A harmadik futás kiértékelése (twirling nélküli mélység-sorozat)", "",
         f"- **Futás:** `{out['run']}`.",
         f"- **Jóslatfájl SHA-256:** `{h}`, a md-ben rögzítettel {'egyezik' if integ['recorded_in_md'] else 'NEM egyezik'}; "
         f"a szkript {'változatlan' if integ['script_unchanged'] else 'MEGVÁLTOZOTT'} a jóslat óta.",
         f"- **Drift a twirlinges referencián** (új / 16:18): KM r = 3 {rr0['r3']:.3f}, csak W {rr0['w']:.3f}.".replace(".", ","),
         f"- **P1 (érvényes arány):** kint lévő mélységek: {v_out or 'nincs'} → {'**MEGBUKOTT**' if out['P1']['falsified'] else 'átment'}.",
         f"- **P2 (utószűrt P(opt) változatlan):** kint lévő mélységek: {p_out or 'nincs'} → {'**MEGBUKOTT**' if out['P2']['falsified'] else 'átment'}.", "",
         "| Konfiguráció | r | CZ | Érvényes: twirlinggel 16:18 / mért twirling nélkül / jóslat | P(opt) utószűrve: twirlinggel 16:18 / mért twirling nélkül | P(opt) nyers: twirlinggel 16:18 / twirling nélkül | Számít |",
         "|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['config']} | {r['r']} | {r['cz']:.0f} | {pc(r['on_1618_valid'])}% / {pc(r['measured_valid'])}% / {pc(r['pred_valid'])}%"
                 f"{'' if r['valid_inside'] else ' **KINT**'} | {pc(r['on_1618_post'], 2)}% / {pc(r['measured_post'], 2)}%{'' if r['post_inside'] else ' **KINT**'} | "
                 f"{pc(r['raw_on_1618'], 2)}% / {pc(r['raw_off'], 2)}% | {'igen' if r['counted'] else 'nem'} |")
    with open(os.path.join(run_dir, "eval_hw3.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--predict", action="store_true")
    ap.add_argument("--evaluate", metavar="RUN_DIR")
    a = ap.parse_args()
    if a.predict:
        do_predict()
    elif a.evaluate:
        do_evaluate(a.evaluate if os.path.isabs(a.evaluate) else os.path.join(HERE, a.evaluate))
    else:
        ap.print_help()
        sys.exit(1)
