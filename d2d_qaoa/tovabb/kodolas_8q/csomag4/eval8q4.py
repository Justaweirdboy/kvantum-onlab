#!/usr/bin/env python
"""eval8q4.py: a 8q4 kísérlet (a b8 mélységskálája a c8_r3 ellen) előre rögzített kiértékelője. Csak a nyers countsból számol, korrekció nélkül.

Bemenet: a futtató --fetch kimenete (runs/fetch_<job>/counts_8q4.json), a circuits_manifest_8q4.json és a predictions_8q4.json.
LEÁLL (nincs kiértékelés), ha: a hash-ek nem egyeznek; a counts 'problems' kulcsa hiányzik vagy nem üres; egy pub kétszer szerepel; ismeretlen pub
van; hiányzik egy manifest-pub; egy pub lövésszáma eltér a manifesttől; a példányszám nem a rögzített N.
Dekódolás (minden karon bin8): 4 x 2 bit (2k = ch0, 2k+1 = ch1), 00 = elutasítás, 11 tiltott; a klasszikus bit j = a kulcs jobbról j. karaktere.
Döntés: Δ_r = c8_r3 − b8_r (r = 6, 8, 10) példányonként; három kétoldali párosított t-próba (df = N − 1), Holm-korrekció, családi α = 5%.
Használat: python eval8q4.py COUNTS.json [--out eredmeny_8q4.json]
"""
import argparse
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BASELINE = 0.0625


def valid_of(idx, decoder):
    if decoder == "bin8":
        return all(((idx >> (2 * k)) & 3) != 3 for k in range(4))
    raise ValueError(decoder)


def circuit_metrics(counts, decoder, opt_idx):
    n = sum(counts.values())
    nv = no = 0
    for key, c in counts.items():
        idx = int(key.replace(" ", ""), 2)
        if valid_of(idx, decoder):
            nv += c
        if idx == opt_idx:
            no += c
    return dict(shots=n, valid=nv / n, p_opt_raw=no / n, p_opt_post=(no / nv if nv else float("nan")))


def _sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def check_hashes(man_path, pred_path):
    shaf = os.path.join(os.path.dirname(os.path.abspath(pred_path)), "predictions_8q4.sha256")
    want = open(shaf).read().split()[0].lower()
    got = _sha(pred_path)
    if got != want:
        raise SystemExit(f"a predictions_8q4.json SHA-256-ja ({got}) nem egyezik a predictions_8q4.sha256-tal ({want}); nem értékelek ki.")
    rec = json.load(open(pred_path, encoding="utf-8"))["hashes"]
    if _sha(man_path) != rec.get("circuits_manifest_8q4.json"):
        raise SystemExit("a manifest SHA-256-ja nem egyezik a predictions_8q4.json-ban rögzítettel; nem értékelek ki.")
    return got


def t_sf_two_sided(t, df):
    from scipy.stats import t as tdist
    return float(2 * tdist.sf(abs(t), df))


def t975(df):
    from scipy.stats import t as tdist
    return float(tdist.ppf(0.975, df))


def holm(pvals, alpha):
    """Holm–Bonferroni: a p-értékek növekvő sorrendjében a k-adikat (k = 0, 1, 2) α/(m − k)-val vetjük össze; az első el nem utasításnál megáll.
    Vissza: {kulcs: (elutasítva?, korrigált p)}."""
    keys = sorted(pvals, key=lambda k: pvals[k])
    m = len(keys)
    out, stop, prev = {}, False, 0.0
    for i, k in enumerate(keys):
        adj = min(1.0, max(prev, (m - i) * pvals[k]))
        prev = adj
        rej = (not stop) and pvals[k] <= alpha / (m - i)
        if not rej:
            stop = True
        out[k] = (rej, adj)
    return out


def fmt(v, unit=" pont"):
    return f"{100 * v:.2f}".replace(".", ",") + unit


def evaluate(counts_json, manifest, pred):
    if "problems" not in counts_json:
        raise SystemExit("a counts fájlból hiányzik a 'problems' kulcs; nem értékelek ki.")
    if counts_json["problems"]:
        raise SystemExit(f"a lekérés problémát jelzett: {counts_json['problems']}; nem értékelek ki.")
    known = {p["circuit"]: int(p["shots"]) for p in manifest["pubs"]}
    by = {}
    for p in counts_json["pubs"]:
        if p["circuit"] in by:
            raise SystemExit(f"azonos nevű pub kétszer a countsban: {p['circuit']}; nem értékelek ki.")
        if p["circuit"] not in known:
            raise SystemExit(f"ismeretlen pub a countsban (nincs a manifestben): {p['circuit']}; nem értékelek ki.")
        by[p["circuit"]] = {k: int(v) for k, v in p["counts"].items()}
    for nm, sh in known.items():
        if nm not in by:
            raise SystemExit(f"hiányzó pub a countsban: {nm}; nem értékelek ki (részleges job = nincs adat).")
        if sum(by[nm].values()) != sh:
            raise SystemExit(f"a(z) {nm} lövésszáma {sum(by[nm].values())}, a manifest szerint {sh}; nem értékelek ki.")
    rules = pred["decision_rules"]
    N = int(rules["N"])
    insts = list(manifest["instances"])
    if len(insts) != N or manifest["n_instances"] != N:
        raise SystemExit(f"a példányszám {len(insts)}, a rögzített N = {N}; nem értékelek ki.")
    alpha = float(rules["alpha_family"])
    per = {c["name"]: circuit_metrics(by[c["name"]], c["decoder"], c["opt_clbit_index"]) for c in manifest["circuits"]}
    c8 = [per[f"c8_r3__i{s}"]["p_opt_raw"] for s in insts]
    tests, pvals = {}, {}
    tc = t975(N - 1)
    for h in rules["hypotheses"]:
        b = [per[f"{h}__i{s}"]["p_opt_raw"] for s in insts]
        d = [x - y for x, y in zip(c8, b)]
        m = sum(d) / N
        s = math.sqrt(sum((v - m) ** 2 for v in d) / (N - 1))
        se = s / math.sqrt(N)
        t = m / se if se > 0 else (math.inf if m > 0 else (-math.inf if m < 0 else 0.0))
        p = t_sf_two_sided(t, N - 1) if math.isfinite(t) else (0.0 if m != 0 else 1.0)
        tests[h] = dict(mean=m, sd=s, se=se, t=t, p=p, ci95=[m - tc * se, m + tc * se], n_pos=sum(1 for v in d if v > 0))
        pvals[h] = p
    hb = holm(pvals, alpha)
    sfx = {"6": ("6-on", "6-nál"), "8": ("8-on", "8-nál"), "10": ("10-en", "10-nél")}       # magyar ragozás
    for h in tests:
        rej, adj = hb[h]
        r = h.split("_r")[1]
        on, nal = sfx.get(r, (f"{r}-en", f"{r}-nél"))
        tests[h]["holm_rejected"], tests[h]["p_holm"] = rej, adj
        if rej and tests[h]["mean"] > 0:
            tests[h]["verdict"] = f"a KM jobb r = {on}"
        elif rej and tests[h]["mean"] < 0:
            tests[h]["verdict"] = f"a b8 r = {on} jobb"
        else:
            tests[h]["verdict"] = f"r = {nal} nincs kimutatható különbség"
            tests[h]["szoveg"] = rules["not_sig_text"].replace("{r}", r).replace("X pont", fmt(tests[h]["mean"])).replace(
                "P)", f"{adj:.3f})".replace(".", ","))
    overall = rules["all_km_text"] if all(tests[h]["holm_rejected"] and tests[h]["mean"] > 0 for h in tests) else None
    desc = {}
    summ = pred.get("summary", {})
    for arm in manifest["arms_list"]:
        rows = [per[f"{arm}__i{s}"] for s in insts]
        mr = sum(x["p_opt_raw"] for x in rows) / N
        desc[arm] = dict(mean_raw=mr, mean_valid=sum(x["valid"] for x in rows) / N, mean_post=sum(x["p_opt_post"] for x in rows) / N,
                         n_above_baseline=sum(x["p_opt_raw"] > BASELINE for x in rows),
                         hw_over_m1=(mr / summ[arm]["mean_raw"]) if arm in summ and summ[arm].get("mean_raw") else None)
    prof = {h: desc[h]["mean_raw"] for h in rules["hypotheses"]}
    desc["b8_depth_profile"] = dict(values=prof, argmax=max(prof, key=prof.get))
    ref = pred.get("reference_8q3")
    if ref:
        desc["b8_r6_vs_8q3"] = dict(now=desc.get("b8_r6", {}).get("mean_raw"), q3=ref["b8_r6_mean_raw"], note=ref["note"])
    an = per.get("anchor_c8_r3__i1013")
    if an:
        desc["anchor_c8_1013"] = dict(raw=an["p_opt_raw"], valid=an["valid"], earlier=[0.101171875, 0.1025390625, 0.11328125])
    return dict(tests=tests, overall=overall, no_repeat=rules["no_repeat"], descriptive=desc, per_circuit=per)


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("counts")
    ap.add_argument("--out", default=None)
    ap.add_argument("--manifest", default=os.path.join(HERE, "circuits_manifest_8q4.json"))
    ap.add_argument("--pred", default=os.path.join(HERE, "predictions_8q4.json"))
    a = ap.parse_args()
    h = check_hashes(a.manifest, a.pred)
    print(f"hash-ellenőrzés OK: predictions_8q4 {h[:16]}…")
    res = evaluate(json.load(open(a.counts, encoding="utf-8")), json.load(open(a.manifest, encoding="utf-8")),
                   json.load(open(a.pred, encoding="utf-8")))
    for k, t in res["tests"].items():
        print(f"Δ = c8_r3 − {k}: {fmt(t['mean'])}, szórás {fmt(t['sd'])}, 95% [{fmt(t['ci95'][0])}; {fmt(t['ci95'][1])}], p = {t['p']:.4g}, "
              f"Holm-p = {t['p_holm']:.4g} -> {t['verdict']} ({t['n_pos']} példányon Δ > 0)")
        if "szoveg" in t:
            print("    " + t["szoveg"])
    if res["overall"]:
        print("Ítélet:", res["overall"])
    print(res["no_repeat"])
    print("leíró:", json.dumps(res["descriptive"], ensure_ascii=False, default=float))
    if a.out:
        json.dump(res, open(a.out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        print("mentve:", a.out)


if __name__ == "__main__":
    main()
