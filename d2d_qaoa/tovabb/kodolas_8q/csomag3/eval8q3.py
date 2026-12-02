#!/usr/bin/env python
"""eval8q3.py: a 8q3 kísérlet (KM kontra büntetőtagos ugyanabban a 8 qubites bináris kódban) előre rögzített kiértékelője.
Csak a nyers countsból számol, korrekció nélkül.

Bemenet: a futtató --fetch kimenete (runs/fetch_<job>/counts_8q3.json), a circuits_manifest_8q3.json és a predictions_8q3.json.
LEÁLL (nincs kiértékelés), ha: a hash-ek nem egyeznek; a counts 'problems' kulcsa hiányzik vagy nem üres; egy pub kétszer szerepel; ismeretlen
(a manifestben nem szereplő) pub van; hiányzik egy manifest-pub; egy pub lövésszáma eltér a manifesttől; a példányszám nem a rögzített N.
Dekódolás (mindkét karon bin8): 4 x 2 bit (2k = ch0, 2k+1 = ch1), 00 = elutasítás, 11 tiltott; a klasszikus bit j = a kulcs jobbról j. karaktere.
D1a: Δ = c8 − b8 példányonként, kétoldali 95%-os t-intervallum (df = N − 1); D1b: TOST, 90%-os t-intervallum a ±δ sávon belül.
Használat: python eval8q3.py COUNTS.json [--out eredmeny_8q3.json]
"""
import argparse
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
T975_DF85, T95_DF85 = 1.9883, 1.6630          # kézzel rögzítve; a scipy-értékkel ellenőrizve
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
    return dict(shots=n, valid=nv / n, p_opt_raw=no / n, p_opt_post=(no / nv if nv else float("nan")),
                se_raw=math.sqrt((no / n) * (1 - no / n) / n))


def _sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def check_hashes(man_path, pred_path):
    shaf = os.path.join(os.path.dirname(os.path.abspath(pred_path)), "predictions_8q3.sha256")
    want = open(shaf).read().split()[0].lower()
    got = _sha(pred_path)
    if got != want:
        raise SystemExit(f"a predictions_8q3.json SHA-256-ja ({got}) nem egyezik a predictions_8q3.sha256-tal ({want}); nem értékelek ki.")
    rec = json.load(open(pred_path, encoding="utf-8"))["hashes"]
    if _sha(man_path) != rec.get("circuits_manifest_8q3.json"):
        raise SystemExit("a manifest SHA-256-ja nem egyezik a predictions_8q3.json-ban rögzítettel; nem értékelek ki.")
    return got


def t_crits(df):
    try:
        from scipy.stats import t
        a, b = float(t.ppf(0.975, df)), float(t.ppf(0.95, df))
    except Exception:
        a = b = None
    if df == 85:
        if a is not None and (abs(a - T975_DF85) > 5e-4 or abs(b - T95_DF85) > 5e-4):
            raise SystemExit(f"a t-kritikus értékek ellenőrzése nem sikerült ({a}, {b})")
        return (T975_DF85, T95_DF85) if a is None else (a, b)
    if a is None:
        raise SystemExit("a scipy nem érhető el, és a df nem 85")
    return a, b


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
    bname = manifest["b8_arm"]
    per = {c["name"]: circuit_metrics(by[c["name"]], c["decoder"], c["opt_clbit_index"]) for c in manifest["circuits"]}
    c8 = [per[f"c8_r3__i{s}"]["p_opt_raw"] for s in insts]
    b8 = [per[f"{bname}__i{s}"]["p_opt_raw"] for s in insts]
    d = [x - y for x, y in zip(c8, b8)]
    t975, t95 = t_crits(N - 1)
    m = sum(d) / N
    s = math.sqrt(sum((v - m) ** 2 for v in d) / (N - 1))
    se = s / math.sqrt(N)
    lo95, hi95 = m - t975 * se, m + t975 * se
    lo90, hi90 = m - t95 * se, m + t95 * se
    dlt = float(rules["D1b"]["delta"])
    v1a = "a KM jobb" if lo95 > 0 else ("a büntetőtagos jobb" if hi95 < 0 else "nincs kimutatható különbség")
    v1b = "ekvivalens ±1,0 ponton belül" if (lo90 > -dlt and hi90 < dlt) else "az ekvivalencia nem mutatható ki"
    reading = rules["reading"][f"{v1a}|{v1b}"]
    D1a = dict(mean=m, sd=s, se=se, lo95=lo95, hi95=hi95, t=t975, verdict=v1a, n_pos=sum(1 for v in d if v > 0), N=N)
    D1b = dict(lo90=lo90, hi90=hi90, t=t95, delta=dlt, verdict=v1b)
    if v1a == "nincs kimutatható különbség":
        D1a["szoveg"] = rules["D1a"]["nem_kimutathato"].replace("X pont", fmt(m)).replace("[lo; hi]", f"[{fmt(lo95)}; {fmt(hi95)}]")
    if v1b == "az ekvivalencia nem mutatható ki":
        D1b["szoveg"] = rules["D1b"]["nem_kimutathato"].replace("[lo; hi]", f"[{fmt(lo90)}; {fmt(hi90)}]")
    summ = pred.get("summary", {})
    desc = {}
    for arm, pref in (("c8_r3", "c8_r3"), (bname, bname)):
        rows = [per[f"{pref}__i{x}"] for x in insts]
        mr = sum(r["p_opt_raw"] for r in rows) / N
        desc[arm] = dict(mean_raw=mr, mean_valid=sum(r["valid"] for r in rows) / N, mean_post=sum(r["p_opt_post"] for r in rows) / N,
                         n_above_baseline=sum(r["p_opt_raw"] > BASELINE for r in rows),
                         hw_over_m1=(mr / summ[arm]["mean_raw"]) if arm in summ and summ[arm].get("mean_raw") else None)
    an = per.get("anchor_c8_r3__i1013")
    if an:
        desc["anchor_c8_1013"] = dict(raw=an["p_opt_raw"], valid=an["valid"], run10=0.101171875, run11=0.1025390625)
    return dict(D1a=D1a, D1b=D1b, reading=reading, no_repeat=rules["no_repeat"], descriptive=desc, per_circuit=per)


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("counts")
    ap.add_argument("--out", default=None)
    ap.add_argument("--manifest", default=os.path.join(HERE, "circuits_manifest_8q3.json"))
    ap.add_argument("--pred", default=os.path.join(HERE, "predictions_8q3.json"))
    a = ap.parse_args()
    h = check_hashes(a.manifest, a.pred)
    print(f"hash-ellenőrzés OK: predictions_8q3 {h[:16]}…")
    res = evaluate(json.load(open(a.counts, encoding="utf-8")), json.load(open(a.manifest, encoding="utf-8")),
                   json.load(open(a.pred, encoding="utf-8")))
    d1a, d1b = res["D1a"], res["D1b"]
    print(f"D1a: Δ = c8 − b8 átlag {fmt(d1a['mean'])}, szórás {fmt(d1a['sd'])}, N = {d1a['N']}, kétoldali 95% [{fmt(d1a['lo95'])}; "
          f"{fmt(d1a['hi95'])}] -> {d1a['verdict']} ({d1a['n_pos']}/{d1a['N']} példányon Δ > 0)")
    if "szoveg" in d1a:
        print("    " + d1a["szoveg"])
    print(f"D1b: 90% [{fmt(d1b['lo90'])}; {fmt(d1b['hi90'])}], sáv ±{fmt(d1b['delta'])} -> {d1b['verdict']}")
    if "szoveg" in d1b:
        print("    " + d1b["szoveg"])
    print("Együtt:", res["reading"])
    print(res["no_repeat"])
    print("leíró:", json.dumps(res["descriptive"], ensure_ascii=False, default=float))
    if a.out:
        json.dump(res, open(a.out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        print("mentve:", a.out)


if __name__ == "__main__":
    main()
