#!/usr/bin/env python
"""eval8q2.py: a 8q2 kísérlet (populációs próba új példányokon) előre rögzített kiértékelője. Csak a nyers countsból számol, korrekció nélkül.

Bemenet: a futtató --fetch kimenete (runs/fetch_<job>/counts_8q2.json), a circuits_manifest_8q2.json és a predictions_8q2.json.
LEÁLL (nincs kiértékelés), ha: a hash-ek nem egyeznek (predictions_8q2.json vs predictions_8q2.sha256; manifest vs predictions), a counts
'problems' listája nem üres, egy pub kétszer szerepel, hiányzik egy manifest-pub, egy pub lövésszáma eltér a manifesttől, vagy a példányszám
nem a rögzített N.
Dekódolás: onehot12 (4 x 3 bit, érvényes: regiszterenként pontosan egy 1-es), bin8 (4 x 2 bit, 00 = elutasítás, 11 tiltott); a klasszikus bit j =
a kulcs jobbról j. karaktere = a j. logikai qubit. Nyers P(opt) = az opt_clbit_index kulcs aránya.
D1: a c8 nyers P(opt)-jának példányátlaga, egyoldali 95%-os t-határok (df = N - 1, s = minta-szórás), 6,25%-hoz; D2: c8 - a12 párosítva, 0-hoz.
Használat: python eval8q2.py COUNTS.json [--out eredmeny_8q2.json]
"""
import argparse
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
T_CRIT_DF85 = 1.6630                 # t_0,95;85, kézzel rögzítve; a scipy-értékkel ellenőrizve


def valid_of(idx, decoder):
    if decoder == "onehot12":
        return all(((idx >> (3 * k)) & 7) in (1, 2, 4) for k in range(4))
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
    shaf = os.path.join(os.path.dirname(os.path.abspath(pred_path)), "predictions_8q2.sha256")
    want = open(shaf).read().split()[0].lower()
    got = _sha(pred_path)
    if got != want:
        raise SystemExit(f"a predictions_8q2.json SHA-256-ja ({got}) nem egyezik a predictions_8q2.sha256-tal ({want}); nem értékelek ki.")
    rec = json.load(open(pred_path, encoding="utf-8"))["hashes"]
    if _sha(man_path) != rec.get("circuits_manifest_8q2.json"):
        raise SystemExit("a manifest SHA-256-ja nem egyezik a predictions_8q2.json-ban rögzítettel; nem értékelek ki.")
    return got


def t_crit(df):
    try:
        from scipy.stats import t
        v = float(t.ppf(0.95, df))
    except Exception:
        v = None
    if df == 85:
        if v is not None and abs(v - T_CRIT_DF85) > 5e-4:
            raise SystemExit(f"a t-kritikus érték ellenőrzése nem sikerült ({v} vs {T_CRIT_DF85})")
        return T_CRIT_DF85 if v is None else v
    if v is None:
        raise SystemExit("a scipy nem érhető el, és a df nem 85")
    return v


def three_way(x, base, tc):
    n = len(x)
    m = sum(x) / n
    s = math.sqrt(sum((v - m) ** 2 for v in x) / (n - 1))
    se = s / math.sqrt(n)
    lo, hi = m - tc * se, m + tc * se
    verdict = "TELJESÜL" if lo > base else ("MEGBUKIK" if hi < base else "NEM DÖNTHETŐ")
    return dict(mean=m, sd=s, se=se, lo95=lo, hi95=hi, n=n, t_crit=tc, verdict=verdict)


def fill(text, x, lo, hi, unit):
    f = (lambda v: f"{100 * v:.2f}".replace(".", ","))
    return text.replace("X%", f"{f(x)}%").replace("X pont", f"{f(x)} pont").replace("[lo; hi]", f"[{f(lo)}{unit}; {f(hi)}{unit}]")


def evaluate(counts_json, manifest, pred, strict=True):
    if counts_json.get("problems"):
        raise SystemExit(f"a lekérés problémát jelzett: {counts_json['problems']}; nem értékelek ki.")
    by = {}
    for p in counts_json["pubs"]:
        if p["circuit"] in by:
            raise SystemExit(f"azonos nevű pub kétszer a countsban: {p['circuit']}; nem értékelek ki.")
        by[p["circuit"]] = {k: int(v) for k, v in p["counts"].items()}
    for p in manifest["pubs"]:
        if p["circuit"] not in by:
            raise SystemExit(f"hiányzó pub a countsban: {p['circuit']}; nem értékelek ki (részleges job = nincs adat).")
        n = sum(by[p["circuit"]].values())
        if strict and n != int(p["shots"]):
            raise SystemExit(f"a(z) {p['circuit']} lövésszáma {n}, a manifest szerint {p['shots']}; nem értékelek ki.")
    rules = pred["decision_rules"]
    N = int(rules["N"])
    insts = list(manifest["instances"])
    if len(insts) != N or manifest["n_instances"] != N:
        raise SystemExit(f"a példányszám {len(insts)}, a rögzített N = {N}; nem értékelek ki.")
    per = {}
    for c in manifest["circuits"]:
        per[c["name"]] = circuit_metrics(by[c["name"]], c["decoder"], c["opt_clbit_index"])
    c8 = [per[f"c8_r3__i{s}"]["p_opt_raw"] for s in insts]
    a12 = [per[f"a12_r3__i{s}"]["p_opt_raw"] for s in insts]
    tc = t_crit(N - 1)
    base = float(rules["D1"]["baseline"])
    d1 = three_way(c8, base, tc)
    d2 = three_way([x - y for x, y in zip(c8, a12)], 0.0, tc)
    d1["text"], d2["text"] = rules["D1"]["text"], rules["D2"]["text"]
    if d1["verdict"] == "NEM DÖNTHETŐ":
        d1["nem_dontheto_szoveg"] = fill(rules["D1"]["nem_dontheto_ertelmezes"], d1["mean"], d1["lo95"], d1["hi95"], "%")
    if d2["verdict"] == "NEM DÖNTHETŐ":
        d2["nem_dontheto_szoveg"] = fill(rules["D2"]["nem_dontheto_ertelmezes"], d2["mean"], d2["lo95"], d2["hi95"], " pont")
    d2["n_pos"] = sum(1 for x, y in zip(c8, a12) if x > y)
    # leíró
    desc = {}
    for arm in ("c8_r3", "a12_r3"):
        rows = [per[f"{arm}__i{s}"] for s in insts]
        desc[arm] = dict(mean_raw=sum(r["p_opt_raw"] for r in rows) / N, mean_valid=sum(r["valid"] for r in rows) / N,
                         mean_post=sum(r["p_opt_post"] for r in rows) / N, n_above_baseline=sum(r["p_opt_raw"] > base for r in rows))
    bands = pred.get("bands_per_circuit", {})
    inside = {}
    for c in manifest["circuits"]:
        b = bands.get(c["name"])
        if not b:
            continue
        m = per[c["name"]]
        se_v = math.sqrt(m["valid"] * (1 - m["valid"]) / m["shots"])
        for metric, se in (("p_opt_raw", m["se_raw"]), ("valid", se_v)):
            lo, hi = b[metric]
            ok = (lo - 1.96 * se) <= m[metric] <= (hi + 1.96 * se)
            inside.setdefault(f"{c['arm']}|{metric}", [0, 0])
            inside[f"{c['arm']}|{metric}"][0] += int(ok)
            inside[f"{c['arm']}|{metric}"][1] += 1
    desc["band_inside_counts"] = {k: f"{v[0]}/{v[1]}" for k, v in inside.items()}
    an = per.get("anchor_c8_r3__i1013")
    if an:
        desc["anchor_c8_1013"] = dict(raw=an["p_opt_raw"], valid=an["valid"], run10_raw=0.101171875, diff=an["p_opt_raw"] - 0.101171875,
                                      se=math.sqrt(an["se_raw"] ** 2 + 0.101171875 * (1 - 0.101171875) / 15360))
    return dict(D1=d1, D2=d2, descriptive=desc, per_circuit=per)


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("counts")
    ap.add_argument("--out", default=None)
    ap.add_argument("--manifest", default=os.path.join(HERE, "circuits_manifest_8q2.json"))
    ap.add_argument("--pred", default=os.path.join(HERE, "predictions_8q2.json"))
    a = ap.parse_args()
    h = check_hashes(a.manifest, a.pred)
    print(f"hash-ellenőrzés OK: predictions_8q2 {h[:16]}…")
    res = evaluate(json.load(open(a.counts, encoding="utf-8")), json.load(open(a.manifest, encoding="utf-8")),
                   json.load(open(a.pred, encoding="utf-8")))
    for k in ("D1", "D2"):
        d = res[k]
        print(f"{k}: {d['text']}\n    átlag {100*d['mean']:.2f}, szórás {100*d['sd']:.2f}, N = {d['n']}, t = {d['t_crit']:.4f}; "
              f"egyoldali 95%-os határok [{100*d['lo95']:.2f}; {100*d['hi95']:.2f}] -> {d['verdict']}")
        if "nem_dontheto_szoveg" in d:
            print("    " + d["nem_dontheto_szoveg"])
    print("leíró:", json.dumps(res["descriptive"], ensure_ascii=False, default=float))
    if a.out:
        json.dump(res, open(a.out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        print("mentve:", a.out)


if __name__ == "__main__":
    main()
