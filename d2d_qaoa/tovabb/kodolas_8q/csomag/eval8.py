#!/usr/bin/env python
"""eval8.py: a 8 qubites kódolási kísérlet (kodolas_8q) előre rögzített kiértékelője. Csak a nyers countsból számol, korrekció nélkül.

Bemenet: a futtató --fetch kimenete (counts_8q.json: {"pubs": [{"circuit", "shots", "counts"}]}), a circuits_manifest.json és a
predictions.json (döntési szabályok, jóslatok). Kimenet: eredmeny.json + stdout.

Dekódolás (a manifest 'decoder' mezője; a klasszikus bit j = a kulcs jobbról j. karaktere = a j. logikai qubit):
  onehot12 : 4 regiszter x 3 bit (3k, 3k+1, 3k+2 = ch0, ch1, elutasítás); érvényes, ha minden regiszterben pontosan egy 1-es.
  bin8     : 4 regiszter x 2 bit (2k = ch0, 2k+1 = ch1); 00 = elutasítás, 11 tiltott; érvényes, ha egyik regiszter sem 11.
  dw8      : domain-wall, 4 regiszter x 2 bit (d0 = 2k = [v>=1], d1 = 2k+1 = [v>=2]): ch0 = 00, ch1 = (d0=1, d1=0), elutasítás = 11;
             tiltott (d0=0, d1=1); érvényes, ha egyik regiszter sem tiltott.
P(opt) nyers = a manifest 'opt_clbit_index' kulcsának aránya az összes lövésben; utószűrt = nyers / érvényes arány.
v2 (a független review után): azonos nevű pubok -> hiba (nincs csendes összevonás); kiértékelés előtt hash-ellenőrzés (predictions.json vs
predictions.sha256, manifest vs predictions.json); a D3 sávdefiníciója a terv_v2.md szövegével azonos. A számolás logikája változatlan.

Használat: python eval8.py COUNTS.json [--out eredmeny.json]
"""
import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
Z95 = 1.6448536269514722          # egyoldali 95%


def valid_of(idx, decoder):
    if decoder == "onehot12":
        return all(((idx >> (3 * k)) & 7) in (1, 2, 4) for k in range(4))
    if decoder == "bin8":
        return all(((idx >> (2 * k)) & 3) != 3 for k in range(4))
    if decoder == "dw8":
        return all(((idx >> (2 * k)) & 3) != 2 for k in range(4))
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
    raw, val = no / n, nv / n
    return dict(shots=n, valid=val, p_opt_raw=raw, p_opt_post=(no / nv if nv else float("nan")),
                var_raw=raw * (1 - raw) / n, var_valid=val * (1 - val) / n)


def evaluate(counts_json, manifest, pred):
    by_name = {}
    for p in counts_json["pubs"]:
        if p["circuit"] in by_name:          # v2: azonos nevű pubok csendes összevonása helyett hiba
            raise SystemExit(f"azonos nevű pub kétszer a countsban: {p['circuit']}; nem értékelek ki.")
        by_name[p["circuit"]] = {k: int(v) for k, v in p["counts"].items()}
    per = {}
    for c in manifest["circuits"]:
        if c["name"] not in by_name:
            raise SystemExit(f"hiányzó áramkör a countsban: {c['name']}")
        m = circuit_metrics(by_name[c["name"]], c["decoder"], c["opt_clbit_index"])
        per[(c["arm"], c["instance"])] = m
    arms = sorted({a for a, _ in per})
    insts = sorted({i for _, i in per})
    arm = {}
    for a in arms:
        rows = [per[(a, i)] for i in insts]
        k = len(rows)
        arm[a] = dict(valid=sum(r["valid"] for r in rows) / k, p_opt_raw=sum(r["p_opt_raw"] for r in rows) / k,
                      p_opt_post=sum(r["p_opt_post"] for r in rows) / k,
                      se_raw=math.sqrt(sum(r["var_raw"] for r in rows)) / k, se_valid=math.sqrt(sum(r["var_valid"] for r in rows)) / k,
                      per_instance={str(i): {kk: per[(a, i)][kk] for kk in ("shots", "valid", "p_opt_raw", "p_opt_post")} for i in insts})
    dec = []
    rules = pred["decision_rules"]
    # D1: a jelölt kar nyers P(opt)-ja a triviális alapvonalhoz képest
    r1 = rules["D1"]
    a1 = arm[r1["arm"]]
    lo, hi = a1["p_opt_raw"] - Z95 * a1["se_raw"], a1["p_opt_raw"] + Z95 * a1["se_raw"]
    v1 = "TELJESÜL" if lo > r1["threshold"] else ("MEGBUKIK" if hi < r1["threshold"] else "NEM DÖNTHETŐ")
    dec.append(dict(id="D1", text=r1["text"], measured=a1["p_opt_raw"], se=a1["se_raw"], lo95=lo, hi95=hi, threshold=r1["threshold"], verdict=v1))
    # D2: jelölt - 12 qubites horgony, nyers P(opt), példányonként párosítva
    r2 = rules["D2"]
    d = [per[(r2["arm"], i)]["p_opt_raw"] - per[(r2["ref"], i)]["p_opt_raw"] for i in insts]
    se = math.sqrt(sum(per[(r2["arm"], i)]["var_raw"] + per[(r2["ref"], i)]["var_raw"] for i in insts)) / len(insts)
    m2 = sum(d) / len(d)
    lo, hi = m2 - Z95 * se, m2 + Z95 * se
    v2 = "TELJESÜL" if lo > 0 else ("MEGBUKIK" if hi < 0 else "NEM DÖNTHETŐ")
    dec.append(dict(id="D2", text=r2["text"], measured=m2, se=se, lo95=lo, hi95=hi, per_instance=dict(zip(map(str, insts), d)),
                    n_pos=sum(x > 0 for x in d), verdict=v2))
    # D3: modelljóslat-sávok (karonként az átlagra). SÁVBAN, ha a mért érték a [sáv alja - 1,96 SE; sáv teteje + 1,96 SE] intervallumban van,
    # SE = a mért kar lövészaja (binomiális, a 3 példány átlagára) -- a terv_v2.md D3 szövege ugyanez.
    for a, bands in pred["bands"].items():
        if a not in arm:
            continue
        for metric, (blo, bhi) in bands.items():
            se_m = arm[a]["se_raw" if metric == "p_opt_raw" else "se_valid"] if metric in ("p_opt_raw", "valid") else 0.0
            x = arm[a][metric]
            inside = (blo - 1.96 * se_m) <= x <= (bhi + 1.96 * se_m)
            dec.append(dict(id=f"D3|{a}|{metric}", measured=x, band=[blo, bhi], se=se_m, verdict="SÁVBAN" if inside else "SÁVON KÍVÜL"))
    return dict(arms=arm, decisions=dec,
                per_circuit={f"{a}|{i}": per[(a, i)] for a, i in per})


def _sha(p):
    import hashlib
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def check_hashes(man_path, pred_path):
    """v2: kiértékelés előtt a predictions.json a mellette lévő predictions.sha256-tal, a manifest a predictions.json-ban rögzítettel egyezzen."""
    shaf = os.path.join(os.path.dirname(os.path.abspath(pred_path)), "predictions.sha256")
    want = open(shaf).read().split()[0].lower()
    got = _sha(pred_path)
    if got != want:
        raise SystemExit(f"a predictions.json SHA-256-ja ({got}) nem egyezik a predictions.sha256-tal ({want}); nem értékelek ki.")
    rec = json.load(open(pred_path, encoding="utf-8"))["hashes"]
    if _sha(man_path) != rec.get("circuits_manifest.json"):
        raise SystemExit("a manifest SHA-256-ja nem egyezik a predictions.json-ban rögzítettel; nem értékelek ki.")
    print(f"hash-ellenőrzés OK: predictions {got[:16]}…, manifest {rec['circuits_manifest.json'][:16]}…")


def main():
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    ap = argparse.ArgumentParser()
    ap.add_argument("counts")
    ap.add_argument("--out", default=None)
    ap.add_argument("--manifest", default=os.path.join(HERE, "circuits_manifest.json"))
    ap.add_argument("--pred", default=os.path.join(HERE, "predictions.json"))
    a = ap.parse_args()
    check_hashes(a.manifest, a.pred)
    counts = json.load(open(a.counts, encoding="utf-8"))
    man = json.load(open(a.manifest, encoding="utf-8"))
    pred = json.load(open(a.pred, encoding="utf-8"))
    res = evaluate(counts, man, pred)
    for k, v in res["arms"].items():
        print(f"{k:12s} érvényes {100*v['valid']:6.2f}%  nyers P(opt) {100*v['p_opt_raw']:5.2f}% ± {100*v['se_raw']:.2f}  "
              f"utószűrt {100*v['p_opt_post']:5.2f}%")
    for d in res["decisions"]:
        if d["id"].startswith("D3"):
            print(f"{d['id']:28s} mért {100*d['measured']:6.2f}  sáv [{100*d['band'][0]:.2f}; {100*d['band'][1]:.2f}]  -> {d['verdict']}")
        else:
            print(f"{d['id']}: {d['text']}\n    mért {100*d['measured']:.2f} pont, 95%-os egyoldali határok [{100*d['lo95']:.2f}; {100*d['hi95']:.2f}] -> {d['verdict']}")
    if a.out:
        json.dump(res, open(a.out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        print("mentve:", a.out)


if __name__ == "__main__":
    main()
