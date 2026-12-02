"""Parositott osszevetes a statikus elemzesbol (static_results.json): ugyanazokon a tesztpeldanyokon a KO es a
kivalasztott OH / DW (es a cikk lambda = 16-ja) kozti kulonbseg. Peldanyonkent P(opt) sigma = 0,01 es 0,032-nel,
valamint a peldanyonkenti sigma50 hanyadosa (geometriai atlag); 95%-os bootstrap-CI a peldanyokon (10 000).

    python paired_ci.py     # -> paired_ci.json, kiiras
"""
import os

import numpy as np

import hc_core as H
import report as R

OUT = os.path.join(H.HERE, "paired_ci.json")


def boot(v, f=np.mean, n=10000, seed=1):
    v = np.asarray(v, float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(v), (n, len(v)))
    b = f(v[idx], axis=1)
    return float(f(v)), float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))


def main():
    st = H.load_json(os.path.join(H.HERE, "static_results.json"))
    G = R.static_groups(st)
    out = {}
    for (fam, p, m, role), forms in sorted(G.items()):
        if role != "test" or fam == "F2":
            continue
        sel = G.get((fam, p, m, "selection"), {})
        comps = []
        nm_oh = R.select_name(sel, "OH")
        nm_dw = R.select_name(sel, "DW")
        if nm_oh:
            comps.append(("OH", nm_oh))
        if ("OH", "cikk16", "dwave") in forms:
            comps.append(("OH", "cikk16"))
        if nm_dw:
            comps.append(("DW", nm_dw))
        ko = {r["seed"] if "seed" in r else None: r for r in []}
        # peldanyonkenti rekordok: a G-ben a sorrend a static_results kulcsainak sorrendje, ezert a seed szerint parositunk
        recs = {k: r for k, r in st.items() if r["fam"] == fam and r["p"] == p and r["m"] == m and r["role"] == "test"}
        def curve(r, fk, nm):
            f = [x for x in r["forms"] if x["form"] == fk and x["name"] == nm and x["norm"] == "dwave"]
            return f[0] if f else None
        for fk, nm in comps:
            d1, d2, lr, wins = [], [], [], 0
            for r in recs.values():
                a, b = curve(r, "KO", "-"), curve(r, fk, nm)
                if a is None or b is None:
                    continue
                sig = a["sigmas"]
                i1, i2 = R.idx_of(sig, 0.01), R.idx_of(sig, 10 ** -1.5)
                d1.append(a["p_opt"][i1] - b["p_opt"][i1])
                d2.append(a["p_opt"][i2] - b["p_opt"][i2])
                sa, sb = H.crossing(sig, a["p_opt"], 0.5)[0], H.crossing(sig, b["p_opt"], 0.5)[0]
                lr.append(np.log(sa / sb))
                wins += sa >= sb
            if not d1:
                continue
            g = boot(lr)
            res = dict(n=len(d1), d001=boot(d1), d0032=boot(d2), s50_ratio=[float(np.exp(x)) for x in g], ko_ge=wins)
            out[f"{fam}|p{p}|KO-{fk}({nm})"] = res
            print(f"{fam} p={p} KO - {fk}({nm}) n={res['n']}: dP(0,01) {100*res['d001'][0]:+.1f} [{100*res['d001'][1]:+.1f};{100*res['d001'][2]:+.1f}]"
                  f"  dP(0,032) {100*res['d0032'][0]:+.1f} [{100*res['d0032'][1]:+.1f};{100*res['d0032'][2]:+.1f}]"
                  f"  s50 KO/{fk} {res['s50_ratio'][0]:.2f} [{res['s50_ratio'][1]:.2f};{res['s50_ratio'][2]:.2f}]  KO>= {wins}/{res['n']}")
    H.save_json(OUT, out)


if __name__ == "__main__":
    main()
