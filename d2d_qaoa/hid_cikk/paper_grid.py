"""A cikk (p, m) = 1..19 racsan a normalt res (D-Wave-normalas), ahol pontosan szamolhato:
  m = 1: 2^p leszamolas (masodik legjobb ervenyes koltseg);
  m >= p: az optimum 0, a masodik legjobb ervenyes koltseg min(min_{k<l}(b_kl + b_lk), min gamma) (pontos),
          a legolcsobb ervenytelen allapot energiaja lambda (ures regiszter; pontos).
Peldanyonkent (5 mag) OH(lambda = 16) es KO. Ebbol a tures becslese: sigma50 ~ r * res/s, ahol r a leszamolhato
mereteken mert median sigma50/res arany (summary.json 'ratios'). Ez extrapolacio.

    python paper_grid.py     # -> paper_grid.json
"""
import os

import numpy as np

import hc_core as H

OUT = os.path.join(H.HERE, "paper_grid.json")
SEEDS = [5100, 5101, 5102, 5103, 5104]


def main():
    H.set_low_priority()
    out = {}
    for fam in ("F1", "F2"):
        for m in range(1, 20):
            for p in range(2, 20):
                if not (m == 1 or m >= p):
                    continue
                rows = []
                for sd in SEEDS:
                    inst = H.paper_instance(p, m, sd, quantised=(fam == "F1"))
                    oh = H.form_oh(inst, H.PAPER_LAMBDA)
                    c0, h0, Q0 = H.D.build_qubo(inst, penalty=False)
                    ic, hz, J = H.D.to_ising(c0, h0, Q0)
                    ko = H.Form("ko", inst, ic, hz, J)          # kiosztas-felsorolas nelkul (csak a skala kell)
                    s_oh, s_ko = oh.scale("dwave"), ko.scale("dwave")
                    if m == 1:
                        A, c = H.exact_costs(inst)
                        cs = np.unique(c)
                        opt, c2 = float(cs[0]), float(cs[1])
                        pen = None      # m = 1: a legolcsobb ervenytelen allapot nem zart alaku; a symptom.py meri
                    else:
                        b2 = inst["beta"][:, :, 0] + inst["beta"][:, :, 0].T
                        iu = np.triu_indices(p, 1)
                        opt = 0.0
                        c2 = float(min(b2[iu].min(), inst["gamma"].min()))
                        pen = H.PAPER_LAMBDA
                    rows.append(dict(seed=sd, n=p * (m + 1), s_oh=s_oh, s_ko=s_ko, opt=opt, c2=c2,
                                     gap_oh=(c2 - opt) / s_oh, gap_ko=(c2 - opt) / s_ko,
                                     pen_oh=None if pen is None else pen / s_oh))
                out[f"{fam}|m{m}|p{p}"] = dict(fam=fam, m=m, p=p, n=p * (m + 1),
                                               gap_oh=float(np.median([r["gap_oh"] for r in rows])),
                                               gap_ko=float(np.median([r["gap_ko"] for r in rows])),
                                               pen_oh=rows[0]["pen_oh"], rows=rows)
    H.save_json(OUT, out)
    for k in ("F1|m1|p7", "F1|m1|p19", "F2|m1|p7", "F2|m1|p19", "F1|m19|p19", "F2|m19|p19", "F1|m10|p10", "F2|m10|p10"):
        v = out[k]
        print(k, f"n={v['n']} res/s OH16={v['gap_oh']:.3g} KO={v['gap_ko']:.3g} buntetesi res/s={v['pen_oh']}")


if __name__ == "__main__":
    main()
