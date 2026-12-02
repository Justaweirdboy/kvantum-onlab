"""Idealis KM QAOA (projekt: W-kezdes, soros XY-gyuru keverő, rogzitett linearis rampa, d2d_scale.Sim) a nehez csaladon
(peldanykeszlet, p = 4..12, 30 peldany/meret), r = 3, 4, 12; plusz a hibrid (QAOA-minta + 1-opt) mennyisegei.

Peldanyonkent: q_r = P(opt) lovesenkent; h_r = P(a minta 1-opt-tal az optimumba fut) (medencetomeg); E_r = a mintabol inditott
1-opt kiertekeles-szamanak varhato erteke (d2d_scale.ls_evals, a kezdo kiertekelessel); az egyenletes 1-opt ujrainditas
basin = P(opt)/inditas es Eu = kiertekeles/inditas (egzakt, minden kezdopontra); n_opt; Grover P (azonos r korszam).
Ellenorzes: a q4, q12 egyezzen a peldanykeszlet index.json-jaban tarolt ertekkel. Kimenet: qaoa_hard.json.
"""
import json
import math
import os

import numpy as np

import nk_common as K
import d2d_scale as Sx

RS = (3, 4, 12)
OUT = os.path.join(K.HERE, "qaoa_hard.json")


def load_ramps():
    with open(os.path.join(K.PROJ, "results_scale", "scale_m2.json"), encoding="utf-8") as f:
        d = json.load(f)
    return {r: (d["ramps"][str(r)]["dg"], d["ramps"][str(r)]["db"]) for r in RS}


def grover(n_opt, N, r):
    return math.sin((2 * r + 1) * math.asin(math.sqrt(n_opt / N))) ** 2


def main():
    ramps = load_ramps()
    with open(os.path.join(K.SETDIR, "index.json"), encoding="utf-8") as f:
        idx = json.load(f)
    out = K.load_json(OUT, dict(meta=dict(ramps={str(r): ramps[r] for r in RS}, rs=list(RS)), rows=[]))
    done = {r["name"] for r in out["rows"]}
    for p in (4, 6, 8, 10, 12):
        stored = {row["name"]: row for row in idx[str(p)]["rows"]}
        for i in range(30):
            inst = K.inst_hard(p, i)
            if inst["name"] in done:
                continue
            pinst = dict(p=p, m=K.M, seed=inst["seed"], beta=inst["beta"], gamma=inst["gamma"])
            C = Sx.cost_table(pinst)
            c = C.ravel()
            opt = float(c.min())
            is_opt = c <= opt + K.TOL
            final, steps = Sx.ls_table(C)
            hit = is_opt[final]
            ev = Sx.ls_evals(steps, p, K.M).astype(float)
            sim = Sx.Sim(pinst, C)
            row = dict(name=inst["name"], p=p, i=i, N=int(c.size), opt=opt, n_opt=int(is_opt.sum()),
                       basin=float(hit.mean()), Eu=float(ev.mean()))
            for r in RS:
                dg, db = ramps[r]
                pr = sim.probs(dg, db, r)
                row[f"q{r}"] = float(pr[is_opt].sum())
                row[f"h{r}"] = float(pr[hit].sum())
                row[f"E{r}"] = float(pr @ ev)
                row[f"G{r}"] = grover(row["n_opt"], c.size, r)
            st = stored[inst["name"]]
            row["chk_q4"] = abs(row["q4"] - st["q4"])
            row["chk_q12"] = abs(row["q12"] - st["q12"])
            row["chk_basin"] = abs(row["basin"] - st["basin_opt"])
            out["rows"].append(row)
            K.log(f"{inst['name']}: q3 {row['q3']:.4f} q4 {row['q4']:.4f} q12 {row['q12']:.4f} h12 {row['h12']:.4f} basin {row['basin']:.4f} "
                  f"chk {row['chk_q4']:.1e}/{row['chk_q12']:.1e}/{row['chk_basin']:.1e}")
        K.save_json(OUT, out)
    K.save_json(OUT, out)


if __name__ == "__main__":
    main()
