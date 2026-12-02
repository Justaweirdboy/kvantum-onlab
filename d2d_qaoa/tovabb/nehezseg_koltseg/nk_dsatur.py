"""Kiegeszites (a munkaterv referenciamegoldoi): moho es DSatur-alapu sznezeses kiosztas az igazolt ILP-optimumhoz merve.

Az ILP-meres (nk_ilp.py) peldanyain: v2 (110), hard (120), hardx (90). Referencia: az igazolt optimum (264 peldany);
ahol nincs igazolas (hardx p >= 20 egy resze), a legjobb ismert ertek (ILP-incumbens es heurisztikak minimuma), kulon jelolve.

Modszerek:
  moho      = d2d_qaoa.greedy_assign (a projekt alapvonala, valtozatlanul): parok csokkeno ossz-interferencia szerint
              (I_k = sum_l mean_j W[k,l,j]), mindegyik a reszleges kiosztas mellett legolcsobb opciot valasztja (csatorna vagy elutasitas).
  DSatur-W  = sulyozott DSatur. Az interferenciagraf teljes (minden parra W >= 2), ezert a klasszikus "szomszedos szinek szama"
              telitettseg itt minden csucsnal azonos volna; helyette a telitettseg a legolcsobb CSATORNA novekmenyes ara a mar
              kiosztott parok mellett, s_k = min_j H[k,j]. Mindig a legtelitettebb (max s_k) kiosztatlan par kovetkezik, egyenlosegnel
              a nagyobb I_k (a DSatur fokszam-szabalya), majd a kisebb index; a par a legolcsobb opciot kapja, ahol az elutasitas
              kulon "szin" gamma_k arral, amely senkivel nem interferal. Az elso lepesben s = 0 mindenhol, tehat a legnagyobb
              foku par indul (mint a DSatur-ban).
  DSatur-R  = valtozat: a telitettseg helyett a "megbanas" (a masodik legolcsobb - a legolcsobb opcio ara), egyenlosegnel I_k.
  +1-opt    = a kapott kiosztasbol inditott legjobb-javitasos 1-opt (nk_common.one_opt, a d2d_v2.local_search szabalyaval).
Kimenet: dsatur_results.json, es a tabla a kepernyore.
"""
import numpy as np

import nk_common as K
import d2d_qaoa as D
from nk_ilp import PLAN


def dsatur(inst, mode="W"):
    p, W, g = inst["p"], inst["W"], inst["gamma"]
    I = W.sum(2).sum(1) / K.M
    a = np.full(p, -1, dtype=np.int64)
    H = np.zeros((p, K.M))
    for _ in range(p):
        U = np.flatnonzero(a < 0)
        opts = np.c_[H[U], g[U]]
        if mode == "W":
            key = H[U].min(1)
        else:
            srt = np.sort(opts, axis=1)
            key = srt[:, 1] - srt[:, 0]
        best = np.lexsort((U, -I[U], -key))[0]          # max key, majd max I, majd kisebb index
        k = U[best]
        j = int(np.argmin(opts[best]))
        a[k] = j
        if j < K.M:
            H[:, j] += W[:, k, j]
    return a


def main():
    ilp = K.load_json(K.HERE + "/ilp_results.json")
    heur = K.load_json(K.HERE + "/heur_results.json")
    hmap = {(r["family"], r["p"], r["idx"]): r for r in heur["rows"]}
    rows = []
    for r in ilp["rows"]:
        inst = K.get_inst(r["family"], r["p"], r["idx"])
        proven = [float(r[m]["fun"]) for m in ("A", "B") if r.get(m) and r[m]["proven"]]
        cands = [float(r[m]["fun"]) for m in ("A", "B") if r.get(m) and r[m].get("fun") is not None and not np.isnan(r[m]["fun"])]
        cands.append(float(hmap[(r["family"], r["p"], r["idx"])]["best_known"]))
        ref, cert = (proven[0], True) if proven else (min(cands), False)
        pinst = dict(p=inst["p"], m=K.M, beta=inst["beta"], gamma=inst["gamma"])
        A = {"moho": np.array(D.greedy_assign(pinst)), "dsW": dsatur(inst, "W"), "dsR": dsatur(inst, "R")}
        c = {k: float(K.costs(inst, v[None, :])[0]) for k, v in A.items()}
        c["moho_chk"] = float(D.assign_cost(pinst, list(A["moho"])))
        for k in ("moho", "dsW", "dsR"):
            Af, _, _ = K.one_opt(inst, A[k][None, :])
            c[k + "_1opt"] = float(K.costs(inst, Af)[0])
        rows.append(dict(family=r["family"], p=r["p"], idx=r["idx"], name=r["name"], ref=ref, cert=cert, **c))
    K.save_json(K.HERE + "/dsatur_results.json", dict(meta=dict(doc=__doc__), rows=rows))
    assert all(abs(x["moho"] - x["moho_chk"]) < 1e-6 for x in rows)
    meth = ["moho", "dsW", "dsR", "moho_1opt", "dsW_1opt", "dsR_1opt"]
    order = {"v2": 0, "hard": 1, "hardx": 2}
    out = ["| család | p (qubit) | ref. | " + " | ".join(meth) + " |", "|" + "---|" * (3 + len(meth))]
    for key in sorted({(x["family"], x["p"]) for x in rows}, key=lambda t: (order[t[0]], t[1])):
        R = [x for x in rows if (x["family"], x["p"]) == key]
        nc = sum(x["cert"] for x in R)
        cells = []
        for m in meth:
            ratio = np.array([x[m] / x["ref"] for x in R])
            succ = np.mean([abs(x[m] - x["ref"]) < 1e-6 for x in R])
            cells.append(f"{100 * succ:.0f}% · {np.median(ratio):.3f} [{ratio.max():.3f}]")
        out.append(f"| {key[0]} | {key[1]} ({3 * key[1]}) | {nc}/{len(R)} igazolt | " + " | ".join(cells) + " |")
    NL = chr(10)
    txt = ("# Moho es DSatur az ILP-referenciahoz (nk_dsatur.py)" + NL + NL
           + "Cellankent: siker (= referencia) · koltseg/referencia median [max]. dsW = DSatur-W, dsR = DSatur-R, _1opt = utana 1-opt."
           + NL + NL + NL.join(out) + NL)
    with open(K.HERE + "/dsatur_tabla.md", "w", encoding="utf-8") as f:
        f.write(txt)
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
