"""tm4 terv 5. pont: a T(2,5) karjai a terv2-hangolasbol + CZ-illesztes (2026-12-01).

km = a terv2 szerint hangolt c r; pen = a hangolt lambda, r: a hangolt r, ha CZ-je a km-kar CZ-jenek +-10%-an belul van, kulonben az
r in 1..10, amelynek CZ-je a legkozelebb van (egyenlosegnel a nagyobb kivalaszto M1-atlag; ha valamelyikre nincs, a kisebb r).
CZ es idotartam a hangolasi ISA-n (elso kivalaszto peldany, seed 1000). Kimenet: ../arms_t25.json, valaszt_t25.log.
"""
import json
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tm4_t25 as T  # noqa: E402

N2 = T.patch_noisy2()
C = T.C
TOL, BAND = 0.10, (0.8, 1.25)


def sel_mean(d, fam, lam, r, n=10):
    """kivalaszto M1-atlag csak teljes (n = 10) sorkeszletbol, kulonben None (terv 5.: 'nincs kivalaszto atlag')"""
    k = sum(1 for x in d["rows"] if x["model"] == "T2_5" and x["fam"] == fam and x.get("lam") == lam and x["r"] == r
            and x["role"] == "selection")
    return N2.mean_raw(d, "T2_5", fam, lam, r) if k >= n else None


def main():
    d = C.load_json(os.path.join(HERE, "noisy2_T2_5.json"))
    ch = d["chosen"]
    r_c, lam, r_d = ch["c"]["r"], ch["d"]["lam"], ch["d"]["r"]
    inst = C.get_set(HERE, "T2_5", "selection", 1)[0][0]
    assert inst["seed"] == 1000, inst["seed"]
    _, mc, _ = N2.get_isa("T2_5", "c", None, r_c, inst)
    cz_c, dur_c = mc["cz"], mc.get("duration_us")
    tab = {}
    for r in range(1, 11):
        _, md, _ = N2.get_isa("T2_5", "d", lam, r, inst)
        tab[r] = dict(cz=md["cz"], dur_us=md.get("duration_us"), sel_mean=sel_mean(d, "d", lam, r))
    assert dur_c and all(v["dur_us"] for v in tab.values()), "hianyzo idotartam a hangolasi ISA-n"
    if abs(tab[r_d]["cz"] - cz_c) / cz_c <= TOL:
        r_pen, why = r_d, "a hangolt r a +-10%-on belul"
    else:
        best = min(abs(v["cz"] - cz_c) for v in tab.values())
        ties = sorted(r for r, v in tab.items() if abs(v["cz"] - cz_c) == best)
        if len(ties) == 1:
            r_pen, why = ties[0], "a legkozelebbi CZ"
        elif all(tab[r]["sel_mean"] is not None for r in ties):
            r_pen, why = max(ties, key=lambda r: tab[r]["sel_mean"]), f"egyenloseg {ties}: a nagyobb kivalaszto M1-atlag"
        else:
            r_pen, why = ties[0], f"egyenloseg {ties}: hianyzo kivalaszto atlag -> a kisebb r"
    cz_ok = abs(tab[r_pen]["cz"] - cz_c) / cz_c <= TOL
    tr = dur_c / tab[r_pen]["dur_us"]
    t_ok = BAND[0] <= tr <= BAND[1]
    out = dict(km=dict(fam="c", lam=None, r=r_c), pen=dict(fam="d", lam=lam, r=r_pen),
               info=dict(tuned_c=dict(r=r_c, cz=cz_c, dur_us=dur_c, sel_mean=sel_mean(d, "c", None, r_c)),
                         tuned_d=dict(lam=lam, r=r_d, cz=tab[r_d]["cz"]), rule=why, d_table={str(k): v for k, v in tab.items()},
                         cz_matched=bool(cz_ok), time_ratio_km_pen=tr, time_matched=bool(t_ok),
                         labels=([] if cz_ok else ["CZ-ben nem illesztett"]) + ([] if t_ok else ["időben nem illesztett"]),
                         ref_seed=1000, band=d.get("band"), extension_log=ch.get("extension_log")))
    C.save_json(os.path.join(HERE, "..", "arms_t25.json"), out)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
