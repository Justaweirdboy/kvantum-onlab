"""tm4: a tm_noisy2.select() kiterjesztesi szabalyanak szaraz lejatszasa a meglevo sorokon (sorokat nem szamol, 2026-12-01).
Kiirja, hogy a szabaly szerint mely (fam, lam, r) sorok hianyoznak meg a kiterjeszteshez, hogy azok parhuzamos prefill-reszekben
szamolhatok legyenek; a vegso valasztast utana a valtozatlan `tm4_t25.py --noisy --model T2_5 --merge --select` adja.
"""
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tm4_t25 as T  # noqa: E402

N2 = T.patch_noisy2()
C = T.C


def have(d, fam, lam, r, n=10):
    return sum(1 for x in d["rows"] if x["model"] == "T2_5" and x["fam"] == fam and x.get("lam") == lam and x["r"] == r
               and x["role"] == "selection") >= n


def main():
    N2.merge("T2_5")
    d = C.load_json(os.path.join(HERE, "noisy2_T2_5.json"))
    m = lambda fam, lam, r: N2.mean_raw(d, "T2_5", fam, lam, r)  # noqa: E731
    rs_c, nxt = list(N2.C_R0), list(N2.C_NEXT)
    while True:
        miss = [r for r in rs_c if not have(d, "c", None, r)]
        if miss:
            print("HIANYZIK c:", miss)
            break
        mc = {r: m("c", None, r) for r in rs_c}
        best = max(mc, key=mc.get)
        print("c atlagok:", {r: round(v, 5) for r, v in mc.items()}, "-> best", best)
        if best == max(rs_c) and nxt:
            rs_c.append(nxt.pop(0))
            continue
        break
    lams, rs_d, nxt_r = list(N2.D_LAMS0), list(N2.D_R0), list(N2.D_NEXT)
    lo = hi = False
    while True:
        miss = [(lam, r) for lam in lams for r in rs_d if not have(d, "d", lam, r)]
        if miss:
            print("HIANYZIK d:", miss)
            break
        tab = {(lam, r): m("d", lam, r) for lam in lams for r in rs_d}
        bl, br = max(tab, key=tab.get)
        print("d best", bl, br, round(tab[(bl, br)], 5), "| r-k:", rs_d, "lam-ok:", lams)
        grew = False
        if br == max(rs_d) and nxt_r:
            rs_d.append(nxt_r.pop(0))
            grew = True
        if bl == lams[0] and not lo:
            lo = True
            lams.insert(0, N2.LAM_LO)
            grew = True
        elif bl == lams[-1] and not hi:
            hi = True
            lams.append(N2.LAM_HI)
            grew = True
        if not grew:
            print("KESZ: nincs tobb kiterjesztes")
            break


if __name__ == "__main__":
    main()
