"""2. kiegészítés: kombinációk, kapusorrend (d) hardver-tudatos és véletlen sorrendek, (e) sok mag / közel-1 approximation_degree,
cp_exact vonalas keverő (extra), gyűrűk. Eredmény: variants2.json"""
import sys, json, time, random
from multiprocessing import Pool
import variants as VA
from variants import *

def phys_dist(layout):
    pos = {}
    def d(a, b):
        i, j = layout[a], layout[b]
        k = abs(i - j)
        return min(k, 12 - k)
    return d

def order_by_dist(layout, reverse=False, layered=False):
    dist = phys_dist(layout)
    def f(terms, layer=0):
        t = sorted(terms, key=lambda e: (dist(e[0], e[1]), e[0], e[1]), reverse=reverse)
        if layered:       # párhuzamos rétegek: mohó diszjunkt (matching) csoportok
            out, rest = [], list(t)
            while rest:
                used, grp = set(), []
                for e in list(rest):
                    if e[0] not in used and e[1] not in used:
                        grp.append(e); used |= {e[0], e[1]}; rest.remove(e)
                out += grp
            t = out
        return t
    return f

def get_sa(key, rank=0):
    ls = json.load(open(os.path.join(HERE, "layout_search_raw.json")))
    return ls[key][rank]["layout"]

def cfg_custom(c):
    """evalv-hoz: rendezés függvény átadása (nem pickle-álható lambda helyett: név alapján)"""
    return c

def evalv2(cfg):
    kind = cfg.pop("order_kind", None)
    if kind:
        lay = cfg["layout"] if "layout" in cfg else LAYOUT
        nm, rev, lay_ = kind
        fn = order_by_dist(lay, reverse=rev, layered=(nm == "layered"))
        VA.ORD["tmp"] = fn
        cfg["order"] = "tmp"
    return VA.evalv(cfg)

def main():
    t0 = time.time()
    ut12 = get_sa("ut_01_12|default"); ut20 = get_sa("ut_01_20|default"); rg = get_sa("ring|default")
    cf = []
    # kombinációk
    cf.append(dict(name="b+c: rzz + gyuru, SA elrendezes", tgt="rzz", layout=rg, check="sector"))
    cf.append(dict(name="a+b+c: rzz + ut 01-12, SA elrendezes", mixer="ut_01_12", tgt="rzz", layout=ut12, check="sector"))
    cf.append(dict(name="a+b+c: rzz + ut 01-20, SA elrendezes", mixer="ut_01_20", tgt="rzz", layout=ut20, check="sector"))
    # (d) hardver-tudatos sorrendek (projekt elrendezés, ill. SA)
    for nm, rev in (("dist", False), ("dist", True), ("layered", False)):
        cf.append(dict(name=f"d: sorrend {nm}{'_fordit' if rev else ''}, gyuru, projekt elrendezes", order_kind=(nm, rev, None), check="state"))
        cf.append(dict(name=f"d: sorrend {nm}{'_fordit' if rev else ''}, ut 01-12, SA elrendezes", mixer="ut_01_12", layout=ut12, order_kind=(nm, rev, None), check="state"))
    for sd in range(8, 48):
        cf.append(dict(name=f"d: veletlen sorrend {sd}", order=("rand", sd), n_inst=1))
    # (e) sok mag és közel-1 approximáció
    cf.append(dict(name="e: 100 mag, gyuru, projekt elrendezes", seeds=list(range(100)), n_inst=1))
    cf.append(dict(name="e: 100 mag, ut 01-12, SA elrendezes", mixer="ut_01_12", layout=ut12, seeds=list(range(100)), n_inst=1))
    for ap in (0.99999, 0.999999, 0.9999999):
        cf.append(dict(name=f"e: opt_level=3, approximation_degree={ap}", approx=ap, n_inst=1, check="sector"))
    cf.append(dict(name="e: opt_level=3 approximation_degree=1.0 (alap, kifejezetten)", approx=1.0, n_inst=1, check="sector"))
    # extra: cp_exact vonalas keverő (más unitér a szektorban: a gyűrű pontos exponense, nem a Trotter-szorzat)
    def blocks(perm):
        lay = [0] * 12
        for k in range(4):
            for pos, j in enumerate(perm):
                lay[3 * k + j] = 3 * k + pos
        return lay
    for perm in ([0, 1, 2], [1, 0, 2], [0, 2, 1]):
        cf.append(dict(name=f"extra: cp_exact vonalas keverő, regiszter-blokk {perm}", mixer="exact", layout=blocks(perm), n_inst=1))
    cf.append(dict(name="extra: cp_exact vonalas keverő, projekt elrendezes", mixer="exact", n_inst=1))
    res = []
    with Pool(10) as pool:
        for r in pool.imap(evalv2, cf):
            m = r["main"]
            print("%-58s 2q=%4d T=%.2f us idle_in=%.2f chk=%s/%s [%.0fs]" % (r["name"], m["n2q"], m["total_us"], m["idle_inner_mean_us"],
                  r.get("check_state_maxdiff"), r.get("check_sector_maxdiff"), time.time() - t0), flush=True)
            res.append(r)
            json.dump(res, open(os.path.join(HERE, "variants2.json"), "w"), indent=1, default=float)

if __name__ == "__main__":
    main()
