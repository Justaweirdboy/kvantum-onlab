"""2. Olcsóbb változatok: CZ-szám, hossz (ALAP, FakeKingston kapuidők, mérés nélkül és mérés nélkül+méréssel), üresjárat.
Használat: python variants.py   (a layout_search_raw.json-t használja, ha van)"""
import sys, json, time, random
from multiprocessing import Pool
from cz_lib import *
HERE = os.path.dirname(os.path.abspath(__file__))
OUTJ = os.path.join(HERE, "variants.json")
MIX = {"exact": "exact", "ring": RING_EDGES, "ut_01_12": [(0, 1), (1, 2)], "ut_01_20": [(0, 1), (2, 0)]}
ORD = {"default": zz_order_default, "color": zz_order_color}
SEED0 = 1013
NINST = 10
ASSUMED_RZZ_NS = 68.0     # FELTEVES (nincs adat): ugyanannyi, mint a CZ


def order_random(seed):
    def f(terms, layer=0):
        t = list(terms)
        random.Random(seed).shuffle(t)
        return t
    return f


def evalv(cfg):
    """cfg: name, mixer, order (név vagy ('rand', seed)), layout, tgt ('std'|'rzz'), level, approx, check ('state'|'sector'|None)."""
    name = cfg["name"]
    od = cfg.get("order", "default")
    ofn = ORD[od] if isinstance(od, str) else order_random(od[1])
    layout = cfg.get("layout", LAYOUT)
    use_rzz = cfg.get("tgt", "std") == "rzz"
    tgt = target_with_rzz(ASSUMED_RZZ_NS) if use_rzz else TGT12
    level, approx = cfg.get("level", 3), cfg.get("approx")
    seeds = cfg.get("seeds", SEEDS)
    out = dict(name=name, cfg={k: v for k, v in cfg.items() if k != "name"})
    mdl = model_of(SEED0); x = xr(3)
    qc = logical(mdl, x, MIX[cfg.get("mixer", "ring")], ofn, "WCM", measure=True)
    t, bs, czs = best_of(qc, layout, seeds, tgt, level, approx)
    s = summarize(t, rzz_ns=ASSUMED_RZZ_NS if use_rzz else None, tgt=tgt)
    s.update(best_seed=bs, n2q_all_seeds=czs, n2q=int(min(czs)), n2q_mean=float(np.mean(czs)))
    out["main"] = s
    # a mérés nélküli hossz
    qc_nm = logical(mdl, x, MIX[cfg.get("mixer", "ring")], ofn, "WCM", measure=False)
    t_nm = transpile(qc_nm, layout, bs, tgt, level, approx)
    out["main_no_measure_us"] = timing(t_nm, tgt=tgt if use_rzz else None)["total_us"]
    # több példány (a szög-értékek változnak)
    rows = []
    if cfg.get("n_inst", NINST) > 1:
        for d in TESTS[1:cfg.get("n_inst", NINST)]:
            m_ = model_of(d["seed"])
            q_ = logical(m_, x, MIX[cfg.get("mixer", "ring")], ofn, "WCM", measure=True)
            t_, b_, c_ = best_of(q_, layout, seeds, tgt, level, approx)
            ss = summarize(t_, rzz_ns=ASSUMED_RZZ_NS if use_rzz else None, tgt=tgt)
            rows.append(dict(seed=d["seed"], n2q=int(min(c_)), total_us=ss["total_us"], idle_inner_mean_us=ss["idle_inner_mean_us"]))
    rows.insert(0, dict(seed=SEED0, n2q=s["n2q"], total_us=s["total_us"], idle_inner_mean_us=s["idle_inner_mean_us"]))
    out["instances"] = rows
    out["n2q_inst_mean"] = float(np.mean([r["n2q"] for r in rows])); out["n2q_inst_min"] = min(r["n2q"] for r in rows); out["n2q_inst_max"] = max(r["n2q"] for r in rows)
    out["total_us_inst_mean"] = float(np.mean([r["total_us"] for r in rows]))
    # ekvivalencia-ellenőrzés
    chk = cfg.get("check")
    if chk:
        bi = [0]
        Ua = run_on_inputs(logical(mdl, x, MIX[cfg.get("mixer", "ring")], ofn, "WCM"), bi)
        # a logikai referencia a gyűrű-keverővel és az alap sorrenddel (a (c)(d)(e) pontoknál ugyanaz az unitér); (a)-nál a saját mixer
        t_ref = transpile(qc_nm, layout, bs, tgt, level, approx)
        out["check_state_maxdiff"] = compare_sector(Ua, sector_unitary_transpiled(t_ref, bi))
        if chk == "sector":
            bi = sector_states()
            qcm = logical(mdl, x, MIX[cfg.get("mixer", "ring")], ofn, "CM")
            tcm = transpile(qcm, layout, bs, tgt, level, approx)
            out["check_sector_maxdiff"] = compare_sector(sector_unitary_logical(qcm, bi), sector_unitary_transpiled(tcm, bi))
            if use_rzz:
                ang = [float(i.operation.params[0]) for i in tcm.data if i.operation.name == "rzz"]
                out["rzz_angle_min_max"] = [min(ang), max(ang)] if ang else None
                out["rzz_in_bounds"] = all(tgt.supported_angle_bound("rzz", [a]) for a in ang)
    return out


def ref_equiv_to_ring(cfg):
    """(c)(d)(e): a logikai unitér ugyanaz, mint az alap gyűrű-keverős; (a): másik unitér, mást nem ellenőrizünk itt."""
    return cfg.get("mixer", "ring") == "ring"


def main():
    t0 = time.time()
    cfgs = []
    cfgs.append(dict(name="alap (gyuru, projekt elrendezes)", check="sector"))
    # (a) nyitott ut
    cfgs.append(dict(name="a: ut 01-12, projekt elrendezes", mixer="ut_01_12", check="sector"))
    cfgs.append(dict(name="a: ut 01-20, projekt elrendezes", mixer="ut_01_20", check="sector"))
    # (b) frakcionalis rzz
    cfgs.append(dict(name="b: rzz (gyuru, projekt elrendezes)", tgt="rzz", check="sector"))
    cfgs.append(dict(name="b: rzz + ut 01-12", mixer="ut_01_12", tgt="rzz", check="sector"))
    # (d) kapusorrend
    cfgs.append(dict(name="d: elszinezes sorrend", order="color", check="state"))
    for sd in range(8):
        cfgs.append(dict(name=f"d: veletlen sorrend {sd}", order=("rand", sd), n_inst=1))
    # (e) optimalizalasi szintek
    for lv in (0, 1, 2):
        cfgs.append(dict(name=f"e: opt_level={lv}", level=lv, n_inst=1, check="sector"))
    for ap in (0.9999, 0.999, 0.99, 0.95):
        cfgs.append(dict(name=f"e: opt_level=3, approximation_degree={ap}", approx=ap, n_inst=1, check="sector"))
    # (c) elrendezes: SA eredmenyek + strukturalt
    lsp = os.path.join(HERE, "layout_search_raw.json")
    if os.path.exists(lsp):
        ls = json.load(open(lsp))
        for key, lst in ls.items():
            mix, od = key.split("|")
            for rank, e in enumerate(lst[:2]):
                cfgs.append(dict(name=f"c: SA elrendezes {key} #{rank+1}", mixer=mix, order=od, layout=e["layout"], check="sector" if rank == 0 else None))
    # strukturalt elrendezesek: a logikai qubit k*3+j helye a gyuru poziciojan
    def blocks(perm):   # regiszter-blokkok egymas utan, a regiszteren belul a perm szerinti sorrend
        lay = [0] * 12
        for k in range(4):
            for pos, j in enumerate(perm):
                lay[3 * k + j] = 3 * k + pos
        return lay
    def chblocks(chorder):  # csatorna-blokkok: a j. csatorna 4 qubitje egymas mellett
        lay = [0] * 12
        for pos_j, j in enumerate(chorder):
            for k in range(4):
                lay[3 * k + j] = 4 * pos_j + k
        return lay
    for perm in ([0, 1, 2], [1, 0, 2], [0, 2, 1]):
        for mix in ("ring", "ut_01_12"):
            cfgs.append(dict(name=f"c: regiszter-blokk perm={perm} {mix}", mixer=mix, layout=blocks(perm), n_inst=1))
    for co in ([0, 1, 2], [0, 2, 1], [2, 0, 1]):
        cfgs.append(dict(name=f"c: csatorna-blokk {co} gyuru", layout=chblocks(co), n_inst=1))
    with Pool(10) as pool:
        res = []
        for r in pool.imap(evalv, cfgs):
            m = r["main"]
            print("%-52s 2q=%4d (inst atl %.1f) T=%.2f us idle_in=%.2f chk=%s/%s [%.0fs]" % (
                r["name"], m["n2q"], r["n2q_inst_mean"], m["total_us"], m["idle_inner_mean_us"],
                r.get("check_state_maxdiff"), r.get("check_sector_maxdiff"), time.time() - t0), flush=True)
            res.append(r)
            json.dump(res, open(OUTJ, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
