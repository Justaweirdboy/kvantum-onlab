"""Teljes modell: rampa- es lambda-valasztas + ertekeles a tesztpeldanyokon (terv.md 4-5. pont).

Szakaszok (kulon folyamatban, kulon JSON-ba; ujrainditható: a mar kesz kulcsokat kihagyja):
  --instances                       instances.json (hat meret)
  --km [--sizes ...]                KM (a = c): select_ramp_full 'cp_seq', r = 1..6   -> sel_km.json, eval_km.json
  --pen-bin [--sizes ...]           (d): select_ramp_full 'pen' + lambda-letra          -> sel_penbin.json, eval_penbin.json
  --pen-oh [--sizes L4,T2_3,L5]     (b) teljes protokoll (c2f-ext + 2D/1D lambda)        -> sel_penoh.json, eval_penoh.json
  --pen-oh-16                       (b) T2_4 szukitett                                    -> sel_penoh16.json, eval_penoh16.json
  --pen-oh-20                       (b) T4_4 szukitett                                    -> sel_penoh20.json, eval_penoh20.json
  --derived                         S5 levetkoztetett peldanyok                           -> eval_derived.json
  --v6                              L4 one-hot: c2f-ext vs teljes racs                   -> sel_v6.json
  --quick                           mindegyik szakasz T2_3 + L4-en, 2 + 2 peldany, r = 1,2 -> quick/
Kozos: --out DIR, --n-sel N, --n-test N, --rs 1,2,3
"""
import sys

sys.dont_write_bytecode = True
import argparse  # noqa: E402
import os  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import tm_core as C  # noqa: E402
from tm_core import E, V3, tlog  # noqa: E402

ALL_SIZES = list(C.SIZES)
OH_F = [0.25, 0.5, 0.75, 1.0, 1.5]
OH_DOWN = [0.125, 0.0625, 0.03125]
OH_UP = [2.0, 3.0, 4.0]
BIN_DOWN = [0.25, 0.125, 0.0625]
BIN_UP = [6.0, 8.0, 12.0]
LADDER16 = [0.03125, 0.0625, 0.125, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0]


class Cfg:
    def __init__(self, out=C.HERE, n_sel=10, n_test=30, rs=(1, 2, 3, 4, 5, 6)):
        self.out, self.n_sel, self.n_test, self.rs = out, n_sel, n_test, list(rs)
        self.sizes_km = ALL_SIZES
        self.sizes_bin = ALL_SIZES
        self.sizes_oh = ["L4", "T2_3", "L5"]
        self.t16, self.s16 = "T2_4", "T2_3"            # cel, forras
        self.t20, self.s20 = "T4_4", "T2_4"
        self.derived = [("T2_4", "L4"), ("T4_4", "L4")]
        self.v6 = "L4"

    def p(self, name):
        return os.path.join(self.out, name)


# ----------------------------------------------------------------------------------------------
# JSON-tarolok
# ----------------------------------------------------------------------------------------------
class Entries:
    def __init__(self, path, meta=None):
        self.path = path
        self.d = C.load_json(path) if os.path.exists(path) else dict(meta=meta or {}, entries={})

    def has(self, k):
        return k in self.d["entries"]

    def get(self, k):
        return self.d["entries"].get(k)

    def put(self, k, v):
        self.d["entries"][k] = v
        C.save_json(self.path, self.d)


class Rows:
    def __init__(self, path, meta=None):
        self.path = path
        self.d = C.load_json(path) if os.path.exists(path) else dict(meta=meta or {}, rows=[])
        self.keys = {self.key(r) for r in self.d["rows"]}

    @staticmethod
    def key(r):
        return (r["size"], r["seed"], r["arm"], r["r"])

    def has(self, r):
        return self.key(r) in self.keys

    def add(self, row):
        if not self.has(row):
            self.d["rows"].append(row)
            self.keys.add(self.key(row))

    def flush(self):
        C.save_json(self.path, self.d)


def mrow(size, seed, arm, r, met, **kw):
    row = dict(size=size, seed=seed, arm=arm, r=r, p_opt=met["p_opt"], feasible=met["feasible"],
               post=met["p_opt_given_feasible"], rel_excess=met["rel_excess"])
    row.update(kw)
    return row


def r0_rows(size, seed, st, arm, nq):
    """r = 0: KM n_opt/n_feas; buntetotagos n_opt/2^q (terv 6.)"""
    po = st["n_opt"] / st["n_feas"]
    if arm == "a=c":
        return dict(size=size, seed=seed, arm=arm, r=0, p_opt=po, feasible=1.0, post=po, rel_excess=st["mean_rel_excess_random"])
    return dict(size=size, seed=seed, arm=arm, r=0, p_opt=st["n_opt"] / 2 ** nq, feasible=st["n_feas"] / 2 ** nq, post=po,
                rel_excess=st["mean_rel_excess_random"])


def gmax_of(inst):
    return float(np.max(inst["gamma"]))


def A_of(inst):
    """egy felhasznalo legnagyobb alfa-koltsege egy csatornan: max_{i,j} sum_k alpha[i,k,j]"""
    return float(inst["alpha"].sum(1).max()) if inst["n"] > 0 else 0.0


def lams_oh(inst, f1, f2):
    return (None if f1 is None else f1 * A_of(inst)), f2 * gmax_of(inst)


def sel_stats(sims, method, r, e):
    e = C.strip_profile(e)
    e.update(V3.sel_metrics(sims, method, r, e["dg"], e["db"]))
    e["n_selection_instances"] = len(sims)
    return e


# ----------------------------------------------------------------------------------------------
# KM (a = c)
# ----------------------------------------------------------------------------------------------
def stage_km(cfg, sizes=None):
    sel = Entries(cfg.p("sel_km.json"), dict(method="V3.select_ramp_full cp_seq"))
    ev = Rows(cfg.p("eval_km.json"))
    for size in sizes or cfg.sizes_km:
        t0 = time.time()
        sims = [C.KMSim(i, st) for i, st in C.get_set(cfg.out, size, "selection", cfg.n_sel)]
        for r in cfg.rs:
            key = f"{size}|{r}"
            if sel.has(key):
                continue
            ts = time.time()
            e = sel_stats(sims, "cp_seq", r, V3.select_ramp_full(sims, "cp_seq", r))
            e["time_s"] = time.time() - ts
            sel.put(key, e)
            tlog(f"KM {size} r={r}: dg={e['dg']:.3f} db={e['db']:.3f} selP={e['sel_p_opt']:.4f} int={e['interior']} [{e['time_s']:.0f}s]")
        for inst, st in C.get_set(cfg.out, size, "test", cfg.n_test):
            sim = C.KMSim(inst, st)
            ev.add(r0_rows(size, inst["seed"], st, "a=c", 0))
            for r in cfg.rs:
                e = sel.get(f"{size}|{r}")
                row = dict(size=size, seed=inst["seed"], arm="a=c", r=r)
                if ev.has(row):
                    continue
                met = sim.metrics(sim.probs(C.ramp(e["dg"], e["db"], r), "seq"))
                ev.add(mrow(size, inst["seed"], "a=c", r, met, dg=e["dg"], db=e["db"]))
            ev.flush()
        tlog(f"KM {size} done [{time.time()-t0:.0f}s]")


# ----------------------------------------------------------------------------------------------
# (d) buntetotagos binaris
# ----------------------------------------------------------------------------------------------
def best_name(order, res, namef):
    return max(order, key=lambda f: res[namef(f)]["sel_p_opt"])


def ladder_1d(grid, down, up, evalf, namef, max_steps=3):
    order, res = list(grid), {}
    for f in order:
        res[namef(f)] = evalf(f)
    sd = su = 0
    while True:
        b = best_name(order, res, namef)
        if b == order[0] and sd < min(max_steps, len(down)):
            f = down[sd]
            sd += 1
            order.insert(0, f)
        elif b == order[-1] and su < min(max_steps, len(up)):
            f = up[su]
            su += 1
            order.append(f)
        else:
            break
        res[namef(f)] = evalf(f)
    b = best_name(order, res, namef)
    return b, order, res, dict(edge_lo=bool(b == order[0]), edge_hi=bool(b == order[-1]), steps_down=sd, steps_up=su)


def stage_penbin(cfg, sizes=None):
    sel = Entries(cfg.p("sel_penbin.json"), dict(method="select_ramp_full pen per lambda; lambda = argmax mean raw P(opt) on selection"))
    ev = Rows(cfg.p("eval_penbin.json"))
    for size in sizes or cfg.sizes_bin:
        t0 = time.time()
        selset = C.get_set(cfg.out, size, "selection", cfg.n_sel)
        bases = [(C.BinBase(i), i, st) for i, st in selset]
        for r in cfg.rs:
            key = f"{size}|{r}"
            if sel.has(key):
                continue
            ts = time.time()

            def evalf(f, r=r):
                sims = [b.sim(E.lam_value(i, f), st) for b, i, st in bases]
                return sel_stats(sims, "pen", r, V3.select_ramp_full(sims, "pen", r))

            b, order, res, flags = ladder_1d(E.LAM_FACTORS, BIN_DOWN, BIN_UP, evalf, E.lam_name)
            e = dict(res[E.lam_name(b)])
            e.update(lam_f=b, lam_name=E.lam_name(b), per_lambda=res, order=[E.lam_name(f) for f in order], flags=flags,
                     time_s=time.time() - ts)
            sel.put(key, e)
            tlog(f"(d) {size} r={r}: lam={e['lam_name']} dg={e['dg']:.3f} db={e['db']:.3f} selP={e['sel_p_opt']:.4f} "
                 f"int={e['interior']} edge={flags['edge_lo'] or flags['edge_hi']} [{e['time_s']:.0f}s]")
        for inst, st in C.get_set(cfg.out, size, "test", cfg.n_test):
            base = C.BinBase(inst)
            ev.add(r0_rows(size, inst["seed"], st, "d", base.nq))
            for r in cfg.rs:
                e = sel.get(f"{size}|{r}")
                if ev.has(dict(size=size, seed=inst["seed"], arm="d", r=r)):
                    continue
                sim = base.sim(E.lam_value(inst, e["lam_f"]), st)
                met = sim.metrics(sim.probs(C.ramp(e["dg"], e["db"], r)))
                ev.add(mrow(size, inst["seed"], "d", r, met, dg=e["dg"], db=e["db"], lam=e["lam_name"]))
            ev.flush()
        tlog(f"(d) {size} done [{time.time()-t0:.0f}s]")


# ----------------------------------------------------------------------------------------------
# (b) buntetotagos one-hot: teljes protokoll
# ----------------------------------------------------------------------------------------------
def fkey(f1, f2):
    return f"{f1}|{f2}"


def ladder_2d(F1, F2, evalf, down, up, max_steps=3):
    """F1 lehet [None] (1D). Visszaad: (f1,f2), res{(f1,f2): entry}, F1, F2, flags. Kiterjesztes: egesz sor/oszlop."""
    F1, F2 = list(F1), list(F2)
    res = {}
    for a in F1:
        for b in F2:
            res[(a, b)] = evalf(a, b)
    steps = {(ax, d): 0 for ax in (1, 2) for d in ("lo", "hi")}

    def best():
        return max(((a, b) for a in F1 for b in F2), key=lambda ab: res[ab]["sel_p_opt"])

    while True:
        bf = best()
        done = True
        for ax, F in ((1, F1), (2, F2)):
            if ax == 1 and F1 == [None]:
                continue
            v = bf[ax - 1]
            for d, edge, lst, ins in (("lo", F[0], down, 0), ("hi", F[-1], up, len(F))):
                if v == edge and steps[(ax, d)] < min(max_steps, len(lst)):
                    new = lst[steps[(ax, d)]]
                    steps[(ax, d)] += 1
                    F.insert(0, new) if d == "lo" else F.append(new)
                    for o in (F2 if ax == 1 else F1):
                        a, b = (new, o) if ax == 1 else (o, new)
                        res[(a, b)] = evalf(a, b)
                    done = False
                    break
            if not done:
                break
        if done:
            break
    bf = best()
    flags = dict(edge_f1=(F1 != [None]) and bool(bf[0] in (F1[0], F1[-1])), edge_f2=bool(bf[1] in (F2[0], F2[-1])),
                 steps={f"{k[0]}{k[1]}": v for k, v in steps.items()})
    return bf, res, F1, F2, flags


def eval_oh(cfg, ev, size, tag_entries, arm="b", r_get=None):
    """tag_entries: r -> entry (f1, f2, dg, db). Peldany-fo ciklus: egy bazis / teszt peldany."""
    for inst, st in C.get_set(cfg.out, size, "test", cfg.n_test):
        todo = [r for r in cfg.rs if not ev.has(dict(size=size, seed=inst["seed"], arm=arm, r=r)) and tag_entries.get(r)]
        if not todo and ev.has(dict(size=size, seed=inst["seed"], arm=arm, r=0)):
            continue
        base = C.OHBase(inst)
        ev.add(r0_rows(size, inst["seed"], st, arm, base.nq))
        for r in todo:
            e = tag_entries[r]
            l1, l2 = lams_oh(inst, e["f1"], e["f2"])
            sim = base.sim(l1, l2, st)
            met = sim.metrics(sim.probs(C.ramp(e["dg"], e["db"], r)))
            ev.add(mrow(size, inst["seed"], arm, r, met, dg=e["dg"], db=e["db"], f1=e["f1"], f2=e["f2"]))
        ev.flush()


def oh_entry_from(e):
    return dict(f1=e["f1"], f2=e["f2"], dg=e["dg"], db=e["db"])


def stage_penoh(cfg, sizes=None):
    sel = Entries(cfg.p("sel_penoh.json"), dict(method="c2f-ext ramp; lambda grid f1 (x A), f2 (x gmax); argmax mean raw P(opt) on selection"))
    ev = Rows(cfg.p("eval_penoh.json"))
    for size in sizes or cfg.sizes_oh:
        t0 = time.time()
        n = C.SIZES[size][0]
        bases = [(C.OHBase(i), i, st) for i, st in C.get_set(cfg.out, size, "selection", cfg.n_sel)]
        for r in cfg.rs:
            key = f"{size}|{r}"
            if sel.has(key):
                continue
            ts = time.time()

            def evalf(f1, f2, r=r):
                sims = [b.sim(*lams_oh(i, f1, f2), st) for b, i, st in bases]
                return sel_stats(sims, "pen", r, C.select_ramp_c2f_ext(sims, r))

            bf, res, F1, F2, flags = ladder_2d(OH_F if n > 0 else [None], OH_F, evalf, OH_DOWN, OH_UP)
            e = dict(res[bf])
            e.update(f1=bf[0], f2=bf[1], F1=F1, F2=F2, flags=flags, time_s=time.time() - ts,
                     per_lambda={fkey(*k): dict(v) for k, v in res.items()})
            sel.put(key, e)
            tlog(f"(b) {size} r={r}: f1={bf[0]} f2={bf[1]} dg={e['dg']:.3f} db={e['db']:.3f} selP={e['sel_p_opt']:.4f} "
                 f"int={e['interior']} edge={flags['edge_f1'] or flags['edge_f2']} [{e['time_s']:.0f}s]")
        eval_oh(cfg, ev, size, {r: oh_entry_from(sel.get(f"{size}|{r}")) for r in cfg.rs})
        tlog(f"(b) {size} done [{time.time()-t0:.0f}s]")


def stage_penoh16(cfg):
    """T2_4 szukitett: lambda helyi racskeresese a forras (T2_3) nyertesebol; c2f-ext rampa; 10 kivalaszto"""
    tgt, src = cfg.t16, cfg.s16
    srcsel = Entries(cfg.p("sel_penoh.json"))
    sel = Entries(cfg.p("sel_penoh16.json"), dict(method="local lambda search on the factor ladder from the source winner"))
    ev = Rows(cfg.p("eval_penoh16.json"))
    t0 = time.time()
    bases = [(C.OHBase(i), i, st) for i, st in C.get_set(cfg.out, tgt, "selection", cfg.n_sel)]
    for r in cfg.rs:
        key = f"{tgt}|{r}"
        if sel.has(key):
            continue
        s0 = srcsel.get(f"{src}|{r}")
        if s0 is None:
            tlog(f"(b16) {tgt} r={r}: nincs forras ({src}|{r}) a sel_penoh.json-ban")
            continue
        ts = time.time()
        cache = {}

        def evalf(a, b, r=r):
            if (a, b) not in cache:
                sims = [bs.sim(*lams_oh(i, LADDER16[a], LADDER16[b]), st) for bs, i, st in bases]
                cache[(a, b)] = sel_stats(sims, "pen", r, C.select_ramp_c2f_ext(sims, r))
            return cache[(a, b)]
        ctr = (LADDER16.index(s0["f1"]), LADDER16.index(s0["f2"]))
        moves, path, converged, final_reloc = 0, [ctr], False, False
        while True:
            nb = [(a, b) for a in range(ctr[0] - 1, ctr[0] + 2) for b in range(ctr[1] - 1, ctr[1] + 2)
                  if 0 <= a < len(LADDER16) and 0 <= b < len(LADDER16)]
            for ab in nb:
                evalf(*ab)
            top = max(evalf(*ab)["sel_p_opt"] for ab in nb)
            best = ctr if evalf(*ctr)["sel_p_opt"] >= top - 1e-15 else max(nb, key=lambda ab: evalf(*ab)["sel_p_opt"])
            if best == ctr:
                converged = True
                break
            if moves >= 3:          # 3 athelyezes utan: a legjobb kiertekelt pont (kornyezete nincs kiertekelve)
                ctr = best
                path.append(ctr)
                final_reloc = True
                break
            moves += 1
            ctr = best
            path.append(ctr)
        e = dict(evalf(*ctr))
        edge = bool(ctr[0] in (0, len(LADDER16) - 1) or ctr[1] in (0, len(LADDER16) - 1))
        e.update(f1=LADDER16[ctr[0]], f2=LADDER16[ctr[1]], start=[s0["f1"], s0["f2"]], moves=moves, converged=converged,
                 final_relocation=final_reloc, edge=edge, flags=dict(edge_f1=bool(ctr[0] in (0, len(LADDER16) - 1)),
                                                                     edge_f2=bool(ctr[1] in (0, len(LADDER16) - 1))),
                 path=[[LADDER16[a], LADDER16[b]] for a, b in path], time_s=time.time() - ts,
                 per_lambda={fkey(LADDER16[a], LADDER16[b]): dict(v) for (a, b), v in cache.items()})
        sel.put(key, e)
        tlog(f"(b16) {tgt} r={r}: f1={e['f1']} f2={e['f2']} moves={moves} conv={converged} dg={e['dg']:.3f} db={e['db']:.3f} "
             f"selP={e['sel_p_opt']:.4f} [{e['time_s']:.0f}s]")
    eval_oh(cfg, ev, tgt, {r: oh_entry_from(sel.get(f"{tgt}|{r}")) for r in cfg.rs if sel.get(f"{tgt}|{r}")})
    tlog(f"(b16) {tgt} done [{time.time()-t0:.0f}s]")


def stage_penoh20(cfg):
    """T4_4 szukitett: lambda rogzitve a T2_4 nyerteseibol, rampa csak helyi finomitas, 5 kivalaszto"""
    tgt, src = cfg.t20, cfg.s20
    srcsel = Entries(cfg.p("sel_penoh16.json"))
    sel = Entries(cfg.p("sel_penoh20.json"), dict(method="lambda fixed from the T2_4 winner; local ramp refinement around its ramp"))
    ev = Rows(cfg.p("eval_penoh20.json"))
    t0 = time.time()
    nsel = min(5, cfg.n_sel)
    bases = None
    for r in cfg.rs:
        key = f"{tgt}|{r}"
        if sel.has(key):
            continue
        s0 = srcsel.get(f"{src}|{r}")
        if s0 is None:
            tlog(f"(b20) {tgt} r={r}: nincs forras ({src}|{r}) a sel_penoh16.json-ban")
            continue
        if bases is None:
            bases = [(C.OHBase(i), i, st) for i, st in C.get_set(cfg.out, tgt, "selection", nsel)]
        ts = time.time()
        sims = [b.sim(*lams_oh(i, s0["f1"], s0["f2"]), st) for b, i, st in bases]
        e = sel_stats(sims, "pen", r, V3._select_ramp_local(sims, "pen", r, (s0["dg"], s0["db"])))
        e.update(f1=s0["f1"], f2=s0["f2"], start=[s0["dg"], s0["db"]], time_s=time.time() - ts)
        sel.put(key, e)
        tlog(f"(b20) {tgt} r={r}: f1={e['f1']} f2={e['f2']} dg={e['dg']:.3f} db={e['db']:.3f} selP={e['sel_p_opt']:.4f} "
             f"int={e['interior']} [{e['time_s']:.0f}s]")
    bases = None
    eval_oh(cfg, ev, tgt, {r: oh_entry_from(sel.get(f"{tgt}|{r}")) for r in cfg.rs if sel.get(f"{tgt}|{r}")})
    tlog(f"(b20) {tgt} done [{time.time()-t0:.0f}s]")


# ----------------------------------------------------------------------------------------------
# S5: levetkoztetett peldanyok; V6
# ----------------------------------------------------------------------------------------------
def stage_derived(cfg):
    km = Entries(cfg.p("sel_km.json"))
    oh = Entries(cfg.p("sel_penoh.json"))
    bn = Entries(cfg.p("sel_penbin.json"))
    ev = Rows(cfg.p("eval_derived.json"), dict(note="a felhasznalok nelkuli peldanyok (ugyanaz a beta, gamma, p); a forras meret hangolasaval"))
    for tgt, src in cfg.derived:
        t0 = time.time()
        dsize = f"{tgt}_der"
        for inst0, _ in C.get_set(cfg.out, tgt, "test", cfg.n_test):
            inst = C.derive_inst(inst0)
            st = C.exact_stats_full(inst)
            seed = inst["seed"]
            if all(ev.has(dict(size=dsize, seed=seed, arm=a, r=r)) for a in ("a=c", "b", "d") for r in cfg.rs):
                continue
            ksim, obase, bbase = C.KMSim(inst, st), C.OHBase(inst), C.BinBase(inst)
            ev.add(r0_rows(dsize, seed, st, "a=c", 0))
            ev.add(r0_rows(dsize, seed, st, "b", obase.nq))
            ev.add(r0_rows(dsize, seed, st, "d", bbase.nq))
            for r in cfg.rs:
                ek, eb, ed = km.get(f"{src}|{r}"), oh.get(f"{src}|{r}"), bn.get(f"{src}|{r}")
                if not (ek and eb and ed):
                    tlog(f"FIGYELEM derived {dsize} r={r}: hianyzo forras {src}|{r} (km={bool(ek)} b={bool(eb)} d={bool(ed)})")
                if ek:
                    met = ksim.metrics(ksim.probs(C.ramp(ek["dg"], ek["db"], r), "seq"))
                    ev.add(mrow(dsize, seed, "a=c", r, met, dg=ek["dg"], db=ek["db"]))
                if eb:
                    sim = obase.sim(None, eb["f2"] * gmax_of(inst), st)
                    met = sim.metrics(sim.probs(C.ramp(eb["dg"], eb["db"], r)))
                    ev.add(mrow(dsize, seed, "b", r, met, dg=eb["dg"], db=eb["db"], f1=None, f2=eb["f2"]))
                if ed:
                    sim = bbase.sim(E.lam_value(inst, ed["lam_f"]), st)
                    met = sim.metrics(sim.probs(C.ramp(ed["dg"], ed["db"], r)))
                    ev.add(mrow(dsize, seed, "d", r, met, dg=ed["dg"], db=ed["db"], lam=ed["lam_name"]))
            ev.flush()
        tlog(f"derived {dsize} (tuning {src}) done [{time.time()-t0:.0f}s]")


def stage_v6(cfg):
    """L4 one-hot (b): a valasztott lambda2-vel c2f-ext vs teljes racs (V3.select_ramp_full 'pen'), mindketto kozlese"""
    size = cfg.v6
    oh = Entries(cfg.p("sel_penoh.json"))
    sel = Entries(cfg.p("sel_v6.json"), dict(note="c2f-ext (a fo futas) vs teljes racs; csak kozles"))
    t0 = time.time()
    selset = C.get_set(cfg.out, size, "selection", cfg.n_sel)
    tests = C.get_set(cfg.out, size, "test", cfg.n_test)
    bsel = [(C.OHBase(i), i, st) for i, st in selset]
    btest = [(C.OHBase(i), i, st) for i, st in tests]
    for r in cfg.rs:
        key = f"{size}|{r}"
        e0 = oh.get(key)
        if e0 is None:
            tlog(f"FIGYELEM v6: hianyzo forras {key} a sel_penoh.json-ban")
        if sel.has(key) or e0 is None:
            continue
        ts = time.time()
        sims = [b.sim(*lams_oh(i, e0["f1"], e0["f2"]), st) for b, i, st in bsel]
        full = sel_stats(sims, "pen", r, V3.select_ramp_full(sims, "pen", r))
        out = dict(f1=e0["f1"], f2=e0["f2"], c2f=dict(dg=e0["dg"], db=e0["db"], e_rel=e0["e_rel"], sel_p_opt=e0["sel_p_opt"], interior=e0["interior"]),
                   full=dict(dg=full["dg"], db=full["db"], e_rel=full["e_rel"], sel_p_opt=full["sel_p_opt"], interior=full["interior"]))
        for tag in ("c2f", "full"):
            v = []
            for b, i, st in btest:
                sim = b.sim(*lams_oh(i, e0["f1"], e0["f2"]), st)
                v.append(sim.metrics(sim.probs(C.ramp(out[tag]["dg"], out[tag]["db"], r)))["p_opt"])
            out[tag]["test_p_opt"] = float(np.mean(v))
        out["time_s"] = time.time() - ts
        sel.put(key, out)
        tlog(f"V6 {size} r={r}: c2f ({out['c2f']['dg']:.3f},{out['c2f']['db']:.3f}) E={out['c2f']['e_rel']:.4f} test={out['c2f']['test_p_opt']:.4f} | "
             f"full ({out['full']['dg']:.3f},{out['full']['db']:.3f}) E={out['full']['e_rel']:.4f} test={out['full']['test_p_opt']:.4f}")
    tlog(f"V6 done [{time.time()-t0:.0f}s]")


# ----------------------------------------------------------------------------------------------
def run_quick():
    cfg = Cfg(out=os.path.join(C.HERE, "quick"), n_sel=2, n_test=2, rs=(1, 2))
    cfg.sizes_km = cfg.sizes_bin = cfg.sizes_oh = ["T2_3", "L4"]
    cfg.t16 = cfg.s16 = "T2_3"
    cfg.t20, cfg.s20 = "T2_3", "T2_3"
    cfg.derived = [("T2_3", "L4")]
    os.makedirs(cfg.out, exist_ok=True)
    tm = {}
    t = time.time()
    C.ensure_instances(cfg.out, ["T2_3", "L4"], cfg.n_sel, cfg.n_test)
    tm["instances"] = time.time() - t
    for name, fn in (("km", stage_km), ("pen-bin", stage_penbin), ("pen-oh", stage_penoh), ("pen-oh-16", stage_penoh16),
                     ("pen-oh-20", stage_penoh20), ("derived", stage_derived), ("v6", stage_v6)):
        t = time.time()
        fn(cfg)
        tm[name] = time.time() - t
        tlog(f"QUICK stage {name}: {tm[name]:.1f}s")
    C.save_json(cfg.p("timing.json"), tm)
    tlog("QUICK timings: " + ", ".join(f"{k} {v:.1f}s" for k, v in tm.items()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for f in ("instances", "km", "pen-bin", "pen-oh", "pen-oh-16", "pen-oh-20", "derived", "v6", "quick"):
        ap.add_argument("--" + f, action="store_true")
    ap.add_argument("--sizes", default=None)
    ap.add_argument("--out", default=C.HERE)
    ap.add_argument("--n-sel", type=int, default=10)
    ap.add_argument("--n-test", type=int, default=30)
    ap.add_argument("--rs", default="1,2,3,4,5,6")
    a = ap.parse_args()
    if a.quick:
        return run_quick()
    cfg = Cfg(a.out, a.n_sel, a.n_test, [int(x) for x in a.rs.split(",")])
    sizes = a.sizes.split(",") if a.sizes else None
    if a.instances:
        C.ensure_instances(cfg.out, sizes or ALL_SIZES, cfg.n_sel, cfg.n_test)
    if a.km:
        stage_km(cfg, sizes)
    if a.pen_bin:
        stage_penbin(cfg, sizes)
    if a.pen_oh:
        stage_penoh(cfg, sizes)
    if a.pen_oh_16:
        stage_penoh16(cfg)
    if a.pen_oh_20:
        stage_penoh20(cfg)
    if a.derived:
        stage_derived(cfg)
    if a.v6:
        stage_v6(cfg)


if __name__ == "__main__":
    main()
