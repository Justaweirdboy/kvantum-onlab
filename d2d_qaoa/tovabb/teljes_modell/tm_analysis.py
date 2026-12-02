"""tm_analysis.py -- a terv.md 2., 6., 7., 8. pontja szerinti elore rogzitett dontes szamitasa.

Csak olvassa az eval_*.json / sel_*.json / classical.json / instances.json (+ noisy_*.json) fajlokat;
kimenet: eredmenyek.json es tablak.md ugyanabba a mappaba (--dir).
"""
import sys
sys.dont_write_bytecode = True
import os, json, math, argparse
import numpy as np

RS = [1, 2, 3, 4, 5, 6]
B_RES = 10000
SEED = 12345
EPS = 1e-12
SIZES = {"T2_3": (2, 3), "T2_4": (2, 4), "T4_4": (4, 4), "L4": (0, 4), "L5": (0, 5), "L6": (0, 6)}
M = 2
NO = "nincs adat"
CLIPPED = [0]


def nq(size, enc):
    n, p = SIZES[size]
    return 2 * n + 3 * p if enc == "oh" else n + 2 * p


def nfeas(size):
    n, p = SIZES[size]
    return (M ** n) * ((M + 1) ** p)


# ------------------------------------------------------------------ betoltes
def jload(path):
    if not os.path.exists(path):
        return None
    try:
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return None


def load_rows(d, name):
    """eval fajl: fo mappa + runs_ohL; egyesites (size,seed,arm,r) szerint, duplikatum nelkul."""
    out, seen = [], set()
    for p in (os.path.join(d, name), os.path.join(d, "runs_ohL", name)):
        j = jload(p)
        if not j:
            continue
        for r in j.get("rows", []):
            k = (r["size"], r["seed"], r["arm"], r["r"])
            if k not in seen:
                seen.add(k)
                out.append(r)
    return out


def load_entries(d, name):
    out = {}
    for p in (os.path.join(d, name), os.path.join(d, "runs_ohL", name)):
        j = jload(p)
        if not j:
            continue
        for k, v in j.get("entries", {}).items():
            out.setdefault(k, v)
    return out


class Data:
    def __init__(self, d):
        self.d = d
        inst = jload(os.path.join(d, "instances.json"))
        self.test_seeds = {}
        if inst:
            for it in inst["instances"]:
                if it.get("role") == "test":
                    self.test_seeds.setdefault(it["size"], []).append(it["seed"])
        self.eval = {}
        for nm in ("km", "penbin", "penoh", "penoh16", "penoh20", "derived"):
            rows = load_rows(d, "eval_%s.json" % nm)
            self.eval[nm] = rows
        self.sel = {nm: load_entries(d, "sel_%s.json" % nm)
                    for nm in ("km", "penbin", "penoh", "penoh16", "penoh20", "derived", "v6")}
        self.classical = (jload(os.path.join(d, "classical.json")) or {}).get("rows", [])
        self.index = {}
        for nm, rows in self.eval.items():
            for r in rows:
                self.index.setdefault(nm, {})[(r["size"], r["arm"], r["seed"], r["r"])] = r
        # kozos index: (size, arm, seed, r) -> sor (a fo fajlok egyesitve)
        self.all = {}
        for nm in ("km", "penbin", "penoh", "penoh16", "penoh20"):
            for k, r in self.index.get(nm, {}).items():
                self.all.setdefault(k, r)

    def seeds(self, size):
        s = self.test_seeds.get(size)
        if s:
            return sorted(s)
        return sorted({k[2] for k in self.all if k[0] == size})

    def row(self, size, arm, seed, r, src=None):
        if src:
            return self.index.get(src, {}).get((size, arm, seed, r))
        return self.all.get((size, arm, seed, r))


def lg(x):
    x = np.asarray(x, float)
    CLIPPED[0] += int((x < EPS).sum())
    return np.log(np.maximum(x, EPS))


def pair_data(D, size, pen_arm, field="p_opt", rs=RS, km_src=None, pen_src=None, base_size=None):
    """Paros KM(a=c) / buntetotagos adatok a teszt peldanyokon; csak a teljes (minden r-ben meglevo) seedek.
    visszaad: dict(seeds, rs, km (N,R), pen (N,R), feas (N,R)) vagy None."""
    seeds = D.seeds(base_size or size)
    use_rs = []
    for r in rs:
        ok = [s for s in seeds if D.row(size, "a=c", s, r, km_src) and D.row(size, pen_arm, s, r, pen_src)]
        if ok:
            use_rs.append(r)
    if not use_rs:
        return None
    full = [s for s in seeds if all(D.row(size, "a=c", s, r, km_src) and D.row(size, pen_arm, s, r, pen_src) for r in use_rs)]
    if not full:
        return None
    km = np.array([[D.row(size, "a=c", s, r, km_src)[field] for r in use_rs] for s in full], float)
    pen = np.array([[D.row(size, pen_arm, s, r, pen_src)[field] for r in use_rs] for s in full], float)
    feas = np.array([[D.row(size, pen_arm, s, r, pen_src)["feasible"] for r in use_rs] for s in full], float)
    return dict(size=size, seeds=full, rs=use_rs, km=km, pen=pen, feas=feas, n_seeds_test=len(seeds))


# ------------------------------------------------------------------ bootstrap
def verdict(lo, hi):
    if lo > 1:
        return "NAGYOBB"
    if hi < 1:
        return "KISEBB"
    return "NEM DÖNTHETŐ"


def magnitude(rho):
    return "lényeges" if (rho >= 1.25 or rho <= 0.8) else "nem lényeges"


def curve_ell(pd_):
    """minden resample-re a (B,R) ℓ̄(r) gorbe: idx (B,N)."""
    L = lg(pd_["km"]) - lg(pd_["pen"])
    return lambda idx: L[idx].mean(axis=1) if idx is not None else L.mean(axis=0)


def curve_ratio(pd_):
    km, pen = pd_["km"], pd_["pen"]

    def f(idx):
        if idx is None:
            return np.log(np.maximum(km.mean(axis=0), EPS)) - np.log(np.maximum(pen.mean(axis=0), EPS))
        return np.log(np.maximum(km[idx].mean(axis=1), EPS)) - np.log(np.maximum(pen[idx].mean(axis=1), EPS))
    return f


def compare(T, Ls, ws, curve=curve_ell, shiftT=0.0, shiftL=0.0, B=B_RES, seed=SEED):
    """T: pair_data; Ls: list pair_data; ws: sulyok. Δ_r = ℓ̄_T(r) − Σ w ℓ̄_L(r); Δ = atlag_r. Kozos r-ek."""
    sets = [T] + list(Ls)
    common = [r for r in RS if all(r in s["rs"] for s in sets)]
    if not common:
        return None
    cur = []
    for s in sets:
        sel = [s["rs"].index(r) for r in common]
        f = curve(s)
        cur.append((f, sel, len(s["seeds"])))
    rng = np.random.default_rng(seed)
    idxs = [rng.integers(0, n, size=(B, n)) for (_, _, n) in cur]
    pts = [f(None)[sel] for (f, sel, n) in cur]
    boots = [f(ix)[:, sel] for (f, sel, n), ix in zip(cur, idxs)]
    dr_pt = pts[0] - sum(w * p for w, p in zip(ws, pts[1:])) - (shiftT - shiftL)
    dr_b = boots[0] - sum(w * b for w, b in zip(ws, boots[1:])) - (shiftT - shiftL)
    delta_pt = float(dr_pt.mean())
    delta_b = dr_b.mean(axis=1)
    lo, hi = np.percentile(delta_b, [2.5, 97.5])
    rho = math.exp(delta_pt)
    rlo, rhi = math.exp(lo), math.exp(hi)
    drlo, drhi = np.percentile(dr_b, [2.5, 97.5], axis=0)
    return dict(rs=common, partial=len(common) < 6, delta=delta_pt, delta_ci=[float(lo), float(hi)],
                rho=rho, rho_ci=[rlo, rhi], verdict=verdict(rlo, rhi), magnitude=magnitude(rho),
                n=[len(s["seeds"]) for s in sets],
                per_r=dict(l_T=[float(v) for v in pts[0]],
                           l_L=[float(sum(w * p[i] for w, p in zip(ws, pts[1:]))) for i in range(len(common))],
                           delta=[float(v) for v in dr_pt], lo=[float(v) for v in drlo], hi=[float(v) for v in drhi]))


def enc_verdict(vs):
    if len(vs) < 3 or any(v is None for v in vs):
        return NO
    if sum(v == "NAGYOBB" for v in vs) >= 2 and not any(v == "KISEBB" for v in vs):
        return "NAGYOBB"
    if sum(v == "KISEBB" for v in vs) >= 2 and not any(v == "NAGYOBB" for v in vs):
        return "KISEBB"
    return "VEGYES"


def cmp_summary(c):
    if c is None:
        return None
    return {k: c[k] for k in ("rs", "partial", "delta", "delta_ci", "rho", "rho_ci", "verdict", "magnitude", "n")}


# ------------------------------------------------------------------ szamitasok
D1_PAIRS = [("T2_3", "L4"), ("T2_4", "L5"), ("T4_4", "L6")]


def run_primary(D, res):
    """D1, D2 + S1 + S2 + S4."""
    cache = {}

    def pdat(size, enc):
        k = (size, enc)
        if k not in cache:
            cache[k] = pair_data(D, size, "d" if enc == "bin" else "b")
        return cache[k]

    out = dict(D1=dict(pairs={}), D2=None, S1=dict(D1={}, D2=None), S2=dict(D1={}, D2=None), S4=dict(D1={}, D2=None))
    vs, vs1 = [], []
    for T, L in D1_PAIRS:
        t, l = pdat(T, "bin"), pdat(L, "bin")
        key = "%s_vs_%s" % (T, L)
        if t is None or l is None:
            out["D1"]["pairs"][key] = None
            vs.append(None); vs1.append(None)
            continue
        c = compare(t, [l], [1.0])
        sh_t = math.log(2 ** nq(T, "bin") / nfeas(T)); sh_l = math.log(2 ** nq(L, "bin") / nfeas(L))
        c1 = compare(t, [l], [1.0], shiftT=sh_t, shiftL=sh_l)
        c2 = compare(t, [l], [1.0], curve=curve_ratio)
        out["D1"]["pairs"][key] = cmp_summary(c)
        out["D1"]["pairs"][key]["per_r"] = c["per_r"]
        out["S1"]["D1"][key] = cmp_summary(c1); out["S1"]["D1"][key]["shift"] = [sh_t, sh_l]
        out["S2"]["D1"][key] = cmp_summary(c2)
        vs.append(c["verdict"]); vs1.append(c1["verdict"])
    out["D1"]["encoding"] = enc_verdict(vs)
    out["S1"]["D1_encoding"] = enc_verdict(vs1)
    # D2
    t, l4, l5 = pdat("T2_3", "oh"), pdat("L4", "oh"), pdat("L5", "oh")
    if None not in (t, l4, l5):
        ws = [2 / 3, 1 / 3]
        c = compare(t, [l4, l5], ws)
        sh_t = math.log(2 ** nq("T2_3", "oh") / nfeas("T2_3"))
        sh_l = sum(w * math.log(2 ** nq(s, "oh") / nfeas(s)) for w, s in zip(ws, ("L4", "L5")))
        c1 = compare(t, [l4, l5], ws, shiftT=sh_t, shiftL=sh_l)
        c2 = compare(t, [l4, l5], ws, curve=curve_ratio)
        out["D2"] = cmp_summary(c); out["D2"]["per_r"] = c["per_r"]
        out["S1"]["D2"] = cmp_summary(c1); out["S1"]["D2"]["shift"] = [sh_t, sh_l]
        out["S2"]["D2"] = cmp_summary(c2)
    res.update(out)
    res["_pairs"] = {"%s|%s" % k: (None if v is None else dict(rs=v["rs"], n=len(v["seeds"]), n_test=v["n_seeds_test"]))
                     for k, v in cache.items()}
    return cache


def run_means(D):
    """Szint x kar x r atlagok (P(opt), feasible, post), r=0 is."""
    out = {}
    for size in SIZES:
        seeds = D.seeds(size)
        for arm in ("a=c", "d", "b"):
            for r in [0] + RS:
                rows = [D.row(size, arm, s, r) for s in seeds]
                rows = [x for x in rows if x]
                if not rows:
                    continue
                out.setdefault(size, {}).setdefault(arm, {})[str(r)] = dict(
                    n=len(rows), n_test=len(seeds),
                    p_opt=float(np.mean([x["p_opt"] for x in rows])),
                    feasible=float(np.mean([x["feasible"] for x in rows])),
                    post=float(np.mean([x["post"] for x in rows])))
    return out


def run_s3(cache):
    out = {}
    for (size, enc), pdx in cache.items():
        if pdx is None:
            continue
        post = pair_data(DATA, size, "d" if enc == "bin" else "b", field="post")
        if post is None:
            continue
        rows = {}
        for i, r in enumerate(post["rs"]):
            mk, mp = post["km"][:, i].mean(), post["pen"][:, i].mean()
            rows[str(r)] = dict(post_km=float(mk), post_pen=float(mp), ratio=float(mk / mp) if mp > 0 else None,
                                valid_pen=float(post["feas"][:, i].mean()), n=len(post["seeds"]))
        out["%s|%s" % (size, enc)] = rows
    return out


def run_s5(D):
    out = {}
    rows = D.eval["derived"]
    dsizes = sorted({r["size"] for r in rows})
    for ds in dsizes:
        base = ds[:-4] if ds.endswith("_der") else ds
        for enc, arm in (("bin", "d"), ("oh", "b")):
            seeds = D.seeds(base)
            use = [r for r in RS if any(D.row(ds, "a=c", s, r, "derived") for s in seeds)]
            vals, per_r = [], []
            good = []
            for s in seeds:
                ok = True; lt = []; ld = []
                for r in use:
                    a, b_ = D.row(base, "a=c", s, r), D.row(base, arm, s, r)
                    c_, d_ = D.row(ds, "a=c", s, r, "derived"), D.row(ds, arm, s, r, "derived")
                    if not (a and b_ and c_ and d_):
                        ok = False; break
                    lt.append(float(lg(a["p_opt"]) - lg(b_["p_opt"]))); ld.append(float(lg(c_["p_opt"]) - lg(d_["p_opt"])))
                if ok and use:
                    good.append(s); vals.append(np.array(lt) - np.array(ld))
            key = "%s|%s" % (ds, enc)
            if not good:
                out[key] = None
                continue
            V = np.array(vals)  # (N,R)
            s_i = V.mean(axis=1)
            rng = np.random.default_rng(SEED)
            idx = rng.integers(0, len(s_i), size=(B_RES, len(s_i)))
            bm = s_i[idx].mean(axis=1)
            lo, hi = np.percentile(bm, [2.5, 97.5])
            out[key] = dict(n=len(good), rs=use, mean_diff=float(s_i.mean()), ci=[float(lo), float(hi)],
                            rho=math.exp(float(s_i.mean())), rho_ci=[math.exp(lo), math.exp(hi)],
                            per_r=[float(v) for v in V.mean(axis=0)],
                            interpretation=("a teljes modell ℓ-je kisebb (rosszabb KM-előny), mint a levetkőztetetté" if hi < 0 else
                                            "a teljes modell ℓ-je nagyobb" if lo > 0 else "nem dönthető"))
    return out


def run_s6(D, cache):
    out = {}
    for nm in ("penoh16", "penoh20"):
        rows = D.eval[nm]
        for size in sorted({r["size"] for r in rows}):
            seeds = D.seeds(size)
            pdx = pair_data(D, size, "b", pen_src=nm)
            if pdx is None:
                out["%s|%s" % (nm, size)] = None
                continue
            km, pen = pdx["km"], pdx["pen"]
            L = lg(km) - lg(pen)
            out["%s|%s" % (nm, size)] = dict(
                rs=pdx["rs"], n=len(pdx["seeds"]), l_bar=[float(v) for v in L.mean(axis=0)],
                R=[float(a / b) if b > 0 else None for a, b in zip(km.mean(axis=0), pen.mean(axis=0))],
                valid=[float(v) for v in pdx["feas"].mean(axis=0)])
    for s in ("L4", "L5"):
        pdx = cache.get((s, "oh"))
        if pdx:
            L = lg(pdx["km"]) - lg(pdx["pen"])
            out["ref|%s" % s] = dict(rs=pdx["rs"], n=len(pdx["seeds"]), l_bar=[float(v) for v in L.mean(axis=0)],
                                     R=[float(a / b) if b > 0 else None for a, b in zip(pdx["km"].mean(axis=0), pdx["pen"].mean(axis=0))],
                                     valid=[float(v) for v in pdx["feas"].mean(axis=0)])
    return out


def run_classical(D, means):
    out = {}
    for size in SIZES:
        seeds = set(D.seeds(size))
        rows = [x for x in D.classical if x["size"] == size and (not seeds or x["seed"] in seeds)]
        if not rows:
            continue
        mean = lambda k: float(np.mean([float(x[k]) for x in rows]))
        q6 = {a: means.get(size, {}).get(a, {}).get("6", {}).get("p_opt") for a in ("a=c", "d", "b")}
        out[size] = dict(n=len(rows), uniform=mean("p_uniform"), greedy_opt=mean("greedy_optimal"),
                         greedy1opt_opt=mean("greedy_1opt_optimal"), onept_random=mean("p_1opt_random_start"),
                         sa_hit=mean("sa_hit_rate"), qaoa_r6=q6,
                         qaoa_best_r6=max([v for v in q6.values() if v is not None], default=None))
    return out


def run_v6(D):
    ent = D.sel["v6"]
    out = {}
    for k, v in ent.items():
        out[k] = v
    return out


def run_sel(D):
    """S4 valasztott parameterek."""
    out = {}
    for nm, ent in D.sel.items():
        if nm == "v6":
            continue
        rows = {}
        for k, v in ent.items():
            fl = v.get("flags") or {}
            edge = {kk: vv for kk, vv in fl.items() if kk.startswith("edge_")}
            rows[k] = dict(dg=v.get("dg"), db=v.get("db"), interior=v.get("interior"),
                           f=v.get("lam_f"), lam_name=v.get("lam_name"), f1=v.get("f1"), f2=v.get("f2"),
                           edge=edge, converged=v.get("converged"), moves=v.get("moves"),
                           sel_p_opt=v.get("sel_p_opt"), n_sel=v.get("n_selection_instances"))
        out[nm] = rows
    return out


# ------------------------------------------------------------------ zajos
def find_rows(o):
    if isinstance(o, list):
        if o and all(isinstance(x, dict) for x in o) and any("fam" in x for x in o):
            return [x for x in o if "fam" in x]
        for x in o:
            r = find_rows(x)
            if r:
                return r
    elif isinstance(o, dict):
        for v in o.values():
            r = find_rows(v)
            if r:
                return r
    return []


def find_chosen(o):
    if isinstance(o, dict):
        for k, v in o.items():
            if isinstance(k, str) and ("chosen" in k.lower() or "choice" in k.lower()):
                return v
        for v in o.values():
            r = find_chosen(v)
            if r is not None:
                return r
    return None


def parse_chosen(ch):
    """{'c':3,'d':4} / {'r_c':..,'r_d':..} / {'c':{'r':3}} -> dict fam->r, vagy {}."""
    out = {}
    if not isinstance(ch, dict):
        return out
    for fam in ("c", "d"):
        for k in (fam, "r_" + fam, "r" + fam, "fam_" + fam, "depth_" + fam):
            if k in ch:
                v = ch[k]
                if isinstance(v, dict):
                    v = v.get("r", v.get("depth"))
                if isinstance(v, (int, float)):
                    out[fam] = int(v)
                    break
    return out


def run_noisy(D):
    res = {}
    data = {}
    for model in ("T2_3", "L4"):
        j = jload(os.path.join(D.d, "noisy_%s.json" % model))
        if j is None:
            continue
        rows = find_rows(j)
        if not rows:
            continue
        data[model] = (rows, find_chosen(j))
    if not data:
        return None
    for model, (rows, chrec) in data.items():
        chosen = parse_chosen(chrec)
        src = "rekord"
        sel = [x for x in rows if x.get("role") == "selection"]
        for fam in ("c", "d"):
            if fam not in chosen:
                rs = sorted({x["r"] for x in sel if x["fam"] == fam})
                if rs:
                    best = max(rs, key=lambda r: (np.mean([x["p_opt_raw"] for x in sel if x["fam"] == fam and x["r"] == r]), -r))
                    chosen[fam] = int(best); src = "számolt a kiválasztó sorokból"
        test = [x for x in rows if x.get("role") == "test"]
        info = dict(chosen=chosen, chosen_source=src, chosen_record=chrec)
        P = {}
        for fam in ("c", "d"):
            if fam in chosen:
                P[fam] = {x["seed"]: x for x in test if x["fam"] == fam and x["r"] == chosen[fam]}
        info["test_means"] = {}
        for fam, dd in P.items():
            if dd:
                info["test_means"][fam] = dict(
                    r=chosen[fam], n=len(dd),
                    p_raw=float(np.mean([x["p_opt_raw"] for x in dd.values()])),
                    p_post=float(np.mean([x["p_opt_post"] for x in dd.values()])) if all("p_opt_post" in x for x in dd.values()) else None,
                    valid=float(np.mean([float(x["valid"]) for x in dd.values()])) if all("valid" in x for x in dd.values()) else None,
                    ideal=float(np.mean([x["ideal_p_opt"] for x in dd.values()])) if all("ideal_p_opt" in x for x in dd.values()) else None)
        anchor = {x["seed"]: x for x in test if x["fam"] == "c" and x["r"] == 3}
        if anchor:
            info["anchor_c_r3"] = dict(n=len(anchor), p_raw=float(np.mean([x["p_opt_raw"] for x in anchor.values()])))
        if "c" in P and "d" in P:
            common = sorted(set(P["c"]) & set(P["d"]))
            if common:
                pc = np.array([P["c"][s]["p_opt_raw"] for s in common], float)
                pd_ = np.array([P["d"][s]["p_opt_raw"] for s in common], float)
                diff = pc - pd_
                rng = np.random.default_rng(SEED)
                idx = rng.integers(0, len(diff), size=(B_RES, len(diff)))
                bm = diff[idx].mean(axis=1)
                lo, hi = np.percentile(bm, [2.5, 97.5])
                info.update(n_pairs=len(common), delta_zaj=float(diff.mean()), delta_zaj_ci=[float(lo), float(hi)],
                            mean_ratio=float(pc.mean() / pd_.mean()) if pd_.mean() > 0 else None,
                            ell=[float(v) for v in (lg(pc) - lg(pd_))])
        res[model] = info
    if "T2_3" in res and "L4" in res and "ell" in res["T2_3"] and "ell" in res["L4"]:
        a, b = np.array(res["T2_3"]["ell"]), np.array(res["L4"]["ell"])
        rng = np.random.default_rng(SEED)
        ia = rng.integers(0, len(a), size=(B_RES, len(a))); ib = rng.integers(0, len(b), size=(B_RES, len(b)))
        bd = a[ia].mean(axis=1) - b[ib].mean(axis=1)
        lo, hi = np.percentile(bd, [2.5, 97.5])
        dl = float(a.mean() - b.mean())
        res["rho_zaj"] = dict(delta=dl, rho=math.exp(dl), rho_ci=[math.exp(lo), math.exp(hi)],
                              verdict=verdict(math.exp(lo), math.exp(hi)), magnitude=magnitude(math.exp(dl)))
    t = res.get("T2_3", {})
    if "delta_zaj" in t and t.get("mean_ratio") is not None:
        t["hardware_sketch"] = dict(
            delta_ge_1pt=bool(t["delta_zaj"] >= 0.01), ci_lo_pos=bool(t["delta_zaj_ci"][0] > 0),
            ratio_ge_1_2=bool(t["mean_ratio"] >= 1.2),
            met=bool(t["delta_zaj"] >= 0.01 and t["delta_zaj_ci"][0] > 0 and t["mean_ratio"] >= 1.2))
    for v in res.values():
        if isinstance(v, dict):
            v.pop("ell", None)
    return res


# ------------------------------------------------------------------ markdown
def f2(x, d=2):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "–"
    return ("%.*f" % (d, x)).replace(".", ",")


def pct(x):
    return "–" if x is None else f2(100 * x) + " %"


def rat(x):
    return "–" if x is None else f2(x)


def table(head, rows):
    s = "| " + " | ".join(head) + " |\n|" + "|".join("---" for _ in head) + "|\n"
    for r in rows:
        s += "| " + " | ".join(str(c) for c in r) + " |\n"
    return s + "\n"


def cmp_line(c):
    if c is None:
        return [NO] * 6
    part = " (részleges: r=%s)" % ",".join(map(str, c["rs"])) if c["partial"] else ""
    return [f2(c["delta"], 3), rat(c["rho"]), "[%s; %s]" % (rat(c["rho_ci"][0]), rat(c["rho_ci"][1])),
            c["verdict"], c["magnitude"], "n=" + "/".join(map(str, c["n"])) + part]


def write_md(res, path):
    md = ["# Teljes modell: eredménytáblák (tm_analysis.py)\n\n"]
    d1, d2 = res["D1"], res["D2"]
    md.append("## Döntés (előregisztrált)\n\n")
    rows = []
    for k, c in d1["pairs"].items():
        rows.append(["D1 " + k.replace("_vs_", " ↔ ")] + cmp_line(c))
    rows.append(["D2 T2_3 ↔ L4/L5 interp."] + cmp_line(d2))
    md.append(table(["összehasonlítás", "Δ", "ρ", "95% CI", "ítélet", "nagyság", "minta"], rows))
    md.append("**D1 (bináris) kódolási ítélet:** %s  \n**D2 (one-hot) ítélet:** %s\n\n" %
              (d1["encoding"], d2["verdict"] if d2 else NO))

    # 1. atlagok
    md.append("## Átlagok méretenként, karonként, mélységenként (teszt példányok)\n\n")
    names = {"a=c": "KM (a=c)", "d": "bináris büntetőtagos (d)", "b": "one-hot büntetőtagos (b)"}
    rows = []
    for size, arms in res["means"].items():
        for arm, rr in arms.items():
            for r, v in sorted(rr.items(), key=lambda kv: int(kv[0])):
                rows.append([size, names[arm], r, v["n"], pct(v["p_opt"]), pct(v["feasible"]), pct(v["post"])])
    md.append(table(["méret", "kar", "r", "n", "P(opt)", "érvényes arány", "P(opt ∣ érv.)"], rows) if rows else NO + "\n\n")

    # 2. ℓ, D1/D2 per-r
    md.append("## S4: mélységenkénti ℓ̄ és Δ_r (D1, D2)\n\n")
    rows = []
    for k, c in list(d1["pairs"].items()) + [("D2 T2_3 ↔ interp", d2)]:
        if not c:
            rows.append([k, NO, "", "", "", ""]); continue
        pr = c["per_r"]
        for i, r in enumerate(c["rs"]):
            rows.append([k, r, f2(pr["l_T"][i], 3), f2(pr["l_L"][i], 3), f2(pr["delta"][i], 3),
                         "[%s; %s]" % (f2(pr["lo"][i], 3), f2(pr["hi"][i], 3))])
    md.append(table(["összehasonlítás", "r", "ℓ̄_T", "ℓ̄_L", "Δ_r", "95% CI"], rows))

    # S1
    md.append("## S1: kombinatorikusan normált (ℓ* = ℓ − ln(2^q/n_feas))\n\n")
    rows = []
    for k, c in res["S1"]["D1"].items():
        rows.append(["D1 " + k.replace("_vs_", " ↔ ")] + cmp_line(c) + [("eltolás T/L: %s / %s" % (f2(c["shift"][0], 3), f2(c["shift"][1], 3)) if c else "")])
    c = res["S1"]["D2"]
    rows.append(["D2"] + cmp_line(c) + [("eltolás T/L: %s / %s" % (f2(c["shift"][0], 3), f2(c["shift"][1], 3)) if c else "")])
    md.append(table(["összehasonlítás", "Δ*", "ρ*", "95% CI", "ítélet", "nagyság", "minta", "eltolás"], rows))
    md.append("Kódolási ítélet (D1, normált): %s\n\n" % res["S1"]["D1_encoding"])

    # S2
    md.append("## S2: átlagos P(opt) aránya (R(r) = átlag P_KM / átlag P_pen)\n\n")
    rows = []
    for k, c in res["S2"]["D1"].items():
        rows.append(["D1 " + k.replace("_vs_", " ↔ ")] + cmp_line(c))
    rows.append(["D2"] + cmp_line(res["S2"]["D2"]))
    md.append(table(["összehasonlítás", "Δ_átl", "ρ_átl", "95% CI", "ítélet", "nagyság", "minta"], rows))
    rows = []
    for size, arms in res["means"].items():
        for arm, enc in (("d", "bin"), ("b", "oh")):
            if arm in arms and "a=c" in arms:
                for r in [str(x) for x in [0] + RS]:
                    if r in arms[arm] and r in arms["a=c"] and arms[arm][r]["p_opt"] > 0:
                        rows.append([size, enc, r, rat(arms["a=c"][r]["p_opt"] / arms[arm][r]["p_opt"])])
    md.append("R(r) méretenként (r=0: kombinatorikus 2^q/n_feas):\n\n")
    md.append(table(["méret", "kódolás", "r", "R(r)"], rows) if rows else NO + "\n\n")

    # S3
    md.append("## S3: utószűrt P(opt ∣ érv.) arány, érvényes arány\n\n")
    rows = []
    for k, rr in res["S3"].items():
        for r, v in rr.items():
            rows.append([k.replace("|", " / "), r, pct(v["post_km"]), pct(v["post_pen"]), rat(v["ratio"]), pct(v["valid_pen"]), v["n"]])
    md.append(table(["méret / kódolás", "r", "P_KM(opt ∣ érv.)", "P_pen(opt ∣ érv.)", "hányados", "érvényes arány (pen)", "n"], rows) if rows else NO + "\n\n")

    # S4 valasztott
    md.append("## S4b: választott λ és rámpa (kiválasztó példányok)\n\n")
    names2 = {"km": "KM", "penbin": "(d) bináris", "penoh": "(b) one-hot", "penoh16": "(b) 16q", "penoh20": "(b) 20q", "derived": "derived"}
    rows = []
    for nm, ent in res["S4_sel"].items():
        for k, v in sorted(ent.items(), key=lambda kv: (kv[0].split("|")[0], int(kv[0].split("|")[1]) if kv[0].split("|")[1].isdigit() else 0)):
            lam = v["lam_name"] or ("f1=%s, f2=%s" % (v["f1"], v["f2"]) if v["f2"] is not None or v["f1"] is not None else "–")
            edge = ",".join(k2 for k2, v2 in v["edge"].items() if v2) or "–"
            rows.append([names2.get(nm, nm), k.replace("|", " r="), lam, f2(v["dg"], 3), f2(v["db"], 3),
                         "igen" if v["interior"] else ("nem" if v["interior"] is not None else "–"), edge])
    md.append(table(["kar", "méret r", "λ (f / f1,f2)", "Δγ", "Δβ", "belső", "él-jelzők"], rows) if rows else NO + "\n\n")

    # S5
    md.append("## S5: levetkőztetett példányok (ℓ_T − ℓ_D, r-átlag, páros bootstrap)\n\n")
    rows = []
    for k, v in res["S5"].items():
        a, b = k.split("|")
        rows.append([a, "bináris" if b == "bin" else "one-hot"] + (
            [NO] * 5 if v is None else [v["n"], f2(v["mean_diff"], 3), "[%s; %s]" % (f2(v["ci"][0], 3), f2(v["ci"][1], 3)),
                                        rat(v["rho"]), v["interpretation"]]))
    md.append(table(["derived méret", "kódolás", "n", "átl. ℓ_T−ℓ_D", "95% CI", "e^diff", "megjegyzés"], rows) if rows else NO + "\n\n")

    # S6
    md.append("## S6: one-hot 16q / 20q (leíró, ítélet nélkül) az L4, L5 mellett\n\n")
    rows = []
    for k, v in res["S6"].items():
        if v is None:
            rows.append([k, NO, "", "", ""]); continue
        for i, r in enumerate(v["rs"]):
            rows.append([k.replace("|", " / "), r, f2(v["l_bar"][i], 3), rat(v["R"][i]), pct(v["valid"][i])])
    md.append(table(["forrás / méret", "r", "ℓ̄(r)", "R(r)", "érvényes arány"], rows) if rows else NO + "\n\n")

    # klasszikus
    md.append("## Klasszikus mérce (teszt példányok átlaga)\n\n")
    rows = []
    for size, v in res["classical"].items():
        q = v["qaoa_r6"]
        rows.append([size, v["n"], pct(v["uniform"]), pct(v["greedy_opt"]), pct(v["greedy1opt_opt"]), pct(v["onept_random"]),
                     pct(v["sa_hit"]), pct(q.get("a=c")), pct(q.get("d")), pct(q.get("b")), pct(v["qaoa_best_r6"])])
    md.append(table(["méret", "n", "egyenletes érv. P", "mohó opt.", "mohó+1-opt opt.", "1-opt véletlen kezdésből", "SA találat/újraind.",
                     "KM r=6", "bin pen r=6", "one-hot pen r=6", "legjobb QAOA r=6"], rows) if rows else NO + "\n\n")

    # V6
    md.append("## V6: L4 one-hot, c2f-ext vs teljes rács (csak közlés)\n\n")
    rows = []
    for k, v in sorted(res["V6"].items(), key=lambda kv: kv[0]):
        for tag in ("c2f", "full"):
            e = v.get(tag, {})
            rows.append([k.replace("|", " r="), tag, v.get("f1"), v.get("f2"), f2(e.get("dg"), 3), f2(e.get("db"), 3),
                         f2(e.get("e_rel"), 4), pct(e.get("sel_p_opt")), pct(e.get("test_p_opt"))])
    md.append(table(["méret r", "rács", "f1", "f2", "Δγ", "Δβ", "e_rel", "kiv. P(opt)", "teszt P(opt)"], rows) if rows else NO + "\n\n")

    # zajos
    md.append("## Zajos M1 (terv 8.)\n\n")
    nz = res.get("noisy")
    if not nz:
        md.append(NO + "\n\n")
    else:
        rows = []
        for model in ("T2_3", "L4"):
            v = nz.get(model)
            if not v:
                rows.append([model, NO] + [""] * 8); continue
            tm = v["test_means"]
            rows.append([model, "c r=%s, d r=%s (%s)" % (v["chosen"].get("c"), v["chosen"].get("d"), v["chosen_source"]),
                         pct(tm.get("c", {}).get("p_raw")), pct(tm.get("d", {}).get("p_raw")),
                         f2(100 * v["delta_zaj"]) + " pont" if "delta_zaj" in v else NO,
                         "[%s; %s]" % (f2(100 * v["delta_zaj_ci"][0]), f2(100 * v["delta_zaj_ci"][1])) if "delta_zaj" in v else "",
                         rat(v.get("mean_ratio")), v.get("n_pairs", ""),
                         pct(tm.get("c", {}).get("p_post")), pct(tm.get("d", {}).get("p_post"))])
        md.append(table(["modell", "választott mélység", "P_c", "P_d", "Δ_zaj", "95% CI (pont)", "átlagok aránya", "n", "P_c post", "P_d post"], rows))
        if "rho_zaj" in nz:
            r_ = nz["rho_zaj"]
            md.append("ρ_zaj = %s, 95%% CI [%s; %s], ítélet: %s (%s)\n\n" % (rat(r_["rho"]), rat(r_["rho_ci"][0]), rat(r_["rho_ci"][1]), r_["verdict"], r_["magnitude"]))
        hs = nz.get("T2_3", {}).get("hardware_sketch")
        if hs:
            md.append("Hardverpróba-vázlat küszöbe (T2_3): Δ_zaj ≥ +1,00 pont: %s; CI alsó > 0: %s; arány ≥ 1,20: %s → **%s**\n\n" %
                      (hs["delta_ge_1pt"], hs["ci_lo_pos"], hs["ratio_ge_1_2"], "TELJESÜL" if hs["met"] else "nem teljesül"))
    md.append("\n_Megjegyzés: ℓ-számításnál a P < 1e-12 értékek 1e-12-re vágva (vágott értékek száma: %d)._\n" % res["meta"]["clipped"])
    with open(path, "w", encoding="utf-8") as f:
        f.write("".join(md))


def main():
    global DATA
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=os.path.dirname(os.path.abspath(__file__)))
    a = ap.parse_args()
    d = os.path.abspath(a.dir)
    DATA = Data(d)
    res = dict(meta=dict(dir=d, bootstrap=B_RES, seed=SEED))
    cache = run_primary(DATA, res)
    res["means"] = run_means(DATA)
    res["S3"] = run_s3(cache)
    res.pop("S4", None)
    res["S4_sel"] = run_sel(DATA)
    res["S5"] = run_s5(DATA)
    res["S6"] = run_s6(DATA, cache)
    res["classical"] = run_classical(DATA, res["means"])
    res["V6"] = run_v6(DATA)
    res["noisy"] = run_noisy(DATA)
    res["meta"]["clipped"] = CLIPPED[0]
    with open(os.path.join(d, "eredmenyek.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    write_md(res, os.path.join(d, "tablak.md"))
    print("D1:", {k: (v["verdict"] if v else NO) for k, v in res["D1"]["pairs"].items()}, res["D1"]["encoding"])
    print("D2:", res["D2"]["verdict"] if res["D2"] else NO)
    print("irva:", os.path.join(d, "eredmenyek.json"), os.path.join(d, "tablak.md"))


DATA = None
if __name__ == "__main__":
    main()
