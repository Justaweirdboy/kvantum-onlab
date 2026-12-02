"""Regiszterszintu javitas a MEGLEVO ibm_kingston mintakon (gepido nelkul, hardver/IBM hivas nelkul).
Futtatas:  .venv\\Scripts\\python.exe hullam1\\javitas\\javitas.py
Kimenet: javitas_eredmeny.json, javitas_tablak.md (a tablak), javitas.log (stdout).
Minden P(opt) a LOVESENKENTI, az OSSZES lovesre vetitve. A veletlen kitoltesek (R1, kontroll) PONTOS varhato ertekkel
szamolnak (felsorolas), nem mintavetelezessel; veletlen csak a bootstrapben van (rogzitett mag)."""
import json, os, glob, math, zlib, itertools
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))          # d2d_qaoa
BASE_SEED = 20261126
NBOOT = 2000
P, M, S3 = 4, 2, 3

RUNS = [
    ("H4", "results_hw3", "submit_20261119_163012", "result_J4_notwirl12__*.json"),
    ("H5", "results_hw4", "submit_20261120_140428", "result_*.json"),
    ("H6", "results_hw5", "submit_20261124_150528", "result_*.json"),
    ("H7", "results_hw6", "submit_20261125_180758", "result_*.json"),
]
RULES = ["R0", "R1", "R2", "R2b", "R3", "R3W", "R2c", "R0LS", "R1LS", "R2LS"]
NMAIN = 7                                              # a fo tablak oszlopai: R0..R2c
LSI = [7, 8, 9]
NR = len(RULES)

# ---------------------------------------------------------------- koltseg, 1-opt (masolva: run_ibm_hw2.assignment_cost, lib.ls_table)
def assignment_cost(inst, a):
    p, m = inst["p"], inst["m"]
    beta, gamma = np.array(inst["beta"]), np.array(inst["gamma"])
    c = 0.0
    for k in range(p):
        if a[k] == m:
            c += gamma[k]
            continue
        for l in range(p):
            if l != k and a[l] == a[k]:
                c += beta[k, l, a[k]]
    return c

def ls_table(C):
    """Best-improvement 1-opt minden kezdobol (lib.ls_table masolata). final[idx] = a helyi minimum indexe."""
    p, s = C.ndim, C.shape[0]
    N = C.size
    idx = np.arange(N).reshape(C.shape)
    best = C.copy(); nxt = idx.copy()
    strides = [s ** (p - 1 - k) for k in range(p)]
    for k in range(p):
        ak = np.arange(s).reshape([s if a == k else 1 for a in range(p)])
        for j in range(s):
            cand = np.broadcast_to(np.take(C, [j], axis=k), C.shape)
            tgt = idx + (j - ak) * strides[k]
            upd = cand < best - 1e-12
            best = np.where(upd, cand, best); nxt = np.where(upd, tgt, nxt)
    nxt = nxt.ravel(); final = nxt.copy()
    while True:
        f2 = nxt[final]
        if not (f2 != final).any():
            break
        final = f2
    return final

# ---------------------------------------------------------------- kimenetek (4096 = 8^4: regiszterenkent 3 bites maszk)
POP = np.array([bin(x).count("1") for x in range(8)])
OUT = np.array(list(itertools.product(range(8), repeat=4)))           # idx = m0*512 + m1*64 + m2*8 + m3 (reg 0 a leglassabb)
OUT_W = POP[OUT]                                                      # (4096,4) Hamming-suly
OUT_BAD = OUT_W != 1
OUT_NBAD = OUT_BAD.sum(1)
OUT_VAL = np.where(OUT_W == 1, np.log2(np.maximum(OUT, 1)).astype(int), -1)   # opcio-index ha ervenyes
OUT_BADMASK = (OUT_BAD * (1 << np.arange(4))).sum(1)                  # bit k = a k. regiszter hibas

def counts_vec(counts):
    n = np.zeros(4096)
    for key, c in counts.items():
        b = key.replace(" ", "")[::-1]
        ms = [sum(int(b[k * S3 + j]) << j for j in range(S3)) for k in range(P)]
        n[ms[0] * 512 + ms[1] * 64 + ms[2] * 8 + ms[3]] += c
    return n

class InstTab:
    def __init__(self, inst):
        self.inst = inst
        C = np.zeros((3,) * 4)
        for a in itertools.product(range(3), repeat=4):
            C[a] = assignment_cost(inst, a)
        self.C = C; self.c = C.ravel()
        self.is_opt = (self.c <= self.c.min() + 1e-9)
        assert abs(self.c.min() - inst["opt"]) < 1e-9 and self.is_opt.sum() == inst["n_opt"], inst["seed"]
        self.hitLS = self.is_opt[ls_table(C)].astype(float)
        self.opt = self.is_opt.astype(float)
        self.T = []
        for k in range(4):
            T = np.zeros((81, 81))
            for s in range(81):
                a = list(np.unravel_index(s, (3,) * 4))
                cs = []
                for j in range(3):
                    b = a.copy(); b[k] = j; cs.append(C[tuple(b)])
                cs = np.array(cs); best = np.where(cs <= cs.min() + 1e-9)[0]
                for j in best:
                    b = a.copy(); b[k] = j; T[s, np.ravel_multi_index(b, (3,) * 4)] = 1.0 / len(best)
            self.T.append(T)
        self.TR = {}                                                  # R2c: a legjobb valasz csak a 2 jelolt kozul
        for k in range(4):
            for mk in (3, 5, 6):
                T = np.zeros((81, 81)); cand = [j for j in range(3) if mk >> j & 1]
                for s in range(81):
                    a = list(np.unravel_index(s, (3,) * 4)); cs = []
                    for j in cand:
                        b = a.copy(); b[k] = j; cs.append(C[tuple(b)])
                    cs = np.array(cs); best = [cand[i] for i in np.where(cs <= cs.min() + 1e-9)[0]]
                    for j in best:
                        b = a.copy(); b[k] = j; T[s, np.ravel_multi_index(b, (3,) * 4)] = 1.0 / len(best)
                self.TR[(k, mk)] = T
        self.PF = {}
        for F in range(16):
            Mx = np.eye(81)
            for k in range(4):
                if F >> k & 1:
                    Mx = Mx @ self.T[k]
            self.PF[F] = Mx
        self.ls_uniform = float(self.hitLS.mean()); self.opt_uniform = float(self.opt.mean())
        self.cache = {}

    def hit(self, base, tv, mode, dec=None):
        """Lovesenkenti P(opt) minden 4096 kimenetre. mode: 'meas' (mert jo regiszterek) | 'ctrl' (jo regiszterek egyenletes
        ervenyes ertek, ugyanaz a hibas-mintazat). dec: dec[k][maszk] = ML-dekodolt opcio a 2-es suly regiszterekre (R3)."""
        A = np.ones((4096, 4, 3))
        for k in range(4):
            if mode == "meas":
                ok = OUT_W[:, k] == 1
                A[ok, k, :] = 0.0
                A[ok, k, OUT_VAL[ok, k]] = 1.0
        Fm = OUT_BADMASK.copy()
        if dec is not None:                                        # R3: a 2-es suly regiszter fix, dekodolt ertek
            for k in range(4):
                for mk in (3, 5, 6):
                    sel = OUT[:, k] == mk
                    A[sel, k, :] = 0.0; A[sel, k, dec[k][mk]] = 1.0
                    Fm = np.where(sel, Fm & ~(1 << k), Fm)
        if base == "R0":
            used = OUT_NBAD == 0
        elif base in ("R2", "R2c", "R3"):
            used = OUT_NBAD <= 1
        else:
            used = np.ones(4096, bool)
        if base == "R0":
            Fm = np.zeros(4096, int)
        den = A.sum(2).prod(1)
        tvv = self.opt if tv == "opt" else self.hitLS
        out = np.zeros(4096)
        for F in range(16):
            sel = used & (Fm == F)
            if not sel.any():
                continue
            h = (tvv if base == "R1" else self.PF[F] @ tvv).reshape(3, 3, 3, 3)
            v = np.einsum("ia,ib,ic,id,abcd->i", A[sel, 0], A[sel, 1], A[sel, 2], A[sel, 3], h)
            out[sel] = v / den[sel]
        if base == "R2c":
            for k in range(4):
                for mk in (3, 5, 6):
                    sel = used & (OUT_NBAD == 1) & (OUT[:, k] == mk)
                    if not sel.any():
                        continue
                    h = (self.TR[(k, mk)] @ tvv).reshape(3, 3, 3, 3)
                    v = np.einsum("ia,ib,ic,id,abcd->i", A[sel, 0], A[sel, 1], A[sel, 2], A[sel, 3], h)
                    out[sel] = v / den[sel]
        return out

    def tables(self, dec_spam, dec_w):
        """(R, 4096) a meas es ctrl szabalyokra."""
        key = "base"
        if key not in self.cache:
            spec = [("R0", "opt"), ("R1", "opt"), ("R2", "opt"), ("R2b", "opt")]
            lsspec = [("R0", "ls"), ("R1", "ls"), ("R2", "ls")]
            self.cache[key] = {m: [self.hit(b, t, m) for b, t in spec] for m in ("meas", "ctrl")}
            self.cache["ls"] = {m: [self.hit(b, t, m) for b, t in lsspec] for m in ("meas", "ctrl")}
        res = {}
        for m in ("meas", "ctrl"):
            r3 = self.hit("R3", "opt", m, dec_spam)
            r3w = self.hit("R3", "opt", m, dec_w) if dec_w is not None else np.full(4096, np.nan)
            r2c = self.hit("R2c", "opt", m)
            res[m] = np.array(self.cache[key][m] + [r3, r3w, r2c] + self.cache["ls"][m])
        return res

# ---------------------------------------------------------------- ML dekodolas (aszimmetrikus 0->1 / 1->0 rata fizikai qubitenkent)
def make_dec(rates, meas_phys):
    """rates: {phys: (p01,p10)}. A 2-es suly regiszter (a,b egyesek): a=igaz es b 0->1 hiba  vs  b=igaz es a 0->1 hiba.
    L_a ~ (1-p10_a) p01_b ;  L_b ~ (1-p10_b) p01_a (a harmadik, 0 qubit tenyezoje kozos)."""
    dec = []
    for k in range(4):
        d = {}
        for mk in (3, 5, 6):
            a, b = [j for j in range(3) if mk >> j & 1]
            ra, rb = rates[meas_phys[k * 3 + a]], rates[meas_phys[k * 3 + b]]
            La = (1 - ra[1]) * rb[0]; Lb = (1 - rb[1]) * ra[0]
            d[mk] = a if La >= Lb else b
        dec.append(d)
    return dec

# ---------------------------------------------------------------- statisztika
def boot_stat(units, seed_label, nboot=NBOOT):
    """units: lista; egy unit = [(n_vec, H(RxN)), ...] (egy peldany ket aramkore is lehet). stat = mean_units sum H @ n/S.
    Peldany-bootstrap + loves-bootstrap (multinomial), rogzitett mag. Visszaad: pont, (lo,hi), t-CI (lo,hi), per-unit ertekek."""
    rng = np.random.default_rng((BASE_SEED + zlib.crc32(seed_label.encode())) % (2 ** 32))
    R = units[0][0][1].shape[0]
    vals = np.array([sum(H @ (n / n.sum()) for n, H in u) for u in units])        # (U,R)
    pt = vals.mean(0)
    U = len(units)
    out = np.zeros((nboot, R))
    ps = [[(n / n.sum(), int(n.sum()), H) for n, H in u] for u in units]
    for b in range(nboot):
        pick = rng.integers(0, U, U)
        acc = np.zeros(R)
        for i in pick:
            for p_, S, H in ps[i]:
                acc += H @ (rng.multinomial(S, p_) / S)
        out[b] = acc / U
    lo, hi = np.percentile(out, [2.5, 97.5], axis=0)
    if U > 1:
        se = vals.std(0, ddof=1) / math.sqrt(U); tq = stats.t.ppf(0.975, U - 1)
        tlo, thi = pt - tq * se, pt + tq * se
    else:
        tlo = thi = np.full(R, np.nan)
    return pt, (lo, hi), (tlo, thi), vals

def pct(x, d=1):
    return "n/a" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{100 * x:.{d}f}"

def ci_s(pt, lo, hi, d=1):
    return "n/a" if math.isnan(pt) else f"{100 * pt:+.{d}f} [{100 * lo:+.{d}f}; {100 * hi:+.{d}f}]"

# ---------------------------------------------------------------- betoltes
def load_all():
    circuits = []; runinfo = {}
    for label, d, sub, pat in RUNS:
        meta = json.load(open(os.path.join(ROOT, d, "hw", "package_meta.json")))
        rd = os.path.join(ROOT, d, "hw", "runs", sub)
        files = sorted(glob.glob(os.path.join(rd, pat)))
        assert len(files) == 1, files
        res = json.load(open(files[0]))
        rates = {int(q): (v["p01"], v["p10"]) for q, v in res["spam_rates"].items()}
        runinfo[label] = dict(file=os.path.basename(files[0]), job=res["job_id"], options=res["options"], rates=rates,
                              instances=meta["instances"])
        for c in res["circuits"]:
            circuits.append(dict(run=label, name=c["name"], kind=c["kind"], config=c["config"], r=c["r"], seed=c["seed"],
                                 cz=c["cz"], meas_phys=c["meas_phys"], n=counts_vec(c["counts"]), spam_bits=c["spam_bits"],
                                 reg_weights=c["metrics"]["reg_weights"]))
    return circuits, runinfo

def w_p01_estimates(circs, rates):
    """p01 effektiv W-only aramkorokbol: q = (1-p10)/3 + 2/3 p01  ->  p01 = 1.5 q - (1-p10)/2 (a SPAM p10-zel)."""
    acc = {}
    for c in circs:
        if c["config"] != "w_only":
            continue
        n = c["n"]; S = n.sum()
        for i in range(12):
            k, j = divmod(i, 3)
            q = float((n * ((OUT[:, k] >> j) & 1)).sum() / S)
            ph = c["meas_phys"][i]
            acc.setdefault(ph, []).append(q)
    if not acc:
        return None
    out = {}
    for ph, (p01, p10) in rates.items():
        q = float(np.mean(acc[ph]))
        out[ph] = (max(1.5 * q - (1 - p10) / 2, 1e-4), p10)
    return out

def main():
    circuits, runinfo = load_all()
    log = []
    def P_(*a):
        s = " ".join(str(x) for x in a); print(s); log.append(s)
    W = {}
    # ---- W-alapu ratabecsles futasonkent
    for label in runinfo:
        rc = [c for c in circuits if c["run"] == label]
        runinfo[label]["rates_w"] = w_p01_estimates(rc, runinfo[label]["rates"])
    tabs = {}
    for label, ri in runinfo.items():
        for key, inst in ri["instances"].items():
            if not key.startswith("12q"):
                continue
            tabs[(label, inst["seed"])] = InstTab(inst)
    # ---- aramkoronkenti tablak
    for c in circuits:
        ri = runinfo[c["run"]]
        c["has_inst"] = c["seed"] is not None and c["kind"] != "spam"
        if not c["has_inst"]:
            continue
        tab = tabs[(c["run"], c["seed"])]
        ds = make_dec(ri["rates"], c["meas_phys"])
        dw = make_dec(ri["rates_w"], c["meas_phys"]) if ri["rates_w"] else None
        t = tab.tables(ds, dw)
        c["H"] = t
        c["hit_ls_uniform"] = tab.ls_uniform; c["hit_opt_uniform"] = tab.opt_uniform
        # ellenorzes: R0 meas = nyers P(opt)
        S = c["n"].sum()
        c["p"] = {m: t[m] @ (c["n"] / S) for m in ("meas", "ctrl")}
    # ---- ellenorzes a run-script metrikaival
    chk = 0.0
    for label, d, sub, pat in RUNS:
        res = json.load(open(glob.glob(os.path.join(ROOT, d, "hw", "runs", sub, pat))[0]))
        for rc in res["circuits"]:
            if rc["kind"] == "spam" or rc["seed"] is None:
                continue
            c = next(x for x in circuits if x["run"] == label and x["name"] == rc["name"])
            chk = max(chk, abs(c["p"]["meas"][0] - rc["metrics"]["p_opt_raw"]))
    P_("ellenorzes: max |R0 - run-script p_opt_raw| =", f"{chk:.2e}")
    assert chk < 1e-9
    # kontroll-ellenorzes: R1 kontroll = n_opt/81 mindenhol
    for c in circuits[:200]:
        if c.get("has_inst"):
            tab = tabs[(c["run"], c["seed"])]
            assert abs(c["p"]["ctrl"][1] - tab.opt_uniform) < 1e-9
    P_("ellenorzes: R1 kontroll = n_opt/81 (egyenletes) rendben")

    # ---------------------------------------------------------------- 1. SZINDROMAK
    synd = {}
    def synd_of(c):
        n = c["n"]; S = n.sum(); w = OUT_W
        n0 = float((n * (w == 0).sum(1)).sum() / S); n2 = float((n * (w == 2).sum(1)).sum() / S)
        n3 = float((n * (w == 3).sum(1)).sum() / S); n1 = float((n * (w == 1).sum(1)).sum() / S)
        dist = [float(n[OUT_NBAD == b].sum() / S) for b in range(5)]
        one = OUT_NBAD == 1
        typ = [float(n[one & (w == t).any(1)].sum() / S) for t in (0, 2, 3)]   # egyetlen hibas regiszter tipusa
        v = [c["reg_weights"][k][1] for k in range(4)]
        ind = [float(np.prod(v)), float(sum((1 - v[k]) * np.prod([v[l] for l in range(4) if l != k]) for k in range(4)))]
        ind.append(1 - ind[0] - ind[1])
        bad = [(n * OUT_BAD[:, k]).sum() / S for k in range(4)]
        phis = []
        for k in range(4):
            for l in range(k + 1, 4):
                pkl = (n * (OUT_BAD[:, k] & OUT_BAD[:, l])).sum() / S
                den = math.sqrt(bad[k] * (1 - bad[k]) * bad[l] * (1 - bad[l]))
                phis.append((pkl - bad[k] * bad[l]) / den if den > 0 else 0.0)
        return dict(r000=n0, r1=n1, r2=n2, r111=n3, nbad_dist=dist, one_bad=dist[1], one_type_000_w2_111=typ,
                    indep_p0_p1_pge2=ind, phi_mean=float(np.mean(phis)), cz=c["cz"])
    for c in circuits:
        if c["kind"] != "spam":
            c["synd"] = synd_of(c)

    # csoportok (run, config, r)
    groups = {}
    for c in circuits:
        if c["kind"] == "spam":
            continue
        groups.setdefault((c["run"], c["config"], c["r"]), []).append(c)
    gname = lambda g: f"{g[0]} {g[1]} r{g[2]}"
    order = sorted(groups, key=lambda g: (g[0], g[1] != "cp_seq", g[1], g[2]))
    md = []
    md.append("### T1. Szindroma-eloszlas (atlag a peldanyokon; regiszterek/lovestarsag; %-ban a lovesek aranya)\n")
    md.append("| futas/konfig | n | CZ | #000 | #2-es | #111 | #1-es (jo) | 0 hibas %| 1 hibas % | >=2 hibas % | 1 hibas tipus: 000/2-es/111 (az osszes loves %-a) |")
    md.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for g in order:
        cs = groups[g]; sy = [c["synd"] for c in cs]; f = lambda k: np.mean([s[k] for s in sy])
        d = np.mean([s["nbad_dist"] for s in sy], axis=0); ty = np.mean([s["one_bad"] and s["one_type_000_w2_111"] for s in sy], axis=0)
        md.append(f"| {gname(g)} | {len(cs)} | {np.mean([c['cz'] for c in cs]):.0f} | {f('r000'):.2f} | {f('r2'):.2f} | {f('r111'):.2f} | {f('r1'):.2f} | "
                  f"{100*d[0]:.1f} | {100*d[1]:.1f} | {100*d[2:].sum():.1f} | {100*ty[0]:.1f}/{100*ty[1]:.1f}/{100*ty[2]:.1f} |")
    md.append("")
    md.append("### T5. Hozamplafon: mert vs fuggetlen-regiszter feltevesbol szamolt arany (a mert reg-sulyokbol, aramkoronkent, atlag)\n")
    md.append("| futas/konfig | mert 0 hibas % | fugg. 0 hibas % | mert 1 hibas % | fugg. 1 hibas % | mert <=1 hibas % (hasznalhato) | fugg. <=1 % | pairwise phi (hibas-jelzok) |")
    md.append("|---|---|---|---|---|---|---|---|")
    ceil = {}
    for g in order:
        sy = [c["synd"] for c in groups[g]]
        d = np.mean([s["nbad_dist"] for s in sy], axis=0); ind = np.mean([s["indep_p0_p1_pge2"] for s in sy], axis=0)
        md.append(f"| {gname(g)} | {100*d[0]:.1f} | {100*ind[0]:.1f} | {100*d[1]:.1f} | {100*ind[1]:.1f} | {100*(d[0]+d[1]):.1f} | "
                  f"{100*(ind[0]+ind[1]):.1f} | {np.mean([s['phi_mean'] for s in sy]):+.3f} |")
        ceil[gname(g)] = dict(meas=[float(x) for x in d], indep=[float(x) for x in ind])
    md.append("")

    # ---------------------------------------------------------------- R3 dekodolas pontossaga az onehot SPAM aramkorokon
    md.append("### T6. ML-dekodolas pontossaga ismert egy-forro (spam12_onehot*) aramkorokon (2-es suly regiszterek, az igaz jelolt benne)\n")
    md.append("| futas | 2-es suly reg. (db) | az igaz jelolt benne % | SPAM-ML helyes % | W-korrigalt ML helyes % | fix 'kisebbik index' helyes % |")
    md.append("|---|---|---|---|---|---|")
    deccc = {}
    for label, d, sub, pat in RUNS:
        res = json.load(open(glob.glob(os.path.join(ROOT, d, "hw", "runs", sub, pat))[0]))
        ri = runinfo[label]; tot = inn = okS = okW = okF = 0.0
        for rc in res["circuits"]:
            if not rc["name"].startswith("spam12_onehot"):
                continue
            j = int(rc["name"][-1]); n = counts_vec(rc["counts"])
            ds = make_dec(ri["rates"], rc["meas_phys"]); dw = make_dec(ri["rates_w"], rc["meas_phys"]) if ri["rates_w"] else None
            for k in range(4):
                for mk in (3, 5, 6):
                    cnt = n[OUT[:, k] == mk].sum(); tot += cnt
                    if mk >> j & 1:
                        inn += cnt
                        okS += cnt * (ds[k][mk] == j)
                        okW += cnt * ((dw[k][mk] == j) if dw else 0)
                        okF += cnt * (min(x for x in range(3) if mk >> x & 1) == j)
        md.append(f"| {label} | {tot:.0f} | {100*inn/tot:.1f} | {100*okS/inn:.1f} | {('%.1f' % (100*okW/inn)) if ri['rates_w'] else 'n/a'} | {100*okF/inn:.1f} |")
        deccc[label] = dict(n_w2=tot, truth_in=inn / tot, acc_spam=okS / inn, acc_w=(okW / inn if ri["rates_w"] else None), acc_fixed=okF / inn)
    md.append("")

    # ---------------------------------------------------------------- 2-4. TABLAK
    def has_hits(g):
        return all(c.get("has_inst") for c in groups[g])
    hgroups = [g for g in order if has_hits(g)]
    results = {}
    t_main = ["### T2. Lovesenkenti P(opt) % (az osszes lovesre vetitve), peldanyatlag. R0 utoszuro; R1 veletlen kitoltes; R2 csak 1 hibas reg, feltetelesen legjobb; R2b 2-4 hibas is, koordinatankenti legjobb; R3/R3W: 2-es suly reg ML-dekodolas (SPAM / SPAM+W rata), 000/111: R2; csak <=1 hibas loves; R2c: egy hibas reg, feltetelesen legjobb csak a 2 jelolt (2-es suly) kozul, 000/111: R2\n",
              "| futas/konfig | n | valid % | R0 | R1 | R2 | R2b | R3 | R3W | R2c | LS-egyenletes (1-opt, veletlen start) |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    t_ctrl = ["### T3. (i) kontroll: ugyanaz a hibas-regiszter-mintazat, a jo regiszterekbe egyenletes veletlen ervenyes ertek (pontos varhato ertek), P(opt) %\n",
              "| futas/konfig | R0 | R1 | R2 | R2b | R3 | R3W | R2c |", "|---|---|---|---|---|---|---|---|"]
    t_exc = ["### T4. QAOA-tobblet = mert javitott - (i) kontroll, szazalekpont, [95% CI: peldany+loves bootstrap, rogzitett mag] (t-CI zarojelben, ha n>1); +nyert peldany/n\n",
             "| futas/konfig | n | R0 | R1 | R2 | R2b | R3 | R3W | R2c |", "|---|---|---|---|---|---|---|---|---|"]
    t_ls = ["### T7. 1-opt folytatassal (javitas -> 1-opt), P(opt) %: mert | (i) kontroll | tobblet [CI]; kozos nevezo: LS-egyenletes\n",
            "| futas/konfig | n | LS-egyenletes | R0+LS mert | R1+LS mert | R2+LS mert | R0+LS kontr | R1+LS kontr | R2+LS kontr | tobblet R0+LS | tobblet R1+LS | tobblet R2+LS |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for g in hgroups:
        cs = groups[g]
        units = [[(c["n"], np.vstack([c["H"]["meas"], c["H"]["ctrl"], c["H"]["meas"] - c["H"]["ctrl"]]))] for c in cs]
        pt, (lo, hi), (tlo, thi), vals = boot_stat(units, "grp|" + gname(g))
        # (3*NR) : meas, ctrl, exc
        mea, ctr, exc = pt[:NR], pt[NR:2 * NR], pt[2 * NR:]
        perinst_exc = vals[:, 2 * NR:]
        wins = (perinst_exc > 1e-12).sum(0)
        lsu = np.mean([c["hit_ls_uniform"] for c in cs]); valid = np.mean([c["synd"]["nbad_dist"][0] for c in cs])
        results[gname(g)] = dict(n=len(cs), seeds=[c["seed"] for c in cs], valid=float(valid), ls_uniform=float(lsu),
                                 opt_uniform=float(np.mean([c["hit_opt_uniform"] for c in cs])),
                                 cz=float(np.mean([c["cz"] for c in cs])),
                                 rules=RULES,
                                 meas=mea.tolist(), ctrl=ctr.tolist(), excess=exc.tolist(),
                                 excess_boot_ci=[lo[2 * NR:].tolist(), hi[2 * NR:].tolist()],
                                 excess_t_ci=[tlo[2 * NR:].tolist(), thi[2 * NR:].tolist()],
                                 meas_boot_ci=[lo[:NR].tolist(), hi[:NR].tolist()],
                                 wins=wins.tolist(),
                                 per_instance=dict(meas=vals[:, :NR].tolist(), ctrl=vals[:, NR:2 * NR].tolist()))
        r = lambda i: pct(mea[i], 2 if mea[i] < 0.05 else 1)
        t_main.append(f"| {gname(g)} | {len(cs)} | {100*valid:.1f} | " + " | ".join(r(i) for i in range(NMAIN)) + f" | {100*lsu:.1f} |")
        t_ctrl.append(f"| {gname(g)} | " + " | ".join(pct(ctr[i], 2 if ctr[i] < 0.05 else 1) for i in range(NMAIN)) + " |")
        def exc_cell(i):
            if math.isnan(mea[i]):
                return "n/a"
            s = ci_s(exc[i], lo[2 * NR + i], hi[2 * NR + i])
            if len(cs) > 1:
                s += f" ({100*tlo[2*NR+i]:+.1f}; {100*thi[2*NR+i]:+.1f})"
            return s + f" {wins[i]}/{len(cs)}"
        t_exc.append(f"| {gname(g)} | {len(cs)} | " + " | ".join(exc_cell(i) for i in range(NMAIN)) + " |")
        def ls_exc(i):
            return ci_s(exc[i], lo[2 * NR + i], hi[2 * NR + i])
        t_ls.append(f"| {gname(g)} | {len(cs)} | {100*lsu:.1f} | " + " | ".join(pct(mea[i]) for i in LSI) + " | " +
                    " | ".join(pct(ctr[i]) for i in LSI) + " | " + " | ".join(ls_exc(i) for i in LSI) + " |")
    md += t_main + [""] + t_ctrl + [""] + t_exc + [""] + t_ls + [""]

    # ---- T10: a javitott (serult) lovesek felteteles P(opt)-ja: (szabaly - R0) / javitott lovesek aranya, mert vs kontroll
    t_dam = ["### T10. Csak a JAVITOTT (serult) lovesek: P(opt | javitott loves) % = (szabaly - R0)/javitott arany; mert | (i) kontroll | kulonbseg [peldany-t-CI]. Javitott arany: R1 = 1-valid, R2/R3 = pontosan 1 hibas. Referencia: P(opt | ervenyes) = R0/valid\n",
             "| futas/konfig | n | javitott arany R1 / R2,R3 % | P(opt\\|ervenyes) | R1: mert | kontr | diff | R2: mert | kontr | diff | R3: mert | kontr | diff |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    dam = {}
    for g in hgroups:
        cs = groups[g]; gn = gname(g)
        res_g = results[gn]; pm = np.array(res_g["per_instance"]["meas"]); pc_ = np.array(res_g["per_instance"]["ctrl"])
        nb = np.array([c["synd"]["nbad_dist"] for c in cs]); valid_i = nb[:, 0]; one_i = nb[:, 1]
        fr = {1: 1 - valid_i, 2: one_i, 4: one_i}
        cells = []; rec = {}
        for ri_, nm_ in ((1, "R1"), (2, "R2"), (4, "R3")):
            m_ = (pm[:, ri_] - pm[:, 0]) / fr[ri_]; c_ = (pc_[:, ri_] - pc_[:, 0]) / fr[ri_]; d_ = m_ - c_
            if len(cs) > 1:
                se = d_.std(ddof=1) / math.sqrt(len(cs)); tq = stats.t.ppf(0.975, len(cs) - 1)
                ci = f"{100*d_.mean():+.1f} [{100*(d_.mean()-tq*se):+.1f}; {100*(d_.mean()+tq*se):+.1f}]"
            else:
                ci = f"{100*d_.mean():+.1f}"
            cells += [f"{100*m_.mean():.1f}", f"{100*c_.mean():.1f}", ci]
            rec[nm_] = dict(meas=float(m_.mean()), ctrl=float(c_.mean()), diff=float(d_.mean()))
        pv = float(np.mean(pm[:, 0] / valid_i))
        t_dam.append(f"| {gn} | {len(cs)} | {100*(1-valid_i).mean():.0f} / {100*one_i.mean():.0f} | {100*pv:.1f} | " + " | ".join(cells) + " |")
        dam[gn] = dict(rec, p_opt_valid=pv, frac_damaged=float((1 - valid_i).mean()), frac_one_bad=float(one_i.mean()))
    md += t_dam + [""]
    # ---- T11: netto QAOA-tobblet = (KM tobblet) - (csak-W / gamma=0 tobblet), azonos peldanyokon
    t_net = ["### T11. Netto QAOA-tobblet: a tobblet (T4) minusz ugyanazon peldanyok csak-W (illetve gamma=0) tobblete, szazalekpont; [95% peldany-bootstrap] (t-CI) (peldany-szintu, loves-bootstrap nelkul)\n",
             "| futas | minta | n | R0 | R1 | R2 | R2b | R3 | R2c |", "|---|---|---|---|---|---|---|---|---|"]
    net = {}
    rngn = np.random.default_rng(BASE_SEED + 7)
    for run in ("H4", "H5", "H6"):
        for ref in ("w_only", "gamma0_cp_seq"):
            gref = [g for g in hgroups if g[0] == run and g[1] == ref]
            if not gref:
                continue
            rr = results[gname(gref[0])]
            ex_ref = {sd: np.array(rr["per_instance"]["meas"][i]) - np.array(rr["per_instance"]["ctrl"][i]) for i, sd in enumerate(rr["seeds"])}
            for g in hgroups:
                if g[0] != run or g[1] in ("w_only", "gamma0_cp_seq", "wrong_cp_seq"):
                    continue
                if ref == "gamma0_cp_seq" and not (g[1] == "cp_seq" and g[2] == 1):
                    continue                                        # gamma=0 csak r=1; osszehasonlitas a KM r=1-gyel
                gr = results[gname(g)]
                dd = []
                for i, sd in enumerate(gr["seeds"]):
                    if sd in ex_ref:
                        dd.append((np.array(gr["per_instance"]["meas"][i]) - np.array(gr["per_instance"]["ctrl"][i]) - ex_ref[sd])[[0, 1, 2, 3, 4, 6]])
                if len(dd) < 2:
                    continue
                dd = np.array(dd); u = len(dd)
                bs = np.array([dd[rngn.integers(0, u, u)].mean(0) for _ in range(NBOOT)])
                lo_, hi_ = np.percentile(bs, [2.5, 97.5], axis=0)
                se = dd.std(0, ddof=1) / math.sqrt(u); tq = stats.t.ppf(0.975, u - 1)
                cells = [f"{100*dd[:, j].mean():+.1f} [{100*lo_[j]:+.1f}; {100*hi_[j]:+.1f}] ({100*(dd[:, j].mean()-tq*se[j]):+.1f}; {100*(dd[:, j].mean()+tq*se[j]):+.1f})" for j in range(6)]
                nm = f"{gname(g)} - {ref}"
                t_net.append(f"| {run} | {nm} | {u} | " + " | ".join(cells) + " |")
                net[nm] = dict(n=u, mean=dd.mean(0).tolist(), boot_ci=[lo_.tolist(), hi_.tolist()], cols=["R0", "R1", "R2", "R2b", "R3", "R2c"])
    md += t_net + [""]
    # ---------------------------------------------------------------- KM vs pen (mindketto javitva)
    pairs = []
    for run in ("H4", "H5", "H6", "H7"):
        km = {c["seed"]: c for c in circuits if c["run"] == run and c["config"] == "cp_seq" and c["r"] == 3 and c.get("has_inst")}
        for g in order:
            if g[0] != run or not g[1].startswith("pen") or not has_hits(g):
                continue
            kmr = {c["seed"]: c for c in circuits if c["run"] == run and c["config"] == "cp_seq" and c["r"] == g[2] and c.get("has_inst")}
            for kr, kmd in ((g[2], kmr), (3, km)):
                if kr == 3 and g[2] == 3 and kmd is km and kmd is not kmr:
                    pass
            ref = [(3, km)] + ([(g[2], kmr)] if g[2] != 3 and kmr else [])
            for kr, kmd in ref:
                pc = {c["seed"]: c for c in groups[g]}
                seeds = sorted(set(kmd) & set(pc))
                if seeds:
                    pairs.append((run, kr, g, seeds, kmd, pc))
    t_pair = ["### T8. KM vs pen, MINDKETTO javitva (azonos szabaly mindkettore): KM - pen, szazalekpont/loves, [95% CI peldany+loves bootstrap], t-CI, KM-nyeresek/n\n",
              "| par | n | R0 | R1 | R2 | R2b | R3 | R3W | R2c | tobblet-kulonbseg (kontrollal korrigalt) |", "|---|---|---|---|---|---|---|---|---|---|"]
    t_pcz = ["### T9. (tajekoztato) P(opt)/loves osztva a CZ-szammal, KM - pen, egyseg 1e-5/CZ, peldany-t-CI\n",
             "| par | CZ KM | CZ pen | R0 | R1 | R2 | R2b | R3 |", "|---|---|---|---|---|---|---|---|"]
    pair_res = {}
    for run, kr, g, seeds, kmd, pc in pairs:
        units = []
        for s in seeds:
            a, b = kmd[s], pc[s]
            ha = np.vstack([a["H"]["meas"], (a["H"]["meas"] - a["H"]["ctrl"]), a["H"]["meas"] / a["cz"]])
            hb = np.vstack([b["H"]["meas"], (b["H"]["meas"] - b["H"]["ctrl"]), b["H"]["meas"] / b["cz"]])
            units.append([(a["n"], ha), (b["n"], -hb)])
        pt, (lo, hi), (tlo, thi), vals = boot_stat(units, f"pair|{run}|{kr}|{gname(g)}")
        wins = (vals > 1e-12).sum(0)
        nm = f"{run} KM r{kr} vs {g[1]} r{g[2]}"
        def cell(i, off=0, d=1):
            j = off * NR + i
            if math.isnan(pt[j]):
                return "n/a"
            s = ci_s(pt[j], lo[j], hi[j], d)
            if len(seeds) > 1:
                s += f" ({100*tlo[j]:+.1f}; {100*thi[j]:+.1f})"
            return s + f" {wins[j]}/{len(seeds)}"
        t_pair.append(f"| {nm} | {len(seeds)} | " + " | ".join(cell(i) for i in range(NMAIN)) + f" | R0: {cell(0, 1)} ; R2: {cell(2, 1)} ; R2b: {cell(3, 1)} ; R3: {cell(4, 1)} |")
        czk = np.mean([kmd[s]["cz"] for s in seeds]); czp = np.mean([pc[s]["cz"] for s in seeds])
        def czc(i):
            j = 2 * NR + i
            return f"{1e5*pt[j]:+.2f} ({1e5*tlo[j]:+.2f}; {1e5*thi[j]:+.2f})" if len(seeds) > 1 and not math.isnan(pt[j]) else "n/a"
        t_pcz.append(f"| {nm} | {czk:.0f} | {czp:.0f} | " + " | ".join(czc(i) for i in range(5)) + " |")
        pair_res[nm] = dict(n=len(seeds), seeds=seeds, rules=RULES, diff=pt[:NR].tolist(), boot_ci=[lo[:NR].tolist(), hi[:NR].tolist()],
                            t_ci=[tlo[:NR].tolist(), thi[:NR].tolist()], wins=wins[:NR].tolist(),
                            excess_diff=pt[NR:2 * NR].tolist(), excess_diff_boot_ci=[lo[NR:2 * NR].tolist(), hi[NR:2 * NR].tolist()],
                            per_cz_diff=pt[2 * NR:].tolist(), cz_km=float(czk), cz_pen=float(czp))
    md += t_pair + ["", "(T9 egysege: 1e-5 (arany)/CZ, azaz 0,001 szazalekpont/CZ; csak tajekoztatas.)"] + [""] + t_pcz + [""]
    open(os.path.join(HERE, "javitas_tablak.md"), "w", encoding="utf-8").write("\n".join(md))
    json.dump(dict(rules=RULES, nboot=NBOOT, base_seed=BASE_SEED, runs={k: dict(file=v["file"], job=v["job"], options=v["options"],
                   rates_w_available=v["rates_w"] is not None) for k, v in runinfo.items()},
                   groups=results, pairs=pair_res, damaged_conditional=dam, net_vs_ref=net, yield_ceiling=ceil, decode_accuracy=deccc,
                   syndromes={f"{c['run']}|{c['name']}": c["synd"] for c in circuits if c["kind"] != "spam"}),
              open(os.path.join(HERE, "javitas_eredmeny.json"), "w"))
    print("\n".join(md))

if __name__ == "__main__":
    main()
