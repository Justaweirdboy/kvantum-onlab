#!/usr/bin/env python
"""mitigacio.py: a kiolvasási hiba tenzorált korrekciója a négy meglévő kingstoni job countsán, a terv.md szerint (előre rögzítve).

Csak helyi számolás: hardver, QiskitRuntimeService és hitelesítő adat nélkül. A csomagmappákba nem ír (futtatás: python -B mitigacio.py).
Elsődleges: jobonként a saját spam12_zeros/ones pubokból qubitenkénti 2x2-es mátrix; a célállapot korrigált valószínűsége a tenzorált
inverz opt komponense (lineáris, levágás nélkül); az érvényes arány a kvázi-eloszlás összege az érvényes halmazon.
Érzékenység: V1 vetítés a szimplexre (Smolin–Gambetta–Smith diagonális esete), V2 readout_error (szimmetrikus), V3 prob_meas* (kalibráció).
SPAM-bizonytalanság: a két SPAM-hisztogram multinomiális bootstrapja (B = 2000, mag 20261130).
Kimenet: mitigacio.json, mitigacio.log, és a mitigacio.md generált táblái (a jelölők közötti rész; a jelölőkön kívüli szöveg megmarad).
"""
import sys

sys.dont_write_bytecode = True

import hashlib
import importlib.util
import json
import math
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "kodolas_8q"))
BASE = 0.0625
B_BOOT = int(os.environ.get("MITIG_B_DEBUG", "2000"))       # a terv szerint 2000; a környezeti változó csak hibakereséshez
SEED = 20261130
SPAM_CLMAP = [52, 53, 55, 71, 72, 74, 58, 73, 75, 51, 54, 59]
Z975 = 1.959963984540054
RUNS = [
    dict(key="r10", label="10. futás", pkg="csomag", fetch="fetch_dc67j95s2omc738hknvg", counts="counts_8q.json",
         manifest="circuits_manifest.json", pred="predictions.json", mod="eval8.py"),
    dict(key="8q2", label="11. futás (8q2)", pkg="csomag2", fetch="fetch_dc68dbqnj2vs73dmemlg", counts="counts_8q2.json",
         manifest="circuits_manifest_8q2.json", pred="predictions_8q2.json", mod="eval8q2.py"),
    dict(key="8q3", label="12. futás (8q3)", pkg="csomag3", fetch="fetch_dc69eklhdvas73bs4npg", counts="counts_8q3.json",
         manifest="circuits_manifest_8q3.json", pred="predictions_8q3.json", mod="eval8q3.py"),
    dict(key="8q4", label="13. futás (8q4)", pkg="csomag4", fetch="fetch_dc6aj6mq4uuc73abamk0", counts="counts_8q4.json",
         manifest="circuits_manifest_8q4.json", pred="predictions_8q4.json", mod="eval8q4.py"),
]
# regiszterszerkezet: (clbit-indexek regiszterenként, érvényes regiszterérték v = sum b_i 2^i)
REGS = {"bin8": ([(0, 1), (2, 3), (4, 5), (6, 7)], lambda v: v != 3),
        "dw8": ([(0, 1), (2, 3), (4, 5), (6, 7)], lambda v: v != 2),
        "onehot12": ([(0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11)], lambda v: v in (1, 2, 4))}
MD_START, MD_END = "<!-- TABLAK-START (a mitigacio.py generálja) -->", "<!-- TABLAK-END -->"


class Tee:
    def __init__(self, path):
        self.f = open(path, "w", encoding="utf-8")
        self.o = sys.stdout

    def write(self, s):
        self.f.write(s)
        self.o.write(s)

    def flush(self):
        self.f.flush()
        self.o.flush()


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def jload(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def die(msg):
    raise SystemExit("LEÁLLÁS: " + msg)


# ----------------------------------------------------------------------------------------------------------------------------- mátrixok
def ainv_from(p01, p10):
    A = np.array([[1 - p01, p10], [p01, 1 - p10]], float)
    return np.linalg.inv(A)


def spam_arrays(counts_by):
    out = {}
    for nm in ("spam12_zeros", "spam12_ones"):
        keys = list(counts_by[nm])
        c = np.array([counts_by[nm][k] for k in keys], float)
        s = [k.replace(" ", "") for k in keys]
        if any(len(x) != 12 for x in s):
            die(f"{nm}: nem 12 bites kulcs")
        bits = np.array([[int(x[len(x) - 1 - j]) for j in range(12)] for x in s], np.int8)     # bits[:, j] = clbit j
        out[nm] = (bits, c)
    return out


def spam_rates(sp, cz=None, co=None):
    bz, czd = sp["spam12_zeros"]
    bo, cod = sp["spam12_ones"]
    cz = czd if cz is None else cz
    co = cod if co is None else co
    p01 = (cz[:, None] * bz).sum(0) / cz.sum()
    p10 = (co[:, None] * (1 - bo)).sum(0) / co.sum()
    return {q: (float(p01[j]), float(p10[j])) for j, q in enumerate(SPAM_CLMAP)}


def cal_rates(cal, kind):
    out = {}
    for q in SPAM_CLMAP:
        P = {d["name"]: d["value"] for d in cal["qubits"][q]}
        if kind == "sym":
            out[q] = (P["readout_error"], P["readout_error"])
        else:
            out[q] = (P["prob_meas1_prep0"], P["prob_meas0_prep1"])
    return out


def ainvs(rates):
    return {q: ainv_from(*rates[q]) for q in rates}


# --------------------------------------------------------------------------------------------------------------------------- becslők
def apply_tensored(p, mats):
    """mats[j] a j. clbitre (a kulcs jobbról j. bitje = az index j. bitje); C-sorrendben az a. tengely a (n-1-a). bit."""
    n = len(mats)
    t = p.reshape((2,) * n)
    for j in range(n):
        ax = n - 1 - j
        t = np.moveaxis(np.tensordot(mats[j], t, axes=([1], [ax])), 0, ax)
    return t.reshape(-1)


def proj_simplex(v):
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    k = np.arange(1, len(v) + 1)
    rho = np.nonzero(u - (css - 1) / k > 0)[0][-1]
    theta = (css[rho] - 1) / (rho + 1)
    return np.maximum(v - theta, 0.0)


def make_group(circs, counts_by):
    """Azonos mért qubitekkel és dekóderrel rendelkező áramkörök sorai összefűzve (gyors lineáris becsléshez)."""
    qubits = tuple(circs[0]["measured_physical_qubits"])
    dec = circs[0]["decoder"]
    n = len(qubits)
    regs, ok = REGS[dec]
    pats = []
    for reg in regs:
        pl = []
        for v in range(2 ** len(reg)):
            if ok(v):
                pl.append(tuple((v >> i) & 1 for i in range(len(reg))))
        pats.append((reg, pl))
    B, O, C, I, shots, names, idxs = [], [], [], [], [], [], []
    for ci, c in enumerate(circs):
        cd = counts_by[c["name"]]
        keys = list(cd)
        s = [k.replace(" ", "") for k in keys]
        if any(len(x) != n for x in s):
            die(f"{c['name']}: a kulcshossz nem {n}")
        idx = np.array([int(x, 2) for x in s], np.int64)
        cnt = np.array([cd[k] for k in keys], float)
        bits = ((idx[:, None] >> np.arange(n)[None, :]) & 1).astype(np.int64)
        ob = np.array([(c["opt_clbit_index"] >> j) & 1 for j in range(n)], np.int64)
        B.append(bits)
        O.append(np.repeat(ob[None, :], len(idx), 0))
        C.append(cnt)
        I.append(np.full(len(idx), ci))
        shots.append(cnt.sum())
        names.append(c["name"])
        idxs.append((idx, cnt))
    return dict(qubits=qubits, dec=dec, n=n, pats=pats, bits=np.concatenate(B), obits=np.concatenate(O), c=np.concatenate(C),
                cid=np.concatenate(I), shots=np.array(shots), names=names, idxs=idxs)


def lin_est(g, Ai):
    q = g["qubits"]
    bits, ob, c, cid, sh = g["bits"], g["obits"], g["c"], g["cid"], g["shots"]
    R, nc = len(c), len(sh)
    w = np.ones(R)
    for j in range(g["n"]):
        w *= Ai[q[j]][ob[:, j], bits[:, j]]
    wv = np.ones(R)
    for reg, pl in g["pats"]:
        s = np.zeros(R)
        for pat in pl:
            t = np.ones(R)
            for i, b in zip(reg, pat):
                t *= Ai[q[i]][b, bits[:, i]]
            s += t
        wv *= s
    P = np.bincount(cid, weights=c * w, minlength=nc) / sh
    P2 = np.bincount(cid, weights=c * w * w, minlength=nc) / sh
    V = np.bincount(cid, weights=c * wv, minlength=nc) / sh
    return P, (P2 - P ** 2) / sh, V


def proj_est(g, Ai, vmask, circs):
    out_p, out_v, negmass = [], [], []
    mats = [Ai[qq] for qq in g["qubits"]]
    for (idx, cnt), c in zip(g["idxs"], circs):
        p = np.zeros(2 ** g["n"])
        np.add.at(p, idx, cnt)
        p /= cnt.sum()
        qv = apply_tensored(p, mats)
        negmass.append(float(-qv[qv < 0].sum()))
        pr = proj_simplex(qv)
        out_p.append(float(pr[c["opt_clbit_index"]]))
        out_v.append(float(pr[vmask].sum()))
    return np.array(out_p), np.array(out_v), np.array(negmass)


# -------------------------------------------------------------------------------------------------------------------------- statisztika
def tstats(x):
    x = np.asarray(x, float)
    n = len(x)
    m = float(x.mean())
    s = float(x.std(ddof=1)) if n > 1 else float("nan")
    return m, s, s / math.sqrt(n), n


def analyze(run, mod, man, pred, vals, var, valid):
    """vals/var/valid: áramkörnév -> érték. Lapos szótár: számok és címkék. Ugyanazt a szabályt adja, mint a modul evaluate()-je."""
    from scipy.stats import t as tdist
    out = {}
    key = run["key"]
    rules = pred["decision_rules"]
    arms = run["arms"]
    for a, names in arms.items():
        x = [vals[n] for n in names]
        v = [valid[n] for n in names]
        k = len(x)
        m = float(np.mean(x))
        if k > 3:
            _, s, se, _ = tstats(x)
            tc = float(tdist.ppf(0.975, k - 1))
        else:
            se = math.sqrt(sum(var[n] for n in names)) / k
            tc = Z975
        out[f"arm|{a}|opt"] = m
        out[f"arm|{a}|opt_lo"] = m - tc * se
        out[f"arm|{a}|opt_hi"] = m + tc * se
        out[f"arm|{a}|valid"] = float(np.mean(v))
        out[f"arm|{a}|post"] = float(np.mean([vals[n] / valid[n] for n in names]))
        out[f"arm|{a}|n_above"] = int(sum(1 for y in x if y > BASE))
    c8 = arms["c8_r3"]
    if key == "r10":
        Z95 = mod.Z95
        r1, r2 = rules["D1"], rules["D2"]
        nm1 = arms[r1["arm"]]
        k = len(nm1)
        m = float(np.mean([vals[n] for n in nm1]))
        se = math.sqrt(sum(var[n] for n in nm1)) / k
        lo, hi = m - Z95 * se, m + Z95 * se
        out.update({"rule|D1|mean": m, "rule|D1|lo": lo, "rule|D1|hi": hi,
                    "rule|D1|label": "TELJESÜL" if lo > r1["threshold"] else ("MEGBUKIK" if hi < r1["threshold"] else "NEM DÖNTHETŐ")})
        A, R = arms[r2["arm"]], arms[r2["ref"]]
        d = [vals[x] - vals[y] for x, y in zip(A, R)]
        se = math.sqrt(sum(var[x] + var[y] for x, y in zip(A, R))) / len(d)
        m2 = float(np.mean(d))
        lo, hi = m2 - Z95 * se, m2 + Z95 * se
        out.update({"rule|D2|mean": m2, "rule|D2|lo": lo, "rule|D2|hi": hi,
                    "rule|D2|label": "TELJESÜL" if lo > 0 else ("MEGBUKIK" if hi < 0 else "NEM DÖNTHETŐ")})
        out.update({"diff|c8_r3-a12_r3|mean": m2, "diff|c8_r3-a12_r3|lo": m2 - Z975 * se, "diff|c8_r3-a12_r3|hi": m2 + Z975 * se})
        out["base|c8|mean"], out["base|c8|lo"], out["base|c8|hi"], out["base|c8|label"] = (
            out["rule|D1|mean"], out["rule|D1|lo"], out["rule|D1|hi"], out["rule|D1|label"])
        out["ratio|c8_r3/a12_r3"] = out["arm|c8_r3|opt"] / out["arm|a12_r3|opt"]
    elif key == "8q2":
        tc = mod.t_crit(int(rules["N"]) - 1)
        x = [vals[n] for n in c8]
        y = [vals[n] for n in arms["a12_r3"]]
        d1 = mod.three_way(x, float(rules["D1"]["baseline"]), tc)
        d2 = mod.three_way([a - b for a, b in zip(x, y)], 0.0, tc)
        for nm, d in (("D1", d1), ("D2", d2)):
            out.update({f"rule|{nm}|mean": d["mean"], f"rule|{nm}|lo": d["lo95"], f"rule|{nm}|hi": d["hi95"], f"rule|{nm}|label": d["verdict"]})
        out["rule|D2|n_pos"] = sum(1 for a, b in zip(x, y) if a > b)
        t2 = float(tdist.ppf(0.975, len(x) - 1))
        out.update({"diff|c8_r3-a12_r3|mean": d2["mean"], "diff|c8_r3-a12_r3|lo": d2["mean"] - t2 * d2["se"],
                    "diff|c8_r3-a12_r3|hi": d2["mean"] + t2 * d2["se"]})
        out["base|c8|mean"], out["base|c8|lo"], out["base|c8|hi"], out["base|c8|label"] = d1["mean"], d1["lo95"], d1["hi95"], d1["verdict"]
        out["ratio|c8_r3/a12_r3"] = out["arm|c8_r3|opt"] / out["arm|a12_r3|opt"]
    elif key == "8q3":
        t975, t95 = mod.t_crits(int(rules["N"]) - 1)
        bname = man["b8_arm"]
        d = [vals[a] - vals[b] for a, b in zip(c8, arms[bname])]
        m, s, se, N = tstats(d)
        lo95, hi95, lo90, hi90 = m - t975 * se, m + t975 * se, m - t95 * se, m + t95 * se
        dlt = float(rules["D1b"]["delta"])
        out.update({"rule|D1a|mean": m, "rule|D1a|lo": lo95, "rule|D1a|hi": hi95,
                    "rule|D1a|label": "a KM jobb" if lo95 > 0 else ("a büntetőtagos jobb" if hi95 < 0 else "nincs kimutatható különbség"),
                    "rule|D1a|n_pos": sum(1 for v in d if v > 0),
                    "rule|D1b|mean": m, "rule|D1b|lo": lo90, "rule|D1b|hi": hi90,
                    "rule|D1b|label": "ekvivalens ±1,0 ponton belül" if (lo90 > -dlt and hi90 < dlt) else "az ekvivalencia nem mutatható ki"})
        out.update({f"diff|c8_r3-{bname}|mean": m, f"diff|c8_r3-{bname}|lo": lo95, f"diff|c8_r3-{bname}|hi": hi95})
    elif key == "8q4":
        N = int(rules["N"])
        tc = mod.t975(N - 1)
        pv, tests = {}, {}
        for h in rules["hypotheses"]:
            d = [vals[a] - vals[b] for a, b in zip(c8, arms[h])]
            m, s, se, _ = tstats(d)
            t = m / se if se > 0 else (math.inf if m > 0 else (-math.inf if m < 0 else 0.0))
            p = mod.t_sf_two_sided(t, N - 1) if math.isfinite(t) else (0.0 if m != 0 else 1.0)
            tests[h] = dict(mean=m, lo=m - tc * se, hi=m + tc * se, p=p, n_pos=sum(1 for v in d if v > 0))
            pv[h] = p
        hb = mod.holm(pv, float(rules["alpha_family"]))
        sfx = {"6": "6-on", "8": "8-on", "10": "10-en"}
        sfx2 = {"6": "6-nál", "8": "8-nál", "10": "10-nél"}
        allkm = True
        for h, t in tests.items():
            rej, adj = hb[h]
            r = h.split("_r")[1]
            if rej and t["mean"] > 0:
                lab = f"a KM jobb r = {sfx[r]}"
            elif rej and t["mean"] < 0:
                lab = f"a b8 r = {sfx[r]} jobb"
            else:
                lab = f"r = {sfx2[r]} nincs kimutatható különbség"
            allkm &= bool(rej and t["mean"] > 0)
            out.update({f"rule|{h}|mean": t["mean"], f"rule|{h}|lo": t["lo"], f"rule|{h}|hi": t["hi"], f"rule|{h}|p": t["p"],
                        f"rule|{h}|p_holm": adj, f"rule|{h}|label": lab, f"rule|{h}|n_pos": t["n_pos"]})
            out.update({f"diff|c8_r3-{h}|mean": t["mean"], f"diff|c8_r3-{h}|lo": t["lo"], f"diff|c8_r3-{h}|hi": t["hi"]})
        out["rule|összesen|label"] = rules["all_km_text"] if allkm else "nem mindhárom: a KM jobb"
    if key in ("8q3", "8q4"):                                   # c8 vs 6,25%: csak leíró, a 8q2 D1 szabályával
        x = [vals[n] for n in c8]
        m, s, se, N = tstats(x)
        tc = float(tdist.ppf(0.95, N - 1))
        lo, hi = m - tc * se, m + tc * se
        out.update({"base|c8|mean": m, "base|c8|lo": lo, "base|c8|hi": hi,
                    "base|c8|label": "TELJESÜL" if lo > BASE else ("MEGBUKIK" if hi < BASE else "NEM DÖNTHETŐ")})
    return out


# ---------------------------------------------------------------------------------------------------------------------- ellenőrzések
def check_raw_vs_module(run, mod, man, pred, counts_json, raw_vals, raw_valid, res_raw):
    ev = mod.evaluate(counts_json, man, pred)
    pc = ev["per_circuit"]
    name_of = {(c["arm"], c["instance"]): c["name"] for c in man["circuits"]}
    worst = 0.0
    for kk, m in pc.items():
        nm = name_of[(kk.split("|")[0], int(kk.split("|")[1]))] if run["key"] == "r10" else kk
        worst = max(worst, abs(m["p_opt_raw"] - raw_vals[nm]), abs(m["valid"] - raw_valid[nm]))
    if worst > 1e-12:
        die(f"{run['key']}: a nyers áramkörértékek eltérnek a modultól ({worst})")
    pairs = []
    if run["key"] == "r10":
        dd = {d["id"]: d for d in ev["decisions"]}
        for r in ("D1", "D2"):
            pairs += [(dd[r]["measured"], res_raw[f"rule|{r}|mean"]), (dd[r]["lo95"], res_raw[f"rule|{r}|lo"]),
                      (dd[r]["hi95"], res_raw[f"rule|{r}|hi"])]
            if dd[r]["verdict"] != res_raw[f"rule|{r}|label"]:
                die(f"r10 {r}: címke-eltérés")
    elif run["key"] == "8q2":
        for r in ("D1", "D2"):
            pairs += [(ev[r]["mean"], res_raw[f"rule|{r}|mean"]), (ev[r]["lo95"], res_raw[f"rule|{r}|lo"]), (ev[r]["hi95"], res_raw[f"rule|{r}|hi"])]
            if ev[r]["verdict"] != res_raw[f"rule|{r}|label"]:
                die(f"8q2 {r}: címke-eltérés")
    elif run["key"] == "8q3":
        pairs += [(ev["D1a"]["mean"], res_raw["rule|D1a|mean"]), (ev["D1a"]["lo95"], res_raw["rule|D1a|lo"]),
                  (ev["D1a"]["hi95"], res_raw["rule|D1a|hi"]), (ev["D1b"]["lo90"], res_raw["rule|D1b|lo"]), (ev["D1b"]["hi90"], res_raw["rule|D1b|hi"])]
        if ev["D1a"]["verdict"] != res_raw["rule|D1a|label"] or ev["D1b"]["verdict"] != res_raw["rule|D1b|label"]:
            die("8q3: címke-eltérés")
    elif run["key"] == "8q4":
        for h, t in ev["tests"].items():
            pairs += [(t["mean"], res_raw[f"rule|{h}|mean"]), (t["ci95"][0], res_raw[f"rule|{h}|lo"]), (t["ci95"][1], res_raw[f"rule|{h}|hi"]),
                      (t["p"], res_raw[f"rule|{h}|p"]), (t["p_holm"], res_raw[f"rule|{h}|p_holm"])]
            if t["verdict"] != res_raw[f"rule|{h}|label"]:
                die(f"8q4 {h}: címke-eltérés")
    w2 = max(abs(a - b) for a, b in pairs)
    if w2 > 1e-12:
        die(f"{run['key']}: a nyers döntési számok eltérnek a modultól ({w2})")
    return worst, w2


def synthetic_selftest(rng):
    from itertools import product
    res = {}
    for n, dec in ((8, "bin8"), (12, "onehot12")):
        rates = [(0.01 + 0.02 * rng.random(), 0.02 + 0.04 * rng.random()) for _ in range(n)]
        rates[0] = (0.02, 0.25)                                           # erősen aszimmetrikus qubit a 0. clboton
        rates[n - 2] = (0.15, 0.01)
        A = [np.array([[1 - a, b], [a, 1 - b]]) for a, b in rates]
        Ai = [np.linalg.inv(x) for x in A]
        supp = rng.choice(2 ** n, size=40, replace=False)
        p = np.zeros(2 ** n)
        p[supp] = rng.dirichlet(np.ones(40))
        # független előre-irány: explicit bitkivonással (y j. bitje = (y >> j) & 1)
        Y = np.arange(2 ** n)
        noisy = np.zeros(2 ** n)
        for x in supp:
            col = np.ones(2 ** n)
            for j in range(n):
                col *= A[j][(Y >> j) & 1, (x >> j) & 1]
            noisy += col * p[x]
        back = apply_tensored(noisy, Ai)
        e1 = float(np.abs(back - p).max())
        # lineáris súlyok a "counts" ábrázoláson (nagy lövésszámú, egész counts helyett súlyozott sorok)
        opt = int(supp[np.argmax(p[supp])])
        circ = dict(name="syn", measured_physical_qubits=list(range(1000, 1000 + n)), decoder=dec, opt_clbit_index=opt)
        nz = np.nonzero(noisy > 0)[0]
        cb = {"syn": {format(int(y), f"0{n}b"): float(noisy[y]) * 1e6 for y in nz}}
        g = make_group([circ], cb)
        Aid = {1000 + j: Ai[j] for j in range(n)}
        P, _, V = lin_est(g, Aid)
        regs, ok = REGS[dec]
        vm = np.array([all(ok(sum(((y >> i) & 1) << t for t, i in enumerate(reg))) for reg in regs) for y in range(2 ** n)])
        e2 = abs(float(P[0]) - back[opt])
        e3 = abs(float(V[0]) - float(back[vm].sum()))
        e4 = abs(float(P[0]) - p[opt])
        res[f"n{n}"] = dict(roundtrip=e1, lin_opt_vs_full=e2, lin_valid_vs_full=e3, lin_opt_vs_true=e4)
        if max(e1, e2, e3, e4) > 1e-10:
            die(f"szintetikus oda-vissza próba hibás (n = {n}): {res[f'n{n}']}")
        # rossz bitsorrenddel tényleg elbukna-e (a próba érzékenysége)
        wrong = apply_tensored(noisy, Ai[::-1])
        res[f"n{n}"]["reversed_order_error"] = float(np.abs(wrong - p).max())
        if res[f"n{n}"]["reversed_order_error"] < 1e-3:
            die("a szintetikus próba nem érzékeny a bitsorrendre")
    return res


def qpy_measmap(path):
    from qiskit import qpy
    with open(path, "rb") as f:
        qc = qpy.load(f)[0]
    mp = {}
    for ci in qc.data:
        if ci.operation.name == "measure":
            mp[qc.find_bit(ci.clbits[0]).index] = qc.find_bit(ci.qubits[0]).index
    return [mp[i] for i in range(len(mp))]


# ------------------------------------------------------------------------------------------------------------------------- formázás
def f2(v, d=2):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "–"
    return f"{100 * v:.{d}f}".replace(".", ",").replace("-", "−")


def fr(v, d=3):
    return f"{v:.{d}f}".replace(".", ",")


def ci(lo, hi):
    return f"[{f2(lo)}; {f2(hi)}]"


def sg(v, d=2):
    return ("+" if v >= 0 else "") + f2(v, d)


# ------------------------------------------------------------------------------------------------------------------------------ fő
def main():
    t_start = time.time()
    for st in (sys.stdout, sys.stderr):
        try:
            st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    sys.stdout = Tee(os.path.join(HERE, "mitigacio.log"))
    print(f"mitigacio.py, indítva {time.strftime('%Y-%m-%d %H:%M:%S')}")
    # 1. terv-hash
    want = open(os.path.join(HERE, "terv.sha256"), encoding="utf-8").read().split()[0].lower()
    got = sha(os.path.join(HERE, "terv.md"))
    if got != want:
        die(f"a terv.md SHA-256-ja ({got}) nem egyezik a terv.sha256-tal ({want})")
    print(f"terv.md SHA-256 OK: {got}")
    if any(os.path.isdir(os.path.join(dp, "__pycache__")) for dp, _, _ in os.walk(SRC)):
        die("már a futás előtt van __pycache__ a kodolas_8q alatt")
    rng_test = np.random.default_rng(12345)
    syn = synthetic_selftest(rng_test)
    print("szintetikus oda-vissza próba OK:", json.dumps(syn))
    rng = np.random.default_rng(SEED)
    ALL = dict(terv_sha256=got, seed=SEED, B=B_BOOT, synthetic_selftest=syn, runs={})
    for run in RUNS:
        pk = os.path.join(SRC, run["pkg"])
        man_p, pred_p = os.path.join(pk, run["manifest"]), os.path.join(pk, run["pred"])
        mod = load_mod(os.path.join(pk, run["mod"]), "m_" + run["key"])
        mod.check_hashes(man_p, pred_p)
        man, pred = jload(man_p), jload(pred_p)
        cj = jload(os.path.join(pk, "runs", run["fetch"], run["counts"]))
        meta = jload(os.path.join(pk, "runs", run["fetch"], "job_meta.json"))
        if cj.get("problems"):
            die(f"{run['key']}: problems nem üres")
        if meta["job_id"] != run["fetch"].split("_", 1)[1] or cj["job_id"] != meta["job_id"]:
            die(f"{run['key']}: job-azonosító eltérés")
        by = {}
        for p in cj["pubs"]:
            if p["circuit"] in by:
                die(f"duplikált pub {p['circuit']}")
            by[p["circuit"]] = {k: int(v) for k, v in p["counts"].items()}
        # 2. qpy-térképek
        for s in man["spam"]:
            if qpy_measmap(os.path.join(pk, s["qpy_file"])) != SPAM_CLMAP:
                die(f"{run['key']} {s['name']}: a SPAM clbit-térkép eltér")
        nbad = 0
        for c in man["circuits"]:
            if qpy_measmap(os.path.join(pk, c["qpy_file"])) != list(c["measured_physical_qubits"]):
                nbad += 1
        if nbad:
            die(f"{run['key']}: {nbad} áramkörben a qpy mérési térképe eltér a manifesttől")
        if not all(set(c["measured_physical_qubits"]) <= set(SPAM_CLMAP) for c in man["circuits"]):
            die("van a SPAM-on kívüli mért qubit")
        # 3. dekóder-faktorizáció ellenőrzése
        for dec in {c["decoder"] for c in man["circuits"]}:
            regs, ok = REGS[dec]
            n = sum(len(r) for r in regs)
            for y in range(2 ** n):
                fac = all(ok(sum(((y >> i) & 1) << t for t, i in enumerate(reg))) for reg in regs)
                if fac != bool(mod.valid_of(y, dec)):
                    die(f"{dec}: a regiszter-faktorizáció nem egyezik a valid_of-fal")
        # karok
        insts = list(man["instances"])
        arms = {}
        for c in man["circuits"]:
            arms.setdefault(c["arm"], {})[c["instance"]] = c["name"]
        arms_o = {}
        for a, d in arms.items():
            arms_o[a] = [d[i] for i in insts] if len(d) > 1 else list(d.values())
        run = dict(run, arms=arms_o)
        circ_by = {c["name"]: c for c in man["circuits"]}
        gkeys = {}
        for c in man["circuits"]:
            gkeys.setdefault((tuple(c["measured_physical_qubits"]), c["decoder"]), []).append(c)
        groups = [make_group(v, by) for v in gkeys.values()]
        vmasks = {}
        for g in groups:
            regs, ok = REGS[g["dec"]]
            vmasks[g["dec"]] = np.array([bool(mod.valid_of(y, g["dec"])) for y in range(2 ** g["n"])])

        def est_all(Ai):
            vals, var, val = {}, {}, {}
            for g in groups:
                P, Vr, V = lin_est(g, Ai)
                for k, nm in enumerate(g["names"]):
                    vals[nm], var[nm], val[nm] = float(P[k]), float(Vr[k]), float(V[k])
            return vals, var, val

        # nyers = egységmátrix
        I2 = {q: np.eye(2) for q in SPAM_CLMAP}
        raw_vals, raw_var, raw_valid = est_all(I2)
        res_raw = analyze(run, mod, man, pred, raw_vals, raw_var, raw_valid)
        w1, w2 = check_raw_vs_module(run, mod, man, pred, cj, raw_vals, raw_valid, res_raw)
        # 4. egységmátrix: a direkt nyers számolással
        worst_id = 0.0
        for c in man["circuits"]:
            cd = by[c["name"]]
            n = sum(cd.values())
            po = sum(v for k, v in cd.items() if int(k.replace(" ", ""), 2) == c["opt_clbit_index"]) / n
            pv = sum(v for k, v in cd.items() if mod.valid_of(int(k.replace(" ", ""), 2), c["decoder"])) / n
            worst_id = max(worst_id, abs(po - raw_vals[c["name"]]), abs(pv - raw_valid[c["name"]]))
        if worst_id > 1e-12:
            die(f"{run['key']}: egységmátrixszal a korrigált nem egyezik a nyerssel ({worst_id})")
        print(f"\n== {run['label']} ({meta['job_id']}): hash, qpy-térképek, dekóder, nyers = modul ({w1:.1e}, {w2:.1e}), egységmátrix ({worst_id:.1e}) OK")
        # mátrixok
        sp = spam_arrays(by)
        rates = spam_rates(sp)
        cal = meta["calibration_at_job_time"]
        rates_sym, rates_asym = cal_rates(cal, "sym"), cal_rates(cal, "asym")
        Ai = ainvs(rates)
        # tenzorált modell ellenőrzése a SPAM-on (leíró)
        bz, cz = sp["spam12_zeros"]
        bo, co = sp["spam12_ones"]
        chk = {}
        for lab, qs in (("12", SPAM_CLMAP), ("c8", circ_by[arms_o["c8_r3"][0]]["measured_physical_qubits"])):
            js = [SPAM_CLMAP.index(q) for q in qs]
            obs0 = float(cz[(bz[:, js] == 0).all(1)].sum() / cz.sum())
            obs1 = float(co[(bo[:, js] == 1).all(1)].sum() / co.sum())
            pr0 = float(np.prod([1 - rates[q][0] for q in qs]))
            pr1 = float(np.prod([1 - rates[q][1] for q in qs]))
            chk[lab] = dict(obs_all0=obs0, pred_all0=pr0, obs_all1=obs1, pred_all1=pr1)
        # elsődleges
        cor_vals, cor_var, cor_valid = est_all(Ai)
        res_cor = analyze(run, mod, man, pred, cor_vals, cor_var, cor_valid)
        # V1 vetítés
        v1_vals, v1_valid, negm = {}, {}, {}
        for g in groups:
            cs = [circ_by[nm] for nm in g["names"]]
            P, V, NM = proj_est(g, Ai, vmasks[g["dec"]], cs)
            for k, nm in enumerate(g["names"]):
                v1_vals[nm], v1_valid[nm], negm[nm] = float(P[k]), float(V[k]), float(NM[k])
        res_v1 = analyze(run, mod, man, pred, v1_vals, cor_var, v1_valid)
        # V2, V3
        v2 = est_all(ainvs(rates_sym))
        res_v2 = analyze(run, mod, man, pred, *v2)
        v3 = est_all(ainvs(rates_asym))
        res_v3 = analyze(run, mod, man, pred, *v3)
        # bootstrap
        t0 = time.time()
        boots = []
        pz, po_ = cz / cz.sum(), co / co.sum()
        for b in range(B_BOOT):
            czb = rng.multinomial(int(cz.sum()), pz).astype(float)
            cob = rng.multinomial(int(co.sum()), po_).astype(float)
            rb = spam_rates(sp, czb, cob)
            vb = est_all(ainvs(rb))
            boots.append(analyze(run, mod, man, pred, *vb))
        tb = time.time() - t0
        num_keys = [k for k, v in res_cor.items() if isinstance(v, (int, float)) and not isinstance(v, bool)]
        lab_keys = [k for k, v in res_cor.items() if isinstance(v, str)]
        bsum = {}
        for k in num_keys:
            arr = np.array([bb[k] for bb in boots], float)
            bsum[k] = dict(p2_5=float(np.percentile(arr, 2.5)), p97_5=float(np.percentile(arr, 97.5)), sd=float(arr.std(ddof=1)))
        for a in arms_o:
            for met in ("opt", "valid"):
                arr = np.array([bb[f"arm|{a}|{met}"] / res_raw[f"arm|{a}|{met}"] for bb in boots])
                bsum[f"mult|{a}|{met}"] = dict(p2_5=float(np.percentile(arr, 2.5)), p97_5=float(np.percentile(arr, 97.5)))
        blab = {k: dict(same_as_corrected=float(np.mean([bb[k] == res_cor[k] for bb in boots])),
                        same_as_raw=float(np.mean([bb[k] == res_raw[k] for bb in boots])),
                        dist={lv: int(sum(bb[k] == lv for bb in boots)) for lv in sorted({bb[k] for bb in boots})}) for k in lab_keys}
        print(f"   bootstrap: B = {B_BOOT}, {tb:.0f} s")
        # kiírás
        for a, names in arms_o.items():
            q = circ_by[names[0]]["measured_physical_qubits"]
            print(f"   {a:14s} N = {len(names):2d}, {len(q)} mért qubit: P(opt) nyers {f2(res_raw[f'arm|{a}|opt'])}% -> korr. "
                  f"{f2(res_cor[f'arm|{a}|opt'])}% (szorzó {fr(res_cor[f'arm|{a}|opt'] / res_raw[f'arm|{a}|opt'])} "
                  f"[{fr(bsum[f'mult|{a}|opt']['p2_5'])}; {fr(bsum[f'mult|{a}|opt']['p97_5'])}]); érvényes {f2(res_raw[f'arm|{a}|valid'])}% -> "
                  f"{f2(res_cor[f'arm|{a}|valid'])}%; V1 {f2(res_v1[f'arm|{a}|opt'])}%, V2 {f2(res_v2[f'arm|{a}|opt'])}%, V3 {f2(res_v3[f'arm|{a}|opt'])}%")
        for k in lab_keys:
            nm = k.split("|")[1]
            ex = ""
            if f"rule|{nm}|mean" in res_cor or k.startswith("base"):
                pre = k.rsplit("|", 1)[0]
                ex = (f" nyers {f2(res_raw[pre + '|mean'])} {ci(res_raw[pre + '|lo'], res_raw[pre + '|hi'])} -> "
                      f"korr. {f2(res_cor[pre + '|mean'])} {ci(res_cor[pre + '|lo'], res_cor[pre + '|hi'])};")
            print(f"   {k:22s}{ex} címke: nyers „{res_raw[k]}” -> korr. „{res_cor[k]}” (bootstrap: {100 * blab[k]['same_as_corrected']:.1f}% "
                  f"ugyanaz; V1 „{res_v1[k]}”, V2 „{res_v2[k]}”, V3 „{res_v3[k]}”)")
        ALL["runs"][run["key"]] = dict(
            label=run["label"], job_id=meta["job_id"], creation_date=meta["creation_date"], cal_last_update=cal["last_update_date"],
            arms={a: dict(names=v, measured_physical_qubits=circ_by[v[0]]["measured_physical_qubits"], decoder=circ_by[v[0]]["decoder"])
                  for a, v in arms_o.items()},
            rates_spam={str(q): rates[q] for q in SPAM_CLMAP}, rates_cal_sym={str(q): rates_sym[q] for q in SPAM_CLMAP},
            rates_cal_asym={str(q): rates_asym[q] for q in SPAM_CLMAP}, spam_shots=[float(cz.sum()), float(co.sum())],
            tensored_check=chk, raw=res_raw, corrected=res_cor, v1_projection=res_v1, v2_readout_error=res_v2, v3_prob_meas=res_v3,
            bootstrap_numeric=bsum, bootstrap_labels=blab, bootstrap_seconds=tb,
            per_circuit={nm: dict(raw=raw_vals[nm], raw_valid=raw_valid[nm], corr=cor_vals[nm], corr_shot_var=cor_var[nm],
                                  corr_valid=cor_valid[nm], v1=v1_vals[nm], v1_valid=v1_valid[nm], neg_mass=negm[nm],
                                  v2=v2[0][nm], v3=v3[0][nm]) for nm in circ_by},
            n_negative_corr=int(sum(1 for nm in circ_by if cor_vals[nm] < 0)),
            checks=dict(raw_circuit_maxdiff=w1, raw_decision_maxdiff=w2, identity_maxdiff=worst_id))
    # 6. a csomagmappák érintetlenek?
    newer, pyc = [], []
    for dp, dn, fn in os.walk(SRC):
        if "__pycache__" in dn:
            pyc.append(dp)
        for f in fn:
            if os.path.getmtime(os.path.join(dp, f)) >= t_start - 1:
                newer.append(os.path.join(dp, f))
    ALL["write_check"] = dict(newer_files_in_csomag=newer, pycache_dirs=pyc)
    if newer or pyc:
        die(f"írás történt a csomagmappákba: {newer} {pyc}")
    print("\ncsomagmappák érintetlenek (nincs újabb fájl, nincs __pycache__) OK")
    with open(os.path.join(HERE, "mitigacio.json"), "w", encoding="utf-8") as f:
        json.dump(ALL, f, indent=1, ensure_ascii=False)
    write_md(ALL)
    print("mentve: mitigacio.json, mitigacio.md (táblák), mitigacio.log")


# -------------------------------------------------------------------------------------------------------------------------------- md
def write_md(ALL):
    R = ALL["runs"]
    L = [MD_START, "", f"A `terv.md` SHA-256-ja: `{ALL['terv_sha256']}`. Bootstrap: B = {ALL['B']}, mag {ALL['seed']}. "
         "Minden szám százalék, illetve százalékpont; tizedesvessző.", ""]
    # T1 mátrix
    L += ["### T1. Kiolvasási hibák qubitenként (SPAM-pubokból, 2 × 512 lövés), p01 / p10, %", "",
          "| qubit | c8 | b8 | a12 | " + " | ".join(R[k]["label"] for k in R) + " | kal. `readout_error` (11. futás) |",
          "|---|---|---|---|" + "---|" * len(R) + "---|"]
    c8q = set(R["8q2"]["arms"]["c8_r3"]["measured_physical_qubits"])
    b8q = set(R["8q3"]["arms"]["b8_r6_gmaxp1"]["measured_physical_qubits"])
    a12q = set(R["8q2"]["arms"]["a12_r3"]["measured_physical_qubits"])
    for q in sorted(SPAM_CLMAP):
        row = [str(q), "×" if q in c8q else "", "×" if q in b8q else "", "×" if q in a12q else ""]
        for k in R:
            a, b = R[k]["rates_spam"][str(q)]
            row.append(f"{f2(a, 1)} / {f2(b, 1)}")
        row.append(f2(R["8q2"]["rates_cal_sym"][str(q)][0], 2))
        L.append("| " + " | ".join(row) + " |")
    L.append("")
    # átlagok
    L += ["Átlagos (p01 + p10)/2 a kar mért qubitjein, %:", "", "| futás | c8 | b8 | a12 / d8 |", "|---|---|---|---|"]
    for k, r in R.items():
        def avg(qs):
            return float(np.mean([(r["rates_spam"][str(q)][0] + r["rates_spam"][str(q)][1]) / 2 for q in qs]))
        other = [a for a in r["arms"] if a.startswith("a12") or a.startswith("d8")]
        bs = [a for a in r["arms"] if a.startswith("b8")]
        L.append(f"| {r['label']} | {f2(avg(r['arms']['c8_r3']['measured_physical_qubits']))} | "
                 f"{f2(avg(r['arms'][bs[0]]['measured_physical_qubits'])) if bs else '–'} | "
                 + ", ".join(f"{a}: {f2(avg(r['arms'][a]['measured_physical_qubits']))}" for a in other) + " |")
    L.append("")
    # T2 tenzorált ellenőrzés
    L += ["### T2. A tenzorált modell ellenőrzése a SPAM-on (mért és qubitenként független jóslat), %", "",
          "| futás | csupa 0, 12 qubit: mért / jósolt | csupa 1, 12 qubit: mért / jósolt | csupa 0, c8 qubitjei | csupa 1, c8 qubitjei |",
          "|---|---|---|---|---|"]
    for k, r in R.items():
        a, b = r["tensored_check"]["12"], r["tensored_check"]["c8"]
        L.append(f"| {r['label']} | {f2(a['obs_all0'])} / {f2(a['pred_all0'])} | {f2(a['obs_all1'])} / {f2(a['pred_all1'])} | "
                 f"{f2(b['obs_all0'])} / {f2(b['pred_all0'])} | {f2(b['obs_all1'])} / {f2(b['pred_all1'])} |")
    L.append("")
    # T3 karok
    L += ["### T3. Karonként: nyers és korrigált P(opt), érvényes arány", "",
          "CI: kétoldali 95%-os t a példányokon (a 10. futáson és a horgonyon z, lövészajjal), a mátrix pontbecslésére feltételesen. "
          "Szorzó: korrigált karátlag / nyers karátlag; zárójelben a SPAM-bootstrap 95%-os tartománya.", "",
          "| futás | kar | N | mért q. | nyers P(opt) [95% CI] | korr. P(opt) [95% CI] | szorzó [SPAM 95%] | nyers érv. | korr. érv. | érv.-szorzó | korr. utószűrt | > 6,25%: nyers → korr. |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, r in R.items():
        for a, info in r["arms"].items():
            rw, cr, bs = r["raw"], r["corrected"], r["bootstrap_numeric"]
            m = cr[f"arm|{a}|opt"] / rw[f"arm|{a}|opt"]
            mv = cr[f"arm|{a}|valid"] / rw[f"arm|{a}|valid"]
            L.append(f"| {r['label']} | `{a}` | {len(info['names'])} | {len(info['measured_physical_qubits'])} | "
                     f"{f2(rw[f'arm|{a}|opt'])} {ci(rw[f'arm|{a}|opt_lo'], rw[f'arm|{a}|opt_hi'])} | "
                     f"{f2(cr[f'arm|{a}|opt'])} {ci(cr[f'arm|{a}|opt_lo'], cr[f'arm|{a}|opt_hi'])} | "
                     f"{fr(m)} [{fr(bs[f'mult|{a}|opt']['p2_5'])}; {fr(bs[f'mult|{a}|opt']['p97_5'])}] | "
                     f"{f2(rw[f'arm|{a}|valid'], 1)} | {f2(cr[f'arm|{a}|valid'], 1)} | {fr(mv)} | {f2(cr[f'arm|{a}|post'])} | "
                     f"{rw[f'arm|{a}|n_above']} → {cr[f'arm|{a}|n_above']} / {len(info['names'])} |")
    L.append("")
    # T4 szabályok
    L += ["### T4. Az előre rögzített szabályok a nyers és a korrigált példányértékeken", "",
          "Határok: a terv saját szabálya (10. futás és 8q2: egyoldali 95%; 8q3 D1a és 8q4: kétoldali 95%; 8q3 D1b: 90%). "
          "A rögzített döntés a nyers oszlop; a korrigált oszlop leíró. Bootstrap: a SPAM-replikációk hány százalékában adja a szabály a korrigált pontbecslés címkéjét, illetve a nyers címkét.", "",
          "| futás | szabály | nyers: érték [határok] → címke | korrigált: érték [határok] → címke | bootstrap: = korr. / = nyers | V1 / V2 / V3 címke |",
          "|---|---|---|---|---|---|"]
    for k, r in R.items():
        rw, cr, bl = r["raw"], r["corrected"], r["bootstrap_labels"]
        for key in [x for x in cr if x.startswith("rule|") and x.endswith("|label")]:
            pre = key.rsplit("|", 1)[0]
            nm = pre.split("|")[1]
            if pre + "|mean" in cr:
                a = f"{f2(rw[pre + '|mean'])} {ci(rw[pre + '|lo'], rw[pre + '|hi'])} → {rw[key]}"
                b = f"{f2(cr[pre + '|mean'])} {ci(cr[pre + '|lo'], cr[pre + '|hi'])} → **{cr[key]}**"
                if pre + "|p_holm" in cr:
                    a += f" (Holm-p {fr(rw[pre + '|p_holm'], 4)})"
                    b += f" (Holm-p {fr(cr[pre + '|p_holm'], 4)})"
            else:
                a, b = rw[key], f"**{cr[key]}**"
            chg = "" if rw[key] == cr[key] else " ⚠ változik"
            vv = [r["v1_projection"][key], r["v2_readout_error"][key], r["v3_prob_meas"][key]]
            vtxt = "mind a korrigálttal azonos" if all(v == cr[key] for v in vv) else " / ".join(vv)
            L.append(f"| {r['label']} | {nm} | {a} | {b}{chg} | {fr(100 * bl[key]['same_as_corrected'], 1)}% / "
                     f"{fr(100 * bl[key]['same_as_raw'], 1)}% | {vtxt} |")
    L.append("")
    # T5 alapvonal
    L += ["### T5. A c8_r3 a 6,25%-hoz (korrigált összevetés csak leíró)", "",
          "Egyoldali 95%-os határok (8q2: a D1 szabálya; 8q3, 8q4: ugyanez a szabály, alapvonal-döntés ott nem volt; 10. futás: a D1 z-szabálya). "
          "SPAM-bootstrap: a replikációk hány százalékában van a korrigált alsó határ 6,25% fölött.", "",
          "| futás | nyers [határok] → címke | korrigált [határok] → címke | SPAM 95% a korr. átlagra | alsó határ > 6,25% (bootstrap) |",
          "|---|---|---|---|---|"]
    for k, r in R.items():
        rw, cr, bs = r["raw"], r["corrected"], r["bootstrap_numeric"]
        frac = r["bootstrap_labels"]["base|c8|label"]["dist"].get("TELJESÜL", 0) / ALL["B"]
        L.append(f"| {r['label']} | {f2(rw['base|c8|mean'])} {ci(rw['base|c8|lo'], rw['base|c8|hi'])} → {rw['base|c8|label']} | "
                 f"{f2(cr['base|c8|mean'])} {ci(cr['base|c8|lo'], cr['base|c8|hi'])} → {cr['base|c8|label']} | "
                 f"[{f2(bs['base|c8|mean']['p2_5'])}; {f2(bs['base|c8|mean']['p97_5'])}] | "
                 f"{fr(100 * frac, 1)}% (alsó határ SPAM 95%: [{f2(bs['base|c8|lo']['p2_5'])}; {f2(bs['base|c8|lo']['p97_5'])}]) |")
    L.append("")
    # T6 különbségek
    L += ["### T6. Különbségek korrigálva (pont, kétoldali 95%)", "",
          "Növekmény: korrigált − nyers karátlag. Arány: c8 / másik kar karátlaga.", "",
          "| futás | különbség | nyers [95%] | korrigált [95%] | változás | c8 növekménye | másik kar növekménye | arány nyers → korr. | SPAM 95% a korr. különbségre |",
          "|---|---|---|---|---|---|---|---|---|"]
    for k, r in R.items():
        rw, cr, bs = r["raw"], r["corrected"], r["bootstrap_numeric"]
        for key in [x for x in cr if x.startswith("diff|") and x.endswith("|mean")]:
            pre = key.rsplit("|", 1)[0]
            other = pre.split("|")[1].split("-", 1)[1]
            dc = cr["arm|c8_r3|opt"] - rw["arm|c8_r3|opt"]
            do = cr[f"arm|{other}|opt"] - rw[f"arm|{other}|opt"]
            rr = (rw["arm|c8_r3|opt"] / rw[f"arm|{other}|opt"], cr["arm|c8_r3|opt"] / cr[f"arm|{other}|opt"])
            L.append(f"| {r['label']} | c8_r3 − {other} | {f2(rw[key])} {ci(rw[pre + '|lo'], rw[pre + '|hi'])} | "
                     f"{f2(cr[key])} {ci(cr[pre + '|lo'], cr[pre + '|hi'])} | {sg(cr[key] - rw[key])} | "
                     f"{sg(dc)} | {sg(do)} | {fr(rr[0], 2)} → {fr(rr[1], 2)} | [{f2(bs[key]['p2_5'])}; {f2(bs[key]['p97_5'])}] |")
    L.append("")
    # T7 érzékenység
    L += ["### T7. Érzékenység: a fő számok a négy becslővel", "",
          "Elsődleges: SPAM-mátrix, lineáris opt-komponens. V1: ugyanaz a mátrix, vetítés a szimplexre. V2: `readout_error` (szimmetrikus). "
          "V3: `prob_meas1_prep0` / `prob_meas0_prep1`.", "",
          "| futás | mennyiség | nyers | elsődleges | V1 vetítés | V2 readout_error | V3 prob_meas |", "|---|---|---|---|---|---|---|"]
    for k, r in R.items():
        keys = [f"arm|{a}|opt" for a in r["arms"] if not a.startswith("anchor")] + [x for x in r["corrected"] if x.startswith("diff|") and x.endswith("|mean")]
        keys += [f"arm|{a}|valid" for a in r["arms"] if not a.startswith("anchor")]
        for key in keys:
            nm = key.split("|")
            lab = (f"P(opt) {nm[1]}" if nm[2] == "opt" else f"érvényes {nm[1]}") if nm[0] == "arm" else f"Δ {nm[1].replace('-', ' − ')}"
            L.append(f"| {r['label']} | {lab} | {f2(r['raw'][key])} | {f2(r['corrected'][key])} | {f2(r['v1_projection'][key])} | "
                     f"{f2(r['v2_readout_error'][key])} | {f2(r['v3_prob_meas'][key])} |")
    L.append("")
    nneg = {r["label"]: r["n_negative_corr"] for r in R.values()}
    L += [f"Negatív korrigált P(opt) példányérték (elsődleges becslő, levágás nélkül): "
          + ", ".join(f"{k}: {v}" for k, v in nneg.items()) + ".", ""]
    negm = {}
    for r in R.values():
        for a, info in r["arms"].items():
            if a.startswith("anchor"):
                continue
            negm[(r["label"], a)] = float(np.mean([r["per_circuit"][n]["neg_mass"] for n in info["names"]]))
    L += ["A kvázi-eloszlás negatív tömegének átlaga áramkörönként (ezt a V1 vetítés tünteti el): "
          + "; ".join(f"{k[0]} `{k[1]}`: {f2(v, 1)}%" for k, v in negm.items()) + ".", "", MD_END]
    block = "\n".join(L)
    p = os.path.join(HERE, "mitigacio.md")
    if os.path.exists(p):
        txt = open(p, encoding="utf-8").read()
        if MD_START in txt and MD_END in txt:
            pre, rest = txt.split(MD_START, 1)
            post = rest.split(MD_END, 1)[1]
            txt = pre + block + post
        else:
            txt = txt.rstrip() + "\n\n" + block + "\n"
    else:
        txt = "# Kiolvasási korrekció a meglévő hardveres eredményeken\n\n" + block + "\n"
    with open(p, "w", encoding="utf-8") as f:
        f.write(txt)


if __name__ == "__main__":
    main()
