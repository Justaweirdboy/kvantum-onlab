"""mcmc.md osszeallitasa a results/*.json-bol (a szamok generaltak; a szoveg ebben a fajlban van)."""
import json, os, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")
S = json.load(open(os.path.join(R, "summary.json")))
Q = json.load(open(os.path.join(R, "qpu_est.json")))
CK = json.load(open(os.path.join(HERE, "checks.json"), encoding="utf-8"))
FIX = json.load(open(os.path.join(R, "fixed.json")))
PIPE = chr(124)


def g(x, f="{:.3g}"):
    return "-" if x is None else f.format(x)


PS = [p for p in (3, 4, 5, 6, 7) if str(p) in S["gap"]["1.0"]]


def checks_tab():
    keys = [("Q-a (M D M, exakt K3 keverő): max abs(Q-Q^T)", "Q-a: max|Q-Q^T|"),
            ("Q-b ((M D M)^2): max abs(Q-Q^T)", "Q-b: max|Q-Q^T|"),
            ("Q-c exakt exp(-itH): max abs(Q-Q^T)", "Layden egzakt: max|Q-Q^T|"),
            ("Q-c Trotter 1. rend n=3: max abs(Q-Q^T)", "Trotter1 n=3: max|Q-Q^T|"),
            ("Q-c Trotter 2. rend (Strang) n=3: max abs(Q-Q^T)", "Trotter2 n=3: max|Q-Q^T|"),
            ("Trotter-hiba (1. rend) n=3/12/48: max abs(Q-Q_exakt)", None),
            ("projekt soros keverő, M D M: max abs(Q-Q^T)", "Q-a soros keverővel (M D M): max|Q-Q^T|"),
            ("ugyanaz, tükrözött élsorrenddel (M^T D M)", "Q-a soros, tükrözött (M^T D M)?: max|Q-Q^T|"),
            ("projekt-rampa r=3 (változó szögek)", "projekt-rampa r=3 (nem palindrom): max|Q-Q^T|"),
            ("nem palindrom M D M D M (változó szögek)", "M(.1)D(.8)M(.3)D(.5)M(.2)M(.1) (nem palindrom): max|Q-Q^T|"),
            ("D(g/2) M D(g/2): max_g abs(Q(g)-Q(0)), g=0..5", "D(g/2)M D(g/2): max_g |Q(g)-Q(0)|"),
            ("D M D: max abs(Q - regiszterenkénti szorzat)", "D M D: max|Q - szorzat(regiszterenkénti)|"),
            ("M D M: max_g abs(Q(g)-Q(0)), g=0.3..2.9 (nem triviális)", "M D M: max_g |Q(g)-Q(0)|  (nem triv.)")]
    ps = list(CK)
    L = ["| ellenőrzés | " + " | ".join(ps) + " |", "|---|" + "---|" * len(ps)]
    for lab, key in keys:
        if key is None:
            vals = [f"{CK[p]['Trotter1 n=3: max|Q-Q_egzakt|']:.0e} / {CK[p]['Trotter1 n=12: max|Q-Q_egzakt|']:.0e} / {CK[p]['Trotter1 n=48: max|Q-Q_egzakt|']:.0e}" for p in ps]
        else:
            vals = [f"{CK[p][key]:.1e}" for p in ps]
        L.append(f"| {lab} | " + " | ".join(vals) + " |")
    return "\n".join(L)


def gtab(T, cols, labels):
    d = S["gap"][T]
    L = ["| p | n | " + " | ".join(labels) + " |", "|---|---|" + "---|" * len(cols)]
    for p in PS:
        r = d.get(str(p))
        if r and r.get(cols[0]) is not None:
            L.append(f"| {p} | {S['gap'][T + '_n'][str(p)]} | " + " | ".join(g(r.get(c)) for c in cols) + " |")
    return "\n".join(L)


def etab(Ts, names, labels):
    L = ["| javaslat | " + " | ".join(f"T={T}" for T in Ts) + " |", "|---|" + "---|" * len(Ts)]
    for nm, lb in zip(names, labels):
        row = []
        for T in Ts:
            e = S["exponent"][T].get(nm)
            row.append(f"{e[0]:.2f} [{e[1][0]:.2f}; {e[1][1]:.2f}]" if e else "-")
        L.append(f"| {lb} | " + " | ".join(row) + " |")
    return "\n".join(L)


def stab(taus, names, labels):
    L = ["| javaslat | " + " | ".join(f"tau={t}" for t in taus) + " |", "|---|" + "---|" * len(taus)]
    for nm, lb in zip(names, labels):
        row = []
        for t in taus:
            e = S["sigma"][t][nm]["k"]
            row.append(f"{e[0]:.2f} [{e[1][0]:.2f}; {e[1][1]:.2f}]" if e else "-")
        L.append(f"| {lb} | " + " | ".join(row) + " |")
    return "\n".join(L)


def htab():
    h = S["hit"]
    ps = [p for p in ("3", "4", "5", "6", "7") if p in h]
    names = [k for k in h[ps[-1]] if not k.startswith("_")]
    L = ["| módszer | " + " | ".join(f"p={p}" for p in ps) + " | k_hit |", "|---|" + "---|" * (len(ps) + 1)]
    for n in names:
        k = S["hit_scaling_exponent_3^(k p)"].get(n)
        L.append(f"| {n} | " + " | ".join(g(h[p].get(n), "{:.1f}") for p in ps) + f" | {g(k, '{:.2f}')} |")
    L.append("| (példányszám) | " + " | ".join(str(h[p]["_n"]) for p in ps) + " | |")
    return "\n".join(L)


def ntab(p="5"):
    N = S["noise"][p]
    models = ["flip_p0.02", "flip_p0.05", "flip_p0.1", "homog_a0.05", "asym_a0.05", "asym_a0.10"]
    L = ["| modell | érvényes arány | TV Q-a T=2 | TV Q-a T=4 | TV Q-c T=2 | lassulás Q-a | lassulás Q-c |", "|---|---|---|---|---|---|---|"]
    for m in models:
        a2, a4, c2 = N[f"a{PIPE}{m}{PIPE}2.0"], N[f"a{PIPE}{m}{PIPE}4.0"], N[f"c{PIPE}{m}{PIPE}2.0"]
        L.append(f"| {m} | {a2['valid_mean']:.2f} | {a2['tv_med']:.4f} | {a4['tv_med']:.4f} | {c2['tv_med']:.4f} | {a2['hit_ratio_gm']:.2f}x | {c2['hit_ratio_gm']:.2f}x |")
    return "\n".join(L)


def gatetab():
    G = S["noise"]["gate_p3"]
    L = ["| T | TV ideális | TV kapuszintű | TV kimeneti modell | asszimetria (max abs Q-Q^T) kapu / modell | lassulás kapu / modell |", "|---|---|---|---|---|---|"]
    for T in ("1.0", "2.0", "4.0", "8.0"):
        a = G[T]
        L.append(f"| {T} | {a['ideal']['tv_med']:.1e} | {a['gate']['tv_med']:.4f} | {a['endmodel']['tv_med']:.4f} | {a['gate']['asym_med']:.3f} / {a['endmodel']['asym_med']:.3f} | {a['gate']['hit_med'] / a['ideal']['hit_med']:.2f}x / {a['endmodel']['hit_med'] / a['ideal']['hit_med']:.2f}x |")
    return "\n".join(L)


def qtab():
    agg = collections.defaultdict(list)
    for k, r in Q.items():
        seed, f, nm, T = k.split(PIPE)
        if f != "a":
            continue
        for Ls in (250, 1000, 4000):
            x = r[f"L{Ls}"]
            agg[(nm, T, Ls)].append((x["gap_sym_med"] / r["gap_true"], x["gap_hastings_med"] / r["gap_true"],
                                      (x["gap_sym_q"][1] - x["gap_sym_q"][0]) / r["gap_true"], x["hit_sym_med"] / r["hit_true"], r["valid_frac"]))
    L = ["| zaj | T | lövés/sor | érvényes arány | gap(Q^_sym)/gap(igazi), medián | gap(Q^, Hastings)/igazi | 10-90% sáv / igazi | találati idő becsült/igazi |", "|---|---|---|---|---|---|---|---|"]
    for (nm, T, Ls), v in sorted(agg.items()):
        if T in ("T1.0", "T2.0") and Ls in (250, 1000, 4000):
            a = np.mean(v, axis=0)
            L.append(f"| {nm} | {T[1:]} | {Ls} | {a[4]:.2f} | {a[0]:.3f} | {a[1]:.3f} | {a[2]:.2f} | {a[3]:.3f} |")
    return "\n".join(L)


TEXT = open(os.path.join(HERE, "mcmc_text.md"), encoding="utf-8").read()
rep = dict(CHECKS=checks_tab(),
           GAP1=gtab("1.0", ["a_best", "a_fixed", "b_best", "b_fixed", "c_best", "c_fixed", "a_gamma0", "egyenletes", "lokalis_egyenletes", "lokalis_hofurdo"],
                     ["Q-a opt", "Q-a fix", "Q-b opt", "Q-b fix", "Q-c opt", "Q-c fix", "γ=0 opt", "egyenl.", "lok. egyenl.", "lok. hőfürdő"]),
           GAP2=gtab("2.0", ["a_best", "a_fixed", "b_best", "b_fixed", "c_best", "c_fixed", "a_gamma0", "egyenletes", "lokalis_egyenletes", "lokalis_hofurdo"],
                     ["Q-a opt", "Q-a fix", "Q-b opt", "Q-b fix", "Q-c opt", "Q-c fix", "γ=0 opt", "egyenl.", "lok. egyenl.", "lok. hőfürdő"]),
           EXP=etab(["0.5", "1.0", "2.0", "4.0"], ["a_best", "a_fixed", "b_best", "b_fixed", "c_best", "c_fixed", "a_gamma0", "egyenletes", "lokalis_egyenletes", "lokalis_hofurdo"],
                    ["Q-a rácsoptimum", "Q-a rögzített", "Q-b rácsoptimum", "Q-b rögzített", "Q-c rácsoptimum", "Q-c rögzített", "γ=0 (klasszikus szorzat) opt.", "egyenletes", "lokális (egyenletes újrasorsolás)", "lokális (hőfürdő)"]),
           SEXP=stab(["0.05", "0.1", "0.2", "0.4"], ["a", "b", "c", "gamma0_best", "egyenletes", "lokalis_egyenletes", "lokalis_hofurdo"],
                     ["Q-a rögzített", "Q-b rögzített", "Q-c rögzített", "γ=0 opt. β", "egyenletes", "lokális (egyenletes)", "lokális (hőfürdő)"]),
           HIT=htab(), NOISE5=ntab("5"), NOISE6=ntab("6"), GATE=gatetab(), QPU=qtab(),
           FIXED=json.dumps({k: v["params"] for k, v in FIX.items()}))
for k, v in rep.items():
    TEXT = TEXT.replace("{{" + k + "}}", v)

import re
PMAX = str(max(PS))


def _sub(m):
    kind, *a = m.group(1).split(":")
    if kind == "ex":
        e = S["exponent"][a[0]][a[1]]
        return f"{e[0]:.2f} [{e[1][0]:.2f}; {e[1][1]:.2f}]"
    if kind == "exk":
        return f"{S['exponent'][a[0]][a[1]][0]:.2f}"
    if kind == "sex":
        e = S["sigma"][a[0]][a[1]]["k"]
        return f"{e[0]:.2f} [{e[1][0]:.2f}; {e[1][1]:.2f}]"
    if kind == "hit":
        p = str(max(int(k) for k in S["hit"])) if a[0] == "max" else a[0]
        return f"{S['hit'][p][a[1]]:.0f}"
    if kind == "hitk":
        return f"{S['hit_scaling_exponent_3^(k p)'][a[0]]:.2f}"
    if kind == "gap":
        p = PMAX if a[1] == "max" else a[1]
        return f"{S['gap'][a[0]][p][a[2]]:.3g}"
    if kind == "pmax":
        return PMAX
    raise ValueError(m.group(0))


TEXT = re.sub(r"\{\{((?:ex|exk|sex|hit|hitk|gap|pmax)[^}]*)\}\}", _sub, TEXT)
open(os.path.join(HERE, "mcmc.md"), "w", encoding="utf-8").write(TEXT)
print("ok", len(TEXT))
