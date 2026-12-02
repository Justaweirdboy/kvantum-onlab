"""A mcmc.md szamszeru tablait allitja elo (results/summary.json, checks.json, qpu_est.json alapjan) -> results/md_tables.md"""
import json, os, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")
S = json.load(open(os.path.join(R, "summary.json")))
CK = json.load(open(os.path.join(HERE, "checks.json"), encoding="utf-8"))
out = []


def g(x, f="{:.3g}"):
    return "-" if x is None else f.format(x)


# 1. szimmetria / trivialitas
keys = [("Q-a, exakt K3 keverő: max|Q-Q^T|", "Q-a: max|Q-Q^T|"),
        ("Q-b: max|Q-Q^T|", "Q-b: max|Q-Q^T|"),
        ("Layden exakt: max|Q-Q^T|", "Layden egzakt: max|Q-Q^T|"),
        ("Layden Trotter 1. rend, n=3: max|Q-Q^T|", "Trotter1 n=3: max|Q-Q^T|"),
        ("Layden Trotter 2. rend (Strang), n=3: max|Q-Q^T|", "Trotter2 n=3: max|Q-Q^T|"),
        ("Trotter-hiba 1. rend n=3 / 12 / 48: max|Q-Q_exakt|", None),
        ("projekt soros keverő (élek egymás után), M D M: max|Q-Q^T|", "Q-a soros keverővel (M D M): max|Q-Q^T|"),
        ("ugyanaz tükrözve (M^T D M): max|Q-Q^T|", "Q-a soros, tükrözött (M^T D M)?: max|Q-Q^T|"),
        ("projekt-rampa r=3 (változó szögek): max|Q-Q^T|", "projekt-rampa r=3 (nem palindrom): max|Q-Q^T|"),
        ("nem palindrom M D M D M: max|Q-Q^T|", "M(.1)D(.8)M(.3)D(.5)M(.2)M(.1) (nem palindrom): max|Q-Q^T|"),
        ("D(g/2) M D(g/2): max_g |Q(g)-Q(0)|", "D(g/2)M D(g/2): max_g |Q(g)-Q(0)|"),
        ("D M D: max|Q - regiszterenkénti szorzat|", "D M D: max|Q - szorzat(regiszterenkénti)|"),
        ("M D M: max_g |Q(g)-Q(0)|", "M D M: max_g |Q(g)-Q(0)|  (nem triv.)")]
ps = [k for k in CK]
out.append("| ellenőrzés | " + " | ".join(ps) + " |")
out.append("|---|" + "---|" * len(ps))
for lab, key in keys:
    if key is None:
        vals = [f"{CK[p]['Trotter1 n=3: max|Q-Q_egzakt|']:.1e} / {CK[p]['Trotter1 n=12: max|Q-Q_egzakt|']:.1e} / {CK[p]['Trotter1 n=48: max|Q-Q_egzakt|']:.1e}" for p in ps]
    else:
        vals = [f"{CK[p][key]:.2e}" for p in ps]
    lab = lab.replace(chr(124), chr(92) + chr(124))
    out.append(f"| {lab} | " + " | ".join(vals) + " |")
open(os.path.join(R, "md_tables_checks.md"), "w", encoding="utf-8").write("\n".join(out))
print("\n".join(out))
