"""2. resz kiertekelese: corr_p{p}_{key}.json -> corr_an.json, corr_tablak.md.
phi_m = atl_i log(P_m/P_szorzat) / atl_i log(P_pontos/P_szorzat); degeneralt optimumu peldanyok kulon."""
import glob
import json
import math
import os
import sys

sys.dont_write_bytecode = True
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PS = (6, 8, 10, 12)
KEYS = ("proj12", "E12", "E32", "E64")
MODELS = ("prod", "tree", "pair", "triple")


def pc(x, d=2):
    return f"{100*x:.{d}f}".replace(".", ",")


def f2(x):
    return "–" if x is None or not math.isfinite(x) else f"{x:.2f}".replace(".", ",")


def phi(rows, m):
    rows = [r for r in rows if m in r]
    if not rows:
        return None
    num = np.mean([math.log(r[m] / r["prod"]) for r in rows])
    den = np.mean([math.log(r["exact"] / r["prod"]) for r in rows])
    return float(num / den)


def verdict(ph):
    t, pa, tr = ph.get("tree"), ph.get("pair"), ph.get("triple")
    if pa is not None and pa >= 0.8:
        v = "a páros (hurkos) modell elég"
    elif pa is not None and tr is not None and tr >= 0.8:
        v = "harmadrendű kell"
    elif pa is not None:
        v = "ennél is magasabb rendű"
    else:
        v = "–"
    if t is not None and t < 0.5:
        v = "a nyereség nagy része fánál magasabb rendű; " + v
    return v


def main():
    out = {}
    L = ["### P(opt) modellenként a tesztpéldányokon (átlag, %), φ = a megfogott log-nyereség hányada", "",
         "| p | rámpa | n | pontos | szorzat | Chow–Liu | páros max-ent | harmadrendű | φ_fa | φ_páros | φ_hármas | KL szorzat / fa / páros (nat) | ítélet |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for p in PS:
        for key in KEYS:
            f = os.path.join(HERE, f"corr_p{p}_{key}.json")
            if not os.path.exists(f):
                continue
            d = json.load(open(f, encoding="utf-8"))
            rows = list(d["inst"].values())
            if not rows:
                continue
            ph = {m: phi(rows, m) for m in ("tree", "pair", "triple")}
            mean = {m: (float(np.mean([r[m] for r in rows])) if all(m in r for r in rows) else None) for m in MODELS}
            ntr = sum("triple" in r for r in rows)
            deg = [r for r in rows if r["n_opt"] > 1]
            nd = [r for r in rows if r["n_opt"] == 1]
            ent = dict(n=len(rows), n_triple=ntr, exact=float(np.mean([r["exact"] for r in rows])), mean=mean, phi=ph,
                       phi_nondeg={m: phi(nd, m) for m in ("tree", "pair", "triple")}, phi_deg={m: phi(deg, m) for m in ("tree", "pair", "triple")},
                       n_deg=len(deg), kl={m: float(np.mean([r["kl_" + m] for r in rows])) for m in ("prod", "tree", "pair")},
                       max_pair_err=float(max(r["pair_err"] for r in rows)), max_pair_sweeps=int(max(r["pair_sweeps"] for r in rows)),
                       tol=d["meta"]["tol"], verdict=verdict(ph))
            out[f"{p}|{key}"] = ent
            tm = mean["triple"]
            if tm is None and ntr:
                tm = float(np.mean([r["triple"] for r in rows if "triple" in r]))
            L.append(f"| {p} | {key} | {len(rows)}{'' if ntr in (0, len(rows)) else f' (hármas: {ntr})'} | {pc(ent['exact'])} | {pc(mean['prod'])} | {pc(mean['tree'])} | "
                     f"{pc(mean['pair'])} | {pc(tm) if tm is not None else '–'} | {f2(ph['tree'])} | {f2(ph['pair'])} | {f2(ph['triple'])} | "
                     f"{f2(ent['kl']['prod'])} / {f2(ent['kl']['tree'])} / {f2(ent['kl']['pair'])} | {ent['verdict']} |")
    L += ["", "### Degenerált (n_opt > 1) és nem degenerált példányok külön: φ_fa / φ_páros", "",
          "| p | rámpa | n_opt = 1 | n_opt > 1 (darab) |", "|---|---|---|---|"]
    for k, e in out.items():
        p, key = k.split("|")
        L.append(f"| {p} | {key} | {f2(e['phi_nondeg']['tree'])} / {f2(e['phi_nondeg']['pair'])} | "
                 f"{f2(e['phi_deg']['tree'])} / {f2(e['phi_deg']['pair'])} ({e['n_deg']}) |")
    json.dump(out, open(os.path.join(HERE, "corr_an.json"), "w", encoding="utf-8"))
    open(os.path.join(HERE, "corr_tablak.md"), "w", encoding="utf-8").write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
