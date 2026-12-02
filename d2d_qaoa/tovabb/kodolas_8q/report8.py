"""A kodolas_8q.md táblázatai a JSON-okból (stdout: markdown). Használat: python report8.py > tables8.md"""
import os
import sys
from collections import defaultdict

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import enc8 as E  # noqa: E402


def pct(x, d=1):
    return "–" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{100 * x:.{d}f}".replace(".", ",")


def j(name):
    p = os.path.join(HERE, name)
    return E.load_json(p) if os.path.exists(p) else None


def ideal_tables():
    ev, sel = j("ramps8_eval.json"), j("ramps8_selection.json")
    if not ev:
        return
    s = ev["summary"]
    print("### Ideális P(opt), 30 tesztpéldány átlaga\n")
    print("| r | (a) = (c) KM, cp_seq | (c) pontos 3×3 keverő | (b) bin, nyers szabály: λ / P(opt) / érvényes | (b) utószűrt szabály: λ / P(opt) / utószűrt / érvényes | (d) dw, nyers szabály: λ / P(opt) / érvényes | (d) utószűrt szabály: λ / P(opt) / utószűrt / érvényes |")
    print("|---|---|---|---|---|---|---|")
    for r in range(1, 7):
        a = s[f"a12_c8|{r}"]
        ce = s[f"c8_exact|{r}"]
        cells = [str(r), pct(a["p_opt"]), pct(ce["p_opt"])]
        for enc in ("bin", "dw"):
            n = s[f"{enc}|{r}|nyers"]
            u = s[f"{enc}|{r}|utoszurt"]
            cells.append(f"{n['lam']} / {pct(n['p_opt'])} / {pct(n['feasible'], 0)}")
            cells.append(f"{u['lam']} / {pct(u['p_opt'])} / {pct(u['post'])} / {pct(u['feasible'], 0)}")
        print("| " + " | ".join(cells) + " |")
    print()
    print("A büntetett minimum érvénytelen (a 40 kiválasztó + teszt példányból):")
    print()
    print("| λ | " + " | ".join(E.lam_name(f) for f in E.LAM_FACTORS) + " |")
    print("|---|" + "---|" * len(E.LAM_FACTORS))
    for enc in ("bin", "dw"):
        print(f"| {enc} | " + " | ".join(str(ev["penalised_min_invalid"][f"{enc}|{E.lam_name(f)}"]["n_invalid"]) for f in E.LAM_FACTORS) + " |")
    print()
    print("Kiválasztó halmaz (10 példány), átlagos nyers P(opt) λ szerint (büntetőtagos, a λ-nként energiaszabállyal választott rámpával):\n")
    print("| kód | r | " + " | ".join(E.lam_name(f) for f in E.LAM_FACTORS) + " |")
    print("|---|---|" + "---|" * len(E.LAM_FACTORS))
    for enc in ("bin", "dw"):
        for r in range(1, 7):
            print(f"| {enc} | {r} | " + " | ".join(pct(sel["entries"][f"{enc}|{r}|{E.lam_name(f)}"]["sel_p_opt"]) for f in E.LAM_FACTORS) + " |")
    print()


def cost_tables():
    hc = j("hwcost8.json")
    if not hc:
        return
    g = defaultdict(list)
    for x in hc["rows"]:
        g[(x["fam"], x["placement"], x["r"])].append(x)
    print("### CZ-szám és időtartam (FakeKingston, level 3, 10 fordítómag közül a legkevesebb CZ)\n")
    print("| változat | r | gyűrű: CZ | gyűrű: µs | gyűrű: proxy | szabad: CZ | szabad: µs | szabad: proxy |")
    print("|---|---|---|---|---|---|---|---|")
    lbl = {"a12": "(a) 12q one-hot KM", "c8": "(c) 8q KM", "b8": "(b) 8q bin + bünt.", "d8": "(d) 8q dw + bünt."}
    for fam in ("a12", "c8", "b8", "d8"):
        for r in range(1, 7):
            ring, free = g.get((fam, "ring", r)), g.get((fam, "free", r))
            if not ring and not free:
                continue
            def c(rows, k, f=lambda v: str(int(v))):
                return f(min(x[k] for x in rows)) if rows else "–"
            print(f"| {lbl[fam]} | {r} | {c(ring, 'cz')} | {c(ring, 'duration_us', lambda v: f'{v:.1f}'.replace('.', ','))} | "
                  f"{c(ring, 'success_proxy', lambda v: f'{v:.3f}'.replace('.', ','))} | {c(free, 'cz')} | "
                  f"{c(free, 'duration_us', lambda v: f'{v:.1f}'.replace('.', ','))} | {c(free, 'success_proxy', lambda v: f'{v:.3f}'.replace('.', ','))} |")
    print()
    ring = hc["meta"]["ring"]
    print("Elrendezés a gyűrűn (logikai qubit -> fizikai qubit): " + "; ".join(
        f"{k}: {v.get('physical') or [ring[i] for i in v['layout']]}" for k, v in hc["layouts"].items()))
    print()


def noisy_tables():
    nz, an = j("noisy8.json"), j("noisy8_anchor.json")
    for extra in ("noisy8_bd.json", "noisy8_extra.json"):
        if nz and j(extra):
            nz = dict(nz, rows=nz["rows"] + j(extra)["rows"])
    if nz:
        seen, rows_u = set(), []
        for x in nz["rows"]:
            k = (x["fam"], x["r"], x["seed"], x["model"])
            if k not in seen:
                seen.add(k)
                rows_u.append(x)
        nz = dict(nz, rows=rows_u)
    if an:
        print("### Horgony: 12 qubites KM r = 3 (a Q1 ISA-ja), M1 a Q1-kalibrációval vs a Q1 mért értéke (1013/1016/1019 átlaga)\n")
        print("| | érvényes | nyers P(opt) | utószűrt |")
        print("|---|---|---|---|")
        for v, rows in an["model"].items():
            print(f"| M1 {v} | {pct(np.mean([r['valid'] for r in rows]))} | {pct(np.mean([r['p_opt_raw'] for r in rows]), 2)} | {pct(np.mean([r['p_opt_post'] for r in rows]))} |")
        m = an["measured_mean"]
        print(f"| **Q1 mért (8. futás)** | {pct(m['valid'])} | {pct(m['p_opt_raw'], 2)} | {pct(m['p_opt_post'])} |")
        print()
    if not nz:
        return
    g = defaultdict(list)
    for x in nz["rows"]:
        g[(x["fam"], x["r"], x["model"])].append(x)
    P3 = (1013, 1016, 1019)
    lbl = {"a12": "(a) 12q KM", "c8": "(c) 8q KM", "b8": "(b) 8q bin + bünt.", "d8": "(d) 8q dw + bünt."}
    print("### Zajos szimuláció (M1 = Q1-kalibráció; FK = FakeKingston): nyers P(opt), érvényes arány, utószűrt P(opt)\n")
    print("A „3 p.” oszlopok a csomag példányainak (1013, 1016, 1019) átlaga, az „összes” az összes szimulált tesztpéldányé (n zárójelben).\n")
    print("| változat | r | modell | CZ | µs | ideális P(opt), 3 p. | érvényes, 3 p. | **nyers P(opt), 3 p.** | utószűrt, 3 p. | nyers, összes (n) | > 6,25% (példány) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    order = {"a12": 0, "c8": 1, "b8": 2, "d8": 3}
    for (fam, r, model) in sorted(g, key=lambda k: (order[k[0]], k[1], k[2])):
        if model not in ("M1:central", "FK"):
            continue
        rows = sorted(g[(fam, r, model)], key=lambda x: x["seed"])
        r3 = [x for x in rows if x["seed"] in P3]
        if len(r3) < 3:
            continue
        dur = f"{rows[0]['dur_us']:.1f}".replace(".", ",")
        ten = (pct(np.mean([x["p_opt_raw"] for x in rows]), 2) + f" ({len(rows)})") if len(rows) > 3 else "–"
        above = f"{sum(x['p_opt_raw'] > 0.0625 for x in rows)}/{len(rows)}"
        print(f"| {lbl[fam]} | {r} | {model.replace('M1:central', 'M1')} | {rows[0]['cz']} | {dur} | "
              f"{pct(np.mean([x['ideal']['p_opt_raw'] for x in r3]))} | {pct(np.mean([x['valid'] for x in r3]))} | "
              f"**{pct(np.mean([x['p_opt_raw'] for x in r3]), 2)}** | {pct(np.mean([x['p_opt_post'] for x in r3]))} | {ten} | {above} |")
    print()
    print("M1-paraméterváltozatok az 1013-as példányon (nyers P(opt), %):\n")
    vs = ["M1:central", "M1:zz6", "M1:zz12", "M1:t1_x0.75", "M1:t1_x1.67", "M1:kcz_x0.8", "M1:kcz_x1.25", "M1:sx_2x"]
    print("| változat | r | " + " | ".join(v[3:] for v in vs) + " |")
    print("|---|---|" + "---|" * len(vs))
    for fam, r in (("c8", 3), ("c8", 4), ("d8", 4)):
        cells = []
        for v in vs:
            x = [y for y in g.get((fam, r, v), []) if y["seed"] == 1013]
            cells.append(pct(x[0]["p_opt_raw"], 2) if x else "–")
        print(f"| {lbl[fam]} | {r} | " + " | ".join(cells) + " |")
    print()


if __name__ == "__main__":
    for st in (sys.stdout,):
        try:
            st.reconfigure(encoding="utf-8")
        except Exception:
            pass
    ideal_tables()
    cost_tables()
    noisy_tables()
