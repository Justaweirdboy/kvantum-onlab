"""Tablak es abrak a soprasbol -> tablak.md, abra_*.png, stats.json"""
import json
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import nz_common as Z
import nz_sweep as W

H = Z.HERE
main = W.lj(W.P("sweep_main.json"))["rows"]
quant = W.lj(W.P("sweep_quant.json"))["rows"]
gaprows = W.lj(W.P("sweep_gap.json"))["rows"]
ramp = W.lj(W.P("ramp_kontroll.json"), [])
PS, XS = W.PS, W.XS
COL = {4: "#8ab8ec", 5: "#4f93dd", 6: "#2a78d6", 7: "#1f4f9c", 8: "#0c2d5e"}
LAMCOL = {0.0: "#eb6834", 0.5: "#e0a020", 1.0: "#2a78d6"}

G = defaultdict(list)
for r in main:
    G[(r["p"], r["lam"], r["x"])].append(r)
for r in main:
    r["b_triv"] = max(r["b_uniform"], r["b_norefuse"], r["b_br"], r["b_inf_rule"])


def col(rows, k):
    return np.array([r[k] for r in rows], dtype=float)


def mean(rows, k):
    return float(col(rows, k).mean())


def med(rows, k):
    return float(np.median(col(rows, k)))


def paired(p, lam, x, xref, f, log=False):
    a = {r["i"]: r for r in G[(p, lam, x)]}
    b = {r["i"]: r for r in G[(p, lam, xref)]}
    d = []
    for i in a:
        va, vb = f(a[i]), f(b[i])
        d.append(np.log(va / vb) if log else va - vb)
    return Z.ci_mean(d, seed=7)


L = []
def md(s=""):
    L.append(s)


# ---------------------------------------------------------------- 0) default-gamma ellenorzes
md("## T0. Az alap (GAMMA_MULT = (1,25; 3,75), gamma in [10,30]) peldanyok elutasitasa a sajat magjainkon (5000..5059), a projekt ertekeihez kepest")
md("| p | qubit | optimum elutasit (>=1 par) | atlagos elutasitott arany | x_alap = atlag(20/Ibar) |")
md("|---|---|---|---|---|")
t0 = {}
for p in PS:
    fr, any_, xd = [], [], []
    for i in range(60):
        inst = Z.base_instance(p, 5000 + i)
        c = Z.cost_tensor(inst).ravel()
        io = c <= c.min() + Z.TOL
        rc = Z.refusal_counts(p)[io]
        fr.append(rc.mean() / p)
        any_.append(rc.min() >= 1)
        xd.append(inst["gamma"].mean() / Z.tot_interference(inst).mean())
    t0[p] = dict(any=float(np.mean(any_)), frac=float(np.mean(fr)), xdef=float(np.mean(xd)))
    md(f"| {p} | {3*p} | {np.mean(any_)*100:.0f}% | {np.mean(fr)*100:.1f}% | {np.mean(xd):.2f} |")
md()

# ---------------------------------------------------------------- 1) fo tablak (lam=1)
HDR = "| x | elutasitott arany | opt. elutasit (>=1) | n_opt (med) | 1-opt min. (gyenge, med) | szigoru min. (med) | optimum medencéje | SA | QAOA r=4 | r=8 | r=12 | medencetomeg r=12 | triv. max (nem-orak.) | informalt orakulum |"
SEP = "|" + "---|" * 14
stats = {}
for p in PS:
    md(f"## T1.{p}. p = {p} ({3*p} qubit, {3**p} allapot), csatornaaszimmetria lam = 1; 20 peldany/pont (P(opt) ertekek atlagok)")
    md(HDR)
    md(SEP)
    for x in XS:
        R = G[(p, 1.0, x)]
        md(f"| {x} | {mean(R,'ref_mean')*100:.0f}% | {mean(R,'opt_refuses')*100:.0f}% | {med(R,'n_opt'):.0f} | {med(R,'n_locmin'):.0f} | {med(R,'n_locmin_strict'):.0f} | "
           f"{mean(R,'basin_opt')*100:.1f}% | {mean(R,'sa')*100:.1f}% | {mean(R,'q4')*100:.1f}% | {mean(R,'q8')*100:.1f}% | {mean(R,'q12')*100:.1f}% | {mean(R,'h12')*100:.1f}% | "
           f"{mean(R,'b_triv')*100:.1f}% | {mean(R,'b_inf_oracle')*100:.1f}% |")
    md()

# ---------------------------------------------------------------- 2) lam-hatas
md("## T2. A csatornaaszimmetria skalaja (lam) hatasa, p = 6 es 8; x = 0,3 / 0,6 / 1,0")
md("| p | x | lam | elutasitott arany | n_opt (med) | szigoru min. (med) | optimum medencéje | SA | QAOA r=12 | medencetomeg r=12 |")
md("|---|---|---|---|---|---|---|---|---|---|")
for p in (6, 8):
    for x in (0.3, 0.6, 1.0):
        for lam in W.LAMS:
            R = G[(p, lam, x)]
            md(f"| {p} | {x} | {lam} | {mean(R,'ref_mean')*100:.0f}% | {med(R,'n_opt'):.0f} | {med(R,'n_locmin_strict'):.0f} | {mean(R,'basin_opt')*100:.1f}% | {mean(R,'sa')*100:.1f}% | {mean(R,'q12')*100:.1f}% | {mean(R,'h12')*100:.1f}% |")
md()

# ---------------------------------------------------------------- 3) parositott kulonbsegek (refuzalatlan referencia x=1,3)
md("## T3. Parositott kulonbsegek az elutasitas nelkuli referenciahoz (x = 1,3), lam = 1: atlag [95% bootstrap CI], 20 peldany")
md("| p | x | elutasitott arany | log(szigoru min.) kulonbseg | medence (pont) | SA (pont) | QAOA r=12 (pont) | medencetomeg r=12 (pont) | QAOA-1opt: q12-medence (pont) |")
md("|---|---|---|---|---|---|---|---|---|")
paired_tab = {}
for p in PS:
    for x in (0.2, 0.4, 0.6, 0.8, 0.9, 1.0):
        d_ls = paired(p, 1.0, x, 1.3, lambda r: np.log(max(r["n_locmin_strict"], 1)))
        d_b = paired(p, 1.0, x, 1.3, lambda r: r["basin_opt"] * 100)
        d_sa = paired(p, 1.0, x, 1.3, lambda r: r["sa"] * 100)
        d_q = paired(p, 1.0, x, 1.3, lambda r: r["q12"] * 100)
        d_h = paired(p, 1.0, x, 1.3, lambda r: r["h12"] * 100)
        d_qb = paired(p, 1.0, x, 1.3, lambda r: (r["q12"] - r["basin_opt"]) * 100)
        paired_tab[f"{p}|{x}"] = dict(ls=d_ls, b=d_b, sa=d_sa, q=d_q, h=d_h, qb=d_qb)
        f = lambda t: f"{t[0]:+.1f} [{t[1]:+.1f}; {t[2]:+.1f}]"
        md(f"| {p} | {x} | {mean(G[(p,1.0,x)],'ref_mean')*100:.0f}% | {d_ls[0]:+.2f} [{d_ls[1]:+.2f}; {d_ls[2]:+.2f}] | {f(d_b)} | {f(d_sa)} | {f(d_q)} | {f(d_h)} | {f(d_qb)} |")
md()

# ---------------------------------------------------------------- 4) QAOA vs 1-opt vs SA kulonbseg x mentén
md("## T4. QAOA es lokalis keresés kozti kulonbseg (lam = 1): P(opt)_QAOA(r) / P(opt)_1-opt, es a hibrid (QAOA+1-opt) / 1-opt aranya")
md("| p | x | q12 / 1-opt | q12 / SA | hibrid/1-opt (medencetomeg r=4) | r=8 | r=12 |")
md("|---|---|---|---|---|---|---|")
for p in PS:
    for x in (0.2, 0.4, 0.6, 0.8, 1.0, 1.3):
        R = G[(p, 1.0, x)]
        md(f"| {p} | {x} | {mean(R,'q12')/mean(R,'basin_opt'):.2f} | {mean(R,'q12')/mean(R,'sa'):.2f} | {mean(R,'h4')/mean(R,'basin_opt'):.2f} | {mean(R,'h8')/mean(R,'basin_opt'):.2f} | {mean(R,'h12')/mean(R,'basin_opt'):.2f} |")
md()

# ---------------------------------------------------------------- 5) kvantilis valtozat
QG = defaultdict(list)
for r in quant:
    QG[(r["p"], r["variant"], r.get("q", r.get("f")))].append(r)
for r in quant:
    r["b_triv"] = max(r["b_uniform"], r["b_norefuse"], r["b_br"], r["b_inf_rule"])
md("## T5a. Szo szerinti kvantilis (kozos gamma = az I_k osszesitett interferenciak q-kvantilise, q = 0,1..0,9): elutasitott arany ennek atlaga (peldanyok: 60/pont)")
md("| p | q=0,1 | 0,3 | 0,5 | 0,7 | 0,9 |")
md("|---|---|---|---|---|---|")
for p in PS:
    md(f"| {p} | " + " | ".join(f"{mean(QG[(p,'quant_q',q)],'ref_mean')*100:.1f}%" for q in (0.1, 0.3, 0.5, 0.7, 0.9)) + " |")
md()
md("## T5b. Kalibralt kozos gamma (az elutasitasi celra allitva a konvex burok szakaszanak kozepen); peldanyok: 60/pont")
md("| p | cel arany | cel (db) | elert (db, atlag) | x_ekv = gamma/Ibar | n_opt (med) | szigoru min. (med) | medence | SA | QAOA r=12 | medencetomeg r=12 | triv. max | informalt orakulum |")
md("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for p in PS:
    for f in W.FS:
        R = QG[(p, "quant_f", f)]
        md(f"| {p} | {f} | {R[0]['t_target']} | {mean(R,'ref_mean')*p:.2f} | {np.mean([r['gamma'] / Z.tot_interference(Z.base_instance(p, r['seed'])).mean() for r in R]):.2f} | {med(R,'n_opt'):.0f} | {med(R,'n_locmin_strict'):.0f} | {mean(R,'basin_opt')*100:.1f}% | {mean(R,'sa')*100:.1f}% | {mean(R,'q12')*100:.1f}% | {mean(R,'h12')*100:.1f}% | {mean(R,'b_triv')*100:.1f}% | {mean(R,'b_inf_oracle')*100:.1f}% |")
md()

# ---------------------------------------------------------------- 6) res
GG = defaultdict(list)
for r in gaprows:
    GG[(r["p"], r["lam"], r["x"])].append(r)
md("## T6. Legkisebb spektralis res a lineáris úton (érvényes altér, egzakt/ritka diagonalizálás), lam = 1; H_C = koltseg/scale_of")
md("| p | x | elutasitott arany | gap_min (med) | belso res s<=0,9 (med) | gap_klasszikus = g(1) (med) | gap_min / gap_klasszikus (med) | s_min (med) | kozepso res, s in [0,2; 0,8] (med) | peldany |")
md("|---|---|---|---|---|---|---|---|---|---|")
gapstat = {}
for p in (4, 5, 6, 7):
    for x in W.XS:
        R = GG.get((p, 1.0, x))
        if not R:
            continue
        gm = np.array([r["gap_min"] for r in R]); gcl = np.array([r["gap_cost"] for r in R])
        gapstat[f"{p}|{x}"] = dict(gap_min=float(np.median(gm)), gap_cost=float(np.median(gcl)), mid=float(np.median([r["gap_mid"] for r in R])))
        rr = [G[(p, 1.0, x)][r["i"]] for r in R] if (p, 1.0, x) in G else []
        md(f"| {p} | {x} | {np.mean([r_['ref_mean'] for r_ in rr])*100:.0f}% | {np.median(gm):.4f} | {np.median([r['gap_int'] for r in R]):.3f} | {np.median(gcl):.4f} | {np.median(gm/gcl):.2f} | {np.median([r['s_min'] for r in R]):.2f} | {np.median([r['gap_mid'] for r in R]):.3f} | {len(R)} |")
md()
md("### T6b. A res lam-fuggese (x = 0,3 / 0,6)")
md("| p | x | lam | gap_min (med) | gap_klasszikus (med) | kozepso res (med) | szimmetrikus peldany |")
md("|---|---|---|---|---|---|---|")
for p in (4, 5, 6):
    for x in (0.3, 0.6):
        for lam in W.LAMS:
            R = GG.get((p, lam, x))
            if R:
                md(f"| {p} | {x} | {lam} | {np.median([r['gap_min'] for r in R]):.4f} | {np.median([r['gap_cost'] for r in R]):.4f} | {np.median([r['gap_mid'] for r in R]):.3f} | {sum(r['sym'] for r in R)}/{len(R)} |")
md()
# korrelaciok (Spearman) a res es a nehezseg kozott, lam=1, p=4..6 minden x
from scipy.stats import spearmanr
cor = {}
for p in (4, 5, 6):
    gs, qs, bs, ss, ls = [], [], [], [], []
    for x in W.XS:
        for r in GG.get((p, 1.0, x), []):
            m_ = G[(p, 1.0, x)][r["i"]]
            gs.append(r["gap_min"]); qs.append(m_["q12"]); bs.append(m_["basin_opt"]); ss.append(m_["sa"]); ls.append(m_["n_locmin_strict"])
    cor[p] = dict(q12=float(spearmanr(gs, qs)[0]), basin=float(spearmanr(gs, bs)[0]), sa=float(spearmanr(gs, ss)[0]), locmin=float(spearmanr(gs, ls)[0]), n=len(gs))
md("### T6c. Spearman-korrelacio a gap_min es a nehezsegi mutatok kozott (lam=1, minden x egyutt)")
md("| p | n | q12 | optimum medencéje | SA | szigoru min. szama |")
md("|---|---|---|---|---|---|")
for p, c in cor.items():
    md(f"| {p} | {c['n']} | {c['q12']:+.2f} | {c['basin']:+.2f} | {c['sa']:+.2f} | {c['locmin']:+.2f} |")
md()

# ---------------------------------------------------------------- 8) keszlet
ix = W.lj(os.path.join(H, "peldanykeszlet", "index.json"))
md("## T8. A peldanykeszlet (nehezseg_gen, kalibralt kozos gamma, T(p) elutasitas) mutatoi: p-nkent 30 peldany; atlag, ahol nincs jelolve")
md("| p | qubit | elfogadas (elfogadott/jelolt) | elutasitott par | n_opt (med) | szigoru min. (med) | optimum medencéje | SA | QAOA r=4 | r=8 | r=12 | medencetomeg r=12 / medence | uniform 1/3^p | triv. max (nem-orak.) | informalt orakulum |")
md("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for k, v in ix.items():
    R = v["rows"]; p = v["p"]
    a = v["acceptance"]
    md(f"| {p} | {3*p} | {a['accepted']}/{a['tried']} ({a['rate']*100:.0f}%) | {np.mean([r['ref_min'] for r in R]):.0f} | {np.median([r['n_opt'] for r in R]):.0f} | {np.median([r['n_locmin_strict'] for r in R]):.0f} | "
       f"{mean(R,'basin_opt')*100:.1f}% | {mean(R,'sa')*100:.1f}% | {mean(R,'q4')*100:.2f}% | {mean(R,'q8')*100:.2f}% | {mean(R,'q12')*100:.2f}% | {mean(R,'h12')/mean(R,'basin_opt'):.2f} | {100/3**p:.4f}% | "
       f"{max(max(r['b_uniform'],r['b_norefuse'],r['b_br'],r['b_inf_rule']) for r in R)*100:.2f}% (max) | {mean(R,'b_inf_oracle')*100:.2f}% |")
md()

# ---------------------------------------------------------------- 7) rampa-kontroll
if ramp:
    md("## T7. Rampa-kontroll (p = 5, r = 8): a rogzitett rampa vs a 10 kulon peldanyon ujravalasztott rampa; q8 atlag (60 peldany)")
    md("| x | rogzitett (dg, db) | ujravalasztott (dg, db) | q8 rogzitett | q8 ujravalasztott | kulonbseg [CI] |")
    md("|---|---|---|---|---|---|")
    for e in ramp:
        d = np.array(e["q_new"]) - np.array(e["q_fixed"])
        m_, lo, hi = Z.ci_mean(d * 100, seed=3)
        md(f"| {e['x']} | ({e['ramp_fixed'][0]:.2f}, {e['ramp_fixed'][1]:.3f}) | ({e['ramp_new'][0]:.2f}, {e['ramp_new'][1]:.3f}) | {np.mean(e['q_fixed'])*100:.1f}% | {np.mean(e['q_new'])*100:.1f}% | {m_:+.1f} [{lo:+.1f}; {hi:+.1f}] pont |")
    md()

open(os.path.join(H, "tablak.md"), "w", encoding="utf-8").write("\n".join(L))
json.dump(dict(t0=t0, paired=paired_tab, gap=gapstat, gapcor=cor), open(os.path.join(H, "stats.json"), "w"), indent=1)


# ---------------------------------------------------------------- abrak
def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(alpha=0.25)


fig, axs = plt.subplots(2, 3, figsize=(13, 7.2))
spec = [("ref_mean", "az optimumban elutasított párok aránya", False, 100), ("n_locmin_strict", "szigorú 1-opt minimumok (medián)", True, None),
        ("basin_opt", "az optimum medencéje, 1-opt P(opt) [%]", False, 100), ("sa", "SA P(opt) / futás, 250 kiértékelés [%]", False, 100),
        ("q12", "LR-QAOA r=12 P(opt) [%]", False, 100), ("h12", "QAOA-minta az optimum medencéjében, r=12 [%]", False, 100)]
for ax, (k, ttl, med_, sc) in zip(axs.ravel(), spec):
    for p in PS:
        ys = [med(G[(p, 1.0, x)], k) if med_ else mean(G[(p, 1.0, x)], k) * sc for x in XS]
        ax.plot(XS, ys, "-o", ms=3.5, color=COL[p], label=f"p={p}")
        if k == "ref_mean":
            pass
    ax.set_title(ttl, fontsize=10)
    ax.set_xlabel("x = γ / átlagos összesített interferencia")
    if med_:
        ax.set_yscale("log")
    style(ax)
axs[0, 0].legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(H, "abra_sopres.png"), dpi=130)
plt.close(fig)

fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
for ax, p in zip(axs, (4, 6, 8)):
    for k, c, lbl, ls in (("basin_opt", "#1baf7a", "1-opt (egyenletes kezdés)", "-"), ("sa", "#eb6834", "SA (250 kiért.)", "-"),
                          ("q12", "#2a78d6", "LR-QAOA r=12", "-"), ("q4", "#8ab8ec", "LR-QAOA r=4", "-"),
                          ("h12", "#0c2d5e", "QAOA r=12 → medencetömeg", "--"), ("b_triv", "#777777", "triviális max (nem-orák.)", ":"),
                          ("b_inf_oracle", "#aaaaaa", "informált, elutasítás-szám orákulum", "-.")):
        ax.plot(XS, [mean(G[(p, 1.0, x)], k) * 100 for x in XS], ls, color=c, label=lbl, lw=1.6)
    ax.set_yscale("log"); ax.set_title(f"p = {p}", fontsize=10); ax.set_xlabel("x"); ax.set_ylabel("P(opt) [%]"); style(ax)
axs[0].legend(frameon=False, fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(H, "abra_modszerek.png"), dpi=130); plt.close(fig)

fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
for ax, (k, ttl, sc, lg) in zip(axs, (("ref_mean", "elutasított arány", 100, False), ("n_locmin_strict", "szigorú minimumok (medián)", None, True), ("q12", "QAOA r=12 P(opt) [%]", 100, False))):
    for lam in W.LAMS:
        ys = [med(G[(6, lam, x)], k) if sc is None else mean(G[(6, lam, x)], k) * sc for x in XS]
        ax.plot(XS, ys, "-o", ms=3.5, color=LAMCOL[lam], label=f"λ = {lam}")
    ax.set_title(f"p=6: {ttl}", fontsize=10); ax.set_xlabel("x")
    if lg: ax.set_yscale("log")
    style(ax)
axs[0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(H, "abra_aszimmetria.png"), dpi=130); plt.close(fig)

fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
for p in (4, 5, 6, 7):
    xs_ = [x for x in W.XS if GG.get((p, 1.0, x))]
    axs[0].plot(xs_, [np.median([r["gap_min"] for r in GG[(p, 1.0, x)]]) for x in xs_], "-o", ms=3.5, color=COL[p], label=f"p={p}")
    axs[1].plot(xs_, [np.median([r["gap_mid"] for r in GG[(p, 1.0, x)]]) for x in xs_], "-o", ms=3.5, color=COL[p], label=f"p={p}")
axs[0].set_title("legkisebb rés a teljes úton (medián)", fontsize=10); axs[1].set_title("középső rés, s∈[0,2; 0,8] (medián)", fontsize=10)
for a in axs:
    a.set_yscale("log"); a.set_xlabel("x"); style(a)
axs[0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(H, "abra_res.png"), dpi=130); plt.close(fig)
print("ok", len(L), "sor")
