"""Ideális P(opt) és érvényes arány r = 1..6-on, a projekt szabályával (kiválasztó / teszt példányok szétválasztva).

(a) one-hot KM, 12 qubit, cp_seq  : a projekt rámpája (results_v3/ramp_selection.json), CP3-mal újraszámolva a 30 tesztpéldányon.
(c) 8 qubit, 3 szintű KM-keverő   : ideálisan PONTOSAN (a) (selftest8: az áramkör == CP3, 1e-16), ugyanaz a rámpa.
(b) 8 qubit 'bin' + büntetőtag    : minden (r, λ)-ra a rámpa a 10 kiválasztó példányon az energiaszabállyal (V3.select_ramp_full,
                                    'pen' rács), majd a λ a kiválasztó halmaz átlagos nyers P(opt)-ja szerint ('nyers' szabály,
                                    a projekté), illetve az átlagos P(opt | érvényes) szerint ('utoszurt' szabály, results_lambda).
(d) 8 qubit domain-wall + büntetőtag: ugyanígy ('dw'); a selftest szerint a 'dw' a 'binB' címkézéssel (csatorna a tiltott
                                    csúccsal szemben) azonos, X-tükrözéssel.
λ-rács: LAM_FACTORS * γmax (+ γmax+1). Kimenet: ramps8_selection.json, ramps8_eval.json.
Használat: python ramps8.py [--select] [--eval]
"""
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import enc8 as E  # noqa: E402

V3 = E.V3
RS = [1, 2, 3, 4, 5, 6]
PEN_ENC = ["bin", "dw"]
SEL = os.path.join(HERE, "ramps8_selection.json")
EVAL = os.path.join(HERE, "ramps8_eval.json")


def load_selection():
    return E.load_json(SEL) if os.path.exists(SEL) else None


def chosen(sel, enc, r, rule="nyers"):
    return sel["chosen"][f"{enc}|{r}|{rule}"]


def run_select():
    E.use_fast_grid()        # azonos a V3._grid_energy-vel (2.7e-15), kb. 27x gyorsabb
    sel = load_selection() or dict(meta=dict(rule_ramp="V3.select_ramp_full(sims,'pen',r): min átlag <H>/<H>_W a kiválasztó példányokon",
                                             rule_lambda={"nyers": "max átlagos nyers P(opt) a kiválasztó példányokon",
                                                          "utoszurt": "max átlagos P(opt|érvényes) a kiválasztó példányokon"},
                                             lam_factors=[E.lam_name(f) for f in E.LAM_FACTORS], rs=RS), entries={}, chosen={})
    sinst = E.instances("selection")
    t0 = time.time()
    for enc in PEN_ENC:
        for r in RS:
            for f in E.LAM_FACTORS:
                key = f"{enc}|{r}|{E.lam_name(f)}"
                if key in sel["entries"]:
                    continue
                ts = time.time()
                sims = [E.Pen8(E.V.inst_from_json(i), i["exact"], enc, E.lam_value(E.V.inst_from_json(i), f)) for i in sinst]
                e = V3.select_ramp_full(sims, "pen", r)
                e = {k: v for k, v in e.items() if not k.startswith("profile")}
                x = V3.ramp(e["dg"], e["db"], r)
                ms = [s.metrics(s.probs(x)) for s in sims]
                e.update(lam_f=f, sel_p_opt=float(np.mean([q["p_opt"] for q in ms])), sel_feasible=float(np.mean([q["feasible"] for q in ms])),
                         sel_post=float(np.mean([q["p_opt_given_feasible"] for q in ms])), t_s=time.time() - ts)
                sel["entries"][key] = e
                E.save_json(SEL, sel)
                print(f"[{time.time()-t0:6.0f}s] {key}: dg={e['dg']:.3f} db={e['db']:.3f} interior={e['interior']} sel P(opt)={e['sel_p_opt']:.4f} "
                      f"post={e['sel_post']:.4f} feas={e['sel_feasible']:.3f} [{e['t_s']:.1f}s]", flush=True)
            cands = [sel["entries"][f"{enc}|{r}|{E.lam_name(f)}"] for f in E.LAM_FACTORS]
            for rule, k in (("nyers", "sel_p_opt"), ("utoszurt", "sel_post")):
                b = max(cands, key=lambda c: c[k])
                sel["chosen"][f"{enc}|{r}|{rule}"] = dict(lam_f=b["lam_f"], lam_name=E.lam_name(b["lam_f"]), dg=b["dg"], db=b["db"],
                                                          sel_p_opt=b["sel_p_opt"], sel_post=b["sel_post"], sel_feasible=b["sel_feasible"])
            E.save_json(SEL, sel)
            print(enc, r, {rule: sel["chosen"][f"{enc}|{r}|{rule}"]["lam_name"] for rule in ("nyers", "utoszurt")}, flush=True)


def run_eval():
    sel = load_selection()
    tinst = E.instances("test")
    rows = []
    t0 = time.time()
    for idict in tinst:
        inst = E.V.inst_from_json(idict)
        st = idict["exact"]
        cp3 = V3.CP3(inst, st)
        for r in RS:
            for meth in ("cp_seq", "cp_exact"):
                e = E.cp_ramp(r, meth)
                m = cp3.metrics(cp3.probs(V3.ramp(e["dg"], e["db"], r), V3.kind_of(meth)))
                rows.append(dict(seed=inst["seed"], fam="a12_c8" if meth == "cp_seq" else "c8_exact", r=r, lam=None,
                                 p_opt=m["p_opt"], feasible=1.0, post=m["p_opt"]))
        for enc in PEN_ENC:
            for f in E.LAM_FACTORS:
                sim = E.Pen8(inst, st, enc, E.lam_value(inst, f))
                ok, _, _ = E.penalised_min_valid(inst, enc, E.lam_value(inst, f))
                for r in RS:
                    e = sel["entries"][f"{enc}|{r}|{E.lam_name(f)}"]
                    m = sim.metrics(sim.probs(V3.ramp(e["dg"], e["db"], r)))
                    rows.append(dict(seed=inst["seed"], fam=enc, r=r, lam=E.lam_name(f), p_opt=m["p_opt"], feasible=m["feasible"],
                                     post=m["p_opt_given_feasible"], pen_min_valid=ok))
    # a büntetett minimum érvényessége a kiválasztó példányokon is
    pmv = {}
    for enc in PEN_ENC:
        for f in E.LAM_FACTORS:
            bad = [i["seed"] for i in E.instances("selection") + tinst
                   if not E.penalised_min_valid(E.V.inst_from_json(i), enc, E.lam_value(E.V.inst_from_json(i), f))[0]]
            pmv[f"{enc}|{E.lam_name(f)}"] = dict(n_invalid=len(bad), seeds=bad)
    data = dict(meta=dict(n_test=len(tinst), note="a12_c8: (a) és (c) ideálisan azonos (cp_seq rámpa); c8_exact: a pontos 3x3 keverő, cp_exact rámpa"),
                rows=rows, penalised_min_invalid=pmv, time_s=time.time() - t0)
    E.save_json(EVAL, data)
    summarize(data, sel)


def summarize(data=None, sel=None):
    data = data or E.load_json(EVAL)
    sel = sel or load_selection()
    rows = data["rows"]

    def mean(fam, r, lam, k):
        v = [x[k] for x in rows if x["fam"] == fam and x["r"] == r and x["lam"] == lam]
        return float(np.mean(v)), len(v)
    out = {}
    for r in RS:
        out[f"a12_c8|{r}"] = {k: mean("a12_c8", r, None, k)[0] for k in ("p_opt", "feasible", "post")}
        out[f"c8_exact|{r}"] = {k: mean("c8_exact", r, None, k)[0] for k in ("p_opt", "feasible", "post")}
        for enc in PEN_ENC:
            for rule in ("nyers", "utoszurt"):
                c = chosen(sel, enc, r, rule)
                out[f"{enc}|{r}|{rule}"] = dict(lam=c["lam_name"], **{k: mean(enc, r, c["lam_name"], k)[0] for k in ("p_opt", "feasible", "post")})
            best = max(E.LAM_FACTORS, key=lambda f: mean(enc, r, E.lam_name(f), "p_opt")[0])
            out[f"{enc}|{r}|teszt-legjobb"] = dict(lam=E.lam_name(best), **{k: mean(enc, r, E.lam_name(best), k)[0] for k in ("p_opt", "feasible", "post")})
    data["summary"] = out
    E.save_json(EVAL, data)
    for k, v in out.items():
        print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items()})
    return out


if __name__ == "__main__":
    if "--select" in sys.argv:
        run_select()
    if "--eval" in sys.argv:
        run_eval()
    if "--summary" in sys.argv:
        summarize()
