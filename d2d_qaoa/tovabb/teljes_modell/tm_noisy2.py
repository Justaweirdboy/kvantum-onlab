"""Zajos M1 (terv2.md 1-2.): T2_3, T2_4, T4_4 binaris teljes modell; c (KM) es d (bunteto) csalad; koltsegtabla, kivalasztas, teszt.

A tm_noisy.py / tm_core.py / tm_select.py fuggvenyeit hasznalja (import, nem modositja), a kodolas_8q/noisy8.py tiszta
fuggvenyeit (local_ops, marginal, sim_m1, m1_params, ideal_local). Minden a noisy2/ mappaba es noisy2_{model}.json-ba ir.
  python tm_noisy2.py --cost
  python tm_noisy2.py --select --model T4_4
  python tm_noisy2.py --test --model T4_4
  python tm_noisy2.py --smoke
Kimenet: noisy2/cost.json, noisy2/layouts.json, noisy2/ramps_extra.json, noisy2/isa/, noisy2/smoke.json, noisy2/noisy2.log,
         noisy2_{model}.json (sorok, valasztas, band).
"""
import sys

sys.dont_write_bytecode = True
import argparse  # noqa: E402
import os  # noqa: E402
import time  # noqa: E402

for _v in ("AER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")       # a szalszam az env-bol jon; itt sosem allitunk 1 fole
import numpy as np  # noqa: E402

import tm_core as C  # noqa: E402
from tm_core import E, V3, load_json, save_json  # noqa: E402
import tm_noisy as TN  # noqa: E402
import noisy8 as N8  # noqa: E402

H = V3.H
OUT = C.HERE
ND = os.path.join(OUT, "noisy2")
ISA = os.path.join(ND, "isa")
LOGF = os.path.join(ND, "noisy2.log")
SEEDS = list(range(10))
MODELS = ["T2_3", "T2_4", "T4_4", "L6"]   # L6: tm3 (2026-12-01), ugyanaz a terv2 2. szabaly, a cost() alapertelmezese ettol bovul
C_R0, D_R0 = [1, 2, 3, 4], [1, 2, 4, 6]
C_NEXT, D_NEXT = [5, 6], [8, 10]
D_LAMS0 = ["0.5gmax", "0.75gmax", "gmax+1", "1.5gmax"]
LAM_LO, LAM_HI = "0.25gmax", "2gmax"
LAMF = {E.lam_name(f): f for f in list(E.LAM_FACTORS) + [0.25]}
CZ_LIMIT = 600
_T = {}


def tlog(*a):
    s = time.strftime("[%H:%M:%S]") + " " + " ".join(str(x) for x in a)
    print(s, flush=True)
    os.makedirs(ND, exist_ok=True)
    with open(LOGF, "a", encoding="utf-8") as f:
        f.write(s + "\n")


# ----------------------------------------------------------------------------------------------
# rampak, aramkorok, elrendezes, ISA
# ----------------------------------------------------------------------------------------------
def sels():
    return TN.sels()


def ramp_c(model, r):
    e = sels()[0][f"{model}|{r}"]
    return e["dg"], e["db"]


def ramp_d(model, lam, r):
    """(dg, db) az adott (lam, r) idealis energiaszabalyos rampaja: sel_penbin per_lambda, kulonben szamolt + gyorsitotar"""
    pb = sels()[1]
    e = pb.get(f"{model}|{r}")
    if e and lam in e.get("per_lambda", {}):
        v = e["per_lambda"][lam]
        return v["dg"], v["db"]
    p = os.path.join(ND, "ramps_extra.json")
    d = load_json(p) if os.path.exists(p) else {}
    k = f"{model}|{lam}|{r}"
    if k not in d:
        t0 = time.time()
        f = LAMF[lam]
        sims = [C.BinBase(i).sim(E.lam_value(i, f), st) for i, st in C.get_set(OUT, model, "selection", 10)]
        res = V3.select_ramp_full(sims, "pen", r)
        d = load_json(p) if os.path.exists(p) else {}
        d[k] = dict(dg=res["dg"], db=res["db"], e_rel=res.get("e_rel"), interior=res.get("interior"), time_s=time.time() - t0)
        save_json(p, d)
        tlog(f"extra ramp {k}: dg={res['dg']:.3f} db={res['db']:.3f} [{time.time()-t0:.0f}s]")
    return d[k]["dg"], d[k]["db"]


def ideal_lam(model, r):
    return sels()[1][f"{model}|{r}"]["lam_name"]


def logical(inst, model, fam, lam, r):
    if fam == "c":
        qc = C.circ_c(inst, C.ramp(*ramp_c(model, r), r))
    else:
        qc = C.circ_d(inst, C.ramp(*ramp_d(model, lam, r), r), E.lam_value(inst, LAMF[lam]))
    return qc, V3.with_measure(qc)


def get_layout(model, fam):
    p = os.path.join(ND, "layouts.json")
    d = load_json(p) if os.path.exists(p) else {}
    k = f"{model}|{fam}"
    if k not in d:
        s0 = C.get_set(OUT, model, "selection", 1)[0][0]
        lam = ideal_lam(model, 2) if fam == "d" else None
        t0 = time.time()
        L, info = V3.choose_layout(TN.tgt12(), [logical(s0, model, fam, lam, 2)[1]], seeds=range(12))
        d = load_json(p) if os.path.exists(p) else {}
        d[k] = dict(layout=[int(v) for v in L], info=info, ref_seed=s0["seed"], ref_lam=lam, time_s=time.time() - t0)
        save_json(p, d)
        tlog(f"layout {k}: {d[k]['layout']} [{time.time()-t0:.0f}s]")
    return d[k]["layout"]


def isa_name(model, fam, lam, r, seed):
    return f"{model}_{fam}{'_' + lam if fam == 'd' else ''}_r{r}_i{seed}"


def get_isa(model, fam, lam, r, inst):
    """(t12, meta, logical_nomeasure|None); gyorsitotar noisy2/isa/"""
    from qiskit import qpy
    name = isa_name(model, fam, lam, r, inst["seed"])
    pq, pj = os.path.join(ISA, name + ".qpy"), os.path.join(ISA, name + ".json")
    if os.path.exists(pq) and os.path.exists(pj):
        with open(pq, "rb") as f:
            return qpy.load(f)[0], load_json(pj), None
    lay = get_layout(model, fam)
    qc, qcm = logical(inst, model, fam, lam, r)
    t0 = time.time()
    t, bs, czs = V3.transpile_pinned_all(qcm, TN.tgt12(), lay, SEEDS)
    tt = time.time() - t0
    meta = dict(name=name, model=model, fam=fam, lam=lam, r=r, seed=inst["seed"], cz=int(min(czs)), cz_all=[int(c) for c in czs],
                best_tseed=int(bs), layout=lay, transpile_s=tt, n_meas=int(t.num_clbits))
    try:
        t1 = time.time()
        meta["duration_us"] = float(H.circuit_duration_s(V3.embed(t, TN.ring(), H.get_fake().target.num_qubits)) * 1e6)
        meta["duration_s_compute"] = time.time() - t1
    except Exception as ex:  # noqa: BLE001
        meta["duration_us"] = None
        meta["duration_err"] = repr(ex)
    os.makedirs(ISA, exist_ok=True)
    with open(pq, "wb") as f:
        qpy.dump(t, f)
    save_json(pj, meta)
    return t, meta, qc


# ----------------------------------------------------------------------------------------------
# egy sor
# ----------------------------------------------------------------------------------------------
_PREP = {}


def prep(model, inst, st):
    k = (model, inst["seed"])
    if k not in _PREP:
        _PREP[k] = (C.BinBase(inst), np.unique(C.bin_index(inst, np.array(st["opt_assignments"]))))
    return _PREP[k]


def one(model, fam, lam, r, inst, st, P, role):
    t12, meta, qc = get_isa(model, fam, lam, r, inst)
    if qc is None:
        qc = logical(inst, model, fam, lam, r)[0]
    base, opt = prep(model, inst, st)
    ops, perm = N8.local_ops(t12)
    assert len(perm) == base.nq, (len(perm), base.nq)
    pid = TN.ideal_vec(qc)
    dev = float(np.abs(N8.ideal_local(ops, perm) - pid).max())
    assert dev < 1e-6, f"ideal check: {model} {fam} {lam} r={r} seed={inst['seed']} dev={dev:.2e}"
    t0 = time.time()
    q, info = N8.sim_m1(ops, perm, "q1", P)
    pv = N8.marginal(q, perm)
    sim_s = time.time() - t0
    valid = float(pv[base.feas].sum())
    raw = float(pv[opt].sum())
    return dict(model=model, fam=fam, lam=lam, r=r, seed=inst["seed"], role=role, cz=meta["cz"], dur_us=meta.get("duration_us"),
                valid=valid, p_opt_raw=raw, p_opt_post=raw / valid if valid > 0 else float("nan"),
                ideal_p_opt=float(pid[opt].sum()), ideal_valid=float(pid[base.feas].sum()), ideal_dev=dev, sim_s=sim_s,
                transpile_s=meta.get("transpile_s"), dur_m1_us=float(info.get("dur_us", float("nan"))))


def new_doc(note):
    return dict(meta=dict(note=note, m1="fit_M1.json, q1 kalibracio, twirl/DD nelkul", encoding="bin"), rows=[])


def rkey(x):
    return (x["model"], x["fam"], x.get("lam"), x["r"], x["seed"], x["role"])


def run_rows(model, role, n, jobs, path, d=None):
    """jobs: [(fam, lam|None, r)]; a role n peldanyan; folytathato; minden sor utan ment. Visszaadja a dokumentumot."""
    if d is None:
        d = load_json(path) if os.path.exists(path) else new_doc("terv2 2.")
    done = {rkey(x) for x in d["rows"]}
    P = N8.m1_params()
    insts = C.get_set(OUT, model, role, n)
    for fam, lam, r in jobs:
        for inst, st in insts:
            k = (model, fam, lam, r, inst["seed"], role)
            if k in done:
                continue
            t0 = time.time()
            row = one(model, fam, lam, r, inst, st, P, role)
            d["rows"].append(row)
            save_json(path, d)
            done.add(k)
            tlog(f"{model} {fam} {lam or '-'} r={r} i{inst['seed']} {role} cz={row['cz']} valid={row['valid']:.4f} "
                 f"raw={row['p_opt_raw']:.4f} post={row['p_opt_post']:.4f} ideal={row['ideal_p_opt']:.4f} dev={row['ideal_dev']:.1e} "
                 f"tr={row['transpile_s'] if row['transpile_s'] is None else round(row['transpile_s'], 1)} sim={row['sim_s']:.1f}s [{time.time()-t0:.0f}s]")
    return d


def mean_raw(d, model, fam, lam, r, role="selection"):
    v = [x["p_opt_raw"] for x in d["rows"] if x["model"] == model and x["fam"] == fam and x.get("lam") == lam and x["r"] == r
         and x["role"] == role]
    return float(np.mean(v)) if v else None


# ----------------------------------------------------------------------------------------------
# --cost
# ----------------------------------------------------------------------------------------------
def copy_layout_t23():
    """T2_3: a noisy/layouts.json (csak olvasas) ugyanaz a szabaly -> atveszem, ha megvan"""
    src = os.path.join(OUT, "noisy", "layouts.json")
    p = os.path.join(ND, "layouts.json")
    d = load_json(p) if os.path.exists(p) else {}
    try:
        s = load_json(src)
    except Exception as ex:  # noqa: BLE001
        tlog("T2_3 elrendezes masolas nem sikerult, sajat szamitas:", repr(ex))
        return
    for fam in ("c", "d"):
        k = f"T2_3|{fam}"
        if k not in d and k in s:
            d[k] = dict(layout=s[k]["layout"], info=s[k].get("info"), ref_seed=s[k].get("ref_seed"), copied_from="noisy/layouts.json")
    save_json(p, d)


def cost(models=MODELS, rs=(1, 2, 3, 4, 5, 6)):
    copy_layout_t23()
    p = os.path.join(ND, "cost.json")
    d = load_json(p) if os.path.exists(p) else dict(entries={}, ideal_check={}, verdict={})
    for model in models:
        inst, st = C.get_set(OUT, model, "selection", 1)[0]
        for fam in ("c", "d"):
            for r in rs:
                k = f"{model}|{fam}|{r}"
                lam = ideal_lam(model, r) if fam == "d" else None
                t0 = time.time()
                t12, meta, qc = get_isa(model, fam, lam, r, inst)
                d["entries"][k] = dict(model=model, fam=fam, lam=lam, r=r, seed=inst["seed"], n_meas=meta.get("n_meas"), cz=meta["cz"],
                                       cz_all=meta["cz_all"], dur_us=meta.get("duration_us"), transpile_s=meta["transpile_s"],
                                       layout=meta["layout"])
                save_json(p, d)
                tlog(f"cost {k} lam={lam} cz={meta['cz']} dur={meta.get('duration_us')} tr={meta['transpile_s']:.1f}s [{time.time()-t0:.0f}s]")
                if r == 2 and fam == "c" and model not in d["ideal_check"]:
                    if qc is None:
                        qc = logical(inst, model, fam, lam, r)[0]
                    ops, perm = N8.local_ops(t12)
                    dev = float(np.abs(N8.ideal_local(ops, perm) - TN.ideal_vec(qc)).max())
                    d["ideal_check"][model] = dict(fam=fam, r=r, n_meas=len(perm), max_dev=dev, ok=bool(dev < 1e-6))
                    save_json(p, d)
                    tlog(f"ideal check {model} c r=2 n_meas={len(perm)} dev={dev:.2e}")
        cz2 = {f: d["entries"][f"{model}|{f}|2"]["cz"] for f in ("c", "d")}
        d["verdict"][model] = dict(cz_r2=cz2, reasonable=bool(all(v <= CZ_LIMIT for v in cz2.values())))
        save_json(p, d)
    print_cost(d, models, rs)
    return d


def print_cost(d, models, rs):
    print("\nCZ (min) / ALAP duration [us] / transpile [s]; layout 12-qubit ring; first selection instance")
    for model in models:
        for fam in ("c", "d"):
            cells = []
            for r in rs:
                e = d["entries"].get(f"{model}|{fam}|{r}")
                cells.append("  -  " if not e else f"{e['cz']:4d}/{(e['dur_us'] or float('nan')):6.1f}/{e['transpile_s']:4.0f}")
            print(f"{model} {fam}  " + " | ".join(cells))
    for model in models:
        v = d["verdict"].get(model)
        if v:
            print(f"{model}: CZ(r=2) c={v['cz_r2']['c']} d={v['cz_r2']['d']} -> eszszeru (<= {CZ_LIMIT} mindket csaladban): {v['reasonable']}")


# ----------------------------------------------------------------------------------------------
# --select
# ----------------------------------------------------------------------------------------------
def select(model, n_sel=10):
    path = os.path.join(OUT, f"noisy2_{model}.json")
    d = load_json(path) if os.path.exists(path) else new_doc("terv2 2.")
    ext_log = []
    # --- c
    rs_c, nxt = list(C_R0), list(C_NEXT)
    while True:
        d = run_rows(model, "selection", n_sel, [("c", None, r) for r in rs_c], path, d)
        m = {r: mean_raw(d, model, "c", None, r) for r in rs_c}
        best = max(m, key=m.get)
        if best == max(rs_c) and nxt:
            rs_c.append(nxt.pop(0))
            ext_log.append(f"c: r={max(rs_c)} added (best r={best} was max)")
            tlog(ext_log[-1])
            continue
        break
    chosen_c = dict(r=int(best), mean_raw={str(r): v for r, v in m.items()})
    # --- d
    lams, rs_d, nxt_r = list(D_LAMS0), list(D_R0), list(D_NEXT)
    lo_used = hi_used = False
    while True:
        d = run_rows(model, "selection", n_sel, [("d", lam, r) for lam in lams for r in rs_d], path, d)
        tab = {lam: {r: mean_raw(d, model, "d", lam, r) for r in rs_d} for lam in lams}
        bl, br = max(((lam, r) for lam in lams for r in rs_d), key=lambda k: tab[k[0]][k[1]])
        grew = False
        if br == max(rs_d) and nxt_r:
            rs_d.append(nxt_r.pop(0))
            ext_log.append(f"d: r={max(rs_d)} added for all lam (best {bl} r={br} was max r)")
            grew = True
        if bl == lams[0] and not lo_used:
            lo_used = True
            lams.insert(0, LAM_LO)
            ext_log.append(f"d: lam {LAM_LO} added for all r (best {bl} at lower edge)")
            grew = True
        elif bl == lams[-1] and not hi_used:
            hi_used = True
            lams.append(LAM_HI)
            ext_log.append(f"d: lam {LAM_HI} added for all r (best {bl} at upper edge)")
            grew = True
        if grew:
            tlog(ext_log[-1])
            continue
        break
    chosen_d = dict(lam=bl, r=int(br), mean_raw={lam: {str(r): v for r, v in tab[lam].items()} for lam in lams})
    d["chosen"] = dict(c=chosen_c, d=chosen_d, extension_log=ext_log, rs_c=rs_c, rs_d=rs_d, lams=lams)
    save_json(path, d)
    tlog(f"{model} chosen c r={chosen_c['r']} ({chosen_c['mean_raw'][str(chosen_c['r'])]:.4f}); "
         f"d {bl} r={br} ({tab[bl][br]:.4f}); ext: {ext_log}")
    return d


# ----------------------------------------------------------------------------------------------
# --test
# ----------------------------------------------------------------------------------------------
def band(Mc, Md):
    lo, hi = 0.82 * Mc - 0.93 * Md, 0.93 * Mc - 0.82 * Md
    return dict(M_c=Mc, M_d=Md, lo=lo, hi=hi, contains_zero=bool(lo <= 0 <= hi),
                verdict=("nem dont a szimulacio -> csomag" if lo <= 0 <= hi else
                         "a szimulacio donti el: KM (c) jobb" if lo > 0 else "a szimulacio donti el: buntetotagos (d) jobb"))


def test(model, n_test=30):
    path = os.path.join(OUT, f"noisy2_{model}.json")
    d = load_json(path)
    ch = d["chosen"]
    jobs = [("c", None, ch["c"]["r"]), ("d", ch["d"]["lam"], ch["d"]["r"])]
    d = run_rows(model, "test", n_test, jobs, path, d)
    Mc = mean_raw(d, model, "c", None, ch["c"]["r"], "test")
    Md = mean_raw(d, model, "d", ch["d"]["lam"], ch["d"]["r"], "test")
    d["band"] = dict(band(Mc, Md), n_test=n_test, c=dict(r=ch["c"]["r"]), d=dict(lam=ch["d"]["lam"], r=ch["d"]["r"]))
    save_json(path, d)
    b = d["band"]
    tlog(f"{model} test mean raw P(opt): M_c={Mc:.4f} (r={ch['c']['r']}), M_d={Md:.4f} ({ch['d']['lam']} r={ch['d']['r']})")
    tlog(f"{model} band Delta_hw in [{b['lo']:+.4f}, {b['hi']:+.4f}] contains 0: {b['contains_zero']} -> {b['verdict']}")
    return d


# ----------------------------------------------------------------------------------------------
# --prefill / --merge (terv_kieg2: parhuzamos vegrehajtas, modszertani valtozas nelkul)
# ----------------------------------------------------------------------------------------------
def part_path(model, part):
    return os.path.join(ND, f"part_{model}_{part}.json")


def parse_spec(spec):
    """'c:-:1,2,3,4' vagy 'd:0.5gmax,0.75gmax:1,2,4,6' -> [(fam, lam|None, r)]"""
    jobs = []
    for chunk in spec.split(";"):
        fam, lams, rs = chunk.split(":")
        ls = [None] if lams == "-" else lams.split(",")
        for lam in ls:
            assert fam == "c" and lam is None or fam == "d" and lam in LAMF, (fam, lam)
            for r in rs.split(","):
                jobs.append((fam, lam, int(r)))
    return jobs


def prefill(model, role, n, spec, part):
    path = part_path(model, part)
    d = load_json(path) if os.path.exists(path) else new_doc(f"terv_kieg2 prefill {part}: {spec}")
    run_rows(model, role, n, parse_spec(spec), path, d)
    tlog(f"prefill {model} {role} {part} done: {spec}")


def merge(model):
    import glob
    path = os.path.join(OUT, f"noisy2_{model}.json")
    d = load_json(path) if os.path.exists(path) else new_doc("terv2 2.")
    have = {rkey(x) for x in d["rows"]}
    added = 0
    for pp in sorted(glob.glob(os.path.join(ND, f"part_{model}_*.json"))):
        for x in load_json(pp)["rows"]:
            if rkey(x) not in have:
                d["rows"].append(x)
                have.add(rkey(x))
                added += 1
    save_json(path, d)
    tlog(f"merge {model}: +{added} sor, osszesen {len(d['rows'])}")


# ----------------------------------------------------------------------------------------------
def smoke():
    path = os.path.join(ND, "smoke.json")
    d = new_doc("smoke: 1 kivalaszto peldany; T2_4 c r=1, d 0.75gmax r=1 (+ T4_4 c r=1 a 12q idoziteshez)")
    if os.path.exists(path):
        d = load_json(path)
    run_rows("T2_4", "selection", 1, [("c", None, 1), ("d", "0.75gmax", 1)], path, d)
    run_rows("T4_4", "selection", 1, [("c", None, 1)], path, d)
    d = load_json(path)
    for x in d["rows"]:
        print(f"{x['model']} {x['fam']} {x['lam']} r={x['r']} cz={x['cz']} dur={x['dur_us']:.1f}us valid={x['valid']:.4f} "
              f"raw={x['p_opt_raw']:.4f} ideal={x['ideal_p_opt']:.4f} dev={x['ideal_dev']:.1e} transpile={x['transpile_s']:.1f}s sim={x['sim_s']:.1f}s")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", choices=MODELS)
    ap.add_argument("--cost", action="store_true")
    ap.add_argument("--select", action="store_true")
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--n-sel", type=int, default=10)
    ap.add_argument("--n-test", type=int, default=30)
    ap.add_argument("--prefill", help="sorok elore szamolasa kulon fajlba, pl. 'd:0.5gmax,0.75gmax:1,2,4,6'")
    ap.add_argument("--part", help="a prefill reszfajl neve")
    ap.add_argument("--role", choices=["selection", "test"], default="selection")
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    os.makedirs(ISA, exist_ok=True)
    if a.smoke:
        return smoke()
    if a.cost:
        return cost()
    if not a.model:
        ap.error("--model kell")
    if a.prefill:
        if not a.part:
            ap.error("--part kell")
        return prefill(a.model, a.role, a.n_sel if a.role == "selection" else a.n_test, a.prefill, a.part)
    if a.merge:
        merge(a.model)
    if a.select:
        select(a.model, a.n_sel)
    if a.test:
        test(a.model, a.n_test)


if __name__ == "__main__":
    main()
