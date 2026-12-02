"""m3 ideális futások (terv_m3.md 3-4. pont). Minden kimenet az m3/ mappába; a közös fájlokat csak importálja.
  python m3_run.py --instances
  python m3_run.py --c3 T1_3,L4,...      (KM; L-en az egyetlen kar)
  python m3_run.py --d3 T1_3,T2_3,...    (büntetőtagos, λ-létra)
  python m3_run.py --o3pen               (L4, 3 bites one-hot, λ-létra)
Kimenet: instances_m3.json, sel_{arm}_{size}.json, eval_{arm}_{size}.json, logs/run_*.log
"""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402
import time  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m3_core as M  # noqa: E402
import m3_o3 as O  # noqa: E402
from m3_core import C, E, V3, np  # noqa: E402
import tm_select as S  # noqa: E402

M.SIZES3.update({"T1_3": (1, 3)})
ALL = ["T1_3", "L4", "T2_3", "L5", "T3_3", "T2_4", "L6"]
INST = os.path.join(M.HERE, "instances_m3.json")
RS = [1, 2, 3, 4, 5, 6]
LOG = os.path.join(M.HERE, "logs", "run_m3.log")


def log(*a):
    s = time.strftime("[%H:%M:%S] ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(s + "\n")


def p(name):
    return os.path.join(M.HERE, name)


def r0_row(size, seed, st, arm, nq):
    if arm == "c3":
        po = st["n_opt"] / st["n_feas"]
        return dict(size=size, seed=seed, arm=arm, r=0, p_opt=po, feasible=1.0, post=po, rel_excess=st["mean_rel_excess_random"])
    return dict(size=size, seed=seed, arm=arm, r=0, p_opt=st["n_opt"] / 2 ** nq, feasible=st["n_feas"] / 2 ** nq,
                post=st["n_opt"] / st["n_feas"], rel_excess=st["mean_rel_excess_random"])


def run_c3(size):
    sel = S.Entries(p(f"sel_c3_{size}.json"), dict(method="V3.select_ramp_full cp_seq, KM3Sim (m3)"))
    ev = S.Rows(p(f"eval_c3_{size}.json"))
    sims = [M.KM3Sim(i, st) for i, st in M.get_set3(INST, size, "selection", 10)]
    for r in RS:
        if sel.has(str(r)):
            continue
        t0 = time.time()
        e = S.sel_stats(sims, "cp_seq", r, V3.select_ramp_full(sims, "cp_seq", r))
        e["time_s"] = time.time() - t0
        sel.put(str(r), e)
        log(f"c3 {size} r={r}: dg={e['dg']:.3f} db={e['db']:.3f} selP={e['sel_p_opt']:.4f} int={e['interior']} [{e['time_s']:.0f}s]")
    n, pp = M.SIZES3[size]
    for inst, st in M.get_set3(INST, size, "test", 30):
        sim = M.KM3Sim(inst, st)
        ev.add(r0_row(size, inst["seed"], st, "c3", M.nq3(n, pp)))
        for r in RS:
            e = sel.get(str(r))
            met = sim.metrics(sim.probs(C.ramp(e["dg"], e["db"], r), "seq"))
            ev.add(S.mrow(size, inst["seed"], "c3", r, met, dg=e["dg"], db=e["db"]))
        ev.flush()
    log(f"c3 {size} eval kesz")


def lam_of(arm, inst, f):
    """d3, o3pen: f * gmax (E.lam_value); d3A (kieg. 2. pont, érzékenység): f * A, A = max_{i,j} sum_k alpha[i,k,j] (tm_select.A_of)"""
    if arm == "d3A":
        return (S.A_of(inst) + 1.0) if f == "gmax+1" else float(f) * S.A_of(inst)
    return E.lam_value(inst, f)


def run_pen(size, arm):
    base_cls = M.Bin3Base if arm in ("d3", "d3A") else O.O3Base
    nqf = (lambda n, pp: M.nq3(n, pp)) if arm in ("d3", "d3A") else (lambda n, pp: O.nq_o3(pp))
    sel = S.Entries(p(f"sel_{arm}_{size}.json"), dict(method="select_ramp_full pen per lambda; lambda = argmax mean raw P(opt) on selection"))
    ev = S.Rows(p(f"eval_{arm}_{size}.json"))
    bases = [(base_cls(i), i, st) for i, st in M.get_set3(INST, size, "selection", 10)]
    for r in RS:
        if sel.has(str(r)):
            continue
        t0 = time.time()

        def evalf(f, r=r):
            sims = [b.sim(lam_of(arm, i, f), st) for b, i, st in bases]
            return S.sel_stats(sims, "pen", r, V3.select_ramp_full(sims, "pen", r))

        b, order, res, flags = S.ladder_1d(E.LAM_FACTORS, S.BIN_DOWN, S.BIN_UP, evalf, E.lam_name)
        e = dict(res[E.lam_name(b)])
        e.update(lam_f=b, lam_name=E.lam_name(b), per_lambda=res, order=[E.lam_name(f) for f in order], flags=flags,
                 time_s=time.time() - t0)
        sel.put(str(r), e)
        log(f"{arm} {size} r={r}: lam={e['lam_name']} dg={e['dg']:.3f} db={e['db']:.3f} selP={e['sel_p_opt']:.4f} "
            f"int={e['interior']} edge={flags['edge_lo'] or flags['edge_hi']} [{e['time_s']:.0f}s]")
    n, pp = M.SIZES3[size]
    for inst, st in M.get_set3(INST, size, "test", 30):
        base = base_cls(inst)
        ev.add(r0_row(size, inst["seed"], st, arm, nqf(n, pp)))
        for r in RS:
            e = sel.get(str(r))
            lam = lam_of(arm, inst, e["lam_f"])
            sim = base.sim(lam, st)
            met = sim.metrics(sim.probs(C.ramp(e["dg"], e["db"], r)))
            d = base.cost + lam * base.pen
            mn = d.min()
            arg = np.flatnonzero(np.isclose(d, mn))
            ev.add(S.mrow(size, inst["seed"], arm, r, met, dg=e["dg"], db=e["db"], lam=e["lam_name"],
                          lam_min_feasible=bool(base.feas[arg].all()), lam_min_is_opt=bool(np.isclose(mn, st["opt"]))))
        ev.flush()
    log(f"{arm} {size} eval kesz")


def main():
    a = sys.argv[1:]
    if not a:
        print(__doc__)
        return
    if a[0] == "--instances":
        d = M.ensure_instances3(INST, ALL)
        for f in d["filter_log"]:
            log("instances", f["size"], "tried", f["tried"], "kept", f["kept"], "complete", f["complete"],
                "seeds", f["seed_first"], "-", f["seed_last"])
        return
    if a[0] == "--c3":
        for s in a[1].split(","):
            run_c3(s)
        return
    if a[0] == "--d3":
        for s in a[1].split(","):
            run_pen(s, "d3")
        return
    if a[0] == "--d3A":
        for s in a[1].split(","):
            run_pen(s, "d3A")
        return
    if a[0] == "--o3pen":
        run_pen("L4", "o3pen")
        return
    print(__doc__)


if __name__ == "__main__":
    main()
