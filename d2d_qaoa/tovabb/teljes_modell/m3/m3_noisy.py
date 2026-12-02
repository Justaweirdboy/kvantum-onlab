"""m3 hardver (terv_m3.md 6. pont): elrendezés, CZ-tábla, M1. Minden gyorsítótár és kimenet az m3/noisy/ alá; a közös
noisy2/ mappát nem érinti (a tm_noisy2 író függvényeit nem hívja). A noisy8 tiszta függvényeit és a tm_noisy.tgt12/ring-et használja.
  python m3_noisy.py --cz T1_3:c3,d3 L4:c3,o3pen,o3km ...      (r = 1, 2, 3; 3 kiválasztó példány)
  python m3_noisy.py --m1 MODEL ARM R ROLE PART NPART           (M1 sorok, folytatható, rész-fájlba)
"""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402
import time  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m3_core as M  # noqa: E402
import m3_o3 as O  # noqa: E402
from m3_core import C, E, V3, np  # noqa: E402
import tm_noisy as TN  # noqa: E402
import noisy8 as N8  # noqa: E402

M.SIZES3.update({"T1_3": (1, 3)})
INST = os.path.join(M.HERE, "instances_m3.json")
ND = os.path.join(M.HERE, "noisy")
ISA = os.path.join(ND, "isa")
LOGF = os.path.join(ND, "noisy_m3.log")
TSEEDS = list(range(10))


def log(*a):
    s = time.strftime("[%H:%M:%S] ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    os.makedirs(ND, exist_ok=True)
    with open(LOGF, "a", encoding="utf-8") as f:
        f.write(s + "\n")


def sel_entry(model, arm, r):
    src = "c3" if arm == "o3km" else arm
    return M.load_json(os.path.join(M.HERE, f"sel_{src}_{model}.json"))["entries"][str(r)]


def logical(model, arm, inst, r):
    e = sel_entry(model, arm, r)
    x = C.ramp(e["dg"], e["db"], r)
    if arm == "c3":
        return M.circ_c3(inst, x)
    if arm == "d3":
        return M.circ_d3(inst, x, E.lam_value(inst, e["lam_f"]))
    if arm == "o3km":
        return O.circ_o3km(inst, x)
    if arm == "o3pen":
        return O.circ_o3pen(inst, x, E.lam_value(inst, e["lam_f"]))
    raise ValueError(arm)


def get_layout(model, arm):
    p = os.path.join(ND, "layouts.json")
    d = M.load_json(p) if os.path.exists(p) else {}
    shared = model.startswith("T") and arm in ("c3", "d3")          # kieg. 3. pont: T-n a két kar közös elrendezése
    k = f"{model}|c3+d3" if shared else f"{model}|{arm}"
    if k not in d:
        s0 = M.get_set3(INST, model, "selection", 1)[0][0]
        t0 = time.time()
        refs = [V3.with_measure(logical(model, a, s0, 2)) for a in (("c3", "d3") if shared else (arm,))]
        L, info = V3.choose_layout(TN.tgt12(), refs, seeds=range(12))
        d = M.load_json(p) if os.path.exists(p) else {}
        d[k] = dict(layout=[int(v) for v in L], info=info, ref_seed=s0["seed"], time_s=time.time() - t0)
        M.save_json(p, d)
        log(f"layout {k}: {d[k]['layout']} [{time.time()-t0:.0f}s]")
    return d[k]["layout"]


def get_isa(model, arm, r, inst):
    from qiskit import qpy
    name = f"{model}_{arm}_r{r}_i{inst['seed']}"
    pq, pj = os.path.join(ISA, name + ".qpy"), os.path.join(ISA, name + ".json")
    if os.path.exists(pq) and os.path.exists(pj):
        with open(pq, "rb") as f:
            return qpy.load(f)[0], M.load_json(pj), None
    lay = get_layout(model, arm)
    qc = logical(model, arm, inst, r)
    t0 = time.time()
    t, bs, czs = V3.transpile_pinned_all(V3.with_measure(qc), TN.tgt12(), lay, TSEEDS)
    meta = dict(name=name, model=model, arm=arm, r=r, seed=inst["seed"], cz=int(min(czs)), cz_all=[int(c) for c in czs],
                best_tseed=int(bs), layout=lay, transpile_s=time.time() - t0, n_meas=int(t.num_clbits))
    try:
        meta["duration_us"] = float(V3.H.circuit_duration_s(V3.embed(t, TN.ring(), V3.H.get_fake().target.num_qubits)) * 1e6)
    except Exception as ex:  # noqa: BLE001
        meta["duration_us"] = None
        meta["duration_err"] = repr(ex)
    os.makedirs(ISA, exist_ok=True)
    with open(pq, "wb") as f:
        qpy.dump(t, f)
    M.save_json(pj, meta)
    return t, meta, qc


def feas_opt(model, arm, inst, st):
    if arm in ("c3", "d3"):
        b = M.Bin3Base(inst)
        return b.feas, np.unique(M.bin3_index(inst, np.array(st["opt_assignments"]))), b.nq
    b = O.O3Base(inst)
    return b.feas, np.unique(O.o3_index(inst, np.array(st["opt_assignments"]))), b.nq


def one(model, arm, r, inst, st, P, role):
    from qiskit.quantum_info import Statevector
    t12, meta, qc = get_isa(model, arm, r, inst)
    if qc is None:
        qc = logical(model, arm, inst, r)
    feas, opt, nq = feas_opt(model, arm, inst, st)
    ops, perm = N8.local_ops(t12)
    assert len(perm) == nq, (len(perm), nq)
    pid = np.abs(Statevector(qc).data) ** 2
    dev = float(np.abs(N8.ideal_local(ops, perm) - pid).max())
    assert dev < 1e-6, f"ideal check {model} {arm} r={r} seed={inst['seed']} dev={dev:.2e}"
    t0 = time.time()
    q, info = N8.sim_m1(ops, perm, "q1", P)
    pv = N8.marginal(q, perm)
    valid = float(pv[feas].sum())
    raw = float(pv[opt].sum())
    return dict(model=model, arm=arm, r=r, seed=inst["seed"], role=role, cz=meta["cz"], dur_us=meta.get("duration_us"),
                valid=valid, p_opt_raw=raw, p_opt_post=raw / valid if valid > 0 else float("nan"),
                ideal_p_opt=float(pid[opt].sum()), ideal_valid=float(pid[feas].sum()), rand_p_opt=len(opt) / 2 ** nq,
                ideal_dev=dev, sim_s=time.time() - t0, dur_m1_us=float(info.get("dur_us", float("nan"))))


def run_m1(model, arm, r, role, part, npart):
    path = os.path.join(ND, f"m1_{model}_{arm}_r{r}_{role}_p{part}of{npart}.json")
    d = M.load_json(path) if os.path.exists(path) else dict(meta=dict(m1="fit_M1.json, q1, twirl/DD nelkul"), rows=[])
    done = {x["seed"] for x in d["rows"]}
    P = N8.m1_params()
    insts = M.get_set3(INST, model, role, 10 if role == "selection" else 30)
    for j, (inst, st) in enumerate(insts):
        if j % npart != part or inst["seed"] in done:
            continue
        t0 = time.time()
        row = one(model, arm, r, inst, st, P, role)
        d["rows"].append(row)
        M.save_json(path, d)
        log(f"{model} {arm} r={r} i{inst['seed']} {role} cz={row['cz']} valid={row['valid']:.4f} raw={row['p_opt_raw']:.4f} "
            f"ideal={row['ideal_p_opt']:.4f} rand={row['rand_p_opt']:.4f} sim={row['sim_s']:.0f}s [{time.time()-t0:.0f}s]")


def cz_table(specs):
    path = os.path.join(ND, "cz_table.json")
    d = M.load_json(path) if os.path.exists(path) else dict(rows=[])
    have = {(x["model"], x["arm"], x["r"], x["seed"]) for x in d["rows"]}
    for spec in specs:
        model, arms = spec.split(":")
        for arm in arms.split(","):
            for inst, st in M.get_set3(INST, model, "selection", 3):
                for r in (1, 2, 3):
                    if (model, arm, r, inst["seed"]) in have:
                        continue
                    t12, meta, _ = get_isa(model, arm, r, inst)
                    d["rows"].append(dict(model=model, arm=arm, r=r, seed=inst["seed"], cz=meta["cz"], dur_us=meta.get("duration_us")))
                    M.save_json(path, d)
                    log(f"cz {model} {arm} r={r} i{inst['seed']}: {meta['cz']} CZ, {meta.get('duration_us')} us")


def main():
    a = sys.argv[1:]
    if a and a[0] == "--cz":
        cz_table(a[1:])
        return
    if a and a[0] == "--m1":
        model, arm, r, role, part, npart = a[1], a[2], int(a[3]), a[4], int(a[5]), int(a[6])
        run_m1(model, arm, r, role, part, npart)
        return
    print(__doc__)


if __name__ == "__main__":
    main()
