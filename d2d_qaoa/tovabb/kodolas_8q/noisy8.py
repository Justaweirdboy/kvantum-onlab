"""Zajos szimuláció: (1) az M1 modell (hullam2/aer_ablacio/core.py, fit_M1.json) a rögzített gyűrűn, (2) a FakeKingston
ütemezett zajmodellje (AerSimulator.from_backend, density_matrix, ALAP, DD nélkül), mint a d2d_v3.py run_hw_noisy.

M1 kalibráció: 'q1' = a 8. kingstoni futás (2026-11-29) calibration_at_job_time + a futás SPAM-áramköreiből (spam12_zeros/ones,
eleje+vége, 2x1024 lövés) becsült p01/p10; 'run7' = a 7. futásé (a q1/sim/central_metrics.json ellenőrzéséhez).
A 8 qubites áramkörök 12 helyi qubiten futnak (a nem mért gyűrűqubitek útválasztásra kellhetnek); a kiolvasási mátrix után
a mért 8 bitre marginalizálok. Twirl és DD nincs (a Q1 szerint ez a legjobb).

Használat:
  python noisy8.py --check                     # M1 reprodukálja-e a q1/sim/central_metrics.json twirl_none értékeit (run7)
  python noisy8.py --anchor                    # 12 qubites KM r=3 (Q1 ISA) a Q1-kalibrációval vs a Q1 mért értékei
  python noisy8.py --run FAM R1,R2 N [VAR]     # FAM r-ek az első N tesztpéldányon, M1 (q1) + FakeKingston
"""
import os
import sys
import time

sys.dont_write_bytecode = True
os.environ.setdefault("AER_THREADS", "4")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import enc8 as E  # noqa: E402

AER = os.path.join(E.ROOT, "hullam2", "aer_ablacio")
Q1 = os.path.join(AER, "q1")
Q1F = os.path.join(Q1, "runs", "fetch_dc64r82nj2vs73dma05g")
sys.path.insert(0, AER)
import core as C  # noqa: E402

V3, H = E.V3, E.V3.H
OUT = os.path.join(HERE, os.environ.get("NOISY8_OUT", "noisy8.json"))   # párhuzamos futásokhoz külön fájl
RING = [51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58]
SHOTS_FK = 32768


def m1_params(**over):
    b = E.load_json(os.path.join(AER, "fit_M1.json"))["P"]
    kw = dict(k_cz=b["k_cz"], k_1q=b["k_1q"], phi_scale=b["phi_scale"], t1_scale=b["t1_scale"], zz_khz=b["zz_khz"], sx_over=b["sx_over"], q11=0.0)
    kw.update(over)
    return C.Params(**kw)


VARIANTS = {"central": {}, "zz6": dict(zz_khz=6.0), "zz12": dict(zz_khz=12.0), "t1_x0.75": "t1*0.75", "t1_x1.25": "t1*1.25",
            "t1_x1.67": "t1*1.67", "sx_0x": dict(sx_over=0.0), "sx_2x": "sx*2", "kcz_x1.25": "kcz*1.25", "kcz_x0.8": "kcz*0.8"}


def params_variant(v):
    P0 = m1_params()
    o = VARIANTS[v]
    if isinstance(o, dict):
        return m1_params(**o)
    k, f = o.split("*")
    f = float(f)
    if k == "t1":
        return m1_params(t1_scale=P0.t1_scale * f)
    if k == "sx":
        return m1_params(sx_over=P0.sx_over * f)
    if k == "kcz":
        return m1_params(k_cz=P0.k_cz * f)
    raise ValueError(v)


def spam_q1():
    c = E.load_json(os.path.join(Q1F, "q1_counts.json"))
    clmap = [52, 53, 55, 71, 72, 74, 58, 73, 75, 51, 54, 59]      # a spam12_* qpy mérési sorrendje (ellenőrizve)
    acc = {q: [0, 0, 0, 0] for q in clmap}                          # n0, one|0, n1, zero|1
    for p in c["pubs"]:
        if p["circuit"] not in ("spam12_zeros", "spam12_ones"):
            continue
        prep1 = p["circuit"] == "spam12_ones"
        for key, n in p["counts"].items():
            s = key.replace(" ", "")
            for j, q in enumerate(clmap):
                b = s[len(s) - 1 - j] == "1"
                if prep1:
                    acc[q][2] += n
                    acc[q][3] += (not b) * n
                else:
                    acc[q][0] += n
                    acc[q][1] += b * n
    return {str(q): dict(p01=a[1] / a[0], p10=a[3] / a[2], n0=a[0], n1=a[2]) for q, a in acc.items()}


_CAL = {}


def cal(name):
    if name not in _CAL:
        if name == "q1":
            cj = E.load_json(os.path.join(Q1F, "job_meta.json"))["calibration_at_job_time"]
            _CAL[name] = C.Cal(cj, spam_q1(), RING)
        elif name == "run7":
            _CAL[name] = C.make_cal(C.load_run(7))
        else:
            raise ValueError(name)
    return _CAL[name]


def local_ops(t12):
    """12 qubites helyi ISA (a ring_target fordítása: qubit i = gyűrűpozíció i) -> (ops, perm8) a core.py formátumában."""
    ops, perm = [], {}
    for ci in t12.data:
        nm = ci.operation.name
        qs = tuple(t12.find_bit(q).index for q in ci.qubits)
        if nm == "barrier":
            continue
        if nm == "measure":
            perm[t12.find_bit(ci.clbits[0]).index] = qs[0]
        elif nm == "rz":
            ops.append(("rz", qs[0], float(ci.operation.params[0])))
        elif nm in ("sx", "x"):
            ops.append((nm, qs[0], None))
        elif nm == "cz":
            ops.append(("cz", qs, None))
        elif nm == "delay":
            raise ValueError("delay a fordított áramkörben")
        else:
            raise ValueError(nm)
    return ops, [perm[j] for j in range(len(perm))]


def extract_full(isa):
    """156 qubites ISA (fizikai indexek, a gyűrűn) -> (ops, perm) helyi gyűrűindexekkel; 8 vagy 12 mérés. A delay-ek megmaradnak."""
    loc = {p: i for i, p in enumerate(RING)}
    ops, perm = [], {}
    for ci in isa.data:
        nm = ci.operation.name
        qs = tuple(isa.find_bit(q).index for q in ci.qubits)
        if nm == "barrier":
            continue
        if nm == "measure":
            perm[isa.find_bit(ci.clbits[0]).index] = loc[qs[0]]
        elif nm == "rz":
            ops.append(("rz", loc[qs[0]], float(ci.operation.params[0])))
        elif nm in ("sx", "x"):
            ops.append((nm, loc[qs[0]], None))
        elif nm == "cz":
            ops.append(("cz", (loc[qs[0]], loc[qs[1]]), None))
        elif nm == "delay":
            d, unit = ci.operation.duration, ci.operation.unit
            sec = d * C.DT if unit == "dt" else (d if unit == "s" else None)
            if qs[0] in loc:
                ops.append(("delay", loc[qs[0]], float(sec)))
        else:
            raise ValueError(nm)
    return ops, [perm[j] for j in range(len(perm))]


def marginal(pv12, perm):
    """12 qubites helyi eloszlás -> a mért klasszikus bitek eloszlása (index bit j = perm[j]. helyi qubit)."""
    n = len(perm)
    t = pv12.reshape((2,) * 12)                       # tengely a <-> helyi qubit 11-a
    keep = [11 - perm[n - 1 - k] for k in range(n)]   # új k. tengely = bit n-1-k
    rest = [a for a in range(12) if a not in keep]
    t = np.transpose(t, keep + rest).reshape((1 << n, -1)).sum(1)
    return t


def sim_m1(ops, perm, calname, P):
    cl = cal(calname)
    sch = C.to_sched(ops, cl)
    pv, info = C.simulate_sched(sch, cl, P)
    q = C.apply_readout(pv, cl.ro, P.ro_scale)
    info.update(dur_us=sch.duration(cl) * 1e6, n_cz=sch.n_cz)
    return q, info


def ideal_local(ops, perm):
    return marginal(C.ideal_probs(ops), perm)


_FK = {}


def sim_fk(t12, shots=SHOTS_FK, seed=0):
    from qiskit_aer import AerSimulator
    if "s" not in _FK:
        _FK["s"] = AerSimulator.from_backend(H.get_fake(), method="density_matrix", max_parallel_threads=int(os.environ["AER_THREADS"]))
    full = V3.embed(t12, RING, H.get_fake().target.num_qubits)
    circ = H.schedule(full, dd=False)
    counts = _FK["s"].run(circ, shots=shots, seed_simulator=seed).result().get_counts()
    return E.counts_to_pv8(counts) if t12.num_clbits == 8 else counts


def check():
    """M1 + run7: a Q1 twirl_none áramkörei -> egyezik-e a q1/sim/central_metrics.json-nal."""
    from qiskit import qpy
    ref = E.load_json(os.path.join(Q1, "sim", "central_metrics.json"))
    P = m1_params()
    tests = {i["seed"]: i for i in E.instances("test")}
    out = {}
    for sd in (1013, 1016, 1019):
        nm = f"twirl_none__i{sd}__f0"
        with open(os.path.join(Q1, "qpy", nm + ".qpy"), "rb") as f:
            isa = qpy.load(f)[0]
        ops, perm = C.extract(isa, RING)
        q, info = sim_m1(ops, perm, "run7", P)
        m = C.metrics(C.to_clbit(q, perm), tests[sd]["exact"])
        d = max(abs(m[k] - ref[nm][k]) for k in ("valid", "p_opt_raw", "p_opt_post", "w0", "w2"))
        out[nm] = dict(mine=m, ref=ref[nm], max_abs_diff=d)
        print(nm, {k: round(v, 5) for k, v in m.items()}, "max diff", f"{d:.2e}", flush=True)
    return out


def anchor(variants=None):
    """12 qubites KM r=3 (a Q1 twirl_none ISA-ja) a Q1-kalibrációval, M1 központi + változatok, vs a Q1 mért értékei."""
    from qiskit import qpy
    meas = E.load_json(os.path.join(Q1F, "eredmeny.json"))["arm_instance_metrics"]
    tests = {i["seed"]: i for i in E.instances("test")}
    path = os.path.join(HERE, "noisy8_anchor.json")
    old = E.load_json(path) if os.path.exists(path) else {}
    out = old.get("model", {})
    for v in (variants or list(VARIANTS)):
        if v in out:
            continue
        P = params_variant(v)
        rows = []
        for sd in (1013, 1016, 1019):
            nm = f"twirl_none__i{sd}__f0"
            with open(os.path.join(Q1, "qpy", nm + ".qpy"), "rb") as f:
                isa = qpy.load(f)[0]
            ops, perm = C.extract(isa, RING)
            q, info = sim_m1(ops, perm, "q1", P)
            m = C.metrics(C.to_clbit(q, perm), tests[sd]["exact"])
            rows.append(dict(seed=sd, **{k: m[k] for k in ("valid", "p_opt_raw", "p_opt_post", "w0", "w2")}, dur_us=info["dur_us"]))
        out[v] = rows
        mm = {k: float(np.mean([r[k] for r in rows])) for k in ("valid", "p_opt_raw", "p_opt_post")}
        print(v, {k: round(100 * x, 2) for k, x in mm.items()}, flush=True)
        me = {k: float(np.mean([meas[f"twirl|none|{sd}"][k] for sd in (1013, 1016, 1019)])) for k in ("valid", "p_opt_raw", "p_opt_post")}
        E.save_json(path, dict(model=out, measured={str(sd): meas[f"twirl|none|{sd}"] for sd in (1013, 1016, 1019)}, measured_mean=me))
    me = {k: float(np.mean([meas[f"twirl|none|{sd}"][k] for sd in (1013, 1016, 1019)])) for k in ("valid", "p_opt_raw", "p_opt_post")}
    print("Q1 mért", {k: round(100 * x, 2) for k, x in me.items()})
    return dict(model=out, measured={str(sd): meas[f"twirl|none|{sd}"] for sd in (1013, 1016, 1019)}, measured_mean=me)


def enc_of(fam):
    return {"c8": "bin", "b8": "bin", "d8": "dw"}[fam]


def run(fam, rs, n, variants=("central",), fk=True):
    import isa8
    data = E.load_json(OUT) if os.path.exists(OUT) else dict(meta=dict(m1="fit_M1.json, Q1 (8. futás) kalibráció + SPAM", fk=f"FakeKingston from_backend, ALAP, {SHOTS_FK} lövés"), rows=[])
    have = {(x["fam"], x["r"], x["seed"], x["model"]) for x in data["rows"]}
    t0 = time.time()
    for idict in E.instances("test", n):
        opt = idict["exact"]["opt_assignments"][0]
        for r in rs:
            t12, meta = isa8.get(fam, r, idict)
            ops, perm = local_ops(t12)
            pid = ideal_local(ops, perm)
            if fam == "a12":
                mid = C.metrics(C.to_clbit(C.ideal_probs(ops), perm), idict["exact"])
            else:
                mid = E.metrics8(pid, enc_of(fam), opt)
            for v in variants:
                key = (fam, r, idict["seed"], "M1:" + v)
                if key in have:
                    continue
                q, info = sim_m1(ops, perm, "q1", params_variant(v))
                if fam == "a12":
                    m = C.metrics(C.to_clbit(q, perm), idict["exact"])
                    m = {k: m[k] for k in ("valid", "p_opt_raw", "p_opt_post")}
                else:
                    m = E.metrics8(marginal(q, perm), enc_of(fam), opt)
                data["rows"].append(dict(fam=fam, r=r, seed=idict["seed"], model="M1:" + v, cz=meta["cz"], dur_us=info["dur_us"],
                                         ideal=mid, **m, sim_s=info["sim_s"]))
                have.add(key)
                E.save_json(OUT, data)
                print(f"[{time.time()-t0:6.0f}s] {fam} r={r} {idict['seed']} M1:{v} CZ={meta['cz']} valid={m['valid']:.3f} raw={m['p_opt_raw']:.4f} "
                      f"post={m['p_opt_post']:.4f} ideal={mid['p_opt_raw']:.4f}", flush=True)
            key = (fam, r, idict["seed"], "FK")
            if fk and fam != "a12" and key not in have:
                import zlib
                pv8 = sim_fk(t12, seed=zlib.crc32(f"fk|{fam}|{r}|{idict['seed']}".encode()) % 100000)
                m = E.metrics8(pv8, enc_of(fam), opt)
                data["rows"].append(dict(fam=fam, r=r, seed=idict["seed"], model="FK", cz=meta["cz"], dur_us=meta["duration_us"], ideal=mid, **m))
                have.add(key)
                E.save_json(OUT, data)
                print(f"[{time.time()-t0:6.0f}s] {fam} r={r} {idict['seed']} FK CZ={meta['cz']} valid={m['valid']:.3f} raw={m['p_opt_raw']:.4f} "
                      f"post={m['p_opt_post']:.4f}", flush=True)


if __name__ == "__main__":
    pass  # normál prioritás: alacsonyon a többi session teljesen kiéhezteti
    a = sys.argv[1:]
    if a and a[0] == "--check":
        E.save_json(os.path.join(HERE, "noisy8_check.json"), check())
    elif a and a[0] == "--anchor":
        E.save_json(os.path.join(HERE, "noisy8_anchor.json"), anchor(a[1].split(",") if len(a) > 1 else None))
    elif a and a[0] == "--run":
        fam, rs, n = a[1], [int(x) for x in a[2].split(",")], int(a[3])
        pos = [x for x in a[4:] if not x.startswith("--")]
        var = tuple(pos[0].split(",")) if pos else ("central",)
        run(fam, rs, n, var, fk="--nofk" not in a)
