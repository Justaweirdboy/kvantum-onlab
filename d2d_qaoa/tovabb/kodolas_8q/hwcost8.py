"""CZ-szám és időtartam FakeKingstonon: (a) 12 qubites KM (referencia), (b)/(c)/(d) 8 qubit.

Két elhelyezés:
  ring  : a projekt rögzített 12 qubites gyűrűje (results_v3/hw_layout.json) mint 12 qubites target; a 8 logikai qubit
          elrendezését a V3.choose_layout választja (SABRE-jelöltek, egy kiválasztó példány r = 2 áramkörén), a maradék
          4 gyűrűqubit útválasztásra használható. Fordítás: preset optimization_level=3, 10 mag (0..9), a legkevesebb CZ.
  free  : szabad elrendezés és útválasztás a teljes FakeKingstonon (H.transpile_best, level 3, 10 mag).
Időtartam: H.circuit_duration_s (ALAP, a FakeKingston kapuidőivel).
Használat: python hwcost8.py [--quick]
"""
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import enc8 as E  # noqa: E402
import ramps8 as R  # noqa: E402

V3, D, H = E.V3, E.D, E.V3.H
SEEDS = list(range(10))
OUT = os.path.join(HERE, "hwcost8.json")


def circuits_for(idict, fam, r, sel=None):
    """Logikai áramkör méréssel. fam: a12 | c8 | b8 | d8."""
    inst = E.V.inst_from_json(idict)
    st = idict["exact"]
    if fam == "a12":
        e = E.cp_ramp(r)
        return V3.with_measure(V3.v3_circuit(D.build_model(inst, "cp"), V3.ramp(e["dg"], e["db"], r), "cp_seq"))
    if fam == "c8":
        cp3 = V3.CP3(inst, st)
        e = E.cp_ramp(r)
        return E.with_measure(E.cp8_circuit(E.model8(inst, "bin"), V3.ramp(e["dg"], e["db"], r), cp3.scale, "seq", 0.0, cp3))
    enc = {"b8": "bin", "d8": "dw"}[fam]
    e = R.chosen(sel, enc, r)
    m = E.model8(inst, enc, E.lam_value(inst, e["lam_f"]))
    return E.with_measure(E.pen8_circuit(m, V3.ramp(e["dg"], e["db"], r)))


def main():
    quick = "--quick" in sys.argv
    lay = E.load_json(os.path.join(E.ROOT, "results_v3", "hw_layout.json"))
    ring = lay["ring"]
    tgt = H.get_fake().target
    tgt12 = V3.ring_target(tgt, ring)
    sel = R.load_selection()
    data = E.load_json(OUT) if os.path.exists(OUT) else dict(meta=dict(backend="FakeKingston", ring=ring, seeds=SEEDS,
                                                                        transpile="preset optimization_level=3"), layouts={}, rows=[])
    have = {(x["fam"], x["r"], x["seed"], x["placement"]) for x in data["rows"]}
    t0 = time.time()
    s0 = E.instances("selection", 1)[0]
    fams = ["a12", "c8", "b8", "d8"]
    for a in sys.argv:
        if a.startswith("--fams="):
            fams = a.split("=", 1)[1].split(",")
    for fam in fams:
        if fam not in data["layouts"]:
            if fam == "a12":
                data["layouts"][fam] = dict(layout=lay["layout"], note="a projekt rögzített elrendezése (hw_layout.json)")
            else:
                refs = [circuits_for(s0, fam, 2, sel)]
                L, info = V3.choose_layout(tgt12, refs, seeds=range(12))
                data["layouts"][fam] = dict(layout=L, physical=[ring[i] for i in L], info=info,
                                            note=f"V3.choose_layout, kiválasztó példány {s0['seed']}, r = 2")
            E.save_json(OUT, data)
            print(fam, "layout", data["layouts"][fam]["layout"], f"[{time.time()-t0:.0f}s]", flush=True)
    rs = [3] if quick else [1, 2, 3, 4, 5, 6]
    insts = E.instances("test", 1 if quick else 3)
    for idict in insts:
        for fam in fams:
            for r in rs:
                if fam == "a12" and r not in (3, 4) and idict["seed"] != insts[0]["seed"]:
                    continue
                key = (fam, r, idict["seed"], "ring")
                if key in have:
                    continue
                qc = circuits_for(idict, fam, r, sel)
                ts = time.time()
                t, bs, czs = V3.transpile_pinned_all(qc, tgt12, data["layouts"][fam]["layout"], SEEDS)
                full = V3.embed(t, ring, tgt.num_qubits)
                used = sorted({ring[t.find_bit(q).index] for ci in t.data for q in ci.qubits if ci.operation.name not in ("barrier",)})
                row = dict(fam=fam, r=r, seed=idict["seed"], placement="ring", cz=min(czs), cz_all=czs, cz_median=float(np.median(czs)),
                           best_tseed=bs, depth=int(t.depth()), duration_us=H.circuit_duration_s(full) * 1e6,
                           success_proxy=H.success_proxy(full)[0], used_physical=used, n_1q=int(sum(v for k, v in t.count_ops().items() if k in ("sx", "x"))),
                           t_s=time.time() - ts)
                data["rows"].append(row)
                have.add(key)
                E.save_json(OUT, data)
                print(f"[{time.time()-t0:6.0f}s] {fam} r={r} seed {idict['seed']} ring: CZ {row['cz']} (med {row['cz_median']:.0f}) "
                      f"dur {row['duration_us']:.2f}us proxy {row['success_proxy']:.3f} used {len(used)} q", flush=True)
                if idict["seed"] == insts[0]["seed"]:
                    key = (fam, r, idict["seed"], "free")
                    if key in have:
                        continue
                    ts = time.time()
                    tf, cz, depth, bsf, czf = H.transpile_best(qc, seeds=SEEDS)
                    lay_f = list(tf.layout.initial_index_layout(filter_ancillas=True))
                    row = dict(fam=fam, r=r, seed=idict["seed"], placement="free", cz=cz, cz_all=czf, cz_median=float(np.median(czf)),
                               best_tseed=bsf, depth=int(depth), duration_us=H.circuit_duration_s(tf) * 1e6,
                               success_proxy=H.success_proxy(tf)[0], layout_physical=lay_f, t_s=time.time() - ts)
                    data["rows"].append(row)
                    have.add(key)
                    E.save_json(OUT, data)
                    print(f"[{time.time()-t0:6.0f}s] {fam} r={r} seed {idict['seed']} free: CZ {row['cz']} (med {row['cz_median']:.0f}) "
                          f"dur {row['duration_us']:.2f}us proxy {row['success_proxy']:.3f} layout {lay_f}", flush=True)
    print("kész", f"{time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
