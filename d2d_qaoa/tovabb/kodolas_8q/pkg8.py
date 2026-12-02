"""A beküldési csomag összeállítása (csomag/): ISA-áramkörök qpy-ben, manifest, jóslatfájl, hash-ek. Semmit nem küld be.

Lépések:
  python pkg8.py --build        # qpy + circuits_manifest.json (a karok és lövések a lenti ARMS szerint)
  python pkg8.py --predict      # predictions.json + predictions.sha256 + terv.sha256 + hashes.sha256 (a terv.md-nek már léteznie kell)
  python pkg8.py --selftest     # eval8.py végponttól végpontig: zajmentes (Aer) és M1-ből mintavételezett counts
"""
import hashlib
import os
import shutil
import sys
import zlib

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import enc8 as E  # noqa: E402

V3, H = E.V3, E.V3.H
PKG = os.path.join(HERE, "csomag")
QPYD = os.path.join(PKG, "qpy")
Q1 = os.path.join(E.ROOT, "hullam2", "aer_ablacio", "q1")
INSTS = (1013, 1016, 1019)
ARMS = [
    dict(arm="c8_r3", fam="c8", r=3, shots=4096, role="jelölt (D1)",
         label="8 qubit, bináris kód (00 = elutasítás), kényszermegőrző 3 szintű keverő, r = 3"),
    dict(arm="a12_r3", fam="a12", r=3, shots=1536, role="horgony (D2)",
         label="12 qubit one-hot KM r = 3, a Q1 twirl_none ISA-áramköre változatlanul"),
    dict(arm="d8_r4", fam="d8", r=4, shots=1536, role="leíró (8 qubites büntetőtagos)",
         label="8 qubit domain-wall + büntetőtag (λ = 0,75 γmax), X-keverő, r = 4; a kiválasztó adatos mélységszabály legjobb büntetőtagos 8 qubites változata"),
]
SPAM_SHOTS = 512


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def measured_phys(qc):
    mp = {qc.find_bit(ci.clbits[0]).index: qc.find_bit(ci.qubits[0]).index for ci in qc.data if ci.operation.name == "measure"}
    return [mp[j] for j in range(len(mp))]


DECODER = {"a12": "onehot12", "c8": "bin8", "b8": "bin8", "d8": "dw8"}
ENC_OF_DEC = {"bin8": "bin", "dw8": "dw"}


def opt_index(fam, opt):
    if fam == "a12":
        return int(sum(1 << (3 * k + int(j)) for k, j in enumerate(opt)))
    return int(E.code_index(ENC_OF_DEC[DECODER[fam]], opt))


def render8(ops, perm, name, sch):
    """A Q1 build_q1.render megfelelője: ütemezett (ALAP, core.py) lista -> 156 qubites ISA explicit, 16 dt-re kerekített delay-ekkel,
    a végén barrier és a len(perm) mérés. A helyi index a gyűrűpozíció."""
    from qiskit import QuantumCircuit
    import noisy8 as N
    C, DT, RING = N.C, N.C.DT, N.RING
    qc = QuantumCircuit(156, len(perm))
    items = sorted(sch.items, key=lambda x: (x[0], x[5]))
    at = np.zeros(12)

    def delay_to(q, s_dt):
        d = int(round((s_dt - at[q]) / 16.0)) * 16
        if d > 0:
            qc.delay(d, RING[q], unit="dt")
            at[q] += d
    for (s, dur, nm, qs, par, idx) in items:
        s_dt = s / DT
        if nm == "rz":
            qc.rz(par, RING[qs[0]])
            continue
        for q in qs:
            delay_to(q, s_dt)
        d_dt = int(round(dur / DT))
        if nm == "cz":
            st = max(at[qs[0]], at[qs[1]])
            at[qs[0]] = at[qs[1]] = st + d_dt
            qc.cz(RING[qs[0]], RING[qs[1]])
        else:
            getattr(qc, nm)(RING[qs[0]])
            at[qs[0]] += d_dt
    tend = sch.t_end / DT
    for q in range(12):
        delay_to(q, tend)
    qc.barrier([RING[q] for q in range(12)])
    for j in range(len(perm)):
        qc.measure(RING[perm[j]], j)
    qc.name = name
    return qc


def build():
    from qiskit import qpy
    import isa8
    import noisy8 as N
    os.makedirs(QPYD, exist_ok=True)
    tgt = H.get_fake().target
    q1man = E.load_json(os.path.join(Q1, "circuits_manifest.json"))
    q1sha = {c["name"]: c["qpy_sha256"] for c in list(q1man["circuits"]) + list(q1man["spam"])}
    tests = {i["seed"]: i for i in E.instances("test")}
    circuits, spam = [], []
    for nm in ("spam12_zeros", "spam12_ones"):
        src = os.path.join(Q1, "qpy", nm + ".qpy")
        assert sha(src) == q1sha[nm], nm
        dst = os.path.join(QPYD, nm + ".qpy")
        shutil.copyfile(src, dst)
        spam.append(dict(arm="spam", name=nm, qpy_file="qpy/" + nm + ".qpy", qpy_sha256=sha(dst), shots=SPAM_SHOTS,
                         source="hullam2/aer_ablacio/q1/qpy (változatlan)"))
    for a in ARMS:
        for sd in INSTS:
            idict = tests[sd]
            opt = idict["exact"]["opt_assignments"][0]
            name = f"{a['arm']}__i{sd}"
            dst = os.path.join(QPYD, name + ".qpy")
            if a["fam"] == "a12":
                src = os.path.join(Q1, "qpy", f"twirl_none__i{sd}__f0.qpy")
                assert sha(src) == q1sha[f"twirl_none__i{sd}__f0"], src
                shutil.copyfile(src, dst)
                with open(dst, "rb") as f:
                    full = qpy.load(f)[0]
                src_note = f"hullam2/aer_ablacio/q1/qpy/twirl_none__i{sd}__f0.qpy (változatlan; a 8. futás twirl|none kara)"
                decoder = "onehot12"
            else:
                t12, meta = isa8.get(a["fam"], a["r"], idict)
                ops, perm = N.local_ops(t12)
                sch = N.C.to_sched(ops, N.cal("q1"))
                full = render8(ops, perm, name, sch)
                ops2, perm2 = N.extract_full(full)          # visszaellenőrzés: a kitöltés nem változtat a zajmentes eloszláson
                assert perm2 == perm
                dmax = float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - N.marginal(N.C.ideal_probs(ops), perm)).max())
                assert dmax < 1e-9, (name, dmax)
                with open(dst, "wb") as f:
                    qpy.dump(full, f)
                src_note = (f"isa8/{meta['name']}.qpy (level 3, gyűrű {isa8.ring()}), ALAP-ütemezés a 8. futás kalibrációjával, "
                            "explicit 16 dt-s delay-ek (a Q1 build_q1.render módszere)")
                decoder = DECODER[a["fam"]]
            ops = full.count_ops()
            circuits.append(dict(name=name, arm=a["arm"], fam=a["fam"], r=a["r"], instance=sd, decoder=decoder,
                                 opt_assignment=[int(x) for x in opt], opt_clbit_index=opt_index(a["fam"], opt),
                                 qpy_file="qpy/" + name + ".qpy", qpy_sha256=sha(dst), n_cz=int(ops.get("cz", 0)),
                                 n_1q_pulses=int(ops.get("sx", 0) + ops.get("x", 0)), n_clbits=full.num_clbits,
                                 measured_physical_qubits=measured_phys(full),
                                 duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6), source=src_note))
            print(name, circuits[-1]["n_cz"], round(circuits[-1]["duration_us"], 2), flush=True)
    pubs = [dict(circuit="spam12_zeros", role="spam", shots=SPAM_SHOTS), dict(circuit="spam12_ones", role="spam", shots=SPAM_SHOTS)]
    for sd in INSTS:                       # váltogatva példányonként, hogy a drift ne a karok között essen
        for a in ARMS:
            pubs.append(dict(circuit=f"{a['arm']}__i{sd}", role="arm", shots=a["shots"]))
    man = dict(backend="ibm_kingston", experiment="kodolas_8q", instances=list(INSTS),
               arms=[{k: v for k, v in a.items()} for a in ARMS], circuits=circuits, spam=spam, pubs=pubs,
               total_shots=int(sum(p["shots"] for p in pubs)), ring12=isa8.ring(),
               runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
               decoders={"onehot12": "4 x 3 bit (3k, 3k+1, 3k+2 = ch0, ch1, elutasítás), érvényes: minden regiszterben pontosan egy 1-es",
                         "bin8": "4 x 2 bit (2k = ch0, 2k+1 = ch1), 00 = elutasítás, 11 tiltott"},
               clbit_convention="a counts kulcs jobbról j. karaktere = j. klasszikus bit = j. logikai qubit")
    E.save_json(os.path.join(PKG, "circuits_manifest.json"), man)
    print("manifest:", len(circuits), "áramkör +", len(spam), "SPAM;", man["total_shots"], "lövés")


def _rows():
    rows = []
    for nm in ("noisy8.json", "noisy8_bd.json"):
        p = os.path.join(HERE, nm)
        if os.path.exists(p):
            rows += E.load_json(p)["rows"]
    return rows


def _m(pv, c):
    import noisy8 as N
    if c["decoder"] in ENC_OF_DEC:
        return E.metrics8(pv, ENC_OF_DEC[c["decoder"]], c["opt_assignment"])
    m = N.C.metrics(pv, dict(opt_assignments=[c["opt_assignment"]]))
    return {k: m[k] for k in ("valid", "p_opt_raw", "p_opt_post")}


def calc_predictions():
    """M1 (Q1-kalibráció) központi jóslat a csomag PONTOS áramkörein + sávok (M1-változatok az 1013-ason, FakeKingston, a horgonynál a Q1 mért)."""
    from qiskit import qpy
    import noisy8 as N
    man = E.load_json(os.path.join(PKG, "circuits_manifest.json"))
    rows = _rows()
    P0 = N.m1_params()
    per, dists, xcheck = {}, {}, []
    for c in man["circuits"]:
        with open(os.path.join(PKG, c["qpy_file"]), "rb") as f:
            qc = qpy.load(f)[0]
        ops, perm = N.extract_full(qc)
        q, info = N.sim_m1(ops, perm, "q1", P0)
        pv = N.marginal(q, perm)
        pid = N.marginal(N.C.ideal_probs(ops), perm)
        m, mi = _m(pv, c), _m(pid, c)
        dists[c["name"]] = [float(x) for x in pv]
        fk = [x for x in rows if x["fam"] == c["fam"] and x["r"] == c["r"] and x["seed"] == c["instance"] and x["model"] == "FK"]
        old = [x for x in rows if x["fam"] == c["fam"] and x["r"] == c["r"] and x["seed"] == c["instance"] and x["model"] == "M1:central"]
        if old and c["fam"] != "a12":
            xcheck.append(dict(name=c["name"], d_raw=m["p_opt_raw"] - old[0]["p_opt_raw"], d_valid=m["valid"] - old[0]["valid"]))
        per[c["name"]] = dict(arm=c["arm"], instance=c["instance"], M1=m, ideal=mi, M1_dur_us=info["dur_us"],
                              FK={k: fk[0][k] for k in ("valid", "p_opt_raw", "p_opt_post")} if fk else None)
        print(c["name"], {k: round(100 * v, 2) for k, v in m.items()}, "ideális", round(100 * mi["p_opt_raw"], 2), flush=True)
    an = E.load_json(os.path.join(HERE, "noisy8_anchor.json"))
    arms = {}
    for a in man["arms"]:
        names = [c["name"] for c in man["circuits"] if c["arm"] == a["arm"]]
        mean = lambda src, k: float(np.mean([per[n][src][k] for n in names]))     # noqa: E731
        d = dict(M1={k: mean("M1", k) for k in ("valid", "p_opt_raw", "p_opt_post")},
                 ideal={k: mean("ideal", k) for k in ("valid", "p_opt_raw")})
        if all(per[n]["FK"] for n in names):
            d["FK"] = {k: mean("FK", k) for k in ("valid", "p_opt_raw", "p_opt_post")}
        # sáv
        lo = {k: d["M1"][k] for k in ("valid", "p_opt_raw")}
        hi = dict(lo)
        src = []
        if a["fam"] == "a12":
            for v, rr in an["model"].items():
                for k in ("valid", "p_opt_raw"):
                    x = float(np.mean([r_[k] for r_ in rr]))
                    lo[k], hi[k] = min(lo[k], x), max(hi[k], x)
                src.append(f"M1 {v} (3 példány)")
            me = an["measured_mean"]
            d["Q1_measured"] = {k: me[k] for k in ("valid", "p_opt_raw", "p_opt_post")}
            for k in ("valid", "p_opt_raw"):
                lo[k], hi[k] = min(lo[k], me[k]), max(hi[k], me[k])
            src.append("Q1 mért (8. futás, ugyanezek az áramkörök)")
        else:
            c13 = [x for x in rows if x["fam"] == a["fam"] and x["r"] == a["r"] and x["seed"] == 1013 and x["model"] == "M1:central"][0]
            for x in rows:
                if x["fam"] == a["fam"] and x["r"] == a["r"] and x["seed"] == 1013 and x["model"].startswith("M1:") and x["model"] != "M1:central":
                    for k in ("valid", "p_opt_raw"):
                        y = d["M1"][k] + (x[k] - c13[k])
                        lo[k], hi[k] = min(lo[k], y), max(hi[k], y)
                    src.append(x["model"] + " (eltolás az 1013-ason)")
            if "FK" in d:
                for k in ("valid", "p_opt_raw"):
                    lo[k], hi[k] = min(lo[k], d["FK"][k]), max(hi[k], d["FK"][k])
                src.append("FakeKingston")
        d["band"] = {k: [lo[k], hi[k]] for k in ("valid", "p_opt_raw")}
        d["band_sources"] = src
        sh = a["shots"]
        d["planned_se_raw"] = float(np.sqrt(sum(per[n]["M1"]["p_opt_raw"] * (1 - per[n]["M1"]["p_opt_raw"]) / sh for n in names)) / len(names))
        arms[a["arm"]] = dict(mean=d, per_instance={str(per[n]["instance"]): {k: v for k, v in per[n].items() if k not in ("arm",)} for n in names})
    # "ha a gép úgy tévedne, mint eddig": a jelölt kar M1-jóslata a Q1 két karjának mért/jósolt arányával skálázva
    q1m = E.load_json(os.path.join(Q1, "runs", "fetch_dc64r82nj2vs73dma05g", "eredmeny.json"))["arm_instance_metrics"]
    q1s = E.load_json(os.path.join(Q1, "sim", "central_metrics.json"))
    a1 = man["arms"][0]["arm"]
    cand = {int(k): v["M1"]["p_opt_raw"] for k, v in arms[a1]["per_instance"].items()}
    anc = {int(k): v["M1"]["p_opt_raw"] for k, v in arms[man["arms"][1]["arm"]]["per_instance"].items()}
    miss = {}
    for tag, arm_q1, pred in (("horgony (12q KM r=3, Q1-kalibrációs M1)", "twirl|none", anc),
                              ("út-keverő (Q1 path|path349, 7. futás kalibrációs M1)", "path|path349",
                               {i: float(np.mean([v["p_opt_raw"] for k, v in q1s.items() if k.startswith(f"path_path349__i{i}")])) for i in INSTS})):
        meas = {i: q1m[f"{arm_q1}|{i}"]["p_opt_raw"] for i in INSTS}
        per_i = {i: meas[i] / pred[i] for i in INSTS}
        pooled = float(np.mean(list(meas.values())) / np.mean(list(pred.values())))
        miss[tag] = dict(measured=meas, predicted=pred, ratio_per_instance=per_i, ratio_pooled=pooled,
                         cand_scaled_per_instance=float(np.mean([cand[i] * per_i[i] for i in INSTS])),
                         cand_scaled_pooled=float(np.mean(list(cand.values())) * pooled))
    other = {}
    for fam, r in (("c8", 4), ("b8", 6), ("b8", 3), ("d8", 3), ("c8", 2)):
        v = [x["p_opt_raw"] for x in rows if x["fam"] == fam and x["r"] == r and x["seed"] in INSTS and x["model"] == "M1:central"]
        if len(v) == len(INSTS):
            other[f"{fam}_r{r}"] = float(np.mean(v))
    return dict(arms=arms, distributions=dists, xcheck_vs_noisy8=xcheck, depth_rule=depth_rule(), miss_scenarios=miss,
                other_8q_m1=other,
                depth_rule_pen={"b8 (bináris)": depth_rule("b8"), "d8 (domain-wall)": depth_rule("d8")})


def depth_rule(fam="c8"):
    """A mélységszabály csak kiválasztó adatokkal: F (gyűrű, sikerproxy, 1013-as tesztpéldány áramköre; az F a CZ-számtól és a
    kalibrációtól függ, a példánytól itt nem) x P_kiv (ramp_selection.json sel_p_opt, cp_seq) + (1 - F) / 256."""
    hc = E.load_json(os.path.join(HERE, "hwcost8.json"))
    out = {}
    for r in range(1, 7):
        F = [x["success_proxy"] for x in hc["rows"] if x["fam"] == fam and x["r"] == r and x["placement"] == "ring"]
        if fam == "c8":
            ps = E.cp_ramp(r)["sel_p_opt"]
        else:
            import ramps8 as R
            ps = R.chosen(R.load_selection(), {"b8": "bin", "d8": "dw"}[fam], r, "nyers")["sel_p_opt"]
        if F:
            F = float(np.mean(F))
            out[str(r)] = dict(F=F, p_sel=ps, est=F * ps + (1 - F) / 256)
    return out


def finalize(force=False):
    """terv.md (a TERV sablonból, a kiszámolt jóslatokkal) -> predictions.json (hash-ekkel) -> .sha256 fájlok. Felülírás csak --force-szal."""
    pj = os.path.join(PKG, "predictions.json")
    if os.path.exists(pj) and not force:
        raise SystemExit("a predictions.json már rögzítve van; új jóslathoz új fájlnév/--force kell")
    import terv8
    man = E.load_json(os.path.join(PKG, "circuits_manifest.json"))
    cp = calc_predictions()
    E.save_json(os.path.join(HERE, "pkg8_calc.json"), {k: v for k, v in cp.items() if k != "distributions"})
    text = terv8.render(man, cp)
    with open(os.path.join(PKG, "terv.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    a1, a2 = man["arms"][0]["arm"], man["arms"][1]["arm"]
    files = ["terv.md", "circuits_manifest.json", "eval8.py", "run_ibm_8q.py"] + [c["qpy_file"] for c in man["circuits"]] + [s["qpy_file"] for s in man["spam"]]
    model_files = {}
    for rel in ("enc8.py", "noisy8.py", "isa8.py", "hwcost8.py", "ramps8.py", "pkg8.py", "terv8.py", "noisy8.json", "noisy8_anchor.json",
                "ramps8_selection.json", "hwcost8.json"):
        if os.path.exists(os.path.join(HERE, rel)):
            model_files["kodolas_8q/" + rel] = sha(os.path.join(HERE, rel))
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        model_files[rel] = sha(os.path.join(E.ROOT, rel))
    pred = dict(title="kodolas_8q: 8 qubites kódolás KM-keverővel az ibm_kingstonon, előre rögzített jóslat",
                status="a hardveres adat ELŐTT rögzítve; a beküldésről a szülő session dönt",
                instances=man["instances"], arms=man["arms"],
                predictions={a: v for a, v in cp["arms"].items()},
                bands={a: v["mean"]["band"] for a, v in cp["arms"].items()},
                decision_rules=dict(
                    D1=dict(arm=a1, threshold=0.0625, text=f"{a1}: a 3 példányra átlagolt nyers P(opt) > 6,25% (egyoldali 95%, lövészaj)"),
                    D2=dict(arm=a1, ref=a2, text=f"{a1} − {a2}: a nyers P(opt) példányonként párosított átlagos különbsége > 0 (egyoldali 95%)")),
                distributions=cp["distributions"],
                model="M1 (hullam2/aer_ablacio/fit_M1.json), a 8. kingstoni futás (2026-11-29) kalibrációja és SPAM-ja",
                hashes={f: sha(os.path.join(PKG, f)) for f in files}, model_files=model_files)
    E.save_json(pj, pred)
    h = sha(pj)
    with open(os.path.join(PKG, "predictions.sha256"), "w", newline="\n") as f:
        f.write(f"{h}  predictions.json\n")
    with open(os.path.join(PKG, "terv.sha256"), "w", newline="\n") as f:
        f.write(f"{sha(os.path.join(PKG, 'terv.md'))}  terv.md\n")
    with open(os.path.join(PKG, "hashes.sha256"), "w", newline="\n") as f:
        for rel in ["predictions.json"] + files:
            f.write(f"{sha(os.path.join(PKG, rel))}  {rel}\n")
    print("predictions.json SHA-256:", h)
    print("terv.md SHA-256:", sha(os.path.join(PKG, "terv.md")))


def selftest():
    """(1) zajmentes Aer-szimuláció a manifest minden ISA-áramkörén -> eval8 -> ideális P(opt); (2) M1-ből mintavételezett counts -> eval8 ->
    a jóslatfájl központi értékei (mintavételi hibán belül)."""
    import json
    from qiskit import qpy
    from qiskit_aer import AerSimulator
    sys.path.insert(0, PKG)
    import eval8
    man = E.load_json(os.path.join(PKG, "circuits_manifest.json"))
    pred = E.load_json(os.path.join(PKG, "predictions.json")) if os.path.exists(os.path.join(PKG, "predictions.json")) else None
    sim = AerSimulator(method="statevector")
    pubs, ideal = [], {}
    for c in man["circuits"]:
        with open(os.path.join(PKG, c["qpy_file"]), "rb") as f:
            qc = qpy.load(f)[0]
        cnt = sim.run(qc, shots=200000, seed_simulator=zlib.crc32(c["name"].encode())).result().get_counts()
        pubs.append(dict(circuit=c["name"], shots=200000, counts=cnt))
        ideal[c["name"]] = c
    for s in man["spam"]:
        pubs.append(dict(circuit=s["name"], shots=1, counts={"0" * 12: 1}))
    dummy = dict(decision_rules=dict(D1=dict(arm=man["arms"][0]["arm"], threshold=0.0625, text="önteszt"),
                                     D2=dict(arm=man["arms"][0]["arm"], ref=man["arms"][1]["arm"], text="önteszt")), bands={})
    res = eval8.evaluate(dict(pubs=pubs), man, pred or dummy)
    tests = {i["seed"]: i for i in E.instances("test")}
    worst = 0.0
    out = {}
    for c in man["circuits"]:
        m = res["per_circuit"][f"{c['arm']}|{c['instance']}"]
        idict = tests[c["instance"]]
        inst = E.V.inst_from_json(idict)
        if c["fam"] in ("a12", "c8"):
            e = E.cp_ramp(c["r"])
            cp3 = V3.CP3(inst, idict["exact"])
            want = cp3.metrics(cp3.probs(V3.ramp(e["dg"], e["db"], c["r"]), "seq"))["p_opt"]
            want_valid = 1.0
        else:
            import ramps8 as R
            enc = ENC_OF_DEC[c["decoder"]]
            ch = R.chosen(R.load_selection(), enc, c["r"], "nyers")
            ps = E.Pen8(inst, idict["exact"], enc, E.lam_value(inst, ch["lam_f"]))
            mm = ps.metrics(ps.probs(V3.ramp(ch["dg"], ch["db"], c["r"])))
            want, want_valid = mm["p_opt"], mm["feasible"]
        z = (m["p_opt_raw"] - want) / np.sqrt(want * (1 - want) / 200000)
        zv = (m["valid"] - want_valid) / np.sqrt(max(want_valid * (1 - want_valid), 1e-12) / 200000) if want_valid < 1 else 0.0
        worst = max(worst, abs(z), abs(zv))
        out[c["name"]] = dict(eval_raw=m["p_opt_raw"], eval_valid=m["valid"], ideal=want, ideal_valid=want_valid, z=float(z), z_valid=float(zv))
        print(c["name"], f"eval {m['p_opt_raw']:.4f} valid {m['valid']:.4f} | ideális {want:.4f} / {want_valid:.4f} | z {z:+.2f} {zv:+.2f}")
    assert worst < 4.5, worst
    assert all(abs(out[k]["eval_valid"] - 1.0) < 1e-12 for k in out if out[k]["ideal_valid"] == 1.0)
    # (2) M1-ből mintavételezett counts a jelölt karon
    rep = dict(ideal=out, max_abs_z=worst)
    if pred:
        rng = np.random.default_rng(7)
        pubs2 = []
        for c in man["circuits"]:
            pv = np.asarray(pred["distributions"][c["name"]], float)
            pv = pv / pv.sum()
            n = 400000
            draws = rng.multinomial(n, pv)
            nb = c["n_clbits"]
            pubs2.append(dict(circuit=c["name"], shots=n, counts={format(i, f"0{nb}b"): int(k) for i, k in enumerate(draws) if k}))
        for s in man["spam"]:
            pubs2.append(dict(circuit=s["name"], shots=1, counts={"0" * 12: 1}))
        res2 = eval8.evaluate(dict(pubs=pubs2), man, pred)
        chk = {}
        for a, v in res2["arms"].items():
            p = pred["predictions"][a]["mean"]["M1"]
            chk[a] = dict(eval_raw=v["p_opt_raw"], pred_raw=p["p_opt_raw"], eval_valid=v["valid"], pred_valid=p["valid"])
            print("M1-minta", a, {k: round(100 * x, 3) for k, x in chk[a].items()})
            assert abs(v["p_opt_raw"] - p["p_opt_raw"]) < 0.002 and abs(v["valid"] - p["valid"]) < 0.003
        rep["m1_sampled"] = chk
    E.save_json(os.path.join(HERE, "pkg8_selftest.json"), rep)
    print("PKG SELFTEST OK")
    return json


if __name__ == "__main__":
    if "--build" in sys.argv:
        build()
    if "--finalize" in sys.argv:
        finalize("--force" in sys.argv)
    if "--selftest" in sys.argv:
        selftest()
