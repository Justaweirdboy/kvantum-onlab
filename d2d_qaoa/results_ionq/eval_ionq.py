"""Az IonQ Forte-1 próba kiértékelése az Open Quantum portálról letöltött eredmény-JSON-okból. Csak helyi számolás.

    python results_ionq/eval_ionq.py --w W.json --r3 R3.json --sim SIM_R3.json
        W.json, R3.json: a két hardveres job letöltött eredménye (csak W, KM r = 3)
        SIM_R3.json: ugyanennek a KM r = 3 fájlnak az ingyenes szimulátoron (ibm:qiskit) futtatott eredménye;
                     ebből dönti el a bitsorrendet (ott az ideális P(opt) ismert). --order qiskit|reversed kézzel is megadható.
    python results_ionq/eval_ionq.py --selftest

Az eredmény-JSON formája gépenként eltérhet. A szkript megkeresi benne a mérési eloszlást: bitsor-, egész- vagy
hexakulcsú szótárat, darabszámmal vagy valószínűséggel (valószínűségnél --shots kell, alapértelmezés 499). Egész és hexa
kulcsnál a 0. qubit a legkisebb helyiérték (az IonQ és a Qiskit szokása).
Kimenet: results_ionq/runs/eval_ionq.md és .json.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PKG = os.path.join(ROOT, "results_hw2", "hw")
N = 12
R3, W = "cp_seq_r3_seed1013", "w_only_r0_seed1013"


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def runner():
    spec = importlib.util.spec_from_file_location("run_ibm_hw2", os.path.join(PKG, "run_ibm_hw2.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


BIT = re.compile(r"^[01 ]+$")
HEX = re.compile(r"^0x[0-9a-fA-F]+$")
DEC = re.compile(r"^\d+$")


def _key_to_bits(k):
    k = str(k).strip()
    if BIT.match(k) and len(k.replace(" ", "")) == N:
        return k.replace(" ", "")              # bitsor: Qiskit-sorrendet feltételezünk (jobb szélső = 0. bit), lásd --order
    if HEX.match(k):
        return format(int(k, 16), f"0{N}b")
    if DEC.match(k):
        return format(int(k), f"0{N}b")
    return None


def _candidates(obj, path=""):
    if isinstance(obj, dict):
        vals = list(obj.values())
        if obj and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in vals):
            bits = [_key_to_bits(k) for k in obj]
            if all(b is not None for b in bits):
                yield path, obj
        for k, v in obj.items():
            yield from _candidates(v, f"{path}/{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _candidates(v, f"{path}[{i}]")


def parse_counts(path, shots):
    with open(path, encoding="utf-8") as f:
        obj = json.load(f)
    cands = list(_candidates(obj))
    if not cands:
        raise SystemExit(f"{path}: nem találtam mérési eloszlást (bitsor-, egész- vagy hexakulcsú szótárat)")
    pref = [c for c in cands if re.search(r"count|histogram|prob|result", c[0], re.I)] or cands
    where, d = max(pref, key=lambda c: len(c[1]))
    tot = sum(d.values())
    is_prob = abs(tot - 1.0) < 1e-6 and all(v <= 1.0 for v in d.values())
    counts = {}
    for k, v in d.items():
        b = _key_to_bits(k)
        counts[b] = counts.get(b, 0.0) + (v * shots if is_prob else v)
    k0 = str(next(iter(d))).strip()
    key_type = "bitstring" if BIT.match(k0) and len(k0.replace(" ", "")) == N else ("hex" if HEX.match(k0) else "int")
    return counts, dict(path_in_json=where or "/", kind="probability" if is_prob else "count", total=(shots if is_prob else tot),
                        n_keys=len(d), key_type=key_type)


def reorder(counts, order):
    return counts if order == "qiskit" else {k[::-1]: v for k, v in counts.items()}


def choose_order(R, inst, sim_counts, ideal_p_opt):
    res = {}
    for o in ("qiskit", "reversed"):
        m = R.metrics_from_counts(inst, reorder(sim_counts, o))
        res[o] = m["p_opt_raw"]
    best = min(res, key=lambda o: abs(res[o] - ideal_p_opt))
    other = "reversed" if best == "qiskit" else "qiskit"
    return best, res, bool(abs(res[best] - ideal_p_opt) < abs(res[other] - ideal_p_opt) - 0.02)


def evaluate(w_path, r3_path, sim_path, order, shots, out_dir):
    R = runner()
    with open(os.path.join(PKG, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    pred_path = os.path.join(HERE, "predictions_ionq.json")
    pred = json.load(open(pred_path, encoding="utf-8"))
    md = open(os.path.join(HERE, "predictions_ionq.md"), encoding="utf-8").read()
    integ = dict(predictions_sha256=sha(pred_path), recorded_in_md=sha(pred_path) in md,
                 qasm_unchanged={n: sha(os.path.join(HERE, f"{n}.qasm")) == pred["circuits"][n]["qasm_sha256"] for n in (W, R3)})
    inst = meta["instances"][meta["circuits"][R3]["inst"]]
    ideal = meta["circuits"][R3]["ideal"]["p_opt"]
    order_info = dict(mode=order)
    parsed = {W: parse_counts(w_path, shots), R3: parse_counts(r3_path, shots)}
    c_r3, info_r3 = parsed[R3]
    hw = {o: R.metrics_from_counts(inst, reorder(c_r3, o)) for o in ("qiskit", "reversed")}
    hw_p = {o: hw[o]["p_opt_raw"] for o in hw}
    order_info.update(hw_r3_p_opt_by_order=hw_p, key_types={n: parsed[n][1]["key_type"] for n in parsed})
    if parsed[W][1]["key_type"] != info_r3["key_type"]:
        raise SystemExit(f"a két hardveres fájl kulcsformátuma eltér ({order_info['key_types']}); add meg kézzel: --order qiskit|reversed")
    if order == "auto":
        sim_ok = False
        if sim_path:
            sc, sinfo = parse_counts(sim_path, shots)
            s_order, res, clear = choose_order(R, inst, sc, ideal)
            order_info.update(sim_p_opt=res, ideal_p_opt=ideal, sim_clear=clear, sim_parse=sinfo)
            sim_ok = clear and sinfo["key_type"] == info_r3["key_type"]
            if not clear:
                print(f"figyelem: a szimulátoros fájlból a sorrend nem egyértelmű: {res} (ideális {ideal:.4f})")
            elif sinfo["key_type"] != info_r3["key_type"]:
                print(f"figyelem: a szimulátoros fájl kulcsa ({sinfo['key_type']}) más, mint a hardveresé ({info_r3['key_type']}); "
                      "a sorrendet a hardveres r = 3 adatából döntöm el")
        if sim_ok:
            order, source = s_order, "simulator"
        else:
            order, source = max(hw_p, key=hw_p.get), "hardware r3 (higher P(opt))"
        other = "reversed" if order == "qiskit" else "qiskit"
        se = math.sqrt(max(hw_p[order] * (1 - hw_p[order]), 1e-12) / hw[order]["shots"])
        order_info.update(chosen=order, source=source)
        # biztonsági ellenőrzés: a hardveres r = 3-on a választott sorrendnek kell a nagyobb P(opt)-ot adnia
        if hw_p[other] > hw_p[order] + 3 * se:
            raise SystemExit(f"ELLENTMONDÁS: a választott sorrend ({order}) a hardveres r = 3-on {hw_p[order]:.4f}, a másik {hw_p[other]:.4f} "
                             "P(opt)-ot ad; nézd meg kézzel a fájlokat")
        if source.startswith("hardware") and hw_p[order] - hw_p[other] < 3 * se:
            raise SystemExit(f"a bitsorrend a hardveres adatból sem dönthető el egyértelműen: {hw_p}; add meg kézzel: --order qiskit|reversed")
    rows = {}
    for name, path in ((W, w_path), (R3, r3_path)):
        c, info = parsed[name]
        c = reorder(c, order)
        m = R.metrics_from_counts(inst if name == R3 else meta["instances"][meta["circuits"][name]["inst"]], c)
        rows[name] = dict(file=os.path.basename(path), parse=info, metrics={k: m[k] for k in ("shots", "feasible_raw", "feasible_se", "p_opt_raw",
                                                                                           "p_opt_raw_se", "p_opt_post", "p_opt_post_se")},
                          reg_weights=m["reg_weights"], prediction=pred["circuits"][name])
    k = pred["test"]["kingston_valid"]
    se_k = pred["test"]["kingston_se"]
    v = rows[R3]["metrics"]["feasible_raw"]
    se_v = rows[R3]["metrics"]["feasible_se"]
    diff = v - k
    se = math.sqrt(se_v ** 2 + se_k ** 2)
    h1 = dict(ionq_valid=v, kingston_valid=k, diff=diff, se=se, z=diff / se if se else None, supported=bool(diff > 2 * se))
    out = dict(integrity=integ, order=order_info, circuits=rows, H1=h1)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "eval_ionq.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, default=lambda o: o.item() if hasattr(o, "item") else (o.tolist() if hasattr(o, "tolist") else str(o)))
    pc = lambda x, d=1: "–" if x is None else f"{100 * x:.{d}f}".replace(".", ",")
    L = ["# IonQ Forte-1 próba: kiértékelés", "",
         f"- **Jóslatfájl:** SHA-256 `{integ['predictions_sha256'][:16]}…`, a md-ben rögzítettel {'egyezik' if integ['recorded_in_md'] else 'NEM egyezik'}; "
         f"a QASM-fájlok {'változatlanok' if all(integ['qasm_unchanged'].values()) else 'MEGVÁLTOZTAK'}.",
         f"- **Bitsorrend:** {order}, forrás: {order_info.get('source', 'kézzel megadva')}; kulcsformátum: {order_info['key_types']}."
         + (f" A szimulátoron a két sorrend P(opt)-ja: {pc(order_info['sim_p_opt']['qiskit'], 2)}% / "
            f"{pc(order_info['sim_p_opt']['reversed'], 2)}%, ideális {pc(ideal, 2)}%." if "sim_p_opt" in order_info else "")
         + f" A hardveres r = 3-on: {pc(hw_p['qiskit'], 2)}% / {pc(hw_p['reversed'], 2)}%.", "",
         "| Áramkör | Minta | Érvényes: mért [SE] / jósolt | P(opt) nyers: mért [SE] / jósolt | P(opt) utószűrve | Ideális P(opt) |",
         "|---|---|---|---|---|---|"]
    for name, r in rows.items():
        m, p = r["metrics"], r["prediction"]
        L.append(f"| {name} | {m['shots']:.0f} | {pc(m['feasible_raw'])}% [{pc(m['feasible_se'])}] / {pc(p['valid'])}% | "
                 f"{pc(m['p_opt_raw'], 2)}% [{pc(m['p_opt_raw_se'], 2)}] / {pc(p['p_opt_raw_range'][0], 2)}–{pc(p['p_opt_raw_upper'], 2)}% | "
                 f"{pc(m['p_opt_post'], 2)}% | {pc(meta['circuits'][name]['ideal']['p_opt'], 2)}% |")
    L += ["", f"**H1 (az IonQ KM r = 3 érvényes aránya nagyobb, mint a kingstoni {pc(k)}%):** különbség {pc(diff)} pont, "
              f"együttes SE {pc(se)} pont (z = {h1['z']:.1f}) → **{'igazolva' if h1['supported'] else 'NEM igazolva'}**.".replace(".", ",", 0), ""]
    with open(os.path.join(out_dir, "eval_ionq.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print("\n".join(L))
    return out


def selftest():
    """Szintetikus eredményfájlok különféle formákban: zajos szimuláció a két QASM-fájlra, megfordított bitsorrenddel
    és IonQ-szerű egész kulcsú valószínűségekkel; a kiértékelésnek a helyes sorrendet kell választania."""
    import tempfile
    import numpy as np
    from qiskit import qasm2
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, depolarizing_error
    nm = NoiseModel()
    nm.add_all_qubit_quantum_error(depolarizing_error(0.004, 2), ["cx"])
    sim = AerSimulator(noise_model=nm, seed_simulator=11, max_parallel_threads=4)
    ideal = AerSimulator(seed_simulator=12, max_parallel_threads=4)
    qw = qasm2.loads(open(os.path.join(HERE, f"{W}.qasm"), encoding="utf-8").read())
    qr = qasm2.loads(open(os.path.join(HERE, f"{R3}.qasm"), encoding="utf-8").read())
    cw = sim.run(qw, shots=499).result().get_counts()
    cr = sim.run(qr, shots=499).result().get_counts()
    cs = ideal.run(qr, shots=4000).result().get_counts()
    tmp = tempfile.mkdtemp()
    # 1. a hardveres fájlok: megfordított bitsor-kulcs, darabszám, beágyazva
    rev = lambda c: {k[::-1]: v for k, v in c.items()}
    json.dump({"job": {"id": "x"}, "results": {"counts": rev(cw)}}, open(os.path.join(tmp, "w.json"), "w"))
    json.dump({"job": {"id": "y"}, "results": {"counts": rev(cr)}}, open(os.path.join(tmp, "r3.json"), "w"))
    # 2. a szimulátoros fájl: megfordított sorrendű, egész kulcsú valószínűségek
    tot = sum(cs.values())
    json.dump({"histogram": {str(int(k[::-1], 2)): v / tot for k, v in cs.items()}}, open(os.path.join(tmp, "sim.json"), "w"))
    out = evaluate(os.path.join(tmp, "w.json"), os.path.join(tmp, "r3.json"), os.path.join(tmp, "sim.json"), "auto", 499, tmp)
    assert out["order"]["chosen"] == "reversed" and out["order"]["source"].startswith("hardware"), out["order"]   # eltérő kulcsformátum
    R = runner()
    meta = json.load(open(os.path.join(PKG, "package_meta.json"), encoding="utf-8"))
    ref = R.metrics_from_counts(meta["instances"]["12q_1013"], cr)
    assert abs(out["circuits"][R3]["metrics"]["p_opt_raw"] - ref["p_opt_raw"]) < 1e-12
    assert abs(out["circuits"][R3]["metrics"]["feasible_raw"] - ref["feasible_raw"]) < 1e-12
    # 3. Qiskit-sorrendű bitsor-kulcsok közvetlenül: a sorrend 'qiskit'
    json.dump({"counts": cs}, open(os.path.join(tmp, "sim2.json"), "w"))
    json.dump({"counts": cw}, open(os.path.join(tmp, "w2.json"), "w"))
    json.dump({"counts": cr}, open(os.path.join(tmp, "r32.json"), "w"))
    out2 = evaluate(os.path.join(tmp, "w2.json"), os.path.join(tmp, "r32.json"), os.path.join(tmp, "sim2.json"), "auto", 499, tmp)
    assert out2["order"]["chosen"] == "qiskit" and out2["order"]["source"] == "simulator"
    assert abs(out2["circuits"][R3]["metrics"]["p_opt_raw"] - ref["p_opt_raw"]) < 1e-12
    # 4. ellentmondás: a szimulátor (azonos kulcsformátum) qiskit-sorrendet mond, a hardveres fájl viszont megfordított -> hiba
    try:
        evaluate(os.path.join(tmp, "w.json"), os.path.join(tmp, "r3.json"), os.path.join(tmp, "sim2.json"), "auto", 499, tmp)
        raise AssertionError("az ellentmondást nem jelezte")
    except SystemExit as e:
        assert "ELLENTMONDÁS" in str(e), e
    print("\nÖNTESZT RENDBEN: bitsorrend-felismerés (megfordított és Qiskit-sorrend), egész kulcsú valószínűségek, beágyazott darabszám-szótár;"
          f" a szintetikus zajos r = 3 érvényes aránya {100 * ref['feasible_raw']:.1f}%")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--w")
    ap.add_argument("--r3")
    ap.add_argument("--sim")
    ap.add_argument("--order", default="auto", choices=("auto", "qiskit", "reversed"))
    ap.add_argument("--shots", type=float, default=499)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.w and a.r3:
        evaluate(a.w, a.r3, a.sim, a.order, a.shots, os.path.join(HERE, "runs"))
    else:
        ap.print_help()
        sys.exit(1)
