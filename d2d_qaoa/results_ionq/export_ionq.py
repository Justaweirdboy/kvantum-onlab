"""IonQ Forte-1 próba (Open Quantum portál): a két áramkör OpenQASM 2-ben + előre rögzített jóslat. Csak helyi munka,
nem lép be sehová és nem küld be semmit.

Áramkörök (12 qubit, az 1013-as példány, ugyanazok a logikai áramkörök és szögek, mint az ibm_kingstonon):
  w_only_r0_seed1013   csak a W-előkészítés (kontroll)
  cp_seq_r3_seed1013   KM QAOA, r = 3, rögzített lineáris rámpa
Fordítás: all-to-all összeköttetés, {rz, rx, x, cx} kapukészlet (mind az eredeti qelib1.inc része) (minden QASM-feldolgozó ismeri), optimization_level=3,
több fordítómagból a legkevesebb CX-es. A QASM-fájlt visszaolvassuk és ideálisan szimuláljuk: az érvényes aránynak
1-nek, a P(opt)-nak a csomagban rögzített ideális értéknek kell lennie.

Jóslat (egyszerű modell, a hw_alternativak.md 2. része): érvényes ≈ (1 − e_spam)^12 · (1 − e_2q)^N_CX, az IonQ saját
Forte-számaival (e_2q = 0,4%, e_spam = 0,5%). A nyers P(opt) felső becslése: érvényes × ideális P(opt); az ibm_kingstonon a
mért érték ennek 0,7–0,8-szerese volt, ez az alsó érték. Fő próba: az r = 3 érvényes aránya nagyobb-e, mint ugyanennek a
példánynak a kingstoni, twirling nélküli értéke (3. futás), legalább 2 mintavételi szórással.

    python results_ionq/export_ionq.py      # QASM-fájlok + circuits_ionq.json + predictions_ionq.json/.md (hash-sel)
"""
import hashlib
import importlib.util
import json
import math
import os
import glob
import time

os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np  # noqa: E402
from qiskit import qasm2, qpy, transpile  # noqa: E402
from qiskit.transpiler import CouplingMap  # noqa: E402
from qiskit.quantum_info import Statevector  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PKG = os.path.join(ROOT, "results_hw2", "hw")
RUN3 = os.path.join(ROOT, "results_hw3", "hw", "runs", "submit_20261119_163012")
NAMES = ["w_only_r0_seed1013", "cp_seq_r3_seed1013"]
SHOTS = 499                 # 500 alatt: az IonQ alapértelmezett „debiasing” hibacsökkentése nem kapcsol be
E2Q, ESPAM = 0.004, 0.005   # IonQ Forte, gyártói adat (ionq.com/quantum-systems/forte, megnézve 2026-11-20)
IBM_FACTOR = (0.7, 0.8)     # mért nyers P(opt) / (érvényes × ideális) a kingstonon


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def runner():
    spec = importlib.util.spec_from_file_location("run_ibm_hw2", os.path.join(PKG, "run_ibm_hw2.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def exact_counts(qc, total=10 ** 7):
    """Ideális mérési eloszlás Qiskit-bitsorrendű kulcsokkal (a jobb szélső karakter a 0. klasszikus bit)."""
    body = qc.remove_final_measurements(inplace=False)
    probs = Statevector(body).probabilities_dict()
    # a mérések q[i] -> c[i] (ellenőrizve lent), így a qubit-sorrend = klasszikus bit sorrend
    return {k: v * total for k, v in probs.items() if v > 1e-15}


def main():
    R = runner()
    with open(os.path.join(PKG, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    full = CouplingMap.from_full(12)
    with open(glob.glob(os.path.join(RUN3, "result_J4_notwirl12__*.json"))[0], encoding="utf-8") as f:
        run3 = {c["name"]: c for c in json.load(f)["circuits"]}
    out = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), shots=SHOTS, backend="ionq:forte-1 (Open Quantum)",
               compile=dict(coupling="all-to-all (12)", basis=["rz", "rx", "x", "cx"], optimization_level=3, seeds=list(range(8))),
               circuits={})
    for name in NAMES:
        c = meta["circuits"][name]
        inst = meta["instances"][c["inst"]]
        with open(os.path.join(PKG, "qpy", c["logical_file"]), "rb") as f:
            qc = qpy.load(f)[0]
        best = None
        for s in range(8):
            t = transpile(qc, coupling_map=full, basis_gates=["rz", "rx", "x", "cx"], optimization_level=3,
                          initial_layout=list(range(12)), seed_transpiler=s)
            if best is None or t.count_ops().get("cx", 0) < best.count_ops().get("cx", 0):
                best = t
        # mérések: q[i] -> c[i]
        meas = [(best.find_bit(i.qubits[0]).index, best.find_bit(i.clbits[0]).index) for i in best.data if i.operation.name == "measure"]
        assert sorted(meas) == [(i, i) for i in range(12)], meas
        path = os.path.join(HERE, f"{name}.qasm")
        txt = qasm2.dumps(best)
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(txt + "\n")
        back = qasm2.loads(open(path, encoding="utf-8").read())
        m = R.metrics_from_counts(inst if c["kind"] == "qaoa" else None, exact_counts(back))
        assert abs(m["feasible_raw"] - 1.0) < 1e-9, m["feasible_raw"]
        assert abs(m["p_opt_raw"] - c["ideal"]["p_opt"]) < 1e-6, (m["p_opt_raw"], c["ideal"]["p_opt"])
        ncx = int(best.count_ops().get("cx", 0))
        n1q = int(sum(v for k, v in best.count_ops().items() if k in ("rz", "rx", "x")))
        valid = (1 - ESPAM) ** 12 * (1 - E2Q) ** ncx
        k3 = run3[name]["metrics"]
        out["circuits"][name] = dict(
            qasm_file=os.path.basename(path), qasm_sha256=sha(path), cx=ncx, one_qubit=n1q, depth=int(best.depth()),
            ideal_p_opt=c["ideal"]["p_opt"], inst=c["inst"],
            verified=dict(ideal_valid=m["feasible_raw"], ideal_p_opt=m["p_opt_raw"]),
            kingston_run3_notwirl=dict(valid=k3["feasible_raw"], p_opt_raw=k3.get("p_opt_raw"), p_opt_post=k3.get("p_opt_post"),
                                       cz=run3[name]["cz"], shots=k3["shots"]),
            prediction=dict(valid=valid, valid_sampling_se=math.sqrt(valid * (1 - valid) / SHOTS),
                            p_opt_raw_upper=valid * c["ideal"]["p_opt"],
                            p_opt_raw_range=[valid * c["ideal"]["p_opt"] * IBM_FACTOR[0], valid * c["ideal"]["p_opt"] * IBM_FACTOR[1]]))
        print(f"{name}: CX {ncx}, 1q {n1q}, mélység {best.depth()}, ideális ellenőrzés OK; jósolt érvényes {100 * valid:.1f}%")
    cj = os.path.join(HERE, "circuits_ionq.json")
    with open(cj, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    write_prediction(out)


def write_prediction(out):
    r3 = out["circuits"]["cp_seq_r3_seed1013"]
    w = out["circuits"]["w_only_r0_seed1013"]
    k = r3["kingston_run3_notwirl"]["valid"]
    se_k = math.sqrt(k * (1 - k) / r3["kingston_run3_notwirl"]["shots"])
    pred = dict(created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), created_local=time.strftime("%Y-%m-%d %H:%M:%S %z"),
                written_before_run=True, model="valid = (1-e_spam)^12 (1-e_2q)^N_CX, e_2q=0.004, e_spam=0.005 (IonQ Forte vendor numbers)",
                shots=SHOTS, circuits={n: dict(cx=v["cx"], qasm_sha256=v["qasm_sha256"], **v["prediction"]) for n, v in out["circuits"].items()},
                test=dict(H1="valid(cp_seq_r3, IonQ) - valid(cp_seq_r3, kingston run 3) > 2 * combined sampling SE",
                          kingston_valid=k, kingston_se=se_k),
                export_script_sha256=sha(os.path.abspath(__file__)), circuits_json_sha256=sha(os.path.join(HERE, "circuits_ionq.json")))
    pj = os.path.join(HERE, "predictions_ionq.json")
    with open(pj, "w", encoding="utf-8") as f:
        json.dump(pred, f, indent=1)
    h = sha(pj)
    pc = lambda x, d=1: f"{100 * x:.{d}f}".replace(".", ",")
    L = ["# Jóslat az IonQ Forte-1 próbára (Open Quantum)", "",
         f"- **Készült:** {pred['created_local']}, a futás **előtt**.",
         f"- **`predictions_ionq.json` SHA-256:** `{h}`",
         f"- **`export_ionq.py` SHA-256:** `{pred['export_script_sha256']}`",
         f"- **Mintaszám:** {SHOTS} áramkörönként. 500 alatt az IonQ alapértelmezett hibacsökkentése (debiasing) nem kapcsol be, "
         "így a szám a kingstoni nyers értékekkel összevethető.", "",
         "## A jóslat", "",
         "Egyszerű modell: érvényes ≈ (1 − 0,005)^12 · (1 − 0,004)^N_CX. Az IonQ Forte gyártói számaival számolok "
         "(kétqubites hiba 0,4%, SPAM 0,5%), N_CX az all-to-all fordítás CX-száma. A nyers P(opt)-ra felső becslés: érvényes × ideális; "
         "az alsó érték ennek 0,7-szerese (a kingstonon ennyi volt a mért és a becsült arány).", "",
         "| Áramkör | CX (all-to-all) | Jósolt érvényes [± mintavételi SE] | Jósolt nyers P(opt) | Ideális P(opt) | Kingston, 3. futás: CZ / érvényes / nyers P(opt) |",
         "|---|---|---|---|---|---|"]
    for n, v in out["circuits"].items():
        p, kk = v["prediction"], v["kingston_run3_notwirl"]
        L.append(f"| {n} | {v['cx']} | {pc(p['valid'])}% [± {pc(p['valid_sampling_se'])}] | "
                 f"{pc(p['p_opt_raw_range'][0], 2)}–{pc(p['p_opt_raw_upper'], 2)}% | {pc(v['ideal_p_opt'], 2)}% | "
                 f"{kk['cz']} / {pc(kk['valid'])}% / {pc(kk['p_opt_raw'] or 0, 2)}% |")
    L += ["", "## A próba", "",
          f"- **H1 (a fő kérdés):** az IonQ-n a KM r = 3 érvényes aránya nagyobb, mint ugyanennek a példánynak a kingstoni értéke "
          f"({pc(k)}%, twirling nélkül), legalább 2 együttes mintavételi szórással. Ha igen, a SWAP nélküli, ioncsapdás gép ennél az "
          "áramkörnél jobb.",
          f"- **A modell pontjóslata:** r = 3-ra {pc(r3['prediction']['valid'])}%, csak W-re {pc(w['prediction']['valid'])}%. "
          "Az eltérést kiírom, de ítéletet nem mondok rá: a modell egyszerű, a kingstonon 4 ponton belül volt.",
          "- **A 6,25%-os alapvonal:** 499 mintánál a nyers P(opt) mintavételi hibája kb. 1,1 pont, ebből az átlépés csak akkor "
          "dönthető el, ha a mért érték kb. 8,5% fölött vagy 4% alatt van.",
          "- **Bitsorrend:** az Open Quantum eredményformátuma gépenként eltér. A sorrendet az ingyenes szimulátoron (ibm:qiskit) "
          "futtatott ugyanilyen fájlból döntöm el (`eval_ionq.py --sim`), ott az ideális P(opt) ismert.", ""]
    with open(os.path.join(HERE, "predictions_ionq.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print("predictions_ionq.json sha256:", h)


if __name__ == "__main__":
    main()
