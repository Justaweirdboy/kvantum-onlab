"""Könyvtár a CZ/idő költségvetés elemzéshez (helyi fordítás, semmilyen küldés). Lásd cz_ido.md."""
import math, itertools, warnings
import numpy as np
from common import *
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.circuit.library import RZZGate
from qiskit.quantum_info import Statevector
from qiskit.transpiler import Target, InstructionProperties
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
warnings.filterwarnings("ignore")

RING_EDGES = [(0, 1), (1, 2), (2, 0)]


def zz_terms(mdl):
    return [(a, b, float(c)) for (a, b), c in mdl["J_n"].items()]


def zz_order_default(terms, layer=0):
    return list(terms)


def zz_order_color(terms, layer=0):
    """Élszínezés: a K4 (csatornánként) 3 perfekt párosításra bomlik; a kapuk kör-sorrendben (párosítás = párhuzamos kapuk).
    Páratlan rétegben fordított sorrend."""
    rounds = [[(0, 1), (2, 3)], [(0, 2), (1, 3)], [(0, 3), (1, 2)]]
    d = {(a, b): (a, b, c) for a, b, c in terms}
    out = []
    for rd in rounds:
        for j in (0, 1):
            for (k, l) in rd:
                a, b = 3 * k + j, 3 * l + j
                out.append(d[(min(a, b), max(a, b))])
    if layer % 2 == 1:
        out = out[::-1]
    return out


def logical(mdl, x, mixer_edges=RING_EDGES, zz_order=zz_order_default, parts="WCM", measure=False):
    """Logikai áramkör. parts: W = W-állapot, C = költségréteg, M = keverő. mixer_edges: regiszteren belüli élek sorrendben."""
    p, m, n = mdl["p"], mdl["m"], mdl["n"]
    r = len(x) // 2
    qc = QuantumCircuit(n)
    if "W" in parts:
        for k in range(p):
            D.w_state(qc, [D.qidx(m, k, j) for j in range(m + 1)])
    terms = zz_terms(mdl)
    for l in range(r):
        if "C" in parts:
            g = float(x[l])
            for i, c in enumerate(mdl["hz_n"]):
                if abs(c) > 1e-12:
                    qc.rz(2 * g * c, i)
            for (a, b, c) in zz_order(terms, l):
                qc.rzz(2 * g * c, a, b)
        if "M" in parts:
            b_ = float(x[r + l])
            if isinstance(mixer_edges, str) and mixer_edges == "exact":     # a projekt cp_exact vonalas keverője (3 XXPlusYY + RZ)
                g_ = W3._line_circuit(W3.exact_line_params(b_))
                for k in range(p):
                    qc.compose(g_, [D.qidx(m, k, j) for j in range(m + 1)], inplace=True)
                continue
            for k in range(p):
                for (a, c) in mixer_edges:
                    qa, qb = D.qidx(m, k, a), D.qidx(m, k, c)
                    qc.rxx(-2 * b_, qa, qb)
                    qc.ryy(-2 * b_, qa, qb)
    if measure:
        qc.measure_all()
    return qc


def target_with_rzz(dur_ns=None):
    """12 qubites gyűrű célja + KÉZZEL hozzáadott frakcionális rzz (szög [0, pi/2]). A FakeKingston targetjében nincs rzz.
    Az rzz hibája ISMERETLEN (None); az időtartama is az, alapból None (0-nak számít az ütemezésben);
    dur_ns csak megadott FELTEVÉS (érzékenységi vizsgálathoz)."""
    tgt = Target(num_qubits=12, dt=TGT12.dt, qubit_properties=[TGT12.qubit_properties[i] for i in range(12)])
    for name in TGT12.operation_names:
        tgt.add_instruction(TGT12.operation_from_name(name), dict(TGT12[name]))
    props = {}
    for qargs in TGT12["cz"]:
        props[qargs] = InstructionProperties(duration=(dur_ns * 1e-9 if dur_ns is not None else None), error=None)
    tgt.add_instruction(RZZGate(Parameter("theta")), props, angle_bounds=[(0.0, math.pi / 2)])
    return tgt


def transpile(qc, layout, seed, tgt=TGT12, level=3, approx=None):
    kw = {}
    if approx is not None:
        kw["approximation_degree"] = approx
    pm = generate_preset_pass_manager(optimization_level=level, target=tgt, initial_layout=list(layout) if layout is not None else None,
                                      seed_transpiler=seed, **kw)
    return pm.run(qc)


def n2q(t):
    ops = t.count_ops()
    return int(ops.get("cz", 0) + ops.get("rzz", 0))


def best_of(qc, layout, seeds=SEEDS, tgt=TGT12, level=3, approx=None):
    """A legjobb fordítómag: legkevesebb 2q kapu (cz+rzz), döntetlennél kisebb mélység. Visszaad (t, seed, 2q-számok)."""
    best, czs = None, []
    for s in seeds:
        t = transpile(qc, layout, s, tgt, level, approx)
        czs.append(n2q(t))
        k = (czs[-1], t.depth())
        if best is None or k < best[0]:
            best = (k, t, s)
    return best[1], best[2], czs


def timing(t12, ring=RING, rzz_ns=None, tgt=None):
    """Idő-kiértékelés ALAP ütemezéssel a 12 qubites cél kapuidőivel (FakeKingston: cz 68 ns, sx/x 32 ns, rz 0, mérés 2,28 us).
    Az rzz időtartama ISMERETLEN: csak feltevésként adható meg (rzz_ns). Visszaad: total_us és qubitenként (gyűrű-pozíció szerint)
    cz/1q/mérés/üres (az első kapu előtt = lead, utána = inner)."""
    from qiskit.transpiler import PassManager
    from qiskit.transpiler.passes import ALAPScheduleAnalysis, PadDelay
    if tgt is None:
        tgt = target_with_rzz(rzz_ns) if t12.count_ops().get("rzz", 0) else TGT12
    s = PassManager([ALAPScheduleAnalysis(target=tgt), PadDelay(target=tgt)]).run(t12)
    per = {}
    for ci in s.data:
        nm = ci.operation.name
        if nm == "barrier":
            continue
        qs = tuple(s.find_bit(qb).index for qb in ci.qubits)
        if nm == "delay":
            d = ci.operation.duration
        else:
            pr = tgt[nm].get(qs) if nm in tgt.operation_names else None
            d = int(round(pr.duration / DT)) if pr is not None and pr.duration else 0
        for q in qs:
            e = per.setdefault(q, dict(cz=0, q1=0, meas=0, lead=0, inner=0, started=False))
            if nm == "delay":
                if e["started"]:
                    e["inner"] += d
                else:
                    e["lead"] += d
            elif nm in ("cz", "rzz"):
                e["cz"] += d; e["started"] = True
            elif nm == "measure":
                e["meas"] += d; e["started"] = True
            else:
                e["q1"] += d
                if nm in ("sx", "x"):
                    e["started"] = True
    tot = max(e["cz"] + e["q1"] + e["meas"] + e["lead"] + e["inner"] for e in per.values())
    us = lambda v: v * DT * 1e6
    res = dict(total_us=us(tot), qubits={})
    for i in range(12):
        e = per.get(i)
        if e is None:
            continue
        res["qubits"][i] = dict(phys=ring[i], cz_us=us(e["cz"]), q1_us=us(e["q1"]), meas_us=us(e["meas"]),
                                idle_lead_us=us(e["lead"]), idle_inner_us=us(e["inner"]), idle_us=us(e["lead"] + e["inner"]))
    return res


def idle_summary(tm):
    """Összegzés: átlag/max üresjárat (teljes és belső = az első kapu utáni), melyik qubit (fizikai)."""
    qs = tm["qubits"]
    inner = {q: v["idle_inner_us"] for q, v in qs.items()}
    tot = {q: v["idle_us"] for q, v in qs.items()}
    qi = max(inner, key=inner.get)
    qt = max(tot, key=tot.get)
    return dict(total_us=tm["total_us"], idle_inner_mean_us=float(np.mean(list(inner.values()))), idle_inner_max_us=inner[qi],
                idle_inner_max_qubit=qs[qi]["phys"], idle_total_mean_us=float(np.mean(list(tot.values()))),
                idle_total_max_us=tot[qt], idle_total_max_qubit=qs[qt]["phys"],
                per_qubit_inner_us={int(qs[q]["phys"]): round(inner[q], 3) for q in qs},
                per_qubit_total_us={int(qs[q]["phys"]): round(tot[q], 3) for q in qs})


def summarize(t12, rzz_ns=None, tgt=None):
    ops = t12.count_ops()
    tm = timing(t12, rzz_ns=rzz_ns, tgt=tgt)
    d = idle_summary(tm)
    d.update(cz=int(ops.get("cz", 0)), rzz=int(ops.get("rzz", 0)), sx=int(ops.get("sx", 0) + ops.get("x", 0)), rz=int(ops.get("rz", 0)),
             depth=int(t12.depth()), depth_2q=int(t12.depth(lambda ci: ci.operation.num_qubits == 2)))
    return d


# ---------------------------------------------------------------- szektor-ellenőrzés
def sector_states(p=4, m=2):
    s = m + 1
    return [sum(1 << (k * s + A[k]) for k in range(p)) for A in itertools.product(range(s), repeat=p)]


def _perm_out(t):
    lay = t.layout
    return list(lay.initial_index_layout(filter_ancillas=True)), list(lay.final_index_layout(filter_ancillas=True))


def run_on_inputs(circ, basis_ints, n=12):
    return np.array([np.asarray(Statevector.from_int(b, 2 ** n).evolve(circ).data) for b in basis_ints])


def remap_state(vec, perm_from, n=12):
    """vec fizikai indexelésű; perm_from[k] = a k. logikai qubit fizikai helye -> logikai indexelésű vektor."""
    t = vec.reshape((2,) * n)
    order = [None] * n
    for k in range(n):
        order[n - 1 - k] = n - 1 - perm_from[k]
    return np.transpose(t, order).reshape(-1)


def sector_unitary_logical(qc_logical, basis_ints, n=12):
    return run_on_inputs(qc_logical, basis_ints, n)


def sector_unitary_transpiled(t, basis_ints, n=12):
    """Az átfordított áramkör szektorbeli hatása a logikai indexelésben (kezdeti és végső elrendezéssel)."""
    init, final = _perm_out(t)
    outs = []
    for b in basis_ints:
        pb = 0
        for k in range(n):
            if (b >> k) & 1:
                pb |= 1 << init[k]
        sv = Statevector.from_int(pb, 2 ** n).evolve(t)
        outs.append(remap_state(np.asarray(sv.data), final, n))
    return np.array(outs)


def compare_sector(Ua, Ub):
    """Max |elem|-különbség globális fázis után (a szektorbemenetekre kapott kimeneti vektorok, a teljes 4096-os térben)."""
    ov = np.vdot(Ua.ravel(), Ub.ravel())
    ph = ov / abs(ov) if abs(ov) > 0 else 1.0
    return float(np.max(np.abs(Ua - Ub / ph)))
