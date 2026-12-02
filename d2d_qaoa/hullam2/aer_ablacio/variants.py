"""Áramkör-átalakítások: twirl (Pauli összevonva / explicit, csak-Z), DD (XpXm, XY4, eltolt XY4), várakozás-helyek, mértéktrükk.
Mind a core.py műveletlistáján (rz/sx/x/cz/delay, helyi qubit = gyűrűpozíció) vagy az ütemezett listán dolgozik."""
import math

import numpy as np

import core as C
from core import N

PI = math.pi
# Pauli = (x, z) bitek; fázis nem számít
P_NAMES = {(0, 0): "I", (1, 0): "X", (0, 1): "Z", (1, 1): "Y"}
# időrendi ISA-szekvencia (explicit megvalósítás): X = x; Z = rz(pi); Y = rz(pi) majd x  (Y ~ X Z)
P_SEQ = {"I": [], "X": [("x",)], "Z": [("rz", PI)], "Y": [("rz", PI), ("x",)]}


def _mat(op):
    if op[0] == "rz":
        return C.rz_m(op[1])
    if op[0] == "sx":
        return C.rx_m(PI / 2)
    if op[0] == "x":
        return C.rx_m(PI)
    raise ValueError(op)


def synth(ops_q):
    """Egy qubit 1 qubites műveleteinek (időrendben, rz/sx/x) szorzata -> ZSXX Euler-felbontás (rz, sx, x)."""
    from qiskit.synthesis import OneQubitEulerDecomposer
    U = np.eye(2, dtype=complex)
    for op in ops_q:
        U = _mat(op) @ U
    qc = OneQubitEulerDecomposer("ZSXX")(U)
    out = []
    for ci in qc.data:
        nm = ci.operation.name
        if nm == "rz":
            out.append(("rz", float(ci.operation.params[0])))
        elif nm in ("sx", "x"):
            out.append((nm,))
        else:
            raise ValueError(nm)
    return out


def twirl(ops, mode, rng):
    """CZ-k körüli randomizáció. mode:
      'pauli'      : véletlen Pauli a CZ előtt, a kompenzáló Pauli utána; a szomszédos 1q-szegmensekbe összevonva (ZSXX-szintézis),
                     ahogy a Runtime-féle twirl után az 1q kapuk összevonódnak (a fizikai sx-szám nem változik, az x-szám kicsit nő);
      'pauli_x'    : ugyanaz, de a Paulik EXPLICIT külön kapuk (x impulzus, rz) összevonás nélkül;
      'pauli_mix<f>': minden Pauli-beszúrás f valószínűséggel explicit (külön impulzus), egyébként összevonva (f 0..100 százalékban, pl. 'pauli_mix30');
      'z'          : csak Z (rz(pi)), virtuális, nincs új fizikai impulzus.
    Visszaad: új műveletlista (qubit-indexes, mint az extract)."""
    f_expl = None
    if mode.startswith("pauli_mix"):
        f_expl = float(mode[len("pauli_mix"):]) / 100.0
    elif mode == "pauli_x":
        f_expl = 1.0
    out = []
    seg = [[] for _ in range(N)]        # összevonásra váró szegmens
    segtw = [False] * N

    def emit(q, o):
        out.append((o[0], q, o[1] if len(o) > 1 else None))

    def flush(q):
        ops_q = seg[q]
        if not ops_q:
            return
        if segtw[q]:
            for o in synth(ops_q):
                emit(q, o)
        else:
            for o in ops_q:
                emit(q, o)
        seg[q] = []
        segtw[q] = False

    def explicit(q):
        return mode == "z" or (f_expl is not None and rng.random() < f_expl)

    for o in ops:
        nm = o[0]
        if nm in ("rz", "sx", "x"):
            seg[o[1]].append((nm, o[2]) if nm == "rz" else (nm,))
        elif nm == "delay":
            flush(o[1])
            out.append(o)
        elif nm == "cz":
            a, b = o[1]
            if mode == "z":
                pa, pb = (0, int(rng.integers(2))), (0, int(rng.integers(2)))
                qa, qb = pa, pb
            else:
                pa, pb = tuple(int(v) for v in rng.integers(2, size=2)), tuple(int(v) for v in rng.integers(2, size=2))
                qa, qb = (pa[0], pa[1] ^ pb[0]), (pb[0], pb[1] ^ pa[0])
            for q, p in ((a, pa), (b, pb)):
                seq = P_SEQ[P_NAMES[p]]
                if explicit(q):
                    flush(q)
                    for oo in seq:
                        emit(q, oo)
                else:
                    for oo in seq:
                        seg[q].append(oo)
                    if seq:
                        segtw[q] = True
                    flush(q)
            out.append(o)
            for q, p in ((a, qa), (b, qb)):
                seq = P_SEQ[P_NAMES[p]]
                if explicit(q):
                    for oo in seq:
                        emit(q, oo)
                else:
                    for oo in seq:
                        seg[q].append(oo)
                    if seq:
                        segtw[q] = True
        else:
            raise ValueError(nm)
    for q in range(N):
        flush(q)
    return out


def gauge(ops, rng, boundaries):
    """Mértéktrükk: a megadott ops-indexeknél (rétegek határa) regiszterenként közös véletlen Rz(phi) mind a 3 qubitre.
    Csak akkor érvényes, ha a határ a logikai rétegek között van (a regiszter qubitjei ott a helyi qubitekhez vannak rendelve).
    boundaries: [(index az ops-ban, [[q,q,q] x4 regiszter helyi qubitjei])]."""
    ins = {}
    for idx, regs in boundaries:
        for reg in regs:
            phi = float(rng.uniform(0, 2 * PI))
            for q in reg:
                ins.setdefault(idx, []).append(("rz", q, phi))
    out = []
    for i, o in enumerate(ops):
        out.extend(ins.get(i, []))
        out.append(o)
    out.extend(ins.get(len(ops), []))
    return out


# ----------------------------------------------------------------------------------------------
# DD az ütemezett listán
# ----------------------------------------------------------------------------------------------
def ring_colors():
    return [i % 2 for i in range(N)]       # a helyi index a gyűrűpozíció: a 12-es gyűrű 2-színezése


def add_dd(sch: C.Sched, cal: C.Cal, kind, min_factor=2.0):
    """DD-impulzusok az üresjárati résekbe (az első művelet után; a mérés előtti rés is). kind: 'XpXm', 'XY4', 'XY4s' (eltolt).
    A rés legalább min_factor * (impulzusok össz. ideje) kell legyen. Az impulzusok a résben középre szimmetrikusan, egyenlő
    közökkel (Qiskit PadDD-szerű); 'XY4s': a páratlan gyűrűpozíciójú qubiteken fél-közzel eltolva, hogy a szomszédok impulzusai ne essenek egybe.
    XpXm: X, majd X negatív amplitúdóval (rz(pi) x rz(-pi)); Y = rz(pi/2) X rz(-pi/2)."""
    gaps = C._gap_lists(sch, cal)
    seqs = {"XpXm": ["X", "Xm"], "XY4": ["X", "Y", "X", "Y"], "XY4s": ["X", "Y", "X", "Y"]}[kind]
    cols = ring_colors()
    items = list(sch.items)
    cnt = 1_000_000
    n_added = 0
    for q in range(N):
        d = cal.x_len[q]
        n = len(seqs)
        for (s, e) in gaps[q]:
            L = e - s
            if L < min_factor * n * d:
                continue
            slack = L - n * d
            if kind == "XY4s" and cols[q] == 1:
                fr = [k / n for k in range(n)]            # első impulzus a rés elején, a végén fél köz üres
                starts = [s + slack * f + k * d for k, f in enumerate(fr)]
            else:
                fr = [(2 * k + 1) / (2 * n) for k in range(n)]
                starts = [s + slack * f + k * d for k, f in enumerate(fr)]
            for p, t in zip(seqs, starts):
                if p == "X":
                    items.append((t, d, "x", (q,), None, cnt)); cnt += 1
                elif p == "Xm":
                    items.append((t, 0.0, "rz", (q,), -PI, cnt)); cnt += 1
                    items.append((t, d, "x", (q,), None, cnt)); cnt += 1
                    items.append((t + d, 0.0, "rz", (q,), PI, cnt)); cnt += 1
                else:   # Y
                    items.append((t, 0.0, "rz", (q,), -PI / 2, cnt)); cnt += 1
                    items.append((t, d, "x", (q,), None, cnt)); cnt += 1
                    items.append((t + d, 0.0, "rz", (q,), PI / 2, cnt)); cnt += 1
                n_added += 1
    s2 = C.Sched(items=items, t_end=sch.t_end, t_first=sch.t_first, n_cz=sch.n_cz, n_1q=sch.n_1q + n_added)
    s2.n_dd = n_added
    return s2
