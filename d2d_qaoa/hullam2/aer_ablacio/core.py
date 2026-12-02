"""12 qubites, ütemezett sűrűségmátrixos Aer-modell a KM QAOA ISA-áramkörökhöz (csak helyi szimuláció).

Semmilyen hálózati/Runtime hívás, hitelesítő adat nincs. A projektfájlokat csak olvassa.
Kimenet csak a hullam2/aer_ablacio mappába megy.

Felépítés
  load_run(n)         csomag + submission + mért eredmények + ISA-áramkörök (isa_circuits.qpy) egy futásból
  extract(isa, ...)   ISA-áramkör -> egyszerű műveletlista (rz/sx/x/cz/delay), 12 helyi qubit (helyi index = klasszikus bit)
  schedule(...)       ALAP ütemezés a kalibráció kapuidőivel
  compile_noisy(...)  ütemezett lista -> Aer-áramkör, explicit (összevont) szuperoperátorokkal
  simulate(...)       sűrűségmátrix -> 4096 elemű valószínűségvektor; readout utólag (mátrix), metrikák

Csatornák (Params.chan): T1, T2, ZZ, CZ, G1, SX, RO  (+ X11: kísérleti, külön jelölt extra csatorna)
"""
import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "4"

import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
from dataclasses import dataclass, field  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = {3: ("results_hw2", "submit_20261119_161757"), 4: ("results_hw3", "submit_20261119_163012"),
        5: ("results_hw4", "submit_20261120_140428"), 6: ("results_hw5", "submit_20261124_150528"),
        7: ("results_hw6", "submit_20261125_180758")}
N = 12
DT = 4e-9
ALL_CHANS = ("T1", "T2", "ZZ", "CZ", "G1", "SX", "RO")


def set_low_priority():
    try:
        if os.name == "nt":
            import ctypes
            k = ctypes.windll.kernel32
            k.GetCurrentProcess.restype = ctypes.c_void_p
            k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
            k.SetPriorityClass.restype = ctypes.c_int
            return bool(k.SetPriorityClass(k.GetCurrentProcess(), 0x00004000))
        os.nice(10)
        return True
    except Exception:
        return False


# ----------------------------------------------------------------------------------------------
# Adatbetöltés
# ----------------------------------------------------------------------------------------------
def _json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


_RUN_CACHE = {}


def load_run(n):
    """A 3..7. futás (results_hw2..hw6): meta, submission, mért eredmények karonként, ISA-áramkörök nevenként."""
    if n in _RUN_CACHE:
        return _RUN_CACHE[n]
    from qiskit import qpy
    pkg, run = RUNS[n]
    rdir = os.path.join(ROOT, pkg, "hw", "runs", run)
    meta = _json(os.path.join(ROOT, pkg, "hw", "package_meta.json"))
    sub = _json(os.path.join(rdir, "submission.json"))
    with open(os.path.join(rdir, sub["isa_file"]), "rb") as f:
        circs = qpy.load(f)
    isa = dict(zip(sub["isa_names"], circs))
    assert len(circs) == len(sub["isa_names"])
    results = {}
    for fn in sorted(os.listdir(rdir)):
        if fn.startswith("result_") and fn.endswith(".json"):
            r = _json(os.path.join(rdir, fn))
            results[r["arm"]] = r
    out = dict(n=n, pkg=pkg, rdir=rdir, meta=meta, sub=sub, isa=isa, results=results)
    _RUN_CACHE[n] = out
    return out


def measured(run, arm, name):
    """A mért counts egy áramkörre."""
    for c in run["results"][arm]["circuits"]:
        if c["name"] == name:
            return c
    raise KeyError(name)


class Cal:
    """Kalibráció (calibration_at_job_time) + a futás mért SPAM-ja (spam_rates), a 12 helyi qubitre."""

    def __init__(self, cal, spam, phys):
        self.phys = list(phys)
        loc = {p: i for i, p in enumerate(self.phys)}
        self.t1 = np.zeros(N)
        self.t2 = np.zeros(N)
        self.sx_err = np.zeros(N)
        self.x_err = np.zeros(N)
        self.sx_len = np.zeros(N)
        self.x_len = np.zeros(N)
        self.ro_cal = np.zeros((N, 2))
        for p, i in loc.items():
            P = {e["name"]: e["value"] for e in cal["qubits"][p]}
            self.t1[i] = P["T1"] * 1e-6
            self.t2[i] = min(P["T2"], 2 * P["T1"]) * 1e-6
            self.ro_cal[i] = (P.get("prob_meas1_prep0", 0.0), P.get("prob_meas0_prep1", 0.0))
        self.cz_err, self.cz_len = {}, {}
        for g in cal["gates"]:
            qs = tuple(g["qubits"])
            Pm = {e["name"]: e["value"] for e in g["parameters"]}
            if g["gate"] == "cz" and all(q in loc for q in qs):
                self.cz_err[(loc[qs[0]], loc[qs[1]])] = Pm.get("gate_error", 0.0)
                self.cz_len[(loc[qs[0]], loc[qs[1]])] = Pm.get("gate_length", 68.0) * 1e-9
            elif g["gate"] in ("sx", "x") and qs[0] in loc:
                i = loc[qs[0]]
                if g["gate"] == "sx":
                    self.sx_err[i], self.sx_len[i] = Pm.get("gate_error", 0.0), Pm.get("gate_length", 32.0) * 1e-9
                else:
                    self.x_err[i], self.x_len[i] = Pm.get("gate_error", 0.0), Pm.get("gate_length", 32.0) * 1e-9
        self.edges = sorted({tuple(sorted(e)) for e in self.cz_err})
        # mért SPAM (fizikai qubitkulcsok) vagy a kalibrációs readout
        self.ro = np.zeros((N, 2))
        for p, i in loc.items():
            if spam and str(p) in spam:
                self.ro[i] = (spam[str(p)]["p01"], spam[str(p)]["p10"])
            else:
                self.ro[i] = self.ro_cal[i]
        self.t_meas = 2.18e-6

    def cz_e(self, a, b):
        return self.cz_err.get((a, b), self.cz_err.get((b, a)))

    def cz_l(self, a, b):
        return self.cz_len.get((a, b), self.cz_len.get((b, a)))


def make_cal(run, arm=None):
    arm = arm or next(iter(run["results"]))
    r = run["results"][arm]
    phys = run["sub"]["regions"]["ring12"]["pinned_qubits"]   # gyűrűsorrend: a helyi index = gyűrűpozíció
    return Cal(r["calibration_at_job_time"], r.get("spam_rates"), phys)


# ----------------------------------------------------------------------------------------------
# ISA -> műveletlista
# ----------------------------------------------------------------------------------------------
def extract(isa, phys):
    """ISA-áramkör (156 qubit, fizikai indexek) -> ([(név, qubit(ek), param)], perm). A helyi index a gyűrűpozíció (phys[i]).
    perm[j] = az a helyi qubit, amelyet a j. klasszikus bitbe mérnek. A delay param = másodperc. A mérés nem kerül a listába."""
    loc = {p: i for i, p in enumerate(phys)}
    ops = []
    perm = [None] * N
    for ci in isa.data:
        if ci.operation.name == "measure":
            perm[isa.find_bit(ci.clbits[0]).index] = loc[isa.find_bit(ci.qubits[0]).index]
    assert all(p is not None for p in perm) and len(set(perm)) == N, perm
    for ci in isa.data:
        nm = ci.operation.name
        qs = tuple(isa.find_bit(q).index for q in ci.qubits)
        if nm == "barrier" or nm == "measure":
            continue
        if nm == "rz":
            ops.append(("rz", loc[qs[0]], float(ci.operation.params[0])))
        elif nm in ("sx", "x"):
            ops.append((nm, loc[qs[0]], None))
        elif nm == "cz":
            ops.append(("cz", (loc[qs[0]], loc[qs[1]]), None))
        elif nm == "delay":
            d = ci.operation.duration
            unit = ci.operation.unit
            sec = d * DT if unit == "dt" else (d if unit == "s" else None)
            if sec is None:
                raise ValueError(unit)
            if qs[0] in loc:
                ops.append(("delay", loc[qs[0]], float(sec)))
        else:
            raise ValueError("ismeretlen ISA-művelet: " + nm)
    return ops, perm


def count_ops(ops):
    c = {}
    for o in ops:
        c[o[0]] = c.get(o[0], 0) + 1
    return c


# ----------------------------------------------------------------------------------------------
# Ütemezés (ALAP)
# ----------------------------------------------------------------------------------------------
def op_dur(o, cal):
    nm = o[0]
    if nm == "rz":
        return 0.0
    if nm == "sx":
        return cal.sx_len[o[1]]
    if nm == "x":
        return cal.x_len[o[1]]
    if nm == "cz":
        return cal.cz_l(*o[1])
    if nm == "delay":
        return o[2]
    raise ValueError(nm)


def _qs(o):
    return o[1] if isinstance(o[1], tuple) else (o[1],)


def schedule_alap(ops, cal):
    """Visszaad (start[], T_end) : a kapuk kezdete másodpercben, a mérés T_end-nél kezdődik (T_end = a kapuk vége)."""
    dur = [op_dur(o, cal) for o in ops]
    avail = np.zeros(N)
    fin = 0.0
    for o, d in zip(ops, dur):
        qs = _qs(o)
        s = max(avail[q] for q in qs)
        for q in qs:
            avail[q] = s + d
        fin = max(fin, s + d)
    nxt = np.full(N, fin)
    start = [0.0] * len(ops)
    for i in range(len(ops) - 1, -1, -1):
        qs = _qs(ops[i])
        e = min(nxt[q] for q in qs)
        s = e - dur[i]
        start[i] = s
        for q in qs:
            nxt[q] = s
    return start, fin


@dataclass
class Sched:
    """Ütemezett lista: items = [(start, dur, név, qs, param)], delay-ek nélkül (a rés = üresjárat), T_end a mérés kezdete."""
    items: list
    t_end: float
    t_first: np.ndarray  # első nem-rz művelet kezdete qubitenként (előtte |0>)
    n_cz: int = 0
    n_1q: int = 0

    def duration(self, cal):
        return self.t_end + cal.t_meas


def to_sched(ops, cal):
    start, t_end = schedule_alap(ops, cal)
    items = []
    t_first = np.full(N, np.inf)
    for i, o in enumerate(ops):
        if o[0] == "delay":
            continue
        d = op_dur(o, cal)
        items.append((start[i], d, o[0], _qs(o), o[2] if o[0] == "rz" else None, i))
        if o[0] != "rz":
            for q in _qs(o):
                t_first[q] = min(t_first[q], start[i])
    # a delay-ek előtti/utáni első művelet: t_first csak valódi műveletekből jön
    return Sched(items=items, t_end=t_end, t_first=t_first,
                 n_cz=sum(1 for o in ops if o[0] == "cz"), n_1q=sum(1 for o in ops if o[0] in ("sx", "x")))


# ----------------------------------------------------------------------------------------------
# Csatornák
# ----------------------------------------------------------------------------------------------
@dataclass
class Params:
    chan: tuple = ALL_CHANS          # bekapcsolt csatornák
    zz_khz: float = 30.0             # koherens ZZ erőssége (|11> feltételes fázis: 2*pi*nu*t)
    sx_over: float = 0.01            # SX/X relatív amplitúdóhiba (koherens túlforgatás)
    phi_scale: float = 1.0           # a tiszta defázis rátájának szorzója
    t1_scale: float = 1.0            # T1 szorzó (1/rate)
    k_cz: float = 1.0                # a CZ depolarizáló hibarész szorzója
    k_1q: float = 1.0
    q11: float = 0.0                 # EXTRA (nem a hét csatorna): |11> fizikai állapot -> egyszeres gerjesztés CZ-nként
    ro_scale: float = 1.0
    zz_edge: tuple = None            # opcionális élenkénti ZZ (kHz) a cal.edges sorrendjében (a q1/ kiegészítő jóslathoz); None: egységes zz_khz

    def on(self, c):
        return c in self.chan

    def key(self):
        base = (tuple(sorted(self.chan)), self.zz_khz, self.sx_over, self.phi_scale, self.t1_scale, self.k_cz, self.k_1q, self.q11, self.ro_scale)
        return base if self.zz_edge is None else base + (tuple(self.zz_edge),)


I2 = np.eye(2, dtype=complex)
SX_M = np.array([[1, 0], [0, 1]], dtype=complex)
Z_M = np.array([[1, 0], [0, -1]], dtype=complex)
X_M = np.array([[0, 1], [1, 0]], dtype=complex)


def rx_m(theta):
    c, s = math.cos(theta / 2), math.sin(theta / 2)
    return np.array([[c, -1j * s], [-1j * s, c]], dtype=complex)


def rz_m(phi):
    return np.diag([np.exp(-1j * phi / 2), np.exp(1j * phi / 2)]).astype(complex)


def super_u(U):
    """Liouville-mátrix (oszlopfolytonos vec) egy unitárishoz: conj(U) (x) U."""
    return np.kron(U.conj(), U)


def thermal_super(t, t1, t2, P):
    """1 qubites termikus relaxáció (nulla hőmérséklet) a kapcsolók szerint. a = exp(-t/T1) populáció, c = koherencia-tényező."""
    if t <= 0:
        return None
    on1, on2 = P.on("T1"), P.on("T2")
    T1 = t1 * P.t1_scale
    a = math.exp(-t / T1) if on1 else 1.0
    rate_phi = max(1.0 / t2 - 1.0 / (2 * t1), 0.0) * P.phi_scale
    c = 1.0
    if on1:
        c *= math.exp(-t / (2 * T1))
    if on2:
        c *= math.exp(-t * rate_phi)
    if a == 1.0 and c == 1.0:
        return None
    # vec(rho) = [r00, r10, r01, r11]
    S = np.zeros((4, 4), dtype=complex)
    S[0, 0] = 1.0
    S[0, 3] = 1.0 - a
    S[1, 1] = c
    S[2, 2] = c
    S[3, 3] = a
    return S


def dep_super(p, d):
    """d dimenziós depolarizáló csatorna Liouville-mátrixa: (1-p) id + p * Tr(.) I/d."""
    v = np.eye(d).reshape(-1).astype(complex)
    return (1 - p) * np.eye(d * d, dtype=complex) + (p / d) * np.outer(v, v)


def avg_infid(S, d):
    """Átlagos kapuhiba az identitáshoz képest egy d dimenziós csatornára (S Liouville)."""
    Fe = np.trace(S).real / (d * d)
    return d * (1 - Fe) / (d + 1)


def apply_sup(Sa, S):
    return S if Sa is None else (Sa if S is None else S @ Sa)


class Channels:
    """Gyorsítótárazott szuperoperátorok adott kalibrációra és paraméterekre."""

    def __init__(self, cal: Cal, P: Params):
        self.cal, self.P = cal, P
        self._th, self._g1, self._cz = {}, {}, {}

    def thermal(self, q, t):
        k = (q, round(t * 1e11))
        if k not in self._th:
            self._th[k] = thermal_super(t, self.cal.t1[q], self.cal.t2[q], self.P)
        return self._th[k]

    def gate1(self, name, q):
        """sx/x: unitér (túlforgatással) -> depolarizáció -> termikus a kapuidő alatt (1 qubites 4x4 Liouville)."""
        k = (name, q)
        if k not in self._g1:
            P, cal = self.P, self.cal
            base = math.pi / 2 if name == "sx" else math.pi
            th = base * (1 + (P.sx_over if P.on("SX") else 0.0))
            U = rx_m(th)
            S = super_u(U)
            L = cal.sx_len[q] if name == "sx" else cal.x_len[q]
            err = cal.sx_err[q] if name == "sx" else cal.x_err[q]
            Th = thermal_super(L, cal.t1[q], cal.t2[q], P)
            # a depolarizáló rész = kalibrált hiba - a (teljesen bekapcsolt) relaxációs hiba, a kapcsolóktól függetlenül
            Pfull = Params(chan=("T1", "T2"), t1_scale=1.0, phi_scale=1.0)
            Thf = thermal_super(L, cal.t1[q], cal.t2[q], Pfull)
            relax = avg_infid(Thf, 2) if Thf is not None else 0.0
            pdep = 2.0 * max(err - relax, 0.0) * P.k_1q
            if P.on("G1") and pdep > 0:
                S = dep_super(pdep, 2) @ S
            if Th is not None:
                S = Th @ S
            self._g1[k] = S
        return self._g1[k]

    def gate_cz(self, a, b):
        k = (a, b)
        if k not in self._cz:
            from qiskit.quantum_info import SuperOp, Operator
            P, cal = self.P, self.cal
            L = cal.cz_l(a, b)
            err = cal.cz_e(a, b)
            U = SuperOp(Operator(np.diag([1, 1, 1, -1]).astype(complex)))
            ta, tb = thermal_super(L, cal.t1[a], cal.t2[a], P), thermal_super(L, cal.t1[b], cal.t2[b], P)
            Pfull = Params(chan=("T1", "T2"))
            fa, fb = thermal_super(L, cal.t1[a], cal.t2[a], Pfull), thermal_super(L, cal.t1[b], cal.t2[b], Pfull)
            Sfull = SuperOp(fb).tensor(SuperOp(fa)).data if fa is not None else None
            relax = avg_infid(Sfull, 4) if Sfull is not None else 0.0
            pdep = (4.0 / 3.0) * max(err - relax, 0.0) * P.k_cz
            S = U.data
            if P.on("CZ") and pdep > 0:
                S = dep_super(pdep, 4) @ S
            if P.q11 > 0 and P.on("X11"):
                S = self._x11(P.q11) @ S
            if ta is not None or tb is not None:
                ta = ta if ta is not None else np.eye(4, dtype=complex)
                tb = tb if tb is not None else np.eye(4, dtype=complex)
                S = SuperOp(tb).tensor(SuperOp(ta)).data @ S
            self._cz[k] = S
        return self._cz[k]

    @staticmethod
    def _x11(q):
        """|11> -> |10> vagy |01> (fele-fele), q teljes valószínűséggel; az index = 2*bit_b + bit_a (a = első qarg = LSB)."""
        from qiskit.quantum_info import SuperOp, Kraus
        K0 = np.diag([1, 1, 1, math.sqrt(1 - q)]).astype(complex)
        K1 = np.zeros((4, 4), dtype=complex)
        K1[1, 3] = math.sqrt(q / 2)       # |a=1,b=0> <- |11>
        K2 = np.zeros((4, 4), dtype=complex)
        K2[2, 3] = math.sqrt(q / 2)       # |a=0,b=1> <- |11>
        return SuperOp(Kraus([K0, K1, K2])).data


# ----------------------------------------------------------------------------------------------
# Fordítás zajos Aer-áramkörré
# ----------------------------------------------------------------------------------------------
def _gap_lists(sch: Sched, cal):
    """Qubitenként a foglalt (nem nulla idejű) intervallumok -> üresjárat-rések az első művelet után a mérés kezdetéig."""
    busy = [[] for _ in range(N)]
    for (s, d, nm, qs, par, idx) in sch.items:
        if d > 0:
            for q in qs:
                busy[q].append((s, s + d))
    gaps = [[] for _ in range(N)]
    for q in range(N):
        b = sorted(busy[q])
        if not b:
            continue
        for i in range(len(b) - 1):
            if b[i + 1][0] - b[i][1] > 1e-12:
                gaps[q].append((b[i][1], b[i + 1][0]))
        if sch.t_end - b[-1][1] > 1e-12:
            gaps[q].append((b[-1][1], sch.t_end))
    return gaps


def _overlaps(g1, g2):
    out, i, j = [], 0, 0
    while i < len(g1) and j < len(g2):
        s, e = max(g1[i][0], g2[j][0]), min(g1[i][1], g2[j][1])
        if e - s > 1e-12:
            out.append((s, e))
        if g1[i][1] < g2[j][1]:
            i += 1
        else:
            j += 1
    return out


def compile_noisy(sch: Sched, cal: Cal, P: Params):
    """Zajos Aer-áramkör (12 qubit). Visszaad (QuantumCircuit, info)."""
    from qiskit import QuantumCircuit
    from qiskit.circuit import Instruction
    ch = Channels(cal, P)
    gaps = _gap_lists(sch, cal)

    def sup(S, n):
        return Instruction("superop", n, 0, [np.asarray(S, dtype=complex)])

    timeline = []   # (t, rank, seq, kind, payload)
    for (s, d, nm, qs, par, idx) in sch.items:
        timeline.append((s, 1, idx, "op", (nm, qs, par)))
    for q in range(N):
        for k, (s, e) in enumerate(gaps[q]):
            if P.on("T1") or P.on("T2"):
                timeline.append((s, 0, q, "idle", (q, e - s)))
    zz_on = P.on("ZZ") and (P.zz_khz > 0 or P.zz_edge is not None)
    if zz_on:
        for ie, (a, b) in enumerate(cal.edges):
            khz = P.zz_khz if P.zz_edge is None else P.zz_edge[ie]
            xi = 2 * math.pi * khz * 1e3
            for (s, e) in _overlaps(gaps[a], gaps[b]):
                timeline.append((s, 0, 1000 + a * 16 + b, "zz", (a, b, xi * (e - s))))
    timeline.sort(key=lambda x: (x[0], x[1], x[2]))
    qc = QuantumCircuit(N)
    pend = [None] * N
    zacc = {}
    emitted = {"1q": 0, "2q": 0, "zz": 0}

    def flush(q):
        S = pend[q]
        if S is not None:
            qc.append(sup(S, 1), [q])
            emitted["1q"] += 1
            pend[q] = None

    def flush_zz(q):
        for (a, b) in cal.edges:
            if q in (a, b) and abs(zacc.get((a, b), 0.0)) > 1e-9:
                flush(a)
                flush(b)
                qc.cp(-zacc[(a, b)], a, b)
                emitted["zz"] += 1
                zacc[(a, b)] = 0.0

    for (t, rank, seq, kind, pl) in timeline:
        if kind == "zz":
            a, b, ph = pl
            zacc[(a, b)] = zacc.get((a, b), 0.0) + ph
        elif kind == "idle":
            q, L = pl
            S = ch.thermal(q, L)
            if S is not None:
                pend[q] = apply_sup(pend[q], S)
        else:
            nm, qs, par = pl
            if nm == "rz":
                q = qs[0]
                pend[q] = apply_sup(pend[q], super_u(rz_m(par)))
            elif nm in ("sx", "x"):
                q = qs[0]
                if zz_on:
                    flush_zz(q)
                pend[q] = apply_sup(pend[q], ch.gate1(nm, q))
            elif nm == "cz":
                a, b = qs
                flush(a)
                flush(b)
                qc.append(sup(ch.gate_cz(a, b), 2), [a, b])
                emitted["2q"] += 1
    for q in range(N):
        flush(q)
    from qiskit_aer.library import SaveProbabilities
    qc.append(SaveProbabilities(N, label="p"), list(range(N)))
    return qc, emitted


_SIM = {}


def get_sim(precision="single"):
    from qiskit_aer import AerSimulator
    if precision not in _SIM:
        _SIM[precision] = AerSimulator(method="density_matrix", max_parallel_threads=int(os.environ.get("AER_THREADS","3")), precision=precision)
    return _SIM[precision]


def simulate_sched(sch: Sched, cal: Cal, P: Params, precision="single"):
    """Zajos sűrűségmátrix-szimuláció; visszaadja a (readout előtti) 4096 valószínűséget."""
    qc, info = compile_noisy(sch, cal, P)
    t0 = time.time()
    res = get_sim(precision).run(qc, shots=1).result()
    pv = np.asarray(res.data(0)["p"], dtype=np.float64)
    info = dict(info)
    info["sim_s"] = time.time() - t0
    return pv, info


# ----------------------------------------------------------------------------------------------
# Zajmentes ellenőrzés (statevektor, numpy) és mérés utáni feldolgozás
# ----------------------------------------------------------------------------------------------
def ideal_probs(ops):
    psi = np.zeros((2,) * N, dtype=complex)
    psi[(0,) * N] = 1.0
    SXM = rx_m(math.pi / 2)
    for o in ops:
        nm = o[0]
        if nm == "delay":
            continue
        if nm == "cz":
            a, b = o[1]
            ia, ib = N - 1 - a, N - 1 - b
            idx = [slice(None)] * N
            idx[ia], idx[ib] = 1, 1
            psi[tuple(idx)] *= -1
            continue
        q = o[1]
        U = rz_m(o[2]) if nm == "rz" else (SXM if nm == "sx" else rx_m(math.pi))
        ax = N - 1 - q
        psi = np.moveaxis(np.tensordot(U, psi, axes=([1], [ax])), 0, ax)
    return (np.abs(psi) ** 2).reshape(-1)


def apply_readout(pv, ro, scale=1.0):
    """Qubitenkénti kiolvasási hibamátrixok (p01 = P(1|0), p10 = P(0|1)) a valószínűségvektoron."""
    t = pv.reshape((2,) * N)
    for q in range(N):
        p01, p10 = ro[q] * scale
        M = np.array([[1 - p01, p10], [p01, 1 - p10]])
        ax = N - 1 - q
        t = np.moveaxis(np.tensordot(M, t, axes=([1], [ax])), 0, ax)
    return t.reshape(-1)


def to_clbit(pv, perm):
    """Valószínűségvektor helyi (gyűrű) qubitsorrendből klasszikus bitsorrendbe: j. bit = perm[j]. helyi qubit."""
    t = pv.reshape((2,) * N)          # tengely a = a (N-1-a). helyi qubit
    axes = [N - 1 - perm[N - 1 - k] for k in range(N)]   # az új k. tengely (= bit N-1-k) a régi axes[k] tengely
    return np.transpose(t, axes).reshape(-1)


_IDX = np.arange(1 << N)
_BITS = ((_IDX[:, None] >> np.arange(N)[None, :]) & 1).astype(np.int8)   # (4096, 12)
_REGW = np.stack([_BITS[:, 3 * k:3 * k + 3].sum(1) for k in range(4)], 1)  # (4096, 4) regiszterenkénti súly
_VALID = (_REGW == 1).all(1)


def opt_index(inst):
    """A (egyedi) optimum bitindexe: a k. regiszterben az opt[k]. qubit = 1."""
    a = inst["opt_assignments"][0]
    return sum(1 << (3 * k + int(j)) for k, j in enumerate(a))


def metrics(pv, inst=None):
    """Regiszterenkénti 0/1/2/3-súly hisztogram (4 regiszter átlaga), érvényes arány, nyers és utószűrt P(opt)."""
    w = np.zeros(4)
    for k in range(4):
        for s in range(4):
            w[s] += pv[_REGW[:, k] == s].sum()
    w /= 4.0
    v = float(pv[_VALID].sum())
    out = dict(w0=float(w[0]), w1=float(w[1]), w2=float(w[2]), w3=float(w[3]), valid=v)
    if inst is not None:
        po = float(pv[opt_index(inst)])
        out["p_opt_raw"] = po
        out["p_opt_post"] = po / v if v > 0 else float("nan")
    return out


def counts_to_pv(counts):
    pv = np.zeros(1 << N)
    tot = 0
    for k, n in counts.items():
        pv[int(k.replace(" ", ""), 2)] += n
        tot += n
    return pv / tot


def fmt_pct(x, d=1):
    return f"{100 * x:.{d}f}"
