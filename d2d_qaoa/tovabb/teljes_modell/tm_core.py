"""Teljes (cellas) modell: mag. Peldanygenerator, hozzarendelesi ter, QUBO-k, szimulatorok, Qiskit-aramkorok.

A terv.md (hash-elt) szerint. Csak a projekt meglevo moduljait olvassa (import), ide a mappaba ir.
Qubitrend: little-endian (mint D.all_bits). m = 2 mindenhol (ahol a bináris kod kell), egyebkent altalanos.
"""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))                 # d2d_qaoa/
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tovabb", "kodolas_8q"))
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402
import enc8 as E  # noqa: E402

ALPHA = V.ALPHA
QLEV = V.QLEV
SEED_START = V3.SEED_START
P_RAND_MAX = V.P_RAND_MAX
M2 = 2
SIZES = {"T2_3": (2, 3), "T2_4": (2, 4), "T4_4": (4, 4), "L4": (0, 4), "L5": (0, 5), "L6": (0, 6)}
ramp = V3.ramp


def tlog(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


def load_json(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def save_json(p, d):
    os.makedirs(os.path.dirname(os.path.abspath(p)), exist_ok=True)
    tmp = p + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(d, f, indent=1, ensure_ascii=False, default=float)
    os.replace(tmp, p)


# ==============================================================================================
# 1. Peldanygenerator
# ==============================================================================================
def make_instance_full(n, p, m, seed, Q=QLEV):
    """terv.md 3. pont. Parok: V.make_instance_v2 valtozatlanul; felhasznalok kulon folyam; kozos kvantalo."""
    base = V.make_instance_v2(p, m, seed)
    pts, P, gamma = base["pts"], base["P"], base["gamma"]
    off = ~np.eye(p, dtype=bool)
    mask = np.broadcast_to(off[:, :, None], base["raw"].shape)
    raw_pair = np.where(mask, base["raw"], 0.0)
    rng = np.random.default_rng([seed, n, p, m, 3])
    pts_u = rng.uniform(0, 500, (n, 2))
    P_u = rng.uniform(1, 10, n)
    f_up = np.clip(rng.rayleigh(1.0, (n, p, m)), 0, 1000)      # felhasznalo -> par
    f_pu = np.clip(rng.rayleigh(1.0, (p, n, m)), 0, 1000)      # par -> felhasznalo
    d = np.linalg.norm(pts_u[:, None, :] - pts[None, :, :], axis=2)            # (n, p)
    raw_up = P_u[:, None, None] * f_up ** 2 / d[:, :, None] ** ALPHA          # (n, p, m)
    raw_pu = P[:, None, None] * f_pu ** 2 / d.T[:, :, None] ** ALPHA          # (p, n, m)
    L = np.concatenate([np.log10(raw_pair[mask]), np.log10(raw_up).ravel(), np.log10(raw_pu).ravel()])
    lo, hi = L.min(), L.max()

    def q(raw):
        if hi == lo:
            return np.ones_like(raw)
        return np.rint(1 + (Q - 1) * (np.log10(raw) - lo) / (hi - lo))

    beta = np.where(mask, q(np.where(mask, raw_pair, 1.0)), 0.0)
    alpha = q(raw_up) + q(raw_pu).transpose(1, 0, 2)                           # (n, p, m)
    return dict(n=n, p=p, m=m, seed=seed, alpha=alpha, beta=beta, gamma=gamma, pts=pts, P=P, pts_u=pts_u, P_u=P_u,
                raw_pair=raw_pair, raw_up=raw_up, raw_pu=raw_pu, lo=float(lo), hi=float(hi), Q=Q)


def inst_to_json(inst, st, role=None, size=None):
    d = dict(size=size, n=inst["n"], p=inst["p"], m=inst["m"], seed=inst["seed"])
    for k in ("alpha", "beta", "gamma", "pts", "P", "pts_u", "P_u", "raw_pair", "raw_up", "raw_pu"):
        d[k] = np.asarray(inst[k]).tolist()
    d["exact"] = dict(st)
    if role:
        d["role"] = role
    return d


def inst_from_json(d):
    n, p, m = d["n"], d["p"], d["m"]
    return dict(n=n, p=p, m=m, seed=d["seed"], alpha=np.array(d["alpha"], float).reshape(n, p, m),
                beta=np.array(d["beta"], float).reshape(p, p, m), gamma=np.array(d["gamma"], float))


def derive_inst(inst):
    """a felhasznalok nelkuli (levetkoztetett) peldany: ugyanaz a beta, gamma, p"""
    p, m = inst["p"], inst["m"]
    return dict(n=0, p=p, m=m, seed=inst["seed"], alpha=np.zeros((0, p, m)), beta=inst["beta"], gamma=inst["gamma"])


# ==============================================================================================
# 2. Hozzarendelesi ter, koltseg, pontos statisztika, mohó
# ==============================================================================================
def all_assignments_full(n, p, m):
    """sorok: (u_0..u_{n-1}, a_0..a_{p-1}); itertools.product sorrend (C-sorrend)"""
    if n + p == 0:
        return np.zeros((1, 0), dtype=np.int64)
    shape = (m,) * n + (m + 1,) * p
    return np.indices(shape).reshape(n + p, -1).T.astype(np.int64)


def all_costs_full(inst, A=None):
    n, p, m = inst["n"], inst["p"], inst["m"]
    alpha, beta, gamma = inst["alpha"], inst["beta"], inst["gamma"]
    if A is None:
        A = all_assignments_full(n, p, m)
    u, a = A[:, :n], A[:, n:]
    c = np.zeros(len(A))
    for k in range(p):
        c += (a[:, k] == m) * gamma[k]
        for l in range(p):
            if l != k:
                same = (a[:, k] == a[:, l]) & (a[:, k] < m)
                c += same * beta[k, l, np.minimum(a[:, k], m - 1)]
    for i in range(n):
        for k in range(p):
            c += (a[:, k] == u[:, i]) * alpha[i, k, u[:, i]]
    return c


def assign_cost_full(inst, x):
    n, p, m = inst["n"], inst["p"], inst["m"]
    return float(all_costs_full(inst, np.asarray(x, dtype=np.int64)[None, :])[0])


def exact_stats_full(inst):
    n, p, m = inst["n"], inst["p"], inst["m"]
    A = all_assignments_full(n, p, m)
    c = all_costs_full(inst, A)
    opt = c.min()
    is_opt = c == opt
    norefuse = (A[:, n:] < m).all(1)
    n_opt, n_opt_nr = int(is_opt.sum()), int((is_opt & norefuse).sum())
    nq = oh_qubits(n, p, m)
    return dict(opt=float(opt), worst=float(c.max()), mean=float(c.mean()), n_opt=n_opt, n_feas=len(A),
                n_opt_norefuse=n_opt_nr, n_norefuse=int(norefuse.sum()), opt_assignments=A[is_opt].tolist(),
                opt_refuses=bool(n_opt_nr == 0), p_rand_feasible=n_opt / len(A), p_rand_norefuse=n_opt_nr / m ** (n + p),
                p_rand_all_bitstrings=n_opt / 2 ** nq, p_feasible_all_bitstrings=len(A) / 2 ** nq,
                mean_rel_excess_random=float((c.mean() - opt) / opt),
                quality_random=float((c.max() - c.mean()) / (c.max() - opt)) if c.max() > opt else 1.0)


def greedy_assign_full(inst):
    """terv 3.: ugynokok = parok 0..p-1, majd felhasznalok; teljes interferencia szerint csokkeno, stabil rendezes;
    mindegyik a legolcsobb opciojat veszi. Visszaad: (u_0..u_{n-1}, a_0..a_{p-1})."""
    n, p, m = inst["n"], inst["p"], inst["m"]
    alpha, beta, gamma = inst["alpha"], inst["beta"], inst["gamma"]
    sym = beta + beta.transpose(1, 0, 2)
    tot_pair = (sym.sum(2).sum(1) + alpha.sum(2).sum(0)) / m
    tot_user = alpha.sum(2).sum(1) / m
    order = np.argsort(-np.concatenate([tot_pair, tot_user]), kind="stable")
    x = [None] * (n + p)                      # x[i] felhasznalo i, x[n+k] par k
    for g in order:
        if g < p:
            k = int(g)
            opts = []
            for j in range(m):
                s = sum(sym[k, l, j] for l in range(p) if x[n + l] == j)
                s += sum(alpha[i, k, j] for i in range(n) if x[i] == j)
                opts.append(s)
            opts.append(gamma[k])
            x[n + k] = int(np.argmin(opts))
        else:
            i = int(g - p)
            opts = [sum(alpha[i, k, j] for k in range(p) if x[n + k] == j) for j in range(m)]
            x[i] = int(np.argmin(opts))
    return x


def select_instances_full(n, p, m, n_sel, n_test, max_seeds=20000, size=None):
    """terv 3.: seed SEED_START-tol; megtartva, ha a mohó nem optimalis es p_rand <= 0,02; elso n_sel kivalaszto, kovetkezo n_test teszt."""
    fl = dict(size=size, n=n, p=p, m=m, seed_first=SEED_START, tried=0, kept=0, rej_greedy_optimal=0, rej_p_rand=0,
              rej_both=0, rej_total=0, scanned_opt_refuses=0, seeds_selection=[], seeds_test=[])
    out = []
    seed = SEED_START
    while fl["kept"] < n_sel + n_test and seed < SEED_START + max_seeds:
        inst = make_instance_full(n, p, m, seed)
        st = exact_stats_full(inst)
        gc = assign_cost_full(inst, greedy_assign_full(inst))
        r1, r2 = bool(gc == st["opt"]), bool(st["p_rand_feasible"] > P_RAND_MAX)
        fl["tried"] += 1
        fl["scanned_opt_refuses"] += int(st["opt_refuses"])
        fl["rej_greedy_optimal"] += int(r1)
        fl["rej_p_rand"] += int(r2)
        fl["rej_both"] += int(r1 and r2)
        if r1 or r2:
            fl["rej_total"] += 1
        else:
            role = "selection" if fl["kept"] < n_sel else "test"
            fl["kept"] += 1
            fl["seeds_" + role].append(seed)
            out.append(inst_to_json(inst, st, role, size))
        seed += 1
    fl["seed_last"] = seed - 1
    fl["complete"] = bool(fl["kept"] == n_sel + n_test)
    return out, fl


def ensure_instances(out, sizes, n_sel=10, n_test=30):
    """instances.json (feloldhato, meretenkent); a mar benne levo meretet nem szamolja ujra."""
    path = os.path.join(out, "instances.json")
    data = load_json(path) if os.path.exists(path) else dict(
        config=dict(generator="tm_core.make_instance_full (terv 3.)", seed_start=SEED_START, n_select=n_sel, n_test=n_test,
                    filter=f"megtartva, ha a mohó nem optimalis es p_rand <= {P_RAND_MAX}",
                    split="seed-sorrendben az elso n_select megtartott kivalaszto, a kovetkezo n_test teszt"),
        filter_log=[], instances=[])
    for key in sizes:
        if any(f["size"] == key for f in data["filter_log"]):
            continue
        n, p = SIZES[key]
        t0 = time.time()
        insts, fl = select_instances_full(n, p, M2, n_sel, n_test, size=key)
        data["filter_log"].append(fl)
        data["instances"].extend(insts)
        save_json(path, data)
        tlog(f"instances {key}: tried {fl['tried']}, kept {fl['kept']} (rej greedy-opt {fl['rej_greedy_optimal']}, "
             f"p_rand {fl['rej_p_rand']}) [{time.time()-t0:.0f}s]")
    return data


_IDATA = {}


def get_set(out, size, role, n=None):
    """[(inst, exact)] az adott meret/szerep peldanyaira"""
    path = os.path.join(out, "instances.json")
    if path not in _IDATA or os.path.getmtime(path) != _IDATA[path][0]:
        _IDATA[path] = (os.path.getmtime(path), load_json(path))
    rows = [d for d in _IDATA[path][1]["instances"] if d["size"] == size and d["role"] == role]
    rows = rows[:n] if n else rows
    return [(inst_from_json(d), d["exact"]) for d in rows]


# ==============================================================================================
# 3. QUBO-k
# ==============================================================================================
def oh_qubits(n, p, m):
    return n * m + p * (m + 1)


def bin_qubits(n, p):
    return n + 2 * p


def qubo_oh(inst, lam1=None, lam2=None):
    """one-hot QUBO (const, h, Q strictly upper). lam1: felhasznaloi, lam2: pari kenyszer buntetese (None = nincs)."""
    n, p, m = inst["n"], inst["p"], inst["m"]
    alpha, beta, gamma = inst["alpha"], inst["beta"], inst["gamma"]
    nq = oh_qubits(n, p, m)
    h = np.zeros(nq)
    Q = np.zeros((nq, nq))
    const = 0.0
    y = lambda k, j: n * m + k * (m + 1) + j  # noqa: E731
    for k in range(p):
        h[y(k, m)] += gamma[k]
    for k in range(p):
        for l in range(k + 1, p):
            for j in range(m):
                Q[y(k, j), y(l, j)] += beta[k, l, j] + beta[l, k, j]
    for i in range(n):
        for k in range(p):
            for j in range(m):
                Q[i * m + j, y(k, j)] += alpha[i, k, j]
    if lam1 is not None:
        for i in range(n):
            const += lam1
            for j in range(m):
                h[i * m + j] -= lam1
            for a in range(m):
                for b in range(a + 1, m):
                    Q[i * m + a, i * m + b] += 2 * lam1
    if lam2 is not None:
        for k in range(p):
            const += lam2
            for j in range(m + 1):
                h[y(k, j)] -= lam2
            for a in range(m + 1):
                for b in range(a + 1, m + 1):
                    Q[y(k, a), y(k, b)] += 2 * lam2
    return const, h, Q


def _ising_scale(const, h, Q):
    ic, hz, J = D.to_ising(const, h, Q)
    scale = max(np.abs(hz).max(), max((abs(v) for v in J.values()), default=0.0))
    return (ic, hz, J), float(scale)


def scale_a(inst):
    """a csak-koltseg one-hot QUBO Ising-alakjanak legnagyobb |egyutthatoja| (mint CP3.scale)"""
    return _ising_scale(*qubo_oh(inst))[1]


def qubo_bin(inst, lam=None):
    """binaris (bin kod) QUBO: felhasznalo i -> qubit i; par k -> (n+2k, n+2k+1). Affin behelyettesites a one-hot koltsegbe."""
    n, p, m = inst["n"], inst["p"], inst["m"]
    assert m == 2
    alpha, beta, gamma = inst["alpha"], inst["beta"], inst["gamma"]
    nb = bin_qubits(n, p)
    ind = E.indicator_affine("bin")

    def aff_pair(k, opt):
        c0, ca, cb = ind[opt]
        v = np.zeros(nb + 1)
        v[0] = c0
        v[1 + n + 2 * k] += ca
        v[1 + n + 2 * k + 1] += cb
        return v

    def aff_user(i, j):
        v = np.zeros(nb + 1)
        if j == 0:
            v[0] = 1.0
            v[1 + i] = -1.0
        else:
            v[1 + i] = 1.0
        return v

    Mq = np.zeros((nb + 1, nb + 1))
    for k in range(p):
        Mq[0] += gamma[k] * aff_pair(k, m)
    for k in range(p):
        for l in range(k + 1, p):
            for j in range(m):
                B = beta[k, l, j] + beta[l, k, j]
                if B != 0:
                    Mq += B * np.outer(aff_pair(k, j), aff_pair(l, j))
    for i in range(n):
        for k in range(p):
            for j in range(m):
                if alpha[i, k, j] != 0:
                    Mq += alpha[i, k, j] * np.outer(aff_user(i, j), aff_pair(k, j))
    if lam is not None:
        for k in range(p):
            Mq[1 + n + 2 * k, 1 + n + 2 * k + 1] += lam           # lam * a_k * b_k (a tiltott (1,1) kod)
    S = Mq + Mq.T
    const = Mq[0, 0]
    h = np.array([S[0, 1 + i] + Mq[1 + i, 1 + i] for i in range(nb)])
    Q = np.zeros((nb, nb))
    for i in range(nb):
        for j in range(i + 1, nb):
            Q[i, j] = S[1 + i, 1 + j]
    return const, h, Q


def qubo_diag_chunked(const, h, Q, nq, chunk=1 << 16):
    bits = D.all_bits(nq)
    out = np.empty(2 ** nq)
    for a in range(0, 2 ** nq, chunk):
        b = bits[a:a + chunk].astype(float)
        out[a:a + chunk] = const + b @ h + ((b @ Q) * b).sum(1)
    return out


def oh_index(inst, X):
    """hozzarendelesek (K, n+p) -> one-hot bitindex"""
    n, p, m = inst["n"], inst["p"], inst["m"]
    X = np.asarray(X, dtype=np.int64)
    idx = np.zeros(len(X), dtype=np.int64)
    for i in range(n):
        idx += 1 << (i * m + X[:, i])
    for k in range(p):
        idx += 1 << (n * m + k * (m + 1) + X[:, n + k])
    return idx


def bin_index(inst, X):
    """hozzarendelesek (K, n+p) -> binaris bitindex (user i: bit i; par k: a = n+2k, b = n+2k+1, 'bin' kod)"""
    n, p = inst["n"], inst["p"]
    X = np.asarray(X, dtype=np.int64)
    idx = np.zeros(len(X), dtype=np.int64)
    for i in range(n):
        idx += X[:, i] << i
    for k in range(p):
        ca = np.array([E.ENC["bin"][v][0] for v in range(3)])[X[:, n + k]]
        cb = np.array([E.ENC["bin"][v][1] for v in range(3)])[X[:, n + k]]
        idx += (ca << (n + 2 * k)) + (cb << (n + 2 * k + 1))
    return idx


_PC4 = {}


def popcount_mod4(nq):
    if nq not in _PC4:
        _PC4[nq] = (D.all_bits(nq).sum(1, dtype=np.int64) % 4).astype(np.int8)
    return _PC4[nq]


class OHBase:
    """one-hot peldany: koltseg-diagonal, buntetotabla (egyszer), a lambda-fuggo rest gyors."""

    def __init__(self, inst):
        n, p, m = inst["n"], inst["p"], inst["m"]
        self.inst, self.nq = inst, oh_qubits(n, p, m)
        bits = D.all_bits(self.nq)
        const, h, Q = qubo_oh(inst)
        self.cost = qubo_diag_chunked(const, h, Q, self.nq)
        N = 2 ** self.nq
        self.pen1 = np.zeros(N, dtype=np.int16)
        for i in range(n):
            s = bits[:, i * m:(i + 1) * m].sum(1, dtype=np.int16) - 1
            self.pen1 += s * s
        self.pen2 = np.zeros(N, dtype=np.int16)
        for k in range(p):
            a = n * m + k * (m + 1)
            s = bits[:, a:a + m + 1].sum(1, dtype=np.int16) - 1
            self.pen2 += s * s
        self.feas = (self.pen1 == 0) & (self.pen2 == 0)

    def model(self, lam1, lam2):
        inst = self.inst
        if inst["n"] == 0:
            lam1 = None
        const, h, Q = qubo_oh(inst, lam1, lam2)
        ising, scale = _ising_scale(const, h, Q)
        diag = self.cost + (lam1 or 0.0) * self.pen1 + (lam2 or 0.0) * self.pen2
        return dict(n=self.nq, enc="oh", lam1=lam1, lam2=lam2, qubo=(const, h, Q), ising=ising, scale=scale, diag=diag,
                    truecost=self.cost, feas=self.feas)

    def sim(self, lam1, lam2, st):
        return PenSim(self.model(lam1, lam2), st, oh_index(self.inst, st["opt_assignments"]))


class BinBase:
    def __init__(self, inst):
        n, p = inst["n"], inst["p"]
        self.inst, self.nq = inst, bin_qubits(n, p)
        bits = D.all_bits(self.nq)
        const, h, Q = qubo_bin(inst)
        self.cost = qubo_diag_chunked(const, h, Q, self.nq)
        self.pen = np.zeros(2 ** self.nq, dtype=np.int16)
        for k in range(p):
            self.pen += bits[:, n + 2 * k].astype(np.int16) * bits[:, n + 2 * k + 1]
        self.feas = self.pen == 0

    def model(self, lam):
        const, h, Q = qubo_bin(self.inst, lam)
        ising, scale = _ising_scale(const, h, Q)
        return dict(n=self.nq, enc="bin", lam=lam, qubo=(const, h, Q), ising=ising, scale=scale,
                    diag=self.cost + (lam or 0.0) * self.pen, truecost=self.cost, feas=self.feas)

    def sim(self, lam, st):
        return PenSim(self.model(lam), st, bin_index(self.inst, st["opt_assignments"]))


# ==============================================================================================
# 4. Szimulatorok
# ==============================================================================================
def _seq_mixer(s, beta):
    """regiszter-keverő a 1-gerjesztes bazisban: a gyuru-elek szerinti szorzat exp(+i beta (XX+YY)) (mint CP3.mixer 'seq')"""
    M = np.eye(s, dtype=complex)
    for a, b in D.ring_edges(s):
        Em = np.eye(s, dtype=complex)
        Em[a, a] = Em[b, b] = math.cos(2 * beta)
        Em[a, b] = Em[b, a] = 1j * math.sin(2 * beta)
        M = Em @ M
    return M


class KMSim(V3.CP3):
    """Kenyszermegorzo QAOA a ervenyes alteren (tenzor (m,)*n + (m+1,)*p), v3-konvencio. (a) es (c) kozos szimulatora."""

    def __init__(self, inst, st=None):
        n, p, m = inst["n"], inst["p"], inst["m"]
        self.n, self.p, self.m, self.s, self.inst = n, p, m, m + 1, inst
        self.shape = (m,) * n + (m + 1,) * p
        self.A = all_assignments_full(n, p, m)
        self.c = all_costs_full(inst, self.A)
        self.diag = self.c
        self.scale = scale_a(inst)
        self.cn = self.c / self.scale
        self.cu, self.cinv = np.unique(self.cn, return_inverse=True)
        self.N = len(self.A)
        self.st = st or exact_stats_full(inst)
        self.is_opt = self.c == self.st["opt"]
        self.rel = (self.c - self.st["opt"]) / self.st["opt"]
        self.e_w = float(self.c.mean())
        self.bit_index_oh = oh_index(inst, self.A)
        self.bit_index_bin = bin_index(inst, self.A) if m == 2 else None

    def evolve(self, G, betas, kind="seq", sign=1):
        G = np.atleast_2d(G)
        B = G.shape[0]
        n, p = self.n, self.p
        psi = np.full((B, self.N), 1 / math.sqrt(self.N), dtype=complex)
        shape = (B,) + self.shape
        for l in range(len(betas)):
            b = sign * betas[l]
            psi = psi * np.exp(-1j * G[:, l:l + 1] * self.cu[None, :])[:, self.cinv]
            t = psi.reshape(shape)
            if n:
                t = V3._apply_axes(_seq_mixer(self.m, b), t, 1, n)
            if p:
                t = V3._apply_axes(_seq_mixer(self.s, b), t, 1 + n, p)
            psi = t.reshape(B, self.N)
        return psi.real ** 2 + psi.imag ** 2


class PenSim(V3.Pen3):
    """Altalanos buntetotagos statevector a 2^N terben (gyors valos keverő, mint Pen3); a modellbol epul."""

    def __init__(self, model, st, opt_idx):
        self.model = model
        self.n = model["n"]
        self.N = 2 ** self.n
        self.lam = model.get("lam", model.get("lam2"))
        self.diag = model["diag"]
        self.dn = self.diag / model["scale"]
        self.st = st
        feas, c = model["feas"], model["truecost"]
        self.feas = feas
        self.is_opt = np.zeros(self.N, dtype=bool)
        self.is_opt[np.asarray(opt_idx, dtype=np.int64)] = True
        self.rel = np.where(feas, (c - st["opt"]) / st["opt"], 0.0)
        self.e_w = float(c[feas].mean())
        k = [6] * (self.n // 6) + ([self.n % 6] if self.n % 6 else [])
        if self.n == 15:
            k = [5, 5, 5]
        self.chunks = k
        pc = popcount_mod4(self.n).astype(np.int64)
        du, dinv = np.unique(self.dn, return_inverse=True)
        cu, self.cinv = np.unique(dinv * 4 + pc, return_inverse=True)
        self.tv = du[cu // 4]
        self.t_first = 1j ** (cu % 4)
        self.t_next = (-1.0) ** (cu % 2)


# ==============================================================================================
# 5. Qiskit-aramkorok (v3-konvencio; mereses nelkul)
# ==============================================================================================
def _cost_layer(qc, hz, J, g, scale):
    for i, c in enumerate(hz):
        if abs(c) > 1e-12:
            qc.rz(2 * g * c / scale, i)
    for (a, b), c in J.items():
        if abs(c) > 1e-12:
            qc.rzz(2 * g * c / scale, a, b)


def circ_a(inst, x):
    """(a) KM one-hot: W regiszterenkent, koltseg s_a-val, regiszterenkenti soros XY-gyuru."""
    from qiskit import QuantumCircuit
    n, p, m = inst["n"], inst["p"], inst["m"]
    r = len(x) // 2
    (ic, hz, J), sc = _ising_scale(*qubo_oh(inst))
    qc = QuantumCircuit(oh_qubits(n, p, m))
    regs = [[i * m + j for j in range(m)] for i in range(n)] + \
           [[n * m + k * (m + 1) + j for j in range(m + 1)] for k in range(p)]
    for q in regs:
        D.w_state(qc, q)
    for l in range(r):
        _cost_layer(qc, hz, J, float(x[l]), sc)
        b = float(x[r + l])
        for q in regs:
            for (a, c) in D.ring_edges(len(q)):
                qc.rxx(-2 * b, q[a], q[c])
                qc.ryy(-2 * b, q[a], q[c])
    return qc


def circ_b(inst, x, lam1, lam2):
    """(b) buntetotagos one-hot"""
    from qiskit import QuantumCircuit
    mod = OHBase_cheap_model(inst, lam1, lam2)
    r = len(x) // 2
    _, hz, J = mod["ising"]
    qc = QuantumCircuit(mod["n"])
    qc.h(range(mod["n"]))
    for l in range(r):
        _cost_layer(qc, hz, J, float(x[l]), mod["scale"])
        for i in range(mod["n"]):
            qc.rx(-2 * float(x[r + l]), i)
    return qc


def OHBase_cheap_model(inst, lam1, lam2):
    if inst["n"] == 0:
        lam1 = None
    ising, scale = _ising_scale(*qubo_oh(inst, lam1, lam2))
    return dict(n=oh_qubits(inst["n"], inst["p"], inst["m"]), ising=ising, scale=scale)


def circ_c(inst, x):
    """(c) KM binaris: felhasznalo |+>, rx(-4 beta); par init_uniform3 + 3 szintu KM-keverő; koltseg s_a-val."""
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import UnitaryGate
    n, p = inst["n"], inst["p"]
    r = len(x) // 2
    _, hz, J = _ising_scale(*qubo_bin(inst))[0]
    sa = scale_a(inst)
    qc = QuantumCircuit(bin_qubits(n, p))
    for i in range(n):
        qc.h(i)
    for k in range(p):
        E.init_uniform3(qc, n + 2 * k, n + 2 * k + 1)
    for l in range(r):
        _cost_layer(qc, hz, J, float(x[l]), sa)
        b = float(x[r + l])
        for i in range(n):
            qc.rx(-4 * b, i)
        if p:
            U = UnitaryGate(E.mixer4(_seq_mixer(3, b)), label="mix3")
            for k in range(p):
                qc.append(U, [n + 2 * k, n + 2 * k + 1])
    return qc


def circ_d(inst, x, lam):
    """(d) buntetotagos binaris"""
    from qiskit import QuantumCircuit
    n, p = inst["n"], inst["p"]
    ising, scale = _ising_scale(*qubo_bin(inst, lam))
    nb = bin_qubits(n, p)
    r = len(x) // 2
    _, hz, J = ising
    qc = QuantumCircuit(nb)
    qc.h(range(nb))
    for l in range(r):
        _cost_layer(qc, hz, J, float(x[l]), scale)
        for i in range(nb):
            qc.rx(-2 * float(x[r + l]), i)
    return qc


# ==============================================================================================
# 6. Rampakereses: c2f-ext (terv 4.)
# ==============================================================================================
def select_ramp_c2f_ext(sims, r, method="pen"):
    """durva racs 0,2 x 0,1 (dg in [0,2;4], db in [0,1;1,0]) a select_ramp_full kiterjesztesi szabalyaval, majd 7x7 (0,05 x 0,025)
    es 5x5 (0,01 x 0,005) helyi finomitas."""
    kind = V3.kind_of(method)
    SG, SB = 0.2, 0.1
    cap = V3.DB_CAP[method]
    dgs = list(np.round(np.arange(SG, V3.DG_MAX0 + 1e-9, SG), 6))
    dbs = list(np.round(np.arange(SB, min(V3.DB_MAX0, cap) + 1e-9, SB), 6))
    Eg = V3._grid_energy(sims, kind, r, dgs, dbs)
    n_grid = Eg.size
    while True:
        i, j = np.unravel_index(Eg.argmin(), Eg.shape)
        if dgs[i] > 0.85 * dgs[-1] and dgs[-1] < V3.DG_CAP - 1e-9:
            new = list(np.round(np.arange(dgs[-1] + SG, min(dgs[-1] + 2.0, V3.DG_CAP) + 1e-9, SG), 6))
            Eg = np.concatenate([Eg, V3._grid_energy(sims, kind, r, new, dbs)], 0)
            dgs += new
        elif dbs[j] > 0.85 * dbs[-1] and dbs[-1] + SB < cap:
            new = list(np.round(np.arange(dbs[-1] + SB, min(dbs[-1] + 0.5, cap) + 1e-9, SB), 6))
            Eg = np.concatenate([Eg, V3._grid_energy(sims, kind, r, dgs, new)], 1)
            dbs += new
        else:
            break
        n_grid = Eg.size
    interior = bool(1 <= i and dgs[i] <= 0.85 * dgs[-1] and 1 <= j and dbs[j] <= 0.85 * dbs[-1])
    g, b = float(dgs[i]), float(dbs[j])
    e = float(Eg[i, j])
    for (sg, sb, k) in ((0.05, 0.025, 3), (0.01, 0.005, 2)):
        fg = np.round(g + sg * np.arange(-k, k + 1), 6)
        fb = np.round(b + sb * np.arange(-k, k + 1), 6)
        fg, fb = fg[fg > 0], fb[(fb > 0) & (fb <= cap)]
        Ef = V3._grid_energy(sims, kind, r, fg, fb)
        n_grid += Ef.size
        a, c = np.unravel_index(Ef.argmin(), Ef.shape)
        g, b, e = float(fg[a]), float(fb[c]), float(Ef[a, c])
    return dict(dg=g, db=b, e_rel=e, coarse_dg=float(dgs[i]), coarse_db=float(dbs[j]), coarse_e_rel=float(Eg[i, j]),
                dg_range=[float(dgs[0]), float(dgs[-1])], db_range=[float(dbs[0]), float(dbs[-1])], dg_step=SG, db_step=SB,
                interior=interior, n_grid=int(n_grid), search="c2f-ext (0.2x0.1 + extension, 7x7 0.05x0.025, 5x5 0.01x0.005)")


def strip_profile(e):
    return {k: v for k, v in e.items() if not k.startswith("profile")}
