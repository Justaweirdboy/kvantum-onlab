"""Shared helpers for the ideas_science feasibility checks. Read-only use of the project code (d2d_v2 / d2d_v3)."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = os.environ.get("IDEAS_THREADS", "4")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import d2d_qaoa as D
import d2d_v2 as V
import d2d_v3 as V3
V3.set_low_priority()

# fixed ramps chosen on the 12-qubit selection set (eredmenyek_v3.md, section 3), sequential ring mixer
RAMP_SEQ = {1: (1.81, 0.300), 2: (1.79, 0.255), 3: (2.01, 0.235), 4: (2.12, 0.215), 5: (2.18, 0.200),
            6: (2.26, 0.190), 8: (2.33, 0.180), 12: (2.27, 0.170)}


def cost_tensor(inst):
    """Costs of all (m+1)^p assignments, C order = itertools.product order (pair 0 is the slowest axis)."""
    p, m = inst["p"], inst["m"]
    s = m + 1
    beta, gamma = inst["beta"], inst["gamma"]
    c = np.zeros((s,) * p)
    for k in range(p):
        sh = [1] * p; sh[k] = s
        g = np.zeros(s); g[m] = gamma[k]
        c = c + g.reshape(sh)
        for l in range(p):
            if l != k:
                M = np.zeros((s, s))
                for j in range(m):
                    M[j, j] = beta[k, l, j]
                sh2 = [1] * p; sh2[k] = s; sh2[l] = s
                c = c + (M if k < l else M.T).reshape(sh2)
    return c


def scale_of(inst):
    const, h, Q = D.build_qubo(inst, False)
    _, hz, J = D.to_ising(const, h, Q)
    return max(np.abs(hz).max(), max((abs(v) for v in J.values()), default=0.0))


def ls_table(C):
    """Best-improvement 1-opt (same move order and strict tie rule as d2d_v2.local_search) from EVERY start.
    Returns final[idx] = index of the local minimum reached, and steps[idx]."""
    p, s = C.ndim, C.shape[0]
    N = C.size
    idx = np.arange(N).reshape(C.shape)
    best = C.copy()
    nxt = idx.copy()
    strides = [s ** (p - 1 - k) for k in range(p)]
    for k in range(p):
        ak = np.arange(s).reshape([s if a == k else 1 for a in range(p)])
        for j in range(s):
            cand = np.broadcast_to(np.take(C, [j], axis=k), C.shape)
            tgt = idx + (j - ak) * strides[k]
            upd = cand < best - 1e-12
            best = np.where(upd, cand, best)
            nxt = np.where(upd, tgt, nxt)
    nxt = nxt.ravel()
    final = nxt.copy()
    steps = (nxt != np.arange(N)).astype(np.int64)
    while True:
        f2 = nxt[final]
        moved = f2 != final
        if not moved.any():
            break
        steps += moved
        final = f2
    return final, steps


def mixer_matrix(s, beta, kind):
    """One-register mixer in the one-excitation basis, v3 sign (W state = ground state of H_M)."""
    if kind == "seq":
        Mx = np.eye(s, dtype=complex)
        for a, b in D.ring_edges(s):
            E = np.eye(s, dtype=complex)
            E[a, a] = E[b, b] = math.cos(2 * beta)
            E[a, b] = E[b, a] = 1j * math.sin(2 * beta)
            Mx = E @ Mx
        return Mx
    H1 = np.zeros((s, s))
    if kind == "ring":
        for a, b in D.ring_edges(s):
            H1[a, b] += 2; H1[b, a] += 2
    elif kind == "complete":
        H1 = 2.0 * (np.ones((s, s)) - np.eye(s))
    else:
        raise ValueError(kind)
    ev, evec = np.linalg.eigh(H1)
    return (evec * np.exp(1j * beta * ev)) @ evec.T


def qaoa_probs(C, scale, gammas, betas, kind="seq"):
    p, s = C.ndim, C.shape[0]
    psi = np.full(C.shape, 1 / math.sqrt(C.size), dtype=complex)
    cn = C / scale
    for g, b in zip(gammas, betas):
        psi = psi * np.exp(-1j * g * cn)
        Mx = mixer_matrix(s, b, kind)
        for ax in range(p):
            psi = np.moveaxis(np.tensordot(Mx, psi, axes=([1], [ax])), 0, ax)
    return (psi.real ** 2 + psi.imag ** 2).ravel()


def ramp(dg, db, r):
    ls = (np.arange(1, r + 1) - 0.5) / r
    return dg * ls, db * (1 - ls)


def greedy_opt(inst, opt):
    return D.assign_cost(inst, D.greedy_assign(inst)) == opt
