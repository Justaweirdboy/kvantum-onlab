"""Legkisebb spektralis res az adiabatikus uton H(s) = (1-s) H_M + s H_C az ervenyes (one-hot) alterben (3^p allapot).

H_M = -sum_regiszter sum_el (XX+YY) a 3-szogon: regiszterenkent -2*(J-I) a one-hot szektorban (alapallapot: egyenletes, E=-4/regiszter).
H_C = koltseg / scale_of(inst) (ugyanaz a normalas, mint a QAOA-ban).
Res: lasd min_gap docstring: s<=0.9: E1-E0, s>=0.9: E[n]-E[n-1] (n = optimumok szama, szimmetrikus peldanynal palyaszam).
  a n legalacsonyabb szint s->1-ben az optimum-sokasagba megy, az n-edik (0-tol szamolt) az elso, ami nem. Igy a degeneralt
  optimum nem ad hamis nulla resot. Minimum: durva s-racs + finomitas.
"""
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spl

import nz_common as Z

T3 = np.ones((3, 3)) - np.eye(3)


def hm_sparse(p):
    mats = []
    for k in range(p):
        left = sp.identity(3 ** k, format="csr")
        right = sp.identity(3 ** (p - 1 - k), format="csr")
        mats.append(sp.kron(sp.kron(left, sp.csr_matrix(-2.0 * T3)), right, format="csr"))
    return sum(mats[1:], mats[0]).tocsr()


_HM = {}


def hm(p):
    if p not in _HM:
        _HM[p] = hm_sparse(p)
    return _HM[p]


def sym_basis(p):
    """Ortonormalt bazis a csatornacsere-szimmetrikus szektorhoz (oszlopok: (|x>+|sx>)/sqrt2 vagy |x>, ha fix)."""
    sig = Z.swap_perm(p)
    N = 3 ** p
    rep = np.flatnonzero(np.arange(N) <= sig)
    rows, cols, vals = [], [], []
    for j, x in enumerate(rep):
        if sig[x] == x:
            rows.append(x); cols.append(j); vals.append(1.0)
        else:
            rows += [x, sig[x]]; cols += [j, j]; vals += [2 ** -0.5, 2 ** -0.5]
    return sp.csr_matrix((vals, (rows, cols)), shape=(N, len(rep))), sig, rep


def eig_low(H, k):
    n = H.shape[0]
    if n <= 800:
        w = sla.eigvalsh(H.toarray() if sp.issparse(H) else H, subset_by_index=[0, min(k, n - 1)])
        return np.sort(w)
    kk = min(k + 1, n - 2)
    w = spl.eigsh(H, k=kk, which="SA", tol=1e-10, ncv=min(n - 1, max(2 * kk + 20, 40)), return_eigenvectors=False)
    return np.sort(w)


def min_gap(inst):
    """Res: s<=0.9-en E1-E0 (gap_int); s>=0.9-en E[n]-E[n-1] (gap_end; n = az optimumok szama, igy a degeneralt optimum nem ad
    hamis nullat; n=1-nel a ketto azonos); gap_min = a ketto minimuma; gap_cost = g(1) (klasszikus koltsegres / scale); gap_mid: s in [0.2,0.8]."""
    p = inst["p"]
    C = Z.cost_tensor(inst).ravel()
    scale = Z.S.scale_of(inst)
    Cn = C / scale
    is_opt = C <= C.min() + Z.TOL
    sig = Z.swap_perm(p)
    sym = bool(np.allclose(C, C[sig], atol=Z.TOL, rtol=0))
    HM = hm(p)
    if sym:
        B, _, rep = sym_basis(p)
        Hm_ = (B.T @ HM @ B).tocsr()
        Hc_ = sp.diags(np.asarray((B.T @ sp.diags(Cn) @ B).diagonal()).ravel())
        n_man = int(len({min(i, int(sig[i])) for i in np.flatnonzero(is_opt)}))
    else:
        Hm_, Hc_ = HM, sp.diags(Cn)
        n_man = int(is_opt.sum())

    def g(s):
        H = ((1 - s) * Hm_ + s * Hc_).tocsr()
        w = eig_low(H, n_man + 1)
        return float(w[1] - w[0]), float(w[n_man] - w[n_man - 1])

    cache = {}

    def gc(s):
        s = round(float(s), 6)
        if s not in cache:
            cache[s] = g(s)
        return cache[s]

    coarse = [round(0.04 * i, 6) for i in range(1, 23)]          # 0.04 .. 0.88
    endr = [round(0.9 + 0.01 * i, 6) for i in range(11)]         # 0.90 .. 1.00
    for s in coarse + endr:
        gc(s)
    ints = [s for s in cache if s <= 0.9]
    j = min(ints, key=lambda s: cache[s][0])
    for s in np.linspace(max(j - 0.04, 0.02), min(j + 0.04, 0.9), 9):
        gc(s)
    ints = [s for s in cache if s <= 0.9]
    si = min(ints, key=lambda s: cache[s][0])
    ends = [s for s in cache if s >= 0.9]
    se = min(ends, key=lambda s: cache[s][1])
    gap_int, gap_end = cache[si][0], cache[se][1]
    gmid = min(cache[s][0] for s in cache if 0.2 <= s <= 0.8)
    s_min, gap_min = (si, gap_int) if gap_int <= gap_end else (se, gap_end)
    return dict(gap_min=gap_min, s_min=s_min, gap_int=gap_int, s_int=si, gap_end=gap_end, s_end=se, gap_cost=cache[1.0][1], gap_mid=gmid,
                n_man=n_man, sym=sym)


if __name__ == "__main__":
    Z.low_priority()
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    inst = Z.make_point(p, 5000, 0.5, 1.0)
    t = time.time(); r = min_gap(inst); print(p, "asym", time.time() - t, r)
    inst = Z.make_point(p, 5000, 0.5, 0.0)
    t = time.time(); r = min_gap(inst); print(p, "sym", time.time() - t, r)
