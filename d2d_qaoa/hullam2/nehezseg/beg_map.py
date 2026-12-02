"""A D2D-koltseg -> spin-1 (Blume-Emery-Griffiths) lekepezes egzakt egyutthatoi, ellenorzes az all_costs ellen.

s = +1 (1. csatorna), -1 (2. csatorna), 0 (elutasitas). all_costs-ban a kod: 0, 1, 2(=m, elutasitas).
Projektorok: P+ = (s^2+s)/2, P- = (s^2-s)/2, P0 = 1-s^2. B^j_kl = beta[k,l,j] + beta[l,k,j].
Par {k,l} koltsege: B^0 P+_k P+_l + B^1 P-_k P-_l
  = (B^0+B^1)/4 (s_k s_l + s_k^2 s_l^2) + (B^0-B^1)/4 (s_k^2 s_l + s_k s_l^2).
H = sum_{k<l} [J s_k s_l + K s_k^2 s_l^2 + A (s_k^2 s_l + s_k s_l^2)] + sum_k Delta_k (1 - s_k^2)
J = K = (B^0+B^1)/4,  A = (B^0-B^1)/4,  Delta_k = gamma_k.
"""
import json
import os

import numpy as np

import nz_common as Z


def beg_coeffs(inst):
    beta, gamma = inst["beta"], np.asarray(inst["gamma"], dtype=float)
    B = beta + beta.transpose(1, 0, 2)                       # (p,p,m), szimmetrikus k<->l
    J = (B[:, :, 0] + B[:, :, 1]) / 4
    K = J.copy()
    A = (B[:, :, 0] - B[:, :, 1]) / 4
    return J, K, A, gamma


def beg_energy(inst, Aall):
    """Energia minden hozzarendelesre (Aall: kodok 0,1,2) a BEG-alakbol."""
    J, K, A, Dl = beg_coeffs(inst)
    s = np.where(Aall == 0, 1.0, np.where(Aall == 1, -1.0, 0.0))
    p = inst["p"]
    E = np.zeros(len(Aall))
    for k in range(p):
        E += Dl[k] * (1 - s[:, k] ** 2)
        for l in range(k + 1, p):
            sk, sl = s[:, k], s[:, l]
            E += J[k, l] * sk * sl + K[k, l] * sk ** 2 * sl ** 2 + A[k, l] * (sk ** 2 * sl + sk * sl ** 2)
    return E


def check(n=24):
    rows = []
    for i in range(n):
        p = 3 + i % 5                                        # 3..7
        seed = 5000 + i
        base = Z.base_instance(p, seed)
        lam = [1.0, 0.0, 0.5, 1.0][i % 4]
        x = [None, 0.3, 0.1, 1.5][i % 4]
        inst = Z.with_asym(base, lam)
        if x is not None:
            Ibar = Z.tot_interference(base).mean()
            inst = Z.with_gamma(inst, x * Ibar * base["gamma"] / 20.0)
        A = Z.V.all_assignments(p, 2)
        ref = Z.V.all_costs(inst, A)
        beg = beg_energy(inst, A)
        # kulso kontroll: a nyers D.assign_cost is
        spot = np.random.default_rng(i).integers(0, len(A), 30)
        ac = np.array([Z.D.assign_cost(inst, list(A[j])) for j in spot])
        rows.append(dict(i=i, p=p, seed=seed, lam=lam, x=x, max_dev_all_costs=float(np.abs(ref - beg).max()),
                         max_dev_assign_cost_spot=float(np.abs(ac - ref[spot]).max()),
                         max_abs_JminusK=float(np.abs(beg_coeffs(inst)[0] - beg_coeffs(inst)[1]).max()),
                         n_states=len(A)))
    out = dict(n=n, max_dev=max(r["max_dev_all_costs"] for r in rows), rows=rows)
    with open(os.path.join(Z.HERE, "leképezés_ellenorzes.json".replace("é", "e").replace("ő", "o")), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    return out


if __name__ == "__main__":
    o = check()
    print("peldany:", o["n"], " max |BEG - all_costs| =", o["max_dev"])
    for r in o["rows"][:6]:
        print(r)
