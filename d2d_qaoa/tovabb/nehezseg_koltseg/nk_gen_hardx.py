"""A nehez csalad (hullam2/nehezseg, d2d-reject-hard-v1) kiterjesztese p > 12-re: 'hardx'.

Azonos a csaladdal: beta = nehezseg_gen.make_beta(p, seed) (= d2d_v2.make_instance_v2 beta-ja), kozos gamma, amelynel az optimum
pontosan T(p) = nehezseg_gen.target_refusals(p) parat utasit el, a hull-szakasz kozepen; seed-ek a seed_start(p)-tol novekvo sorrendben.
Elteres: (1) az E[r] (legolcsobb interferencia r elutasitassal) also konvex burkat nem kimerito felsorolas, hanem parametrikus
hull-seta adja (Eisner-Severance): a gamma = g kozos ertekkel a teljes feladatot tabuval oldjuk meg (legjobb R futasbol), es a
megtalalt (r, I) pontokbol epitjuk a burok T(p) koruli darabjat; (2) az F1-F3 szurok (egyedi optimum, trivialis alapvonalak,
1-opt-medence) kimaradnak, mert kimerito felsorolast igenyelnek; csak azt koveteljuk meg, hogy T(p) burok-csucs legyen.
A gamma ezert heurisztikus; az ILP (nk_ilp.py) igazolja, hogy az optimum valoban T(p) parat utasit el.

Ellenorzes (--validate): a peldanykeszlet p = 10, 12 peldanyain a seta ugyanazt a gamma-t adja-e, mint a kimerito kalibralas.
Hasznalat: python nk_gen_hardx.py --validate ; python nk_gen_hardx.py --gen 14,16,20,24,28,32,36,40 --n 10
"""
import argparse
import math

import numpy as np

import nk_common as K
import nehezseg_gen as G

R_RUNS, L_ITERS = 32, 1500
EPS = 1e-7


def _inst(beta, g):
    p = beta.shape[0]
    return K._finish(dict(family="hardx", name="tmp", seed=-1, beta=beta, gamma=np.full(p, float(g))))


class Walker:
    def __init__(self, beta, seed):
        self.beta = beta
        self.p = beta.shape[0]
        self.rng = np.random.default_rng([seed, 77])
        self.best_I = {}           # r -> legkisebb talalt interferencia
        self.n_solve = 0

    def solve(self, g):
        inst = _inst(self.beta, g)
        best, _, A = K.tabu_runs(inst, R_RUNS, L_ITERS, self.rng)
        self.n_solve += 1
        r_all = (A == K.M).sum(1)
        I_all = np.rint(best - g * r_all)          # W egesz -> az interferencia egesz
        for r, I in zip(r_all, I_all):
            r = int(r)
            if I < self.best_I.get(r, math.inf) - EPS:
                self.best_I[r] = float(I)
        i = int(np.argmin(best))
        return int(r_all[i]), float(I_all[i])


def calibrate(beta, seed, t):
    """Visszaad: (gamma, info) vagy (None, info), ha T nem burok-csucs (a megtalalt pontok szerint)."""
    W = beta + beta.transpose(1, 0, 2)
    wk = Walker(beta, seed)
    Ibar = float((W.sum(2).sum(1) / K.M).mean())
    # 1) zarojelezes: g_lo -> r > t, g_hi -> r < t
    g = 0.25 * Ibar
    P1 = P2 = None
    for _ in range(40):
        r, I = wk.solve(g)
        if r > t:
            P1 = (r, I)
            g *= 1.6
        elif r < t:
            P2 = (r, I)
            g /= 1.6
        else:
            break
        if P1 is not None and P2 is not None:
            break
    Pt = (r, I) if r == t else None
    # ha t-t mar elsore eltaltuk, meg kellenek a szomszedok: kis/nagy g
    if Pt is not None:
        gg = g
        while P1 is None:
            gg /= 1.6
            r, I = wk.solve(gg)
            if r > t:
                P1 = (r, I)
        gg = g
        while P2 is None:
            gg *= 1.6
            r, I = wk.solve(gg)
            if r < t:
                P2 = (r, I)
    # 2) seta P1 (r > t) es P2 (r < t) kozott, amig t-t meg nem talaljuk vagy szomszedosak
    for _ in range(60):
        if Pt is not None:
            break
        g = (P2[1] - P1[1]) / (P1[0] - P2[0])
        r, I = wk.solve(g)
        if I + g * r < P1[1] + g * P1[0] - EPS:
            if r > t:
                P1 = (r, I)
            elif r < t:
                P2 = (r, I)
            else:
                Pt = (r, I)
        else:
            return None, dict(reason="t nem burok-csucs", P1=P1, P2=P2, n_solve=wk.n_solve)
    # 3) szomszedos csucsok Pt-tol felfele (r > t) es lefele (r < t)
    for side in (1, 2):
        for _ in range(60):
            Q = P1 if side == 1 else P2
            g = (Pt[1] - Q[1]) / (Q[0] - Pt[0])           # a ket pont azonos osszkoltsegu ennel a g-nel
            r, I = wk.solve(g)
            if I + g * r < Pt[1] + g * Pt[0] - EPS:
                if r == t:
                    Pt = (r, I)
                elif r > t:
                    P1 = (r, I)
                else:
                    P2 = (r, I)
            else:
                break
    # a legjobb talalt I-kkel is igazitva (a futasok mellektermekei)
    Pt = (t, min(Pt[1], wk.best_I.get(t, math.inf)))
    P1 = (P1[0], min(P1[1], wk.best_I.get(P1[0], math.inf)))
    P2 = (P2[0], min(P2[1], wk.best_I.get(P2[0], math.inf)))
    lo = (Pt[1] - P1[1]) / (P1[0] - Pt[0])
    hi = (P2[1] - Pt[1]) / (Pt[0] - P2[0])
    # konvexitas a talalt pontokkal: t burok-csucs-e
    pts = sorted(wk.best_I.items())
    for r, I in pts:
        if r != t and I + 0.5 * (lo + hi) * r < Pt[1] + 0.5 * (lo + hi) * t - EPS:
            return None, dict(reason="egy talalt pont a t-csucs ala esik", r=r, n_solve=wk.n_solve)
    if not hi > lo + EPS:
        return None, dict(reason="ures gamma-szakasz", lo=lo, hi=hi, n_solve=wk.n_solve)
    gam = 0.5 * (lo + hi)
    # 4) ellenorzes erosebb keresessel
    inst = _inst(beta, gam)
    best, _, A = K.tabu_runs(inst, 64, 3 * L_ITERS, wk.rng)
    i = int(np.argmin(best))
    r_v = int((A[i] == K.M).sum())
    info = dict(lo=lo, hi=hi, P1=P1, Pt=Pt, P2=P2, n_solve=wk.n_solve, verify_r=r_v, verify_cost=float(best[i]),
                best_known_assign=A[i].tolist())
    if r_v != t:
        return None, dict(info, reason="az ellenorzo kereses mas elutasitasszamot ad")
    return gam, info


def gen(p, n):
    t = G.target_refusals(p)
    s0 = G.seed_start(p)
    out, tries = [], 0
    while len(out) < n and tries < 200:
        seed = s0 + tries
        tries += 1
        beta, _, _ = G.make_beta(p, seed)
        gam, info = calibrate(beta, seed, t)
        K.log(f"p={p} seed={seed} t={t}: gamma={gam} {info.get('reason', '')} solves={info.get('n_solve')}")
        if gam is not None:
            out.append(dict(name=f"hardx_p{p:02d}_i{len(out):02d}", p=p, seed=seed, t_target=t, gamma_common=gam, calib=info,
                            tries=tries))
    return out


def validate():
    """A peldanykeszlet p = 8, 10, 12 elso 5 peldanyan a tarolt (kimerito) gamma-val vetjuk ossze."""
    res = []
    for p in (8, 10, 12):
        for i in range(5):
            inst = K.inst_hard(p, i)
            gam, info = calibrate(inst["beta"], inst["seed"], inst["t_target"])
            ref = float(inst["gamma"][0])
            res.append(dict(p=p, i=i, ref=ref, walk=gam, n_solve=info.get("n_solve"), reason=info.get("reason")))
            K.log(f"validate p={p} i={i}: kimerito {ref:.6f}  seta {gam}  ({info.get('n_solve')} megoldas)")
    ok = all(r["walk"] is not None and abs(r["walk"] - r["ref"]) < 1e-6 for r in res)
    K.log("VALIDALAS", "OK" if ok else "ELTERES")
    return res, ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--gen", type=str, default="")
    ap.add_argument("--n", type=int, default=10)
    a = ap.parse_args()
    if a.validate:
        res, ok = validate()
        K.save_json(K.HERE + "/hardx_validate.json", dict(rows=res, ok=ok))
    if a.gen:
        data = K.load_json(K.HARDX_FILE, {})
        for p in [int(v) for v in a.gen.split(",")]:
            if str(p) in data and len(data[str(p)]) >= a.n:
                continue
            data[str(p)] = gen(p, a.n)
            K.save_json(K.HARDX_FILE, data)
