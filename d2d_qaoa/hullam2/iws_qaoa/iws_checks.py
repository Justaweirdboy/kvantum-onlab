"""A megvalositas ellenorzesei (kimenet: checks.json). Futtatas: python iws_checks.py"""
import json
import os
import time

import numpy as np
from scipy.linalg import expm

import iws_lib as L
from iws_lib import S, V, D

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(1)
out = {}

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2, dtype=complex)


def Rz(a):
    return expm(-1j * a / 2 * Z)


def Uxy(b):  # R_XX(-b) R_YY(-b) = exp(+i b/2 (XX+YY))
    return expm(1j * b / 2 * (np.kron(X, X) + np.kron(Y, Y)))


# ---- 1. Prop. 2 / Appendix C kor: exp(-i b H_ij(q)) = (Rz(phi1) x I) U_XY(phi2) (I x Rz(-phi1))
# 2 qubites bazis |q1 q2>, a blokk bazisa (e_i, e_j) = (|10>, |01>) vagy (|01>,|10>): mindket hozzarendelest es mindket
# qubit-sorrendet megprobaljuk, es a tanult konvencio az, amelyik egyezik.
def H4(q, order):
    B = L.block(q)
    H = np.zeros((4, 4))
    # |q1 q2> index = 2*q1 + q2 ; |01> = 1, |10> = 2
    ei, ej = (2, 1) if order == "i=10" else (1, 2)
    idx = [ei, ej]
    for a in range(2):
        for b_ in range(2):
            H[idx[a], idx[b_]] = B[a, b_]
    return H


res = []
for order in ("i=10", "i=01"):
    for sgn in (+1, -1):
        for swap in (False, True):
            err = 0
            for _ in range(20):
                q = rng.uniform(0.05, 0.95)
                b = rng.uniform(0.05, 1.5)
                phi1 = np.arctan2((1 - 2 * q) * np.sin(b), np.cos(b))
                phi2 = np.arcsin(2 * np.sqrt(q * (1 - q)) * np.sin(b))
                phi1 *= sgn
                A = np.kron(Rz(phi1), I2) @ Uxy(phi2) @ np.kron(I2, Rz(-phi1))
                if swap:
                    A = np.kron(I2, Rz(phi1)) @ Uxy(phi2) @ np.kron(Rz(-phi1), I2)
                err = max(err, np.abs(A - expm(-1j * b * H4(q, order))).max())
            res.append(dict(order=order, sign=sgn, rz_on_second=swap, max_err=float(err)))
out["prop2"] = res
good = [r for r in res if r["max_err"] < 1e-9]
print("Prop.2 egyezo konvenciok:", good)

# ---- 2. alapallapot: H_P (Eq. 12), nem skalazott es skalazott
rows = []
for scaled in (False, True):
    worst_e, worst_ov, min_gap = 0, 1, 9
    for _ in range(500):
        P = rng.dirichlet(np.ones(3)) * 0.8 + 0.2 / 3
        H = L.H_P(P, scaled)
        w, v = np.linalg.eigh(H)
        g = v[:, 0] * np.sign(v[:, 0].sum())
        worst_e = max(worst_e, abs(w[0] + 1))
        worst_ov = min(worst_ov, abs(g @ L.W_P(P)))
        min_gap = min(min_gap, w[1] - w[0])
    rows.append(dict(scaled=scaled, max_abs_E0_plus_1=float(worst_e), min_overlap=float(worst_ov), min_gap=float(min_gap)))
out["ground"] = rows
print("alapallapot:", rows)

# ---- 3. nulla torzitas -> projekt keverője / kezdoallapotja / egesz evolucio
p0 = np.full((3,), 1 / 3)
ramp_sc = json.load(open(os.path.join(L.PROJ, "results_scale", "scale_m2.json")))["ramps"]
dev = []
for b in (0.05, 0.2, 0.31):
    M1 = L.edge_unitaries(p0, b, True)
    M0 = S.Sim.mixer(S.Sim.__new__(S.Sim), b) if False else None
    sim_tmp = S.Sim(V.make_instance_v2(4, 2, 2000))
    M0 = sim_tmp.mixer(b)
    dev.append(float(np.abs(M1 - M0).max()))
out["zero_bias_mixer_maxdiff"] = max(dev)

inst = V.make_instance_v2(4, 2, 2000)
sim = L.WSim(inst)
Pu = np.full((4, 3), 1 / 3)
ev = []
for r in (1, 3, 12):
    dg, db = ramp_sc[str(r)]["dg"], ramp_sc[str(r)]["db"]
    a = sim.probs(dg, db, r)
    for scaled in (False, True):
        bb = L.WSim.probs_ws(sim, Pu, dg, db, r, scaled)
        ev.append(dict(r=r, scaled=scaled, maxdiff=float(np.abs(a - bb).max())))
out["zero_bias_evolution"] = ev
st = sim.init_state(Pu)
out["zero_bias_start_maxdiff"] = float(np.abs(st - 1 / np.sqrt(sim.N)).max())
print("0-torzitas: keverő", out["zero_bias_mixer_maxdiff"], "evolucio", ev, "start", out["zero_bias_start_maxdiff"])

# ---- 4. a soros unitér nem tartja meg W_P-t (egyenletesre sem): atfedes 1 regiszteren
fid = []
for name, P in (("egyenletes", np.full(3, 1 / 3)), ("torzitott (0.8,0.1,0.1)", np.array([0.8, 0.1, 0.1])), ("(0.1,0.1,0.8)", np.array([0.1, 0.1, 0.8]))):
    for scaled in (False, True):
        for b in (0.1, 0.3):
            M = L.edge_unitaries(P, b, scaled)
            w = L.W_P(P).astype(complex)
            fid.append(dict(P=name, scaled=scaled, b=b, overlap_sq=float(abs(np.vdot(w, M @ w)) ** 2)))
# pontos (osszeg) exponencialis: W_P sajatallapot
ex = []
for P in (np.full(3, 1 / 3), np.array([0.8, 0.1, 0.1])):
    for scaled in (False, True):
        U = expm(-1j * 0.3 * 2 * L.H_P(P, scaled))
        w = L.W_P(P)
        ex.append(dict(P=P.tolist(), scaled=scaled, overlap_sq=float(abs(w @ U @ w) ** 2)))
out["seq_overlap"] = fid
out["sum_exp_overlap"] = ex
print("soros atfedes:", fid)
print("osszeg-exp atfedes:", ex)

# ---- 5. a ramp-ellenorzes a p=4 instances.json teszteken (v3 es scale rampa) 14.53% ?
idata = json.load(open(os.path.join(L.PROJ, "results_v3", "instances.json")))
tests = [d for d in idata["instances"] if d["p"] == 4 and d["m"] == 2 and d["role"] == "test"]
v3sel = json.load(open(os.path.join(L.PROJ, "results_v3", "ramp_selection.json")))["entries"]
chk = {}
for name, getr in (("scale", lambda r: ramp_sc[str(r)]), ("v3", lambda r: v3sel[f"cp_seq|4,2|{r}"])):
    e = getr(3)
    q = []
    for d in tests:
        s_ = L.WSim(V.inst_from_json(d))
        q.append(float(s_.probs(e["dg"], e["db"], 3)[s_.is_opt].sum()))
    chk[name] = dict(dg=e["dg"], db=e["db"], n=len(q), mean_popt_r3=float(np.mean(q)))
out["ramp_check_p4_tests"] = chk
print("rampa-ellenorzes:", chk)

# ---- 6. 0. iteracio = scale_m2.json q3 / q12 (p=6, 8 magok 2000..2004)
sc = json.load(open(os.path.join(L.PROJ, "results_scale", "scale_m2.json")))["rows"]
cmp_ = []
for p in (6, 8):
    for sd in (2000, 2001, 2002):
        s_ = L.WSim(V.make_instance_v2(p, 2, sd))
        for r in (3, 12):
            e = ramp_sc[str(r)]
            pr = L.WSim.probs_ws(s_, np.full((p, 3), 1 / 3), e["dg"], e["db"], r, True)
            cmp_.append(dict(p=p, seed=sd, r=r, mine=float(pr[s_.is_opt].sum()), stored=sc[f"{p}|{sd}"][f"q{r}"]))
out["iter0_vs_scale_json"] = cmp_
print("iter0 vs json maxdiff:", max(abs(c["mine"] - c["stored"]) for c in cmp_))

# ---- 7. idozites p=12
t0 = time.time()
s12 = L.WSim(V.make_instance_v2(12, 2, 2000))
out["build_p12_s"] = time.time() - t0
P12 = L.P_from_assignment(np.zeros(12, int), 0.2)
for r in (3, 12):
    e = ramp_sc[str(r)]
    t0 = time.time()
    pr = s12.probs_ws(P12, e["dg"], e["db"], r, True)
    out[f"evolve_p12_r{r}_s"] = time.time() - t0
print("p=12 ido:", {k: v for k, v in out.items() if "p12" in k})

json.dump(out, open(os.path.join(HERE, "checks.json"), "w"), indent=1)
