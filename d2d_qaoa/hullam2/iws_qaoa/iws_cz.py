"""CZ-koltseg: illesztett (melegindított) XY-keverő vs a projekt keverője, ring12-n (cz_lib helyi fordítás, semmi nem megy ki).
Az IWS logikai áramkört a Sim valószínűségeihez hasonlítja (helyesség), majd lefordítja a cz_lib.best_of-fal.
Futtatás: python iws_cz.py  -> cz.json"""
import json
import os
import sys
import time

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(r"C:\Users\Laszlo\kvantum-onlab\d2d_qaoa", "hullam1", "cz_ido"))
import numpy as np  # noqa: E402
from qiskit import QuantumCircuit  # noqa: E402
from qiskit.quantum_info import Statevector  # noqa: E402

import cz_lib as Z  # noqa: E402   (a common.py chdir-el a projektmappaba; csak olvas)
from cz_lib import D, W3, V  # noqa: E402

os.chdir(HERE)
sys.path.insert(0, HERE)
import iws_lib as L  # noqa: E402

W3.set_low_priority()
RING = L.EDGES


def edge_gate(qc, qi, qj, q, theta, scaled=True):
    """exp(-i theta Hs_ij(q)) az egy-gerjesztesu alteren (Prop. 2 + III.2.3 fazis). qi = i opcio qubitje.
    Konvencio (iws_checks: a Prop.2-vel egyezo valtozat): Rz(phi1) a j-qubiten... a kodban keresessel valasztjuk, lasd _pick."""
    s = 2.0 * np.sqrt(q * (1 - q)) if scaled else 1.0
    b = theta / s
    phi1 = float(np.arctan2((1 - 2 * q) * np.sin(b), np.cos(b)))
    phi2 = float(np.arcsin(2 * np.sqrt(q * (1 - q)) * np.sin(b)))
    # (i = |01>-es konvencio a cikk szerint: i = a MASODIK qubit, j = az ELSO) -> qubit-sorrendben (j, i) = (elso, masodik)
    qc.rz(-phi1, qi)                  # (I x Rz(-phi1)) eloszor, aztan U_XY, aztan (Rz(phi1) x I)
    qc.rxx(-phi2, qi, qj)
    qc.ryy(-phi2, qi, qj)
    qc.rz(phi1, qj)
    if scaled:
        ph = theta * (1 - 1 / s)
        qc.p(ph, qi)
        qc.p(ph, qj)


def biased_w(qc, qs, P):
    """sum_j sqrt(P_j)|e_j>: a w_state() altalanositasa (cry + cx lanc)."""
    qc.x(qs[0])
    rem = 1.0
    for i in range(len(qs) - 1):
        qc.cry(2 * np.arccos(np.sqrt(P[i] / rem)), qs[i], qs[i + 1])
        qc.cx(qs[i + 1], qs[i])
        rem -= P[i]


def logical_iws(mdl, x, Ps, scaled=True, parts="WCM"):
    p, m, n = mdl["p"], mdl["m"], mdl["n"]
    r = len(x) // 2
    qc = QuantumCircuit(n)
    if "W" in parts:
        for k in range(p):
            biased_w(qc, [D.qidx(m, k, j) for j in range(m + 1)], Ps[k])
    terms = Z.zz_terms(mdl)
    for l in range(r):
        if "C" in parts:
            g = float(x[l])
            for i, c in enumerate(mdl["hz_n"]):
                if abs(c) > 1e-12:
                    qc.rz(2 * g * c, i)
            for (a, b, c) in terms:
                qc.rzz(2 * g * c, a, b)
        if "M" in parts:
            b_ = float(x[r + l])
            for k in range(p):
                for (a, c) in RING:
                    q = Ps[k][a] / (Ps[k][a] + Ps[k][c])
                    edge_gate(qc, D.qidx(m, k, a), D.qidx(m, k, c), q, 2 * b_, scaled)
    return qc


def main():
    out = {}
    seed = 1013
    inst = V.inst_from_json([d for d in Z.TESTS if d["seed"] == seed][0])
    mdl = D.build_model(inst, "cp")
    r = 3
    x = Z.xr(r)
    p, m = mdl["p"], mdl["m"]
    rng = np.random.default_rng(5)
    Pb = L.P_from_assignment(rng.integers(0, 3, p), 0.2)          # torzitott, (0.8,0.1,0.1)-tipusu
    Pu = np.full((p, 3), 1 / 3)

    # ---- helyesseg: a logikai IWS-aramkor valoszinusegei = a szimulator valoszinusegei (feasible-szektor)
    sim = L.WSim(inst)
    sec = Z.sector_states(p, m)
    ramp = dict(dg=None)
    chk = {}
    for name, P in (("egyenletes", Pu), ("torzitott", Pb)):
        for scaled in (True, False):
            qc = logical_iws(mdl, x, P, scaled)
            sv = Statevector.from_int(0, 2 ** mdl["n"]).evolve(qc)
            pr_c = np.abs(np.asarray(sv.data)[sec]) ** 2
            # a Sim sorrendje: itertools.product(range(s), repeat=p) = a sector_states sorrendje; a ramp ugyanaz (x = [g..., b...])
            g = x[:r]
            b = x[r:]
            # a CP3 x-parametrizalasa: g_l = dg*(l-1/2)/r (a projekt skalazasaval: C/scale); a Sim-et ugyanazzal a schedule-lal futtatjuk:
            psi = sim.init_state(P)
            for l in range(r):
                psi = psi * np.exp(-1j * g[l] * sim.cu)[sim.cinv]
                psi = sim._mix_ws(psi, P, float(b[l]), scaled)
            pr_s = np.abs(psi) ** 2
            chk[f"{name}|scaled={scaled}"] = float(np.abs(pr_c - pr_s).max())
    out["circuit_vs_sim_maxdiff"] = chk
    print("aramkor vs szimulator:", chk, flush=True)

    # ---- CZ szamok
    NS = 4
    seeds = Z.SEEDS[:NS]
    res = {}
    variants = {
        "projekt (rxx+ryy, W)": Z.logical(mdl, x),
        "IWS egyenletes P (skalazott)": logical_iws(mdl, x, Pu, True),
        "IWS torzitott P (skalazott)": logical_iws(mdl, x, Pb, True),
        "IWS torzitott P (nem skalazott)": logical_iws(mdl, x, Pb, False),
    }
    for name, qc in variants.items():
        t0 = time.time()
        qc2 = qc.copy()
        qc2.measure_all()
        t, sd, czs = Z.best_of(qc2, Z.LAYOUT, seeds=seeds)
        s = Z.summarize(t)
        s.update(seed=int(sd), cz_all_seeds=[int(c) for c in czs], logical_ops={k: int(v) for k, v in qc.count_ops().items()}, time_s=time.time() - t0)
        res[name] = s
        print(name, "CZ", s["cz"], "t", round(s["total_us"], 2), "sx", s["sx"], "rz", s["rz"], "cz seedenkent", czs, flush=True)
    out["compile"] = res
    out["seeds_used"] = NS
    out["instance_seed"] = seed
    out["r"] = r
    json.dump(out, open(os.path.join(HERE, "cz.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
