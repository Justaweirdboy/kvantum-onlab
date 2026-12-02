"""Szimmetria- es trivialitas-ellenorzes -> checks.json"""
import json
from mcmc_core import *
setup()
out = {}
rng = np.random.default_rng(1)
for p in (3, 4, 5, 6):
    inst, c = instance(p, TEST_SEED0)
    N = 3 ** p
    r = {}
    g, b = 0.9, 0.23
    # --- szimmetria
    Ua = U_mdm(c, p, g, b); r["Q-a exakt keverovel: max|U-U^T|"] = float(abs(Ua - Ua.T).max())
    Qa = Q_of(Ua); r["Q-a: max|Q-Q^T|"] = float(abs(Qa - Qa.T).max()); r["Q-a: sorosszeg-1 max"] = float(abs(Qa.sum(1) - 1).max())
    Ub = U_mdm_twice(c, p, g, b); r["Q-b: max|Q-Q^T|"] = float(abs(Q_of(Ub) - Q_of(Ub).T).max())
    # a projekt soros (nem szimmetrikus) keveroje
    Mseq = mixer_seq(b); r["soros keverő: max|M-M^T|"] = float(abs(Mseq - Mseq.T).max())
    Us = U_mdm(c, p, g, b, mix=mixer_seq); Qs = Q_of(Us)
    r["Q-a soros keverővel (M D M): max|Q-Q^T|"] = float(abs(Qs - Qs.T).max())
    # tukrozott: M^T D M
    X = np.eye(N, dtype=complex); X = apply_regs(X, Mseq, p); X = X * cost_phase(c, g)[None, :]; X = apply_regs(X, Mseq.T, p)
    r["Q-a soros, tükrözött (M^T D M)?: max|Q-Q^T|"] = float(abs(Q_of(X) - Q_of(X).T).max())
    # Layden egzakt, Trotter 1., 2. rend
    al, t = 0.9, 3.0
    Lc = Layden(c, p, al); Ul = Lc.U(t); Ql = Q_of(Ul)
    r["Layden egzakt: max|U-U^T|"] = float(abs(Ul - Ul.T).max()); r["Layden egzakt: max|Q-Q^T|"] = float(abs(Ql - Ql.T).max())
    for n in (3, 12, 48):
        U1 = U_trotter(c, p, al, t, n, 1); U2 = U_trotter(c, p, al, t, n, 2)
        r[f"Trotter1 n={n}: max|Q-Q^T|"] = float(abs(Q_of(U1) - Q_of(U1).T).max())
        r[f"Trotter1 n={n}: max|Q-Q_egzakt|"] = float(abs(Q_of(U1) - Ql).max())
        r[f"Trotter2 n={n}: max|Q-Q^T|"] = float(abs(Q_of(U2) - Q_of(U2).T).max())
        r[f"Trotter2 n={n}: max|Q-Q_egzakt|"] = float(abs(Q_of(U2) - Ql).max())
    # --- trivialitas
    d = []
    Qref = None
    for gg in (0.0, 0.3, 1.1, 2.9, 5.0):
        Qd = Q_of(U_dmd(c, p, gg, b))
        if Qref is None: Qref = Qd
        d.append(float(abs(Qd - Qref).max()))
    r["D(g/2)M D(g/2): max_g |Q(g)-Q(0)|"] = max(d)
    # szorzat alak: Q = prod_k |M_{s'_k s_k}|^2
    m1 = abs(mixer_exact(b)) ** 2
    Qprod = np.ones((1, 1))
    for _ in range(p): Qprod = np.kron(Qprod, m1)
    r["D M D: max|Q - szorzat(regiszterenkénti)|"] = float(abs(Qref - Qprod).max())
    dm = []
    Qm0 = Q_of(U_mdm(c, p, 0.0, b))
    for gg in (0.3, 1.1, 2.9):
        dm.append(float(abs(Q_of(U_mdm(c, p, gg, b)) - Qm0).max()))
    r["M D M: max_g |Q(g)-Q(0)|  (nem triv.)"] = max(dm)
    # M D M, gamma=0 -> M(2b)
    m2 = abs(mixer_exact(2 * b)) ** 2
    Qp2 = np.ones((1, 1))
    for _ in range(p): Qp2 = np.kron(Qp2, m2)
    r["M D M gamma=0 = M(2b): |Q - szorzat|"] = float(abs(Qm0 - Qp2).max())
    # triv: a Q-ra fuggetlen-e az 'beta' ... hatar: egy ismetles, gyors
    # projekt-fele rampa (valtozo szogek, nem palindrom): U = M(b3)D(g3)M(b2)D(g2)M(b1)D(g1) -- sorrend: elol D
    sc = S.scale_of(inst)
    gs, bs = S.ramp_sched(2.05, 0.245, 3)
    X = np.eye(N, dtype=complex)
    for gl, bl in zip(gs, bs):
        X = X * cost_phase(c, gl / sc)[None, :]
        X = apply_regs(X, mixer_exact(bl), p)
    r["projekt-rampa r=3 (nem palindrom): max|Q-Q^T|"] = float(abs(Q_of(X) - Q_of(X).T).max())
    # palindrom rampa M(b1)D(g1)M(b2)D(g2)M(b1)... : M(b1) D(g1) M(b2) D(g1) M(b1)
    X = np.eye(N, dtype=complex)
    for gl, bl in ((None, 0.1), (0.8, 0.3), (0.8, 0.1)):
        if gl is not None: X = X * cost_phase(c, gl)[None, :]
        X = apply_regs(X, mixer_exact(bl), p)
    r["palindrom, ket kulonbozo keverovel: M(.1)D(.8)M(.3)D(.8)M(.1) - ellenorzes: max|Q-Q^T|"] = float(abs(Q_of(X) - Q_of(X).T).max())
    X = np.eye(N, dtype=complex)
    for gl, bl in ((None, 0.1), (0.8, 0.3), (0.5, 0.2), (None, 0.1)):
        if gl is not None: X = X * cost_phase(c, gl)[None, :]
        X = apply_regs(X, mixer_exact(bl), p)
    r["M(.1)D(.8)M(.3)D(.5)M(.2)M(.1) (nem palindrom): max|Q-Q^T|"] = float(abs(Q_of(X) - Q_of(X).T).max())
    out[f"p={p}"] = r
json.dump(out, open(os.path.join(HERE, "checks.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
for k, r in out.items():
    print(k)
    for a, b_ in r.items(): print("   ", a, b_)
