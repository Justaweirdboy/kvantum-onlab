"""Zaj a javaslaton: regiszterenkenti bitfordulas, aszimmetrikus csillapitas + kiolvasasi hiba (a kimenetre), es
egy kapuszintu surusegmatrix-ellenorzes p=3-on (kozbeni csillapitassal). Ervenytelen kimenet = elutasitott lepes.
Az MH-elfogadas a hardveren szimmetrikus javaslatot felteteleznek (min(1, pi'/pi)) -> az allando eloszlas pi~ != Gibbs."""
import argparse, json, time, itertools
from mcmc_core import *
setup()
ap = argparse.ArgumentParser()
ap.add_argument("--ps", default="4,5,6")
ap.add_argument("--n", type=int, default=10)
a = ap.parse_args()
fixed = json.load(open(os.path.join(HERE, "results", "fixed.json")))
from noise_lib import *
import itertools

# ---------------- kapuszintu surusegmatrix p=3
def reg_ops():
    X = np.array([[0, 1], [1, 0]], float); Y = np.array([[0, -1j], [1j, 0]]); I2 = np.eye(2)
    def two(A, i, j):
        ops = [I2] * 3; ops[i] = A; ops[j] = A
        return np.kron(np.kron(ops[0], ops[1]), ops[2])
    H = -sum(two(X, i, j) + two(Y, i, j) for i, j in ((0, 1), (1, 2), (2, 0)))
    w, v = np.linalg.eigh(H)
    return w, v


def gate_level_Q(c, p, gamma, beta, aj_list, e01=0.0, e10=0.0):
    """Q-a (M D M), kozben amplitudocsillapitas minden retegutan; aj_list[k][q]. Visszaad: Q a 3^p ervenyes kimenetre."""
    assert p == 3
    w, v = reg_ops()
    Mreg = (v * np.exp(-1j * beta * w)) @ v.conj().T
    M = np.kron(np.kron(Mreg, Mreg), Mreg)
    n = 3 * p
    dim = 2 ** n
    # ervenyes bazisallapotok indexe
    def idx_of(s):
        bits = []
        for k in range(p):
            bits += list(ONEHOT[s[k]])
        return int("".join(map(str, bits)), 2)
    states = list(itertools.product(range(3), repeat=p))
    sidx = np.array([idx_of(s) for s in states])
    ph = np.ones(dim, complex)
    ph[sidx] = np.exp(-1j * gamma * c)
    # amplitudocsillapitas Kraus-operatorai mind a 9 qubitre
    def damp(rho):
        for q in range(n):
            a = aj_list[q // 3][q % 3]
            K0 = np.array([[1, 0], [0, np.sqrt(1 - a)]]); K1 = np.array([[0, np.sqrt(a)], [0, 0]])
            def act(X, K):                       # K a q. qubit sorindexen
                Y = X.reshape(2 ** q, 2, -1)
                return np.einsum("ab,ibj->iaj", K, Y).reshape(X.shape)
            res = 0
            for K in (K0, K1):
                left = act(rho, K)
                right = act(left.conj().T, K).conj().T      # K rho K^dagger
                res = res + right
            rho = res
        return rho
    Qg = np.zeros((len(states), len(states)))
    for si, s in enumerate(states):
        psi = np.zeros(dim, complex); psi[sidx[si]] = 1
        rho = np.outer(psi, psi.conj())
        for layer in ("M", "D", "M"):
            U = M if layer == "M" else np.diag(ph)
            rho = U @ rho @ U.conj().T
            rho = damp(rho)
        pr = np.real(np.diag(rho))
        Qg[si] = pr[sidx]
    # kiolvasasi hiba nelkul (csak csillapitas); az ervenytelen kimenet (a hianyzo tomeg) elutasitas
    return Qg


res_all = {}
for p in [int(x) for x in a.ps.split(",")]:
    fn = os.path.join(HERE, "results", f"noise_p{p}.json")
    res = json.load(open(fn)) if os.path.exists(fn) else {}
    for i in range(a.n):
        key = str(TEST_SEED0 + i)
        if key in res:
            continue
        t0 = time.time()
        inst, c = instance(p, TEST_SEED0 + i)
        is_opt = c == c.min()
        cache = {al: Layden(c, p, al) for al in ALPHAS}
        Qs = {}
        for f in ("a", "b", "c"):
            Qs[f] = family_Q(f, c, p, tuple(fixed[f]["params"]), cache)
        mods = models(p, TEST_SEED0 + i)
        r = {}
        for f, Q in Qs.items():
            r[f] = {"ideal": {str(T): chain_stats(Q, c, is_opt, T) for T in TN}}
            for mn, Ns in mods.items():
                Qt = noisy_Q(Q, Ns, p)
                r[f][mn] = {str(T): chain_stats(Qt, c, is_opt, T) for T in TN}
        res[key] = r
        json.dump(res, open(fn + ".tmp", "w")); os.replace(fn + ".tmp", fn)
        print("noise", p, i, round(time.time() - t0, 1), flush=True)

# kapuszintu ellenorzes p=3 (nem a --ps resze, mindig lefut, ha nincs meg)
fn = os.path.join(HERE, "results", "noise_gate_p3.json")
if not os.path.exists(fn):
    gres = {}
    p = 3
    for i in range(10):
        inst, c = instance(p, TEST_SEED0 + i)
        is_opt = c == c.min()
        g, b = fixed["a"]["params"]
        rng = np.random.default_rng([TEST_SEED0 + i, 3, 77])
        aj = [list(0.04 * rng.permutation([0.5, 1.0, 1.5])) for _ in range(p)]     # qubitenkenti csillapitas/reteg
        Q0 = Q_of(U_mdm(c, p, g, b))
        Qg = gate_level_Q(c, p, g, b, aj)
        # a kimenet-vegi modell azonos qubit-statisztikaval: a csillapitas 3 retegen at halmozodik a kimenetre
        aj_tot = [[1 - (1 - x) ** 3 for x in row] for row in aj]
        Ns = [reg_noise(d, 0.0) for d in aj_tot]
        Qm = noisy_Q(Q0, Ns, p)
        e = {}
        for T in TN:
            e[str(T)] = dict(gate=chain_stats(Qg, c, is_opt, T), endmodel=chain_stats(Qm, c, is_opt, T), ideal=chain_stats(Q0, c, is_opt, T))
        e["max|Qgate-Qend|"] = float(abs(Qg - Qm).max())
        e["valid_frac_gate"] = float(Qg.sum(1).mean()); e["valid_frac_end"] = float(Qm.sum(1).mean())
        gres[str(TEST_SEED0 + i)] = e
        print("gate", i, flush=True)
    json.dump(gres, open(fn, "w"))
