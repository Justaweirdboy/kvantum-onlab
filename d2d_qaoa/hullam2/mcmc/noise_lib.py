"""Zajmodellek a javaslatra (kimeneti csatorna regiszterenkent)."""
from mcmc_core import *

TN = [1.0, 2.0, 4.0, 8.0]
ONEHOT = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def reg_noise(d, e01):
    """3x3 sztochasztikus-reszleges matrix N[t, r]; d[j]: P(a j. qubit kiolvasasa 0, ha 1 volt), e01: P(1 | 0)."""
    N = np.zeros((3, 3))
    for t in range(3):
        for r in range(3):
            pr = 1.0
            for q in range(3):
                want = 1 if q == r else 0
                have = 1 if q == t else 0
                if have == 1:
                    pr *= (1 - d[q]) if want == 1 else d[q]
                else:
                    pr *= e01 if want == 1 else (1 - e01)
            N[t, r] = pr
    return N


def models(p, seed):
    rng = np.random.default_rng([seed, p, 5])
    out = {}
    for pf in (0.02, 0.05, 0.10):
        out[f"flip_p{pf}"] = [reg_noise([pf] * 3, pf)] * p        # szimmetrikus bitfordulas: P(1->0)=P(0->1)=pf
    for name, a_mean, e10, e01 in (("asym_a0.05", 0.05, 0.03, 0.01), ("asym_a0.10", 0.10, 0.03, 0.01)):
        Ns = []
        for k in range(p):
            mult = rng.permutation([0.5, 1.0, 1.5])
            aj = a_mean * mult
            d = 1 - (1 - aj) * (1 - e10)
            Ns.append(reg_noise(d, e01))
        out[name] = Ns
    # homogen csillapitas (kontroll): minden qubit azonos
    out["homog_a0.05"] = [reg_noise([1 - (1 - 0.05) * (1 - 0.03)] * 3, 0.01)] * p
    return out


def noisy_Q(Q, Ns, p):
    return apply_regs(Q.copy(), [n.T for n in Ns], p)


def tv(a, b):
    return 0.5 * float(np.abs(a - b).sum())


def chain_stats(Qt, c, is_opt, T):
    P = mh_P(Qt, c, T)
    pit = stationary(P)
    return dict(tv=tv(pit, gibbs(c, T)), hit=hitting_time(P, is_opt), accept_valid=float(Qt.sum(1).mean()),
                asym=float(abs(Qt - Qt.T).max()), p_opt_stat=float(pit[is_opt].sum()), p_opt_gibbs=float(gibbs(c, T)[is_opt].sum()))


