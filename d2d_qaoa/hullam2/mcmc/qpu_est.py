"""QPU-becsles: empirikus javaslatmatrix p=4-en (81 kezdoallapot x L loves), a gap-becsles torzitasa/szorasa
(szimulalt mintavetel a pontos / zajos Q-bol). Nincs hardver."""
import json
from mcmc_core import *
from noise_lib import *
setup()
fixed = json.load(open(os.path.join(HERE, "results", "fixed.json")))
p = 4
TQ = [1.0, 2.0, 4.0]
REP = 40
SHOTS = [250, 1000, 4000, 16000]


def gap_eig(P):
    ev = np.linalg.eigvals(P)
    ev = ev[np.argsort(-ev.real)]
    # az 1-es sajatertek kihagyasa, majd max |lambda|
    rest = np.delete(ev, 0)
    return float(1 - np.abs(rest).max())


def chain_gap(Q, c, T, hastings):
    return gap_eig(mh_P(Q, c, T, hastings=hastings))


out = {}
for seed in (TEST_SEED0, TEST_SEED0 + 1):
    inst, c = instance(p, seed)
    is_opt = c == c.min()
    cache = {al: Layden(c, p, al) for al in ALPHAS}
    for fam in ("a", "c"):
        Qid = family_Q(fam, c, p, tuple(fixed[fam]["params"]), cache)
        mods = models(p, seed)
        for nm in ("ideal", "flip_p0.05", "flip_p0.1", "asym_a0.05"):
            Qtrue = Qid if nm == "ideal" else noisy_Q(Qid, mods[nm if nm != "flip_p0.1" else "flip_p0.1"], p)
            valid = float(Qtrue.sum(1).mean())
            rng = np.random.default_rng([seed, 4242])
            for T in TQ:
                g_true = chain_gap(Qtrue, c, T, False)
                rec = dict(valid_frac=valid, gap_true=g_true, hit_true=hitting_time(mh_P(Qtrue, c, T), is_opt))
                for L in SHOTS:
                    ghs, gss, hs = [], [], []
                    for rep in range(REP):
                        Qh = np.zeros_like(Qtrue)
                        for s in range(len(c)):
                            pr = np.append(Qtrue[s], max(0.0, 1 - Qtrue[s].sum()))
                            pr = pr / pr.sum()
                            Qh[s] = rng.multinomial(L, pr)[:-1] / L
                        ghs.append(chain_gap(Qh, c, T, True))                       # Hastings a Q^-lal
                        Qs = 0.5 * (Qh + Qh.T)
                        gss.append(chain_gap(Qs, c, T, False))                      # szimmetrizalt + sima Metropolis
                        hs.append(hitting_time(mh_P(Qs, c, T), is_opt))
                    rec[f"L{L}"] = dict(gap_hastings_med=float(np.median(ghs)), gap_hastings_q=[float(np.quantile(ghs, .1)), float(np.quantile(ghs, .9))],
                                        gap_sym_med=float(np.median(gss)), gap_sym_q=[float(np.quantile(gss, .1)), float(np.quantile(gss, .9))],
                                        hit_sym_med=float(np.median(hs)), hit_sym_q=[float(np.quantile(hs, .1)), float(np.quantile(hs, .9))])
                out[f"{seed}|{fam}|{nm}|T{T}"] = rec
                print(seed, fam, nm, T, round(g_true, 5), {L: round(rec[f'L{L}']['gap_sym_med'], 5) for L in SHOTS}, flush=True)
json.dump(out, open(os.path.join(HERE, "results", "qpu_est.json"), "w"), indent=1)
