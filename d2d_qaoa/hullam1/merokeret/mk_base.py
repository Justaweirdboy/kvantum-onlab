"""2. lepes: alapvonal-letra ugyanazokon a peldanyokon. Kimenet: adatok/baselines.json.
Egyseg: koltsegfuggveny-kiertekeles (eval). A heurisztikak (SA, tabu, PT) hangolasa a kivalaszto peldanyokon (instances.json,
role=selection), kiertekeles a hardveres peldanyokon, rogzitett magokkal. Nem kuld semmit hardverre."""
import sys
sys.dont_write_bytecode = True
import itertools
import json
import math
import os
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mk_common as C  # noqa: E402

D, V = C.D, C.V
OUT = os.path.join(C.HERE, "adatok")
os.makedirs(OUT, exist_ok=True)
BMAX = 6000           # kiertekelesi koltsegvetes lancon (eval)
R_TUNE, R_EVAL = 300, 1000
BMAX_TUNE = 3000


# ---------------------------------------------------------------- egy kiertekeles ideje
def measure_eval_time(insts):
    """(a) a D.assign_cost hivas ideje; (b) a V.local_search ciklusban merve, egy kiertekelesre vetitve (hurok-ideje benne)."""
    inst = insts[(4, 1013)]
    p, m = inst["p"], inst["m"]
    rng = np.random.default_rng(C.SEED)
    A = [list(map(int, rng.integers(0, m + 1, p))) for _ in range(2000)]
    D.assign_cost(inst, A[0])
    t0 = time.perf_counter()
    reps = 100
    for _ in range(reps):
        for a in A:
            D.assign_cost(inst, a)
    t_pure = (time.perf_counter() - t0) / (reps * len(A))
    # (b)
    starts = list(itertools.product(range(m + 1), repeat=p))
    n_calls = [0]
    orig = D.assign_cost

    def counting(i_, a):
        n_calls[0] += 1
        return orig(i_, a)
    D.assign_cost = counting
    try:
        for a in starts:
            V.local_search(inst, list(a))
    finally:
        D.assign_cost = orig
    evals = n_calls[0]
    t0 = time.perf_counter()
    for _ in range(30):
        for a in starts:
            V.local_search(inst, list(a))
    t_loop = (time.perf_counter() - t0) / (30 * evals)
    return dict(t_eval_pure_s=t_pure, t_eval_loop_s=t_loop, evals_per_all_starts=evals,
                note="D.assign_cost (python, skalar) a 12 qubites peldanyon; a loop-ido a V.local_search teljes ciklusat osztja a kiertekelesek szamaval")


# ---------------------------------------------------------------- pontos mennyisegek
def ls_exact(inst, starts):
    """V.local_search minden megadott kezdopontbol: P(opt) egy ujrainditasra es atlagos kiertekelesszam (D.assign_cost hivasok)."""
    orig = D.assign_cost
    n_calls = [0]

    def counting(i_, a):
        n_calls[0] += 1
        return orig(i_, a)
    hits = 0
    D.assign_cost = counting
    try:
        for a in starts:
            _, lc = V.local_search(inst, list(a))
            hits += int(abs(lc - inst["opt"]) < 1e-9)
    finally:
        D.assign_cost = orig
    return hits / len(starts), n_calls[0] / len(starts)


def greedy_row(inst):
    orig = D.assign_cost
    n_calls = [0]

    def counting(i_, a):
        n_calls[0] += 1
        return orig(i_, a)
    D.assign_cost = counting
    try:
        ga = D.greedy_assign(inst)
        gc = D.assign_cost(inst, ga)
    finally:
        D.assign_cost = orig
    return dict(optimal=bool(abs(gc - inst["opt"]) < 1e-9), evals=n_calls[0])


def tts_evals_from_q(q, c):
    return c * C.tts_shots(q)


# ---------------------------------------------------------------- vektorizalt metaheurisztikak (R fuggetlen futas)
class Inst:
    """Teljes koltsegtabla az (m+1)^p hozzarendelesre (V.all_costs); a heurisztikak ebbol olvasnak, minden olvasas = 1 eval."""
    def __init__(self, inst):
        self.p, self.m = inst["p"], inst["m"]
        self.T = V.all_costs(inst)
        self.opt = float(self.T.min())
        self.opt_idx = set(np.where(np.abs(self.T - self.opt) < 1e-9)[0].tolist())
        self.w = np.array([(self.m + 1) ** (self.p - 1 - k) for k in range(self.p)])
        self.gmax = float(np.max(inst["gamma"]))
        self.is_opt = np.abs(self.T - self.opt) < 1e-9

    def idx_of(self, a):
        return a @ self.w


def sa_chain(I, rng, R, L, T0, T1, budget):
    """R fuggetlen SA-lanc, L hosszu ujrainditasokkal; visszaadja az elso talalat evalsorszamat (inf, ha nincs)."""
    p, m = I.p, I.m
    first = np.full(R, np.inf)
    a = np.zeros((R, p), int)
    idx = np.zeros(R, int)
    c = np.zeros(R)
    ar = np.arange(R)
    ratio = T1 / T0
    for t in range(budget):
        ph = t % L
        if ph == 0:
            a = rng.integers(0, m + 1, (R, p))
            idx = a @ I.w
            c = I.T[idx]
            hit = I.is_opt[idx]
        else:
            k = rng.integers(0, p, R)
            j = rng.integers(0, m, R)
            old = a[ar, k]
            j = j + (j >= old)
            nidx = idx + (j - old) * I.w[k]
            cn = I.T[nidx]
            Temp = T0 * ratio ** ((ph - 1) / max(L - 2, 1))
            acc = (cn <= c) | (rng.random(R) < np.exp(-(cn - c) / Temp))
            a[ar[acc], k[acc]] = j[acc]
            idx = np.where(acc, nidx, idx)
            c = np.where(acc, cn, c)
            hit = I.is_opt[nidx]
        newly = hit & np.isinf(first)
        first[newly] = t + 1
        if not np.isinf(first).any():
            break
    return first


def tabu_chain(I, rng, R, tenure, stall, budget):
    """Tabu: teljes szomszedsag (p*m kiertekeles / lepes), egy part ujraallitasa, tilos visszaallitani a regi erteket `tenure` lepesig;
    aspiracio: a futas eddigi legjobbjanal jobb lepes mindig szabad; `stall` lepes javulas nelkul -> ujrainditas."""
    p, m = I.p, I.m
    first = np.full(R, np.inf)
    ev = np.zeros(R, int)
    ar = np.arange(R)
    a = rng.integers(0, m + 1, (R, p))
    idx = a @ I.w
    c = I.T[idx]
    ev += 1
    first[I.is_opt[idx]] = 1
    best = c.copy()
    tabu = np.zeros((R, p, m + 1), int)      # a lepes sorszamaig tilos
    since = np.zeros(R, int)
    it = 0
    active = np.ones(R, bool)
    while it < budget:
        it += 1
        vals = np.arange(m + 1)[None, None, :]
        nidx = idx[:, None, None] + (vals - a[:, :, None]) * I.w[None, :, None]
        cn = I.T[np.clip(nidx, 0, len(I.T) - 1)]
        valid = vals != a[:, :, None]
        cn = np.where(valid, cn, np.inf)
        flat_pos = np.cumsum(valid.reshape(R, -1), axis=1).reshape(R, p, m + 1)
        optm = I.is_opt[np.clip(nidx, 0, len(I.T) - 1)] & valid
        anyopt = optm.any(axis=(1, 2)) & active & np.isinf(first)
        if anyopt.any():
            fp = np.where(optm, flat_pos, 10 ** 9).reshape(R, -1).min(axis=1)
            first[anyopt] = ev[anyopt] + fp[anyopt]
        ev += np.where(active, p * m, 0)
        allowed = (tabu <= it) | (cn < best[:, None, None] - 1e-12)
        cc = np.where(allowed & valid, cn, np.inf)
        flat = cc.reshape(R, -1)
        sel = flat.argmin(axis=1)
        k, v = sel // (m + 1), sel % (m + 1)
        cnew = flat[ar, sel]
        ok = np.isfinite(cnew)
        old = a[ar, k]
        a[ar[ok], k[ok]] = v[ok]
        tabu[ar[ok], k[ok], old[ok]] = it + tenure
        idx = np.where(ok, idx + (v - old) * I.w[k], idx)
        c = np.where(ok, cnew, c)
        improved = c < best - 1e-12
        best = np.where(improved, c, best)
        since = np.where(improved, 0, since + 1)
        rs = since >= stall
        if rs.any():
            n = int(rs.sum())
            a[rs] = rng.integers(0, m + 1, (n, p))
            idx[rs] = a[rs] @ I.w
            c[rs] = I.T[idx[rs]]
            ev[rs] += 1
            h = rs & I.is_opt[idx] & np.isinf(first)
            first[h] = ev[h]
            best[rs] = c[rs]
            tabu[rs] = 0
            since[rs] = 0
        active = ev < budget
        if not active.any() or not np.isinf(first[active]).any():
            if not np.isinf(first).any():
                break
        if (ev >= budget).all():
            break
    first[first > budget] = np.inf
    return first


def pt_chain(I, rng, R, K, tlo, thi, budget):
    """Parhuzamos temperalas: K replika, geometrikus homersekletek [tlo, thi]*gmax; minden szweep = K javaslat (K eval) + szomszedcsere (ingyen)."""
    p, m = I.p, I.m
    temps = I.gmax * tlo * (thi / tlo) ** (np.arange(K) / max(K - 1, 1))
    a = rng.integers(0, m + 1, (R, K, p))
    idx = a @ I.w
    c = I.T[idx]
    first = np.full(R, np.inf)
    # kezdeti K kiertekeles
    for kk in range(K):
        h = I.is_opt[idx[:, kk]] & np.isinf(first)
        first[h] = kk + 1
    ar = np.arange(R)
    sweeps = max(budget // K - 1, 1)
    for sw in range(sweeps):
        for kk in range(K):
            kpair = rng.integers(0, p, R)
            j = rng.integers(0, m, R)
            old = a[ar, kk, kpair]
            j = j + (j >= old)
            nidx = idx[:, kk] + (j - old) * I.w[kpair]
            cn = I.T[nidx]
            acc = (cn <= c[:, kk]) | (rng.random(R) < np.exp(-(cn - c[:, kk]) / temps[kk]))
            a[ar[acc], kk, kpair[acc]] = j[acc]
            idx[:, kk] = np.where(acc, nidx, idx[:, kk])
            c[:, kk] = np.where(acc, cn, c[:, kk])
            h = I.is_opt[nidx] & np.isinf(first)
            first[h] = K + sw * K + kk + 1
        # csere
        for kk in range(sw % 2, K - 1, 2):
            d = (1 / temps[kk] - 1 / temps[kk + 1]) * (c[:, kk] - c[:, kk + 1])
            sw_ok = rng.random(R) < np.exp(np.minimum(d, 0.0)) if False else (rng.random(R) < np.exp(np.minimum(d, 0.0)))
            if sw_ok.any():
                for arr in (a, idx, c):
                    t1 = arr[sw_ok, kk].copy()
                    arr[sw_ok, kk] = arr[sw_ok, kk + 1]
                    arr[sw_ok, kk + 1] = t1
        if not np.isinf(first).any():
            break
    first[first > budget] = np.inf
    return first


def p99(first):
    """99. percentilis az elso talalat evalsorszamabol; ha az 1% -nal tobb futas nem talalt, cenzuralt (inf)."""
    n = len(first)
    s = np.sort(first)
    k = int(math.ceil(0.99 * n)) - 1
    return float(s[k])


def run_method(kind, I, params, rng, R, budget):
    if kind == "SA":
        L, f0, f1 = params
        return sa_chain(I, rng, R, L, f0 * I.gmax, f1 * I.gmax, budget)
    if kind == "tabu":
        ten, stall = params
        return tabu_chain(I, rng, R, ten, stall, budget)
    if kind == "PT":
        K, tlo, thi = params
        return pt_chain(I, rng, R, K, tlo, thi, budget)


GRIDS = {
    "SA": [(L, f0, f1) for L in (10, 25, 50, 100, 200, 400) for f0 in (0.05, 0.1, 0.2, 0.4, 0.8, 1.6) for f1 in (0.005, 0.01, 0.02, 0.05, 0.1)],
    "tabu": [(ten, stall) for ten in (1, 2, 3, 5, 7) for stall in (3, 6, 12, 10 ** 6)],
    "PT": [(K, tlo, thi) for K in (3, 4, 6, 8) for tlo in (0.01, 0.02, 0.05, 0.1) for thi in (0.1, 0.2, 0.4, 0.8, 1.6)],
}


def tune(kind, sel_Is, log):
    """Rogzitett magok (minden konfiguracio ugyanazokkal); cel: a kivalaszto peldanyok atlagos (cenzural 2*BMAX_TUNE) p99 kiertekelesszama."""
    best, best_score, rows = None, float("inf"), []
    spent = 0
    for gi, par in enumerate(GRIDS[kind]):
        rng = np.random.default_rng([C.SEED, 7, {"SA": 1, "tabu": 2, "PT": 3}[kind], gi])
        vals = []
        for I in sel_Is:
            f = run_method(kind, I, par, rng, R_TUNE, BMAX_TUNE)
            spent += int(np.minimum(np.where(np.isinf(f), BMAX_TUNE, f), BMAX_TUNE).sum())
            q = p99(f)
            vals.append(2 * BMAX_TUNE if math.isinf(q) else q)
        sc = float(np.mean(vals))
        rows.append(dict(params=par, score=sc))
        if sc < best_score:
            best, best_score = par, sc
    log(f"  {kind}: legjobb {best}, pontszam {best_score:.0f} eval (kivalaszto peldanyok, atlag p99)")
    return dict(best=best, score=best_score, grid_size=len(GRIDS[kind]), n_sel=len(sel_Is), R=R_TUNE, budget=BMAX_TUNE,
                evals_spent_with_early_stop=spent,
                evals_upper_bound=len(GRIDS[kind]) * len(sel_Is) * R_TUNE * BMAX_TUNE, table=rows)


def main():
    t0 = time.time()

    def log(s):
        print(s, flush=True)
    insts = C.load_instances()
    tev = measure_eval_time(insts)
    log(f"t_eval: pure {tev['t_eval_pure_s']*1e6:.2f} us, loop {tev['t_eval_loop_s']*1e6:.2f} us")
    ids12 = sorted(k for k in insts if k[0] == 4)
    ids15 = sorted(k for k in insts if k[0] == 5)
    # kivalaszto peldanyok a hangolashoz (instances.json), a hardveres peldanyoktol diszjunkt
    sel = [V.inst_from_json(d) for d in json.load(open(C.P("results_v3/instances.json")))["instances"] if d["p"] == 4 and d["role"] == "selection"]
    assert not ({s["seed"] for s in sel} & {k[1] for k in ids12})
    sel_Is = [Inst(s) for s in sel]
    tuning = {}
    for kind in ("SA", "tabu", "PT"):
        log(f"hangolas: {kind}")
        tuning[kind] = tune(kind, sel_Is, log)

    per_inst = {}
    for key in ids12 + ids15:
        inst = insts[key]
        p, m = inst["p"], inst["m"]
        starts_all = list(itertools.product(range(m + 1), repeat=p))
        starts_nr = list(itertools.product(range(m), repeat=p))
        row = dict(p=p, seed=key[1], n_valid=inst["n_valid"], n_bits=inst["n_bits"], n_opt=inst["n_opt"],
                   n_opt_norefuse=inst["n_opt_norefuse"], opt_refuses=bool(inst["n_opt_norefuse"] < inst["n_opt"]))
        row["q_uniform_valid"] = inst["n_opt"] / inst["n_valid"]
        row["q_norefuse_guess"] = inst["n_opt_norefuse"] / (m ** p)
        row["q_uniform_full_space"] = inst["n_opt"] / (2 ** inst["n_bits"])
        row["greedy"] = greedy_row(inst)
        q1, c1 = ls_exact(inst, starts_all)
        q2, c2 = ls_exact(inst, starts_nr)
        row["ls_uniform_start"] = dict(q=q1, evals=c1)
        row["ls_norefuse_start"] = dict(q=q2, evals=c2)
        per_inst[f"{p}:{key[1]}"] = row
    # metaheurisztikak a 12 qubites peldanyokon (kiertekeles: friss magok)
    meta_rows = {k: {} for k in ("SA", "tabu", "PT")}
    for kind in ("SA", "tabu", "PT"):
        par = tuning[kind]["best"]
        for ii, key in enumerate(ids12):
            I = Inst(insts[key])
            rng = np.random.default_rng([C.SEED, 99, {"SA": 1, "tabu": 2, "PT": 3}[kind], key[1]])
            f = run_method(kind, I, par, rng, R_EVAL, BMAX)
            hit = float(np.mean(np.isfinite(f)))
            q99 = p99(f)
            meta_rows[kind][str(key[1])] = dict(p99_evals=q99, median_evals=float(np.median(f)), hit_rate_within_budget=hit,
                                                 mean_first_hit_evals=float(np.mean(f[np.isfinite(f)])) if np.isfinite(f).any() else None)
        log(f"  {kind} kiertekelve ({time.time()-t0:.0f} s)")
    out = dict(t_eval=tev, tuning=tuning, per_instance=per_inst, meta=meta_rows, ids12=[k[1] for k in ids12], ids15=[k[1] for k in ids15],
               settings=dict(BMAX=BMAX, R_EVAL=R_EVAL, R_TUNE=R_TUNE, BMAX_TUNE=BMAX_TUNE, SEED=C.SEED), elapsed_s=time.time() - t0)
    # QAOA hangolasi koltseg: a ramp_selection.json-bol
    rs = json.load(open(C.P("results_v3/ramp_selection.json")))
    ent = {k: v for k, v in rs["entries"].items() if "|4,2|" in k}
    out["qaoa_tuning"] = dict(
        cp_seq_grid_points_per_r=ent["cp_seq|4,2|3"]["n_grid"], pen_grid_points_per_r=ent["pen|4,2|3"]["n_grid"],
        cp_seq_r_values=[int(k.split("|")[2]) for k in ent if k.startswith("cp_seq|")],
        n_selection_instances=10, selection_total_cpu_s_all_sizes=rs["timing"]["selection_s"],
        lambda_penfair_cpu_s=373, note="n_grid = rácspont (gamma, beta); minden pont egy teljes 12 qubites QAOA-statevektor-szimuláció r réteggel a 10 kiválasztó példányon")
    json.dump(out, open(os.path.join(OUT, "baselines.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    log(f"kesz {time.time()-t0:.0f} s")


if __name__ == "__main__":
    main()
