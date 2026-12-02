#!/usr/bin/env python
"""lambda_noisy.py: KM (cp_seq) vs büntetőtagos QAOA, erősebb λ-változatokkal, FakeKingston zajos szimulációban.

Zajmodell / ütemezés / kapuk mint a d2d_v3.run_hw_noisy-ban: AerSimulator.from_backend(FakeKingston, density_matrix),
ALAP-ütemezés, DD nélkül, a hw_setup rögzített gyűrűje és elrendezése, transpile_pinned_all (10 fordítómag, a legkevesebb CZ),
4096 minta, determinisztikus seed_simulator. 15 még fel nem használt 12 qubites tesztpéldány.
A V.LAMBDA_FACTORS-t futásidőben bővítjük (1gmax, 0.75gmax, 0.5gmax); meglévő fájl nem módosul.
Nem használ hardvert, hálózatot, hitelesítést. Checkpoint: lambda_noisy.json (folytatható).

    python results_lambda/lambda_noisy.py --selftest     # ideális egyezés + időmérés (1 áramkör)
    python results_lambda/lambda_noisy.py                # teljes futás (folytatható)
    python results_lambda/lambda_noisy.py --md-only
    python results_lambda/lambda_noisy.py --n-inst 10    # az első 10 példány
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "8"

import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

warnings.simplefilter("ignore")
sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import d2d_qaoa as D  # noqa: E402
import d2d_v2 as V  # noqa: E402
import d2d_v3 as V3  # noqa: E402
import d2d_train as T  # noqa: E402
import d2d_hw as H  # noqa: E402

for _n, _f in [("1gmax", 1.0), ("0.75gmax", 0.75), ("0.5gmax", 0.5)]:      # csak futásidőben
    if _n not in dict(V.LAMBDA_FACTORS):
        V.LAMBDA_FACTORS.append((_n, _f))

DATA = os.path.join(ROOT, "results_v3")
JSON, MD, LOG = (os.path.join(HERE, f"lambda_noisy.{e}") for e in ("json", "md", "log"))
SEEDS = [1039, 1040, 1041, 1044, 1045, 1047, 1048, 1050, 1051, 1057, 1060, 1061, 1062, 1063, 1064]
SIZE = (4, 2)
SHOTS = V3.SHOTS
TOL = 1e-9


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(s + "\n")


# ----------------------------------------------------------------------------
# Rámpák (semmit sem találunk ki: ami hiányzik, azon megállunk)
# ----------------------------------------------------------------------------
def _need(cond, msg):
    if not cond:
        raise SystemExit("HIÁNYZIK: " + msg)


def build_configs():
    sens = V3.load_json(os.path.join(HERE, "lambda_sens.json"))["entries"]
    pf = V3.load_json(os.path.join(HERE, "lambda_penfair.json"))
    cfgs = []

    def proj(label, method, r, lam=None):
        e = V3.ramp_entry(DATA, method, r)
        if method == "pen":
            _need(e["lam_name"] == lam, f"projekt-rámpa pen r={r}: lam_name={e['lam_name']!r}, kért {lam!r}")
        cfgs.append(dict(label=label, method=method, r=r, lam=lam if method == "pen" else None, dg=e["dg"], db=e["db"],
                         ramp_src="results_v3/ramp_selection.json"))

    def from_sens(label, r, lam):
        k = f"{r}|{lam}"
        _need(k in sens, f"lambda_sens.json entries[{k!r}]")
        cfgs.append(dict(label=label, method="pen", r=r, lam=lam, dg=sens[k]["dg"], db=sens[k]["db"],
                         ramp_src=f"lambda_sens.json entries[{k}] (energiaszabály)"))

    def from_pf(label, r, lam):
        k = f"pen|r{r}"
        _need(k in pf and lam in pf[k].get("per_lambda", {}) and "utószűrt" in pf[k]["per_lambda"][lam],
              f"lambda_penfair.json {k} per_lambda[{lam}]['utószűrt']")
        e = pf[k]["per_lambda"][lam]["utószűrt"]
        cfgs.append(dict(label=label, method="pen", r=r, lam=lam, dg=e["dg"], db=e["db"],
                         ramp_src=f"lambda_penfair.json {k} per_lambda[{lam}] utószűrt szabály (λ rögzítve)"))

    proj("KM r3", "cp_seq", 3)
    proj("KM r6", "cp_seq", 6)
    proj("pen r3 λ=2γmax", "pen", 3, "2gmax")
    from_sens("pen r3 λ=γmax+1", 3, "gmax+1")
    from_pf("pen r3 λ=0.5γmax", 3, "0.5gmax")
    proj("pen r6 λ=γmax+1", "pen", 6, "gmax+1")
    from_sens("pen r6 λ=0.75γmax", 6, "0.75gmax")
    from_pf("pen r6 λ=0.5γmax", 6, "0.5gmax")
    return cfgs


# ----------------------------------------------------------------------------
# Mérőszámok: a run_ibm_hw2.py metrics_from_counts (kimásolva, a register_weights nélkül)
# ----------------------------------------------------------------------------
def assignment_cost(inst, a):
    p, m = inst["p"], inst["m"]
    beta, gamma = np.array(inst["beta"]), np.array(inst["gamma"])
    c = 0.0
    for k in range(p):
        if a[k] == m:
            c += gamma[k]
            continue
        for l in range(p):
            if l != k and a[l] == a[k]:
                c += beta[k, l, a[k]]
    return c


def metrics_from_counts(inst, counts):
    """Bitsor: Qiskit little-endian (jobb szélső karakter a 0. qubit); a k*(m+1)+j qubit: a k. pár a j. opciót használja
    (j = m: elutasítás). Érvényes = minden regiszterben pontosan egy 1-es."""
    p, m = inst["p"], inst["m"]
    s = m + 1
    S = nf = nopt = 0.0
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]
        S += n
        regs = [b[k * s:(k + 1) * s] for k in range(p)]
        if all(rg.count("1") == 1 for rg in regs):
            nf += n
            c = assignment_cost(inst, [rg.index("1") for rg in regs])
            nopt += n * (abs(c - inst["opt"]) < 1e-9)
    return dict(n_shots=S, n_feasible=nf, n_opt=nopt, feasible=nf / S, p_opt_raw=nopt / S, p_opt_post=(nopt / nf) if nf else None)


# ----------------------------------------------------------------------------
# Közös építés
# ----------------------------------------------------------------------------
def make_inst(idict):
    inst = V.inst_from_json(idict)
    inst["opt"] = idict["exact"]["opt"]
    return inst


def logical(cfg, inst):
    """(logikai mért áramkör, x, ideális metrikák az exact szimulátorból)."""
    if cfg["method"] == "pen":
        lam = V3.lam_value(inst, cfg["lam"])
        model = D.build_model(inst, "penalty", lam=lam)
    else:
        model = D.build_model(inst, "cp")
    x = V3.ramp(cfg["dg"], cfg["db"], cfg["r"])
    return V3.with_measure(V3.v3_circuit(model, x, cfg["method"])), x


def ideal_metrics(cfg, inst, st, x):
    sim = V3.make_sim(cfg["method"], inst, st, cfg["lam"])
    return sim.metrics(sim.probs(x, V3.kind_of(cfg["method"])))


def load_test_insts(n):
    idata = V3.load_instances(DATA)
    by = {i["seed"]: i for i in V3.insts_of(idata, SIZE, "test")}
    miss = [s for s in SEEDS[:n] if s not in by]
    _need(not miss, f"tesztpéldányok: {miss}")
    return [by[s] for s in SEEDS[:n]]


def statevector_check(cfg, inst, idict, x, qc):
    """Független ellenőrzés: Aer statevector a logikai áramkörön (bitsorrend + optimum) vs a projekt exact szimulátora."""
    from qiskit import QuantumCircuit
    from qiskit_aer import AerSimulator
    q = qc.remove_final_measurements(inplace=False)
    q.save_statevector()
    sv = np.asarray(AerSimulator(method="statevector").run(q).result().get_statevector())
    pr = np.abs(sv) ** 2
    counts = {format(i, "012b"): float(v) for i, v in enumerate(pr) if v > 1e-15}
    mm = metrics_from_counts(inst, counts)
    ex = ideal_metrics(cfg, inst, idict["exact"], x)
    cm = H.counts_metrics(D.build_model(inst, "cp"), idict["exact"], counts)
    return dict(sv_p_opt=mm["p_opt_raw"], sv_feas=mm["feasible"], ex_p_opt=ex["p_opt"], ex_feas=ex["feasible"],
                d_p_opt=abs(mm["p_opt_raw"] - ex["p_opt"]), d_feas=abs(mm["feasible"] - ex["feasible"]),
                d_cm=abs(cm["p_opt_raw"] - mm["p_opt_raw"]) + abs(cm["feasible_raw"] - mm["feasible"]))


def selftest(cfgs, insts):
    log("=== önellenőrzés ===")
    sens = V3.load_json(os.path.join(HERE, "lambda_sens.json"))
    seeds_t = sens["meta"]["seeds_test"]
    worst = 0.0
    # 1) statevector vs exact szimulátor, minden konfiguráció x minden példány
    for cfg in cfgs:
        w = 0.0
        for idict in insts:
            inst = make_inst(idict)
            qc, x = logical(cfg, inst)
            c = statevector_check(cfg, inst, idict, x, qc)
            w = max(w, c["d_p_opt"], c["d_feas"], c["d_cm"])
        worst = max(worst, w)
        log(f"  statevector vs exact + counts_metrics vs metrics_from_counts: {cfg['label']:20s} max |Δ| = {w:.2e}")
    # 2) lambda_sens.json: pen 2gmax r3 (a projekt rámpa) és a sens-ből vett rámpák
    for cfg in cfgs:
        if cfg["method"] == "pen" and "sens" in cfg["ramp_src"] or cfg["label"] == "pen r3 λ=2γmax":
            key = f"{cfg['r']}|{cfg['lam']}"
            ref = sens["entries"][key]["test"]["p_opt"]
            tag = "lambda_sens.json"
            if cfg["label"] == "pen r3 λ=2γmax":
                e3 = sens["entries"][key]
                log(f"  (megj.: sens 3|2gmax rámpa ({e3['dg']}, {e3['db']}) vs projekt ({cfg['dg']}, {cfg['db']}))")
            d = max(abs(ideal_metrics(cfg, make_inst(i), i["exact"], V3.ramp(cfg["dg"], cfg["db"], cfg["r"]))["p_opt"]
                        - ref[seeds_t.index(i["seed"])]) for i in insts)
            worst = max(worst, d)
            log(f"  ideális P(opt) vs {tag}[{key}] (15 példány): max |Δ| = {d:.2e}")
    # 3) KM r3, r6: a projekt fixed_ramp.json sorai (ha vannak) és lambda_sens km.recomputed
    fr = V3.rows_of(os.path.join(DATA, "fixed_ramp.json"))
    for cfg in cfgs:
        if cfg["method"] != "cp_seq":
            continue
        rows = {x["seed"]: x["p_opt"] for x in fr if (x["p"], x["m"]) == SIZE and x["method"] == "cp_seq" and x["r"] == cfg["r"]
                and x.get("select") == "sel12"}
        if len(rows) < len(insts):
            log(f"  fixed_ramp.json: KM r={cfg['r']}: {len(rows)} sor, nem elég az összevetéshez")
            continue
        d = max(abs(ideal_metrics(cfg, make_inst(i), i["exact"], V3.ramp(cfg["dg"], cfg["db"], cfg["r"]))["p_opt"] - rows[i["seed"]])
                for i in insts)
        worst = max(worst, d)
        log(f"  ideális P(opt) vs fixed_ramp.json: {cfg['label']}: max |Δ| = {d:.2e}")
        km = sens["km"].get(str(cfg["r"]))
        if km and "recomputed" in km:
            d2 = max(abs(ideal_metrics(cfg, make_inst(i), i["exact"], V3.ramp(cfg["dg"], cfg["db"], cfg["r"]))["p_opt"]
                         - km["recomputed"][seeds_t.index(i["seed"])]) for i in insts)
            worst = max(worst, d2)
            log(f"  ideális P(opt) vs lambda_sens.json km[{cfg['r']}].recomputed: max |Δ| = {d2:.2e}")
    ok = worst < TOL
    log(f"ÖNELLENŐRZÉS: legnagyobb eltérés {worst:.2e} -> {'RENDBEN' if ok else 'HIBA'}")
    return ok


# ----------------------------------------------------------------------------
# Zajos futás
# ----------------------------------------------------------------------------
class Ctx:
    def __init__(self):
        from qiskit_aer import AerSimulator
        self.lay = V3.hw_setup(DATA)
        self.tgt = H.get_fake().target
        self.tgt12 = V3.ring_target(self.tgt, self.lay["ring"])
        self.noisy = AerSimulator.from_backend(H.get_fake(), method="density_matrix", max_parallel_threads=V3.AER_THREADS)


def run_one(ctx, cfg, idict):
    inst = make_inst(idict)
    st = idict["exact"]
    qc, x = logical(cfg, inst)
    t12, bs, czs = V3.transpile_pinned_all(qc, ctx.tgt12, ctx.lay["layout"])
    ideal = ideal_metrics(cfg, inst, st, x)
    full = V3.embed(t12, ctx.lay["ring"], ctx.tgt.num_qubits)
    circ = H.schedule(full, dd=False)
    sd = T.seed_of("lamnoisy", inst["seed"], cfg["label"], cfg["r"], "dd0")
    ts = time.time()
    counts = ctx.noisy.run(circ, shots=SHOTS, seed_simulator=sd).result().get_counts()
    mt = metrics_from_counts(inst, counts)
    cm = H.counts_metrics(D.build_model(inst, "cp"), st, counts)
    assert abs(cm["p_opt_raw"] - mt["p_opt_raw"]) < 1e-12 and abs(cm["feasible_raw"] - mt["feasible"]) < 1e-12, "metrika-eltérés"
    return dict(seed=inst["seed"], label=cfg["label"], cz=min(czs), best_seed=bs, depth=int(t12.depth()), seed_simulator=sd,
                feasible=mt["feasible"], p_opt_raw=mt["p_opt_raw"], p_opt_post=mt["p_opt_post"], n_feasible=mt["n_feasible"],
                n_opt=mt["n_opt"], ideal_feasible=ideal["feasible"], ideal_p_opt=ideal["p_opt"],
                ideal_post=ideal["p_opt_given_feasible"], sim_time=time.time() - ts)


# ----------------------------------------------------------------------------
# Statisztika + jelentés
# ----------------------------------------------------------------------------
def t_ci(v):
    v = np.asarray(v, float)
    n = len(v)
    mu = float(v.mean())
    if n < 2:
        return mu, mu, mu
    from scipy import stats
    h = float(stats.t.ppf(0.975, n - 1) * v.std(ddof=1) / math.sqrt(n))
    return mu, mu - h, mu + h


def pc(x, d=2):
    return f"{100 * x:.{d}f}".replace(".", ",") + "%"


def pci(v, d=2):
    mu, lo, hi = t_ci(v)
    return f"{pc(mu, d)} [{pc(lo, d)}; {pc(hi, d)}]"


def make_md(cfgs, rows, n_inst, reduced):
    by = {}
    for r in rows:
        by.setdefault(r["label"], {})[r["seed"]] = r
    seeds = [s for s in SEEDS[:n_inst] if all(s in by.get(c["label"], {}) for c in cfgs)]
    g = lambda lab, key: np.array([by[lab][s][key] for s in seeds], float)   # noqa: E731
    md = ["# Zajos (FakeKingston) KM vs erősebb büntetőtagos változatok", ""]
    md += [f"{len(seeds)} példány (seed: {', '.join(map(str, seeds))}), 12 qubit, p=4, m=2, FakeKingston density_matrix, ALAP, DD nélkül, "
           f"{SHOTS} minta, rögzített gyűrű/elrendezés, a legkevesebb CZ-t adó 10 fordítómag. "
           "Átlagok mellett példányszintű 95%-os t-CI.", ""]
    if reduced:
        md += [f"**Csökkentett minta:** a teljes futás 60 percnél tovább tartott volna, ezért csak az első {n_inst} példány szerepel.", ""]
    md += ["## Konfigurációk", "", "| konfiguráció | λ | Δγ | Δβ | rámpa forrása |", "|---|---|---|---|---|"]
    for c in cfgs:
        md.append(f"| {c['label']} | {c['lam'] or 'KM'} | {c['dg']} | {c['db']} | {c['ramp_src']} |")
    md += ["", "## Fő táblázat (zajos: átlag [95% CI]; ideális: átlag)", "",
           "| konfiguráció | CZ | érvényes (zajos) | nyers P(opt) zajos | utószűrt P(opt) zajos | érvényes ideális | nyers P(opt) ideális | utószűrt P(opt) ideális |",
           "|---|---|---|---|---|---|---|---|"]
    for c in cfgs:
        l = c["label"]
        md.append(f"| {l} | {g(l, 'cz').mean():.0f} | {pci(g(l, 'feasible'), 1)} | {pci(g(l, 'p_opt_raw'))} | {pci(g(l, 'p_opt_post'))} | "
                  f"{pc(g(l, 'ideal_feasible').mean(), 1)} | {pc(g(l, 'ideal_p_opt').mean())} | {pc(g(l, 'ideal_post').mean())} |")

    def diffs(km_label):
        md.extend(["", f"## Párosított különbségek: {km_label} − pen (KM-előny, százalékpont)", "",
                   "| pen-változat | nyers: átlag [95% CI] | KM győz (nyers) | utószűrt: átlag [95% CI] | KM győz (utószűrt) | ideális nyers Δ | ideális utószűrt Δ |",
                   "|---|---|---|---|---|---|---|"])
        for c in cfgs:
            if c["method"] != "pen":
                continue
            l = c["label"]
            dr = g(km_label, "p_opt_raw") - g(l, "p_opt_raw")
            dp = g(km_label, "p_opt_post") - g(l, "p_opt_post")
            ir = (g(km_label, "ideal_p_opt") - g(l, "ideal_p_opt")).mean()
            ip = (g(km_label, "ideal_post") - g(l, "ideal_post")).mean()
            md.append(f"| {l} | {pci(dr)} | {int((dr > 0).sum())}/{len(seeds)} | {pci(dp)} | {int((dp > 0).sum())}/{len(seeds)} | "
                      f"{pc(ir)} | {pc(ip)} |")
    diffs("KM r3")
    diffs("KM r6")
    md += ["", "Megjegyzés: a KM r = 6 összevetése a r = 6-os pen-változatokkal a méltányos (azonos mélységű) pár; "
           "a KM r = 3 mindkét mélységű pen-változattal össze van vetve a fenti két táblázatban.", ""]
    md += ["**Korlát:** a FakeKingston-modell nem tartalmaz áthallást (crosstalk) és koherens hibát. A korábbi mérések szerint a valódi gép "
           "twirling nélkül a KM r = 3-on kicsit jobb volt ennél a zajos szimulációnál (érvényes 37,6% a szimulált 34–36% helyett), "
           "ezért ez a jóslat inkább óvatos a KM-re nézve.", ""]
    return "\n".join(md)


def main():
    V3.set_low_priority()
    args = sys.argv[1:]
    n_inst = int(args[args.index("--n-inst") + 1]) if "--n-inst" in args else len(SEEDS)
    cfgs = build_configs()
    insts = load_test_insts(n_inst)
    for c in cfgs:
        log(f"  {c['label']:20s} method={c['method']} r={c['r']} lam={c['lam']} dg={c['dg']} db={c['db']}  [{c['ramp_src']}]")
    if "--md-only" in args:
        d = V3.load_json(JSON)
        open(MD, "w", encoding="utf-8").write(make_md(cfgs, d["rows"], d["meta"]["n_inst"], d["meta"].get("reduced", False)) + "\n")
        return
    ok = selftest(cfgs, insts)
    if not ok:
        raise SystemExit("önellenőrzés sikertelen, nem futtatok")
    if "--selftest" in args:
        t0 = time.time()
        ctx = Ctx()
        log(f"setup {time.time()-t0:.0f}s")
        for c in (cfgs[0], cfgs[5]):
            t0 = time.time()
            row = run_one(ctx, c, insts[0])
            log(f"időmérés: {c['label']} seed {row['seed']}: összesen {time.time()-t0:.0f}s (sim {row['sim_time']:.0f}s) CZ={row['cz']} "
                f"feas={row['feasible']:.3f} Popt={row['p_opt_raw']:.4f} post={row['p_opt_post']:.4f}")
        return
    ctx = Ctx()
    meta = dict(backend="FakeKingston density_matrix, ALAP, DD off", shots=SHOTS, seeds=SEEDS[:n_inst], n_inst=n_inst,
                reduced=n_inst < len(SEEDS), configs=cfgs, ring=ctx.lay["ring"], layout=ctx.lay["layout"],
                seed_rule="seed_simulator = crc32('lamnoisy'|seed|label|r|dd0) % 2^31")
    rows = []
    if os.path.exists(JSON):
        d = V3.load_json(JSON)
        rows = d["rows"]
    done = {(r["seed"], r["label"]) for r in rows}
    t0 = time.time()
    total = n_inst * len(cfgs)
    for idict in insts:
        for c in cfgs:
            if (idict["seed"], c["label"]) in done:
                continue
            row = run_one(ctx, c, idict)
            rows.append(row)
            done.add((idict["seed"], c["label"]))
            V3.save_json(JSON, dict(meta=meta, rows=rows))
            log(f"[{time.time()-t0:7.0f}s] {len(done)}/{total} seed {row['seed']} {c['label']:20s} CZ={row['cz']} feas={row['feasible']:.3f} "
                f"Popt={row['p_opt_raw']:.4f} post={row['p_opt_post']:.4f} ideal={row['ideal_p_opt']:.4f} [{row['sim_time']:.0f}s]")
    meta["time_s"] = time.time() - t0
    V3.save_json(JSON, dict(meta=meta, rows=rows))
    open(MD, "w", encoding="utf-8").write(make_md(cfgs, rows, n_inst, meta["reduced"]) + "\n")
    log(f"KÉSZ {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
