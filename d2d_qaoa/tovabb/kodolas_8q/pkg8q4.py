"""8q4: a b8 (bináris kód, büntetőtag, X-keverő, λ = γmax+1) mélységskálája a hardveren a c8_r3 ellen. Semmit nem küld be.

Lépések (a sorrend a pre-regisztráció része):
  python pkg8q4.py --costs       # a b8_r6/r8/r10 költsége egy kiválasztó példányon (csak fordítás; a terv előtt, a realitás-ellenőrzéshez)
  python pkg8q4.py --instances   # 43 új példány 1402-től
  python pkg8q4.py --terv        # csomag4/terv_8q4.md + .sha256
  python pkg8q4.py --build       # ISA-k, qpy, manifest (lövés/kar a 30 s-os szabállyal)
  python pkg8q4.py --predict     # M1 (12. futás kalibrációja) minden áramkörre, leíró
  python pkg8q4.py --freeze      # predictions_8q4.json + .sha256 + hashes_8q4.sha256
  python pkg8q4.py --selftest    # a kiértékelő önteszte, minden ág
"""
import hashlib
import json
import math
import os
import shutil
import sys
import time
import zlib

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import enc8 as E  # noqa: E402

V3, V, D = E.V3, E.V, E.D
PKG4 = os.path.join(HERE, "csomag4")
QPYD = os.path.join(PKG4, "qpy")
ISAD = os.path.join(PKG4, "isa")
PKG1 = os.path.join(HERE, "csomag")
PKG2 = os.path.join(HERE, "csomag2")
PKG3 = os.path.join(HERE, "csomag3")
FETCH12 = os.path.join(PKG3, "runs", "fetch_dc69eklhdvas73bs4npg")
TAG = "d2d_8q4"
N_INST = 43
B8_RS = (6, 8, 10)
LAM = "gmax+1"
SPAM_SHOTS = 512
ANCHOR_SHOTS = 512
BUDGET_S = 30.0
REP_DELAY_S = 250e-6
ALPHA = 0.05
ARMS = ["c8_r3"] + [f"b8_r{r}" for r in B8_RS]
# Williams-féle kiegyensúlyozott latin négyzet 4 karra (minden kar minden pozícióban és minden kar után egyszer), példányonként ciklikusan
WILLIAMS = [[0, 1, 3, 2], [1, 2, 0, 3], [2, 3, 1, 0], [3, 0, 2, 1]]
SIGMAS = (0.0327, 0.040)       # a párosított különbség szórása 656 lövésnél (a 8q3-é, és egy óvatosabb)
DELTAS = (0.005, 0.010, 0.017, 0.025)
RHO = 0.5                      # a három Δ_r korrelációja (a közös c8 tag miatt; érzékenység: 0 és 0,8)


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def pc(x, d=1):
    return f"{100 * x:.{d}f}".replace(".", ",")


# ----------------------------------------------------------------------------------------------
# M1 a 12. futás kalibrációjával
# ----------------------------------------------------------------------------------------------
def m1_run12():
    import noisy8 as N
    import pkg8q3 as P3
    if "run12" not in N._CAL:
        cj = E.load_json(os.path.join(FETCH12, "job_meta.json"))["calibration_at_job_time"]
        N._CAL["run12"] = N.C.Cal(cj, P3.spam_from(os.path.join(FETCH12, "counts_8q3.json")), N.RING)
    return N


def sim_full(full, decoder, opt):
    import pkg8q3 as P3
    N = m1_run12()
    ops, perm = N.extract_full(full)
    q, info = N.sim_m1(ops, perm, "run12", N.m1_params())
    pv = N.marginal(q, perm)
    pid = N.marginal(N.C.ideal_probs(ops), perm)
    return P3.metrics_of(pv, decoder, opt), pv, P3.metrics_of(pid, decoder, opt), info["dur_us"]


# ----------------------------------------------------------------------------------------------
# Áramkörök
# ----------------------------------------------------------------------------------------------
def ramp_of(r):
    if r == 6:
        e = E.load_json(os.path.join(HERE, "ramps8_selection.json"))["entries"][f"bin|6|{LAM}"]
    else:
        e = E.load_json(os.path.join(PKG4, "ramps_b8_8q4.json"))["entries"][f"bin|{r}|{LAM}"]
    return e["dg"], e["db"]


def logical_circuit(idict, arm):
    import hwcost8 as HC
    if arm == "c8_r3":
        return HC.circuits_for(idict, "c8", 3, None)
    r = int(arm.split("_r")[1])
    inst = E.V.inst_from_json(idict)
    dg, db = ramp_of(r)
    m = E.model8(inst, "bin", E.lam_value(inst, LAM))
    return E.with_measure(E.pen8_circuit(m, V3.ramp(dg, db, r)))


_T = {}


def compile_render(idict, arm, name):
    import pkg8
    N = m1_run12()
    if "tgt" not in _T:
        ring = E.load_json(os.path.join(E.ROOT, "results_v3", "hw_layout.json"))["ring"]
        _T["tgt"] = V3.ring_target(V3.H.get_fake().target, ring)
        _T["hc"] = E.load_json(os.path.join(HERE, "hwcost8.json"))
    fam = "c8" if arm == "c8_r3" else "b8"
    qc = logical_circuit(idict, arm)
    t, bs, czs = V3.transpile_pinned_all(qc, _T["tgt"], _T["hc"]["layouts"][fam]["layout"], list(range(10)))
    ops, perm = N.local_ops(t)
    sch = N.C.to_sched(ops, N.cal("run12"))
    full = pkg8.render8(ops, perm, name, sch)
    ops2, perm2 = N.extract_full(full)
    assert perm2 == perm
    assert float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - N.marginal(N.C.ideal_probs(ops), perm)).max()) < 1e-9
    return t, full, czs, bs


def run_costs():
    idict = E.instances("selection", 1)[0]
    tgt = V3.H.get_fake().target
    out = {}
    for arm in ARMS:
        t, full, czs, bs = compile_render(idict, arm, f"cost_{arm}")
        out[arm] = dict(cz=min(czs), duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
                        proxy=float(V3.H.success_proxy(full)[0]))
        print(arm, out[arm], flush=True)
    E.save_json(os.path.join(PKG4, "costs_8q4.json"), dict(instance=idict["seed"], arms=out))


# ----------------------------------------------------------------------------------------------
# Példányok
# ----------------------------------------------------------------------------------------------
def used_hw_ids():
    import pkg8q3 as P3
    used = P3.used_hw_ids()
    used["12. futás (8q3)"] = [f"12q_{s}" for s in E.load_json(os.path.join(PKG3, "circuits_manifest_8q3.json"))["instances"]]
    return used


def run_instances():
    used = used_hw_ids()
    ids12 = sorted({int(x.split("_")[1]) for v in used.values() for x in v if x.startswith("12q_")})
    seed = 1402
    assert seed > max(ids12)
    log = dict(seed_first=seed, tried=0, rej_greedy_optimal=0, rej_p_rand=0, rej_opt_refuses=0, rej_n_opt=0, kept=0)
    pool = []
    while len(pool) < N_INST:
        inst = V.make_instance_v2(4, 2, seed)
        st = V.exact_stats(inst)
        gc = D.assign_cost(inst, D.greedy_assign(inst))
        log["tried"] += 1
        r_g, r_p = bool(gc == st["opt"]), bool(st["p_rand_feasible"] > V.P_RAND_MAX)
        log["rej_greedy_optimal"] += int(r_g)
        log["rej_p_rand"] += int(r_p)
        if not (r_g or r_p):
            if st["opt_refuses"]:
                log["rej_opt_refuses"] += 1
            elif st["n_opt"] != 1:
                log["rej_n_opt"] += 1
            else:
                d = V.inst_to_json(inst, st)
                d["pool_index"] = len(pool)
                pool.append(d)
                log["kept"] += 1
        seed += 1
    log["seed_last"] = seed - 1
    for x in pool:
        assert x["seed"] not in ids12
    E.save_json(os.path.join(PKG4, "instances_8q4.json"),
                dict(rule="1402-től ID-sorrendben, a 8q2/8q3 szűrőjével (v3-szűrő + egyedi, nem elutasító optimum), az első 43",
                     excluded_hardware=used, excluded_12q_ids=ids12, excluded_selection=[i["seed"] for i in E.instances("selection")],
                     filter_log=log, pool=pool))
    print(log)
    print([x["seed"] for x in pool])


def chosen_instances():
    return E.load_json(os.path.join(PKG4, "instances_8q4.json"))["pool"][:N_INST]


# ----------------------------------------------------------------------------------------------
# Döntés (Holm) és erő
# ----------------------------------------------------------------------------------------------
def holm(pvals, alpha=ALPHA):
    """Holm–Bonferroni lépcsős eljárás. pvals: {kulcs: p}. Vissza: {kulcs: (elutasítva?, korrigált p)}."""
    keys = sorted(pvals, key=lambda k: pvals[k])
    m = len(keys)
    out, stop, prev = {}, False, 0.0
    for i, k in enumerate(keys):
        adj = min(1.0, max(prev, (m - i) * pvals[k]))
        prev = adj
        rej = (not stop) and pvals[k] <= alpha / (m - i)
        if not rej:
            stop = True
        out[k] = (rej, adj)
    return out


def shot_adjusted_sigma(sigma656, n, p_c8=0.0696, p_b8=0.0524):
    s656 = (p_c8 * (1 - p_c8) + p_b8 * (1 - p_b8)) / 656
    sn = (p_c8 * (1 - p_c8) + p_b8 * (1 - p_b8)) / n
    return math.sqrt(max(sigma656 ** 2 - s656 + sn, 1e-12))


def power_holm(delta, sigma, N, rho=RHO, n_mc=200000, seed=11):
    from scipy.stats import t as tdist
    rng = np.random.default_rng(seed)
    cov = sigma ** 2 * (rho * np.ones((3, 3)) + (1 - rho) * np.eye(3))
    L = np.linalg.cholesky(cov)
    allkm = anykm = 0
    each = np.zeros(3)
    anyb8 = 0
    B = 20000
    for _ in range(n_mc // B):
        z = rng.standard_normal((B, N, 3)) @ L.T + delta
        m = z.mean(1)
        s = z.std(1, ddof=1)
        tt = m / (s / math.sqrt(N))
        p = 2 * tdist.sf(np.abs(tt), N - 1)
        order = np.argsort(p, 1)
        ps = np.take_along_axis(p, order, 1)
        thr = ALPHA / np.array([3, 2, 1])
        ok = ps <= thr
        ok = np.cumprod(ok, 1).astype(bool)          # a lépcső első nem-elutasításánál megáll
        rej = np.zeros_like(ok)
        np.put_along_axis(rej, order, ok, 1)
        km = rej & (m > 0)
        b8 = rej & (m < 0)
        allkm += km.all(1).sum()
        anykm += km.any(1).sum()
        each += km.sum(0)
        anyb8 += b8.any(1).sum()
    tot = (n_mc // B) * B
    return dict(p_all_km=allkm / tot, p_any_km=anykm / tot, p_each_km=float(each.mean() / tot), p_any_b8=anyb8 / tot)


# ----------------------------------------------------------------------------------------------
# Terv
# ----------------------------------------------------------------------------------------------
NOT_SIG = ("A c8_r3 − b8_r{r} nyers P(opt)-különbség példányátlaga X pont; a Holm-korrekció után a különbség nem szignifikáns "
           "(korrigált p = P). Ez nem jelenti, hogy a két kar egyforma: ekvivalenciát ez a próba nem vizsgál.")
NO_REPEAT = ("Ugyanezen döntés alatt nincs ismétlés és nincs összevonás más futásokkal (a 8q3-mal sem). Egy esetleges új mérés új, előre "
             "rögzített terv.")


def est_shots():
    co = E.load_json(os.path.join(PKG4, "costs_8q4.json"))["arms"]
    per = sum(co[a]["duration_us"] * 1e-6 + REP_DELAY_S for a in ARMS)
    fixed = 2 * SPAM_SHOTS * (3e-6 + REP_DELAY_S) + ANCHOR_SHOTS * (co["c8_r3"]["duration_us"] * 1e-6 + REP_DELAY_S)
    n = 2000
    while True:
        m = fixed + N_INST * n * per
        b = max(1.047 * m + 3.95, 1.29 * m)
        if b <= BUDGET_S:
            return n, m, b
        n -= 16


def render_terv():
    co = E.load_json(os.path.join(PKG4, "costs_8q4.json"))
    ins = E.load_json(os.path.join(PKG4, "instances_8q4.json"))
    rp = E.load_json(os.path.join(PKG4, "ramps_b8_8q4.json"))
    n, m, b = est_shots()
    sig_n = {s: shot_adjusted_sigma(s, n) for s in SIGMAS}
    pw = {}
    for s in SIGMAS:
        for d in (0.0,) + DELTAS:
            pw[f"{s}|{d}"] = power_holm(d, sig_n[s], N_INST)
    sens = {f"rho{rho}|{d}": power_holm(d, sig_n[SIGMAS[0]], N_INST, rho=rho) for rho in (0.0, 0.8) for d in (0.010, 0.017)}
    E.save_json(os.path.join(PKG4, "power_8q4.json"), dict(n_est=n, sigma_n=sig_n, rho=RHO, table=pw, sensitivity=sens))
    s6 = E.load_json(os.path.join(HERE, "ramps8_selection.json"))["entries"][f"bin|6|{LAM}"]
    L = []
    w = L.append
    w("# 8q4: a b8 mélységskálája a hardveren a c8_r3 ellen, előre rögzített terv\n")
    w("Készült az áramkörök végleges építése, a jóslat (M1) és minden 8q4-hardveradat előtt; a hash-e a `terv_8q4.sha256`-ban.\n")
    w("## Kérdés\n")
    w("A 8q3-ban (12. futás) a c8_r3 − b8_r6 különbség +1,72 pont [1,02; 2,42] volt, de a b8 nyertese a kiválasztási rács szélén (r = 6) "
      "volt, és az M1 szerint r-rel még nőne. **Van-e olyan b8-mélység, ahol a büntetőtagos kar a gépen utoléri a c8_r3-at?**\n")
    w("## Karok (modellfüggetlen mélységválasztás)\n")
    w("- `c8_r3` (referencia): bináris kód, 3 szintű KM-keverő, a csomag2/3 szabályával fordítva.")
    w(f"- `b8_r6`, `b8_r8`, `b8_r10`: ugyanaz a bináris kód és dekódolás, büntetőtag λ = γmax+1 (a 8q3 nyertes λ-ja), X-keverő, |+⟩-kezdés.")
    w(f"  - **Rámpák** (a meglévő szabály: `V3.select_ramp_full`, energiaszabály a 10 kiválasztó példányon, ideális szimuláció, M1 nélkül): "
      f"r = 6: (Δγ, Δβ) = ({str(round(s6['dg'], 2)).replace('.', ',')}; {str(round(s6['db'], 2)).replace('.', ',')}) a `ramps8_selection.json`-ból; r = 8 és r = 10: a rács a `ramps8_selection.json`-ban "
      "r ≤ 6-ig volt meg, ezért ugyanazzal a szabállyal most számoltam (`ramps_b8_8q4.json`): "
      + "; ".join(f"r = {e['r']}: ({str(round(e['dg'], 2)).replace('.', ',')}; {str(round(e['db'], 2)).replace('.', ',')}), belső optimum: {'igen' if e['interior'] else 'nem'}" for e in rp["entries"].values() if e["r"] in (8, 10)) + ".")
    w("- **Költség** (az 1002-es kiválasztó példányon, FakeKingston, level 3, 10 mag, a 12 qubites gyűrű; `costs_8q4.json`):\n")
    w("| kar | CZ | időtartam (µs) | sikerproxy |")
    w("|---|---|---|---|")
    for a in ARMS:
        c = co["arms"][a]
        w(f"| `{a}` | {c['cz']} | {pc(c['duration_us'] / 100)} | {c['proxy']:.3f}".replace(".", ",", 1) + " |")
    w("")
    w("  A b8_r10 (764 CZ, 30 µs) a gépen futtatható méret: a projekt 5. futása a 12 qubites KM-et r = 8-ig futtatta, a 12 qubites r = 6 "
      "(807 CZ) is futott már. A várható jel viszont kicsi (a sikerproxy 0,21); a kar a mélységprofil mérésére kell, nem a b8 javítására.")
    w("- **Elrendezés:** ugyanaz a 12 fizikai qubit (51–52–53–54–55–59–75–74–73–72–71–58); a c8 a saját, a b8 a saját (8q3) logikai "
      "elrendezésével (`hwcost8.json`: c8 → [54, 55, 59, 75, 52, 53, 74, 73], b8 → [54, 55, 53, 59, 52, 75, 51, 74]); explicit 16 dt-s ALAP-várakozások.")
    w("- Twirl, mérés-twirl és DD kikapcsolva; egy job; tag `d2d_8q4`.")
    w("- **Sorrend:** példányonként a négy kar egy Williams-féle kiegyensúlyozott latin négyzet sora szerint (sorok: c8, b6, b10, b8 / b6, b8, c8, b10 / "
      "b8, b10, b6, c8 / b10, c8, b8, b6), a példányok sorrendjében ciklikusan; így minden kar minden pozícióban és minden másik kar után közel "
      "egyformán gyakran fut, és a sodródás nem egy karon csapódik le.")
    w(f"- **Horgony:** a `csomag\\qpy\\c8_r3__i1013.qpy` bájtra azonosan, {ANCHOR_SHOTS} lövés (10./11./12. futás: 10,12 / 10,25 / 11,33%), leíró. SPAM 2 × 512.")
    w(f"- **Lövés:** a legnagyobb 16-tal osztható szám, amellyel a becsült elszámolt idő (max(1,047·modell + 3,95 s; 1,29·modell)) a megépített "
      f"áramkörökkel ≤ {BUDGET_S:.0f} s; az 1002-es példány hosszaival **{n} lövés / kar / példány**, {N_INST * 4 + 3} pub, becsült elszámolt idő "
      f"{pc(b / 100)} s. A végleges számot a manifest rögzíti (a példányok közti hosszeltérés miatt legfeljebb 16-tal kevesebb lehet).\n")
    fl = ins["filter_log"]
    w("## Példányok\n")
    w(f"- 1402-től ID-sorrendben, ugyanazzal a szűrővel (v3-szűrő, egyedi, nem elutasító optimum), az első **N = {N_INST}** "
      f"({fl['seed_first']}–{fl['seed_last']}, {fl['tried']} mag; elutasítva: mohó optimális {fl['rej_greedy_optimal']}, véletlen P(opt) > 0,02 "
      f"{fl['rej_p_rand']}, elutasító optimum {fl['rej_opt_refuses']}, nem egyedi {fl['rej_n_opt']}).")
    w(f"- **A {N_INST} példány:** " + ", ".join(str(x["seed"]) for x in ins["pool"]) + ".")
    w(f"- **Kizárva** (hardveren már futott): {len(ins['excluded_12q_ids'])} különböző (4,2)-es példány — a 30 v3-tesztpéldány (1013–1064), "
      "a 8q2 86 példánya (1065–1247) és a 8q3 86 példánya (1248–1401) —, továbbá a 15 qubites és a régi v2-példányok, és a 10 kiválasztó "
      "példány. Mindegyik mag < 1402. A teljes lista: `instances_8q4.json`.\n")
    w("## Döntési szabályok (elsődleges, előre rögzítve)\n")
    w("Példányonként Δ_r,i = c8_r3,i − b8_r,i (nyers P(opt), korrekció nélkül), r = 6, 8, 10. Három párosított t-próba a példányokon "
      f"(df = N − 1 = {N_INST - 1}, s = minta-szórás), kétoldali p-értékkel, **Holm-korrekcióval** a háromra, családi α = 5%: a p-értékeket "
      "növekvő sorrendbe téve a k-adikat α/(4 − k)-val vetjük össze, és az első el nem utasításnál megállunk (a többi sem elutasított).\n")
    w("- Elutasított Δ_r, pozitív átlaggal: **„a KM jobb r-en”**; elutasított, negatív átlaggal: **„a b8 r-en jobb”**; el nem utasított: "
      "**„r-nél nincs kimutatható különbség”**.")
    w("- Ha mindhárom „a KM jobb”: az ítélet **„a KM minden vizsgált b8-mélységnél jobb”**.")
    w("- A „nincs kimutatható különbség” értelmezése (szó szerint, r-enként kitöltve):")
    w(f"  > „{NOT_SIG}”")
    w(f"- {NO_REPEAT}")
    w(f"- **Teljesség:** mind a {N_INST} példány mind a négy karja kell, a manifest szerinti pontos lövésszámmal; részleges job = nincs adat.")
    w("- **Alapvonal-döntés nincs.**")
    w("- **Leíró (nem döntés):** a b8 nyers P(opt)-ja r szerint (a hardveres mélységprofil, a maximum helye), az érvényes arány, az utószűrt "
      "P(opt), a hardver/M1 arány karonként, a Δ_r > 0 példányok száma, a Holm-korrigált p-értékek és a 95%-os t-intervallumok r-enként, "
      "a b8_r6 a 8q3-hoz képest (csak leíró, összevonás nincs), a horgony.")
    w("- **Kiértékelő:** `eval8q4.py`; leáll a hash-eltérésnél, hiányzó vagy nem üres `problems` mezőnél, duplikált, ismeretlen vagy hiányzó "
      f"pubnál, lövésszám-eltérésnél és N ≠ {N_INST}-nál.\n")
    w("## Erő (Monte Carlo, 200 000 húzás, Holm-korrekcióval)\n")
    w(f"σ = a párosított különbség szórása; a 8q3-ban 656 lövésnél 3,27 pont, és egy óvatosabb 4,0. A {n} lövésre átszámolva (több lövészaj): "
      f"{pc(sig_n[SIGMAS[0]], 2)}, illetve {pc(sig_n[SIGMAS[1]], 2)} pont. A három Δ_r korrelációja ρ = {str(RHO).replace('.', ',')} (a közös c8 tag miatt). "
      "A valódi Δ mindhárom mélységen ugyanaz. „Mindhárom”: P(a KM minden mélységnél jobb); „egy adott r”: P(az adott Δ_r „a KM jobb”).\n")
    w("| σ (656 lövésnél) | valódi Δ (pont) | P(mindhárom: KM jobb) | P(egy adott r: KM jobb) | P(legalább egy: KM jobb) | P(bármelyik: b8 jobb) |")
    w("|---|---|---|---|---|---|")
    for s in SIGMAS:
        for d in (0.0,) + DELTAS:
            r = pw[f"{s}|{d}"]
            w(f"| {pc(s, 2)} | {pc(d)} | {pc(r['p_all_km'], 0)}% | {pc(r['p_each_km'], 0)}% | {pc(r['p_any_km'], 0)}% | {pc(r['p_any_b8'], 1)}% |")
    w("")
    w("A Δ = 0 sor a családi első fajú hiba (≤ 5%). Érzékenység a korrelációra (σ = 3,27): " +
      "; ".join(f"ρ = {k.split('|')[0][3:].replace('.', ',')}, Δ = {pc(float(k.split('|')[1]))}: mindhárom {pc(v['p_all_km'], 0)}%" for k, v in sens.items()) + ".\n")
    r17a, r17b = pw[f"{SIGMAS[0]}|0.017"], pw[f"{SIGMAS[1]}|0.017"]
    r10a = pw[f"{SIGMAS[0]}|0.01"]
    w(f"**Értékelés:** 1,7 pontos valódi különbséget (a 8q3-ban mértet) egy adott mélységen {pc(r17a['p_each_km'], 0)}% (σ = 3,27), illetve "
      f"{pc(r17b['p_each_km'], 0)}% (σ = 4,0) eséllyel mutat ki a terv, mindhárom mélységen együtt {pc(r17a['p_all_km'], 0)}%, illetve "
      f"{pc(r17b['p_all_km'], 0)}% eséllyel; 1,0 pontosat egy mélységen csak {pc(r10a['p_each_km'], 0)}%-kal, 0,5 pontosat gyakorlatilag nem. "
      "Egy „nincs kimutatható különbség” ítélet ezért nem jelent ekvivalenciát; r = 8-on és 10-en a valódi különbség kisebb vagy nagyobb is "
      "lehet, mint r = 6-on.\n")
    w("## Jóslat (az áramkörök után, leíró)\n")
    w("- M1 (`fit_M1.json`) a **12. futás** (`dc69eklhdvas73bs4npg`) `calibration_at_job_time` kalibrációjával és SPAM-jával, minden áramkörre. "
      "A döntéseket nem befolyásolja.")
    w("- **Előre kimondva:** a 12. futáson az M1 a b8_r6-ot túlbecsülte (hardver/M1 = 0,83), a c8_r3-at kevésbé (0,91); a mélyebb b8-karokon "
      "a túlbecslés várhatóan nagyobb (több CZ, hosszabb áramkör).\n")
    w("## Korlátok\n")
    w("- Egy nap, egy gép, egy gyűrű; 480 körüli lövésnél a példányonkénti értékek zajosak (±1,2 pont körül), a döntés az átlagokra szól.")
    w("- A λ = γmax+1 a 8q3-ban r = 6-ra nyert; mélyebben más λ lehetne jobb, ezt a 8q4 nem vizsgálja.")
    w("- A 6,25% fölötti érték sem klasszikus előny.")
    text = "\n".join(L) + "\n"
    with open(os.path.join(PKG4, "terv_8q4.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    with open(os.path.join(PKG4, "terv_8q4.sha256"), "w", newline="\n") as f:
        f.write(f"{sha(os.path.join(PKG4, 'terv_8q4.md'))}  terv_8q4.md\n")
    print("terv_8q4.md", sha(os.path.join(PKG4, "terv_8q4.md")), "n_est", n, round(b, 2))
    for k, v in pw.items():
        print(k, {kk: round(vv, 3) for kk, vv in v.items()})


# ----------------------------------------------------------------------------------------------
# Áramkörök, manifest
# ----------------------------------------------------------------------------------------------
def _build_one(args):
    sd, arm = args
    from qiskit import qpy
    idict = [x for x in chosen_instances() if x["seed"] == sd][0]
    name = f"{arm}__i{sd}"
    t, full, czs, bs = compile_render(idict, arm, name)
    with open(os.path.join(ISAD, name + "_t12.qpy"), "wb") as f:
        qpy.dump(t, f)
    with open(os.path.join(QPYD, name + ".qpy"), "wb") as f:
        qpy.dump(full, f)
    tgt = V3.H.get_fake().target
    oc = full.count_ops()
    return dict(name=name, arm=arm, instance=sd, cz_all_seeds=czs, best_tseed=bs, n_cz=int(oc.get("cz", 0)),
                n_1q_pulses=int(oc.get("sx", 0) + oc.get("x", 0)), n_clbits=full.num_clbits,
                duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
                n_delay_not16=int(sum(1 for ci in full.data if ci.operation.name == "delay" and ci.operation.duration % 16)))


def run_build(workers=5):
    from concurrent.futures import ProcessPoolExecutor
    from qiskit import qpy
    import pkg8q2 as P2
    assert sha(os.path.join(PKG4, "terv_8q4.md")) == open(os.path.join(PKG4, "terv_8q4.sha256")).read().split()[0]
    os.makedirs(QPYD, exist_ok=True)
    os.makedirs(ISAD, exist_ok=True)
    inst = chosen_instances()
    jobs = [(x["seed"], arm) for x in inst for arm in ARMS]
    t0 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for rr in ex.map(_build_one, jobs):
            res[rr["name"]] = rr
    print(f"fordítás kész [{time.time()-t0:.0f}s]")
    man1 = E.load_json(os.path.join(PKG1, "circuits_manifest.json"))
    spam = []
    for s in man1["spam"]:
        dst = os.path.join(QPYD, os.path.basename(s["qpy_file"]))
        shutil.copyfile(os.path.join(PKG1, s["qpy_file"]), dst)
        assert sha(dst) == s["qpy_sha256"]
        spam.append(dict(arm="spam", name=s["name"], qpy_file="qpy/" + os.path.basename(dst), qpy_sha256=sha(dst), shots=SPAM_SHOTS,
                         source="kodolas_8q/csomag/qpy (bájtra azonos)"))
    c1 = [c for c in man1["circuits"] if c["name"] == "c8_r3__i1013"][0]
    dst = os.path.join(QPYD, "anchor_c8_r3__i1013.qpy")
    shutil.copyfile(os.path.join(PKG1, c1["qpy_file"]), dst)
    assert sha(dst) == c1["qpy_sha256"]
    anchor = dict(c1)
    anchor.update(name="anchor_c8_r3__i1013", arm="anchor_c8_1013", qpy_file="qpy/anchor_c8_r3__i1013.qpy", qpy_sha256=sha(dst),
                  source="kodolas_8q/csomag/qpy/c8_r3__i1013.qpy bájtra azonosan")
    hc = E.load_json(os.path.join(HERE, "hwcost8.json"))
    circuits = [anchor]
    for x in inst:
        opt = x["exact"]["opt_assignments"][0]
        for arm in ARMS:
            nm = f"{arm}__i{x['seed']}"
            rr = res[nm]
            with open(os.path.join(QPYD, nm + ".qpy"), "rb") as f:
                full = qpy.load(f)[0]
            fam = "c8" if arm == "c8_r3" else "b8"
            circuits.append(dict(name=nm, arm=arm, fam=fam, r=int(arm.split("_r")[1]), lam=None if fam == "c8" else LAM, instance=x["seed"],
                                 decoder="bin8", opt_assignment=[int(v) for v in opt], opt_clbit_index=int(E.code_index("bin", opt)),
                                 qpy_file="qpy/" + nm + ".qpy", qpy_sha256=sha(os.path.join(QPYD, nm + ".qpy")), n_cz=rr["n_cz"],
                                 cz_all_seeds=rr["cz_all_seeds"], n_1q_pulses=rr["n_1q_pulses"], n_clbits=rr["n_clbits"],
                                 measured_physical_qubits=P2.measured_phys(full), duration_us=rr["duration_us"], n_delay_not16=rr["n_delay_not16"],
                                 layout=hc["layouts"][fam]["physical"],
                                 source="csomag4/isa (level 3, 10 mag, a karhoz tartozó hwcost8.json-elrendezés) + ALAP 16 dt (pkg8.render8, 12. futás kapuidői)"))
    dur = {c["name"]: c["duration_us"] * 1e-6 for c in circuits}

    def plan(n):
        pubs = [dict(circuit="spam12_zeros", role="spam", shots=SPAM_SHOTS), dict(circuit="spam12_ones", role="spam", shots=SPAM_SHOTS),
                dict(circuit="anchor_c8_r3__i1013", role="anchor", shots=ANCHOR_SHOTS)]
        for k, x in enumerate(inst):
            for j in WILLIAMS[k % 4]:
                pubs.append(dict(circuit=f"{ARMS[j]}__i{x['seed']}", role="arm", shots=n))
        m = sum(p["shots"] * (dur.get(p["circuit"], 3.0e-6) + REP_DELAY_S) for p in pubs)
        return pubs, m, max(1.047 * m + 3.95, 1.29 * m)
    n = 2000
    pubs, m, b = plan(n)
    while b > BUDGET_S:
        n -= 16
        pubs, m, b = plan(n)
    pos = {a: [0, 0, 0, 0] for a in ARMS}
    for k, x in enumerate(inst):
        for p_, j in enumerate(WILLIAMS[k % 4]):
            pos[ARMS[j]][p_] += 1
    man = dict(backend="ibm_kingston", experiment="kodolas_8q4", tag=TAG, instances=[x["seed"] for x in inst], n_instances=len(inst),
               shots_per_arm_instance=n, arms_list=ARMS, b8_rs=list(B8_RS), lam=LAM, williams=WILLIAMS, position_counts=pos,
               arms=[dict(arm=a, shots=n) for a in ARMS] + [dict(arm="anchor_c8_1013", shots=ANCHOR_SHOTS, role="horgony (leíró)")],
               circuits=circuits, spam=spam, pubs=pubs, total_shots=int(sum(p["shots"] for p in pubs)), model_time_s=m, billed_estimate_s=b,
               ring12=E.load_json(os.path.join(E.ROOT, "results_v3", "hw_layout.json"))["ring"],
               runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
               decoders={"bin8": "4 x 2 bit (2k = ch0, 2k+1 = ch1), 00 = elutasítás, 11 tiltott (minden karon)"},
               clbit_convention="a counts kulcs jobbról j. karaktere = j. klasszikus bit = j. logikai qubit",
               terv_8q4_sha256=sha(os.path.join(PKG4, "terv_8q4.md")))
    E.save_json(os.path.join(PKG4, "circuits_manifest_8q4.json"), man)
    for arm in ARMS:
        cc = [c for c in circuits if c["arm"] == arm]
        print(arm, "CZ", min(c["n_cz"] for c in cc), max(c["n_cz"] for c in cc), "µs", round(min(c["duration_us"] for c in cc), 2),
              round(max(c["duration_us"] for c in cc), 2), "nem-16 delay", sum(c["n_delay_not16"] for c in cc), "pozíciók", pos[arm])
    print(f"lövés/kar/példány {n}, {len(pubs)} pub, {man['total_shots']} lövés, modellidő {m:.2f} s, becsült elszámolt {b:.2f} s")


# ----------------------------------------------------------------------------------------------
# Jóslat, fagyasztás
# ----------------------------------------------------------------------------------------------
def _pred_one(c):
    from qiskit import qpy
    with open(os.path.join(PKG4, c["qpy_file"]), "rb") as f:
        full = qpy.load(f)[0]
    m, pv, mi, dur = sim_full(full, c["decoder"], c["opt_assignment"])
    return c["name"], m, mi, dur, pv.astype(np.float32)


def run_predict(workers=5):
    from concurrent.futures import ProcessPoolExecutor
    man = E.load_json(os.path.join(PKG4, "circuits_manifest_8q4.json"))
    assert man["terv_8q4_sha256"] == sha(os.path.join(PKG4, "terv_8q4.md"))
    t0 = time.time()
    out, dists = {}, {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, (name, m, mi, dur, pv) in enumerate(ex.map(_pred_one, man["circuits"])):
            out[name] = dict(M1=m, ideal=mi, M1_dur_us=dur)
            dists[name] = pv
            if k % 10 == 0:
                print(f"[{time.time()-t0:6.0f}s] {k+1}/{len(man['circuits'])} {name} M1 nyers {100*m['p_opt_raw']:.2f}%", flush=True)
    np.savez_compressed(os.path.join(PKG4, "distributions_8q4.npz"), **dists)
    E.save_json(os.path.join(PKG4, "pred_raw_8q4.json"), dict(per_circuit=out, time_s=time.time() - t0))
    for arm in ARMS:
        v = np.array([out[f"{arm}__i{s}"]["M1"]["p_opt_raw"] for s in man["instances"]])
        print(arm, f"M1 {100*v.mean():.2f}% (sd {100*v.std(ddof=1):.2f})")


def run_freeze():
    pj = os.path.join(PKG4, "predictions_8q4.json")
    if os.path.exists(pj):
        raise SystemExit("a predictions_8q4.json már rögzítve van")
    man = E.load_json(os.path.join(PKG4, "circuits_manifest_8q4.json"))
    raw = E.load_json(os.path.join(PKG4, "pred_raw_8q4.json"))["per_circuit"]
    insts = man["instances"]
    summ = {}
    for arm in ARMS:
        v = np.array([raw[f"{arm}__i{s}"]["M1"]["p_opt_raw"] for s in insts])
        summ[arm] = dict(mean_raw=float(v.mean()), sd_raw=float(v.std(ddof=1)), n_above=int((v > 0.0625).sum()),
                         mean_valid=float(np.mean([raw[f"{arm}__i{s}"]["M1"]["valid"] for s in insts])),
                         mean_post=float(np.mean([raw[f"{arm}__i{s}"]["M1"]["p_opt_post"] for s in insts])),
                         mean_ideal=float(np.mean([raw[f"{arm}__i{s}"]["ideal"]["p_opt_raw"] for s in insts])))
    for r in B8_RS:
        d = np.array([raw[f"c8_r3__i{s}"]["M1"]["p_opt_raw"] - raw[f"b8_r{r}__i{s}"]["M1"]["p_opt_raw"] for s in insts])
        summ[f"delta_r{r}"] = dict(mean=float(d.mean()), sd=float(d.std(ddof=1)), n_pos=int((d > 0).sum()))
    files = ["terv_8q4.md", "circuits_manifest_8q4.json", "eval8q4.py", "run_ibm_8q4.py", "distributions_8q4.npz"] + \
        [c["qpy_file"] for c in man["circuits"]] + [s["qpy_file"] for s in man["spam"]]
    mf = {}
    for rel in ("pkg8q4.py", "pkg8q3.py", "pkg8q2.py", "pkg8.py", "noisy8.py", "enc8.py", "hwcost8.py", "hwcost8.json", "ramps8_selection.json"):
        mf["kodolas_8q/" + rel] = sha(os.path.join(HERE, rel))
    for rel in ("ramps_b8_8q4.json", "costs_8q4.json", "instances_8q4.json", "power_8q4.json", "pred_raw_8q4.json"):
        mf["kodolas_8q/csomag4/" + rel] = sha(os.path.join(PKG4, rel))
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        mf[rel] = sha(os.path.join(E.ROOT, rel))
    mf["kodolas_8q/csomag3/runs/fetch_dc69eklhdvas73bs4npg/job_meta.json"] = sha(os.path.join(FETCH12, "job_meta.json"))
    mf["kodolas_8q/csomag3/runs/fetch_dc69eklhdvas73bs4npg/counts_8q3.json"] = sha(os.path.join(FETCH12, "counts_8q3.json"))
    pred = dict(title="8q4: a b8 mélységskálája a hardveren a c8_r3 ellen; előre rögzített (leíró) jóslat",
                status="a hardveres adat ELŐTT rögzítve; a beküldésről a szülő session dönt",
                terv=dict(terv_8q4_md=sha(os.path.join(PKG4, "terv_8q4.md"))), instances=insts, n_instances=len(insts),
                shots_per_arm_instance=man["shots_per_arm_instance"], arms=ARMS,
                budget=dict(model_time_s=man["model_time_s"], billed_estimate_s=man["billed_estimate_s"], budget_s=BUDGET_S,
                            n_pubs=len(man["pubs"]), total_shots=man["total_shots"]),
                decision_rules=dict(N=len(insts), alpha_family=ALPHA, method="Holm, kétoldali párosított t-próbák (df = N − 1)",
                                    hypotheses=[f"b8_r{r}" for r in B8_RS], not_sig_text=NOT_SIG, no_repeat=NO_REPEAT,
                                    all_km_text="a KM minden vizsgált b8-mélységnél jobb",
                                    completeness="mind a N példány mind a négy karja, a manifest szerinti pontos lövésszámmal; részleges job = nincs adat"),
                model=dict(name="M1 (fit_M1.json), központi", calibration="12. kingstoni futás (dc69eklhdvas73bs4npg) calibration_at_job_time + SPAM"),
                summary=summ, per_circuit=raw, power=E.load_json(os.path.join(PKG4, "power_8q4.json")),
                reference_8q3=dict(b8_r6_mean_raw=0.0524, c8_r3_mean_raw=0.0696, delta=0.0172, note="csak leíró összevetés, összevonás nincs"),
                hashes={f: sha(os.path.join(PKG4, f)) for f in files}, model_files=mf)
    E.save_json(pj, pred)
    h = sha(pj)
    with open(os.path.join(PKG4, "predictions_8q4.sha256"), "w", newline="\n") as f:
        f.write(f"{h}  predictions_8q4.json\n")
    with open(os.path.join(PKG4, "hashes_8q4.sha256"), "w", newline="\n") as f:
        for rel in ["predictions_8q4.json"] + files + ["terv_8q4.sha256"]:
            f.write(f"{sha(os.path.join(PKG4, rel))}  {rel}\n")
    print("predictions_8q4.json", h)
    for rel in ("terv_8q4.md", "circuits_manifest_8q4.json", "eval8q4.py", "run_ibm_8q4.py"):
        print(rel, sha(os.path.join(PKG4, rel)))


def _synth(man, probs, problems=()):
    """probs: {kar: {példány: p}}; az optimum kulcsa k = round(n p), a többi a 00000000 (érvényes, nem optimális) kulcs."""
    by = {c["name"]: c for c in man["circuits"]}
    pubs = []
    for p in man["pubs"]:
        n = p["shots"]
        if p["circuit"].startswith("spam"):
            pubs.append(dict(circuit=p["circuit"], shots=n, counts={"0" * 12: n}))
            continue
        c = by[p["circuit"]]
        q = probs[c["arm"]][c["instance"]] if c["arm"] in probs else 0.1
        k = int(round(n * q))
        pubs.append(dict(circuit=p["circuit"], shots=n, counts={format(c["opt_clbit_index"], "08b"): k, format(0, "08b"): n - k}))
    return dict(pubs=pubs, problems=list(problems))


def run_selftest():
    import copy
    from qiskit import qpy
    from qiskit_aer import AerSimulator
    sys.path.insert(0, PKG4)
    import eval8q4 as EV
    man = E.load_json(os.path.join(PKG4, "circuits_manifest_8q4.json"))
    pred = E.load_json(os.path.join(PKG4, "predictions_8q4.json"))
    insts = man["instances"]
    rep = {}
    EV.check_hashes(os.path.join(PKG4, "circuits_manifest_8q4.json"), os.path.join(PKG4, "predictions_8q4.json"))
    # Holm-egységteszt kézzel számolt esetekkel
    h1 = EV.holm({"a": 0.01, "b": 0.04, "c": 0.03}, 0.05)
    h2 = EV.holm({"a": 0.001, "b": 0.02, "c": 0.04}, 0.05)
    h3 = EV.holm({"a": 0.03, "b": 0.001, "c": 0.2}, 0.05)
    assert h1 == {"a": (True, 0.03), "c": (False, 0.06), "b": (False, 0.06)}
    assert [h2[k][0] for k in "abc"] == [True, True, True]
    assert h3["b"][0] and not h3["a"][0] and not h3["c"][0]      # 0,001 <= 0,0167 igen; 0,03 <= 0,025 nem -> megáll, a és c nem elutasított
    rep["holm_unit"] = dict(h1=h1, h2=h2, h3=h3)
    # 1) zajmentes Aer-minták a qpy-kből
    sim = AerSimulator(method="statevector")
    files = {c["name"]: c["qpy_file"] for c in man["circuits"] + man["spam"]}
    pubs = []
    for p in man["pubs"]:
        with open(os.path.join(PKG4, files[p["circuit"]]), "rb") as f:
            qc = qpy.load(f)[0]
        pubs.append(dict(circuit=p["circuit"], shots=p["shots"],
                         counts=sim.run(qc, shots=p["shots"], seed_simulator=zlib.crc32(p["circuit"].encode())).result().get_counts()))
    r = EV.evaluate(dict(pubs=pubs, problems=[]), man, pred)
    pi = pred["per_circuit"]
    n = man["shots_per_arm_instance"]
    rep["ideal"] = {}
    for arm in ARMS:
        iv = float(np.mean([pi[f"{arm}__i{s}"]["ideal"]["p_opt_raw"] for s in insts]))
        got = r["descriptive"][arm]["mean_raw"]
        z = (got - iv) / math.sqrt(iv * (1 - iv) / n / len(insts))
        rep["ideal"][arm] = dict(eval=got, ideal=iv, z=z)
        assert abs(z) < 4, (arm, z)
    rep["ideal"]["verdicts"] = {h: t["verdict"] for h, t in r["tests"].items()}
    # 2) M1-ből mintavételezett counts
    dz = np.load(os.path.join(PKG4, "distributions_8q4.npz"))
    rng = np.random.default_rng(2028)
    by = {c["name"]: c for c in man["circuits"]}
    pubs = []
    for p in man["pubs"]:
        if p["circuit"].startswith("spam"):
            pubs.append(dict(circuit=p["circuit"], shots=p["shots"], counts={"0" * 12: p["shots"]}))
            continue
        pv = dz[p["circuit"]].astype(float)
        pv /= pv.sum()
        dr = rng.multinomial(p["shots"], pv)
        pubs.append(dict(circuit=p["circuit"], shots=p["shots"], counts={format(i, "08b"): int(k) for i, k in enumerate(dr) if k}))
    r = EV.evaluate(dict(pubs=pubs, problems=[]), man, pred)
    rep["m1_sampled"] = {h: dict(mean=t["mean"], pred=pred["summary"][f"delta_r{h.split('_r')[1]}"]["mean"], verdict=t["verdict"], p_holm=t["p_holm"])
                         for h, t in r["tests"].items()}
    rep["m1_sampled"]["overall"] = r["overall"]
    for h, v in rep["m1_sampled"].items():
        if h != "overall":
            assert abs(v["mean"] - v["pred"]) < 0.006, (h, v)
    # 3) döntési ágak szintetikus countsokkal (a c8 és a b8 karok példányonkénti P(opt)-ja megadva)
    alt = {s: (1 if k % 2 else -1) for k, s in enumerate(insts)}

    def P(mu, spread=0.005):
        return {s: mu + spread * alt[s] for s in insts}
    cases = {
        "mindhárom: KM jobb": ({"c8_r3": P(0.09), "b8_r6": P(0.05), "b8_r8": P(0.05), "b8_r10": P(0.04)},
                               ["a KM jobb r = 6-on", "a KM jobb r = 8-on", "a KM jobb r = 10-en"], True),
        "vegyes: KM jobb / nincs / b8 jobb": ({"c8_r3": P(0.07), "b8_r6": P(0.04), "b8_r8": {s: 0.07 + 0.03 * alt[s] for s in insts}, "b8_r10": P(0.10)},
                                              ["a KM jobb r = 6-on", "r = 8-nál nincs kimutatható különbség", "a b8 r = 10-en jobb"], False),
        "mindhárom: b8 jobb": ({"c8_r3": P(0.04), "b8_r6": P(0.07), "b8_r8": P(0.08), "b8_r10": P(0.09)},
                               ["a b8 r = 6-on jobb", "a b8 r = 8-on jobb", "a b8 r = 10-en jobb"], False),
        "mindhárom: nincs különbség": ({"c8_r3": P(0.07, 0.03), "b8_r6": P(0.07, 0.03), "b8_r8": P(0.07, 0.03), "b8_r10": P(0.07, 0.03)},
                                       ["r = 6-nál nincs kimutatható különbség", "r = 8-nál nincs kimutatható különbség", "r = 10-nél nincs kimutatható különbség"], False),
    }
    rep["branches"] = {}
    for name, (probs, want, want_all) in cases.items():
        r = EV.evaluate(_synth(man, probs), man, pred)
        got = [r["tests"][f"b8_r{x}"]["verdict"] for x in B8_RS]
        rep["branches"][name] = dict(got=got, overall=r["overall"], p_holm=[r["tests"][f"b8_r{x}"]["p_holm"] for x in B8_RS],
                                     szoveg=[r["tests"][f"b8_r{x}"].get("szoveg") for x in B8_RS])
        assert got == want, (name, got)
        assert (r["overall"] is not None) == want_all, (name, r["overall"])
        for x in B8_RS:
            t = r["tests"][f"b8_r{x}"]
            if "nincs" in t["verdict"]:
                assert t["szoveg"] and "X pont" not in t["szoveg"] and "{r}" not in t["szoveg"] and "= P)" not in t["szoveg"]
    # a Holm-lépcső megállása: r = 6 elég erős, r = 8 határeset, ami Holm nélkül szignifikáns lenne
    # 4) leállások
    base = _synth(man, {"c8_r3": P(0.07), "b8_r6": P(0.06), "b8_r8": P(0.06), "b8_r10": P(0.06)})
    stops = {}

    def expect_stop(tag, fn):
        try:
            fn()
        except SystemExit as e:
            stops[tag] = str(e)[:150]
            return
        raise AssertionError("nem állt le: " + tag)
    nop = copy.deepcopy(base); del nop["problems"]
    expect_stop("hiányzó problems kulcs", lambda: EV.evaluate(nop, man, pred))
    expect_stop("nem üres problems", lambda: EV.evaluate(dict(base, problems=["x"]), man, pred))
    dup = copy.deepcopy(base); dup["pubs"].append(copy.deepcopy(dup["pubs"][5]))
    expect_stop("duplikált pub", lambda: EV.evaluate(dup, man, pred))
    unk = copy.deepcopy(base); unk["pubs"].append(dict(circuit="ismeretlen_pub", shots=10, counts={"00000000": 10}))
    expect_stop("ismeretlen pub", lambda: EV.evaluate(unk, man, pred))
    miss = copy.deepcopy(base); miss["pubs"] = [p for p in miss["pubs"] if p["circuit"] != f"b8_r10__i{insts[3]}"]
    expect_stop("hiányzó pub", lambda: EV.evaluate(miss, man, pred))
    bad = copy.deepcopy(base); k0 = next(iter(bad["pubs"][9]["counts"])); bad["pubs"][9]["counts"][k0] += 1
    expect_stop("lövésszám-eltérés", lambda: EV.evaluate(bad, man, pred))
    man2 = copy.deepcopy(man); man2["instances"] = man2["instances"][:-1]; man2["n_instances"] -= 1
    expect_stop("N eltér", lambda: EV.evaluate(base, man2, pred))
    tmpd = os.path.join(PKG4, "_selftest_tmp")
    os.makedirs(tmpd, exist_ok=True)
    shutil.copyfile(os.path.join(PKG4, "predictions_8q4.json"), os.path.join(tmpd, "predictions_8q4.json"))
    with open(os.path.join(tmpd, "predictions_8q4.sha256"), "w") as f:
        f.write("0" * 64 + "  predictions_8q4.json\n")
    expect_stop("rossz predictions-hash", lambda: EV.check_hashes(os.path.join(PKG4, "circuits_manifest_8q4.json"), os.path.join(tmpd, "predictions_8q4.json")))
    shutil.rmtree(tmpd)
    rep["stops"] = stops
    E.save_json(os.path.join(PKG4, "selftest_8q4.json"), rep)
    print(json.dumps({k: v for k, v in rep.items() if k not in ("branches", "holm_unit")}, ensure_ascii=False, indent=1, default=str))
    for k, v in rep["branches"].items():
        print(k, "->", v["got"], "| összesítő:", v["overall"])
    print("SELFTEST 8q4 OK")


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--selftest" in a:
        run_selftest()
    if "--build" in a:
        run_build()
    if "--predict" in a:
        run_predict()
    if "--freeze" in a:
        run_freeze()
    if "--costs" in a:
        run_costs()
    if "--instances" in a:
        run_instances()
    if "--terv" in a:
        if os.path.exists(os.path.join(PKG4, "terv_8q4.sha256")) and "--force-terv" not in a:
            raise SystemExit("a terv már hash-elve van")
        render_terv()
