"""8q2: a 8 qubites kódolás megismétlése ÚJ példányokon, populációs (példányok közti) döntési szabállyal. Semmit nem küld be.

Lépések (a sorrend a pre-regisztráció része):
  python pkg8q2.py --instances      # példánykészlet a rögzített szabállyal (csomag2/instances_8q2.json), a kizárt ID-k listájával
  python pkg8q2.py --power          # erőtáblák: (b) a hardveren mért 3 példány szórása, (a0) az M1 30 régi tesztpéldányon (csomag2/power_plan.json)
  python pkg8q2.py --terv           # csomag2/terv_8q2.md + terv_8q2.sha256 (a jóslat ELŐTT)
  python pkg8q2.py --build          # ISA-k (a csomag\\ szabályával és elrendezésével), qpy, manifest
  python pkg8q2.py --predict        # M1 (a 10. futás kalibrációja + SPAM) minden áramkörre; (a) erőtábla az új példányokon
  python pkg8q2.py --freeze         # predictions_8q2.json + .sha256 + hashes_8q2.sha256
  python pkg8q2.py --selftest       # a kiértékelő önteszte: zajmentes és M1-mintavételezett counts, minden döntési ág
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
PKG2 = os.path.join(HERE, "csomag2")
QPYD = os.path.join(PKG2, "qpy")
PKG1 = os.path.join(HERE, "csomag")
FETCH10 = os.path.join(PKG1, "runs", "fetch_dc67j95s2omc738hknvg")
BASELINE = 0.0625
N_INST = 86              # a --power alapján rögzítve: a legnagyobb N, amellyel a job a Q1-ben elfogadott 175 pubon belül marad
SHOTS = 720              # lövés / példány / kar (16-os lépés, becsült elszámolt idő <= 44 s)
ANCHOR_SHOTS = 2048
SPAM_SHOTS = 512
BUDGET_S = 45.0
REP_DELAY_S = 250e-6
TAG = "d2d_8q2"

# Minden példány, amely eddig hardveren futott (ALLAPOT.md futástábla + a csomagok manifestjei / package_meta.json-jai)
HW_SOURCES = {
    "1-2. kingstoni futás": "results_v3/hw/package_meta.json",
    "3. futás": "results_hw2/hw/package_meta.json",
    "4. futás": "results_hw3/hw/package_meta.json",
    "5. futás": "results_hw4/hw/package_meta.json",
    "6. futás": "results_hw5/hw/package_meta.json",
    "7. futás": "results_hw6/hw/package_meta.json",
    "8. futás (Q1)": "hullam2/aer_ablacio/q1/circuits_manifest.json",
    "9. futás (Q2)": "hullam2/aer_ablacio/q2/circuits_manifest.json",
    "10. futás (kodolas_8q)": "tovabb/kodolas_8q/csomag/circuits_manifest.json",
    "régi v2-csomag (results_hw, rossz előjel)": "results_hw/package_meta.json",
}
IONQ = {"IonQ-1, IonQ-2 (results_oq1)": ["12q_1013"]}


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def used_on_hardware():
    out = {}
    for tag, rel in HW_SOURCES.items():
        d = E.load_json(os.path.join(E.ROOT, rel))
        inst = d.get("instances")
        if tag.startswith("1-2"):
            ids = [f"12q_{k}" for k in inst]
        elif tag.startswith("régi"):
            ids = [f"v2_12q_seed{k}" for k in inst]
        elif isinstance(inst, dict):
            ids = sorted(inst)
        else:
            ids = [f"12q_{k}" for k in inst]
        out[tag] = ids
    out.update(IONQ)
    return out


# ----------------------------------------------------------------------------------------------
# Példányok
# ----------------------------------------------------------------------------------------------
def run_instances(n_pool=100):
    v3i = E.load_json(os.path.join(E.ROOT, "results_v3", "instances.json"))
    fl = [f for f in v3i["filter_log"] if (f["p"], f["m"]) == (4, 2)][0]
    seed0 = fl["seed_last"] + 1
    used = used_on_hardware()
    used12 = sorted({int(x.split("_")[1]) for v in used.values() for x in v if x.startswith("12q_")})
    all_v3 = sorted(i["seed"] for i in v3i["instances"] if (i["p"], i["m"]) == (4, 2))
    assert seed0 > max(all_v3 + used12)
    log = dict(tried=0, rej_greedy_optimal=0, rej_p_rand=0, rej_opt_refuses=0, rej_n_opt=0, kept=0)
    pool = []
    seed = seed0
    while len(pool) < n_pool:
        inst = V.make_instance_v2(4, 2, seed)
        st = V.exact_stats(inst)
        gc = D.assign_cost(inst, D.greedy_assign(inst))
        log["tried"] += 1
        r_g, r_p = bool(gc == st["opt"]), bool(st["p_rand_feasible"] > V.P_RAND_MAX)
        if r_g:
            log["rej_greedy_optimal"] += 1
        if r_p:
            log["rej_p_rand"] += 1
        if not (r_g or r_p):
            if st["opt_refuses"]:
                log["rej_opt_refuses"] += 1
            elif st["n_opt"] != 1:
                log["rej_n_opt"] += 1
            else:
                d = V.inst_to_json(inst, st)
                d["role"] = "8q2_pool"
                d["pool_index"] = len(pool)
                pool.append(d)
                log["kept"] += 1
        seed += 1
    log["seed_first"], log["seed_last"] = seed0, seed - 1
    data = dict(rule=dict(
        generator="d2d_v2.make_instance_v2(4, 2, seed), változatlanul (a v3 tesztpéldányok generátora)",
        seeds=f"{seed0}-től növekvő sorrendben (az utolsó v3 (4,2)-es szkennelt mag {fl['seed_last']} volt)",
        filter_v3="a v3 szűrője: a mohó nem optimális ÉS az egyenletes véletlen érvényes P(opt) <= 0,02",
        filter_8q2="és az optimum egyedi (n_opt = 1) és egyik párt sem utasítja el, így az elutasítás nélküli véletlen tipp alapvonala minden példányon pontosan 6,25%",
        selection=f"a szűrőn átjutó magok közül az első N_INST = {N_INST}, magsorrendben; a jósolt P(opt) a választásban nem szerepel"),
        excluded_hardware=used, excluded_12q_ids=used12, excluded_v3_selection=[i["seed"] for i in v3i["instances"] if (i["p"], i["m"]) == (4, 2) and i["role"] == "selection"],
        filter_log=log, pool=pool)
    os.makedirs(PKG2, exist_ok=True)
    E.save_json(os.path.join(PKG2, "instances_8q2.json"), data)
    print(log)
    print("az első", N_INST, ":", [x["seed"] for x in pool[:N_INST]])
    return data


def chosen_instances():
    d = E.load_json(os.path.join(PKG2, "instances_8q2.json"))
    return d["pool"][:N_INST]


# ----------------------------------------------------------------------------------------------
# Erő
# ----------------------------------------------------------------------------------------------
def t_power(mu, sigma_inst, N, n, base=BASELINE):
    """Egyoldali 95%-os t-próba a példányonkénti nyers P(opt)-kon (df = N - 1): P(alsó határ > alap), ha a valódi átlag mu,
    a példányok közti szórás sigma_inst, és minden példányon n lövés (binomiális lövészaj hozzáadva). Nem-centrális t."""
    from scipy.stats import nct, t
    s = math.sqrt(sigma_inst ** 2 + mu * (1 - mu) / n)
    delta = (mu - base) * math.sqrt(N) / s
    tc = t.ppf(0.95, N - 1)
    p_ok = 1 - nct.cdf(tc, N - 1, delta)
    p_fail = nct.cdf(-tc, N - 1, delta)
    return dict(power=float(p_ok), p_fail=float(p_fail), sigma_total=s, delta=delta, t_crit=float(tc))


def budget(N, n, dur_c8=13.40e-6, dur_a12=15.99e-6):
    m = N * n * (dur_c8 + REP_DELAY_S + dur_a12 + REP_DELAY_S) + ANCHOR_SHOTS * (dur_c8 + REP_DELAY_S) + 2 * SPAM_SHOTS * (3.0e-6 + REP_DELAY_S)
    return m, max(1.047 * m + 3.95, 1.29 * m)


def m1_sd_old30():
    rows = []
    for f in ("noisy8.json", "noisy8_extra.json"):
        rows += E.load_json(os.path.join(HERE, f))["rows"]
    v = {}
    for x in rows:
        if x["fam"] == "c8" and x["r"] == 3 and x["model"] == "M1:central":
            v[x["seed"]] = x["p_opt_raw"]
    a = np.array(list(v.values()))
    return float(a.std(ddof=1)), float(a.mean()), len(a)


def hw_sd():
    e = E.load_json(os.path.join(FETCH10, "eredmeny.json"))["arms"]["c8_r3"]["per_instance"]
    a = np.array([e[k]["p_opt_raw"] for k in ("1013", "1016", "1019")])
    sh = e["1013"]["shots"]
    sd = float(a.std(ddof=1))
    shot_var = float(np.mean(a * (1 - a) / sh))
    return sd, math.sqrt(max(sd ** 2 - shot_var, 0.0)), a.tolist()


def run_power():
    sd_b_tot, sd_b, vals = hw_sd()
    sd_a0, mean_a0, n_a0 = m1_sd_old30()
    a12 = E.load_json(os.path.join(PKG2, "a12_hw_vs_m1_runs6_7.json"))
    infl = float(np.std(a12["hw"], ddof=1) / np.std(a12["m1"], ddof=1))
    Ns = [16, 24, 32, 48, 64, 80, 86]
    mus = [0.068, 0.0725, 0.077]
    tab = {}
    for tag, sig in (("b_hw3", sd_b), ("c_m1_old30_x_a12infl", sd_a0 * infl), ("a0_m1_old30", sd_a0)):
        tab[tag] = []
        for N in Ns:
            n = int(math.floor((34.0 / (N * 529.4e-6)) / 16) * 16)       # a 45 s-os kerethez illesztett lövés/példány (16-os lépés)
            m, b = budget(N, n)
            while b > 44.0:
                n -= 16
                m, b = budget(N, n)
            tab[tag].append(dict(N=N, n=n, pubs=2 * N + 3, model_s=m, billed_s=b,
                                 **{f"mu_{mu}": t_power(mu, sig, N, n) for mu in mus}))
    plan = dict(sd_b_hw3_total=sd_b_tot, sd_b_hw3_instance=sd_b, hw3_values=vals, sd_a0_m1_old30=sd_a0, mean_a0_m1_old30=mean_a0, n_a0=n_a0,
                a12_infl=infl, a12_n=len(a12["seeds"]), a12_sd_hw=float(np.std(a12["hw"], ddof=1)), a12_sd_m1=float(np.std(a12["m1"], ddof=1)),
                a12_corr=float(np.corrcoef(a12["hw"], a12["m1"])[0, 1]),
                mus=mus, table=tab, chosen=dict(N=N_INST, n=SHOTS))
    E.save_json(os.path.join(PKG2, "power_plan.json"), plan)
    print(f"(b) hardver 3 példány: sd {100*sd_b_tot:.2f} pont (lövészaj nélkül {100*sd_b:.2f}); (a0) M1, 30 régi tesztpéldány: sd {100*sd_a0:.2f}, átlag {100*mean_a0:.2f}")
    for tag in tab:
        print(tag)
        for r in tab[tag]:
            print(f"  N={r['N']:3d} n={r['n']:5d} pub={r['pubs']:3d} elszámolt {r['billed_s']:.1f} s | " +
                  " ".join(f"{100*mu:.2f}%: {100*r[f'mu_{mu}']['power']:.0f}%" for mu in mus))
    return plan


def pc(x, d=1):
    return f"{100 * x:.{d}f}".replace(".", ",")


# ----------------------------------------------------------------------------------------------
# M1 a 10. futás kalibrációjával (a noisy8.py-t nem módosítja: a kalibrációt memóriában adja hozzá)
# ----------------------------------------------------------------------------------------------
SPAM_CLMAP = [52, 53, 55, 71, 72, 74, 58, 73, 75, 51, 54, 59]       # a spam12_* qpy mérési sorrendje (a Q1 fájljai, bájtra azonosak)


def spam_run10():
    c = E.load_json(os.path.join(FETCH10, "counts_8q.json"))
    acc = {q: [0, 0, 0, 0] for q in SPAM_CLMAP}
    for p in c["pubs"]:
        if p["circuit"] not in ("spam12_zeros", "spam12_ones"):
            continue
        prep1 = p["circuit"] == "spam12_ones"
        for key, n in p["counts"].items():
            s = key.replace(" ", "")
            for j, q in enumerate(SPAM_CLMAP):
                bit = s[len(s) - 1 - j] == "1"
                if prep1:
                    acc[q][2] += n
                    acc[q][3] += (not bit) * n
                else:
                    acc[q][0] += n
                    acc[q][1] += bit * n
    return {str(q): dict(p01=a[1] / a[0], p10=a[3] / a[2], n0=a[0], n1=a[2]) for q, a in acc.items()}


def m1_run10():
    import noisy8 as N
    if "run10" not in N._CAL:
        cj = E.load_json(os.path.join(FETCH10, "job_meta.json"))["calibration_at_job_time"]
        N._CAL["run10"] = N.C.Cal(cj, spam_run10(), N.RING)
    return N


def sim_qpy(path, decoder, opt):
    """M1 központi jóslat egy 156 qubites ISA qpy-re (a 10. futás kalibrációja): (metrikák, eloszlás, ideális metrikák, időtartam)."""
    from qiskit import qpy
    import pkg8
    N = m1_run10()
    with open(path, "rb") as f:
        qc = qpy.load(f)[0]
    ops, perm = N.extract_full(qc)
    q, info = N.sim_m1(ops, perm, "run10", N.m1_params())
    pv = N.marginal(q, perm)
    pid = N.marginal(N.C.ideal_probs(ops), perm)
    c = dict(decoder=decoder, opt_assignment=opt)
    return pkg8._m(pv, c), pv, pkg8._m(pid, c), info["dur_us"]


def anchor_check():
    """A 10. futás hat áramköre (c8, a12; 1013/1016/1019) az új kalibrációval vs a mért értékek."""
    man = E.load_json(os.path.join(PKG1, "circuits_manifest.json"))
    meas = E.load_json(os.path.join(FETCH10, "eredmeny.json"))["arms"]
    out = {}
    for c in man["circuits"]:
        if c["arm"] not in ("c8_r3", "a12_r3"):
            continue
        m, _, mi, dur = sim_qpy(os.path.join(PKG1, c["qpy_file"]), c["decoder"], c["opt_assignment"])
        me = meas[c["arm"]]["per_instance"][str(c["instance"])]
        out[c["name"]] = dict(model=m, measured={k: me[k] for k in ("valid", "p_opt_raw", "p_opt_post")}, ideal=mi["p_opt_raw"])
        print(c["name"], "M1:", {k: round(100 * v, 2) for k, v in m.items()}, "| mért:", {k: round(100 * me[k], 2) for k in ("valid", "p_opt_raw", "p_opt_post")}, flush=True)
    for arm in ("c8_r3", "a12_r3"):
        ks = [k for k in out if k.startswith(arm)]
        mm = {k: float(np.mean([out[x]["model"][k] for x in ks])) for k in ("valid", "p_opt_raw")}
        me = {k: float(np.mean([out[x]["measured"][k] for x in ks])) for k in ("valid", "p_opt_raw")}
        out[arm + "_mean"] = dict(model=mm, measured=me, ratio_raw=me["p_opt_raw"] / mm["p_opt_raw"], ratio_valid=me["valid"] / mm["valid"])
        print(arm, "átlag M1", {k: round(100 * v, 2) for k, v in mm.items()}, "mért", {k: round(100 * v, 2) for k, v in me.items()})
    E.save_json(os.path.join(PKG2, "anchor_check_run10.json"), out)
    return out


NEM_D1 = ("A c8 nyers P(opt)-jának példányátlaga X%, az egyoldali 95%-os t-határok [lo; hi] tartalmazzák a 6,25%-ot. Az eredmény sem azt nem "
          "igazolja, hogy a példány-populáció átlaga az alapvonal fölött van, sem azt, hogy alatta. Ugyanezen D1 alatt nincs ismétlés és nincs "
          "összevonás más futásokkal. Egy esetleges új mérés új, előre rögzített terv.")
NEM_D2 = ("A c8 − a12 nyers P(opt)-különbség példányátlaga X pont, az egyoldali 95%-os t-határok [lo; hi] tartalmazzák a 0-t. Az eredmény sem azt nem "
          "igazolja, hogy a 8 qubites kar a populáción jobb, sem azt, hogy rosszabb. Ugyanezen D2 alatt nincs ismétlés és nincs összevonás más "
          "futásokkal. Egy esetleges új mérés új, előre rögzített terv.")


def render_terv():
    ins = E.load_json(os.path.join(PKG2, "instances_8q2.json"))
    pw = E.load_json(os.path.join(PKG2, "power_plan.json"))
    seeds = [x["seed"] for x in ins["pool"][:N_INST]]
    reserve = [x["seed"] for x in ins["pool"][N_INST:]]
    fl = ins["filter_log"]
    m, b = budget(N_INST, SHOTS)
    h1 = dict(terv_v2=sha(os.path.join(PKG1, "terv_v2.md")), pred_v2=sha(os.path.join(PKG1, "predictions.json")))
    L = []
    w = L.append
    w("# 8q2: a 8 qubites kódolás megismétlése új példányokon (populációs próba), előre rögzített terv\n")
    w("Készült a jóslat (zajos szimuláció) és minden 8q2-hardveradat előtt; a hash-e a `terv_8q2.sha256`-ban, a később készülő "
      "`predictions_8q2.json` is rögzíti. Előzmény: a 10. kingstoni futás (`dc67j95s…`, terv `terv_v2.md` `" + h1["terv_v2"][:16] + "…`) "
      "D1-je teljesült (c8 7,25% a 3 rögzített példány átlagában), de a CI ott csak lövészajos volt, és a példányok közti szórás dominált "
      "(10,12 / 6,75 / 4,87%). **Ez a próba a példány-populációról szól.**\n")
    w("## Kérdés\n")
    w("A populáció (lent) egy véletlen példányán a 8 qubites KM (`c8_r3`) nyers P(opt)-jának várható értéke nagyobb-e a 6,25%-os triviális "
      "alapvonalnál, és nagyobb-e, mint a 12 qubites KM-é (`a12_r3`) ugyanazon a példányon?\n")
    w("## Példányok (a szabály a jóslat ismerete nélkül rögzítve)\n")
    w("- **Generátor és család:** `d2d_v2.make_instance_v2(4, 2, seed)` változatlanul, a v3 szűrőjével (a mohó nem optimális, és az egyenletes "
      "véletlen érvényes P(opt) ≤ 0,02), mint az 1013/1016/1019.")
    w(f"- **Magok:** {fl['seed_first']}-től növekvő sorrendben (a v3 (4,2)-es szkennelése 1064-nél állt meg).")
    w("- **Alapvonal-feltétel:** csak olyan példány, amelynek optimuma **egyedi és egyik párt sem utasítja el**. Így az elutasítás nélküli "
      "véletlen tipp alapvonala minden példányon pontosan 1/16 = 6,25%, és a D1 ugyanazt az alapvonalat használja, mint a 10. futásé. "
      "A példányonként helyes triviális alapvonal (elutasító optimumnál 0) helyett ezt választom, mert (i) így egyetlen, előre ismert küszöb van, "
      "(ii) az elutasító optimumú példányokon a 6,25%-os tipp nem értelmes viszonyítás, (iii) a kizárt arány kicsi "
      f"({fl['rej_opt_refuses']} a szűrőn átjutó {fl['kept'] + fl['rej_opt_refuses']} közül). **A populáció tehát:** a v3-szűrőn átjutó, "
      "egyedi, nem elutasító optimumú (4,2)-es példányok.")
    w(f"- **Választás:** a feltételeken átjutó magok közül az első **N = {N_INST}**, magsorrendben (a jósolt P(opt) nem szerepel). "
      f"Szkennelt magok: {fl['seed_first']}–{fl['seed_last']} ({fl['tried']} mag; elutasítva: mohó optimális {fl['rej_greedy_optimal']}, "
      f"véletlen P(opt) > 0,02 {fl['rej_p_rand']} (a kettő átfedhet), elutasító optimum {fl['rej_opt_refuses']}, nem egyedi optimum {fl['rej_n_opt']}).")
    w(f"- **A {N_INST} példány:** " + ", ".join(map(str, seeds)) + ".")
    w(f"- **Tartalék** (nem használt, csak a szabály átláthatóságáért): " + ", ".join(map(str, reserve)) + ".")
    w("- **Kizárva** (eddig hardveren futott; az `ALLAPOT.md` futástáblája és a csomagok manifestjei szerint):")
    for tag, ids in ins["excluded_hardware"].items():
        w(f"  - {tag}: " + ", ".join(ids))
    w(f"  - Összesen {len(ins['excluded_12q_ids'])} különböző (4,2)-es v3-példány: a 30 tesztpéldány mind (1013–1064). A 10 kiválasztó példány "
      f"({', '.join(map(str, ins['excluded_v3_selection']))}) hangolásra szolgált, ezért szintén kimarad. Mindegyik mag < {fl['seed_first']}, "
      "így az új készlet egyikkel sem fed át.\n")
    w("## Karok és futás\n")
    w(f"- **`c8_r3`** és **`a12_r3`** minden példányon, {SHOTS} lövés / kar / példány. Ugyanaz a fordítási szabály és elrendezés, mint a `csomag\\`-ban: "
      "c8 a `hwcost8.json` c8-elrendezésével, a12 a `results_v3/hw_layout.json` elrendezésével, a rögzített 12 qubites gyűrűn, preset level 3, "
      "10 fordítómagból a legkevesebb CZ; mindkettő explicit, 16 dt-re kerekített ALAP-várakozásokkal (a Q1 `build_q1.render` módszere). "
      "A 12 qubites kar itt új fordítás (a 10. futás a Q1 ISA-ját használta); a CZ-szám az 1013-on azonos (393).")
    w("- **Pub-sorrend:** SPAM (`spam12_zeros`, `spam12_ones`, 2 × 512), a horgony, majd példányonként a két kar egymás után, a sorrendjük "
      "példányonként váltakozik (páros sorszám: c8 előbb, páratlan: a12 előbb).")
    w(f"- **Horgony:** a `csomag\\qpy\\c8_r3__i1013.qpy` bájtra azonosan, {ANCHOR_SHOTS} lövés (a napok közti sodródás jelzésére; a 10. futásban 10,12%). "
      "A döntésekben nem szerepel.")
    w("- **Runtime:** twirl, mérés-twirl és DD kikapcsolva; egy job; tag `d2d_8q2`.")
    w(f"- **Összesen** {2 * N_INST + 3} pub, {2 * N_INST * SHOTS + ANCHOR_SHOTS + 2 * SPAM_SHOTS} lövés. Becsült elszámolt idő (a hw6/Q2 szabálya, "
      f"max(1,047·modell + 3,95 s; 1,29·modell), a 10. futás áramkörhosszaival): **{pc(b / 100)} s** (keret 45 s; a 10. futásnál a becslés "
      "19,5 s, az elszámolt 18 s volt). Ha a megépített áramkörök hosszával a becslés 45 s fölé menne, a lövés / kar / példány 16-os lépésekben "
      "csökken, amíg belefér; a végleges számot a manifest rögzíti.")
    w("- **Lövésszám-döntés:** a D1 ereje a példányszámmal monoton nő (rögzített összlövésnél), mert a példányok közti szórás jóval nagyobb a "
      f"lövészajnál. Az N = {N_INST} a legnagyobb, amellyel a job a már elfogadott legnagyobb méreten (Q1: 175 pub) belül marad; az eszköz "
      "korlátja 300, de ekkora jobot még nem futtattunk.\n")
    w("## Döntési szabályok (előre rögzítve)\n")
    w("Példányonkénti érték: a nyers P(opt) = az optimum kulcsának aránya a kar lövéseiben (korrekció nélkül). A t-próbák a példányonkénti "
      "értékekből számolnak, így a lövészaj is bennük van.\n")
    w(f"- **D1:** a `c8_r3` nyers P(opt)-jának példányátlaga x̄, szórása s, N = {N_INST}. Egyoldali 95%-os t-határok: x̄ ∓ t₀,₉₅;N−1 · s/√N. "
      "Ha az alsó határ > 6,25%: **TELJESÜL**; ha a felső határ < 6,25%: **MEGBUKIK**; különben **NEM DÖNTHETŐ**. s a minta-szórás "
      "(N − 1-gyel), t₀,₉₅;₈₅ = 1,663.")
    w("  - A NEM DÖNTHETŐ értelmezése (szó szerint):")
    w(f"    > „{NEM_D1}”")
    w("- **D2:** dᵢ = c8ᵢ − a12ᵢ példányonként párosítva; ugyanez a háromállású t-szabály 0-hoz. A D2 a kódolás **és a hozzá választott "
      "elrendezés** együttes hatását méri (ideálisan a két kar eloszlása azonos); a „8 qubites” a logikai qubitek száma, a c8 is 12 aktív "
      "fizikai qubitet használ (8 adat + 4 útválasztó).")
    w("  - A NEM DÖNTHETŐ értelmezése (szó szerint):")
    w(f"    > „{NEM_D2}”")
    w("- **Leíró (nem döntés):** az alapvonal fölötti példányok aránya (a c8-nál, nyersen; a lövészaj miatt példányonként ±1 pont körüli "
      "bizonytalansággal), az utószűrt P(opt) és az érvényes arány karonként, a c8 − a12 példányonként, a horgony a 10. futáshoz képest, és "
      "példányonkénti modellsávok: SÁVBAN, ha a mért érték a [M1 + Δmin − 1,96·SE; M1 + Δmax + 1,96·SE] intervallumban van, ahol M1 a példány "
      "M1-jóslata, Δ a v1-csomag M1-paraméterváltozatainak eltolása (c8: az 1013-on, `noisy8.json`; a12: a 3 horgonypéldány átlagán, "
      "`noisy8_anchor.json`), SE a példány lövészaja.")
    w(f"- **Teljesség:** a kiértékeléshez mind a {N_INST} példány mindkét karja kell, a manifest szerinti pontos lövésszámmal; példányt nem "
      "hagyunk el, nem cserélünk és nem pótolunk. Sikertelen vagy részleges job = nincs adat: a D1 és a D2 nem értékelhető, egy újabb mérés új, "
      "előre rögzített terv.")
    w("- **Kiértékelő:** `eval8q2.py`; leáll, ha a hash-ek nem egyeznek, a `problems` lista nem üres, egy pub kétszer szerepel, a példányszám nem "
      f"{N_INST}, vagy egy pub lövésszáma eltér a manifesttől. A NEM DÖNTHETŐ ágon a fenti szöveget kitöltve írja ki.\n")
    w("## Erő\n")
    w("Erő = P(D1 = TELJESÜL) nem-centrális t-eloszlással; a példányonkénti szórás √(σ² + μ(1 − μ)/n), n = lövés / példány. σ-feltevések:\n")
    w(f"- **(b)** a hardveren mért 3 példány szórása (10. futás): {pc(pw['sd_b_hw3_total'], 2)} pont (lövészaj nélkül {pc(pw['sd_b_hw3_instance'], 2)}); "
      "3 példányból becsülve, maga is nagyon bizonytalan.")
    w(f"- **(a0)** az M1-jóslat szórása a 30 régi tesztpéldányon (`noisy8*.json`): {pc(pw['sd_a0_m1_old30'], 2)} pont. **Az (a) tábla** ugyanígy, "
      f"de az M1-jóslat szórásával az új {N_INST} példányon. Ez a jóslat után, **minden hardveradat előtt** egy hash-elt kiegészítésben "
      "(`terv_8q2_kieg.md`) jelenik meg, amelyet a `predictions_8q2.json` is hash-el. Az N és a lövésszám választása nem függ az (a)-tól.")
    infl_txt = f"{pw['a12_infl']:.2f}".replace(".", ",")
    corr_txt = f"{pw['a12_corr']:.2f}".replace(".", ",")
    w(f"- **(c)** köztes feltevés: az (a0) szorozva {infl_txt}-del = {pc(pw['sd_a0_m1_old30'] * pw['a12_infl'], 2)} pont. Az arány a 12 qubites "
      f"KM 6–7. futásbeli hardveres példányszórásából jön: {pw['a12_n']} példányon a mért szórás {pc(pw['a12_sd_hw'], 2)} pont (lövészajjal), "
      f"az M1-é {pc(pw['a12_sd_m1'], 2)} pont, korreláció {corr_txt} (`a12_hw_vs_m1_runs6_7.json`). Ez arra utal, hogy a 3 példányos (b) "
      "valószínűleg pesszimista, de a c8-ra nincs ilyen adat.\n")
    for tag, title in (("b_hw3", "(b) hardveres szórás"), ("c_m1_old30_x_a12infl", "(c) köztes: (a0) × a 12 qubites hardver/M1 szórásarány"),
                       ("a0_m1_old30", "(a0) M1, 30 régi tesztpéldány")):
        w(f"**{title}:**\n")
        w("| N | lövés / kar / példány | pub | becsült elszámolt (s) | erő, μ = 6,8% | 7,25% | 7,7% | MEGBUKIK esélye, 6,8% |")
        w("|---|---|---|---|---|---|---|---|")
        for r in pw["table"][tag]:
            mark = " **(választott)**" if r["N"] == N_INST else ""
            w(f"| {r['N']}{mark} | {r['n']} | {r['pubs']} | {pc(r['billed_s'] / 100)} | " +
              " | ".join(("> 99%" if r[f"mu_{mu}"]["power"] > 0.995 else pc(r[f"mu_{mu}"]["power"], 0) + "%") for mu in pw["mus"]) + f" | {pc(r['mu_0.068']['p_fail'], 3)}% |")
        w("")
    rb = [r for r in pw["table"]["b_hw3"] if r["N"] == N_INST][0]
    w(f"**Értékelés:** a (b) mellett N = {N_INST}-nál az erő 7,25%-os valódi átlagnál {pc(rb['mu_0.0725']['power'], 0)}%, 6,8%-nál "
      f"{pc(rb['mu_0.068']['power'], 0)}%. Ez értelmes erő a 7,25%-os (a 10. futásban mért) szintre, a 6,8%-osra csak közepes. A kért, minden "
      "példányon kétkaros elrendezés mellett ennél jobbat 45 s-on belül csak nagyobb job (az eszköz korlátja 300 pub) adna; ha az a12 csak a "
      "példányok egy részén futna (a D2 ereje bőven elég), a D1 ereje nőne. Ezt nem alkalmazom, a terv a kért kiegyensúlyozott elrendezést követi.\n")
    w("## Jóslat (a terv hash-elése UTÁN készül)\n")
    w("- **Modell:** M1 (`hullam2/aer_ablacio/core.py`, `fit_M1.json`), a **10. kingstoni futás** (`dc67j95s…`) `calibration_at_job_time` "
      "kalibrációjával és a futás SPAM-pubjaiból (2 × 512 lövés) becsült kiolvasási hibákkal; minden új példányra, mindkét karra, a csomag pontos "
      "áramkörein. Csak a központi jóslat (paraméterváltozatok nincsenek; a sáv a fenti Δ-eltolásokkal).")
    w("- **Előre kimondva:** a 10. futáson az M1 a c8 érvényes arányát **túlbecsülte** (mért 69,4%, sáv 72,4–79,8%), a nyers P(opt)-ot nem "
      "(7,25% a 7,18–8,38%-os sávban), a d8-at igen. A c8 érvényes arányára szóló jóslatot ezért felülről torzítottnak tekintem.")
    ac = E.load_json(os.path.join(PKG2, "anchor_check_run10.json"))
    c8m, a12m = ac["c8_r3_mean"], ac["a12_r3_mean"]
    c8i = [ac[f"c8_r3__i{s}"] for s in (1013, 1016, 1019)]
    w("- **Horgonyellenőrzés a 10. futás kalibrációjával** (a csomag hat mért áramköre, a terv előtt; `anchor_check_run10.json`): "
      f"c8 nyers {pc(c8m['model']['p_opt_raw'], 2)}% (mért {pc(c8m['measured']['p_opt_raw'], 2)}%), érvényes {pc(c8m['model']['valid'])}% "
      f"(mért {pc(c8m['measured']['valid'])}%); a12 nyers {pc(a12m['model']['p_opt_raw'], 2)}% (mért {pc(a12m['measured']['p_opt_raw'], 2)}%). "
      "Példányonként a c8 (M1 vs mért): " + " / ".join(f"{pc(x['model']['p_opt_raw'], 2)} vs {pc(x['measured']['p_opt_raw'], 2)}" for x in c8i) +
      "%. Az átlag jó, a példányok közti szórást a modell alábecsüli; ezért döntő a (b) és a (c) tábla.")
    w("- A jóslat a döntéseket nem befolyásolja; a D1/D2 küszöbe a 6,25%, illetve a 0.\n")
    w("## Korlátok\n")
    w("- Egy nap, egy gép, egy gyűrű; a populáció a fenti szűrt (4,2)-es család, nem a kiinduló cikk modellje.")
    w("- A t-próba a példányokat véletlen mintának tekinti a populációból; a magsorrendű választás ezt csak közelíti (a magok nem a "
      "példányok tulajdonságai szerint jönnek).")
    w("- 720 lövésnél a példányonkénti értékek zajosak (±1 pont körül), ezért a leíró, példányonkénti állítások gyengék; a döntés az átlagra szól.")
    w("- A 6,25% fölötti átlag sem klasszikus előny: ezen a méreten a kimerítő keresés és az 1-opt is megtalálja az optimumot.")
    text = "\n".join(L) + "\n"
    os.makedirs(PKG2, exist_ok=True)
    with open(os.path.join(PKG2, "terv_8q2.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    with open(os.path.join(PKG2, "terv_8q2.sha256"), "w", newline="\n") as f:
        f.write(f"{sha(os.path.join(PKG2, 'terv_8q2.md'))}  terv_8q2.md\n")
    print("terv_8q2.md", sha(os.path.join(PKG2, "terv_8q2.md")))


# ----------------------------------------------------------------------------------------------
# Áramkörök (a csomag\\ szabályával), manifest
# ----------------------------------------------------------------------------------------------
ISAD = os.path.join(PKG2, "isa")
DECODER = {"c8": "bin8", "a12": "onehot12"}


def _build_one(args):
    """Egy (példány, kar) ISA-ja: fordítás a 12 qubites gyűrű-targetre a csomag\\ elrendezésével (level 3, 10 mag), majd ALAP-kitöltés."""
    sd, fam = args
    from qiskit import qpy
    import hwcost8 as HC
    import pkg8
    N = m1_run10()
    idict = [x for x in E.load_json(os.path.join(PKG2, "instances_8q2.json"))["pool"] if x["seed"] == sd][0]
    hc = E.load_json(os.path.join(HERE, "hwcost8.json"))
    lay = hc["layouts"][fam]["layout"]
    ring = E.load_json(os.path.join(E.ROOT, "results_v3", "hw_layout.json"))["ring"]
    tgt12 = V3.ring_target(V3.H.get_fake().target, ring)
    qc = HC.circuits_for(idict, fam, 3, None)
    t, bs, czs = V3.transpile_pinned_all(qc, tgt12, lay, list(range(10)))
    name = f"{fam}_r3__i{sd}"
    with open(os.path.join(ISAD, name + "_t12.qpy"), "wb") as f:
        qpy.dump(t, f)
    ops, perm = N.local_ops(t)
    sch = N.C.to_sched(ops, N.cal("run10"))
    full = pkg8.render8(ops, perm, name, sch)
    ops2, perm2 = N.extract_full(full)
    assert perm2 == perm
    dmax = float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - N.marginal(N.C.ideal_probs(ops), perm)).max())
    assert dmax < 1e-9, (name, dmax)
    with open(os.path.join(QPYD, name + ".qpy"), "wb") as f:
        qpy.dump(full, f)
    tgt = V3.H.get_fake().target
    ops_c = full.count_ops()
    return dict(name=name, fam=fam, instance=sd, cz_all_seeds=czs, best_tseed=bs, n_cz=int(ops_c.get("cz", 0)),
                n_1q_pulses=int(ops_c.get("sx", 0) + ops_c.get("x", 0)), n_clbits=full.num_clbits,
                duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
                n_delay_not16=int(sum(1 for ci in full.data if ci.operation.name == "delay" and ci.operation.duration % 16)))


def measured_phys(qc):
    mp = {qc.find_bit(ci.clbits[0]).index: qc.find_bit(ci.qubits[0]).index for ci in qc.data if ci.operation.name == "measure"}
    return [mp[j] for j in range(len(mp))]


def opt_index(fam, opt):
    if fam == "a12":
        return int(sum(1 << (3 * k + int(j)) for k, j in enumerate(opt)))
    return int(E.code_index("bin", opt))


def run_build(workers=4):
    from concurrent.futures import ProcessPoolExecutor
    from qiskit import qpy
    os.makedirs(QPYD, exist_ok=True)
    os.makedirs(ISAD, exist_ok=True)
    inst = chosen_instances()
    jobs = [(x["seed"], fam) for x in inst for fam in ("c8", "a12")]
    t0 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for r in ex.map(_build_one, jobs):
            res[r["name"]] = r
            print(f"[{time.time()-t0:6.0f}s] {r['name']} CZ {r['n_cz']} ({min(r['cz_all_seeds'])}-{max(r['cz_all_seeds'])}) {r['duration_us']:.2f} us", flush=True)
    man1 = E.load_json(os.path.join(PKG1, "circuits_manifest.json"))
    circuits, spam = [], []
    for s in man1["spam"]:
        dst = os.path.join(QPYD, os.path.basename(s["qpy_file"]))
        shutil.copyfile(os.path.join(PKG1, s["qpy_file"]), dst)
        assert sha(dst) == s["qpy_sha256"]
        spam.append(dict(arm="spam", name=s["name"], qpy_file="qpy/" + os.path.basename(dst), qpy_sha256=sha(dst), shots=SPAM_SHOTS,
                         source="kodolas_8q/csomag/qpy (bájtra azonos; eredetileg a Q1-é)"))
    c1 = [c for c in man1["circuits"] if c["name"] == "c8_r3__i1013"][0]
    dst = os.path.join(QPYD, "anchor_c8_r3__i1013.qpy")
    shutil.copyfile(os.path.join(PKG1, c1["qpy_file"]), dst)
    assert sha(dst) == c1["qpy_sha256"]
    anchor = dict(c1)
    anchor.update(name="anchor_c8_r3__i1013", arm="anchor_c8_1013", qpy_file="qpy/anchor_c8_r3__i1013.qpy", qpy_sha256=sha(dst),
                  source="kodolas_8q/csomag/qpy/c8_r3__i1013.qpy bájtra azonosan (10. futás: 10,12%)")
    circuits.append(anchor)
    for x in inst:
        opt = x["exact"]["opt_assignments"][0]
        for fam in ("c8", "a12"):
            r = res[f"{fam}_r3__i{x['seed']}"]
            with open(os.path.join(QPYD, r["name"] + ".qpy"), "rb") as f:
                full = qpy.load(f)[0]
            circuits.append(dict(name=r["name"], arm=f"{fam}_r3", fam=fam, r=3, instance=x["seed"], decoder=DECODER[fam],
                                 opt_assignment=[int(v) for v in opt], opt_clbit_index=opt_index(fam, opt),
                                 qpy_file="qpy/" + r["name"] + ".qpy", qpy_sha256=sha(os.path.join(QPYD, r["name"] + ".qpy")),
                                 n_cz=r["n_cz"], cz_all_seeds=r["cz_all_seeds"], n_1q_pulses=r["n_1q_pulses"], n_clbits=r["n_clbits"],
                                 measured_physical_qubits=measured_phys(full), duration_us=r["duration_us"], n_delay_not16=r["n_delay_not16"],
                                 source="csomag2/isa (level 3, 10 mag, a csomag\\ elrendezése) + ALAP 16 dt (pkg8.render8), a 10. futás kalibrációjának kapuidőivel"))
    shots = SHOTS
    dur = {c["name"]: c["duration_us"] * 1e-6 for c in circuits}

    def plan(n):
        pubs = [dict(circuit="spam12_zeros", role="spam", shots=SPAM_SHOTS), dict(circuit="spam12_ones", role="spam", shots=SPAM_SHOTS),
                dict(circuit="anchor_c8_r3__i1013", role="anchor", shots=ANCHOR_SHOTS)]
        for k, x in enumerate(inst):
            order = ("c8", "a12") if k % 2 == 0 else ("a12", "c8")
            for fam in order:
                pubs.append(dict(circuit=f"{fam}_r3__i{x['seed']}", role="arm", shots=n))
        m = sum(p["shots"] * (dur.get(p["circuit"], 3.0e-6) + REP_DELAY_S) for p in pubs)
        return pubs, m, max(1.047 * m + 3.95, 1.29 * m)
    pubs, m, b = plan(shots)
    while b > BUDGET_S:            # a terv szabálya: 16-os lépésekben csökken, amíg belefér
        shots -= 16
        pubs, m, b = plan(shots)
    man = dict(backend="ibm_kingston", experiment="kodolas_8q2", tag=TAG, instances=[x["seed"] for x in inst], n_instances=len(inst),
               shots_per_arm_instance=shots, arms=[dict(arm="c8_r3", fam="c8", r=3, shots=shots, role="D1, D2"),
                                                   dict(arm="a12_r3", fam="a12", r=3, shots=shots, role="D2"),
                                                   dict(arm="anchor_c8_1013", fam="c8", r=3, shots=ANCHOR_SHOTS, role="horgony (leíró)")],
               circuits=circuits, spam=spam, pubs=pubs, total_shots=int(sum(p["shots"] for p in pubs)), model_time_s=m, billed_estimate_s=b,
               ring12=E.load_json(os.path.join(E.ROOT, "results_v3", "hw_layout.json"))["ring"],
               runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
               decoders={"onehot12": "4 x 3 bit (3k, 3k+1, 3k+2 = ch0, ch1, elutasítás), érvényes: minden regiszterben pontosan egy 1-es",
                         "bin8": "4 x 2 bit (2k = ch0, 2k+1 = ch1), 00 = elutasítás, 11 tiltott"},
               clbit_convention="a counts kulcs jobbról j. karaktere = j. klasszikus bit = j. logikai qubit",
               terv_8q2_sha256=sha(os.path.join(PKG2, "terv_8q2.md")))
    E.save_json(os.path.join(PKG2, "circuits_manifest_8q2.json"), man)
    czs = {fam: [c["n_cz"] for c in circuits if c.get("fam") == fam and c["arm"] != "anchor_c8_1013"] for fam in ("c8", "a12")}
    durs = {fam: [c["duration_us"] for c in circuits if c.get("fam") == fam and c["arm"] != "anchor_c8_1013"] for fam in ("c8", "a12")}
    print("CZ:", {k: (min(v), max(v)) for k, v in czs.items()}, "µs:", {k: (round(min(v), 2), round(max(v), 2)) for k, v in durs.items()})
    print(f"lövés/kar/példány {shots}, {len(pubs)} pub, {man['total_shots']} lövés, modellidő {m:.2f} s, becsült elszámolt {b:.2f} s")
    return man


# ----------------------------------------------------------------------------------------------
# Jóslat (a terv hash-elése után)
# ----------------------------------------------------------------------------------------------
def _pred_one(c):
    m, pv, mi, dur = sim_qpy(os.path.join(PKG2, c["qpy_file"]), c["decoder"], c["opt_assignment"])
    return c["name"], m, mi, dur, pv.astype(np.float32)


def variant_shifts():
    """A v1-csomag M1-paraméterváltozatainak eltolása (nyers, érvényes): c8 az 1013-on (noisy8.json), a12 a 3 horgonypéldány átlagán."""
    rows = E.load_json(os.path.join(HERE, "noisy8.json"))["rows"]
    c13 = [x for x in rows if x["fam"] == "c8" and x["r"] == 3 and x["seed"] == 1013 and x["model"] == "M1:central"][0]
    sc = {k: [0.0] for k in ("p_opt_raw", "valid")}
    for x in rows:
        if x["fam"] == "c8" and x["r"] == 3 and x["seed"] == 1013 and x["model"].startswith("M1:") and x["model"] != "M1:central":
            for k in sc:
                sc[k].append(x[k] - c13[k])
    an = E.load_json(os.path.join(HERE, "noisy8_anchor.json"))["model"]
    cen = {k: float(np.mean([r[k] for r in an["central"]])) for k in ("p_opt_raw", "valid")}
    sa = {k: [0.0] for k in cen}
    for v, rr in an.items():
        if v == "central":
            continue
        for k in sa:
            sa[k].append(float(np.mean([r[k] for r in rr])) - cen[k])
    return {"c8": {k: [min(v), max(v)] for k, v in sc.items()}, "a12": {k: [min(v), max(v)] for k, v in sa.items()}}


def run_predict(workers=4):
    from concurrent.futures import ProcessPoolExecutor
    man = E.load_json(os.path.join(PKG2, "circuits_manifest_8q2.json"))
    assert man["terv_8q2_sha256"] == sha(os.path.join(PKG2, "terv_8q2.md")) == open(os.path.join(PKG2, "terv_8q2.sha256")).read().split()[0]
    t0 = time.time()
    out, dists = {}, {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for name, m, mi, dur, pv in ex.map(_pred_one, man["circuits"]):
            out[name] = dict(M1=m, ideal=mi, M1_dur_us=dur)
            dists[name] = pv
            print(f"[{time.time()-t0:6.0f}s] {name} M1 nyers {100*m['p_opt_raw']:.2f}% érvényes {100*m['valid']:.1f}% (ideális {100*mi['p_opt_raw']:.2f}%)", flush=True)
    np.savez_compressed(os.path.join(PKG2, "distributions_8q2.npz"), **dists)
    sh = variant_shifts()
    bands = {}
    for c in man["circuits"]:
        f = "a12" if c["fam"] == "a12" else "c8"
        m = out[c["name"]]["M1"]
        bands[c["name"]] = {k: [m[k] + sh[f][k][0], m[k] + sh[f][k][1]] for k in ("p_opt_raw", "valid")}
    E.save_json(os.path.join(PKG2, "pred_raw_8q2.json"), dict(per_circuit=out, bands_per_circuit=bands, shifts=sh, time_s=time.time() - t0))
    insts = man["instances"]
    c8 = np.array([out[f"c8_r3__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    a12 = np.array([out[f"a12_r3__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    print(f"c8 M1 átlag {100*c8.mean():.2f}% (sd {100*c8.std(ddof=1):.2f}), a12 {100*a12.mean():.2f}% (sd {100*a12.std(ddof=1):.2f}), "
          f"c8 > 6,25%: {(c8 > BASELINE).sum()}/{len(c8)}")


def render_kieg():
    """terv_8q2_kieg.md: az (a) erőtábla az új példányok M1-szórásával + a jóslat összefoglalója; a jóslat után, hardveradat előtt."""
    man = E.load_json(os.path.join(PKG2, "circuits_manifest_8q2.json"))
    pr = E.load_json(os.path.join(PKG2, "pred_raw_8q2.json"))["per_circuit"]
    pw = E.load_json(os.path.join(PKG2, "power_plan.json"))
    insts = man["instances"]
    n = man["shots_per_arm_instance"]
    c8 = np.array([pr[f"c8_r3__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    a12 = np.array([pr[f"a12_r3__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    v8 = np.array([pr[f"c8_r3__i{s}"]["M1"]["valid"] for s in insts])
    v12 = np.array([pr[f"a12_r3__i{s}"]["M1"]["valid"] for s in insts])
    id8 = np.array([pr[f"c8_r3__i{s}"]["ideal"]["p_opt_raw"] for s in insts])
    sd_a = float(c8.std(ddof=1))
    d = c8 - a12
    L = []
    w = L.append
    w("# 8q2: a terv kiegészítése — az (a) erőtábla és a jóslat összefoglalója\n")
    w(f"Ez a fájl a `terv_8q2.md` (SHA-256 `{sha(os.path.join(PKG2, 'terv_8q2.md'))}`) kiegészítése. A terv szerint a jóslat UTÁN, minden "
      "8q2-hardveradat ELŐTT készült; a döntési szabályokat, a példányokat és a lövésszámot nem változtatja. A hash-e a `terv_8q2_kieg.sha256`-ban "
      "és a `predictions_8q2.json`-ban.\n")
    w("## A jóslat összefoglalója (M1, a 10. futás kalibrációja, a csomag pontos áramkörein)\n")
    w(f"| kar | példányátlag, nyers P(opt) | szórás a példányok között | > 6,25% | érvényes arány | ideális P(opt) |")
    w("|---|---|---|---|---|---|")
    w(f"| `c8_r3` | {pc(c8.mean(), 2)}% | {pc(sd_a, 2)} pont | {(c8 > BASELINE).sum()}/{len(c8)} | {pc(v8.mean())}% | {pc(id8.mean())}% |")
    w(f"| `a12_r3` | {pc(a12.mean(), 2)}% | {pc(a12.std(ddof=1), 2)} pont | {(a12 > BASELINE).sum()}/{len(a12)} | {pc(v12.mean())}% | {pc(id8.mean())}% |")
    w(f"| c8 − a12 | {pc(d.mean(), 2)} pont | {pc(d.std(ddof=1), 2)} pont | {(d > 0).sum()}/{len(d)} pozitív | – | 0 (azonos) |")
    an = pr.get("anchor_c8_r3__i1013", {}).get("M1")
    if an:
        w(f"\nHorgony (1013, c8): M1 {pc(an['p_opt_raw'], 2)}%, a 10. futásban mért 10,12%.")
    w("\nElőre kimondva (a terv szerint): a 10. futás horgonyain az M1 a c8 érvényes arányát kb. 7 ponttal túlbecsülte, a példányok közti szórást "
      "alábecsülte (≈ 1,4 vs 2,7 pont). Az érvényes arányra szóló jóslatot ezért felülről torzítottnak, a szórást alulról torzítottnak tekintem.\n")
    w(f"## Az (a) erőtábla (σ = az M1-jóslat szórása az új {len(c8)} példányon: {pc(sd_a, 2)} pont)\n")
    w("| N | lövés / kar / példány | erő, μ = 6,8% | 7,25% | 7,7% | MEGBUKIK esélye, 6,8% |")
    w("|---|---|---|---|---|---|")
    rows_a = []
    for r in pw["table"]["b_hw3"]:
        N_, n_ = r["N"], r["n"]
        res = {mu: t_power(mu, sd_a, N_, n_) for mu in pw["mus"]}
        rows_a.append(dict(N=N_, n=n_, **{f"mu_{mu}": v for mu, v in res.items()}))
        mark = " **(választott)**" if N_ == N_INST else ""
        w(f"| {N_}{mark} | {n_} | " + " | ".join(("> 99%" if res[mu]["power"] > 0.995 else pc(res[mu]["power"], 0) + "%") for mu in pw["mus"]) +
          f" | {pc(res[0.068]['p_fail'], 3)}% |")
    w("\nA (b) (hardveres, 3 példány) és a (c) (köztes) tábla a `terv_8q2.md`-ben; a választott elrendezésnél a (b) a legóvatosabb.")
    text = "\n".join(L) + "\n"
    with open(os.path.join(PKG2, "terv_8q2_kieg.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    with open(os.path.join(PKG2, "terv_8q2_kieg.sha256"), "w", newline="\n") as f:
        f.write(f"{sha(os.path.join(PKG2, 'terv_8q2_kieg.md'))}  terv_8q2_kieg.md\n")
    E.save_json(os.path.join(PKG2, "power_a_new.json"), dict(sd_a_new=sd_a, rows=rows_a))
    print("terv_8q2_kieg.md", sha(os.path.join(PKG2, "terv_8q2_kieg.md")), "sd_a", sd_a)


# ----------------------------------------------------------------------------------------------
# Fagyasztás és önteszt
# ----------------------------------------------------------------------------------------------
def run_freeze():
    pj = os.path.join(PKG2, "predictions_8q2.json")
    if os.path.exists(pj):
        raise SystemExit("a predictions_8q2.json már rögzítve van")
    man = E.load_json(os.path.join(PKG2, "circuits_manifest_8q2.json"))
    raw = E.load_json(os.path.join(PKG2, "pred_raw_8q2.json"))
    pw = E.load_json(os.path.join(PKG2, "power_plan.json"))
    pa = E.load_json(os.path.join(PKG2, "power_a_new.json"))
    ac = E.load_json(os.path.join(PKG2, "anchor_check_run10.json"))
    insts = man["instances"]
    pr = raw["per_circuit"]
    summ = {}
    for arm in ("c8_r3", "a12_r3"):
        v = np.array([pr[f"{arm}__i{s}"]["M1"]["p_opt_raw"] for s in insts])
        summ[arm] = dict(mean_raw=float(v.mean()), sd_raw=float(v.std(ddof=1)), n_above=int((v > BASELINE).sum()),
                         mean_valid=float(np.mean([pr[f"{arm}__i{s}"]["M1"]["valid"] for s in insts])),
                         mean_post=float(np.mean([pr[f"{arm}__i{s}"]["M1"]["p_opt_post"] for s in insts])),
                         mean_ideal=float(np.mean([pr[f"{arm}__i{s}"]["ideal"]["p_opt_raw"] for s in insts])))
    files = ["terv_8q2.md", "terv_8q2_kieg.md", "circuits_manifest_8q2.json", "eval8q2.py", "run_ibm_8q2.py", "distributions_8q2.npz"] + \
        [c["qpy_file"] for c in man["circuits"]] + [s["qpy_file"] for s in man["spam"]]
    mf = {}
    for rel in ("pkg8q2.py", "pkg8.py", "noisy8.py", "enc8.py", "hwcost8.py", "hwcost8.json", "noisy8.json", "noisy8_anchor.json"):
        mf["kodolas_8q/" + rel] = sha(os.path.join(HERE, rel))
    for rel in ("instances_8q2.json", "power_plan.json", "power_a_new.json", "pred_raw_8q2.json", "anchor_check_run10.json", "a12_hw_vs_m1_runs6_7.json"):
        mf["kodolas_8q/csomag2/" + rel] = sha(os.path.join(PKG2, rel))
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        mf[rel] = sha(os.path.join(E.ROOT, rel))
    mf["kodolas_8q/csomag/runs/fetch_dc67j95s2omc738hknvg/job_meta.json"] = sha(os.path.join(FETCH10, "job_meta.json"))
    mf["kodolas_8q/csomag/runs/fetch_dc67j95s2omc738hknvg/counts_8q.json"] = sha(os.path.join(FETCH10, "counts_8q.json"))
    pred = dict(title="8q2: a 8 qubites kódolás új példányokon, populációs próba; előre rögzített jóslat",
                status="a hardveres adat ELŐTT rögzítve; a beküldésről a szülő session dönt",
                terv=dict(terv_8q2_md=sha(os.path.join(PKG2, "terv_8q2.md")), terv_8q2_kieg_md=sha(os.path.join(PKG2, "terv_8q2_kieg.md"))),
                instances=insts, n_instances=len(insts), shots_per_arm_instance=man["shots_per_arm_instance"],
                budget=dict(model_time_s=man["model_time_s"], billed_estimate_s=man["billed_estimate_s"], budget_s=BUDGET_S, n_pubs=len(man["pubs"]),
                            total_shots=man["total_shots"]),
                decision_rules=dict(N=len(insts), t_crit_df85=1.6630,
                                    D1=dict(baseline=BASELINE, text="a c8_r3 nyers P(opt)-jának példányátlaga > 6,25% (egyoldali 95%-os t-próba, df = N − 1)",
                                            nem_dontheto_ertelmezes=NEM_D1),
                                    D2=dict(text="c8_r3 − a12_r3, példányonként párosítva, átlag > 0 (egyoldali 95%-os t-próba, df = N − 1)",
                                            nem_dontheto_ertelmezes=NEM_D2),
                                    completeness="mind a N példány mindkét karja, a manifest szerinti pontos lövésszámmal; részleges job = nincs adat"),
                model=dict(name="M1 (hullam2/aer_ablacio/fit_M1.json), központi", calibration="10. kingstoni futás (dc67j95s…) calibration_at_job_time",
                           spam="a 10. futás spam12_zeros/ones pubjai (2 x 512)", anchor_check=ac.get("c8_r3_mean"), anchor_check_a12=ac.get("a12_r3_mean"),
                           variant_shifts=raw["shifts"]),
                summary=summ, per_circuit=pr, bands_per_circuit=raw["bands_per_circuit"],
                power=dict(b_hw3=pw["table"]["b_hw3"], c_m1_old30_x_a12infl=pw["table"]["c_m1_old30_x_a12infl"], a0_m1_old30=pw["table"]["a0_m1_old30"],
                           a_new=pa, sd=dict(b=pw["sd_b_hw3_instance"], a0=pw["sd_a0_m1_old30"], c=pw["sd_a0_m1_old30"] * pw["a12_infl"], a=pa["sd_a_new"])),
                hashes={f: sha(os.path.join(PKG2, f)) for f in files}, model_files=mf)
    E.save_json(pj, pred)
    h = sha(pj)
    with open(os.path.join(PKG2, "predictions_8q2.sha256"), "w", newline="\n") as f:
        f.write(f"{h}  predictions_8q2.json\n")
    with open(os.path.join(PKG2, "hashes_8q2.sha256"), "w", newline="\n") as f:
        for rel in ["predictions_8q2.json"] + files + ["terv_8q2.sha256", "terv_8q2_kieg.sha256"]:
            f.write(f"{sha(os.path.join(PKG2, rel))}  {rel}\n")
    print("predictions_8q2.json", h)
    for rel in ("terv_8q2.md", "terv_8q2_kieg.md", "circuits_manifest_8q2.json", "eval8q2.py", "run_ibm_8q2.py"):
        print(rel, sha(os.path.join(PKG2, rel)))


def _synthetic_counts(man, p_c8, p_a12, extra=None):
    """Szintetikus counts: minden körnek pontosan a manifest szerinti lövés; az optimum kulcsa k = round(n p), a többi egy érvényes nem-optimális kulcs."""
    pubs = []
    sh = {p["circuit"]: p["shots"] for p in man["pubs"]}
    by = {c["name"]: c for c in man["circuits"]}
    for p in man["pubs"]:
        n = sh[p["circuit"]]
        if p["circuit"].startswith("spam"):
            pubs.append(dict(circuit=p["circuit"], shots=n, counts={"0" * 12: n}))
            continue
        c = by[p["circuit"]]
        nb = c["n_clbits"]
        if c["arm"] == "c8_r3":
            q = p_c8[c["instance"]]
        elif c["arm"] == "a12_r3":
            q = p_a12[c["instance"]]
        else:
            q = 0.1
        k = int(round(n * q))
        opt = c["opt_clbit_index"]
        other = 0 if c["decoder"] == "bin8" else (0b001001001001 if opt != 0b001001001001 else 0b010010010010)   # érvényes, nem optimális
        if other == opt:
            other = 1
        pubs.append(dict(circuit=p["circuit"], shots=n, counts={format(opt, f"0{nb}b"): k, format(other, f"0{nb}b"): n - k}))
    return dict(pubs=pubs, problems=extra or [])


def run_selftest():
    import copy
    from qiskit import qpy
    from qiskit_aer import AerSimulator
    sys.path.insert(0, PKG2)
    import eval8q2 as EV
    man = E.load_json(os.path.join(PKG2, "circuits_manifest_8q2.json"))
    pred = E.load_json(os.path.join(PKG2, "predictions_8q2.json"))
    insts = man["instances"]
    rep = {}
    # 0) hash-ellenőrzés és t-kritikus érték
    EV.check_hashes(os.path.join(PKG2, "circuits_manifest_8q2.json"), os.path.join(PKG2, "predictions_8q2.json"))
    from scipy.stats import t as tdist
    rep["t_crit_df85_scipy"] = float(tdist.ppf(0.95, 85))
    assert abs(rep["t_crit_df85_scipy"] - 1.6630) < 5e-4
    # 1) zajmentes Aer-minták a manifest pontos lövésszámával, a qpy-kből
    sim = AerSimulator(method="statevector")
    pubs = []
    for p in man["pubs"]:
        nm = p["circuit"]
        qf = [c["qpy_file"] for c in man["circuits"] + man["spam"] if c["name"] == nm][0]
        with open(os.path.join(PKG2, qf), "rb") as f:
            qc = qpy.load(f)[0]
        cnt = sim.run(qc, shots=p["shots"], seed_simulator=zlib.crc32(nm.encode())).result().get_counts()
        pubs.append(dict(circuit=nm, shots=p["shots"], counts=cnt))
    r = EV.evaluate(dict(pubs=pubs, problems=[]), man, pred)
    ideal_mean = float(np.mean([pred["per_circuit"][f"c8_r3__i{s}"]["ideal"]["p_opt_raw"] for s in insts]))
    ideal_a12 = float(np.mean([pred["per_circuit"][f"a12_r3__i{s}"]["ideal"]["p_opt_raw"] for s in insts]))
    se = math.sqrt(ideal_mean * (1 - ideal_mean) / man["shots_per_arm_instance"] / len(insts))
    rep["ideal"] = dict(c8_mean=r["D1"]["mean"], c8_ideal=ideal_mean, z=(r["D1"]["mean"] - ideal_mean) / se,
                        a12_mean=r["descriptive"]["a12_r3"]["mean_raw"], a12_ideal=ideal_a12,
                        valid_c8=r["descriptive"]["c8_r3"]["mean_valid"], valid_a12=r["descriptive"]["a12_r3"]["mean_valid"],
                        D1=r["D1"]["verdict"], D2=r["D2"]["verdict"])
    assert abs(rep["ideal"]["z"]) < 4 and rep["ideal"]["valid_c8"] == 1.0 and rep["ideal"]["valid_a12"] == 1.0 and rep["ideal"]["D1"] == "TELJESÜL"
    # 2) M1-ből mintavételezett counts
    dz = np.load(os.path.join(PKG2, "distributions_8q2.npz"))
    rng = np.random.default_rng(2026)
    pubs = []
    by = {c["name"]: c for c in man["circuits"]}
    for p in man["pubs"]:
        nm = p["circuit"]
        if nm.startswith("spam"):
            pubs.append(dict(circuit=nm, shots=p["shots"], counts={"0" * 12: p["shots"]}))
            continue
        pv = dz[nm].astype(float)
        pv /= pv.sum()
        dr = rng.multinomial(p["shots"], pv)
        nb = by[nm]["n_clbits"]
        pubs.append(dict(circuit=nm, shots=p["shots"], counts={format(i, f"0{nb}b"): int(k) for i, k in enumerate(dr) if k}))
    r = EV.evaluate(dict(pubs=pubs, problems=[]), man, pred)
    rep["m1_sampled"] = dict(c8_mean=r["D1"]["mean"], c8_pred=pred["summary"]["c8_r3"]["mean_raw"], D1=r["D1"]["verdict"], lo=r["D1"]["lo95"],
                             D2=r["D2"]["verdict"], d2_mean=r["D2"]["mean"], bands=r["descriptive"]["band_inside_counts"])
    assert abs(rep["m1_sampled"]["c8_mean"] - rep["m1_sampled"]["c8_pred"]) < 0.004
    # 3) minden döntési ág szintetikus countsokkal
    alt = {s: (0.01 if k % 2 else -0.01) for k, s in enumerate(insts)}
    cases = {
        "D1 TELJESÜL, D2 TELJESÜL": ({s: 0.09 + alt[s] for s in insts}, {s: 0.05 + alt[s] / 2 for s in insts}, ("TELJESÜL", "TELJESÜL")),
        "D1 MEGBUKIK, D2 MEGBUKIK": ({s: 0.03 + alt[s] for s in insts}, {s: 0.05 + alt[s] for s in insts}, ("MEGBUKIK", "MEGBUKIK")),
        "D1 NEM DÖNTHETŐ, D2 NEM DÖNTHETŐ": ({s: 0.0625 + 3 * alt[s] for s in insts}, {s: 0.0625 + 3 * alt[s] for s in insts}, ("NEM DÖNTHETŐ", "NEM DÖNTHETŐ")),
    }
    rep["branches"] = {}
    for name, (pc8, pa12, want) in cases.items():
        r = EV.evaluate(_synthetic_counts(man, pc8, pa12), man, pred)
        got = (r["D1"]["verdict"], r["D2"]["verdict"])
        rep["branches"][name] = dict(got=got, D1=[r["D1"]["mean"], r["D1"]["lo95"], r["D1"]["hi95"]],
                                     text=r["D1"].get("nem_dontheto_szoveg"), text2=r["D2"].get("nem_dontheto_szoveg"))
        assert got == want, (name, got)
        if "NEM" in want[0]:
            assert r["D1"]["nem_dontheto_szoveg"] and "X%" not in r["D1"]["nem_dontheto_szoveg"] and "[lo; hi]" not in r["D1"]["nem_dontheto_szoveg"]
            assert r["D2"]["nem_dontheto_szoveg"] and "X pont" not in r["D2"]["nem_dontheto_szoveg"]
    # 4) leállási feltételek
    base = _synthetic_counts(man, {s: 0.08 for s in insts}, {s: 0.05 for s in insts})
    stops = {}

    def expect_stop(tag, fn):
        try:
            fn()
        except SystemExit as e:
            stops[tag] = str(e)[:140]
            return
        raise AssertionError("nem állt le: " + tag)
    expect_stop("problems nem üres", lambda: EV.evaluate(dict(base, problems=["x"]), man, pred))
    dup = copy.deepcopy(base); dup["pubs"].append(copy.deepcopy(dup["pubs"][5]))
    expect_stop("duplikált pub", lambda: EV.evaluate(dup, man, pred))
    miss = copy.deepcopy(base); miss["pubs"] = [p for p in miss["pubs"] if p["circuit"] != f"a12_r3__i{insts[7]}"]
    expect_stop("hiányzó pub", lambda: EV.evaluate(miss, man, pred))
    bad = copy.deepcopy(base); k0 = next(iter(bad["pubs"][10]["counts"])); bad["pubs"][10]["counts"][k0] += 1
    expect_stop("lövésszám-eltérés", lambda: EV.evaluate(bad, man, pred))
    man2 = copy.deepcopy(man); man2["instances"] = man2["instances"][:-1]; man2["n_instances"] -= 1
    expect_stop("N eltér", lambda: EV.evaluate(base, man2, pred))
    tmpd = os.path.join(PKG2, "_selftest_tmp")
    os.makedirs(tmpd, exist_ok=True)
    shutil.copyfile(os.path.join(PKG2, "predictions_8q2.json"), os.path.join(tmpd, "predictions_8q2.json"))
    with open(os.path.join(tmpd, "predictions_8q2.sha256"), "w") as f:
        f.write("0" * 64 + "  predictions_8q2.json\n")
    expect_stop("rossz predictions-hash", lambda: EV.check_hashes(os.path.join(PKG2, "circuits_manifest_8q2.json"), os.path.join(tmpd, "predictions_8q2.json")))
    shutil.rmtree(tmpd)
    rep["stops"] = stops
    E.save_json(os.path.join(PKG2, "selftest_8q2.json"), rep)
    print(json.dumps(rep, ensure_ascii=False, indent=1, default=str)[:4000])
    print("SELFTEST 8q2 OK")


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--freeze" in a:
        run_freeze()
    if "--selftest" in a:
        run_selftest()
    if "--predict" in a:
        run_predict()
    if "--kieg" in a:
        render_kieg()
    if "--terv" in a and os.path.exists(os.path.join(PKG2, "terv_8q2.sha256")) and "--force-terv" not in a:
        raise SystemExit("a terv már hash-elve van (terv_8q2.sha256); nem írom újra")
    if "--build" in a:
        run_build()
    if "--instances" in a:
        run_instances()
    if "--power" in a:
        run_power()
    if "--terv" in a:
        if os.path.exists(os.path.join(PKG2, "predictions_8q2.json")):
            raise SystemExit("a jóslat már létezik; a terv nem írható újra")
        render_terv()
