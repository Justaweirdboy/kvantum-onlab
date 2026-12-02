"""8q3: KM (c8_r3) kontra büntetőtagos (b8) ugyanabban a 8 qubites bináris kódban, párosított populációs próba. Semmit nem küld be.

Lépések (a sorrend a pre-regisztráció része):
  python pkg8q3.py --terv        # csomag3/terv_8q3.md + .sha256: a b8 kiválasztási szabálya, a példány-, lövés- és döntési szabályok, erő
  python pkg8q3.py --select      # a b8 kiválasztása: M1 (11. futás kalibrációja) a 10 kiválasztó példányon, r x λ rács
  python pkg8q3.py --instances   # az új példányok (a 8q2 tartaléka, majd 1278-tól)
  python pkg8q3.py --kieg        # csomag3/terv_8q3_kieg.md + .sha256: a nyertes, N, lövés, költség (a jóslat ELŐTT)
  python pkg8q3.py --build       # ISA-k, qpy, manifest
  python pkg8q3.py --predict     # M1 minden áramkörre
  python pkg8q3.py --freeze      # predictions_8q3.json + .sha256 + hashes_8q3.sha256
  python pkg8q3.py --selftest    # a kiértékelő önteszte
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
PKG3 = os.path.join(HERE, "csomag3")
QPYD = os.path.join(PKG3, "qpy")
ISAD = os.path.join(PKG3, "isa")
PKG1 = os.path.join(HERE, "csomag")
PKG2 = os.path.join(HERE, "csomag2")
FETCH11 = os.path.join(PKG2, "runs", "fetch_dc68dbqnj2vs73dmemlg")
FETCH10 = os.path.join(PKG1, "runs", "fetch_dc67j95s2omc738hknvg")
TAG = "d2d_8q3"
N_INST = 86
SPAM_SHOTS = 512
ANCHOR_SHOTS = 1024
BUDGET_S = 40.0
REP_DELAY_S = 250e-6
DELTA_EQ = 0.010              # a TOST ekvivalenciasávja: ±1,0 pont
R_CAND = (3, 4, 5, 6)
SIGMAS = (0.0148, 0.020)      # a párosított különbség szórása (lövészajjal): a 8q2 c8 − a12-é, és egy óvatosabb
DELTAS = (0.0, 0.005, 0.010, 0.020)


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def pc(x, d=1):
    return f"{100 * x:.{d}f}".replace(".", ",")


# ----------------------------------------------------------------------------------------------
# Erő (Monte Carlo: x̄ ~ N(Δ, σ²/N), s² ~ σ² χ²(N−1)/(N−1))
# ----------------------------------------------------------------------------------------------
def power_mc(delta, sigma, N, n_mc=400000, seed=7):
    from scipy.stats import t
    rng = np.random.default_rng(seed)
    xb = rng.normal(delta, sigma / math.sqrt(N), n_mc)
    s = sigma * np.sqrt(rng.chisquare(N - 1, n_mc) / (N - 1))
    se = s / math.sqrt(N)
    t2, t1 = t.ppf(0.975, N - 1), t.ppf(0.95, N - 1)
    km = xb - t2 * se > 0
    pen = xb + t2 * se < 0
    eq = (xb - t1 * se > -DELTA_EQ) & (xb + t1 * se < DELTA_EQ)
    return dict(p_km_better=float(km.mean()), p_pen_better=float(pen.mean()), p_no_diff=float((~km & ~pen).mean()), p_equiv=float(eq.mean()),
                p_km_and_equiv=float((km & eq).mean()), p_nodiff_and_equiv=float((~km & ~pen & eq).mean()),
                p_inconclusive=float((~km & ~pen & ~eq).mean()), t975=float(t2), t95=float(t1))


# ----------------------------------------------------------------------------------------------
# M1 a 11. futás kalibrációjával (a noisy8.py-t nem módosítja)
# ----------------------------------------------------------------------------------------------
SPAM_CLMAP = [52, 53, 55, 71, 72, 74, 58, 73, 75, 51, 54, 59]


def spam_from(counts_path):
    c = E.load_json(counts_path)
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


def m1_run11():
    import noisy8 as N
    if "run11" not in N._CAL:
        cj = E.load_json(os.path.join(FETCH11, "job_meta.json"))["calibration_at_job_time"]
        N._CAL["run11"] = N.C.Cal(cj, spam_from(os.path.join(FETCH11, "counts_8q2.json")), N.RING)
    return N


def metrics_of(pv, decoder, opt):
    import pkg8
    return pkg8._m(pv, dict(decoder=decoder, opt_assignment=opt))


def sim_full(full, decoder, opt):
    N = m1_run11()
    ops, perm = N.extract_full(full)
    q, info = N.sim_m1(ops, perm, "run11", N.m1_params())
    pv = N.marginal(q, perm)
    pid = N.marginal(N.C.ideal_probs(ops), perm)
    return metrics_of(pv, decoder, opt), pv, metrics_of(pid, decoder, opt), info["dur_us"]


# ----------------------------------------------------------------------------------------------
# Áramkörök
# ----------------------------------------------------------------------------------------------
def logical_circuit(idict, fam, r=3, lam_f=None):
    import hwcost8 as HC
    if fam == "c8":
        return HC.circuits_for(idict, "c8", 3, None)
    inst = E.V.inst_from_json(idict)
    e = E.load_json(os.path.join(HERE, "ramps8_selection.json"))["entries"][f"bin|{r}|{E.lam_name(lam_f)}"]
    m = E.model8(inst, "bin", E.lam_value(inst, lam_f))
    return E.with_measure(E.pen8_circuit(m, V3.ramp(e["dg"], e["db"], r)))


_T = {}


def compile_render(idict, fam, r=3, lam_f=None, name=None):
    """Fordítás a rögzített gyűrűre a karhoz tartozó elrendezéssel (hwcost8.json: c8 -> 'c8', b8 -> 'b8'), level 3, 10 mag, majd ALAP 16 dt."""
    import pkg8
    N = m1_run11()
    if "tgt" not in _T:
        ring = E.load_json(os.path.join(E.ROOT, "results_v3", "hw_layout.json"))["ring"]
        _T["tgt"] = V3.ring_target(V3.H.get_fake().target, ring)
        _T["hc"] = E.load_json(os.path.join(HERE, "hwcost8.json"))
    qc = logical_circuit(idict, fam, r, lam_f)
    t, bs, czs = V3.transpile_pinned_all(qc, _T["tgt"], _T["hc"]["layouts"][fam]["layout"], list(range(10)))
    ops, perm = N.local_ops(t)
    sch = N.C.to_sched(ops, N.cal("run11"))
    full = pkg8.render8(ops, perm, name or "x", sch)
    ops2, perm2 = N.extract_full(full)
    assert perm2 == perm
    assert float(np.abs(N.marginal(N.C.ideal_probs(ops2), perm2) - N.marginal(N.C.ideal_probs(ops), perm)).max()) < 1e-9
    return t, full, czs, bs


# ----------------------------------------------------------------------------------------------
# Terv (a kiválasztás ELŐTT)
# ----------------------------------------------------------------------------------------------
NEM_D1A = ("A c8 − b8 nyers P(opt)-különbség példányátlaga X pont, a kétoldali 95%-os t-intervallum [lo; hi] tartalmazza a 0-t: a KM és a "
           "büntetőtagos keverő között ezen a populáción nincs kimutatható különbség. Ez önmagában nem jelenti, hogy egyformák; az "
           "ekvivalenciáról a D1b dönt.")
NEM_D1B = ("A c8 − b8 nyers P(opt)-különbség 90%-os t-intervalluma [lo; hi] nem fér bele a ±1,0 pontos sávba: ekvivalencia ±1,0 ponton belül "
           "nem mutatható ki.")
NO_REPEAT = ("Ugyanezen D1 alatt nincs ismétlés és nincs összevonás más futásokkal (a 8q2-vel sem). Egy esetleges új mérés új, előre "
             "rögzített terv.")


def used_hw_ids():
    import pkg8q2 as P2
    used = P2.used_on_hardware()
    used["11. futás (8q2)"] = [f"12q_{s}" for s in E.load_json(os.path.join(PKG2, "circuits_manifest_8q2.json"))["instances"]]
    return used


def render_terv():
    used = used_hw_ids()
    ids12 = sorted({int(x.split("_")[1]) for v in used.values() for x in v if x.startswith("12q_")})
    sel_inst = [i["seed"] for i in E.instances("selection")]
    pw = {s: {d: power_mc(d, s, N_INST) for d in DELTAS} for s in SIGMAS}
    E.save_json(os.path.join(PKG3, "power_8q3.json"), {str(s): {str(d): v for d, v in r.items()} for s, r in pw.items()})
    L = []
    w = L.append
    w("# 8q3: a KM és a büntetőtagos keverő összevetése ugyanabban a 8 qubites bináris kódban, előre rögzített terv\n")
    w("Készült a b8 kiválasztása, a jóslat és minden 8q3-hardveradat előtt; a hash-e a `terv_8q3.sha256`-ban. A kiválasztás után egy külön "
      "hash-elt kiegészítés (`terv_8q3_kieg.md`) rögzíti a nyertest, a lövésszámot és a költséget, még a jóslat előtt.\n")
    w("## Kérdés\n")
    w("A projekt fő állítása (a kényszermegőrző keverő nyersen jobb a büntetőtagosnál) csak a one-hot kódra igaz, vagy a 8 qubites bináris "
      "kódban is? A 8q2 (11. futás) szerint a c8_r3 a gépen 6,06%-ot ad 86 példányon; a szimuláció (M1) szerint 8 qubiten a bináris "
      "büntetőtagos majdnem utoléri a KM-et (r = 6: 7,16–7,35% a c8_r3 7,71%-ához). A hardveren eddig csak a d8_r4 futott büntetőtagosként, de "
      "az kódban, keverőben és mélységben is eltért.\n")
    w("## A kódválasztás (elvi döntés, nem M1-szám alapján)\n")
    w("- A büntetőtagos kar **ugyanazt a kódot** használja, mint a c8: bináris, 2 qubit / pár, ch0 = (a = 1), ch1 = (b = 1), 00 = elutasítás, "
      "11 tiltott; a költség ugyanaz a 12 ZZ + Z, plusz a büntetés λ·x_a·x_b (4 ZZ). Kezdés |+⟩⁸, keverő X (exp(+iβΣX)).")
    w("- A két kar között így csak a keverő (és a hozzá tartozó kezdőállapot és büntetőtag), valamint a mélység tér el. A domain-wall (d8) "
      "kimarad, mert más kód.\n")
    w("## A b8 kiválasztási szabálya (a kiválasztás előtt rögzítve)\n")
    w(f"- **Jelöltek:** r ∈ {{{', '.join(map(str, R_CAND))}}} × λ ∈ {{" + ", ".join(E.lam_name(f) for f in E.LAM_FACTORS) +
      "} (a meglévő λ-rács). A rámpa minden (r, λ)-ra a meglévő, energiaszabállyal a 10 kiválasztó példányon választott (Δγ, Δβ) "
      f"(`ramps8_selection.json`, SHA-256 `{sha(os.path.join(HERE, 'ramps8_selection.json'))[:16]}…`).")
    w(f"- **Mérték:** a zajos M1 nyers P(opt)-jának átlaga a **10 kiválasztó példányon** ({', '.join(map(str, sel_inst))}); a tesztpéldányok "
      "és az új példányok nem szerepelnek. A legnagyobb átlag nyer; egyezésnél (1e-6-on belül) a kevesebb CZ, majd a kisebb r.")
    w("- **Modell:** M1 (`hullam2/aer_ablacio/core.py`, `fit_M1.json`) a **11. kingstoni futás** (`dc68dbqnj2vs73dmemlg`) "
      "`calibration_at_job_time` kalibrációjával és a futás SPAM-pubjaiból (2 × 512 lövés) becsült kiolvasási hibákkal.")
    w("- **Áramkörök:** ugyanúgy, mint a csomagban lesz: a rögzített 12 qubites gyűrű, preset level 3, 10 fordítómagból a legkevesebb CZ, "
      "explicit 16 dt-s ALAP-várakozások (`pkg8.render8`).")
    w("- **A b8 elrendezése:** ugyanaz a 12 fizikai qubit, mint eddig (51–52–53–54–55–59–75–74–73–72–71–58), de a logikai → fizikai "
      "hozzárendelés karonként a projekt szabályával (`V3.choose_layout`, kiválasztó példány, r = 2) van választva (`hwcost8.json`): "
      "c8 → [54, 55, 59, 75, 52, 53, 74, 73], b8 → [54, 55, 53, 59, 52, 75, 51, 74]. Indok: a c8 elrendezése a b8-nak többe kerül "
      "(az 1002-es példányon r = 3/4/5/6: 239/319/397/477 CZ a saját 204/284/364/444 helyett, és 2–4 µs-mal hosszabb), ez a b8-at hátrányba hozná.\n")
    w("## Példányok (szabály)\n")
    w("- Ugyanaz a generátor és szűrő, mint a 8q2-ben: `d2d_v2.make_instance_v2(4, 2, seed)`, a v3 szűrője, plusz egyedi, nem elutasító optimum.")
    w("- **Sorrend:** először az `instances_8q2.json` 14 fel nem használt jogosult magja (a 8q2 tartaléka), majd 1278-tól ID-sorrendben, "
      f"amíg N = {N_INST} össze nem jön. A jósolt P(opt) nem szerepel.")
    w(f"- **Kizárva:** minden eddig hardveren futott példány ({len(ids12)} különböző (4,2)-es: a 30 v3-tesztpéldány és a 8q2 86 példánya), "
      "a 10 kiválasztó példány (a b8 kiválasztására szolgál), és a 15 qubites, illetve a régi v2-példányok. A teljes lista a kiegészítésben.\n")
    w("## Karok és futás\n")
    w("- **`c8_r3`** (a csomag2 szabályával fordítva) és **`b8_r*`** (a nyertes) minden példányon, ugyanannyi lövéssel, váltakozó sorrendben "
      "(páros sorszám: c8 előbb, páratlan: b8 előbb). SPAM 2 × 512 a job elején. Kis horgony: a `csomag\\qpy\\c8_r3__i1013.qpy` bájtra "
      f"azonosan, {ANCHOR_SHOTS} lövés (a 10. futásban 10,12%, a 11.-ben 10,25%); a döntésben nem szerepel.")
    w("- Twirl, mérés-twirl és DD kikapcsolva; egy job; tag `d2d_8q3`.")
    w(f"- **N és lövésszám:** N = {N_INST} (2N + 3 = 175 pub, a már elfogadott legnagyobb jobméret); a lövés / kar / példány a legnagyobb 16-tal "
      "osztható szám, amellyel a becsült elszámolt idő (a hw6/Q2 szabálya, max(1,047·modell + 3,95 s; 1,29·modell)) a megépített áramkörök "
      f"hosszával legfeljebb {BUDGET_S:.0f} s. A konkrét értéket a kiegészítés rögzíti (a nyertes hosszától függ; várhatóan 650–690).\n")
    w("## Döntési szabályok (előre rögzítve)\n")
    w("Példányonként Δᵢ = c8ᵢ − b8ᵢ (nyers P(opt), az optimum kulcsának aránya a kar lövéseiben, korrekció nélkül). A t-próbák a példányonkénti "
      "Δᵢ-kből számolnak (s = minta-szórás, N − 1-gyel), így a lövészaj is bennük van.\n")
    w("- **D1a (kétoldali 95%-os t-intervallum, df = N − 1, t₀,₉₇₅;₈₅ = 1,988):** ha az intervallum 0 fölött van: **„a KM jobb”**; ha 0 alatt: "
      "**„a büntetőtagos jobb”**; különben **„nincs kimutatható különbség”**.")
    w(f"  > Ha nincs kimutatható különbség (szó szerint): „{NEM_D1A}”")
    w(f"- **D1b (ekvivalencia, TOST, 90%-os t-intervallum, t₀,₉₅;₈₅ = 1,663):** ha az intervallum a (−{pc(DELTA_EQ)}; +{pc(DELTA_EQ)}) pontos sávon "
      "belül van: **„ekvivalens ±1,0 ponton belül”**; különben **„az ekvivalencia nem mutatható ki”**.")
    w(f"  > Ha nem mutatható ki (szó szerint): „{NEM_D1B}”")
    w("- **A δ = 1,0 pont indoka:** fele a 8q2-ben mért kódolási hatásnak (c8 − a12 = +1,99 pont), a c8 szintjének kb. hatoda, és jóval kisebb "
      "a one-hot kódban a hardveren mért KM–büntetőtagos különbségnél (7. futás: KM 3,98% vs 0,68–1,26%, kb. 2,7–3,3 pont). Egy ±1 ponton belüli "
      "ekvivalencia tehát azt jelentené, hogy a one-hot kódban látott nagy KM-előny a bináris kódban nem jelenik meg.")
    w("- **A két ítélet együttes olvasása:**\n")
    w("| D1a | D1b | olvasat |")
    w("|---|---|---|")
    w("| a KM jobb | ekvivalens | a KM jobb, de kevesebb mint 1 ponttal: gyakorlatilag kicsi különbség |")
    w("| a KM jobb | nem mutatható ki | a KM jobb, és a különbség 1 pontnál nagyobb is lehet: a fő állítás a bináris kódban is áll |")
    w("| nincs kimutatható különbség | ekvivalens | a két keverő ±1 ponton belül egyforma: a KM-előny a bináris kódban nem jelenik meg |")
    w("| nincs kimutatható különbség | nem mutatható ki | eldöntetlen |")
    w("| a büntetőtagos jobb | ekvivalens | a büntetőtagos jobb, de kevesebb mint 1 ponttal |")
    w("| a büntetőtagos jobb | nem mutatható ki | a büntetőtagos jobb, a különbség 1 pontnál nagyobb is lehet |")
    w("")
    w(f"- {NO_REPEAT}")
    w("- **A c8_r3-ra nincs alapvonal-döntés:** itt csak páros referencia; a 8q2 rögzített szövege szerint a 8q2 D1-jével nem vonható össze.")
    w(f"- **Teljesség:** mind a {N_INST} példány mindkét karja kell, a manifest szerinti pontos lövésszámmal; példányt nem hagyunk el és nem pótolunk. "
      "Sikertelen vagy részleges job = nincs adat, a D1 nem értékelhető.")
    w("- **Leíró (nem döntés):** a két kar példányátlaga, az érvényes arány, az utószűrt P(opt), az alapvonal (6,25%) fölötti példányok száma "
      "karonként, a hardver/M1 arány karonként, a Δᵢ > 0 példányok száma, a horgony.")
    w("- **Kiértékelő:** `eval8q3.py`; leáll, ha a hash-ek nem egyeznek, a `problems` kulcs hiányzik vagy nem üres, egy pub kétszer szerepel, "
      f"ismeretlen (a manifestben nem szereplő) pub van, hiányzik egy pub, egy pub lövésszáma eltér, vagy a példányszám nem {N_INST}. "
      "A szó szerinti értelmezéseket kitöltve írja ki.\n")
    w("## Erő (N = 86; Monte Carlo, 400 000 húzás)\n")
    w("σ = a párosított különbség példányok közti szórása, a lövészajjal együtt (kb. 700 lövés / kar): 1,48 pont (a 8q2 c8 − a12 különbségéé) és "
      "egy óvatosabb 2,0 pont. A Δ = 0 sorban a „KM jobb” vagy „büntetőtagos jobb” valószínűsége az első fajú hiba (≈ 5%).\n")
    w("| σ | valódi Δ (pont) | D1a: „KM jobb” | D1a: „nincs különbség” | D1b: „ekvivalens ±1” | együtt: KM jobb és ekvivalens | eldöntetlen |")
    w("|---|---|---|---|---|---|---|")
    for s in SIGMAS:
        for d in DELTAS:
            r = pw[s][d]
            w(f"| {pc(s, 2)} | {pc(d)} | {pc(r['p_km_better'], 0)}% | {pc(r['p_no_diff'], 0)}% | {pc(r['p_equiv'], 0)}% | "
              f"{pc(r['p_km_and_equiv'], 0)}% | {pc(r['p_inconclusive'], 1)}% |")
    w("")
    w("A D1b ereje Δ = 0-nál a ±1 pontos sávra közel 1; Δ = 1,0-nál ≈ 5% (a sáv szélén, ahogy kell). A D1a Δ = 0,5 pontot σ = 1,48-nál "
      "kb. 85%-kal, σ = 2,0-nál kb. 60%-kal mutat ki.\n")
    w("## Jóslat (a kiválasztás és a kiegészítés UTÁN)\n")
    w("- M1 a 11. futás kalibrációjával minden áramkörre (mindkét kar, minden példány, horgony), a csomag pontos áramkörein.")
    w("- **Előre kimondva:** a 11. futáson az M1 a c8-at túlbecsülte (hardver/M1 = 0,82; érvényes arány 67,2 vs 76,5%), az a12-t közel jól "
      "adta (0,93). A büntetőtagos 8 qubites karra nincs hardveres összevetés (a d8_r4-et a 10. futásban túlbecsülte: 3,93 vs 5,64–7,19%).\n")
    w("## Korlátok\n")
    w("- Egy nap, egy gép, egy gyűrű; a b8-at a modell választja (a kiválasztó példányokon), így a b8 a modell hibáit örökli.")
    w("- A c8 és a b8 mélysége eltérhet; a D1 a két, külön-külön a saját szabályával választott beállítás összevetése, nem azonos mélységeké.")
    w("- A 6,25% fölötti érték sem klasszikus előny: ezen a méreten a kimerítő keresés és az 1-opt is megtalálja az optimumot.")
    text = "\n".join(L) + "\n"
    os.makedirs(PKG3, exist_ok=True)
    with open(os.path.join(PKG3, "terv_8q3.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    with open(os.path.join(PKG3, "terv_8q3.sha256"), "w", newline="\n") as f:
        f.write(f"{sha(os.path.join(PKG3, 'terv_8q3.md'))}  terv_8q3.md\n")
    print("terv_8q3.md", sha(os.path.join(PKG3, "terv_8q3.md")))
    for s in SIGMAS:
        for d in DELTAS:
            r = pw[s][d]
            print(f"σ={100*s:.2f} Δ={100*d:.1f}: KM jobb {r['p_km_better']:.3f}, nincs kül. {r['p_no_diff']:.3f}, ekv {r['p_equiv']:.3f}, eldöntetlen {r['p_inconclusive']:.3f}")


# ----------------------------------------------------------------------------------------------
# A b8 kiválasztása (a terv hash-elése után)
# ----------------------------------------------------------------------------------------------
def _select_one(args):
    r, lam_f, sd = args
    idict = [i for i in E.instances("selection") if i["seed"] == sd][0]
    t, full, czs, bs = compile_render(idict, "b8", r, lam_f, name=f"sel_b8_r{r}_{E.lam_name(lam_f)}_i{sd}")
    opt = idict["exact"]["opt_assignments"][0]
    m, pv, mi, dur = sim_full(full, "bin8", opt)
    return dict(r=r, lam=E.lam_name(lam_f), lam_f=lam_f, seed=sd, cz=min(czs), dur_us=dur, M1=m, ideal=mi)


def run_select(workers=5):
    from concurrent.futures import ProcessPoolExecutor
    assert sha(os.path.join(PKG3, "terv_8q3.md")) == open(os.path.join(PKG3, "terv_8q3.sha256")).read().split()[0]
    sel = [i["seed"] for i in E.instances("selection")]
    jobs = [(r, f, sd) for r in R_CAND for f in E.LAM_FACTORS for sd in sel]
    t0 = time.time()
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, row in enumerate(ex.map(_select_one, jobs)):
            rows.append(row)
            if k % 20 == 0:
                print(f"[{time.time()-t0:6.0f}s] {k+1}/{len(jobs)} r={row['r']} {row['lam']} {row['seed']}: {100*row['M1']['p_opt_raw']:.2f}%", flush=True)
    tab = []
    for r in R_CAND:
        for f in E.LAM_FACTORS:
            q = [x for x in rows if x["r"] == r and x["lam"] == E.lam_name(f)]
            tab.append(dict(r=r, lam=E.lam_name(f), lam_f=f, mean_raw=float(np.mean([x["M1"]["p_opt_raw"] for x in q])),
                            mean_valid=float(np.mean([x["M1"]["valid"] for x in q])), mean_ideal=float(np.mean([x["ideal"]["p_opt_raw"] for x in q])),
                            cz=float(np.mean([x["cz"] for x in q])), dur_us=float(np.mean([x["dur_us"] for x in q])), n=len(q)))
    best = sorted(tab, key=lambda x: (-round(x["mean_raw"], 6), x["cz"], x["r"]))[0]
    # a c8_r3 referencia ugyanígy (csak tájékoztatásul, a választásban nem szerepel)
    ref = []
    for sd in sel:
        idict = [i for i in E.instances("selection") if i["seed"] == sd][0]
        t, full, czs, bs = compile_render(idict, "c8", 3, None, name=f"sel_c8_i{sd}")
        m, pv, mi, dur = sim_full(full, "bin8", idict["exact"]["opt_assignments"][0])
        ref.append(dict(seed=sd, cz=min(czs), M1=m, ideal=mi))
    out = dict(rule="max átlagos M1 nyers P(opt) a 10 kiválasztó példányon; egyezésnél kevesebb CZ, majd kisebb r",
               terv_8q3_sha256=sha(os.path.join(PKG3, "terv_8q3.md")), calibration="11. futás (dc68dbqnj2vs73dmemlg)", rows=rows, table=tab,
               winner=best, c8_r3_reference=dict(mean_raw=float(np.mean([x["M1"]["p_opt_raw"] for x in ref])),
                                                 mean_valid=float(np.mean([x["M1"]["valid"] for x in ref])), rows=ref),
               time_s=time.time() - t0)
    E.save_json(os.path.join(PKG3, "selection_8q3.json"), out)
    for x in sorted(tab, key=lambda x: -x["mean_raw"])[:12]:
        print(f"r={x['r']} {x['lam']:9s} M1 nyers {100*x['mean_raw']:.2f}% érvényes {100*x['mean_valid']:.1f}% ideális {100*x['mean_ideal']:.2f}% CZ {x['cz']:.0f} {x['dur_us']:.1f} us")
    print("NYERTES:", best, "| c8_r3 ugyanígy:", round(100 * out["c8_r3_reference"]["mean_raw"], 2))
    return out


# ----------------------------------------------------------------------------------------------
# Példányok
# ----------------------------------------------------------------------------------------------
def run_instances():
    used = used_hw_ids()
    ids12 = sorted({int(x.split("_")[1]) for v in used.values() for x in v if x.startswith("12q_")})
    p2 = E.load_json(os.path.join(PKG2, "instances_8q2.json"))
    used8q2 = set(E.load_json(os.path.join(PKG2, "circuits_manifest_8q2.json"))["instances"])
    reserve = [x for x in p2["pool"] if x["seed"] not in used8q2]
    pool = []
    for x in reserve:
        d = dict(x)
        d["source"] = "8q2-tartalék"
        pool.append(d)
    log = dict(from_8q2_reserve=len(reserve), tried=0, rej_greedy_optimal=0, rej_p_rand=0, rej_opt_refuses=0, rej_n_opt=0, kept=0)
    seed = p2["filter_log"]["seed_last"] + 1
    log["seed_first"] = seed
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
                d["source"] = "új szkennelés"
                pool.append(d)
                log["kept"] += 1
        seed += 1
    log["seed_last"] = seed - 1
    for k, x in enumerate(pool):
        x["pool_index"] = k
        assert x["seed"] not in ids12 and x["seed"] not in used8q2 and x["seed"] >= 1065
    data = dict(rule=("az instances_8q2.json 14 fel nem használt jogosult magja, majd 1278-tól ID-sorrendben a 8q2 szűrőjével "
                      "(v3-szűrő + egyedi, nem elutasító optimum), amíg N = 86"),
                excluded_hardware=used, excluded_12q_ids=ids12, excluded_selection=[i["seed"] for i in E.instances("selection")],
                filter_log=log, pool=pool)
    E.save_json(os.path.join(PKG3, "instances_8q3.json"), data)
    print(log)
    print([x["seed"] for x in pool])


def chosen_instances():
    return E.load_json(os.path.join(PKG3, "instances_8q3.json"))["pool"][:N_INST]


def winner():
    w = E.load_json(os.path.join(PKG3, "selection_8q3.json"))["winner"]
    return w["r"], w["lam_f"], f"b8_r{w['r']}_{w['lam']}".replace("+", "p")


# ----------------------------------------------------------------------------------------------
# Áramkörök és manifest
# ----------------------------------------------------------------------------------------------
def _build_one(args):
    sd, fam = args
    from qiskit import qpy
    idict = [x for x in chosen_instances() if x["seed"] == sd][0]
    r, lam_f, bname = winner()
    name = f"c8_r3__i{sd}" if fam == "c8" else f"{bname}__i{sd}"
    t, full, czs, bs = compile_render(idict, fam, 3 if fam == "c8" else r, None if fam == "c8" else lam_f, name=name)
    with open(os.path.join(ISAD, name + "_t12.qpy"), "wb") as f:
        qpy.dump(t, f)
    with open(os.path.join(QPYD, name + ".qpy"), "wb") as f:
        qpy.dump(full, f)
    tgt = V3.H.get_fake().target
    oc = full.count_ops()
    return dict(name=name, fam=fam, instance=sd, cz_all_seeds=czs, best_tseed=bs, n_cz=int(oc.get("cz", 0)),
                n_1q_pulses=int(oc.get("sx", 0) + oc.get("x", 0)), n_clbits=full.num_clbits,
                duration_us=float(full.estimate_duration(tgt, unit="dt") * tgt.dt * 1e6),
                n_delay_not16=int(sum(1 for ci in full.data if ci.operation.name == "delay" and ci.operation.duration % 16)))


def run_build(workers=5):
    from concurrent.futures import ProcessPoolExecutor
    from qiskit import qpy
    import pkg8q2 as P2
    os.makedirs(QPYD, exist_ok=True)
    os.makedirs(ISAD, exist_ok=True)
    r, lam_f, bname = winner()
    inst = chosen_instances()
    jobs = [(x["seed"], fam) for x in inst for fam in ("c8", "b8")]
    t0 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for rr in ex.map(_build_one, jobs):
            res[rr["name"]] = rr
            print(f"[{time.time()-t0:6.0f}s] {rr['name']} CZ {rr['n_cz']} {rr['duration_us']:.2f} us", flush=True)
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
                  source="kodolas_8q/csomag/qpy/c8_r3__i1013.qpy bájtra azonosan (10. futás 10,12%, 11. futás 10,25%)")
    circuits = [anchor]
    for x in inst:
        opt = x["exact"]["opt_assignments"][0]
        for fam in ("c8", "b8"):
            nm = f"c8_r3__i{x['seed']}" if fam == "c8" else f"{bname}__i{x['seed']}"
            rr = res[nm]
            with open(os.path.join(QPYD, nm + ".qpy"), "rb") as f:
                full = qpy.load(f)[0]
            circuits.append(dict(name=nm, arm="c8_r3" if fam == "c8" else bname, fam=fam, r=3 if fam == "c8" else r,
                                 lam=None if fam == "c8" else E.lam_name(lam_f), instance=x["seed"], decoder="bin8",
                                 opt_assignment=[int(v) for v in opt], opt_clbit_index=int(E.code_index("bin", opt)),
                                 qpy_file="qpy/" + nm + ".qpy", qpy_sha256=sha(os.path.join(QPYD, nm + ".qpy")), n_cz=rr["n_cz"],
                                 cz_all_seeds=rr["cz_all_seeds"], n_1q_pulses=rr["n_1q_pulses"], n_clbits=rr["n_clbits"],
                                 measured_physical_qubits=P2.measured_phys(full), duration_us=rr["duration_us"], n_delay_not16=rr["n_delay_not16"],
                                 layout=E.load_json(os.path.join(HERE, "hwcost8.json"))["layouts"][fam]["physical"],
                                 source="csomag3/isa (level 3, 10 mag, a karhoz tartozó hwcost8.json-elrendezés) + ALAP 16 dt (pkg8.render8, 11. futás kapuidői)"))
    dur = {c["name"]: c["duration_us"] * 1e-6 for c in circuits}

    def plan(n):
        pubs = [dict(circuit="spam12_zeros", role="spam", shots=SPAM_SHOTS), dict(circuit="spam12_ones", role="spam", shots=SPAM_SHOTS),
                dict(circuit="anchor_c8_r3__i1013", role="anchor", shots=ANCHOR_SHOTS)]
        for k, x in enumerate(inst):
            order = ("c8", "b8") if k % 2 == 0 else ("b8", "c8")
            for fam in order:
                pubs.append(dict(circuit=f"c8_r3__i{x['seed']}" if fam == "c8" else f"{bname}__i{x['seed']}", role="arm", shots=n))
        m = sum(p["shots"] * (dur.get(p["circuit"], 3.0e-6) + REP_DELAY_S) for p in pubs)
        return pubs, m, max(1.047 * m + 3.95, 1.29 * m)
    n = 2000
    pubs, m, b = plan(n)
    while b > BUDGET_S:
        n -= 16
        pubs, m, b = plan(n)
    man = dict(backend="ibm_kingston", experiment="kodolas_8q3", tag=TAG, instances=[x["seed"] for x in inst], n_instances=len(inst),
               shots_per_arm_instance=n, b8_arm=bname, b8=dict(r=r, lam=E.lam_name(lam_f), lam_f=lam_f),
               arms=[dict(arm="c8_r3", fam="c8", r=3, shots=n, role="D1 (KM)"), dict(arm=bname, fam="b8", r=r, lam=E.lam_name(lam_f), shots=n, role="D1 (büntetőtagos)"),
                     dict(arm="anchor_c8_1013", fam="c8", r=3, shots=ANCHOR_SHOTS, role="horgony (leíró)")],
               circuits=circuits, spam=spam, pubs=pubs, total_shots=int(sum(p["shots"] for p in pubs)), model_time_s=m, billed_estimate_s=b,
               ring12=E.load_json(os.path.join(E.ROOT, "results_v3", "hw_layout.json"))["ring"],
               runtime_options=dict(twirling_enable_gates=False, twirling_enable_measure=False, dynamical_decoupling_enable=False),
               decoders={"bin8": "4 x 2 bit (2k = ch0, 2k+1 = ch1), 00 = elutasítás, 11 tiltott (mindkét karon)"},
               clbit_convention="a counts kulcs jobbról j. karaktere = j. klasszikus bit = j. logikai qubit",
               terv_8q3_sha256=sha(os.path.join(PKG3, "terv_8q3.md")))
    E.save_json(os.path.join(PKG3, "circuits_manifest_8q3.json"), man)
    for fam in ("c8", "b8"):
        cc = [c for c in circuits if c.get("fam") == fam and c["arm"] != "anchor_c8_1013"]
        print(fam, "CZ", min(c["n_cz"] for c in cc), max(c["n_cz"] for c in cc), "µs", round(min(c["duration_us"] for c in cc), 2),
              round(max(c["duration_us"] for c in cc), 2), "nem-16 delay", sum(c["n_delay_not16"] for c in cc))
    print(f"lövés/kar/példány {n}, {len(pubs)} pub, {man['total_shots']} lövés, modellidő {m:.2f} s, becsült elszámolt {b:.2f} s")
    return man


# ----------------------------------------------------------------------------------------------
# Kiegészítés (a kiválasztás után, a jóslat ELŐTT)
# ----------------------------------------------------------------------------------------------
def render_kieg():
    if os.path.exists(os.path.join(PKG3, "pred_raw_8q3.json")):
        raise SystemExit("a jóslat már létezik; a kiegészítés a jóslat előtt készül")
    sel = E.load_json(os.path.join(PKG3, "selection_8q3.json"))
    ins = E.load_json(os.path.join(PKG3, "instances_8q3.json"))
    man = E.load_json(os.path.join(PKG3, "circuits_manifest_8q3.json"))
    wnr = sel["winner"]
    L = []
    w = L.append
    w("# 8q3: a terv kiegészítése — a b8 kiválasztásának eredménye, a példányok, a lövésszám és a költség\n")
    w(f"Ez a fájl a `terv_8q3.md` (SHA-256 `{sha(os.path.join(PKG3, 'terv_8q3.md'))}`) kiegészítése: a kiválasztás UTÁN, a jóslat (az új példányokra "
      "szóló M1-szimuláció) és minden 8q3-hardveradat ELŐTT készült. A döntési szabályokat nem változtatja.\n")
    w("## A b8 kiválasztása (M1, 11. futás kalibrációja, 10 kiválasztó példány)\n")
    w(f"**Nyertes: r = {wnr['r']}, λ = {wnr['lam']}** — M1 nyers P(opt) {pc(wnr['mean_raw'], 2)}%, érvényes {pc(wnr['mean_valid'])}%, ideális "
      f"{pc(wnr['mean_ideal'], 2)}%, {wnr['cz']:.0f} CZ, {pc(wnr['dur_us'] / 100)} µs. Tájékoztatásul a c8_r3 ugyanígy: "
      f"{pc(sel['c8_r3_reference']['mean_raw'], 2)}% (a választásban nem szerepelt).\n")
    w("| r | λ | M1 nyers P(opt) | M1 érvényes | ideális P(opt) | CZ | µs |")
    w("|---|---|---|---|---|---|---|")
    for x in sorted(sel["table"], key=lambda x: (x["r"], E.LAM_FACTORS.index(x["lam_f"]) if x["lam_f"] in E.LAM_FACTORS else 0)):
        mark = " **(nyertes)**" if (x["r"], x["lam"]) == (wnr["r"], wnr["lam"]) else ""
        w(f"| {x['r']} | {x['lam']}{mark} | {pc(x['mean_raw'], 2)}% | {pc(x['mean_valid'])}% | {pc(x['mean_ideal'], 2)}% | {x['cz']:.0f} | {pc(x['dur_us'] / 100)} |")
    w("")
    w("## Példányok\n")
    fl = ins["filter_log"]
    w(f"- A 8q2 tartalékából {fl['from_8q2_reserve']}, majd {fl['seed_first']}–{fl['seed_last']} között {fl['kept']} új "
      f"({fl['tried']} mag; elutasítva: mohó optimális {fl['rej_greedy_optimal']}, véletlen P(opt) > 0,02 {fl['rej_p_rand']}, "
      f"elutasító optimum {fl['rej_opt_refuses']}, nem egyedi {fl['rej_n_opt']}).")
    w(f"- **A {N_INST} példány:** " + ", ".join(str(x["seed"]) for x in ins["pool"][:N_INST]) + ".")
    w("- **Kizárva (hardveren már futott):**")
    for tag, ids in ins["excluded_hardware"].items():
        w(f"  - {tag}: " + ", ".join(ids))
    w(f"  - és a 10 kiválasztó példány ({', '.join(map(str, ins['excluded_selection']))}).\n")
    w("## Lövésszám és költség (a megépített áramkörökkel)\n")
    cz8 = sorted({c["n_cz"] for c in man["circuits"] if c.get("fam") == "c8" and c["arm"] == "c8_r3"})
    czb = sorted({c["n_cz"] for c in man["circuits"] if c.get("fam") == "b8"})
    w(f"- `c8_r3`: {', '.join(map(str, cz8))} CZ; `{man['b8_arm']}`: {', '.join(map(str, czb))} CZ (a karhoz tartozó elrendezéssel).")
    w(f"- **{man['shots_per_arm_instance']} lövés / kar / példány** (a terv szabálya: a legnagyobb 16-tal osztható szám, amellyel a becsült "
      f"elszámolt idő ≤ 40 s). {len(man['pubs'])} pub, {man['total_shots']} lövés, modellidő {pc(man['model_time_s'] / 100, 2)} s, "
      f"**becsült elszámolt idő {pc(man['billed_estimate_s'] / 100, 2)} s**.")
    w("- Az erőtábla a tervben (N = 86; a σ-feltevések a lövészajjal együtt kb. 700 lövésre szólnak, a mostani lövésszám ehhez közel van).")
    text = "\n".join(L) + "\n"
    with open(os.path.join(PKG3, "terv_8q3_kieg.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    with open(os.path.join(PKG3, "terv_8q3_kieg.sha256"), "w", newline="\n") as f:
        f.write(f"{sha(os.path.join(PKG3, 'terv_8q3_kieg.md'))}  terv_8q3_kieg.md\n")
    print("terv_8q3_kieg.md", sha(os.path.join(PKG3, "terv_8q3_kieg.md")))


# ----------------------------------------------------------------------------------------------
# Jóslat, fagyasztás, önteszt
# ----------------------------------------------------------------------------------------------
def _pred_one(c):
    from qiskit import qpy
    with open(os.path.join(PKG3, c["qpy_file"]), "rb") as f:
        full = qpy.load(f)[0]
    m, pv, mi, dur = sim_full(full, c["decoder"], c["opt_assignment"])
    return c["name"], m, mi, dur, pv.astype(np.float32)


def run_predict(workers=5):
    from concurrent.futures import ProcessPoolExecutor
    for f in ("terv_8q3", "terv_8q3_kieg"):
        assert sha(os.path.join(PKG3, f + ".md")) == open(os.path.join(PKG3, f + ".sha256")).read().split()[0]
    man = E.load_json(os.path.join(PKG3, "circuits_manifest_8q3.json"))
    t0 = time.time()
    out, dists = {}, {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for name, m, mi, dur, pv in ex.map(_pred_one, man["circuits"]):
            out[name] = dict(M1=m, ideal=mi, M1_dur_us=dur)
            dists[name] = pv
            print(f"[{time.time()-t0:6.0f}s] {name} M1 nyers {100*m['p_opt_raw']:.2f}% érvényes {100*m['valid']:.1f}% (ideális {100*mi['p_opt_raw']:.2f}%)", flush=True)
    np.savez_compressed(os.path.join(PKG3, "distributions_8q3.npz"), **dists)
    E.save_json(os.path.join(PKG3, "pred_raw_8q3.json"), dict(per_circuit=out, time_s=time.time() - t0))
    insts = man["instances"]
    c8 = np.array([out[f"c8_r3__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    b8 = np.array([out[f"{man['b8_arm']}__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    print(f"c8 M1 {100*c8.mean():.2f}% (sd {100*c8.std(ddof=1):.2f}); b8 {100*b8.mean():.2f}% (sd {100*b8.std(ddof=1):.2f}); "
          f"Δ {100*(c8-b8).mean():.2f} (sd {100*(c8-b8).std(ddof=1):.2f}), Δ>0: {(c8 > b8).sum()}/{len(c8)}")


READING = {
    "a KM jobb|ekvivalens ±1,0 ponton belül": "a KM jobb, de kevesebb mint 1 ponttal: gyakorlatilag kicsi különbség",
    "a KM jobb|az ekvivalencia nem mutatható ki": "a KM jobb, és a különbség 1 pontnál nagyobb is lehet: a fő állítás a bináris kódban is áll",
    "nincs kimutatható különbség|ekvivalens ±1,0 ponton belül": "a két keverő ±1 ponton belül egyforma: a KM-előny a bináris kódban nem jelenik meg",
    "nincs kimutatható különbség|az ekvivalencia nem mutatható ki": "eldöntetlen",
    "a büntetőtagos jobb|ekvivalens ±1,0 ponton belül": "a büntetőtagos jobb, de kevesebb mint 1 ponttal",
    "a büntetőtagos jobb|az ekvivalencia nem mutatható ki": "a büntetőtagos jobb, a különbség 1 pontnál nagyobb is lehet",
}


def run_freeze():
    pj = os.path.join(PKG3, "predictions_8q3.json")
    if os.path.exists(pj):
        raise SystemExit("a predictions_8q3.json már rögzítve van")
    man = E.load_json(os.path.join(PKG3, "circuits_manifest_8q3.json"))
    raw = E.load_json(os.path.join(PKG3, "pred_raw_8q3.json"))["per_circuit"]
    insts = man["instances"]
    bname = man["b8_arm"]
    summ = {}
    for arm in ("c8_r3", bname):
        v = np.array([raw[f"{arm}__i{s}"]["M1"]["p_opt_raw"] for s in insts])
        summ[arm] = dict(mean_raw=float(v.mean()), sd_raw=float(v.std(ddof=1)), n_above=int((v > 0.0625).sum()),
                         mean_valid=float(np.mean([raw[f"{arm}__i{s}"]["M1"]["valid"] for s in insts])),
                         mean_post=float(np.mean([raw[f"{arm}__i{s}"]["M1"]["p_opt_post"] for s in insts])),
                         mean_ideal=float(np.mean([raw[f"{arm}__i{s}"]["ideal"]["p_opt_raw"] for s in insts])))
    d = np.array([raw[f"c8_r3__i{s}"]["M1"]["p_opt_raw"] - raw[f"{bname}__i{s}"]["M1"]["p_opt_raw"] for s in insts])
    summ["delta"] = dict(mean=float(d.mean()), sd=float(d.std(ddof=1)), n_pos=int((d > 0).sum()))
    files = ["terv_8q3.md", "terv_8q3_kieg.md", "circuits_manifest_8q3.json", "eval8q3.py", "run_ibm_8q3.py", "distributions_8q3.npz"] + \
        [c["qpy_file"] for c in man["circuits"]] + [s["qpy_file"] for s in man["spam"]]
    mf = {}
    for rel in ("pkg8q3.py", "pkg8q2.py", "pkg8.py", "noisy8.py", "enc8.py", "hwcost8.py", "hwcost8.json", "ramps8_selection.json"):
        mf["kodolas_8q/" + rel] = sha(os.path.join(HERE, rel))
    for rel in ("selection_8q3.json", "instances_8q3.json", "power_8q3.json", "pred_raw_8q3.json"):
        mf["kodolas_8q/csomag3/" + rel] = sha(os.path.join(PKG3, rel))
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        mf[rel] = sha(os.path.join(E.ROOT, rel))
    mf["kodolas_8q/csomag2/runs/fetch_dc68dbqnj2vs73dmemlg/job_meta.json"] = sha(os.path.join(FETCH11, "job_meta.json"))
    mf["kodolas_8q/csomag2/runs/fetch_dc68dbqnj2vs73dmemlg/counts_8q2.json"] = sha(os.path.join(FETCH11, "counts_8q2.json"))
    pred = dict(title="8q3: KM kontra büntetőtagos ugyanabban a 8 qubites bináris kódban; előre rögzített jóslat",
                status="a hardveres adat ELŐTT rögzítve; a beküldésről a szülő session dönt",
                terv=dict(terv_8q3_md=sha(os.path.join(PKG3, "terv_8q3.md")), terv_8q3_kieg_md=sha(os.path.join(PKG3, "terv_8q3_kieg.md"))),
                instances=insts, n_instances=len(insts), shots_per_arm_instance=man["shots_per_arm_instance"], b8=man["b8"], b8_arm=bname,
                budget=dict(model_time_s=man["model_time_s"], billed_estimate_s=man["billed_estimate_s"], budget_s=BUDGET_S,
                            n_pubs=len(man["pubs"]), total_shots=man["total_shots"]),
                decision_rules=dict(N=len(insts), t975_df85=1.9883, t95_df85=1.6630,
                                    D1a=dict(text="Δ = c8_r3 − b8 nyers P(opt), példányonként párosítva; kétoldali 95%-os t-intervallum (df = N − 1)",
                                             nem_kimutathato=NEM_D1A),
                                    D1b=dict(text="TOST: a 90%-os t-intervallum a ±δ sávon belül", delta=DELTA_EQ, nem_kimutathato=NEM_D1B),
                                    reading=READING, no_repeat=NO_REPEAT,
                                    completeness="mind a N példány mindkét karja, a manifest szerinti pontos lövésszámmal; részleges job = nincs adat"),
                model=dict(name="M1 (fit_M1.json), központi", calibration="11. kingstoni futás (dc68dbqnj2vs73dmemlg) calibration_at_job_time + SPAM"),
                selection=E.load_json(os.path.join(PKG3, "selection_8q3.json"))["winner"], summary=summ, per_circuit=raw,
                power=E.load_json(os.path.join(PKG3, "power_8q3.json")),
                hashes={f: sha(os.path.join(PKG3, f)) for f in files}, model_files=mf)
    E.save_json(pj, pred)
    h = sha(pj)
    with open(os.path.join(PKG3, "predictions_8q3.sha256"), "w", newline="\n") as f:
        f.write(f"{h}  predictions_8q3.json\n")
    with open(os.path.join(PKG3, "hashes_8q3.sha256"), "w", newline="\n") as f:
        for rel in ["predictions_8q3.json"] + files + ["terv_8q3.sha256", "terv_8q3_kieg.sha256"]:
            f.write(f"{sha(os.path.join(PKG3, rel))}  {rel}\n")
    print("predictions_8q3.json", h)
    for rel in ("terv_8q3.md", "terv_8q3_kieg.md", "circuits_manifest_8q3.json", "eval8q3.py", "run_ibm_8q3.py"):
        print(rel, sha(os.path.join(PKG3, rel)))


def _synth(man, p_c8, p_b8, problems=()):
    by = {c["name"]: c for c in man["circuits"]}
    pubs = []
    for p in man["pubs"]:
        n = p["shots"]
        if p["circuit"].startswith("spam"):
            pubs.append(dict(circuit=p["circuit"], shots=n, counts={"0" * 12: n}))
            continue
        c = by[p["circuit"]]
        q = p_c8[c["instance"]] if c["arm"] == "c8_r3" else (p_b8[c["instance"]] if c["arm"] == man["b8_arm"] else 0.1)
        k = int(round(n * q))
        opt = c["opt_clbit_index"]
        pubs.append(dict(circuit=p["circuit"], shots=n, counts={format(opt, "08b"): k, format(0, "08b"): n - k}))
    return dict(pubs=pubs, problems=list(problems))


def run_selftest():
    import copy
    from qiskit import qpy
    from qiskit_aer import AerSimulator
    sys.path.insert(0, PKG3)
    import eval8q3 as EV
    man = E.load_json(os.path.join(PKG3, "circuits_manifest_8q3.json"))
    pred = E.load_json(os.path.join(PKG3, "predictions_8q3.json"))
    insts = man["instances"]
    bname = man["b8_arm"]
    rep = {}
    EV.check_hashes(os.path.join(PKG3, "circuits_manifest_8q3.json"), os.path.join(PKG3, "predictions_8q3.json"))
    from scipy.stats import t as tdist
    rep["t"] = [float(tdist.ppf(0.975, 85)), float(tdist.ppf(0.95, 85))]
    assert abs(rep["t"][0] - 1.9883) < 5e-4 and abs(rep["t"][1] - 1.6630) < 5e-4
    # 1) zajmentes Aer-minták a qpy-kből, a manifest lövésszámával
    sim = AerSimulator(method="statevector")
    pubs = []
    files = {c["name"]: c["qpy_file"] for c in man["circuits"] + man["spam"]}
    for p in man["pubs"]:
        with open(os.path.join(PKG3, files[p["circuit"]]), "rb") as f:
            qc = qpy.load(f)[0]
        pubs.append(dict(circuit=p["circuit"], shots=p["shots"],
                         counts=sim.run(qc, shots=p["shots"], seed_simulator=zlib.crc32(p["circuit"].encode())).result().get_counts()))
    r = EV.evaluate(dict(pubs=pubs, problems=[]), man, pred)
    pi = pred["per_circuit"]
    ic8 = float(np.mean([pi[f"c8_r3__i{s}"]["ideal"]["p_opt_raw"] for s in insts]))
    ib8 = float(np.mean([pi[f"{bname}__i{s}"]["ideal"]["p_opt_raw"] for s in insts]))
    vb8 = float(np.mean([pi[f"{bname}__i{s}"]["ideal"]["valid"] for s in insts]))
    n = man["shots_per_arm_instance"]
    z8 = (r["descriptive"]["c8_r3"]["mean_raw"] - ic8) / math.sqrt(ic8 * (1 - ic8) / n / len(insts))
    zb = (r["descriptive"][bname]["mean_raw"] - ib8) / math.sqrt(ib8 * (1 - ib8) / n / len(insts))
    zv = (r["descriptive"][bname]["mean_valid"] - vb8) / math.sqrt(vb8 * (1 - vb8) / n / len(insts))
    rep["ideal"] = dict(c8=r["descriptive"]["c8_r3"]["mean_raw"], c8_ideal=ic8, z_c8=z8, b8=r["descriptive"][bname]["mean_raw"], b8_ideal=ib8, z_b8=zb,
                        valid_c8=r["descriptive"]["c8_r3"]["mean_valid"], valid_b8=r["descriptive"][bname]["mean_valid"], valid_b8_ideal=vb8, z_vb8=zv,
                        D1a=r["D1a"]["verdict"], D1b=r["D1b"]["verdict"])
    assert abs(z8) < 4 and abs(zb) < 4 and abs(zv) < 4 and rep["ideal"]["valid_c8"] == 1.0
    # 2) M1-ből mintavételezett counts
    dz = np.load(os.path.join(PKG3, "distributions_8q3.npz"))
    rng = np.random.default_rng(2027)
    by = {c["name"]: c for c in man["circuits"]}
    pubs = []
    for p in man["pubs"]:
        if p["circuit"].startswith("spam"):
            pubs.append(dict(circuit=p["circuit"], shots=p["shots"], counts={"0" * 12: p["shots"]}))
            continue
        pv = dz[p["circuit"]].astype(float)
        pv /= pv.sum()
        dr = rng.multinomial(p["shots"], pv)
        nb = by[p["circuit"]]["n_clbits"]
        pubs.append(dict(circuit=p["circuit"], shots=p["shots"], counts={format(i, f"0{nb}b"): int(k) for i, k in enumerate(dr) if k}))
    r = EV.evaluate(dict(pubs=pubs, problems=[]), man, pred)
    rep["m1_sampled"] = dict(delta=r["D1a"]["mean"], delta_pred=pred["summary"]["delta"]["mean"], D1a=r["D1a"]["verdict"], D1b=r["D1b"]["verdict"],
                             reading=r["reading"], hw_over_m1=[r["descriptive"]["c8_r3"]["hw_over_m1"], r["descriptive"][bname]["hw_over_m1"]])
    assert abs(rep["m1_sampled"]["delta"] - rep["m1_sampled"]["delta_pred"]) < 0.004
    # 3) minden döntési kombináció szintetikus countsokkal
    alt = {s: (1 if k % 2 else -1) for k, s in enumerate(insts)}
    cases = {
        "KM jobb + ekvivalens": ({s: 0.075 + 0.005 * alt[s] for s in insts}, {s: 0.070 for s in insts}, ("a KM jobb", "ekvivalens ±1,0 ponton belül")),
        "KM jobb + nem ekv.": ({s: 0.090 + 0.005 * alt[s] for s in insts}, {s: 0.060 for s in insts}, ("a KM jobb", "az ekvivalencia nem mutatható ki")),
        "nincs kül. + ekvivalens": ({s: 0.070 + 0.005 * alt[s] for s in insts}, {s: 0.070 for s in insts}, ("nincs kimutatható különbség", "ekvivalens ±1,0 ponton belül")),
        "nincs kül. + nem ekv.": ({s: 0.070 + 0.060 * alt[s] for s in insts}, {s: 0.070 for s in insts}, ("nincs kimutatható különbség", "az ekvivalencia nem mutatható ki")),
        "büntető jobb + ekvivalens": ({s: 0.065 + 0.005 * alt[s] for s in insts}, {s: 0.070 for s in insts}, ("a büntetőtagos jobb", "ekvivalens ±1,0 ponton belül")),
        "büntető jobb + nem ekv.": ({s: 0.050 + 0.005 * alt[s] for s in insts}, {s: 0.080 for s in insts}, ("a büntetőtagos jobb", "az ekvivalencia nem mutatható ki")),
    }
    rep["branches"] = {}
    for name, (p8, pb, want) in cases.items():
        r = EV.evaluate(_synth(man, p8, pb), man, pred)
        got = (r["D1a"]["verdict"], r["D1b"]["verdict"])
        rep["branches"][name] = dict(got=got, reading=r["reading"], d1a=[r["D1a"]["mean"], r["D1a"]["lo95"], r["D1a"]["hi95"]],
                                     d1b=[r["D1b"]["lo90"], r["D1b"]["hi90"]], szoveg_a=r["D1a"].get("szoveg"), szoveg_b=r["D1b"].get("szoveg"))
        assert got == want, (name, got)
        if want[0].startswith("nincs"):
            assert r["D1a"]["szoveg"] and "X pont" not in r["D1a"]["szoveg"] and "[lo; hi]" not in r["D1a"]["szoveg"]
        if want[1].startswith("az ekv"):
            assert r["D1b"]["szoveg"] and "[lo; hi]" not in r["D1b"]["szoveg"]
    # 4) leállások
    base = _synth(man, {s: 0.07 for s in insts}, {s: 0.06 for s in insts})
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
    miss = copy.deepcopy(base); miss["pubs"] = [p for p in miss["pubs"] if p["circuit"] != f"{bname}__i{insts[3]}"]
    expect_stop("hiányzó pub", lambda: EV.evaluate(miss, man, pred))
    bad = copy.deepcopy(base); k0 = next(iter(bad["pubs"][9]["counts"])); bad["pubs"][9]["counts"][k0] += 1
    expect_stop("lövésszám-eltérés", lambda: EV.evaluate(bad, man, pred))
    man2 = copy.deepcopy(man); man2["instances"] = man2["instances"][:-1]; man2["n_instances"] -= 1
    expect_stop("N eltér", lambda: EV.evaluate(base, man2, pred))
    tmpd = os.path.join(PKG3, "_selftest_tmp")
    os.makedirs(tmpd, exist_ok=True)
    shutil.copyfile(os.path.join(PKG3, "predictions_8q3.json"), os.path.join(tmpd, "predictions_8q3.json"))
    with open(os.path.join(tmpd, "predictions_8q3.sha256"), "w") as f:
        f.write("0" * 64 + "  predictions_8q3.json\n")
    expect_stop("rossz predictions-hash", lambda: EV.check_hashes(os.path.join(PKG3, "circuits_manifest_8q3.json"), os.path.join(tmpd, "predictions_8q3.json")))
    shutil.rmtree(tmpd)
    rep["stops"] = stops
    E.save_json(os.path.join(PKG3, "selftest_8q3.json"), rep)
    print(json.dumps({k: v for k, v in rep.items() if k != "branches"}, ensure_ascii=False, indent=1, default=str))
    for k, v in rep["branches"].items():
        print(k, "->", v["got"], "|", v["reading"])
    print("SELFTEST 8q3 OK")


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--instances" in a:
        run_instances()
    if "--build" in a:
        run_build()
    if "--kieg" in a:
        render_kieg()
    if "--predict" in a:
        run_predict()
    if "--freeze" in a:
        run_freeze()
    if "--selftest" in a:
        run_selftest()
    if "--select" in a:
        if os.path.exists(os.path.join(PKG3, "selection_8q3.json")) and "--force-select" not in a:
            raise SystemExit("a kiválasztás már lefutott")
        run_select()
    if "--terv" in a:
        if os.path.exists(os.path.join(PKG3, "terv_8q3.sha256")) and "--force-terv" not in a:
            raise SystemExit("a terv már hash-elve van")
        render_terv()
