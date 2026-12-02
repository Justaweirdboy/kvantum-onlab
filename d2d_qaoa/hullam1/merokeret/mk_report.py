"""5. lepes: osszeallitja a merokeret.md-t es a merokeret.json-t az adatok/*.json-bol. Nem szamol ujra hardveres adatot."""
import sys
sys.dont_write_bytecode = True
import json
import math
import os
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mk_common as C  # noqa: E402

AD = os.path.join(C.HERE, "adatok")
def _unclean(o):
    """A szigoru JSON "inf" / "-inf" szovegeit vissza float-ta (a szkript ujrafuttathato legyen)."""
    if isinstance(o, dict):
        return {k: _unclean(v) for k, v in o.items()}
    if isinstance(o, list):
        return [_unclean(v) for v in o]
    if o == "inf":
        return float("inf")
    if o == "-inf":
        return float("-inf")
    return o


L = lambda n: _unclean(json.load(open(os.path.join(AD, n))))  # noqa: E731
hw, base, curve, cvar = L("hw_cells.json"), L("baselines.json"), L("curve.json"), L("cvar.json")


def f(x, d=2):
    if isinstance(x, float):
        x = x + 0.0
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "–"
    if isinstance(x, float) and math.isinf(x):
        return "∞"
    return f"{x:.{d}f}".replace(".", ",")


def pc(x, d=2):
    return "–" if x is None else f(100 * x, d)


def pci(x, ci, d=2):
    return f"{pc(x, d)} [{pc(ci[0], d)}–{pc(ci[1], d)}]"


def tts(x, d=0):
    if x is None:
        return "–"
    if math.isinf(x):
        return "∞"
    if x >= 1000:
        return f"{x:,.0f}".replace(",", " ")
    return f(x, d)


def tts_ci(x, ci):
    lo, hi = ci
    return f"{tts(x)} [{tts(lo)}–{tts(hi)}]"


def secs(x):
    if x is None:
        return "–"
    if math.isinf(x):
        return "∞"
    if x < 1:
        return f"{x*1000:.1f} ms".replace(".", ",")
    return f"{x:.2f} s".replace(".", ",")


rows = hw["rows"]
groups = hw["groups"]
qpu = hw["qpu"]
out = []
W = out.append

# ------------------------------------------------------------------ 0. fejlec, definiciok
W("# Közös mérőszámkeret és alapvonal-létra a D2D-QAOA eredményekre\n")
W("Keletkezett: 2026-11-25. Gépidő nem kellett hozzá: minden szám a már lefutott hét kingstoni futás nyers `counts`-ából és klasszikus számításból jön. "
  "A szkriptek a `hullam1/merokeret/` mappában vannak (`mk_*.py`), a közbenső adatok az `adatok/` alatt, a teljes számszerű kimenet a `merokeret.json`-ban. "
  "Minden véletlen lépés rögzített magú (mag: 20261126).\n")
W("## 1. Definíciók\n")
W("Feladat: D2D-csatornakiosztás, 12 qubit, 4 one-hot regiszter, 81 érvényes kiosztás; a 12 qubites példányok optimuma egyedi és nem utasít el (ellenőrizve, 30/30 példányon). "
  "A 15 qubites példányok (J3_q15, 5 db) külön sorokban szerepelnek: ott 243 érvényes állapot van és az optimum nem egyedi (1, 2, 4), egy részükön elutasít.\n")
W("- **P(érvényes)** = érvényes lövések / összes lövés (minden regiszterben pontosan egy 1-es).")
W("- **P(opt | érvényes)** = optimális lövések / érvényes lövések (az utószűrt mérőszám).")
W("- **p_lövés** = optimális lövések / összes lövés. Mivel az optimum érvényes, p_lövés = P(érvényes)·P(opt | érvényes). **Ez a hasznosság mértéke**, mert az elutasított mintát nem kell ingyen kidobni.")
W("- **Wilson**: 95%-os Wilson-intervallum a *lövések összevont számán* (a lövéseket függetlennek véve; ez nem veszi figyelembe a példányok közti szórást, ezért szűk).")
W("- **Klaszteres bootstrap**: 4000 újramintavétel; a klaszter a példány. Ahol több job van (csoportsorok), kétszintű: job, azon belül példány. 95%-os percentilis-intervallum. "
  "5 példányon vagy 2 jobon az intervallum durva.")
W("- **TTS₉₉** = t_lövés · ln(0,01) / ln(1 − p_lövés). p = 0 esetén ∞; ilyenkor a Wilson-felső határból számolt érték alsó korlát. "
  "A TTS a p-ben nemlineáris, ezért a **példányok átlag-p-jéből** számolom, mellette a példányonkénti medián és legrosszabb értéket is megadom.")
W("- **t_lövés** = a futás elszámolt QPU-ideje / a futás összes lövése (minden áramkör, a SPAM-, w_delay- és w_idle-áramkörök is; az összes job). "
  "Ez a **QPU elszámolt ideje** (`qpu_charge_time_seconds`), **nem falióra-idő**. A futásokon belül minden áramkör ugyanazt az átlagos t_lövést kapja; a mélyebb áramkör valójában többe kerül, "
  "ezért a mély konfigurációk TTS-e alulbecsült, a sekélyeké felülbecsült (a jobok saját t_lövése 0,29–0,39 ms (a rövid jobokban a job fix költsége nagyobb arányú) között van).")
W("- **Érvényes TTS** = (t_lövés / P(érvényes)) · ln(0,01) / ln(1 − P(opt | érvényes)), vagyis az érvényes mintákra számolt TTS, visszaváltva lövésre. "
  "Mivel minden optimális minta érvényes, a „legalább egy érvényes optimális minta” valószínűsége lövésenként pontosan p_lövés, így a két TTS elsőrendben megegyezik; "
  "a különbség csak annyi, hogy az érvényes TTS a (1−P(opt|érv.)) hatványát használja. Külön harmadik jelentést nem vezettem be.\n")

W("### Elszámolt QPU-idő és t_lövés futásonként\n")
W("| Futás | Jobok | Áramkörök | Lövések összesen | QPU elszámolt idő | t_lövés | Megjegyzés |")
W("|---|---|---|---|---|---|---|")
for rid in sorted(qpu, key=int):
    q = qpu[rid]
    note = C.RUNS[int(rid)]["note"]
    if rid == "1":
        note += "; az 1. job `job_usage_s` mezője 0 (a letöltés a befejezés előtt történt), a 42 s a megadott összeg (21+21)"
    if rid == "6":
        note += "; forrás: `usage_query.json` (23 s)"
    if rid == "7":
        note += "; a 40 s a result JSON `job_usage_s` mezője (a fetch-naplóban nem szerepel)"
    W(f"| {rid} | {q['n_jobs']} | {q['n_circuits']} | {tts(q['total_shots'])} | {q['qpu_s']} s | {f(q['t_shot_ms'], 3)} ms | {note} |")
W("")

# ------------------------------------------------------------------ 2. fo tabla
def optlabel(r):
    return r["options"]


hwrows = [r for r in rows if r["source"] == "hw"]
hwrows.sort(key=lambda r: (int(r["run"]), r["arm"], r["p"], r["config"], r["r"]))
W("## 2. Egységes összesítő tábla\n")
W("### 2.1 Hardver (ibm_kingston), minden QAOA-áramkör\n")
W("Beállítás: `tw` = twirling be (`tw-` ki), `DD-` = nincs dinamikus szétcsatolás, `DD:XpXm` = DD be. N = példányok száma a cellában (1 áramkör/példány, 2048 lövés; J3_q15: 4096, 15 qubit). "
  "A TTS-oszlopok a QPU elszámolt idejére vonatkoznak. Szimulált oszlop: zajmentes pontos p_lövés ugyanezekre a példányokra.\n")
W("| Fut | Job | Beáll. | Konfig | r | N | P(érv.) % [Wilson] | P(opt\\|érv.) % [Wilson] | p_lövés % [Wilson] | p_lövés % bootstrap | TTS₉₉ lövés [bootstrap] | TTS₉₉ QPU | Érv. TTS lövés | ideális p_lövés % |")
W("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in hwrows:
    p15 = " (15q)" if r["p"] == 5 else ""
    lb = "" if r["n_opt"] > 0 else " (alsó korl.: " + tts(r["tts_shots_lower_bound_if_zero"]) + ")"
    W(f"| {r['run']} | {r['arm']}{p15} | {optlabel(r)} | {r['config']} | {r['r']} | {r['n_inst']} | "
      f"{pci(r['p_valid'], r['wilson_p_valid'])} | {pci(r['p_opt_given_valid'], r['wilson_p_opt_given_valid']) if r['n_valid'] else '–'} | "
      f"{pci(r['p_shot'], r['wilson_p_shot'], 3)} | {pc(r['boot_p_shot'][0], 3)}–{pc(r['boot_p_shot'][1], 3)} | "
      f"{tts_ci(r['tts_shots'], r['tts_shots_ci'])}{lb} | {secs(r.get('tts_qpu_s'))} | {tts(r['tts_valid_shots'])} | {pc(r.get('ideal_p_shot'), 3)} |")
W("")

W("### 2.2 Replikátum-csoportok (kétszintű bootstrap: job, majd példány)\n")
W("Csak valódi ismétlések vannak összevonva (azonos beállítás, azonos konfiguráció). A különböző DD/twirling beállítású karok külön sorok maradtak. A G3 és G4 csoportban a példányhalmazok részben átfednek "
  "(5 régi példány minden futásban, 10 új a 6. futásban, 15 új a 7.-ben), ezért a példányok súlya nem egyenlő.\n")
W("| Csoport | Jobok | Példány | P(érv.) % | P(opt\\|érv.) % | p_lövés % [Wilson] | p_lövés % bootstrap | TTS₉₉ lövés [bootstrap] | TTS₉₉ QPU (súlyozott t_lövés) | példányonkénti TTS medián / legrosszabb |")
W("|---|---|---|---|---|---|---|---|---|---|")
for g in groups:
    W(f"| {g['group']} | {g['n_jobs']} | {g['n_inst']} | {pc(g['p_valid'])} | {pc(g['p_opt_given_valid'])} | {pci(g['p_shot'], g['wilson_p_shot'], 3)} | "
      f"{pc(g['boot_p_shot'][0], 3)}–{pc(g['boot_p_shot'][1], 3)} | {tts_ci(g['tts_shots'], g['tts_shots_ci'])} | {secs(g.get('tts_qpu_s'))} | {tts(g['tts_shots_inst_median'])} / {tts(g['tts_shots_inst_worst'])} |")
W("")

W("### 2.3 Parosított összevetés ugyanazokon a példányokon (KM / büntetőtagos, p_lövés hányados, példány-bootstrap)\n")
W("| Futás | A | B | Példány | p_lövés A % | p_lövés B % | hányados A/B [95% CI] | A jobb (példányok) |")
W("|---|---|---|---|---|---|---|---|")
for p in hw["paired"]:
    W(f"| {p['run']} | {p['a']} | {p['b']} | {p['n']} | {pc(p['mean_a'], 2)} | {pc(p['mean_b'], 2)} | {f(p['ratio'], 2)}× [{f(p['ratio_ci'][0], 2)}–{f(p['ratio_ci'][1], 2)}] | {p['a_wins']}/{p['n']} |")
W("")
W("A 7. futás példája: a 15 új példányon a KM 3,98% [3,46–4,51], a büntetőtagos változatok 0,68–1,26%; lövésenként a KM 3,1–5,8-szor több optimumot ad. "
  "Az utószűrt előny (P(opt | érvényes): 10,9% a 3,2–9,9% ellen) ennél sokkal kisebb, mert a KM érvényes aránya 36%, a büntetőtagos változatoké 10–21%.\n")

# szimulacios sorok
fake = [r for r in rows if r["source"] == "fake"]
fake.sort(key=lambda r: (str(r["run"]), r["arm"], r["p"], r["config"], r["r"]))
W("### 2.4 Szimulációs változatok\n")
W("**(a) Helyi zajos szimuláció (FakeKingston, a hardveres csomagok szimulált megfelelői, ugyanazok az ISA-áramkörök és példányok).** Nincs QPU-idő, ezért a TTS csak lövésben van. "
  "A szimuláció a hardver zaját csak közelíti, a hardvertől való eltérés a modell hibája; a szimuláció itt kedvezőbb a hardvernél (pl. KM r = 3, 1–2. csomag: 5,0–5,1% szimulálva, 2,5–4,0% hardveren), vagyis a zajmodell optimista.A „Futás” a megfelelő hardveres csomag (1–2: a v3 csomag; a 4. futás csomagjához nincs helyi counts).\n")
W("| Csomag | Job | Konfig | r | N | P(érv.) % | P(opt\\|érv.) % | p_lövés % [Wilson] | p_lövés % bootstrap | TTS₉₉ lövés | hardveres p_lövés % (azonos job, azonos példányok) |")
W("|---|---|---|---|---|---|---|---|---|---|---|")
hwlookup = {}
for r in hwrows:
    hwlookup[(str(r["run"]), r["arm"], r["config"], r["r"], r["p"])] = r
for r in fake:
    runmap = {"1-2": ["1", "2"]}.get(str(r["run"]), [str(r["run"])])
    hv = None
    for rm in runmap:
        k = (rm, r["arm"], r["config"], r["r"], r["p"])
        if k in hwlookup and hv is None:
            hv = hwlookup[k]
    W(f"| {r['run']} | {r['arm']} | {r['config']} | {r['r']} | {r['n_inst']} | {pc(r['p_valid'])} | {pc(r['p_opt_given_valid']) if r['n_valid'] else '–'} | "
      f"{pci(r['p_shot'], r['wilson_p_shot'], 3)} | {pc(r['boot_p_shot'][0], 3)}–{pc(r['boot_p_shot'][1], 3)} | {tts(r['tts_shots'])} | {pc(hv['p_shot'], 3) if hv else '–'} |")
W("")

# ideal tabla: egyedi (config, r, p, peldanyhalmaz)
ideal = {}
for r in hwrows:
    if r.get("ideal_p_shot") is None:
        continue
    key = (r["p"], r["config"], r["r"], tuple(r["seeds"]))
    if key in ideal:
        continue
    ideal[key] = r
W("**(b) Ideális (zajmentes, pontos) szimuláció** ugyanazokra a konfigurációkra és példányhalmazokra (a példányhalmaz = az adott hardveres cella példányai; "
  "az intervallum csak a példányok közti szórást fejezi ki, nincs lövészaj). A TTS lövésben.\n")
W("| Konfig | r | Példányok | P(érv.) % | P(opt\\|érv.) % | p_lövés % [bootstrap, példányok] | TTS₉₉ lövés |")
W("|---|---|---|---|---|---|---|")
for (p, cfg, rr, seeds), r in sorted(ideal.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], len(kv[0][3]))):
    W(f"| {cfg}{' (15q)' if p == 5 else ''} | {rr} | {len(seeds)} | {pc(r['ideal_p_valid'])} | {pc(r['ideal_p_opt_given_valid'])} | {pc(r['ideal_p_shot'], 3)} [{pc(r['ideal_boot_p_shot'][0], 3)}–{pc(r['ideal_boot_p_shot'][1], 3)}] | {tts(r['ideal_tts_shots'])} |")
W("")
W("Megjegyzés: a `w_delay_*` és `w_idle_*` áramkörök (W-állapot várakozással) és a SPAM-áramkörök nem oldanak meg példányt, ezért kimaradnak a táblákból; a lövésszámuk viszont benne van a t_lövés nevezőjében.\n")

# ------------------------------------------------------------------ 3. alapvonal-letra
tev = base["t_eval"]
t_eval = tev["t_eval_loop_s"]
W("## 3. Alapvonal-létra ugyanazokon a példányokon\n")
W("### 3.1 Egység és átváltás\n")
W(f"**Választás: két külön oszlop, nincs egyetlen átváltási szorzó.** Az egyik a költségfüggvény-kiértékelések száma (QAOA-nál 1 lövés = 1 minta = 1 kiértékelés, mert a mintát osztályozni kell; "
  f"ez felső becslés, mert csak az érvényes mintát kell pontozni), a másik másodperc: a QPU-nál az elszámolt idő, a klasszikusnál a mért CPU-idő. "
  f"Az ok: nincs elvi árfolyam. Egy kiértékelés CPU-ideje implementációfüggő (itt {f(tev['t_eval_pure_s']*1e6, 2)} µs a projekt Python-os `assign_cost`-jára, "
  f"{f(tev['t_eval_loop_s']*1e6, 2)} µs a keresési ciklus teljes költségével együtt; egy optimalizált, fordított implementáció nagyságrendekkel gyorsabb lehetne, ezt nem mértem), a QPU-lövés ára pedig elszámolási konvenció. "
  f"A számolásban a hurokköltséges {f(t_eval*1e6, 2)} µs/kiértékelés szerepel. Az árfolyam kikövetkeztethető: 1 elszámolt QPU-lövés ({f(np.mean([q['t_shot_ms'] for q in qpu.values()]), 2)} ms átlag) "
  f"≈ {f(np.mean([q['t_shot_ms'] for q in qpu.values()])/1000/t_eval, 0)} Python-kiértékelés CPU-ideje; ez a szám implementációtól függ, nem tulajdonság.\n")
W("A klasszikus TTS₉₉ minden módszerre a p₉₉-kiértékelésszám: ahol a módszer egyetlen próbálkozás (újraindítás) pontos q sikervalószínűséggel és c kiértékeléssel megy, "
  "TTS = c · ln(0,01)/ln(1−q); a SA/tabu/PT esetén a független, újraindított láncok **első találatáig** eltelt kiértékelések 99. percentilise (1000 lánc/példány, kiértékelési keret 6000). "
  "Az 1-opt q-ja pontos (mind a 81, ill. 16 kezdőpontból futtatva), nincs mintavételi hiba.\n")

ids12 = [str(s) for s in base["ids12"]]
ids15 = [str(s) for s in base["ids15"]]
pi = base["per_instance"]
# a 7. futas 15 uj peldanya
km7 = [r for r in rows if r["source"] == "hw" and r["run"] == 7 and "15 új" in r["arm"]][0]
sub15 = [str(s) for s in km7["seeds"]]


def agg(vals):
    v = np.array(vals, float)
    return dict(mean=float(np.mean(v)), median=float(np.median(v)), worst=float(np.max(v)))


ladder = []


def add_closed(name, qs, cs, note="", sec_unit=t_eval):
    per = [C.tts_shots(q) * c for q, c in zip(qs, cs)]
    qm, cm = float(np.mean(qs)), float(np.mean(cs))
    ladder.append(dict(name=name, q_mean=qm, c_mean=cm, tts_pooled=C.tts_shots(qm) * cm, tts_inst=agg(per), unit="eval", note=note,
                       n_inst=len(qs)))


def sel(ids, fn):
    return [fn(pi[f"4:{i}"]) for i in ids]


def build(ids, label):
    L_ = []
    L_.append(dict(name="Pontos optimum (teljes leszámolás)", q_mean=1.0, c_mean=81.0, tts_pooled=81.0, tts_inst=dict(mean=81.0, median=81.0, worst=81.0),
                   note="legrosszabb eset 81 kiértékelés; véletlen sorrendben átlag 41"))
    for nm, fn, note in [("Egyenletes érvényes tipp (1/81)", lambda r: r["q_uniform_valid"], "1 kiértékelés/tipp"),
                         ("Elutasítás nélküli tipp (1/16)", lambda r: r["q_norefuse_guess"], "FELTEVÉS: az optimum nem utasít el; ez a tudás nem áll a QAOA rendelkezésére"),
                         ("Egyenletes tipp a teljes 2^12 téren (1/4096)", lambda r: r["q_uniform_full_space"], "1 kiértékelés/tipp (az érvénytelen tipp ellenőrzése olcsóbb lenne)")]:
        qs = sel(ids, fn)
        per = [C.tts_shots(q) for q in qs]
        L_.append(dict(name=nm, q_mean=float(np.mean(qs)), c_mean=1.0, tts_pooled=C.tts_shots(float(np.mean(qs))), tts_inst=agg(per), note=note))
    gopt = sum(pi[f"4:{i}"]["greedy"]["optimal"] for i in ids)
    gev = float(np.mean([pi[f"4:{i}"]["greedy"]["evals"] for i in ids]))
    L_.append(dict(name="Mohó", q_mean=gopt / len(ids), c_mean=gev, tts_pooled=float("inf") if gopt == 0 else None,
                   tts_inst=dict(mean=float("inf"), median=float("inf"), worst=float("inf")),
                   note=f"{gopt}/{len(ids)} példányon optimális: a példányszűrő eleve kizárta a mohó-optimális példányokat, ezért a TTS végtelen konstrukció szerint"))
    for nm, key in [("1-opt egy újraindítással (egyenletes kezdés a 81-ből)", "ls_uniform_start"), ("1-opt egy újraindítással (elutasítás nélküli kezdés, 16-ból)", "ls_norefuse_start")]:
        qs = sel(ids, lambda r: r[key]["q"]); cs = sel(ids, lambda r: r[key]["evals"])
        per = [C.tts_shots(q) * c for q, c in zip(qs, cs)]
        L_.append(dict(name=nm, q_mean=float(np.mean(qs)), c_mean=float(np.mean(cs)), tts_pooled=C.tts_shots(float(np.mean(qs))) * float(np.mean(cs)),
                       tts_inst=agg(per), note="q és c pontos; TTS = c·ln0,01/ln(1−q)"))
    for kind, nm in [("SA", "Szimulált hűtés (hangolt)"), ("tabu", "Tabu (hangolt)"), ("PT", "Párhuzamos temperálás (hangolt)")]:
        m_ = base["meta"][kind]
        per = [m_[i]["p99_evals"] for i in ids]
        cens = sum(math.isinf(x) for x in per)
        hr = float(np.mean([m_[i]["hit_rate_within_budget"] for i in ids]))
        par = base["tuning"][kind]["best"]
        L_.append(dict(name=nm, q_mean=None, c_mean=None, tts_pooled=None, tts_inst=agg(per), note=f"paraméterek {par}; cenzúrázott példány: {cens}; találati arány a kereten belül {pc(hr, 1)}%"))
    return L_


lad30 = build(ids12, "30")
lad15 = build(sub15, "15")
W("### 3.2 A létra (12 qubit)\n")
W(f"Ez a 30 hardveren mért 12 qubites példány (5 régi + 10 + 15 új); mellette a 7. futás 15 új példánya. A TTS-oszlop a **kiértékelésekben** (QPU-nál lövésekben) mért 99%-os költség; "
  f"a CPU-másodperc = kiértékelés · {f(t_eval*1e6, 2)} µs. „Átlag-q-ból” = a példányok átlag-sikervalószínűségéből; „medián / legrosszabb” = példányonként számolt TTS.\n")
W("| Módszer | átlag q (próbánként) | kiértékelés/próba | TTS₉₉ kiértékelés, átlag-q-ból (30 pld) | TTS₉₉ medián / legrosszabb példány (30) | TTS₉₉ medián (7. futás 15 pld) | CPU-idő (30, medián) | Megjegyzés |")
W("|---|---|---|---|---|---|---|---|")
for a, b in zip(lad30, lad15):
    W(f"| {a['name']} | {pc(a['q_mean'], 2) + '%' if a['q_mean'] is not None else '–'} | {f(a['c_mean'], 1) if a['c_mean'] is not None else '–'} | "
      f"{tts(a['tts_pooled']) if a['tts_pooled'] is not None else '–'} | {tts(a['tts_inst']['median'])} / {tts(a['tts_inst']['worst'])} | {tts(b['tts_inst']['median'])} | "
      f"{secs(a['tts_inst']['median']*t_eval)} | {a['note']} |")
W("")

# QAOA sorok a letraban
g3 = [g for g in groups if g["group"].startswith("G3")][0]
g4 = [g for g in groups if g["group"].startswith("G4")][0]


def rowof(run, arm_sub, cfg, rr):
    c = [r for r in rows if r["source"] == "hw" and str(r["run"]) == str(run) and arm_sub in r["arm"] and r["config"] == cfg and r["r"] == rr and r["p"] == 4]
    return c[0]


r7km = km7
r7pen6 = rowof(7, "J7", "pen_lam0.5gmax", 6)
r7pen3 = rowof(7, "J7", "pen_lam0.5gmax", 3)
r7penl = rowof(7, "J7", "pen_lamgmax+1", 3)
r6km = rowof(6, "J6", "cp_seq", 3)
r6pen = rowof(6, "J6", "pen", 3)
r4r1 = rowof(4, "J4_notwirl12", "cp_seq", 1)
qaoa_rows = [("KM r=3, twirling ki (G3: 5.–7. futás és társai, 30 pld)", g3), ("KM r=3, 7. futás, 15 új példány", r7km), ("KM r=3, 6. futás, 15 pld", r6km),
             ("KM r=1 (4. futás J4_notwirl12, 5 pld)", r4r1),
             ("büntetőtagos r=3 λ=0,5γmax (7. futás, 15 pld)", r7pen3), ("büntetőtagos r=6 λ=0,5γmax (7. futás, 15 pld)", r7pen6),
             ("büntetőtagos r=3 λ=γmax+1 (7. futás, 15 pld)", r7penl), ("büntetőtagos r=3 λ=2γmax (G4: 4. és 6. futás, 15 pld)", g4)]
W("### 3.3 QAOA ugyanabban a mértékegységben\n")
W("| QAOA-változat | p_lövés % [Wilson] | TTS₉₉ lövés = kiértékelés (felső becslés) [bootstrap] | TTS₉₉ QPU elszámolt idő | példányonkénti TTS medián / legrosszabb (lövés) |")
W("|---|---|---|---|---|")
for nm, r in qaoa_rows:
    W(f"| {nm} | {pci(r['p_shot'], r['wilson_p_shot'], 2)} | {tts_ci(r['tts_shots'], r['tts_shots_ci'])} | {secs(r.get('tts_qpu_s'))} | {tts(r['tts_shots_inst_median'])} / {tts(r['tts_shots_inst_worst'])} |")
W("")
W("A legrosszabb példány TTS-ét a példányonkénti p 2048 lövéses becslése zajossá teszi (a p ~1% körül az SE ~20% relatív); a medián stabilabb.\n")
_pb = float(np.mean(list(g3["per_instance_p_shot"].values())))
W(f"Példány-kiegyensúlyozott KM-referencia (a 30 példány egyenlő súllyal, a példányon belül a jobok összevonva): p_lövés = {pc(_pb)}%, TTS₉₉ = {tts(C.tts_shots(_pb))} lövés (≈ {secs(C.tts_shots(_pb) * g3['t_shot_s'])} elszámolt QPU-idő). "
  f"Zajmentes szimulációban a KM r = 3 p_lövése {pc(g3['ideal_p_shot'], 1)}% a G3 példányhalmazon (TTS₉₉ = {tts(g3['ideal_tts_shots'])} lövés) és {pc(km7['ideal_p_shot'], 1)}% a 7. futás 15 példányán (TTS₉₉ = {tts(km7['ideal_tts_shots'])} lövés); "
  "ezek szimulációs értékek, nincs hozzájuk QPU-idő.\n")

# ------------------------------------------------------------------ 4. TTS osszevetes
W("## 4. TTS₉₉-összevetés (a QAOA a KM r=3, twirling ki, 30 példány)\n")
ref = g3
p_bal = float(np.mean(list(g3["per_instance_p_shot"].values())))     # példány-kiegyensúlyozott (30 pld, egyenlő súly)
tts_bal = C.tts_shots(p_bal)
t_g3 = g3["t_shot_s"]
tts_ideal30 = g3["ideal_tts_shots"]
tts_ideal15 = km7["ideal_tts_shots"]
uni =[x for x in lad30 if x["name"].startswith("Egyenletes érvényes")][0]
nr = [x for x in lad30 if x["name"].startswith("Elutasítás")][0]
enum = lad30[0]
ls1 = [x for x in lad30 if x["name"].startswith("1-opt egy újraindítással (egyenletes")][0]
ls2 = [x for x in lad30 if "elutasítás nélküli kezdés" in x["name"]][0]
tabu = [x for x in lad30 if x["name"].startswith("Tabu")][0]
sa = [x for x in lad30 if x["name"].startswith("Szimulált")][0]
pt = [x for x in lad30 if x["name"].startswith("Párhuzamos")][0]
cmp_rows = [
    ("Pontos leszámolás", enum["tts_inst"]["median"], "evals"),
    ("Elutasítás nélküli tipp (1/16, feltevés)", nr["tts_pooled"], "evals"),
    ("Tabu (hangolt)", tabu["tts_inst"]["median"], "evals"),
    ("**KM r=3, hardver, példány-kiegyensúlyozott (30 pld, referencia)**", tts_bal, "qaoa"),
    ("KM r=3, hardver, lövés-összevont (G3)", ref["tts_shots"], "qaoa"),
    ("KM r=3, hardver, 7. futás 15 új pld (a ladder 15-pld oszlopával azonos halmaz)", km7["tts_shots"], "qaoa"),
    ("KM r=3, zajmentes szimuláció (G3 példányhalmaz) [SZIMULÁCIÓ, nincs QPU-idő]", tts_ideal30, "sim"),
    ("Egyenletes érvényes tipp (1/81)", uni["tts_pooled"], "evals"),
    ("1-opt, elutasítás nélküli kezdés", ls2["tts_pooled"], "evals"),
    ("1-opt, egyenletes kezdés", ls1["tts_pooled"], "evals"),
    ("Szimulált hűtés (hangolt)", sa["tts_inst"]["median"], "evals"),
    ("Párhuzamos temperálás (hangolt)", pt["tts_inst"]["median"], "evals"),
    ("büntetőtagos r=6 λ=0,5γmax (QAOA, lövés; 7. futás)", r7pen6["tts_shots"], "qaoa"),
    ("Egyenletes tipp, 2^12 tér", [x for x in lad30 if "2^12" in x["name"]][0]["tts_pooled"], "evals"),
    ("Mohó", float("inf"), "evals"),
]
cmp_rows.sort(key=lambda x: x[1])
t_shot_km = float(np.mean([q["t_shot_ms"] for q in qpu.values()])) / 1000
W("| Módszer | TTS₉₉ (kiértékelés / lövés) | hányszorosa a KM-nek (darabban) | idő: QPU elszámolt vagy CPU | hányszorosa a KM-nek (időben) |")
W("|---|---|---|---|---|")
km_t = tts_bal * t_g3
for nm, v, kind in cmp_rows:
    if kind == "sim":
        W(f"| {nm} | {tts(v)} | {f(v / tts_bal, 2)}× | – | – |")
        continue
    tm = v * (t_g3 if kind == "qaoa" else t_eval)
    if "büntetőtagos" in nm:
        tm = r7pen6["tts_qpu_s"]
    elif "7. futás 15 új" in nm:
        tm = km7["tts_qpu_s"]
    W(f"| {nm} | {tts(v)} | {f(v / tts_bal, 2) if not math.isinf(v) else '∞'}× | {secs(tm)} {'(QPU)' if kind == 'qaoa' else '(CPU)'} | {f(tm / km_t, 3) if not math.isinf(v) else '∞'}× |")
W("")
W("A QAOA-sorok ideje a saját futás(ok) t_lövésével készült (KM: a G3 jobjainak súlyozott t_lövése, 0,29–0,34 ms/lövés), a klasszikusoké a mért CPU-idő kiértékelésenként; az időoszlop a darabszám-oszlop szorzata, nem külön mérés. "
  "A „hányszorosa” oszlopok a példány-kiegyensúlyozott KM-referenciához (a 30 példány átlagos p_lövése, egyenlő súllyal) viszonyítanak: 1× alatt a módszer olcsóbb, mint a KM. "
  "A lövés-összevont G3 érték kisebb (94), mert az 5 régi példány a 46 áramkörből 21-et ad és azok könnyebbek; a 6. futás önmagában 86 [78–97], a 7. futás 15 példánya 113 [100–131]: a leszámolás 81-e a G3 intervallumánál (alsó 84) alacsonyabb, a 6. futásénál (78–97) benne van, a 7. futásénál (alsó 100) alacsonyabb, "
  "tehát a „a KM több lövést kér, mint a leszámolás kiértékelést” csak a példány-kiegyensúlyozott és a 7. futásos adaton áll szilárdan; a lövés = kiértékelés azonosítás felső becslés (csak az érvényes mintát pontoznánk: ≈0,37× annyi kiértékelés). "
  "A zajmentes szimulációs sor mutatja, hogy a hardveres lövésszám zajeffektus: zaj nélkül a KM lényegesen kevesebb lövésből is megoldana, mint a leszámolás.\n")

# ------------------------------------------------------------------ 5. gorbe
W("## 5. „Megkülönböztethető-e a véletlentől” görbe (twirling nélküli mélységsor)\n")
W("Adatok: 4. futás J4_notwirl12 (r = 1, 2, 3, 4, 6) és 5. futás J5_m3test (r = 8; r = 3, 6 átfedésként), mind KM (`cp_seq`), 5 példány, 2048 lövés/példány = 10 240 lövés/cella, twirling és DD nélkül. "
  "Kritérium (előre rögzítve): a kimenet **megkülönböztethetetlen** a nullától, ha a null értéke benne van az összevont Wilson-intervallumban **és** a klaszteres bootstrap-intervallumban is. "
  "Nullák: P(érvényes) = 81/4096 = 1,98%; p_lövés = 1/4096 = 0,0244% (a null mellett 2,5 találat várható 10 240 lövésben) és 1/81 = 1,235%.\n")
W("| Futás | r | CZ | P(érv.) % [Wilson] | vs 1,98% | p_lövés % [Wilson] | p_lövés % bootstrap | vs 1/4096 (db: vártam 2,5) | vs 1/81 | P(opt\\|érv.) % [Wilson] (vs 1,235%) |")
W("|---|---|---|---|---|---|---|---|---|---|")
for d in curve["curve"]:
    def verdict(x):
        return "megkülönböztethetetlen" if x["indistinguishable"] else "megkülönböztethető"
    W(f"| {d['run']} | {d['r']} | {f(d['cz_mean'], 0)} | {pci(d['p_valid'], d['p_valid_wilson'])} | {verdict(d['valid_vs_81_4096'])} | "
      f"{pci(d['p_shot'], d['p_shot_wilson'], 3)} | {pc(d['p_shot_boot'][0], 3)}–{pc(d['p_shot_boot'][1], 3)} | {verdict(d['opt_vs_1_4096'])} ({d['n_opt']} db) | {verdict(d['opt_vs_1_81'])} | "
      f"{pci(d['p_opt_given_valid'], d['p_opt_given_valid_wilson'])} ({'benne' if d['cond_vs_1_81']['in_wilson'] else 'kívül'}) |")
W("")
dr = curve["drift"]
W("Sodródás-ellenőrzés (ugyanaz a konfiguráció és ugyanaz az 5 példány a 4. és az 5. futásban, párosított példány-bootstrap): "
  f"r = 3: Δp_lövés = {pc(dr['r=3']['diff_p_shot'], 2)} pont [{pc(dr['r=3']['diff_p_shot_boot'][0], 2)}; {pc(dr['r=3']['diff_p_shot_boot'][1], 2)}], ΔP(érv.) = {pc(dr['r=3']['diff_p_valid'], 2)} pont [{pc(dr['r=3']['diff_p_valid_boot'][0], 2)}; {pc(dr['r=3']['diff_p_valid_boot'][1], 2)}]; "
  f"r = 6: Δp_lövés = {pc(dr['r=6']['diff_p_shot'], 2)} pont [{pc(dr['r=6']['diff_p_shot_boot'][0], 2)}; {pc(dr['r=6']['diff_p_shot_boot'][1], 2)}], ΔP(érv.) = {pc(dr['r=6']['diff_p_valid'], 2)} pont [{pc(dr['r=6']['diff_p_valid_boot'][0], 2)}; {pc(dr['r=6']['diff_p_valid_boot'][1], 2)}]. "
  + ("Az r = 6-nál mindkét különbség intervalluma kizárja a nullát (az 5. futás magasabb): a két futás között ~1 pontos sodródás van, ezért az r = 8 pontot (5. futás) a 4. futás r = 1–6 pontjaival csak ezzel a bizonytalansággal lehet egy görbére fűzni; az r = 3-nál a különbség intervalluma tartalmazza a nullát. A görbe verdiktjeit ez nem érinti (a nullától való távolság nagyságrendekkel nagyobb), kivéve az r = 8 / 1/81 összevetést, ahol 1 pontos eltolás eldöntheti a kimenetet.\n"))
r8 = [d for d in curve["curve"] if d["r"] == 8][0]
W("**Ítélet.**")
W(f"- **P(érvényes) mind a 6 mélységen (r = 1–8, 147–1089 CZ) megkülönböztethető a 1,98%-tól**: r = 8-nál is {pc(r8['p_valid'])}% [{pc(r8['p_valid_wilson'][0])}–{pc(r8['p_valid_wilson'][1])}], vagyis ~6×. Egy tökéletesen depolarizált kimenet 1,98%-ot adna; "
  "a kimenet még nem ide ért. (A valódi zajhatár a T1-lecsengés miatt a nulla felé torzul, ezért az 1,98% csak közelítő nulla.)")
W(f"- **p_lövés az 1/4096-hoz képest mind a 6 mélységen megkülönböztethető** (r = 8: {r8['n_opt']} találat a várt 2,5 helyett).")
W(f"- **p_lövés az 1/81-hez (az egyenletes érvényes tipphez) képest r = 1–6-ig megkülönböztethető (felette), r = 8-nál már nem**: {pci(r8['p_shot'], r8['p_shot_wilson'], 2)} (bootstrap {pc(r8['p_shot_boot'][0], 2)}–{pc(r8['p_shot_boot'][1], 2)}), az 1,235% benne van mindkét intervallumban (pontos binomiális p = {f(r8['p_opt_1_81_binom'], 3)}). "
  "Ez a nyers hozamra igaz: a jel az 1/81 szintje körül eltűnik, mert az érvényes arány 12%-ra esett.")
W(f"- Az utószűrt P(opt | érvényes) r = 8-nál még {pc(r8['p_opt_given_valid'])}%, kb. 10-szerese az 1,235%-nak: a kimenet **az érvényes mintákon belül** r = 8-nál is információt hordoz, de lövésenként ez már nem hozam. "
  "Vagyis a nyers hozamnál a keresztezés az r = 8 körül van (az 1/81-nél), az 1/16-nál (6,25%) a KM nem lépi át egyik mélységen sem.")
W("- Nem extrapolálok r = 8 fölé: az r = 8 egyetlen futás és 5 példány; az 1/4096 nullához 10 240 lövésben ~2,5 találatot várunk, tehát az 1/4096-nál a teszt nagy erejű, az 1/81-nél (r = 8, p = 0,08, 5 példány, ~1 pontos futásközi sodródás) gyenge, ezért az r = 8 / 1/81 verdikt nem szilárd.\n")

# ------------------------------------------------------------------ 6. cvar
W("## 6. CVaR (opcionális; Barron és mtsai 2024)\n")
W("A CVaR_α az **érvényes mintákon** számolt, a legjobb α-hányad átlagköltsége, relatív az optimumhoz: (CVaR − opt)/opt (kisebb a jobb). Az ideál a pontos zajmentes eloszlás (a KM r = 3 rögzített rámpájával, "
  "amelyből a tárolt ideális p_opt-ot bitre azonosan reprodukáltam: max eltérés "
  f"{cvar['_check_ideal_p_opt_max_abs_diff']}). Referencia: az egyenletes érvényes mintavevő (W-állapot) pontos CVaR-ja. A hardveres érték 95%-os példány-bootstrap CI-vel. "
  "**α = 0,1-nél a CVaR telítődik, amint P(opt | érvényes) ≥ 10%**: a KM r = 3 ideálisan 13,7% > 10%, ezért az ideális CVaR₀,₁ éppen az optimum (0), a hardveres 11% is majdnem; ezért α = 0,1 itt kevéssé informatív, α = 0,25 a szelektívebb.\n")
W("| Futás | Konfig | r | N | CVaR₀,₁ hardver [CI] | CVaR₀,₁ ideál | CVaR₀,₂₅ hardver [CI] | CVaR₀,₂₅ ideál | CVaR₀,₂₅ egyenletes érvényes | a hézag hányada, amit a hardver bezár (α=0,25) |")
W("|---|---|---|---|---|---|---|---|---|---|")
for k, v in cvar.items():
    if k.startswith("_"):
        continue
    s = v["summary"]
    W(f"| {s['run']} | {s['config']} | {s['r']} | {s['n']} | {f(s['hw_0.1'], 3)} [{f(s['hw_0.1_ci'][0], 3)}–{f(s['hw_0.1_ci'][1], 3)}] | {f(s.get('ideal_0.1'), 3)} | "
      f"{f(s['hw_0.25'], 3)} [{f(s['hw_0.25_ci'][0], 3)}–{f(s['hw_0.25_ci'][1], 3)}] | {f(s.get('ideal_0.25'), 3)} | {f(s['uni_0.25'], 3)} | {pc(s.get('gap_closed_0.25'), 0) + '%' if s.get('gap_closed_0.25') is not None else '–'} |")
W("")
W("A büntetőtagos sorokhoz az ideális CVaR-t nem számoltam (nem szerepel a cvar-szkriptben). A hardveres KM CVaR₀,₂₅ az ideálishoz képest 0,092 vs 0,070 (6. futás) és 0,088 vs 0,063 (7. futás): "
  "az érvényes mintákon belül a hardver az ideális jóságának ~96–97%-át adja az egyenletes mintavevőhöz képest. Ez az utószűrt kép; a lövésenkénti hozamot (2. szakasz) nem váltja ki.\n")

# ------------------------------------------------------------------ 7. hangolas koltsege
qt = base["qaoa_tuning"]
W("## 7. A hangolás költsége\n")
W("**QAOA (szimuláció, nincs QPU-idő):**")
W(f"- Rámpaválasztás (KM, 12 qubit): {qt['cp_seq_grid_points_per_r']} rácspont (Δγ, Δβ) mélységenként, mindegyik egy teljes 12 qubites pontos QAOA-szimuláció a 10 kiválasztó példányon, "
  f"a mélységek: {qt['cp_seq_r_values']}; ez r-enként {tts(qt['cp_seq_grid_points_per_r'] * qt['n_selection_instances'])} szimuláció (a mélységek összege: {tts(qt['cp_seq_grid_points_per_r'] * qt['n_selection_instances'] * len(qt['cp_seq_r_values']))}).")
W(f"- Büntetőtagos: {qt['pen_grid_points_per_r']} rácspont mélységenként és λ-nként, a λ-választás (λ-rács: γmax+1, 1,5/2/3/1,0/0,75/0,5·γmax) a 10 kiválasztó példány átlagos P(opt)-ján (`results_lambda/lambda_penfair.md`, 373 s CPU).")
W(f"- A teljes rámpaválasztás CPU-ideje (`ramp_selection.json`, minden méret és módszer): {f(qt['selection_total_cpu_s_all_sizes'], 0)} s. "
  "Ezt egyszer fizettem 12 qubiten, a hardveres futásokban nincs példányonkénti tanítás; a költség tehát egyszeri, a példányok között nem ismétlődik (de a kiválasztó halmazra kell a szimuláció).")
W("- A hardveres futtatás előtti további költség: a zajmodell-illesztés, a gyűrű- és elrendezésválasztás (nem számszerűsítve ide).\n")
W("**Klasszikus heurisztikák (CPU, kiértékelés-egység), a kiválasztó példányokon (instances.json, 10 db, a hardveres 30-tól diszjunkt):**\n")
W("| Módszer | rács | rácspont | futás/pont × példány × keret | felhasznált kiértékelés (korai leállással) | legjobb paraméter | pontszám (átlag p₉₉) | rácsszél? |")
W("|---|---|---|---|---|---|---|---|")
from mk_base import GRIDS  # noqa: E402
for kind, desc in [("SA", "T₀=f₀·γmax, T₁=f₁·γmax (geometriai), újraindítás hossza L"), ("tabu", "tiltás hossza, újraindítás-küszöb"), ("PT", "K replika, T_alsó, T_felső (·γmax)")]:
    t = base["tuning"][kind]
    best = t["best"]
    grid = GRIDS[kind]
    edge = []
    for i in range(len(best)):
        vals = sorted({g[i] for g in grid if not (isinstance(g[i], int) and g[i] > 10 ** 5)})
        if best[i] in (vals[0], vals[-1]) and len(vals) > 1:
            edge.append(f"{i+1}. param")
    W(f"| {kind} | {desc} | {t['grid_size']} | {t['R']} × {t['n_sel']} × {t['budget']} | {tts(t['evals_spent_with_early_stop'])} | {'(' + ', '.join(str(b) for b in best) + ')'} | {f(t['score'], 0)} | {', '.join(edge) if edge else 'nem'} |")
W("")
W("A SA és a PT optimuma a rács szélén van (SA: legrövidebb újraindítás és leghidegebb séma; PT: legtöbb replika). A rácsot az első kör után egyszer bővítettem, a szél maradt. A 81 állapotú térben a „hangolt” SA lényegében rövid újraindítású hegymászó. "
  "A tabu optimuma (tiltás 5, újraindítás nélkül) gyakorlatilag a tér bejárása (≈81–104 kiértékelés), ezért a pontos leszámolással egyenértékű. A QAOA-oldali megfelelő hangolási költség a fenti szimulációszám; a két költség mértékegysége nem azonos (szimulált kapuműveletek vs. kiértékelések), ezért nem összegzem őket.\n")

# ------------------------------------------------------------------ 8. vedheto allitas
W("## 8. A védhető állítás\n")
km_pi = np.array(list(g3["per_instance_p_shot"].values()))
_rng = np.random.default_rng(C.SEED + 8)
_bi = _rng.integers(0, len(km_pi), (C.N_BOOT, len(km_pi)))
_bp = km_pi[_bi].mean(1)
km_ps = p_bal
km_ps_ci = C.ci(_bp)
tts_bal_ci = (C.tts_shots(km_ps_ci[1]), C.tts_shots(km_ps_ci[0]))
ratio_uni = km_ps / (1 / 81)
ratio_nr = km_ps / (1 / 16)
rb = [p for p in hw["paired"] if p["run"] == 7]
W("**Állítható (12 qubit, ibm_kingston, twirling nélküli KM r = 3; a 30 hardveren mért példány egyenlő súlyú átlaga, bootstrap a példányokon). A robusztus állítások: 1., 2., 4.; a 3. csak a megjelölt szűkítéssel.**")
W(f"1. **(robusztus)** Lövésenként a KM-minták {f(ratio_uni, 1)}-szor több optimumot adnak, mint az egyenletes érvényes tipp (p_lövés {pc(km_ps)}% [bootstrap {pc(km_ps_ci[0])}–{pc(km_ps_ci[1])}] az 1,235% ellen); "
  f"a 7. futás 15 új példányán a büntetőtagosnál {f(min(x['ratio'] for x in rb), 1)}–{f(max(x['ratio'] for x in rb), 1)}-szor több (a hányados 95%-os CI-je 2,6–7,3 a három változatra együtt, és 15/15 példányon a KM jobb).")
W(f"2. **(robusztus)** A KM lövésenként **kevesebb** optimumot ad, mint az elutasítás nélküli véletlen tipp ({f(ratio_nr, 2)}×; 1/16 = 6,25% a {pc(km_ps)}% ellen; a KM bootstrap-intervallumának felső széle {pc(km_ps_ci[1])}% < 6,25%), és mint amit a zajmentes ideál ad ({pc(ref['ideal_p_shot'], 1)}%); "
  "az 1/16 alapvonal azt a tudást használja, hogy az optimum nem utasít el, a QAOA ezt nem használja.")
W(f"3. **(szűkítéssel)** 99%-os találathoz a KM-nek **{tts(tts_bal)} lövés** kell (bootstrap {tts(tts_bal_ci[0])}–{tts(tts_bal_ci[1])}; a 7. futás 15 példányán {tts(km7['tts_shots'])} [{tts(km7['tts_shots_ci'][0])}–{tts(km7['tts_shots_ci'][1])}]). "
  f"Ez **nem kevesebb**, mint a teljes leszámolás 81 kiértékelése, az elutasítás nélküli tipp {tts(nr['tts_pooled'])} és a tabu {tts(tabu['tts_inst']['median'])} kiértékelése (a 6. futás önmagában 86 [78–97], tehát a 81-et nem zárja ki; a lövés = kiértékelés azonosítás felső becslés, érvényes-csak pontozással ≈0,37× annyi kiértékelés lenne); "
  f"**kevesebb** ≈{f(ls2['tts_pooled']/tts_bal, 1)}–{f(ls1['tts_pooled']/tts_bal, 1)}-szer, mint az 1-opt újraindításos változatok ({tts(ls2['tts_pooled'])}–{tts(ls1['tts_pooled'])} kiértékelés), "
  f"és {f(uni['tts_pooled']/tts_bal, 1)}-szer kevesebb az egyenletes érvényes tippnél ({tts(uni['tts_pooled'])}). Zajmentes szimulációban a KM {tts(tts_ideal30)} lövéssel (G3 példányhalmaz) a leszámolás alatt lenne: a hardveren a különbség zajeffektus.")
W("   Vagyis a sablon-állítás iránya itt fordított: számban a KM kevesebb lövésből ér el 99%-ot, mint az 1-opt újraindításai kiértékelésből, de nem kevesebből, mint a teljes leszámolás, az elutasítás nélküli tipp vagy a tabu. Ugyanakkora (≈24) kiértékelésnél egy 1-opt újraindítás 35,8%-ot ad, a KM 24 lövése 1−(1−0,0453)²⁴ ≈ 67%-ot, tehát kis költségkeretnél a KM jobb az egyetlen 1-opt újraindításnál, de a teljes tér bejárása (81) és a tabu már 99%-ot ad.")
W(f"4. **(robusztus) Időben a klasszikus nyer**: a KM TTS₉₉-e ≈{secs(km_t)} elszámolt QPU-idő (nem falióra), az 1-opt újraindításos sorozatának TTS₉₉-e {secs(ls1['tts_inst']['median']*t_eval)} CPU-idő (Python, hurokköltséggel), a teljes leszámolás {secs(81*t_eval)}. "
  f"A leszámolás időben csak akkor lenne lassabb a KM-nél, ha egy kiértékelés ≥ {f(km_t/81*1e6, 0)} µs-ba kerülne (a mért {f(t_eval*1e6, 2)} µs-nak {f(km_t/81/t_eval, 0)}-szorosa); az 1-opt (egyenletes kezdés) esetén ≥ {f(km_t/ls1['tts_pooled']*1e6, 0)} µs.")
W("5. A mélységsor szerint a kimenet a véletlentől r = 8-ig (1089 CZ) megkülönböztethető az érvényes arányban és az 1/4096-hoz képest; a nyers hozamban az egyenletes érvényes tipptől az r = 8 már nem különbözik (ez a verdikt nem szilárd, lásd fent).")
W("\n**Ami NEM állítható:** hogy a KM klasszikus előnyt ad (ezen a 81 állapotú téren a pontos leszámolás 81 kiértékelés); hogy a KM hasznosabb az elutasítás nélküli tippnél; hogy a büntetőtagos utószűrt mérőszámon vett különbségei a hasznosságot jellemzik; hogy az eredmény más méretre vagy más gépre általánosítható (egy gyűrű, egy gép, 12 qubit; a 15 qubites adat csak 5 példány); hogy az r = 8 alatti mélységekben a sodródás nulla.\n")

# ------------------------------------------------------------------ 9. korlatok
W("## 9. Korlátok\n")
for s in [
    "A t_lövés futásonkénti átlag, minden áramkörre azonos; a mélyebb áramkör valójában drágább. A QPU elszámolt ideje job-szintű (a job fix költsége is benne van), nem falióra-idő.",
    "Az 1. futás első jobjának ideje nem volt rögzítve (0); a 42 s a megadott összeg. A 6. futás ideje a `usage_query.json`-ból van.",
    "Wilson-intervallum az összevont lövéseken a példányok közti szórást nem vesz figyelembe, ezért szűkebb a bootstrap-nál; 5 példányon és 2 jobon a klaszteres bootstrap durva (kevés klaszter).",
    "A G3/G4 csoportok jobjai nem azonos példányhalmazon futottak; a súlyozás nem egyenlő. A csoportok csak replikátumokat vonnak össze, de a futások között eltelt napok (sodródás) a bootstrapban nem modellezettek (lásd a görbe sodródás-ellenőrzését).",
    "A klasszikus heurisztikák hangolása kicsi, 81 állapotú téren zajlott; az optimum a rács szélén van, ezért a SA/PT/tabu TTS valószínűleg még javítható (felső becslés), de a leszámolás (81) alatti érték nem érhető el garantáltan. A kiértékelésszám-egység a Python-megvalósításhoz kötött CPU-idővel jár.",
    "Az „elutasítás nélküli tipp” (1/16) feltevése, hogy az optimum nem utasít el (a 12 qubites példányokon ellenőrizve); a 15 qubites példányok egy részén ez nem igaz, ott a q_norefuse a JSON-ban példányonként szerepel.",
    "A QAOA TTS-ében 1 lövés = 1 kiértékelés felső becslés; a lövés mellett a hangolás (szimuláció) költsége nincs a TTS-ben, külön szerepel a 7. szakaszban.",
    "A véletlen-nullák (1/4096, 81/4096) egyenletes eloszlásra vonatkoznak; a valódi zajhatár T1-lecsengés és kiolvasási hiba miatt eltér.",
    "A mélységgörbe 5 példányra és egy-egy futásra épül (r = 8 egyetlen futás).",
    "A szimulációs sorok (FakeKingston) csak a hardveres csomagok szimulált megfelelői; nem minden futáshoz van helyi counts (a 4. futás J4 csomagjához nincs). A `hw_noisy_part*.json` (4096 lövés, 10 példány), a `fixed_ramp.json` (30 tesztpéldány, mélységsor) és a `results_lambda/` szimulációs adatai nincsenek a táblákban; a zajos szimulációk csak a tárolt arányokat tartalmazzák.",
    "A 15 qubites példányok klasszikus alapvonalai (pontos q, 1-opt) csak az `adatok/baselines.json`-ban vannak, a metaheurisztikák csak 12 qubiten futottak.",
    "A TTS-összevetés fő sora a példány-kiegyensúlyozott KM-érték; a lövés-összevont G3 érték (94) az 5 régi példányt túlsúlyozza.",
]:
    W(f"- {s}")
W("")
W("## 10. Fájlok\n")
W("`mk_common.py` (betöltők, metrikák, Wilson, TTS), `mk_hw.py` (összesítő tábla), `mk_base.py` (alapvonal-létra, hangolás), `mk_curve.py` (görbe), `mk_cvar.py` (CVaR), `mk_report.py` (ez a jelentés), "
  "`adatok/*.json` (közbenső adatok), `merokeret.json` (összefoglaló). Futtatás: `python -I mk_hw.py; mk_base.py; mk_curve.py; mk_cvar.py; mk_report.py` a `.venv` Pythonjával.")

md = "\n".join(out)
open(os.path.join(C.HERE, "merokeret.md"), "w", encoding="utf-8").write(md)

summary = dict(
    t_shot_by_run={k: dict(qpu_s=v["qpu_s"], total_shots=v["total_shots"], t_shot_ms=v["t_shot_ms"]) for k, v in qpu.items()},
    km_r3_pooled_30inst=dict(p_shot=ref["p_shot"], p_shot_wilson=ref["wilson_p_shot"], p_shot_boot=ref["boot_p_shot"], tts_shots=ref["tts_shots"], tts_shots_ci=ref["tts_shots_ci"],
                             tts_qpu_s=ref["tts_qpu_s"]),
    ladder_30=lad30, ladder_15_run7=lad15, paired=hw["paired"], curve=curve["curve"], drift=curve["drift"],
    cvar={k: v["summary"] for k, v in cvar.items() if not k.startswith("_")},
    tuning={k: {a: b for a, b in v.items() if a != "table"} for k, v in base["tuning"].items()}, qaoa_tuning=qt, t_eval=tev,
    hw_rows=rows, hw_groups=groups)
def clean(o):
    """Szigoru JSON: NaN -> null, +-inf -> "inf" / "-inf" (a szamitas inf-et jelent a vegtelen TTS-nel)."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if hasattr(o, "tolist"):
        return clean(o.tolist())
    if isinstance(o, float):
        if math.isnan(o):
            return None
        if math.isinf(o):
            return "inf" if o > 0 else "-inf"
    return o


json.dump(clean(summary), open(os.path.join(C.HERE, "merokeret.json"), "w"), indent=1, allow_nan=False)
for _fn in os.listdir(AD):      # a kozbenso adatfajlok is szigoru JSON-ba
    if _fn.endswith(".json"):
        _d = json.load(open(os.path.join(AD, _fn)))
        json.dump(clean(_d), open(os.path.join(AD, _fn), "w"), indent=1, allow_nan=False)
print("md sorok:", len(out))
