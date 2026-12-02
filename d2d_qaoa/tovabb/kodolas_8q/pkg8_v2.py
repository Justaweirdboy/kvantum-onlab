"""v2-fagyasztás a független review után (2026-11-29), hardveradat előtt. SEMMIT nem szimulál és nem fordít újra:
a jóslatok (M1/FK-értékek, sávok, eloszlások) a v1 predictions_v1.json-ból jönnek változatlanul; csak a c8_r3 lövésszáma, a tervezett SE,
az erőtábla, a döntési szövegek és a hash-ek újak. A v1 fájlok megmaradnak (terv.md, terv.sha256, predictions_v1.json, circuits_manifest_v1.json).
Lépések: terv_v2.md -> terv_v2.sha256 -> predictions.json -> predictions.sha256 -> hashes.sha256.  Használat: python pkg8_v2.py
"""
import hashlib
import json
import math
import os
import sys
from statistics import NormalDist

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.join(HERE, "csomag")
Z = 1.6448536269514722
NORM = NormalDist()
INSTS = ("1013", "1016", "1019")
MUS = (0.065, 0.068, 0.073, 0.077)
NS = (4096, 8192, 15360, 15920)


def sha(p):
    with open(os.path.join(PKG, p) if not os.path.isabs(p) else p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def p(x, d=1):
    return f"{100 * x:.{d}f}".replace(".", ",")


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


def model_time(man, n_c8=None):
    dur = {c["name"]: c["duration_us"] * 1e-6 for c in man["circuits"]}
    return sum(((n_c8 if (n_c8 and pb["circuit"].startswith("c8_r3__")) else pb["shots"])) * (dur.get(pb["circuit"], 3e-6) + 250e-6)
               for pb in man["pubs"])


def se_mean(ps, n):
    return math.sqrt(sum(q * (1 - q) / n for q in ps)) / len(ps)


def power_rows(m1):
    mm = sum(m1) / len(m1)
    out = {}
    for n in NS:
        out[n] = []
        for mu in MUS:
            ps = [mu * x / mm for x in m1]
            se = se_mean(ps, n)
            thr = 0.0625 + Z * se
            out[n].append(dict(mu=mu, se=se, threshold=thr, power=1 - NORM.cdf((thr - mu) / se),
                               p_fail=NORM.cdf((0.0625 - Z * se - mu) / se)))
    return out


def main():
    man = json.load(open(os.path.join(PKG, "circuits_manifest.json"), encoding="utf-8"))
    v1 = json.load(open(os.path.join(PKG, "predictions_v1.json"), encoding="utf-8"))
    assert man.get("version") == "v2"
    arms = {a["arm"]: a for a in man["arms"]}
    n1 = arms["c8_r3"]["shots"]
    pr = v1["predictions"]
    m1 = [pr["c8_r3"]["per_instance"][i]["M1"]["p_opt_raw"] for i in INSTS]
    se_c8 = se_mean(m1, n1)
    pw = power_rows(m1)
    mt = model_time(man)
    bt = billed(mt)
    miss = json.load(open(os.path.join(HERE, "pkg8_calc.json"), encoding="utf-8"))["miss_scenarios"]
    miss_path = [v for k, v in miss.items() if k.startswith("út")][0]["cand_scaled_per_instance"]
    miss_anc = [v for k, v in miss.items() if k.startswith("horgony")][0]["cand_scaled_per_instance"]
    thr = 0.0625 + Z * se_c8

    def pow_at(mu):
        ps = [mu * x / (sum(m1) / 3) for x in m1]
        s = se_mean(ps, n1)
        return 1 - NORM.cdf((0.0625 + Z * s - mu) / s)
    h_v1_terv, h_v1_pred, h_v1_man = sha("terv.md"), sha("predictions_v1.json"), sha("circuits_manifest_v1.json")
    cz = {}
    for c in man["circuits"]:
        cz.setdefault(c["arm"], (c["n_cz"], c["duration_us"]))      # az 1013-as példány áramköre
    L = []
    w = L.append
    w("# kodolas_8q: előre rögzített hardverterv, 2. változat (ibm_kingston)\n")
    w(f"**A v2 a független review („javítandó”) után, minden hardveradat előtt készült.** A v1 megmarad: `terv.md` (SHA-256 `{h_v1_terv}`), "
      f"`predictions_v1.json` (`{h_v1_pred}`), `circuits_manifest_v1.json` (`{h_v1_man}`). A beküldés a v2 szerint történik; "
      "a v2 hash-eit a `predictions.json` (`hashes`), a `terv_v2.sha256`, a `predictions.sha256` és a `hashes.sha256` rögzíti.\n")
    w("## Mi változott a v1-hez képest\n")
    w("- **Áramkörök, qpy-k, dekódolás, a kiértékelő számolási logikája, a jóslatok:** változatlanok (a qpy-k bájtra azonosak, `hashes_v1.sha256`). Új szimuláció nem készült.")
    w(f"- **A `c8_r3` lövésszáma** 4096 → **{n1}** példányonként (a D1 ereje, lásd lent). A többi kar 1536 lövésen marad.")
    w("- **A NEM DÖNTHETŐ kimenet** előre rögzített értelmezése (lent, szó szerint).")
    w("- **Futtató (`run_ibm_8q.py`):** szerveroldali dupla beküldés elleni védelem (`d2d_8q` tag, `service.jobs(job_tags=…)`, tartalékként "
      "limit nélküli pásztázás; ha a lekérdezés nem sikerül, nincs beküldés), az ismétlő kapcsoló törölve; a `submission.json` a `sampler.run` "
      "előtt íródik; a beállított `sampler.options` naplózva; ellenőrzött `--fetch`; kölcsönösen kizáró módok; a `--dry-run` is hash-ellenőriz; keret 20 s.")
    w("- **Kiértékelő (`eval8.py`):** azonos nevű pub → hiba; hash-ellenőrzés a kiértékelés előtt; a D3 sávdefiníciója a lenti szöveggel azonos.")
    w("- **Szövegjavítások:** a D2 a kódolás *és a hozzá választott elrendezés* költsége; a 4 útválasztó qubit csak a c8-ra igaz; a d8-ról szóló állítás szűkítve.\n")
    w("## Kérdés\n")
    w("Meghaladja-e a regiszterenként 2 qubites (8 qubites) kódolás kényszermegőrző 3 szintű keverővel a valódi gépen a 6,25%-os triviális "
      "alapvonalat (elutasítás nélküli véletlen tipp) **nyers** P(opt)-ban, és jobb-e azonos mélységen a projekt 12 qubites one-hot KM-jénél? "
      "A 8 qubites (c) változat ideális eloszlása **pontosan azonos** a 12 qubites KM-ével (cp_seq, ugyanaz a rámpa; `selftest8.json`, 1,8·10⁻¹⁶), "
      "így a D2 különbség a kódolás **és a hozzá választott elrendezés** hardverköltsége.\n")
    w("## Mi fut\n")
    w("- **1 job**, ibm_kingston, SamplerV2; Runtime-twirl, mérés-twirl és DD **kikapcsolva**.")
    w("- **Példányok:** 1013, 1016, 1019 (a Q1 példányai; a 8 qubites eredmények előtt rögzültek). Ideálisan kicsit könnyebbek a 30 tesztpéldány átlagánál (KM r = 3: 15,2% vs 14,5%).")
    w("- **Gyűrű:** a projekt rögzített 12 qubites gyűrűje, [51, 52, 53, 54, 55, 59, 75, 74, 73, 72, 71, 58]. A `c8_r3` mind a 12 gyűrűqubitet "
      "használja (8 logikai + 4 útválasztó), a `d8_r4` csak 8-at, a horgony 12-t.")
    w("- **Karok:**\n")
    w("| kar | szerep | leírás | CZ | időtartam (µs) | lövés / példány |")
    w("|---|---|---|---|---|---|")
    for a in man["arms"]:
        c, d = cz[a["arm"]]
        w(f"| `{a['arm']}` | {a['role']} | {a['label']} | {c} | {p(d / 100)} | {a['shots']} |")
    w("")
    w(f"- **SPAM:** `spam12_zeros`, `spam12_ones` (a Q1 áramkörei), 2 × {man['spam'][0]['shots']} lövés, a job elején.")
    w("- **Pub-sorrend:** SPAM, majd példányonként a karok váltogatva.")
    w(f"- **Összesen** {len(man['pubs'])} pub, {man['total_shots']} lövés; modellidő {p(mt / 100, 2)} s, becsült elszámolt idő **{p(bt / 100, 2)} s** "
      "(keret 20 s; a Q1-futtató becslője, a Q1-nél a becslés 35 s, az elszámolt 30 s volt).")
    w("- **Időzítés:** explicit, 16 dt-re kerekített ALAP-várakozások (a Q1 `build_q1.render` módszere; a horgony a Q1 fájlja).")
    w("- **Kiértékelés:** `eval8.py` (nyers counts, korrekció nélkül; a dekódolást a manifest `decoder` és `opt_clbit_index` mezője adja).\n")
    w("## A mélység és a karok választása (változatlan)\n")
    dr = json.load(open(os.path.join(HERE, "pkg8_calc.json"), encoding="utf-8"))["depth_rule"]
    w("- **A jelölt mélysége:** a projekt mélységszabálya csak kiválasztó adatokkal, becslés = F·P_kiv + (1 − F)·2⁻⁸; r = 1…6: "
      + " / ".join(p(dr[k]["est"], 2) for k in sorted(dr, key=int)) + "%, a legjobb r = 3 (az r = 4 0,005 ponttal marad le; az M1 szerint a 3 "
      "példányon kicsit jobb, 8,3 vs 7,7% — ezt nem használtam). Ugyanezen a mélységen van az ideálisan azonos 12 qubites horgony.")
    w("- **A harmadik kar (`d8_r4`)** a szabály szerinti legjobb büntetőtagos 8 qubites változat (becslés: domain-wall r = 4 4,66%, bináris "
      "r = 6 4,54%; az M1 a bináris r = 6-ot a 3 példányon fölé teszi, 7,16 vs 6,57% — a kart ettől nem cseréltem). "
      "**Leíró kar.** A `d8_r4` a jelölttől kódolásban (domain-wall vs bináris), keverőben (X + büntetőtag vs 3 szintű KM) és mélységben "
      "(4 vs 3) is különbözik, ezért a c8 − d8 különbség **nem tiszta keverő-összevetés**; azt mutatja, hogyan áll a szabály szerinti legjobb "
      "8 qubites büntetőtagos változat a jelölthöz képest, és méri a domain-wall kódolást.")
    w("- **A büntetett minimum** λ = 0,75 γmax-nál mindhárom példányon érvényes.")
    w("- **A horgony** a Q1 `twirl|none` ISA-áramköre bitre azonosan; a Q1-ben mérve nyers 4,54%, érvényes 37,4%.\n")
    w("## Döntési szabályok (előre rögzítve)\n")
    w("- **D1 (fő):** a `c8_r3` kar 3 példányra átlagolt nyers P(opt)-ja; SE = a binomiális lövészaj (rögzített példányok), "
      "SE = √(Σᵢ p̂ᵢ(1 − p̂ᵢ)/nᵢ) / 3. Ha az egyoldali 95%-os alsó határ (átlag − 1,645·SE) > 6,25%: **TELJESÜL**; ha a felső határ "
      "(átlag + 1,645·SE) < 6,25%: **MEGBUKIK**; különben **NEM DÖNTHETŐ**.")
    w("- **A NEM DÖNTHETŐ kimenet értelmezése (szó szerint):**")
    w("  > „A mért nyers P(opt) X%, az egyoldali 95%-os határok [lo; hi] tartalmazzák a 6,25%-ot. Az eredmény sem a küszöb átlépését, sem a küszöb "
      "alatti értéket nem igazolja. Ugyanezen D1 alatt nincs ismétlés és nincs összevonás. Egy esetleges új mérés új, előre rögzített terv.”")
    w("- **D2:** `c8_r3` − `a12_r3` nyers P(opt), példányonként párosítva, átlag; ugyanez a háromállású szabály 0-hoz. "
      "A különbség a kódolás és a hozzá választott elrendezés költsége (ideálisan azonos eloszlás).")
    w("- **D3 (leíró, modellellenőrzés):** karonként az átlagos érvényes arány és nyers P(opt) **SÁVBAN**, ha a mért érték a "
      "[sáv alja − 1,96·SE; sáv teteje + 1,96·SE] intervallumban van, SE = a mért kar lövészaja; különben **SÁVON KÍVÜL**. "
      "A sáv a `predictions.json` `bands` mezője (az `eval8.py` pontosan így számol).")
    w("- **Amit a D1 nem mond:** a 3 példány nem a teszthalmaz mintája. A teszthalmazra szóló szám a zajos szimuláció 30 példányos átlaga "
      "(M1: 7,71%, 26/30 a 6,25% fölött; `kodolas_8q.md`).\n")
    w("## Lövésszám és a D1 ereje\n")
    pf_max = max(x["p_fail"] for r in pw.values() for x in r)
    pf_v2 = max(x["p_fail"] for x in pw[n1])
    w("Erő = P(D1 = TELJESÜL), ha a 3 példány valódi átlagos nyers P(opt)-ja μ (a példányok aránya az M1 szerinti, binomiális SE, "
      f"normális közelítés). A MEGBUKIK esélye μ ≥ 6,5%-nál legfeljebb {p(pf_max, 2)}% (a v2 sorában {p(pf_v2, 3)}%); a maradék NEM DÖNTHETŐ.\n")
    w("| lövés / példány (c8_r3) | becsült elszámolt idő (s) | SE μ = 6,5%-nál (pont) | küszöb (mért átlag) | erő: μ = 6,5% | 6,8% | 7,3% | 7,7% |")
    w("|---|---|---|---|---|---|---|---|")
    for n in NS:
        r = pw[n]
        tag = " (v1)" if n == 4096 else (" (**v2**)" if n == n1 else (" (a 20 s alatti maximum)" if n == 15920 else ""))
        w(f"| {n}{tag} | {p(billed(model_time(man, n)) / 100, 1)} | {p(r[0]['se'], 3)} | {p(r[0]['threshold'], 2)}% | "
          + " | ".join(("> 99%" if x["power"] > 0.995 else p(x["power"], 0) + "%") for x in r) + " |")
    w("")
    w(f"**Döntés: {n1} lövés / példány.** A becsült elszámolt idő {p(bt / 100, 2)} s, 0,5 s tartalékkal a 20 s-os keret alatt (a becslő a Q1-nél "
      "felülbecsült, de egyetlen futásra nincs garancia). A 20 s alatti maximum (15 920) μ = 6,5%-nál csak kb. 1,5 ponttal nagyobb erőt adna, tartalék nélkül.\n")
    w("## Jóslatok (a v1-ből változatlanul; csak a tervezett SE új)\n")
    w("M1 = a projekt M1 zajmodellje a 8. futás kalibrációjával és SPAM-jával, a csomag pontos áramkörein; FK = a FakeKingston ütemezett zajmodellje. "
      "A sáv: M1-paraméterváltozatok (ZZ 6/12 kHz, T1 ×0,75/×1,67, CZ-hiba ×0,8/×1,25, SX ×2; a 8 qubites karokon az 1013-as példányon számolt "
      "eltolással), az FK, a horgonynál a Q1 mért értéke is.\n")
    w("| kar | ideális P(opt) | M1: érvényes | M1: **nyers P(opt)** | M1: utószűrt | FK: nyers | sáv: érvényes | sáv: nyers P(opt) | tervezett SE (nyers) |")
    w("|---|---|---|---|---|---|---|---|---|")
    new_se = {}
    for a in man["arms"]:
        d = pr[a["arm"]]["mean"]
        ps = [pr[a["arm"]]["per_instance"][i]["M1"]["p_opt_raw"] for i in INSTS]
        new_se[a["arm"]] = se_mean(ps, a["shots"])
        fk = p(d["FK"]["p_opt_raw"], 2) if "FK" in d else "–"
        w(f"| `{a['arm']}` | {p(d['ideal']['p_opt_raw'])} | {p(d['M1']['valid'])} | **{p(d['M1']['p_opt_raw'], 2)}** | {p(d['M1']['p_opt_post'])} | {fk} | "
          f"{p(d['band']['valid'][0])}–{p(d['band']['valid'][1])} | {p(d['band']['p_opt_raw'][0], 2)}–{p(d['band']['p_opt_raw'][1], 2)} | {p(new_se[a['arm']], 2)} |")
    w("")
    w("Példányonként (M1 nyers P(opt), %):\n")
    w("| kar | 1013 | 1016 | 1019 |")
    w("|---|---|---|---|")
    for a in man["arms"]:
        w(f"| `{a['arm']}` | " + " | ".join(p(pr[a["arm"]]["per_instance"][i]["M1"]["p_opt_raw"], 2) for i in INSTS) + " |")
    w("")
    m1c = pr["c8_r3"]["mean"]["M1"]["p_opt_raw"]
    w(f"**Mit jósol ez a D1-re:** M1 szerint {p(m1c, 2)}%, a tervezett SE {p(se_c8, 2)} pont; a TELJESÜL-höz kb. {p(thr, 2)}% mért átlag kell, "
      f"a modell igaza esetén az alsó határ kb. {p(m1c - Z * se_c8, 2)}%. A sáv ({p(pr['c8_r3']['mean']['band']['p_opt_raw'][0], 2)}–"
      f"{p(pr['c8_r3']['mean']['band']['p_opt_raw'][1], 2)}%) csak a paraméterek szórása.\n")
    w("**Ha a gép úgy tér el az M1-től, mint eddig** (a jelölt M1-jóslata a Q1 két karjának példányonkénti mért / jósolt arányával skálázva):\n")
    w("| eddigi eltérés | a jelölt skálázva | erő ennél a valódi értéknél |")
    w("|---|---|---|")
    pa = pow_at(miss_anc)
    w(f"| horgony (12q KM r = 3, Q1-kalibrációs M1; arányok 1,19 / 0,92 / 0,68) | {p(miss_anc, 2)}% | {'> 99%' if pa > 0.995 else p(pa, 0) + '%'} |")
    w(f"| út-keverő (Q1 path349, 7. futás kalibrációs M1; arányok 1,16 / 0,86 / 0,44) | {p(miss_path, 2)}% | {p(pow_at(miss_path), 0)}% |")
    w("")
    w("Az út-keverő az egyetlen eddigi, kevesebb CZ-s, új szerkezetű áramkör, amelyen az M1-et a gépen ellenőrizték; ott az érvényes arány "
      "kontrasztjának előjelét is eltévesztette (+2,2 jósolt, −2,8 mért). A v2 lövésszámával egy ekkora hiba mellett is inkább TELJESÜL, "
      "mint nem; egy ennél nagyobb hiba (valódi érték ≲ 6,4%) esetén a D1 jellemzően NEM DÖNTHETŐ.\n")
    w("## Korlátok\n")
    w("- Az M1-et 12 qubites one-hot KM-áramkörökre illesztették; a 8 qubites áramkörökön nincs gépi ellenőrzése. A kalibrált skálák átvitele feltevés.")
    w("- A 8 qubites érvényes arány és utószűrt P(opt) nem vethető össze a 12 qubitessel (zajpadló 81/256 = 31,6% vs 2,0% érvényes); "
      "kódolások között csak a nyers P(opt) hasonlítható.")
    w("- Egy nap, egy gyűrű, 3 példány; az SE csak lövészaj. Az erőtábla normális közelítés, az M1 példányarányaival.")
    w("- A 6,25% fölötti nyers P(opt) sem klasszikus előny: az 1-opt lokális keresés egy újraindítása 35,8%-ot ad.")
    text = "\n".join(L) + "\n"
    with open(os.path.join(PKG, "terv_v2.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    with open(os.path.join(PKG, "terv_v2.sha256"), "w", newline="\n") as f:
        f.write(f"{sha('terv_v2.md')}  terv_v2.md\n")
    # predictions.json v2
    pred = dict(v1)
    pred["title"] = "kodolas_8q v2: 8 qubites kódolás KM-keverővel az ibm_kingstonon, előre rögzített jóslat (a független review után)"
    pred["status"] = "v2: a független review után, a hardveres adat ELŐTT rögzítve; a jóslatok a v1-ből változatlanok; a beküldésről a szülő session dönt"
    pred["version"] = "v2"
    pred["v1"] = dict(terv_md_sha256=h_v1_terv, predictions_v1_json_sha256=h_v1_pred, circuits_manifest_v1_json_sha256=h_v1_man)
    pred["arms"] = man["arms"]
    preds = json.loads(json.dumps(v1["predictions"]))
    for a, s in new_se.items():
        preds[a]["mean"]["planned_se_raw_v1"] = preds[a]["mean"]["planned_se_raw"]
        preds[a]["mean"]["planned_se_raw"] = s
    pred["predictions"] = preds
    rules = json.loads(json.dumps(v1["decision_rules"]))
    rules["D1"]["nem_dontheto_ertelmezes"] = ("A mért nyers P(opt) X%, az egyoldali 95%-os határok [lo; hi] tartalmazzák a 6,25%-ot. "
                                              "Az eredmény sem a küszöb átlépését, sem a küszöb alatti értéket nem igazolja. Ugyanezen D1 alatt "
                                              "nincs ismétlés és nincs összevonás. Egy esetleges új mérés új, előre rögzített terv.")
    rules["D1"]["planned_threshold_measured_mean"] = thr
    rules["D3"] = dict(text="SÁVBAN, ha a mért karátlag a [sáv alja − 1,96·SE; sáv teteje + 1,96·SE] intervallumban van; SE = a mért kar lövészaja")
    pred["decision_rules"] = rules
    pred["power_table"] = {str(n): r for n, r in pw.items()}
    pred["budget"] = dict(model_time_s=mt, billed_estimate_s=bt, budget_s=20.0, total_shots=man["total_shots"])
    files = ["terv_v2.md", "terv.md", "circuits_manifest.json", "eval8.py", "run_ibm_8q.py"] + \
        [c["qpy_file"] for c in man["circuits"]] + [s["qpy_file"] for s in man["spam"]]
    pred["hashes"] = {f: sha(f) for f in files}
    mf = {}
    for rel in ("enc8.py", "noisy8.py", "isa8.py", "hwcost8.py", "ramps8.py", "pkg8.py", "pkg8_v2.py", "terv8.py", "noisy8.json",
                "noisy8_anchor.json", "ramps8_selection.json", "hwcost8.json", "pkg8_calc.json"):
        mf["kodolas_8q/" + rel] = sha(os.path.join(HERE, rel))
    for rel in ("hullam2/aer_ablacio/core.py", "hullam2/aer_ablacio/fit_M1.json"):
        mf[rel] = sha(os.path.join(HERE, "..", "..", rel))
    pred["model_files"] = mf
    tmp = os.path.join(PKG, "predictions.json.tmp")
    json.dump(pred, open(tmp, "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=float)
    os.replace(tmp, os.path.join(PKG, "predictions.json"))
    h = sha("predictions.json")
    with open(os.path.join(PKG, "predictions.sha256"), "w", newline="\n") as f:
        f.write(f"{h}  predictions.json\n")
    allf = ["predictions.json"] + files + ["predictions_v1.json", "circuits_manifest_v1.json", "terv.sha256", "terv_v2.sha256"]
    with open(os.path.join(PKG, "hashes.sha256"), "w", newline="\n") as f:
        for rel in allf:
            f.write(f"{sha(rel)}  {rel}\n")
    print("terv_v2.md", sha("terv_v2.md"))
    print("predictions.json", h)
    print("circuits_manifest.json", sha("circuits_manifest.json"))
    print("run_ibm_8q.py", sha("run_ibm_8q.py"))
    print("eval8.py", sha("eval8.py"))
    print("c8 SE", se_c8, "threshold", thr, "billed", bt, "power@6.5", pw[n1][0]["power"])


if __name__ == "__main__":
    main()
