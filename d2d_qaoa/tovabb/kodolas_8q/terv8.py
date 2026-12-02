"""A csomag/terv.md sablonja; a pkg8.py --finalize tölti ki a manifestből és a kiszámolt jóslatokból."""
import math


def p(x, d=1):
    return f"{100 * x:.{d}f}".replace(".", ",")


def billed(m):
    return max(1.047 * m + 3.95, 1.29 * m)


def render(man, cp):
    arms = man["arms"]
    a1, a2 = arms[0]["arm"], arms[1]["arm"]
    circ = {c["name"]: c for c in man["circuits"]}
    dur = {c["name"]: c["duration_us"] for c in man["circuits"]}
    model = sum(pb["shots"] * (dur.get(pb["circuit"], 3.0) * 1e-6 + 250e-6) for pb in man["pubs"])
    L = []
    w = L.append
    w("# kodolas_8q: előre rögzített hardverterv (ibm_kingston)\n")
    w("Készült a hardveres adat előtt. A hash-ek: `predictions.json` (ez rögzíti ennek a fájlnak, a manifestnek, a qpy-knak és a két szkriptnek a SHA-256-ját), "
      "`terv.sha256`, `predictions.sha256`, `hashes.sha256`. Ha bármi változik: új fájlnév, új hash.\n")
    w("## Kérdés\n")
    w("Meghaladja-e a regiszterenként 2 qubites (8 qubites) kódolás kényszermegőrző 3 szintű keverővel a valódi gépen a 6,25%-os triviális "
      "alapvonalat (elutasítás nélküli véletlen tipp) **nyers** P(opt)-ban, és jobb-e azonos mélységen a projekt 12 qubites one-hot KM-jénél? "
      "A 8 qubites (c) változat ideális eloszlása **pontosan azonos** a 12 qubites KM-ével (cp_seq, ugyanaz a rámpa; `selftest8.json`, 1,8·10⁻¹⁶), "
      "így a D2 különbség tisztán a kódolás hardverköltsége.\n")
    w("## Mi fut\n")
    w(f"- **1 job**, ibm_kingston, SamplerV2; Runtime-twirl, mérés-twirl és DD **kikapcsolva** (a Q1 szerint twirl és DD nélkül a legjobb).")
    w(f"- **Példányok:** {', '.join(map(str, man['instances']))} (a Q1 példányai; a 8 qubites eredmények előtt rögzültek). "
      "Ideálisan kicsit könnyebbek a 30 tesztpéldány átlagánál (KM r = 3: 15,2% vs 14,5%).")
    w(f"- **Gyűrű:** a projekt rögzített 12 qubites gyűrűje, {man['ring12']}; a 8 qubites karok a gyűrű 8 qubitjén, a maradék 4 útválasztásra.")
    w("- **Karok:**\n")
    w("| kar | szerep | leírás | CZ | időtartam (µs) | lövés / példány |")
    w("|---|---|---|---|---|---|")
    for a in arms:
        cs = [c for c in man["circuits"] if c["arm"] == a["arm"]]
        w(f"| `{a['arm']}` | {a['role']} | {a['label']} | {cs[0]['n_cz']} | {str(round(cs[0]['duration_us'], 1)).replace('.', ',')} | {a['shots']} |")
    w("")
    w(f"- **SPAM:** `spam12_zeros`, `spam12_ones` (a Q1 áramkörei), {man['spam'][0]['shots']}–{man['spam'][1]['shots']} lövés, a job elején.")
    w("- **Pub-sorrend:** SPAM, majd példányonként a karok váltogatva (a drift ne a karok között essen).")
    w(f"- **Összesen** {len(man['pubs'])} pub, {man['total_shots']} lövés; modellidő {p(model / 100)} s, becsült elszámolt idő "
      f"**{p(billed(model) / 100)} s** (a Q1-futtató becslője; a Q1-nél a becslés 35 s, az elszámolt 30 s volt).")
    w("- **Időzítés:** minden kar explicit várakozásokkal kitöltött ISA-áramkör (ALAP, 16 dt-re kerekítve, a Q1 `build_q1.render` "
      "módszerével; a horgony a Q1 fájlja). A gép így nem ütemez át, és az M1 ugyanazt az időzítést szimulálja.")
    w("- **Kiértékelés:** `eval8.py` (nyers counts, korrekció nélkül; a dekódolást a manifest `decoder` és `opt_clbit_index` mezője adja).\n")
    w("## A mélység és a karok választása\n")
    dr = cp["depth_rule"]
    best = max(dr, key=lambda k: dr[k]["est"])
    w("- **A jelölt mélysége.** A projekt mélységszabálya (`d2d_v3.choose_depths` alakja) csak kiválasztó adatokkal: becslés = F·P_kiv + (1 − F)·2⁻⁸, "
      "F = a gyűrűre fordított áramkör FakeKingston-kalibrációs sikerproxyja, P_kiv = a 10 kiválasztó példány ideális P(opt)-ja (cp_seq rámpa). "
      "r = 1…6: " + " / ".join(("**" + p(dr[k]['est'], 2) + "**") if k == best else p(dr[k]['est'], 2) for k in sorted(dr, key=int)) +
      f"%, a legjobb r = {best}. Ugyanezen a mélységen van a 12 qubites horgony, amelynek ideális eloszlása azonos.")
    w("- **Közzététel:** a tesztpéldányok zajos szimulációja (M1, r = 2, 3, 4) a választással párhuzamosan futott; a választás forrása a "
      "mélységszabály, nem a zajos teszteredmény. Az r = 4 a szabály szerint 0,005 ponttal marad le, az M1 szerint a 3 példányon kicsit jobb "
      "(8,3 vs 7,7%); ezt nem használtam.")
    drb = cp.get("depth_rule_pen", {})
    if drb:
        txt = []
        for fam, d in drb.items():
            bb = max(d, key=lambda k: d[k]["est"])
            txt.append(f"{fam}: r = {bb} (becslés {p(d[bb]['est'], 2)}%)")
        w("- **A harmadik kar** a legjobb büntetőtagos 8 qubites változat ugyanezzel a szabállyal (a λ a kiválasztó halmaz nyers P(opt)-ja szerint, "
          "a projekt szabálya): " + "; ".join(txt) + ". A nagyobb becslésű a kar. Ez a KM kontra büntetőtagos kérdést teszi fel 8 qubiten, "
          "és a domain-wall kódolást (védési kérdés) méri.")
        o = cp.get("other_8q_m1", {})
        if "b8_r6" in o:
            w(f"- **Közzététel:** az M1 a 3 példányon a bináris r = 6-ot ({p(o['b8_r6'], 2)}%) a domain-wall r = 4 fölé teszi; "
              "a kart ettől nem cseréltem.")
    w("- **A büntetett minimum** λ = 0,75 γmax-nál mindhárom példányon érvényes (a 40 kiválasztó és teszt példány közül egyen, az 1003-ason nem).")
    w("- **A horgony** a Q1 `twirl|none` ISA-áramköre bitre azonosan (sha256 a Q1 manifestjével ellenőrizve). A Q1-ben, 2026-11-29-én mérve: "
      "nyers 4,54%, érvényes 37,4%.\n")
    w("## Döntési szabályok (előre rögzítve)\n")
    w(f"- **D1 (fő):** a `{a1}` kar 3 példányra átlagolt nyers P(opt)-ja, SE = a binomiális lövészaj (rögzített példányok). "
      "Ha az egyoldali 95%-os alsó határ (átlag − 1,645·SE) > 6,25%: **TELJESÜL**; ha a felső határ < 6,25%: **MEGBUKIK**; különben **NEM DÖNTHETŐ**.")
    w(f"- **D2:** `{a1}` − `{a2}` nyers P(opt), példányonként párosítva, átlag; ugyanez a háromállású szabály 0-hoz.")
    w("- **D3 (leíró, modellellenőrzés):** karonként az átlagos érvényes arány és nyers P(opt) a jósolt sávba esik-e "
      "(sáv ∪ ±1,96 SE). A sáv a `predictions.json` `bands` mezője.")
    w("- **Amit a D1 nem mond:** a 3 példány nem a teszthalmaz mintája, és ideálisan könnyebb az átlagnál. "
      "A teszthalmazra szóló állítás a zajos szimuláció 10 példányos átlagán áll (`kodolas_8q.md`).\n")
    w("## Jóslatok\n")
    w("M1 = a projekt M1 zajmodellje (`hullam2/aer_ablacio`, `fit_M1.json`) a 8. futás kalibrációjával és SPAM-jával, a csomag pontos áramkörein. "
      "FK = a FakeKingston ütemezett zajmodellje. A sáv: M1-paraméterváltozatok (ZZ 6/12 kHz, T1×0,75/×1,67, CZ-hiba ×0,8/×1,25, SX×2; "
      "a 8 qubites karokon az 1013-as példányon számolt eltolással), az FK, a horgonynál a Q1 mért értéke is.\n")
    w("| kar | ideális P(opt) | M1: érvényes | M1: **nyers P(opt)** | M1: utószűrt | FK: nyers | sáv: érvényes | sáv: nyers P(opt) | tervezett SE (nyers) |")
    w("|---|---|---|---|---|---|---|---|---|")
    for a in arms:
        d = cp["arms"][a["arm"]]["mean"]
        fk = p(d["FK"]["p_opt_raw"], 2) if "FK" in d else "–"
        w(f"| `{a['arm']}` | {p(d['ideal']['p_opt_raw'])} | {p(d['M1']['valid'])} | **{p(d['M1']['p_opt_raw'], 2)}** | {p(d['M1']['p_opt_post'])} | {fk} | "
          f"{p(d['band']['valid'][0])}–{p(d['band']['valid'][1])} | {p(d['band']['p_opt_raw'][0], 2)}–{p(d['band']['p_opt_raw'][1], 2)} | "
          f"{p(d['planned_se_raw'], 2)} |")
    w("")
    w("Példányonként (M1 nyers P(opt), %):\n")
    w("| kar | " + " | ".join(str(i) for i in man["instances"]) + " |")
    w("|---|" + "---|" * len(man["instances"]))
    for a in arms:
        pi = cp["arms"][a["arm"]]["per_instance"]
        w(f"| `{a['arm']}` | " + " | ".join(p(pi[str(i)]["M1"]["p_opt_raw"], 2) for i in man["instances"]) + " |")
    w("")
    d1 = cp["arms"][a1]["mean"]
    se = d1["planned_se_raw"]
    w(f"**Mit jósol ez a D1-re:** M1 szerint {p(d1['M1']['p_opt_raw'], 2)}%, a tervezett SE {p(se, 2)} pont, tehát a modell igaza esetén az alsó határ "
      f"kb. {p(d1['M1']['p_opt_raw'] - 1.645 * se, 2)}% (TELJESÜL). A TELJESÜL-höz legalább kb. {p(0.0625 + 1.645 * se, 2)}% mért átlag kell. "
      f"A sáv ({p(d1['band']['p_opt_raw'][0], 2)}–{p(d1['band']['p_opt_raw'][1], 2)}%) csak a paraméterek szórása, a modell szerkezeti hibáját nem tartalmazza.\n")
    w("**Ha a gép úgy tér el az M1-től, mint eddig** (a jelölt kar M1-jóslata a Q1 két karjának mért / jósolt nyers P(opt)-jával skálázva):\n")
    w("| eddigi eltérés | mért / jósolt, példányonként | összevonva | a jelölt skálázva (példányonként) | összevont aránnyal |")
    w("|---|---|---|---|---|")
    for tag, m in cp["miss_scenarios"].items():
        rr = " / ".join(f"{m['ratio_per_instance'][i]:.2f}".replace(".", ",") for i in sorted(m["ratio_per_instance"], key=int))
        pooled = f"{m['ratio_pooled']:.3f}".replace(".", ",")
        w(f"| {tag.replace('|', ' ')} | {rr} | {pooled} | {p(m['cand_scaled_per_instance'], 2)}% | {p(m['cand_scaled_pooled'], 2)}% |")
    w("")
    w("Az út-keverő az egyetlen eddigi, kevesebb CZ-s, új szerkezetű áramkör, amelyen az M1-et a gépen ellenőrizték; ott az érvényes arány "
      "kontrasztjának előjelét is eltévesztette (+2,2 jósolt, −2,8 mért). "
      "Ha a jelölt karon ugyanekkora a hiba, a mért átlag a küszöb körül lesz, és a D1 valószínűleg NEM DÖNTHETŐ. "
      "**A válasz tehát: a központi jóslat szerint igen, de egy már egyszer látott méretű modellhiba ellen nem robusztus.**\n")
    w("## Korlátok\n")
    w("- Az M1-et 12 qubites one-hot KM-áramkörökre illesztették. A 8 qubites áramkör más: általános kétqubites unitérek (KAK, 3 CZ), "
      "W helyett háromállapotú egyenletes kezdés, más útválasztás. A kalibrált skálák átvitele feltevés.")
    w("- A 8 qubites érvényes arány és utószűrt P(opt) nem vethető össze a 12 qubitessel: a teljesen zajos padló 81/256 = 31,6% érvényes, "
      "nyersen 1/256 = 0,39% (12 qubiten 2,0%, illetve 0,02%), és a bitfordítás egy regiszterben gyakran érvényes, de rossz állapotot ad. "
      "Kódolások között csak a nyers P(opt) hasonlítható.")
    w("- Egy nap, egy gyűrű, 3 példány; az SE csak lövészaj.")
    w("- A 6,25% fölötti nyers P(opt) sem klasszikus előny: az 1-opt lokális keresés egy újraindítása 35,8%-ot ad.")
    return "\n".join(L) + "\n"
