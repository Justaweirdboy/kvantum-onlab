"""A 2026-11-18 18:22-kor rögzített zajmodell-jóslatok próbája a v3 csomag 2026-11-19 00:45-ös, változatlan
megismételt futásán (results_v3/hw/runs/submit_20261119_004507). Csak helyi számolás, semmit nem küld be.

Ez NEM a tervezett 2. futás. A megismételt csomag a J1 kihagyott konfigurációi közül hármat tartalmaz
(KM r = 4, fordított előjel r = 3, gamma = 0 r = 1); a KM r = 1, 2, 6 hiányzik belőle. A két próba a predictions.md
„Mi cáfolná a modellt” részének szabályával fut, változtatás nélkül:
  D (napok közti): a fit_run1.json-ban 18:22-kor rögzített intervallumok a 11-19-i mért értékekkel;
  S (szerkezeti): ugyanaz az illesztési protokoll (d2d_noise_model.fit_and_check) a 11-19-i job saját adatain.
Kimenet: proba_20261119.json, proba_20261119.md.

    python results_hw2/proba_20261119.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import d2d_noise_model as NM  # noqa: E402  (szálkorlát az importkor)

REPEAT = os.path.join(ROOT, "results_v3", "hw", "runs", "submit_20261119_004507")
REPEAT_JOBS = {"dd_off": "dbv3h1782tmc73dubp30", "dd_on": "dbv3h0nf8rhs73bn7tj0"}
LABEL = {"cp_seq": "KM", "wrong_cp_seq": "fordított előjel", "gamma0_cp_seq": "γ = 0", "w_only": "csak W", "pen": "büntetőtagos"}
ROLE = {"fitted": "illesztett", "held-out": "kihagyott", "fitted (valid) / held-out (post)": "érvényes: illesztett, utószűrt: kihagyott",
        "fitted (single point)": "illesztett (egy pont)", "out-of-model extrapolation": "modellen kívül"}
PARAMS = {"M1": ("A", "e_leak", "e_in"), "M2": ("A", "e_nc", "e_c", "e_loc")}


def pct(x, d=1):
    return f"{100 * x:.{d}f}".replace(".", ",")


def main():
    NM.set_low_priority()
    run1_sub = NM.load_json(os.path.join(NM.RUN1, "submission.json"))
    rep_sub = NM.load_json(os.path.join(REPEAT, "submission.json"))
    cz1 = {t["name"]: t["cz"] for t in run1_sub["transpile"]}
    cz2 = {t["name"]: t["cz"] for t in rep_sub["transpile"]}
    frozen_path = os.path.join(HERE, "fit_run1.json")
    frozen = NM.load_json(frozen_path)
    pred_sha = NM.sha256_file(os.path.join(HERE, "predictions.json"))
    NM.RUN1, NM.RUN1_JOBS = REPEAT, REPEAT_JOBS
    rows = NM.run1_rows()
    meta = NM.load_package_meta()
    ideal = NM.Ideal(meta)
    out = dict(repeat_run=os.path.relpath(REPEAT, ROOT), jobs=REPEAT_JOBS, cz_identical_to_run1=cz1 == cz2,
               frozen_fit=dict(path="results_hw2/fit_run1.json", created_utc=frozen["created_utc"], sha256=NM.sha256_file(frozen_path)),
               predictions_sha256=pred_sha, runs={})
    for tag in ("dd_off", "dd_on"):
        obs = NM.build_obs(meta, rows[tag])
        meas = {k: NM.measured_group(v) for k, v in obs.items()}
        d_rows = []
        for row in frozen["runs"][tag]["checks"]:
            k = (row["config"], row["r"])
            if k not in meas:
                continue
            e = dict(model=row["model"], config=row["config"], r=row["r"], role=row["role"])
            for q in NM.QUANT:
                m = meas[k][q]
                e[q] = dict(measured=m, run1=row[q]["measured"], pred=row[q]["pred"], lo=row[q]["lo"], hi=row[q]["hi"],
                            inside=bool(row[q]["lo"] <= m <= row[q]["hi"]))
            d_rows.append(e)
        res = NM.fit_and_check(meta, rows[tag], ideal)          # n_boot = N_BOOT, ahogy a compare_hw2.py is hívja
        res300 = NM.fit_and_check(meta, rows[tag], ideal, n_boot=300)   # a fit_run1.json bootstrap-mérete, ellenőrzésnek
        out["runs"][tag] = dict(
            D=dict(rows=d_rows, verdict={m: NM.held_out_verdict(d_rows, m) for m in ("M1", "M2")}),
            S=dict(rows=res["checks"], verdict={m: NM.held_out_verdict(res["checks"], m) for m in ("M1", "M2")},
                   verdict_nboot300={m: NM.held_out_verdict(res300["checks"], m) for m in ("M1", "M2")},
                   params={m: v["summary"] for m, v in res["params"].items()}),
            run1_params={m: v["summary"] for m, v in frozen["runs"][tag]["params"].items()})
    NM.save_json(os.path.join(HERE, "proba_20261119.json"), out)
    write_md(out)


def write_md(out):
    L = []
    A = L.append
    A("# A rögzített jóslatok próbája a 2026-11-19-i megismételt futáson")
    A("")
    A(f"- **Mit vetek össze:** a `fit_run1.json` intervallumait (készült {out['frozen_fit']['created_utc']}, SHA-256 "
      f"`{out['frozen_fit']['sha256'][:16]}…`) a v3 csomag 2026-11-19 00:45-kor indított, változatlan megismétlésével "
      f"(`{out['repeat_run'].replace(os.sep, '/')}`). A jóslatok a futás előtt kb. 6,5 órával készültek.")
    A(f"- **Ugyanazok az áramkörök:** a CZ-számok áramkörönként azonosak az első futáséval: {'igen' if out['cz_identical_to_run1'] else 'NEM'}. "
      "Ugyanaz az 5 példány, gyűrű és mintaszám (2048).")
    A("- **Ez nem a tervezett 2. futás.** A J1 hat kihagyott konfigurációjából csak három van benne (KM r = 4, fordított előjel r = 3, "
      "γ = 0 r = 1), ezért M1-nél 6, M2-nél 5 pár jut a próbára a tervezett 12, illetve 11 helyett. A szabály ugyanaz: "
      f"**a modell megbukik, ha {NM.MAX_OUTSIDE}-nél több pár esik a 95%-os intervallumon kívülre.**")
    A("- **Az M2-t az első futás ismeretében írtuk fel,** de a 11-19-i adat előtt. A 11-19-i futás összefoglaló számait a kiértékelés "
      "előtt már láttam; a szabály és az intervallumok ettől függetlenül rögzítve voltak, mindent közlök.")
    A("")
    A("## Eredmény")
    A("")
    A("| Job | Próba | M1: kint / összes | M2: kint / összes |")
    A("|---|---|---|---|")
    for tag, nm in (("dd_off", "DD nélkül"), ("dd_on", "DD-vel (XpXm)")):
        for t, tn in (("D", "D, napok közti (rögzített számok)"), ("S", "S, szerkezeti (újraillesztés a 11-19-i adaton)")):
            v = out["runs"][tag][t]["verdict"]
            cells = [f"{v[m]['n_outside']} / {v[m]['n_compared']}{' **bukik**' if v[m]['falsified'] else ' átmegy'}" for m in ("M1", "M2")]
            A(f"| {nm} | {tn} | {cells[0]} | {cells[1]} |")
    A("")
    A(f"Az S-próba bootstrapja {NM.N_BOOT} húzás, ahogy a `compare_hw2.py` is számolja. 300 húzással (a `fit_run1.json` mérete): "
      + "; ".join(f"{nm}: " + ", ".join(f"{m} {out['runs'][tag]['S']['verdict_nboot300'][m]['n_outside']} / {out['runs'][tag]['S']['verdict_nboot300'][m]['n_compared']}"
                                       for m in ("M1", "M2")) for tag, nm in (("dd_off", "DD nélkül"), ("dd_on", "DD-vel"))) + ".")
    A("")
    A("**Olvasat a rögzített szabály szerint:**")
    A("- **D bukik, S átmegy (M2):** a **paraméterek** változtak a két kalibráció között, a modell alakja megmaradt. "
      "DD nélkül az M2 D-próbája 3/5-tel bukik, DD-vel 2/5-tel épp átmegy; az S-próba mindkét jobon átmegy (1/5 és 0/5).")
    A("- **M1:** DD nélkül mindkét próbán bukik, ugyanazon a két áramkörön, mint az első futáson (γ = 0 érvényes aránya, fordított előjel). "
      "Ez az alak hibája, nem a drifté.")
    dv = [100 * (e["valid"]["measured"] - e["valid"]["run1"]) for tag in out["runs"] for e in out["runs"][tag]["D"]["rows"] if e["model"] in ("M1", "PEN")]
    lo_dv, hi_dv = (f"{x:.1f}".replace(".", ",") for x in (min(dv), max(dv)))
    A(f"- **Az érvényes arány minden konfigurációnál és mindkét jobban nagyobb volt, mint 18-án,** {lo_dv}–{hi_dv} százalékponttal "
      "(a csak W-s, 40 CZ-s áramkörnél is), vagyis a gép egészében jobb volt. Ezt a napok közti intervallumok nem tartalmazzák, "
      "ezért esik kívülre az illesztett konfigurációk (KM r = 3, csak W) érvényes aránya is.")
    A("")
    for tag, nm in (("dd_off", "DD nélkül"), ("dd_on", "DD-vel (XpXm)")):
        A(f"### D-próba, {nm}")
        A("")
        A("Mért (11-19) / jósolt [95%] , %-ban; az első futás mért értéke zárójelben. **KINT** = az intervallumon kívül.")
        A("")
        A("| Modell | Konfiguráció | Szerep | Érvényes | P(opt) utószűrve |")
        A("|---|---|---|---|---|")
        for e in out["runs"][tag]["D"]["rows"]:
            cells = []
            for q, dg in (("valid", 1), ("post", 2)):
                c = e[q]
                cells.append(f"{pct(c['measured'], dg)} / {pct(c['pred'], dg)} [{pct(c['lo'], dg)}; {pct(c['hi'], dg)}] ({pct(c['run1'], dg)})"
                             + ("" if c["inside"] else " **KINT**"))
            A(f"| {e['model']} | {LABEL.get(e['config'], e['config'])} r = {e['r']} | {ROLE.get(e['role'], e['role'])} | {cells[0]} | {cells[1]} |")
        A("")
        A(f"### S-próba, {nm}: illesztett paraméterek, 18-i és 19-i adatból")
        A("")
        A("| Modell | Paraméter | 2026-11-18 [95%] | 2026-11-19 [95%] |")
        A("|---|---|---|---|")
        for m, ps in PARAMS.items():
            p1, p2 = out["runs"][tag]["run1_params"][m], out["runs"][tag]["S"]["params"][m]
            for p in ps:
                f = (lambda s: f"{s['value']:.3f} [{s['lo']:.3f}; {s['hi']:.3f}]") if p == "A" else \
                    (lambda s: f"{100 * s['value']:.3f} [{100 * s['lo']:.3f}; {100 * s['hi']:.3f}] %/CZ")
                A(f"| {m} | {p} | {f(p1[p])} | {f(p2[p])} |".replace(".", ","))
        A("")
        v = out["runs"][tag]["S"]["verdict"]
        A("S-próba, kint lévő párok: " + "; ".join(f"{m}: {', '.join(f'{LABEL.get(c, c)} r = {r} ({q})' for c, r, q in v[m]['outside']) or 'nincs'}"
                                                  for m in ("M1", "M2")))
        A("")
    A("## Mit jelent a tervezett 2. futásra")
    A("")
    A("- **A D-próba ott is valószínűleg elbukik,** ha a kalibráció ennyit mozdul. A döntő az **S-próba**: az a 2. futás saját adataira "
      "illeszt, így a napi drift nem számít bele.")
    A("- **Az S-próba itt csak három kihagyott konfiguráción futott.** A 2. futás mélység-sorozata (KM r = 1, 2, 6) adja az igazi próbát, "
      "mert ott a CZ-szám 147 és 807 között változik, és ezeket a mélységeket egyik illesztés sem látta.")
    A("- **A jóslatfájlokat nem módosítottam.** Ez a fájl csak hozzáadott kiértékelés.")
    A("")
    with open(os.path.join(HERE, "proba_20261119.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L))


if __name__ == "__main__":
    main()
