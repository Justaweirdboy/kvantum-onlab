"""A harmadik futás csomagja (results_hw3/hw/), a második futás csomagjából. Csak helyi művelet, nem küld be semmit.

A logikai áramkörök (qpy/) és a futtató ugyanazok, mint a results_hw2/hw/-ban. Új a jobok listája a package_meta.json-ban:
  J4_ref12      KM r = 3 és csak W, 5-5 példány, twirling BE, DD ki: a napi drift referenciája. Ezt küldjük be előbb.
  J4_notwirl12  a J1_main12 mind az 57 áramköre (KM r = 1, 2, 3, 4, 6, büntetőtagos, kontrollok, SPAM, W + várakozás),
                twirling KI, DD ki.

    python results_hw3/build_hw3_package.py
"""
import json
import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "results_hw2", "hw")
DST = os.path.join(HERE, "hw")


def main():
    os.makedirs(DST, exist_ok=True)
    if os.path.isdir(os.path.join(DST, "qpy")):
        shutil.rmtree(os.path.join(DST, "qpy"))
    shutil.copytree(os.path.join(SRC, "qpy"), os.path.join(DST, "qpy"))
    shutil.copyfile(os.path.join(SRC, "run_ibm_hw2.py"), os.path.join(DST, "run_ibm_hw3.py"))
    with open(os.path.join(SRC, "package_meta.json"), encoding="utf-8") as f:
        meta = json.load(f)
    j1 = next(a for a in meta["jobs"] if a["arm"] == "J1_main12")
    ref_names = [n for n in j1["circuits"] if meta["circuits"][n]["config"] in ("cp_seq", "w_only")
                 and meta["circuits"][n]["r"] in (3, 0) and meta["circuits"][n]["kind"] == "qaoa"]
    ref_names = [n for n in ref_names if (meta["circuits"][n]["config"], meta["circuits"][n]["r"]) in (("cp_seq", 3), ("w_only", 0))]
    assert len(ref_names) == 10, ref_names
    meta["jobs"] = [
        dict(arm="J4_ref12", region="ring12", shots=2048, options=dict(dd=False, dd_sequence=None, twirling=True), circuits=ref_names,
             purpose="drift reference (twirling on, no DD): KM r=3 and W-only, same circuits as in J1_main12 of run 2"),
        dict(arm="J4_notwirl12", region="ring12", shots=2048, options=dict(dd=False, dd_sequence=None, twirling=False),
             circuits=list(j1["circuits"]), purpose="the J1_main12 depth series of run 2 without twirling"),
    ]
    meta["derived_from"] = "results_hw2/hw/package_meta.json (run 2); only the job list differs"
    with open(os.path.join(DST, "package_meta.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=1)
    print("kész:", DST, "| karok:", [(a["arm"], len(a["circuits"])) for a in meta["jobs"]])


if __name__ == "__main__":
    main()
