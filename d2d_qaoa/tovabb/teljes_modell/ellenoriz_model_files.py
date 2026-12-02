"""A csomagok jóslataiban rögzített model_files hash-ek ellenőrzése (2026-12-01).

Minden predictions_*.json-ra (kodolas_8q és teljes_modell alatt), amelyben van model_files:
- a rögzített hash-t összeveti az élő fájléval;
- eltérésnél megkeresi a tm1_modellfajlok_pillanatkep mappában az azonos hash-ű pillanatképet,
  és ellenőrzi, hogy az élő fájl csak bővítés-e (tm_noisy2.py: csak a MODELS sor; layouts.json: a régi kulcsok változatlanok).
Kilépési kód: 0, ha minden egyezik vagy pillanatképpel igazolt; 1 egyébként.
  python ellenoriz_model_files.py
"""
import glob
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOVABB = os.path.dirname(HERE)
ROOTS = (TOVABB, os.path.dirname(TOVABB))          # kodolas_8q/, teljes_modell/ -> tovabb; hullam2/ -> d2d_qaoa
SNAP = os.path.join(HERE, "tm1_modellfajlok_pillanatkep")


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def resolve(rel):
    for r in ROOTS:
        p = os.path.join(r, rel)
        if os.path.exists(p):
            return p
    return None


def snapshots():
    out = {}
    for p in glob.glob(os.path.join(SNAP, "*.tm1kori")):
        out[sha(p)] = p
    return out


def additive(rel, live, snap):
    """(igaz/hamis, indoklas): az elo fajl a pillanatkep tiszta bovitese-e"""
    if rel.endswith("tm_noisy2.py"):
        a = open(snap, "rb").read().split(b"\n")
        b = open(live, "rb").read().split(b"\n")
        diff = [i for i in range(max(len(a), len(b))) if i >= len(a) or i >= len(b) or a[i] != b[i]]
        ok = (len(a) == len(b) and len(diff) == 1 and a[diff[0]] == b'MODELS = ["T2_3", "T2_4", "T4_4"]'
              and b[diff[0]].startswith(b'MODELS = ["T2_3", "T2_4", "T4_4", "L6"]'))
        return ok, f"elteres sorok: {[i + 1 for i in diff]} (csak a MODELS += L6 megengedett)"
    if rel.endswith("layouts.json"):
        a = json.load(open(snap, encoding="utf-8"))
        b = json.load(open(live, encoding="utf-8"))
        same = all(b.get(k) == v for k, v in a.items())
        return same, f"regi kulcsok valtozatlanok: {same}; uj kulcsok: {sorted(set(b) - set(a))}"
    return False, "nincs bovitesi szabaly ehhez a fajlhoz"


def main():
    snaps = snapshots()
    bad = 0
    files = sorted(glob.glob(os.path.join(TOVABB, "kodolas_8q", "**", "predictions_*.json"), recursive=True)
                   + glob.glob(os.path.join(HERE, "**", "predictions_*.json"), recursive=True))
    for pj in files:
        try:
            mf = json.load(open(pj, encoding="utf-8")).get("model_files")
        except Exception as e:                       # noqa: BLE001
            print(f"HIBA {pj}: {e}")
            bad += 1
            continue
        if not mf:
            continue
        rows = []
        for rel, want in mf.items():
            live = resolve(rel)
            got = sha(live) if live else None
            if got == want:
                continue
            snap = snaps.get(want)
            if live and snap:
                ok, why = additive(rel, live, snap)
                rows.append(("OK-pillanatkep" if ok else "ELTER", rel, f"rogzitett {want[:8]} = {os.path.basename(snap)}; elo {got[:8]}; {why}"))
                bad += not ok
            else:
                rows.append(("ELTER", rel, f"rogzitett {want[:8]}, elo {(got or 'hianyzik')[:8]}, pillanatkep nincs"))
                bad += 1
        name = os.path.relpath(pj, TOVABB)
        print(f"{name}: {len(mf)} fajl, {len(mf) - len(rows)} egyezik az elo fajllal")
        for st, rel, why in rows:
            print(f"   {st:15s} {rel}: {why}")
    print("EREDMENY:", "rendben" if bad == 0 else f"{bad} megmagyarazatlan elteres")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
