"""A ket parhuzamos pontos p = 12 folyamat (r = 64 es r = 12, 32) ugyanabba a part1_exact_p12.json-ba ir, mindketto ures
allapotbol indult: az utolso mentes eldobna a masik melysegeit. Ez a figyelo 20 s-enkent egyesiti a melysegeket, es ha
hianyzik valami, visszairja az unioval. Kilep, ha a 12, 32, 64 mind megvan (ekkor mar egyik folyamat sem ir a fajlba)."""
import json, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.join(HERE, "part1_exact_p12.json")
merged = None
while True:
    try:
        d = json.load(open(F, encoding="utf-8"))
    except Exception:
        time.sleep(20); continue
    if merged is None:
        merged = d
    else:
        for k, v in d["depth"].items():
            merged["depth"].setdefault(k, v)
        merged["meta"].update(d["meta"])
    if set(merged["depth"]) - set(d["depth"]):
        tmp = F + ".merge.tmp"
        json.dump(merged, open(tmp, "w", encoding="utf-8")); os.replace(tmp, F)
        print(time.strftime("%H:%M:%S"), "visszairva:", sorted(merged["depth"], key=int), flush=True)
    if {"12", "32", "64"} <= set(merged["depth"]):
        print(time.strftime("%H:%M:%S"), "KESZ", sorted(merged["depth"], key=int), flush=True)
        break
    time.sleep(20)
