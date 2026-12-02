"""tm4: T(2,5) hangolasa a terv2 2. szabalyaval, a kozos fajlok erintese nelkul (monkeypatch, 2026-12-01).

Minden kimenet ebbe a mappaba (csomag_tm4/hangolas/) kerul: instances.json (T2_5 kivalaszto + teszt), sel_km.json, sel_penbin.json,
eval_*.json, noisy2/ (layouts.json, ramps_extra.json, isa/, part_*.json, noisy2.log), noisy2_T2_5.json.
A kozos tm_core / tm_select / tm_noisy / tm_noisy2 fuggvenyeit valtozatlanul hivja; csak modul-szintu valtozokat allit at
(C.SIZES += T2_5; N2.OUT/ND/ISA/LOGF ide; N2.MODELS += T2_5; a rampa-tablak a kozos + az itteni bejegyzesek uniojabol).
  python tm4_t25.py --instances
  python tm4_t25.py --km | --pen
  python tm4_t25.py --noisy <tm_noisy2 argumentumok, pl. --model T2_5 --prefill 'c:-:1,2' --part A>
"""
import sys

sys.dont_write_bytecode = True
import os  # noqa: E402

for _v in ("AER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
TM = os.path.abspath(os.path.join(HERE, "..", ".."))          # teljes_modell/
sys.path.insert(0, TM)

import tm_core as C  # noqa: E402

C.SIZES["T2_5"] = (2, 5)


def patch_noisy2():
    import tm_noisy as TN
    import tm_noisy2 as N2
    N2.OUT = HERE
    N2.ND = os.path.join(HERE, "noisy2")
    N2.ISA = os.path.join(N2.ND, "isa")
    N2.LOGF = os.path.join(N2.ND, "noisy2.log")
    if "T2_5" not in N2.MODELS:
        N2.MODELS.append("T2_5")
    km = dict(C.load_json(os.path.join(TM, "sel_km.json"))["entries"])
    pb = dict(C.load_json(os.path.join(TM, "sel_penbin.json"))["entries"])
    for path, dst in ((os.path.join(HERE, "sel_km.json"), km), (os.path.join(HERE, "sel_penbin.json"), pb)):
        for k, v in C.load_json(path)["entries"].items():
            assert k.startswith("T2_5|"), k
            dst[k] = v
    TN._T["s"] = (km, pb)
    os.makedirs(N2.ISA, exist_ok=True)
    return N2


def main():
    a = sys.argv[1:]
    if a and a[0] == "--instances":
        d = C.ensure_instances(HERE, ["T2_5"])
        print([f for f in d["filter_log"] if f["size"] == "T2_5"])
        return
    if a and a[0] in ("--km", "--pen"):
        import tm_select as S
        cfg = S.Cfg(out=HERE)
        (S.stage_km if a[0] == "--km" else S.stage_penbin)(cfg, ["T2_5"])
        return
    if a and a[0] == "--noisy":
        N2 = patch_noisy2()
        sys.argv = [sys.argv[0]] + a[1:]
        N2.main()
        return
    print(__doc__)


if __name__ == "__main__":
    main()
