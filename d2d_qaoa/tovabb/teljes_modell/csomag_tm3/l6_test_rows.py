"""tm3: L(6) tesztsorok (terv2 2. pont, a valasztott karok a 30 tesztpeldanyon) peldany-reszekre bontva, parhuzamos futtatashoz.

Ugyanaz a fuggveny (tm_noisy2.one) es ugyanaz a sorformatum, mint a tm_noisy2 --test / --prefill; a sorok determinisztikusak.
  python l6_test_rows.py FAM LAM R k K      (LAM: '-' ha nincs)  ->  ..\\noisy2\\part_L6_tm3_T{FAM}{R}_{k}.json
"""
import os
import sys

for _v in ("AER_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
TM = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, TM)
os.chdir(TM)
import tm_core as C  # noqa: E402
import tm_noisy2 as T  # noqa: E402


def main():
    fam, lam, r, k, K = sys.argv[1], (None if sys.argv[2] == "-" else sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    path = T.part_path("L6", f"tm3_T{fam}{r}_{k}")
    d = C.load_json(path) if os.path.exists(path) else T.new_doc(f"tm3 L6 tesztsorok {fam} {lam} r={r}, resz {k}/{K}")
    done = {T.rkey(x) for x in d["rows"]}
    P = T.N8.m1_params()
    for inst, st in C.get_set(T.OUT, "L6", "test", 30)[k::K]:
        if ("L6", fam, lam, r, inst["seed"], "test") in done:
            continue
        row = T.one("L6", fam, lam, r, inst, st, P, "test")
        d["rows"].append(row)
        C.save_json(path, d)
        T.tlog(f"L6 {fam} {lam or '-'} r={r} i{inst['seed']} test cz={row['cz']} raw={row['p_opt_raw']:.4f} ideal={row['ideal_p_opt']:.4f} sim={row['sim_s']:.1f}s")
    T.tlog(f"l6_test_rows {fam} {lam} r={r} part {k}/{K} done")


if __name__ == "__main__":
    main()
