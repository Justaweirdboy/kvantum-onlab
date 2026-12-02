"""Cikkhu peldanygenerator (terv3.md, A resz) es futtato.

A cikk (nacfk.txt, 3. es 5. resz) szerint:
- p par a 500 m x 500 m negyzetben, P ~ U(1, 10) W, egy Rayleigh-fading parankent (skala 1, [0, 1000]-ra vagva), ALPHA = 3,5;
- beta_{k,l,j} = P_k f_k^2 / d_{kl}^3,5, minden j csatornara ugyanaz;
- kvantalas: egyenletes (linearis) leképezes 1..5 egeszekre, gamma = 15 minden parra, lambda2 = 16.
A felhasznalokra (a cikk nem adja meg) a projekt alpha-feltevese (terv 3.): a ket irany osszege, ugyanazzal a
fizikaval (felhasznalonkent egy fading), kozos min-max a beta es az alpha nyers ertekein.

Hasznalat (OMP/OPENBLAS/MKL_NUM_THREADS=1):
  python tm_cikk.py --scan                       # szuroaranyok (QAOA nelkul)
  python tm_cikk.py --select-args "--instances" # tm_select a cikkhu generatorral, --out cikkhu
  python tm_cikk.py --select-args "--km --sizes T2_3,L4"
  python tm_cikk.py --lam16 --sizes T2_3,L4     # masodlagos: lambda = 16 a binaris buntetotagos karon
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.dont_write_bytecode = True
import argparse  # noqa: E402
import shlex  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tm_core as C  # noqa: E402

OUT = os.path.join(HERE, "cikkhu")
Q_PAPER = 5
GAMMA_PAPER = 15.0
LAM2_PAPER = 16.0


def make_instance_paper(n, p, m, seed, Q=Q_PAPER):
    rng = np.random.default_rng([seed, n, p, m, 11])
    pts = rng.uniform(0, 500, (p, 2))
    P = rng.uniform(1, 10, p)
    f = np.clip(rng.rayleigh(1.0, p), 0, 1000)                 # egy fading parankent
    pts_u = rng.uniform(0, 500, (n, 2))
    P_u = rng.uniform(1, 10, n)
    f_u = np.clip(rng.rayleigh(1.0, n), 0, 1000)               # egy fading felhasznalonkent
    d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
    off = ~np.eye(p, dtype=bool)
    dd = np.where(off, d, 1.0)
    raw_pair = np.where(off, P[:, None] * f[:, None] ** 2 / dd ** C.ALPHA, 0.0)        # (p, p): k zavarja l-t
    du = np.linalg.norm(pts_u[:, None, :] - pts[None, :, :], axis=2)                   # (n, p)
    raw_up = P_u[:, None] * f_u[:, None] ** 2 / du ** C.ALPHA                          # felhasznalo -> par
    raw_pu = P[:, None] * f[:, None] ** 2 / du.T ** C.ALPHA                            # par -> felhasznalo (p, n)
    allv = np.concatenate([raw_pair[off], raw_up.ravel(), raw_pu.ravel()])
    lo, hi = allv.min(), allv.max()

    def q(raw):
        if hi == lo:
            return np.ones_like(raw)
        return np.rint(1 + (Q - 1) * (raw - lo) / (hi - lo))              # egyenletes (linearis) 1..Q

    b2 = np.where(off, q(np.where(off, raw_pair, lo)), 0.0)
    beta = np.repeat(b2[:, :, None], m, axis=2)
    a2 = q(raw_up) + q(raw_pu).T if n else np.zeros((0, p))
    alpha = np.repeat(np.asarray(a2).reshape(n, p)[:, :, None], m, axis=2)
    gamma = np.full(p, GAMMA_PAPER)
    rp = np.repeat(raw_pair[:, :, None], m, axis=2)
    rup = np.repeat(raw_up[:, :, None], m, axis=2)
    rpu = np.repeat(raw_pu[:, :, None], m, axis=2)
    return dict(n=n, p=p, m=m, seed=seed, alpha=alpha, beta=beta, gamma=gamma, pts=pts, P=P, pts_u=pts_u, P_u=P_u,
                raw_pair=rp, raw_up=rup, raw_pu=rpu, lo=float(lo), hi=float(hi), Q=Q)


P_RAND_PAPER = 0.04          # 0,02 * m! (terv3 A, szuro)


def patch():
    C.make_instance_full = make_instance_paper
    C.P_RAND_MAX = P_RAND_PAPER
    if os.environ.get("TM_CIKK_NOFILTER") == "1":
        C.select_instances_full = select_nofilter


def select_nofilter(n, p, m, n_sel, n_test, max_seeds=20000, size=None):
    """utolagos erzekenyseg (terv3 utan): szuro nelkul, az elso n_sel + n_test seed"""
    out = []
    fl = dict(size=size, n=n, p=p, m=m, seed_first=C.SEED_START, tried=0, kept=0, rej_total=0, filter="nincs (utolagos erzekenyseg)",
              seeds_selection=[], seeds_test=[], greedy_optimal=0, p_rand_gt_004=0, rej_greedy_optimal=0, rej_p_rand=0)
    for seed in range(C.SEED_START, C.SEED_START + n_sel + n_test):
        inst = make_instance_paper(n, p, m, seed)
        st = C.exact_stats_full(inst)
        fl["greedy_optimal"] += int(C.assign_cost_full(inst, C.greedy_assign_full(inst)) == st["opt"])
        fl["p_rand_gt_004"] += int(st["p_rand_feasible"] > P_RAND_PAPER)
        role = "selection" if fl["kept"] < n_sel else "test"
        fl["kept"] += 1
        fl["tried"] += 1
        fl["seeds_" + role].append(seed)
        out.append(C.inst_to_json(inst, st, role, size))
    fl["seed_last"] = C.SEED_START + n_sel + n_test - 1
    fl["complete"] = True
    return out, fl


def scan(sizes, n_seeds):
    patch()
    for key in sizes:
        n, p = C.SIZES[key]
        t0 = time.time()
        tried = kept = rg = rp = 0
        npr = []
        q1 = []
        for s in range(C.SEED_START, C.SEED_START + n_seeds):
            inst = make_instance_paper(n, p, C.M2, s)
            st = C.exact_stats_full(inst)
            gc = C.assign_cost_full(inst, C.greedy_assign_full(inst))
            r1, r2 = bool(gc == st["opt"]), bool(st["p_rand_feasible"] > C.P_RAND_MAX)
            tried += 1
            rg += r1
            rp += r2
            kept += not (r1 or r2)
            npr.append(st["p_rand_feasible"])
            b = inst["beta"][:, :, 0][~np.eye(p, dtype=bool)]
            q1.append(float(np.mean(b == 1)))
        print(f"{key}: tried {tried}, kept {kept} ({kept/tried:.1%}), rej greedy-opt {rg}, rej p_rand {rp}; "
              f"min p_rand {min(npr):.4f}, median {np.median(npr):.4f}; share beta==1 {np.mean(q1):.2f} [{time.time()-t0:.0f}s]",
              flush=True)


def lam16(out, sizes, rs=(1, 2, 3, 4, 5, 6)):
    """masodlagos (terv3 A): d lambda = 16 (= gmax+1, mert gamma = 15) a sel_penbin per_lambda['gmax+1'] rampajaval"""
    patch()
    import tm_select as S
    sel = C.load_json(os.path.join(out, "sel_penbin.json"))["entries"]
    ev = S.Rows(os.path.join(out, "eval_penbin16.json"), dict(method="terv3 A masodlagos: d, lambda = 16 (gmax+1)"))
    for size in sizes:
        t0 = time.time()
        for inst, st in C.get_set(out, size, "test", 30):
            assert float(np.max(inst["gamma"])) == GAMMA_PAPER
            base = C.BinBase(inst)
            ev.add(S.r0_rows(size, inst["seed"], st, "d16", base.nq))
            sim = base.sim(LAM2_PAPER, st)
            for r in rs:
                if ev.has(dict(size=size, seed=inst["seed"], arm="d16", r=r)):
                    continue
                e = sel[f"{size}|{r}"]["per_lambda"]["gmax+1"]
                met = sim.metrics(sim.probs(C.ramp(e["dg"], e["db"], r)))
                ev.add(S.mrow(size, inst["seed"], "d16", r, met, dg=e["dg"], db=e["db"], lam="16"))
            ev.flush()
        C.tlog(f"(d16) {size} done [{time.time()-t0:.0f}s]")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--n-seeds", type=int, default=2000)
    ap.add_argument("--sizes", default="T2_3,T2_4,T4_4,L4,L5,L6")
    ap.add_argument("--select-args", default=None)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--lam16", action="store_true")
    a = ap.parse_args()
    if a.scan:
        return scan(a.sizes.split(","), a.n_seeds)
    if a.lam16:
        return lam16(a.out, a.sizes.split(","))
    if a.select_args is not None:
        patch()
        import tm_select as S
        sys.argv = ["tm_select.py"] + shlex.split(a.select_args) + ["--out", a.out]
        return S.main()


if __name__ == "__main__":
    main()
