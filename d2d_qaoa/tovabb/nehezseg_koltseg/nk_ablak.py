"""3. resz [spekulativ]: mi fer 1 ms-ba. Egyszalu idomeres (k ismetles minimuma), kimenet: ablak.json.

  - a projekt Python-kodja: d2d_v2.local_search (+ d2d_qaoa.assign_cost), indulasonkent; egy assign_cost hivas;
  - vektorizalt numpy: nk_common.one_opt, kotegmeret b in {1, 16, 64, 256, 1024}; kiertekelesenkenti amortizalt ido.
Peldanyok: hard (p = 4, 6, 8, 12) es hardx (p = 16, 24, 32, 40), meretenkent 3; a kiertekelesszam a vektoros 1-opt-bol
(az onteszt szerint ugyanaz a palya, mint a local_search-e).
"""
import time

import numpy as np
import psutil

import nk_common as K
import d2d_qaoa as D
import d2d_v2 as V

PS = [4, 6, 8, 12, 16, 24, 32, 40]
BATCH = [1, 16, 64, 256, 1024]
OUT = K.HERE + "/ablak.json"


def tmin(fn, k):
    best = np.inf
    for _ in range(k):
        t0 = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - t0)
    return best


def main():
    rows = []
    load0 = psutil.cpu_percent(interval=2.0)
    for p in PS:
        for i in range(3):
            inst = K.inst_hard(p, i) if p <= 12 else K.inst_hardx(p, i)
            pinst = dict(p=p, m=K.M, beta=inst["beta"], gamma=inst["gamma"])
            rng = np.random.default_rng([p, i, 31])
            n_proj = 20 if p <= 12 else 3
            A0 = rng.integers(0, K.S, (max(BATCH), p))
            _, st, ev = K.one_opt(inst, A0)
            ev_mean = float(ev.mean())
            ev_proj = float(ev[:n_proj].mean())
            # projekt-kod
            t_proj = tmin(lambda: [V.local_search(pinst, list(A0[j])) for j in range(n_proj)], 3 if p <= 24 else 2) / n_proj
            a = list(A0[0])
            n_c = 2000 if p <= 12 else 200
            t_cost = tmin(lambda: [D.assign_cost(pinst, a) for _ in range(n_c)], 5) / n_c
            # vektoros
            tb = {}
            for b in BATCH:
                reps = 7 if b <= 64 else 3
                tb[b] = tmin(lambda: K.one_opt(inst, A0[:b]), reps)
            ev_b = {b: float(ev[:b].sum()) for b in BATCH}
            row = dict(p=p, i=i, name=inst["name"], evals_per_start=ev_mean, evals_per_start_proj=ev_proj,
                       t_start_proj=t_proj, t_eval_proj=t_proj / ev_proj, t_assign_cost=t_cost,
                       t_batch={str(b): tb[b] for b in BATCH},
                       t_start_vec={str(b): tb[b] / b for b in BATCH},
                       t_eval_vec={str(b): tb[b] / ev_b[b] for b in BATCH},
                       starts_in_1ms_vec=max(b * int(1e-3 // tb[b]) for b in BATCH),
                       starts_in_1ms_proj=int(1e-3 // t_proj))
            rows.append(row)
            K.log(f"{inst['name']}: projekt {t_proj * 1e3:.3f} ms/indulas ({ev_proj:.0f} kiert.), assign_cost {t_cost * 1e6:.1f} us | "
                  f"vektoros b=1 {tb[1] * 1e3:.3f} ms, b=1024 {tb[1024] / 1024 * 1e6:.1f} us/indulas | 1 ms-ba: vekt {row['starts_in_1ms_vec']}, projekt {row['starts_in_1ms_proj']}")
    load1 = psutil.cpu_percent(interval=2.0)
    K.save_json(OUT, dict(meta=dict(load_start=load0, load_end=load1, method="k ismetles minimuma, perf_counter, BLAS 1 szal",
                                    t_shot_ms=[0.292, 0.344], t_shot_src="hullam1/merokeret/merokeret.md (elszamolt QPU-ido / loves)"),
                          rows=rows))


if __name__ == "__main__":
    main()
