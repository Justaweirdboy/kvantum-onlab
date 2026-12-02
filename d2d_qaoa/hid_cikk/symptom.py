"""A cikk m = 1-es tunete (D-Wave p <= 6-ig optimalis, utana foloslegesen elutasit parokat, kenyszersertes nelkul):
visszaadja-e a statikus zajmodell, es milyen sigma mellett? Kvantalatlan (F2) es kvantalt (F1) cikk-peldanyok,
m = 1, p = 2..19.

OH(lambda = 16) itt az ERVENYES allapotokra szoritva (a teljes 2^(2p) ter p > 10-en nem szamolhato vegig): kozelites,
amely sigma << a buntetesi res (normalt egysegben ~1) mellett pontos. p <= 10-en a teljes leszamolassal
(static_results.json) osszevetem. KO es DW (m = 1-en binaris kodolas, minden allapot ervenyes) pontos.

    python symptom.py --workers 3       # -> symptom.json
"""
import argparse
import multiprocessing as mp
import os
import time

import numpy as np

import hc_core as H

OUT = os.path.join(H.HERE, "symptom.json")
PS = list(range(2, 20))


def oh_valid(inst, lam):
    f = H.form_oh(inst, lam)
    g = H.Form("ko", inst, f.const, f.h, f.J, strength=lam, label=f"OHerv lam={lam:g}")
    return H._attach_A(g)


def run(args):
    fam, p, sd = args
    H.set_low_priority()
    t0 = time.time()
    inst = H.paper_instance(p, 1, sd, quantised=(fam == "F1"))
    A, c = H.exact_costs(inst)
    opt = float(c.min())
    oa = A[int(np.argmin(c))]
    sig = H.SIG_RAW if fam == "F2" else H.SIG_STD
    nd = 200 if p <= 12 else 100
    res = []
    for name, f in (("OH16", oh_valid(inst, H.PAPER_LAMBDA)), ("KO", H.form_ko(inst)), ("DW", H.form_dw(inst, float(inst["gamma"].max())))):
        rng = np.random.default_rng(H.seed_of("symptom", fam, p, sd, name))
        r = H.scan(f, c, opt, oa, sig, nd, rng, qbits=[4, 8, 12])
        r["name"] = name
        res.append(r)
    return f"{fam}|{p}|{sd}", dict(fam=fam, p=p, seed=sd, opt=opt, refused_in_opt=int((oa == 1).sum()), forms=res,
                                   wall_s=time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    data = H.load_json(OUT, {})
    tasks = []
    for fam in ("F2", "F1"):
        for p in PS:
            seeds = H.TEST_SEEDS if p <= 12 else H.TEST_SEEDS[:10]
            for sd in seeds:
                if f"{fam}|{p}|{sd}" not in data:
                    tasks.append((fam, p, sd))
    tasks.sort(key=lambda t: -t[1])
    print(len(tasks), "feladat", flush=True)
    t0 = time.time()
    with mp.Pool(a.workers, initializer=H.set_low_priority) as pool:
        for i, (k, r) in enumerate(pool.imap_unordered(run, tasks)):
            data[k] = r
            if i % 10 == 0:
                H.save_json(OUT, data)
            print(f"[{time.time() - t0:6.0f} s] {i + 1}/{len(tasks)} {k} {r['wall_s']:.0f} s", flush=True)
    H.save_json(OUT, data)
    print("kesz", flush=True)


if __name__ == "__main__":
    main()
