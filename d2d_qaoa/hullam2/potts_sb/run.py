"""Futtatas: python -B run.py <modszer> [...]   modszer: sa_bit sa_reg sa_reg3 bsb potts dw_sa dw_bsb
Mintavevonkent (lambda, K) a 10 kivalaszto peldanyon racsot hangol (nyers P(opt) szerint es utoszurt P(opt|ervenyes) szerint kulon),
majd a 30 tesztpeldanyon ertekel. Kimenet: out/<modszer>.json (folytathato)."""
import itertools
import json
import sys
import time

import numpy as np

import core as C
from core import *

OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)
NS_SEL, NS_TEST = 3000, 6000


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def sa_grid():
    return [dict(t0=a, t1=b) for a in (0.2, 0.5, 1.0, 2.0, 4.0) for b in (0.02, 0.05, 0.1, 0.2, 0.5) if b <= a]


def bsb_grid():
    return [dict(dt=a, c0=b, aend=c, q=d) for a in (0.1, 0.2, 0.4, 0.7, 1.0, 1.5) for b in (0.25, 0.5, 1.0, 2.0)
            for c in (0.7, 1.0, 1.3) for d in (1, 2)]


def potts_grid():
    return [dict(dt=a, ks=b, sig=c) for a in (0.1, 0.25, 0.5, 1.0) for b in (0.5, 1.0, 2.0, 4.0) for c in (0.0, 0.2, 0.5, 1.0)]


class Ev:
    """Peldany-szintu kiertekelo; a lambda-fuggo eloszamitasokat gyorsitotarazza."""

    def __init__(self, name):
        self.name, self.cache = name, {}
        self.lam_dep = name in ("sa_bit", "bsb", "dw_sa", "dw_bsb")
        self.grid = {"sa_bit": sa_grid, "sa_reg": sa_grid, "sa_reg3": sa_grid, "bsb": bsb_grid, "potts": potts_grid,
                     "dw_sa": sa_grid, "dw_bsb": bsb_grid}[name]()

    def pre(self, ins, fac):
        key = (ins.seed, fac)
        if key not in self.cache:
            n = self.name
            if n in ("sa_bit", "bsb"):
                q, diag, lam = ins.pen(fac)
                self.cache[key] = (diag, ising_jm(q)[1]) if n == "bsb" else (diag,)
            elif n in ("dw_sa", "dw_bsb"):
                bits, feas, idx = dw_decode()
                q = dw_qubo(ins.inst, lam_value(ins.inst, fac))
                self.cache[key] = (D.qubo_diag(*q, bits), ising_jm(q)[1], feas, idx)
            elif n == "potts":
                W, g = potts_tensors(ins.inst)
                self.cache[key] = (W, g, max(ins.gmax, W.max()))
            else:
                self.cache[key] = ()
        return self.cache[key]

    def run(self, ins, fac, K, pr, seed, Cn):
        n, pc = self.name, self.pre(ins, fac)
        g = ins.gmax
        rng = np.random.default_rng(seed)
        if n == "sa_bit":
            p = sa_bit_dist(pc[0], 12, K, pr["t0"] * g, pr["t1"] * g)
            return metrics_from_dist(p, ins.feas, ins.is_opt)
        if n in ("sa_reg", "sa_reg3"):
            p = sa_reg_dist(ins.c81, K * (3 if n == "sa_reg3" else 1), pr["t0"] * g, pr["t1"] * g)
            return dict(feas=1.0, raw=float(p[ins.is_opt81].sum()), post=float(p[ins.is_opt81].sum()))
        if n == "bsb":
            idx = bsb_samples(pc[1], K, pr["dt"], pr["aend"], pr["q"], pr["c0"], Cn, rng)
            return metrics_from_dist(np.bincount(idx, minlength=N) / Cn, ins.feas, ins.is_opt)
        if n == "potts":
            idx = potts_samples(pc[0], pc[1], pc[2], K, pr["dt"], pr["ks"], pr["sig"], Cn, rng)
            p = np.bincount(idx, minlength=81) / Cn
            return dict(feas=1.0, raw=float(p[ins.is_opt81].sum()), post=float(p[ins.is_opt81].sum()))
        if n in ("dw_sa", "dw_bsb"):
            diag, Jm, feas, idx81 = pc
            if n == "dw_sa":
                p = sa_bit_dist(diag, 8, K, pr["t0"] * g, pr["t1"] * g)
            else:
                ix = bsb_samples(Jm, K, pr["dt"], pr["aend"], pr["q"], pr["c0"], Cn, rng)
                p = np.bincount(ix, minlength=256) / Cn
            is_opt = feas & ins.is_opt81[idx81]
            return metrics_from_dist(p, feas, is_opt)
        raise ValueError(n)


def mean_m(ms):
    return {k: float(np.mean([m[k] for m in ms])) for k in ("feas", "raw", "post")}


def main():
    set_low_priority()
    for name in sys.argv[1:]:
        sel, test = load("selection"), load("test")
        ev = Ev(name)
        path = os.path.join(OUT, name + ".json")
        res = json.load(open(path, encoding="utf-8")) if os.path.exists(path) else {}
        lams = LAMS if ev.lam_dep else [("-", None)]
        t0 = time.time()
        for ln, fac in lams:
            for K in KS:
                key = f"{ln}|{K}"
                if key in res:
                    continue
                best = {}
                allsel = []
                for ci, pr in enumerate(ev.grid):
                    ms = [ev.run(i, fac, K, pr, seed_of(name, "sel", i.seed, K), NS_SEL) for i in sel]
                    allsel.append(mean_m(ms))
                S = np.array([[a["feas"], a["raw"], a["post"]] for a in allsel])
                i_raw = int(np.argmax(S[:, 1]))
                el = np.where(S[:, 0] >= MIN_VALID)[0]
                i_post = int(el[np.argmax(S[el, 2])]) if len(el) else int(np.argmax(S[:, 0]))
                entry = dict(n_grid=len(ev.grid), post_eligible=bool(len(el)))
                for tag, ci in (("raw", i_raw), ("post", i_post)):
                    pr = ev.grid[ci]
                    tm = [ev.run(i, fac, K, pr, seed_of(name, "test", i.seed, K, ln), NS_TEST) for i in test]
                    entry[tag] = dict(params=pr, sel=allsel[ci], test_mean=mean_m(tm),
                                      test={k: [m[k] for m in tm] for k in ("feas", "raw", "post")})
                res[key] = entry
                json.dump(res, open(path, "w", encoding="utf-8"))
                log(f"{name} {ln} K={K}: raw-hangolt test raw={entry['raw']['test_mean']['raw']:.3f} feas={entry['raw']['test_mean']['feas']:.2f}"
                    f" | post-hangolt post={entry['post']['test_mean']['post']:.3f} feas={entry['post']['test_mean']['feas']:.2f} [{time.time()-t0:.0f}s]")
    log("kesz")


if __name__ == "__main__":
    main()
