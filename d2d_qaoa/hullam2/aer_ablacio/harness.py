"""Szimulációs futtató gyorsítótárral: (futás, áramkör, átalakítás, paraméterek) -> 4096 valószínűség (readout előtt, helyi sorrend)."""
import hashlib
import json
import os
import time

import numpy as np

import core as C
import variants as VR
from core import N, Params

CACHE = os.path.join(C.HERE, "cache")
os.makedirs(CACHE, exist_ok=True)
LOG = os.path.join(C.HERE, "run_log.txt")


def log(msg):
    line = time.strftime("%H:%M:%S ") + msg
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def _key(parts):
    return hashlib.sha1(json.dumps(parts, sort_keys=True, default=str).encode()).hexdigest()[:20]


class Ctx:
    """Egy futás kalibrációja + SPAM-ja + ISA-ja. src_run: honnan a kalibráció (alapból ugyanaz a futás)."""

    def __init__(self, run_n, cal_run=None, arm=None):
        self.run = C.load_run(run_n)
        self.run_n = run_n
        cr = C.load_run(cal_run or run_n)
        self.cal_run_n = cal_run or run_n
        self.cal = C.make_cal(cr, arm)
        self.meta = self.run["meta"]

    def prog(self, name):
        isa = self.run["isa"][name]
        return C.extract(isa, self.cal.phys)

    def inst(self, name):
        c = self.meta["circuits"].get(name)
        return self.meta["instances"][c["inst"]] if c and c.get("inst") else None


def sim(ctx, name, P, tw=None, dd=None, ops_perm=None, tag="", force=False, check_ideal=True):
    """tw = (mód, seed) vagy None; dd = None/'XpXm'/'XY4'/'XY4s'. ops_perm: (ops, perm) felülírás (új áramkörökhöz), tag az azonosításhoz.
    Visszaad (pv_helyi, perm, info)."""
    key = _key([ctx.run_n, ctx.cal_run_n, name, tag, tw, dd, P.key()])
    path = os.path.join(CACHE, key + ".npz")
    ops, perm = ops_perm if ops_perm is not None else ctx.prog(name)
    if os.path.exists(path) and not force:
        z = np.load(path, allow_pickle=True)
        return z["pv"].astype(np.float64), perm, dict(cached=True, **json.loads(str(z["info"])))
    base_ops = ops
    if tw is not None:
        rng = np.random.default_rng(tw[1])
        ops = VR.twirl(ops, tw[0], rng)
        if check_ideal:
            a, b = C.ideal_probs(base_ops), C.ideal_probs(ops)
            assert np.abs(a - b).max() < 1e-9, ("a twirl megváltoztatta a zajmentes eloszlást", name, tw, np.abs(a - b).max())
    sch = C.to_sched(ops, ctx.cal)
    if dd:
        sch = VR.add_dd(sch, ctx.cal, dd)
    pv, info = C.simulate_sched(sch, ctx.cal, P)
    info.update(n_cz=sch.n_cz, n_1q=sch.n_1q, dur_us=sch.duration(ctx.cal) * 1e6, n_dd=getattr(sch, "n_dd", 0))
    np.savez_compressed(path, pv=pv.astype(np.float32), info=json.dumps(info))
    return pv, perm, info


def final(ctx, pv, perm, P, inst=None):
    """readout (fizikai qubitekre) -> klasszikus bitsorrend -> metrikák."""
    q = C.apply_readout(pv, ctx.cal.ro, P.ro_scale) if P.on("RO") else pv
    return C.metrics(C.to_clbit(q, perm), inst)


def avg_metrics(rows):
    keys = rows[0].keys()
    return {k: float(np.mean([r[k] for r in rows])) for k in keys}


def measured_metrics(run, arm, name, inst):
    """Mért (nyers, readout-korrekció nélküli) metrikák: regiszter-súlyok átlaga, érvényes, utószűrt P(opt)."""
    m = C.measured(run, arm, name)
    pv = C.counts_to_pv(m["counts"])
    return C.metrics(pv, inst), int(sum(m["counts"].values()))
