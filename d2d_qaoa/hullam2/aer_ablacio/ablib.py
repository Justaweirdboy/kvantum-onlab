"""Közös ablációs segédek: cella = (csatornakészlet, twirl-változat) -> átlagolt metrikák a négy áramkörcsaládon."""
import json
import os

import numpy as np

import core as C
import harness as H
from core import Params

MODEL = os.environ.get("MODEL", "M0")        # M0: a 3-4. futásra illesztett; M1: M0 + a ZZ/Tφ újrabecslése az 5. futás stretch-adatán (lásd fit_M1.py)
SUF = "" if MODEL == "M0" else "_" + MODEL
BEST = os.path.join(C.HERE, "fit_A_best.json" if MODEL == "M0" else f"fit_{MODEL}.json")
SEEDS_INST = (1013, 1016, 1019)
CIRC = {"W": "w_only_r0_seed{s}", "G0": "gamma0_cp_seq_r1_seed{s}", "R1": "cp_seq_r1_seed{s}", "R3": "cp_seq_r3_seed{s}"}
CIRC_LABEL = {"W": "csak W (40 CZ)", "G0": "γ=0 r=1", "R1": "KM r=1", "R3": "KM r=3"}
TW_MODES = {"none": None, "pauli": "pauli", "pauli_x": "pauli_x", "z": "z", **{f"pauli_mix{k}": f"pauli_mix{k}" for k in range(5, 100, 5)}}


def base_params(**over):
    """A fit_A által illesztett skálaparaméterek + felülírások."""
    b = json.load(open(BEST))["P"] if os.path.exists(BEST) else {}
    kw = dict(k_cz=b.get("k_cz", 1.0), k_1q=b.get("k_1q", 1.0), phi_scale=b.get("phi_scale", 1.0), t1_scale=b.get("t1_scale", 1.0),
              zz_khz=b.get("zz_khz", 0.0), sx_over=b.get("sx_over", 0.0), q11=0.0)
    kw.update(over)
    return Params(**kw)


def with_chan(P, chan):
    d = dict(P.__dict__)
    d["chan"] = tuple(chan)
    return Params(**d)


def cell(ctx, circ, P, mode, n_inst, n_frames, inst_seeds=SEEDS_INST, frame0=0):
    """Egy áramkörcsalád átlaga a példányokra és a twirl-randomizációkra. circ in CIRC. W-only példányfüggetlen (1 példány).
    Visszaad {'mean': metrikák, 'frames': [metrikák], 'n': ...}."""
    rows = []
    insts = inst_seeds[:n_inst] if circ == "R3" else inst_seeds[:1]     # a mélyebb R3 több példányon, a többi az 1013-ason
    for sd in insts:
        nm = CIRC[circ].format(s=sd)
        if mode == "none":
            pv, perm, info = H.sim(ctx, nm, P)
            rows.append(H.final(ctx, pv, perm, P, ctx.inst(nm)))
        else:
            for f in range(n_frames):
                seed = 7000 + 100 * f + (sd % 100)
                pv, perm, info = H.sim(ctx, nm, P, tw=(TW_MODES[mode], seed))
                rows.append(H.final(ctx, pv, perm, P, ctx.inst(nm)))
    out = H.avg_metrics(rows)
    out["_n"] = len(rows)
    out["_sd"] = {k: float(np.std([r[k] for r in rows], ddof=1)) if len(rows) > 1 else 0.0 for k in ("w0", "w2", "valid")}
    return out
