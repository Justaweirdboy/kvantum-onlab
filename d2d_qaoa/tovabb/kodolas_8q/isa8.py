"""ISA-áramkörök a rögzített 12 qubites gyűrűn (helyi index = gyűrűpozíció), gyorsítótárazva: isa8/<fam>_r<r>_i<seed>.qpy.

fam: a12 (one-hot KM, 12 qubit, a projekt elrendezése) | c8 | b8 | d8 (8 qubit, a hwcost8.json elrendezése).
Fordítás: V3.transpile_pinned_all (preset level 3, 10 mag, a legkevesebb CZ), mint a projektben.
"""
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import enc8 as E  # noqa: E402
import hwcost8 as HC  # noqa: E402
import ramps8 as R  # noqa: E402

V3, H = E.V3, E.V3.H
DIR = os.path.join(HERE, "isa8")
os.makedirs(DIR, exist_ok=True)
_T = {}


def ring():
    return E.load_json(os.path.join(E.ROOT, "results_v3", "hw_layout.json"))["ring"]


def tgt12():
    if "t" not in _T:
        _T["t"] = V3.ring_target(H.get_fake().target, ring())
    return _T["t"]


def get(fam, r, idict):
    """(t12, meta). meta: cz, best_tseed, cz_all, duration_us (FakeKingston ALAP), layout."""
    from qiskit import qpy
    name = f"{fam}_r{r}_i{idict['seed']}"
    pq, pj = os.path.join(DIR, name + ".qpy"), os.path.join(DIR, name + ".json")
    if os.path.exists(pq) and os.path.exists(pj):
        with open(pq, "rb") as f:
            return qpy.load(f)[0], E.load_json(pj)
    hc = E.load_json(HC.OUT)
    lay = hc["layouts"][fam]["layout"]
    qc = HC.circuits_for(idict, fam, r, R.load_selection())
    t, bs, czs = V3.transpile_pinned_all(qc, tgt12(), lay, HC.SEEDS)
    full = V3.embed(t, ring(), H.get_fake().target.num_qubits)
    meta = dict(name=name, fam=fam, r=r, seed=idict["seed"], cz=min(czs), cz_all=czs, best_tseed=bs, layout=lay,
                duration_us=H.circuit_duration_s(full) * 1e6, n_1q=int(sum(v for k, v in t.count_ops().items() if k in ("sx", "x"))))
    with open(pq, "wb") as f:
        qpy.dump(t, f)
    E.save_json(pj, meta)
    return t, meta
