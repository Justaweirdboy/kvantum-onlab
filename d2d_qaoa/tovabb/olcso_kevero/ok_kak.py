"""K3: CZ-igeny (KAK, pontos szintezis CZ-bazisban) a 3 szintu par-keverovaltozatokra; |11> fazisa 0, pi/2, pi.
  python ok_kak.py  -> kak.json"""
import math

import numpy as np
from scipy.linalg import expm

import ok_core as K
from ok_core import E, save_json


def _edge(i, j):
    A = np.zeros((3, 3))
    A[i, j] = A[j, i] = 1.0
    return A


def variants(b):
    R, A0, A1 = K.REF, K.CH0, K.CH1
    Ta, Tb = K.T3(b, A0), K.T3(b, A1)
    Tab = expm(2j * b * _edge(A0, A1))
    return {"seq (tm1)": K.mixer3("seq", b, 0),
            "pontos K3 (= pontos gyuru)": expm(2j * b * (_edge(R, A0) + _edge(R, A1) + _edge(A0, A1))),
            "pontos csillag, elutasitas-kozepu": expm(2j * b * (_edge(R, A0) + _edge(R, A1))),
            "pontos csillag, ch0-kozepu": expm(2j * b * (_edge(A0, R) + _edge(A0, A1))),
            "Ta (elut.<->ch0)": Ta, "Tb (elut.<->ch1)": Tb, "Tab (ch0<->ch1)": Tab,
            "Ta*Tb egy kapuban": Tb @ Ta}


def main():
    from qiskit.circuit.library import CZGate
    from qiskit.synthesis import TwoQubitBasisDecomposer
    dec = TwoQubitBasisDecomposer(CZGate())
    betas = [0.05, 0.1, 0.2, 0.26, 0.32, 0.4, 0.5, 0.7, 0.9, 1.2]
    phs = {"0": 0.0, "pi/2": math.pi / 2, "pi": math.pi}
    out = {}
    for name in variants(0.1):
        out[name] = {pn: sorted({int(dec.num_basis_gates(E.mixer4(variants(b)[name], ph))) for b in betas}) for pn, ph in phs.items()}
        print(f"{name:38s}", out[name])
    save_json(K.os.path.join(K.HERE, "kak.json"), dict(betas=betas, note="CZ-szam halmaza a beta-racson, |11> fazisa szerint", cz=out))


if __name__ == "__main__":
    main()
