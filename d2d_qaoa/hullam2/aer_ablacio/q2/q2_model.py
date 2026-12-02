"""A modell-eloszlások előállítása a manifest összes áramkörére a szimulált (1013, 0. keret) kiolvasás előtti eloszlásokból (a SZŰKÍTÉS leírása a sim_q2.py-ban)."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); AER=os.path.dirname(HERE); sys.path.insert(0,AER)
import json
import numpy as np
import core as C
ARM_SIM={'none':'none','none_aa':'none','none_C':'none','merged':'merged','explicit':'explicit','explicit_delay':'explicit_delay','leak_nomask':'leak_nomask','leak_mask':'leak_nomask'}
def local_xor(pre,qs):
    """X a megadott helyi qubiteken a kiolvasás előtti eloszláson"""
    idx=np.arange(4096); m=sum(1<<q for q in qs); return pre[idx^m]
def model_pv(man,ro,pre,ro_scale=1.0):
    RING=man['ring12']; out={}
    def post(p,perm): return C.to_clbit(C.apply_readout(p,ro,ro_scale),perm)
    for c in man['circuits']:
        perm=[RING.index(q) for q in c['measured_physical_qubits']]; a=ARM_SIM[c['arm']]; p=pre[a].astype(np.float64)
        if c['arm']=='leak_mask': p=local_xor(p,c['mask_local_qubits'])
        out[(c['arm'],c['name'])]=post(p,perm)
    for sd in man['instances']:
        n=f'none__i{sd}'; c=[x for x in man['circuits'] if x['name']==n][0]; perm=[RING.index(q) for q in c['measured_physical_qubits']]
        for a in ('none','none_aa','none_C'): out[(a,n)]=out[('none',n)]
        # runtime_twirl: a modellben két jelölt: összevont-szerű és explicit-szerű (külön hívással)
    return out
