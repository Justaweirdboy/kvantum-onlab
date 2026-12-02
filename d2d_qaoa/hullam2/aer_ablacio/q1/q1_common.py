"""Közös definíciók a Q1 kiértékeléshez és a kontrasztjóslathoz (a terv_q1_v2.md szerint)."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); AER=os.path.dirname(HERE); sys.path.insert(0,AER)
import json, math
import numpy as np
INST=(1013,1016,1019)
METRICS=('valid','w0','w2','p_opt_post','p_opt_raw')
REF={'twirl':'twirl|none','dd':'twirl|none','path':'twirl|none','wait':'wait|ref'}
ARMS=['twirl|none','twirl|z_only','twirl|pauli_merged','twirl|pauli_explicit','twirl|pauli_runtimelike50','twirl|pauli_merged+meas','wait|ref','wait|end','wait|layer','wait|rot','dd|XpXm','dd|XY4','dd|XY4s','path|path349']
def contrasts():
    out=[]
    for a in ARMS:
        if a in ('twirl|none','wait|ref'): continue
        r='wait|ref' if a.startswith('wait') else 'twirl|none'
        out.append((a,r))
    out+=[('wait|rot','wait|end'),('wait|layer','wait|end'),('twirl|pauli_explicit','twirl|pauli_merged'),('twirl|pauli_merged+meas','twirl|pauli_merged'),('dd|XpXm','dd|XY4'),('dd|XY4s','dd|XY4')]
    return out
def cname(a,b): return f"{a} - {b}"
FRAME_ARMS={'twirl|z_only','twirl|pauli_merged','twirl|pauli_explicit','twirl|pauli_runtimelike50','twirl|pauli_merged+meas'}
# elsődleges hipotézisek (terv 6. pont): kontraszt, metrika, A érték, B érték, küszöb, irány
def inst_meta():
    p=os.path.join(AER,'..','..','results_hw4','hw','package_meta.json')
    return json.load(open(p))
def opt_inst(sd):
    m=inst_meta(); return m['instances'][f'12q_{sd}']
def metrics_from_pv(pv,sd,mask=0):
    import core as C
    if mask: pv=pv[np.arange(4096)^mask]
    return C.metrics(pv,opt_inst(sd))
def arm_inst_metrics(pv_by_circuit,manifest):
    """pv_by_circuit: név -> 4096 eloszlás (mért bitek). Visszaad: {(arm,inst): {metrika: érték (keretek átlaga)}, ('_frames',arm,inst): [metrikák]}."""
    out={}; frames={}
    for c in manifest['circuits']:
        m=metrics_from_pv(pv_by_circuit[c['name']],c['instance'],c['meas_flip_clbit_mask'])
        m['p_opt_raw']=m['p_opt_raw']; frames.setdefault((c['arm'],c['instance']),[]).append(m)
    for k,lst in frames.items():
        out[k]={mm:float(np.mean([x[mm] for x in lst])) for mm in METRICS}
    return out,frames
def contrast_values(ai):
    """ai: {(arm,inst): metrikák} -> {kontraszt: {metrika: átlag a példányokon}}"""
    res={}
    for a,b in contrasts():
        res[cname(a,b)]={m:float(np.mean([ai[(a,i)][m]-ai[(b,i)][m] for i in INST])) for m in METRICS}
    return res
HYP=[('H1a','twirl|z_only - twirl|none','w2',0.0,1.0,0.5,'abs'),('H1b','twirl|z_only - twirl|none','valid',0.0,4.0,2.0,'abs'),
     ('H2','twirl|pauli_merged - twirl|none','w2',None,6.1,None,'lt_model'),('H3','wait|rot - wait|end','w2',None,0.0,None,'lt_alt'),('H4','dd|XpXm - dd|XY4','valid',None,-4.0,None,'gt_model')]
