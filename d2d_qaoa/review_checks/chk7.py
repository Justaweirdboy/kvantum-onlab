import sys, os, json, math, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
ROOT = sys.argv[1]
sys.path.insert(0, ROOT); sys.dont_write_bytecode = True
import d2d_qaoa as D, d2d_v2 as V, d2d_train as T, d2d_hw as H
from qiskit_aer import AerSimulator
idata,_,_ = T.load_v2()
OUT=os.path.join(ROOT,'results_hw')
idict=T.instances_of(idata,(4,2))[0]; inst=V.inst_from_json(idict); st=idict['exact']; mdl=D.build_model(inst,'cp')
fake=H.get_fake(); tgt=fake.target
noisy=AerSimulator.from_backend(fake, method='statevector')
t0=time.time()
def layout_info(t):
    qs=sorted({t.find_bit(q).index for ci in t.data if ci.operation.name not in ('delay','barrier') for q in ci.qubits})
    T1=[tgt.qubit_properties[q].t1*1e6 for q in qs]; T2=[tgt.qubit_properties[q].t2*1e6 for q in qs]
    ro=[tgt['measure'][(q,)].error for q in qs]
    s=H.schedule(t,dd=False); idle=sum(ci.operation.duration for ci in s.data if ci.operation.name=='delay')*tgt.dt*1e6
    return qs, min(T1), min(T2), max(ro), idle
for mixer,r,seeds_to_sim in (('seq',3,(2,4)),('exact',2,(2,)),('exact',3,(2,))):
    x=H.h1_params(OUT,0,mixer,r); qc=H.with_measure(H.cp_circuit(mdl,x,mixer))
    for ts in range(5):
        t=H.transpile_seed(qc,ts); cz=t.count_ops().get('cz',0); sp,_=H.success_proxy(t)
        qs,t1,t2,ro,idle=layout_info(t)
        line=f"{mixer} r={r} tseed={ts} CZ={cz} proxy={sp:.3f} dur={H.circuit_duration_s(t)*1e6:.1f}us total idle={idle:.0f}us minT1={t1:.0f}us minT2={t2:.0f}us max readout err={ro:.3f} qubits={qs}"
        if ts in seeds_to_sim:
            circ=H.schedule(t,dd=True)
            counts=noisy.run(circ,shots=4096,seed_simulator=T.seed_of("h3",4,2,0,'cp_'+mixer,'alap_dd',r)).result().get_counts()
            mt=H.counts_metrics(mdl,st,counts)
            line+=f"  -> noisy ALAP+DD feasible={mt['feasible_raw']:.3f} post P(opt)={mt['p_opt_post']:.4f}"
        print(line, f"[{time.time()-t0:.0f}s]", flush=True)
