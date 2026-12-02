import sys, os, json, math, time, importlib.util, warnings
warnings.filterwarnings("ignore")
import numpy as np
ROOT = sys.argv[1]
sys.path.insert(0, ROOT); sys.dont_write_bytecode = True
import d2d_qaoa as D, d2d_v2 as V, d2d_train as T, d2d_hw as H
from qiskit import transpile
from qiskit_aer import AerSimulator
idata,_,_ = T.load_v2()
t0=time.time()
print("== A. Aer cross-check of the sign-corrected linear ramp on the REAL circuit (12q, seed 0, r=4, dg=2.0, db=-0.2) ==")
idict=T.instances_of(idata,(4,2))[0]; inst=V.inst_from_json(idict); sim=T.CPSim(inst,idict['exact']); mdl=D.build_model(inst,'cp')
aer=AerSimulator(method='statevector')
x=T.lr_params(2.0,-0.2,4)
params,tqp,_=V.prep_circuits(mdl,4,aer)
pa=D.get_probs(aer,tqp,dict(zip(params,x)))
po_aer=pa[mdl['feas']&np.isclose(mdl['truecost'],idict['exact']['opt'])].sum()
print(' Aer P(opt)=%.4f  CPSim P(opt)=%.4f  feasible=%.6f'%(po_aer, sim.probs(x)[sim.is_opt].sum(), pa[mdl['feas']].sum()))
x2=T.lr_params(2.0,+0.2,4); print(' same ramp with db=+0.2: P(opt)=%.4f, P(worst-cost state)=%.4f'%(sim.probs(x2)[sim.is_opt].sum(), sim.probs(x2)[sim.c==sim.c.max()].sum()))

print("== B. run_ibm.py: package load + metric functions (no network, no account) ==")
spec=importlib.util.spec_from_file_location('run_ibm', os.path.join(ROOT,'results_hw','run_ibm.py')); RI=importlib.util.module_from_spec(spec); spec.loader.exec_module(RI)
meta,circs=RI.load_package()
print(' circuits:',len(circs),[c['name'] for c in meta['circuits']][:3],'... qubits',circs[0].num_qubits,'cregs',[ (c.name,c.size) for c in circs[0].cregs])
h1=H.rows_of(os.path.join(ROOT,'results_hw','h1.json'))
for ci in (0,2):
    c=meta['circuits'][ci]; qc=circs[ci]
    counts=aer.run(transpile(qc,aer),shots=200000,seed_simulator=1).result().get_counts()
    m1=RI.metrics_from_counts(meta['instances'][str(c['seed'])],counts)
    ii=next(i for i in idata['instances'] if (i['p'],i['m'],i['seed'])==(4,2,c['seed']))
    m2=H.counts_metrics(D.build_model(V.inst_from_json(ii),'cp'),ii['exact'],counts)
    ideal=H.ideal_row(os.path.join(ROOT,'results_hw'),c['variant'],c['seed'],c['r'])
    print(' ',c['name'],'run_ibm metrics',{k:round(v,4) for k,v in m1.items()},'| d2d_hw metrics',{k:round(v,4) for k,v in m2.items()},'| stored ideal P(opt) %.4f feas %s'%(ideal['p_opt_exact'],ideal.get('feasible_exact')))
print(' elapsed %.0fs'%(time.time()-t0))

print("== C. local-mode SamplerV2 on FakeKingston with the script's options and result path ==")
from qiskit_ibm_runtime import SamplerV2
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
fake=H.get_fake()
pm=generate_preset_pass_manager(optimization_level=3, backend=fake, seed_transpiler=42)
isa=pm.run(circs[:3])
for c,t in zip(meta['circuits'][:3],isa): print('  ',c['name'],'CZ',t.count_ops().get('cz',0),'depth',t.depth(), '(package: CZ %d)'%c['cz'])
try:
    sampler=SamplerV2(mode=fake)
    sampler.options.default_shots=512
    sampler.options.dynamical_decoupling.enable=True
    sampler.options.dynamical_decoupling.sequence_type="XpXm"
    sampler.options.twirling.enable_gates=True
    sampler.options.twirling.num_randomizations="auto"
    job=sampler.run([(t,) for t in isa[:2]], shots=512)
    res=job.result()
    for c,pub in zip(meta['circuits'][:2],res):
        counts=pub.data.meas.get_counts()
        print('  local sampler',c['name'],'shots',sum(counts.values()),{k:(round(v,4) if v is not None else None) for k,v in RI.metrics_from_counts(meta['instances'][str(c['seed'])],counts).items()})
except Exception as e:
    print('  local sampler FAILED:',type(e).__name__,e)
print(' elapsed %.0fs'%(time.time()-t0))
