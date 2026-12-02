"""A beküldendő ISA-áramkörök építése a terv_q1.md szerint. Kimenet: q1/qpy/*.qpy, q1/circuits_manifest.json.
Minden áramkör 156 qubites, fizikai indexű ISA (rz/sx/x/cz/delay/measure), explicit delay-ekkel (16 dt-re kerekítve); nincs hálózati hívás."""
import sys, os; sys.dont_write_bytecode=True
os.environ['MODEL']='M1'
HERE=os.path.dirname(os.path.abspath(__file__)); AER=os.path.dirname(HERE); sys.path.insert(0,AER)
import json, hashlib, numpy as np
from qiskit import QuantumCircuit, qpy
import core as C, harness as H, ablib as A, variants as VR, run_wait as RW
from core import N, DT
OUT=sys.argv[1] if len(sys.argv)>1 else HERE
QD=os.path.join(OUT,'qpy'); os.makedirs(QD,exist_ok=True)
INST=(1013,1016,1019)
ctx=H.Ctx(5,cal_run=7); cal=ctx.cal; RING=list(cal.phys)
TW=[('twirl|none',None),('twirl|z_only','z'),('twirl|pauli_merged','pauli'),('twirl|pauli_explicit','pauli_x'),('twirl|pauli_runtimelike50','pauli_mix50'),('twirl|pauli_merged+meas','pauli')]
SH={'twirl|none':768,'twirl|z_only':768}   # lövés/ismétlés-keret; a többi 512
ARMS=['twirl|none','twirl|z_only','twirl|pauli_merged','twirl|pauli_explicit','twirl|pauli_runtimelike50','twirl|pauli_merged+meas','wait|ref','wait|end','wait|layer','wait|rot','dd|XpXm','dd|XY4','dd|XY4s','path|path349']
def base_ops(sd): return ctx.prog(f'cp_seq_r3_seed{sd}')
def render(ops,perm,name,sch):
    """ütemezett lista -> 156 qubites ISA-áramkör explicit delay-ekkel"""
    qc=QuantumCircuit(156,12)
    items=sorted(sch.items,key=lambda x:(x[0],x[5]))
    at=np.zeros(N)   # tényleges idő dt-ben
    def delay_to(q,s_dt):
        d=int(round((s_dt-at[q])/16.0))*16
        if d>0:
            qc.delay(d,RING[q],unit='dt'); at[q]+=d
    for (s,dur,nm,qs,par,idx) in items:
        s_dt=s/DT
        if nm=='rz':
            qc.rz(par,RING[qs[0]]); continue
        for q in qs: delay_to(q,s_dt)
        d_dt=int(round(dur/DT))
        if nm=='cz':
            st=max(at[qs[0]],at[qs[1]]); at[qs[0]]=at[qs[1]]=st+d_dt; qc.cz(RING[qs[0]],RING[qs[1]])
        else:
            getattr(qc,nm)(RING[qs[0]]); at[qs[0]]+=d_dt
    tend=sch.t_end/DT
    for q in range(N): delay_to(q,tend)
    qc.barrier([RING[q] for q in range(N)])
    for j in range(12): qc.measure(RING[perm[j]],j)
    qc.name=name
    return qc
def add(circs,arm,sd,frame,seed,ops,perm,dd=None,flip=None,extra=None):
    o=list(ops)
    if flip is not None:
        for q in range(N):
            if flip[q]: o.append(('x',q,None))
    sch=C.to_sched(o,cal)
    if dd: sch=VR.add_dd(sch,cal,dd)
    name=f"{arm.replace('|','_').replace('+','p')}__i{sd}__f{frame}"
    qc=render(o,perm,name,sch)
    # visszaellenőrzés: a renderelt áramkörből kinyert zajmentes eloszlás = az eredeti ops-é (a flip maszkot figyelembe véve)
    ops2,perm2=C.extract(qc,RING); assert perm2==perm
    a=C.to_clbit(C.ideal_probs(ops2),perm2)
    b=C.to_clbit(C.ideal_probs(list(ops)),perm)
    if flip is not None:
        mask=sum(1<<j for j in range(12) if flip[perm[j]]); idxs=np.arange(4096)^mask; a=a[idxs]
    assert np.abs(a-b).max()<1e-9,(name,np.abs(a-b).max())
    import io; buf=io.BytesIO(); qpy.dump(qc,buf); by=buf.getvalue()
    open(os.path.join(QD,name+'.qpy'),'wb').write(by)
    sch2=C.to_sched(ops2,cal)
    m=dict(name=name,arm=arm,instance=sd,frame=frame,seed=seed,n_cz=int(sch2.n_cz),duration_us=float(sch2.duration(cal)*1e6),
           n_1q_pulses=int(sch2.n_1q),qpy_sha256=hashlib.sha256(by).hexdigest(),qpy_file='qpy/'+name+'.qpy',
           measured_physical_qubits=[RING[perm[j]] for j in range(12)],
           meas_flip_clbit_mask=(int(sum(1<<j for j in range(12) if flip[perm[j]])) if flip is not None else 0))
    circs.append(m)
def main():
    circs=[]
    k_of={a:i for i,(a,_) in enumerate(TW)}
    for ii,sd in enumerate(INST):
        ops,perm=base_ops(sd)
        for arm,mode in TW:
            k=k_of[arm]
            if mode is None: add(circs,arm,sd,0,None,ops,perm); continue
            for f in range(4):
                seed=910000+10000*k+100*ii+f; rng=np.random.default_rng(seed)
                o2=VR.twirl(ops,mode,rng)
                flip=None
                if arm.endswith('+meas'): flip=[int(v) for v in rng.integers(2,size=N)]
                # a kiindulási zajmentes referencia a twirl nélküli ops (a twirl logikailag azonos)
                add(circs,arm,sd,f,seed,o2,perm,flip=flip) if False else None
                # a visszaellenőrzés az eredeti ops-hoz képest történik
                add_tw(circs,arm,sd,f,seed,ops,o2,perm,flip)
        for dd,kind in (('dd|XpXm','XpXm'),('dd|XY4','XY4'),('dd|XY4s','XY4s')): add(circs,dd,sd,0,None,ops,perm,dd=kind)
        om,pm=RW.load_marked(sd)
        for pl in ('ref','end','layer','rot'):
            add(circs,'wait|'+pl,sd,0,None,RW.apply_plan(om,RW.PLANS[pl]),pm)
        from qiskit import qpy as Q
        isa=Q.load(open(os.path.join(C.HERE,'isa12',f'path_seed{sd}.qpy'),'rb'))[0]
        opp,pp=C.extract(isa,list(range(12)))
        add(circs,'path|path349',sd,0,None,opp,pp)
    spam=[]
    for nm in ('spam12_zeros','spam12_ones','spam12_onehot0','spam12_onehot1','spam12_onehot2'):
        qc=ctx.run['isa'][nm]; import io; buf=io.BytesIO(); qpy.dump(qc,buf); by=buf.getvalue()
        open(os.path.join(QD,nm+'.qpy'),'wb').write(by)
        spam.append(dict(name=nm,arm='spam',qpy_sha256=hashlib.sha256(by).hexdigest(),qpy_file='qpy/'+nm+'.qpy',shots=1024))
    # pubok sorrendje (terv 3. pont)
    key=lambda c:(c['arm'],c['instance'])
    by_ai={}
    for c in circs: by_ai.setdefault(key(c),[]).append(c)
    pubs=[dict(circuit=s['name'],shots=1024,role='spam_start') for s in spam]
    for r in range(4):
        order=[(a,sd) for a in ARMS for sd in INST]
        perm_=np.random.default_rng(20261201+r).permutation(len(order))
        for p in perm_:
            a,sd=order[p]; lst=by_ai[(a,sd)]
            c=lst[r] if len(lst)>1 else lst[0]
            pubs.append(dict(circuit=c['name'],shots=SH.get(a,512),role='arm',round=r))
    for nm in ('spam12_zeros','spam12_ones'): pubs.append(dict(circuit=nm,shots=1024,role='spam_end'))
    man=dict(backend='ibm_kingston',ring12=RING,layout_logical_to_physical=[52,53,55,71,72,74,58,73,75,51,54,59],instances=list(INST),
             calibration_for_prediction='7. futás (results_hw6) calibration_at_job_time',plan_sha256_file='terv_q1.sha256',
             note_layouts='base/DD/twirl: 5. futás csomag ISA-ja; wait: jelölt 432 CZ, azonos kezdeti elrendezés, más mérési permutáció; path: ut_01_12 keresett elrendezés',
             runtime_options=dict(twirling_enable_gates=False,twirling_enable_measure=False,dynamical_decoupling_enable=False),
             total_shots=sum(p['shots'] for p in pubs),n_pubs=len(pubs),circuits=circs,spam=spam,pubs=pubs)
    open(os.path.join(OUT,'circuits_manifest.json'),'w',encoding='utf-8',newline='\n').write(json.dumps(man,sort_keys=True,indent=1)+'\n')
    print(len(circs),'áramkör',len(pubs),'pub',man['total_shots'],'lövés')
def add_tw(circs,arm,sd,f,seed,ops_base,o2,perm,flip):
    o=list(o2)
    if flip is not None:
        for q in range(N):
            if flip[q]: o.append(('x',q,None))
    sch=C.to_sched(o,cal)
    name=f"{arm.replace('|','_').replace('+','p')}__i{sd}__f{f}"
    qc=render(o,perm,name,sch)
    ops2,perm2=C.extract(qc,RING); assert perm2==perm
    a=C.to_clbit(C.ideal_probs(ops2),perm2); b=C.to_clbit(C.ideal_probs(list(ops_base)),perm)
    mask=0
    if flip is not None:
        mask=sum(1<<j for j in range(12) if flip[perm[j]]); a=a[np.arange(4096)^mask]
    assert np.abs(a-b).max()<1e-9,(name,np.abs(a-b).max())
    import io; buf=io.BytesIO(); qpy.dump(qc,buf); by=buf.getvalue()
    open(os.path.join(QD,name+'.qpy'),'wb').write(by)
    sch2=C.to_sched(ops2,cal)
    circs.append(dict(name=name,arm=arm,instance=sd,frame=f,seed=seed,n_cz=int(sch2.n_cz),duration_us=float(sch2.duration(cal)*1e6),n_1q_pulses=int(sch2.n_1q),
        qpy_sha256=hashlib.sha256(by).hexdigest(),qpy_file='qpy/'+name+'.qpy',measured_physical_qubits=[RING[perm[j]] for j in range(12)],meas_flip_clbit_mask=int(mask)))
if __name__=='__main__': main()
