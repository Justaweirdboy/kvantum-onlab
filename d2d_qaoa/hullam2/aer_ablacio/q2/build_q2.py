"""A Q2 beküldendő ISA-áramkörei (terv_q2.md): q2/qpy/*.qpy, q2/circuits_manifest.json, q2/timing_check.json. Nincs hálózati hívás."""
import sys, os; sys.dont_write_bytecode=True
os.environ['MODEL']='M1'
HERE=os.path.dirname(os.path.abspath(__file__)); AER=os.path.dirname(HERE); sys.path.insert(0,AER)
import json, hashlib, io, numpy as np
from qiskit import QuantumCircuit, qpy
import core as C, harness as H, variants as VR
from core import N, DT
OUT=sys.argv[1] if len(sys.argv)>1 else HERE
QD=os.path.join(OUT,'qpy'); os.makedirs(QD,exist_ok=True)
INST=(1013,1016,1019)
ctx=H.Ctx(5,cal_run=7); cal=ctx.cal; RING=list(cal.phys)
SH=dict(none=1536,none_aa=1536,merged=1024,explicit=1536,explicit_delay=1536,leak=2048,B=1536,C=1536)
def render(perm,name,sch):
    qc=QuantumCircuit(156,12); items=sorted(sch.items,key=lambda x:(x[0],x[5])); at=np.zeros(N)
    def delay_to(q,s_dt):
        d=int(round((s_dt-at[q])/16.0))*16
        if d>0: qc.delay(d,RING[q],unit='dt'); at[q]+=d
    for (s,dur,nm,qs,par,idx) in items:
        s_dt=s/DT
        if nm=='rz': qc.rz(par,RING[qs[0]]); continue
        for q in qs: delay_to(q,s_dt)
        d_dt=int(round(dur/DT))
        if nm=='cz': st=max(at[qs[0]],at[qs[1]]); at[qs[0]]=at[qs[1]]=st+d_dt; qc.cz(RING[qs[0]],RING[qs[1]])
        else: getattr(qc,nm)(RING[qs[0]]); at[qs[0]]+=d_dt
    for q in range(N): delay_to(q,sch.t_end/DT)
    qc.barrier([RING[q] for q in range(N)])
    for j in range(12): qc.measure(RING[perm[j]],j)
    qc.name=name; return qc
def dur_list(L,q):
    return sum((cal.sx_len[q] if o[0]=='sx' else cal.x_len[q]) for o in L if o[0] in ('sx','x'))
def twirl_pair(ops,rng):
    """Ugyanazokból a Pauli-húzásokból: (explicit ops, explicit_delay ops, info). Az explicit a variants.twirl 'pauli_x' elrendezése (Paulik külön kapuk);
    az explicit_delay szegmensenként a szintetizált (összevont) 1q-sorozat + a hiányzó idő delay-ként (a szegmens hossza az explicit szegmenséével egyezik)."""
    oe,od=[],[]; L=[[] for _ in range(N)]; info=dict(shortfall=0,delays=0,segments=0)
    def emit(out,q,o): out.append((o[0],q,o[1] if len(o)>1 else None))
    def flush(q):
        if not L[q]: return
        for o in L[q]: emit(oe,q,o)
        m=VR.synth(L[q]); 
        for o in m: emit(od,q,o)
        d=dur_list(L[q],q)-dur_list(m,q); info['segments']+=1
        if d<-1e-15: info['shortfall']+=1
        elif d>1e-15: od.append(('delay',q,float(d))); info['delays']+=1
        L[q]=[]
    for o in ops:
        nm=o[0]
        if nm in ('rz','sx','x'): L[o[1]].append((nm,o[2]) if nm=='rz' else (nm,))
        elif nm=='cz':
            a,b=o[1]; pa=tuple(int(v) for v in rng.integers(2,size=2)); pb=tuple(int(v) for v in rng.integers(2,size=2))
            qa=(pa[0],pa[1]^pb[0]); qb=(pb[0],pb[1]^pa[0])
            for q,p in ((a,pa),(b,pb)):
                L[q].extend(VR.P_SEQ[VR.P_NAMES[p]]); flush(q)
            oe.append(o); od.append(o)
            for q,p in ((a,qa),(b,qb)): L[q].extend(VR.P_SEQ[VR.P_NAMES[p]])
        else: raise ValueError(nm)
    for q in range(N): flush(q)
    return oe,od,info
circs=[]; timing=[]
def add(name,arm,sd,frame,seed,ops,perm,base_ops,mask=0,extra=None):
    sch=C.to_sched(ops,cal); qc=render(perm,name,sch)
    ops2,perm2=C.extract(qc,RING); assert perm2==perm
    a=C.to_clbit(C.ideal_probs(ops2),perm2); b=C.to_clbit(C.ideal_probs(list(base_ops)),perm)
    if mask: a=a[np.arange(4096)^mask]
    assert np.abs(a-b).max()<1e-9,(name,np.abs(a-b).max())
    buf=io.BytesIO(); qpy.dump(qc,buf); by=buf.getvalue(); open(os.path.join(QD,name+'.qpy'),'wb').write(by)
    sch2=C.to_sched(ops2,cal)
    m=dict(name=name,arm=arm,instance=sd,frame=frame,seed=seed,n_cz=int(sch2.n_cz),duration_us=float(sch2.duration(cal)*1e6),n_1q_pulses=int(sch2.n_1q),
           qpy_sha256=hashlib.sha256(by).hexdigest(),qpy_file='qpy/'+name+'.qpy',measured_physical_qubits=[RING[perm[j]] for j in range(12)],meas_flip_clbit_mask=int(mask))
    if extra: m.update(extra)
    circs.append(m); return sch,sch2
def cz_starts(sch): return [s for (s,d,nm,qs,par,idx) in sorted(sch.items,key=lambda x:(x[0],x[5])) if nm=='cz']
def main():
    pubs_A,pubs_B,pubs_C=[],[],[]
    mask_of={}
    for ii,sd in enumerate(INST):
        ops,perm=ctx.prog(f'cp_seq_r3_seed{sd}')
        add(f'none__i{sd}','none',sd,0,None,ops,perm,ops)
        for f in range(4):
            seed=920000+100*ii+f; o=VR.twirl(ops,'pauli',np.random.default_rng(seed)); add(f'merged__i{sd}__f{f}','merged',sd,f,seed,o,perm,ops)
        for f in range(4):
            seed=930000+100*ii+f; oe,od,info=twirl_pair(ops,np.random.default_rng(seed))
            se,se2=add(f'explicit__i{sd}__f{f}','explicit',sd,f,seed,oe,perm,ops)
            sd_,sd2=add(f'explicit_delay__i{sd}__f{f}','explicit_delay',sd,f,seed,od,perm,ops,extra=dict(delay_info=info))
            ce,cd=cz_starts(se),cz_starts(sd_)
            ce2,cd2=cz_starts(se2),cz_starts(sd2)
            timing.append(dict(instance=sd,frame=f,ops_level=dict(n_cz=len(ce),max_abs_cz_start_diff_s=float(np.max(np.abs(np.array(ce)-np.array(cd)))),duration_diff_s=float(se.duration(cal)-sd_.duration(cal)),
                               duration_explicit_us=float(se.duration(cal)*1e6),duration_delay_us=float(sd_.duration(cal)*1e6)),
                               rendered=dict(max_abs_cz_start_diff_dt=float(np.max(np.abs(np.array(ce2)-np.array(cd2)))/DT),duration_diff_dt=float((se2.duration(cal)-sd2.duration(cal))/DT),
                               duration_explicit_us=float(se2.duration(cal)*1e6),duration_delay_us=float(sd2.duration(cal)*1e6)),shortfall_segments=info['shortfall'],delay_segments=info['delays'],segments=info['segments']))
        # leak: balanced masks (qubitenként a 4 keretből 2-ben 1), local qubit index szerint
        rngm=np.random.default_rng(950000+ii); bits=np.zeros((4,N),int)
        for q in range(N):
            pick=rngm.permutation(4)[:2]; bits[pick,q]=1
        for f in range(4):
            seed=940000+100*ii+f; o=VR.twirl(ops,'pauli',np.random.default_rng(seed))
            mq=[q for q in range(N) if bits[f,q]]
            mask=sum(1<<j for j in range(12) if bits[f,perm[j]])
            xl=cal.x_len
            o_nm=list(o)+[('delay',q,float(xl[q])) for q in mq]
            o_m=list(o)+[('x',q,None) for q in mq]
            add(f'leak_nomask__i{sd}__f{f}','leak_nomask',sd,f,seed,o_nm,perm,ops,extra=dict(mask_local_qubits=mq))
            add(f'leak_mask__i{sd}__f{f}','leak_mask',sd,f,seed,o_m,perm,ops,mask=mask,extra=dict(mask_local_qubits=mq))
    spam=[]
    for nm in ('spam12_zeros','spam12_ones'):
        qc=ctx.run['isa'][nm]; buf=io.BytesIO(); qpy.dump(qc,buf); by=buf.getvalue(); open(os.path.join(QD,nm+'.qpy'),'wb').write(by)
        spam.append(dict(name=nm,arm='spam',qpy_sha256=hashlib.sha256(by).hexdigest(),qpy_file='qpy/'+nm+'.qpy'))
    byn={c['name']:c for c in circs}
    # A job
    A=[dict(circuit=s['name'],arm='spam',shots=1024) for s in spam]
    items=[]
    for r in range(4):
        rows=[]
        for sd in INST:
            rows+=[('none',f'none__i{sd}',SH['none']//4),('none_aa',f'none__i{sd}',SH['none_aa']//4),('merged',f'merged__i{sd}__f{r}',SH['merged']//4),
                   ('explicit',f'explicit__i{sd}__f{r}',SH['explicit']//4),('explicit_delay',f'explicit_delay__i{sd}__f{r}',SH['explicit_delay']//4),
                   ('leak_nomask',f'leak_nomask__i{sd}__f{r}',SH['leak']//4),('leak_mask',f'leak_mask__i{sd}__f{r}',SH['leak']//4)]
        for p in np.random.default_rng(20261202+r).permutation(len(rows)):
            arm,cn,sh=rows[p]; A.append(dict(circuit=cn,arm=arm,shots=sh,round=r))
    A+=[dict(circuit=s['name'],arm='spam',shots=1024) for s in spam]
    B,Cj=[],[]
    for r in range(4):
        for sd in INST: B.append(dict(circuit=f'none__i{sd}',arm='runtime_twirl',shots=SH['B']//4,round=r)); Cj.append(dict(circuit=f'none__i{sd}',arm='none_C',shots=SH['C']//4,round=r))
    man=dict(backend='ibm_kingston',ring12=RING,layout_logical_to_physical=[52,53,55,71,72,74,58,73,75,51,54,59],instances=list(INST),calibration_for_prediction='7. futás (results_hw6) calibration_at_job_time',
             plan_sha256_file='terv_q2.sha256',circuits=circs,spam=spam,
             jobs=dict(A=dict(tag='d2d_q2a',runtime_options=dict(twirling_enable_gates=False,twirling_enable_measure=False,dynamical_decoupling_enable=False),pubs=A),
                       B=dict(tag='d2d_q2b',runtime_options=dict(twirling_enable_gates=True,twirling_enable_measure=False,dynamical_decoupling_enable=False,num_randomizations='auto',shots_per_randomization='auto'),pubs=B),
                       C=dict(tag='d2d_q2c',runtime_options=dict(twirling_enable_gates=False,twirling_enable_measure=False,dynamical_decoupling_enable=False),pubs=Cj)))
    for k,j in man['jobs'].items(): j['n_pubs']=len(j['pubs']); j['total_shots']=sum(p['shots'] for p in j['pubs'])
    man['total_shots']=sum(j['total_shots'] for j in man['jobs'].values())
    open(os.path.join(OUT,'circuits_manifest.json'),'w',encoding='utf-8',newline='\n').write(json.dumps(man,sort_keys=True,indent=1)+'\n')
    tc=dict(per_frame=timing,max_ops_cz_start_diff_s=max(t['ops_level']['max_abs_cz_start_diff_s'] for t in timing),max_ops_duration_diff_s=max(abs(t['ops_level']['duration_diff_s']) for t in timing),
            max_rendered_cz_start_diff_dt=max(t['rendered']['max_abs_cz_start_diff_dt'] for t in timing),max_rendered_duration_diff_dt=max(abs(t['rendered']['duration_diff_dt']) for t in timing),
            total_shortfall_segments=sum(t['shortfall_segments'] for t in timing),mean_delay_segments=float(np.mean([t['delay_segments'] for t in timing])),
            mean_duration_explicit_us=float(np.mean([t['rendered']['duration_explicit_us'] for t in timing])),mean_duration_delay_us=float(np.mean([t['rendered']['duration_delay_us'] for t in timing])))
    json.dump(tc,open(os.path.join(OUT,'timing_check.json'),'w',indent=1) if False else open(os.path.join(OUT,'timing_check.json'),'w'),indent=1,sort_keys=True)
    print(len(circs),'áramkör; A',man['jobs']['A']['n_pubs'],'pub',man['jobs']['A']['total_shots'],'lövés; B',man['jobs']['B']['total_shots'],'C',man['jobs']['C']['total_shots'],'; összes',man['total_shots'])
    print({k:v for k,v in tc.items() if k!='per_frame'})
if __name__=='__main__': main()
