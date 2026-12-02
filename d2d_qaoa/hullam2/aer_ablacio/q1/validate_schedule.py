"""A manifest áramkörei a FakeKingston targetjén: gate/coupling érvényesség, delay-igazítás (timing constraints), és a Qiskit ALAP ütemezés időtartama a saját (core.py) időtartamhoz képest. Hálózati hívás nincs."""
import sys, os, json; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__))
from qiskit import qpy
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import ALAPScheduleAnalysis, ConstrainedReschedule
from qiskit_ibm_runtime.fake_provider import FakeKingston
fk=FakeKingston(); tgt=fk.target
man=json.load(open(os.path.join(HERE,'circuits_manifest.json')))
print('target.dt',tgt.dt,'timing_constraints',tgt.timing_constraints())
tc=tgt.timing_constraints(); gran=tc.granularity; mind=tc.min_length; align=tc.acquire_alignment; pul=tc.pulse_alignment
bad=dict(unsupported=0,delay_gran=0,delay_min=0,dur_mismatch=0); worst=0.0; n=0; rows=[]
for c in man['circuits']:
    qc=qpy.load(open(os.path.join(HERE,c['qpy_file']),'rb'))[0]
    for ci in qc.data:
        nm=ci.operation.name; qs=tuple(qc.find_bit(q).index for q in ci.qubits)
        if nm in ('barrier',): continue
        if nm=='delay':
            d=ci.operation.duration
            if d%gran: bad['delay_gran']+=1
            if d<mind: bad['delay_min']+=1
        elif not tgt.instruction_supported(nm,qs): bad['unsupported']+=1
    # Qiskit ALAP-ütemezés: a delay-ekkel kitöltött áramkör hossza
    try:
        dur=qc.estimate_duration(tgt,unit='dt')*tgt.dt*1e6
        PassManager([ALAPScheduleAnalysis(target=tgt)]).run(qc)   # az ütemező elemzés is lefut
    except Exception as e:
        rows.append((c['name'],'ERR '+str(e)[:80])); continue
    diff=dur-c['duration_us']; worst=max(worst,abs(diff)); n+=1
    if abs(diff)>0.5: bad['dur_mismatch']+=1; rows.append((c['name'],round(c['duration_us'],2),round(dur,2)))
print('circuits checked',n,'problems',bad,'worst |Δduration| µs',round(worst,3)); print(rows[:12])
json.dump(dict(problems=bad,worst_abs_duration_diff_us=worst,checked=n,timing=dict(granularity=gran,min_length=mind,acquire_alignment=align,pulse_alignment=pul),examples=rows[:12]),open(os.path.join(HERE,'schedule_validation.json'),'w'),indent=1)
