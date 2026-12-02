#!/usr/bin/env python
"""run_ibm_q1.py: a Q1 (3. hullám) egyetlen jobja az IBM ibm_kingston gépére. A results_hw6/hw/run_ibm_hw6.py származéka (ugyanaz a
tag-séma, jóslat-ellenőrzés, megerősítés, elszámolt-idő becslés), de a csomag itt a q1/circuits_manifest.json + q1/qpy/ kész ISA-áramkörei:
EGY job, a pubok a manifest sorrendjében. EZT A FÁJLT NEM A SZIMULÁCIÓS ÜGYNÖK FUTTATJA; a szimulációs ügynök nem hívta a szolgáltatást.

Az IBM-fiók megadása: ugyanúgy, mint a hw6-nál (QiskitRuntimeService() a mentett fiókból / környezeti változókból); token nincs a fájlban.

Használat:
    python run_ibm_q1.py --dry-run                  # helyi: FakeKingston targetjén validál (gate-támogatás, delay-igazítás, dt, időtartam,
                                                    #   átfordítás-invariancia) és kiírja a becsült QPU-időt; fiók nem kell; semmit nem küld
    python run_ibm_q1.py --dry-run --real-backend   # ugyanez a VALÓDI backend targetjén (fiók kell; a hívást a koordinátor futtatja)
    python run_ibm_q1.py --submit                   # ELLENŐRZÉS (qpy-hash-ek, jóslatfájl, szkriptek), megerősítés ('igen'), majd 1 job
    python run_ibm_q1.py --fetch [JOB_ID]           # nyers counts mentése runs/.../q1_counts.json (az eval_q1.py bemenete)
Beküldéskor ellenőrzi: (1) a manifest minden qpy-fájljának SHA-256-ját; (2) a contrasts_q1.json SHA-256-ját a .sha256 fájl ellen, és hogy a
benne rögzített terv-, manifest-, predictions_q1-, szkript-hash-ek egyeznek a fájlok mostani hash-ével. Eltérés esetén LEÁLL.
Runtime-opciók: twirling.enable_gates=False, twirling.enable_measure=False, dynamical_decoupling.enable=False; ezt naplózza és a jobtagek mellé menti.
"""
import argparse, hashlib, io, json, math, os, sys, time
HERE=os.path.dirname(os.path.abspath(__file__))
BACKEND="ibm_kingston"; REP_DELAY_S=250e-6
BILL_SLOPE,BILL_FIXED,BILL_PROP=1.047,3.95,1.290
BUDGET_S=80.0
PRED_JSON="contrasts_q1.json"; PRED_SHA="contrasts_q1.sha256"
def file_sha256(p):
    with open(p,'rb') as f: return hashlib.sha256(f.read()).hexdigest()
def billed_estimate(m): return max(BILL_SLOPE*m+BILL_FIXED,BILL_PROP*m)
def job_tags_for(h): return ["d2d_q1","psha_a_"+h[:32],"psha_b_"+h[32:]]
def load_manifest(): return json.load(open(os.path.join(HERE,'circuits_manifest.json')))
def verify_all():
    """SystemExit, ha bármi nem egyezik. Vissza: a contrasts_q1.json SHA-256-ja."""
    man=load_manifest()
    for c in list(man['circuits'])+list(man['spam']):
        p=os.path.join(HERE,c['qpy_file'])
        if not os.path.isfile(p): raise SystemExit(f"hiányzó qpy: {p}; semmit nem küldtem be.")
        if file_sha256(p)!=c['qpy_sha256']: raise SystemExit(f"a(z) {c['qpy_file']} SHA-256-ja nem egyezik a manifestben rögzítettel; semmit nem küldtem be.")
    pj,ps=os.path.join(HERE,PRED_JSON),os.path.join(HERE,PRED_SHA)
    if not (os.path.isfile(pj) and os.path.isfile(ps)): raise SystemExit("nincs rögzített kontrasztjóslat (contrasts_q1.json/.sha256); semmit nem küldtem be.")
    h=file_sha256(pj); want=open(ps).read().split()[0].lower()
    if h!=want: raise SystemExit(f"a contrasts_q1.json SHA-256-ja ({h}) nem egyezik a rögzítettel ({want}); semmit nem küldtem be.")
    rec=json.load(open(pj,encoding='utf-8'))['hashes']
    chk=[('terv_q1_v2_md',os.path.join(HERE,'terv_q1_v2.md')),('manifest',os.path.join(HERE,'circuits_manifest.json')),('predictions_q1_json',os.path.join(os.path.dirname(HERE),'predictions_q1.json'))]
    chk+=[('scripts/'+k,os.path.join(HERE,k)) for k in rec['scripts'] if k!='run_ibm_q1.py' or True]
    for name,path in chk:
        r=rec['scripts'][name.split('/')[1]] if name.startswith('scripts/') else rec[name]
        if file_sha256(path)!=r: raise SystemExit(f"a(z) {os.path.basename(path)} SHA-256-ja nem egyezik a contrasts_q1.json-ban rögzítettel; semmit nem küldtem be.")
    # a predictions_q1.sha256 is
    ps2=os.path.join(os.path.dirname(HERE),'predictions_q1.sha256')
    if open(ps2).read().split()[0]!=rec['predictions_q1_json']: raise SystemExit("predictions_q1.sha256 nem egyezik; semmit nem küldtem be.")
    return h
def load_circuits(man):
    from qiskit import qpy
    out={}
    for c in list(man['circuits'])+list(man['spam']):
        with open(os.path.join(HERE,c['qpy_file']),'rb') as f: out[c['name']]=qpy.load(f)[0]
    return out
def plan_budget(man,circs):
    dur={c['name']:c['duration_us']*1e-6 for c in man['circuits']}
    model=0.0
    for p in man['pubs']:
        d=dur.get(p['circuit'],3.0e-6)
        model+=p['shots']*(d+REP_DELAY_S)
    return model,billed_estimate(model)
def dry_run(real):
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    man=load_manifest(); circs=load_circuits(man)
    if real:
        from qiskit_ibm_runtime import QiskitRuntimeService
        backend=QiskitRuntimeService().backend(BACKEND); label=backend.name+" (VALÓDI target)"
    else:
        from qiskit_ibm_runtime.fake_provider import FakeKingston
        backend=FakeKingston(); label="FakeKingston (helyi modell)"
    tgt=backend.target; tc=tgt.timing_constraints(); bad=[]
    print(f"target: {label}; dt={tgt.dt}; granularity={tc.granularity}, min_length={tc.min_length}, acquire_alignment={tc.acquire_alignment}, pulse_alignment={tc.pulse_alignment}")
    if abs(tgt.dt-4e-9)>1e-12: bad.append(f"a target dt-je ({tgt.dt}) eltér a szimulációban feltételezett 4 ns-tól: az időzítés eltolódik!")
    pm=generate_preset_pass_manager(optimization_level=0,target=tgt)
    for name,qc in circs.items():
        for ci in qc.data:
            nm=ci.operation.name; qs=tuple(qc.find_bit(q).index for q in ci.qubits)
            if nm=='barrier': continue
            if nm=='delay':
                d=ci.operation.duration
                if d%tc.granularity: bad.append(f"{name}: delay {d} dt nem igazított"); 
                if d<tc.min_length: bad.append(f"{name}: delay {d} dt < min_length")
            elif not tgt.instruction_supported(nm,qs): bad.append(f"{name}: {nm}{qs} nem támogatott a targeten")
        t=pm.run(qc); a,b=dict(qc.count_ops()),dict(t.count_ops())
        a.pop('barrier',None); b.pop('barrier',None)
        if a!=b: bad.append(f"{name}: az opt0 átfordítás megváltoztatta a műveleteket: {a} -> {b}")
    man_d={c['name']:c['duration_us'] for c in man['circuits']}
    for c in man['circuits']:
        est=circs[c['name']].estimate_duration(tgt,unit='dt')*tgt.dt*1e6
        if abs(est-c['duration_us'])>0.5: bad.append(f"{c['name']}: a target szerinti időtartam {est:.2f} µs, a manifest {c['duration_us']:.2f} µs")
    model,billed=plan_budget(man,circs)
    print(f"pubok: {len(man['pubs'])}, összes lövés: {man['total_shots']}; modellidő {model:.1f} s, becsült ELSZÁMOLT idő {billed:.1f} s (keret {BUDGET_S:.0f} s) -> {'BELEFÉR' if billed<=BUDGET_S else 'NEM FÉR BELE'}")
    print("problémák:" if bad else "nincs probléma.")
    for b in bad[:40]: print("  -",b)
    print("Semmit nem küldtem be.")
    return not bad
def submit(yes=False):
    h=verify_all()
    tags=job_tags_for(h); print(f"rögzített jóslat rendben: {PRED_JSON} SHA-256 {h}; job-tagek: {tags}")
    man=load_manifest(); circs=load_circuits(man); model,billed=plan_budget(man,circs)
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    backend=QiskitRuntimeService().backend(BACKEND)
    print(f"gép: {backend.name}; pubok: {len(man['pubs'])}; lövés: {man['total_shots']}; becsült ELSZÁMOLT idő {billed:.0f} s (keret {BUDGET_S:.0f} s)")
    opts=dict(twirling_enable_gates=False,twirling_enable_measure=False,dynamical_decoupling_enable=False)
    print("Runtime-opciók (kikapcsolva):",opts)
    if billed>BUDGET_S: raise SystemExit("a becsült idő meghaladja a keretet; nem küldök be.")
    if not yes:
        ans=input("A beküldés QPU-időt fogyaszt. Ha biztosan be akarod küldeni, írd be: igen > ")
        if ans.strip().lower()!="igen": print("Megszakítva: semmit nem küldtem be."); return
    sampler=SamplerV2(mode=backend)
    sampler.options.max_execution_time=int(math.ceil(2.0*billed+20))
    sampler.options.dynamical_decoupling.enable=False
    sampler.options.twirling.enable_gates=False
    sampler.options.twirling.enable_measure=False
    sampler.options.environment.job_tags=tags
    job=sampler.run([(circs[p['circuit']],None,int(p['shots'])) for p in man['pubs']])
    run_dir=os.path.join(HERE,'runs','submit_'+time.strftime('%Y%m%d_%H%M%S')); os.makedirs(run_dir,exist_ok=True)
    rec=dict(job_id=job.job_id(),backend=backend.name,submitted_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),job_tags=tags,contrasts_sha256=h,
             manifest_sha256=file_sha256(os.path.join(HERE,'circuits_manifest.json')),runtime_options=opts,n_pubs=len(man['pubs']),total_shots=man['total_shots'])
    try: rec['calibration_at_submit']=backend.properties().to_dict()
    except Exception as e: rec['calibration_error']=repr(e)
    json.dump(rec,open(os.path.join(run_dir,'submission.json'),'w'),indent=1,default=str)
    print("JOB:",job.job_id(),"| beküldési jegyzőkönyv:",run_dir)
def fetch(job_id):
    from qiskit_ibm_runtime import QiskitRuntimeService
    svc=QiskitRuntimeService()
    if not job_id:
        runs=sorted(os.listdir(os.path.join(HERE,'runs'))); d=os.path.join(HERE,'runs',runs[-1]); job_id=json.load(open(os.path.join(d,'submission.json')))['job_id']
    job=svc.job(job_id); res=job.result(); man=load_manifest()
    pubs=[]
    for p,r in zip(man['pubs'],res):
        data=r.data; reg=getattr(data,'c',None)
        if reg is None: reg=next(iter(data.values()))
        pubs.append(dict(circuit=p['circuit'],shots=p['shots'],role=p.get('role','arm'),counts={k:int(v) for k,v in reg.get_counts().items()}))
    d=os.path.join(HERE,'runs',f'fetch_{job_id}'); os.makedirs(d,exist_ok=True)
    try: tags=list(job.tags() if callable(job.tags) else job.tags)
    except Exception as e: tags=repr(e)
    json.dump(dict(job_id=job_id,job_tags=tags,pubs=pubs),open(os.path.join(d,'q1_counts.json'),'w'))
    print("mentve:",os.path.join(d,'q1_counts.json'),"\nkiértékelés: python eval_q1.py",os.path.join(d,'q1_counts.json'),"--out",os.path.join(d,'eredmeny.json'))
def main():
    for st in (sys.stdout,sys.stderr):
        try: st.reconfigure(encoding='utf-8',errors='replace')
        except Exception: pass
    ap=argparse.ArgumentParser(); ap.add_argument('--dry-run',action='store_true'); ap.add_argument('--real-backend',action='store_true')
    ap.add_argument('--submit',action='store_true'); ap.add_argument('--yes',action='store_true'); ap.add_argument('--fetch',nargs='?',const='',default=None); ap.add_argument('--verify',action='store_true')
    a=ap.parse_args()
    if a.verify: print("hash-ellenőrzés OK:",verify_all()); return
    if a.submit: submit(a.yes); return
    if a.fetch is not None: fetch(a.fetch); return
    ok=dry_run(a.real_backend); sys.exit(0 if ok else 1)
if __name__=='__main__': main()
