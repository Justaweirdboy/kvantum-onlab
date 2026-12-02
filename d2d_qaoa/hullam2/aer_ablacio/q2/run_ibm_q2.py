#!/usr/bin/env python
"""run_ibm_q2.py: a Q2 három jobja (A -> B -> C) az IBM ibm_kingston gépére. A q1/run_ibm_q1.py származéka (ugyanaz a tag-séma és jóslat-ellenőrzés),
javításokkal: (1) a --dry-run, --submit, --fetch, --verify kölcsönösen kizárják egymást; (2) dupla beküldés elleni védelem: leáll, ha van helyi runs/submit_*
vagy szerveroldali d2d_q2* tagű job; (3) --fetch ellenőrzi a pubok számát és lövésszámát, menti a job.metrics()-et és a kalibrációt;
(4) verify_all minden hash-elt fájlt ellenőriz (a tervet és a Q1-hivatkozásokat is). Tagek: d2d_q2a / d2d_q2b / d2d_q2c + psha_a_/psha_b_ (a contrasts_q2.json hash-e két részben).
A szimulációs ügynök nem hívta a szolgáltatást; a valódi dry-runt és a beküldést a koordinátor végzi. Fiók: QiskitRuntimeService() a mentett fiókból; token nincs a fájlban.
v2 (terv_q2_v2.md): --dry-run hívja a verify_all-t; --submit --jobs B,C (részleges folytatás), betűnkénti duplikáció-védelem (helyi submission.json + szerveroldali d2d_q2<betű> tag, service.jobs(job_tags=...)),
a B job twirl-opciói explicit módon beállítva, a ténylegesen beállított options naplózva/mentve; a --fetch jobonként azonnal ír, ellenőrzi a tageket/backendet, a kalibrációt a job idejére menti.
Használat:
    python run_ibm_q2.py --dry-run [--real-backend]    # validálás a backend targetjén (FakeKingston, ill. valódi), beküldés nélkül
    python run_ibm_q2.py --verify                      # csak a hash-ellenőrzés
    python run_ibm_q2.py --submit [--yes]              # ellenőrzés + védelmek + megerősítés ('igen'), majd A, B, C egymás után
    python run_ibm_q2.py --fetch [A_ID B_ID C_ID]      # counts + job.metrics() + kalibráció mentése runs/fetch_*/ alá
Runtime-opciók jobonként: A, C: twirling.enable_gates=False, enable_measure=False, dynamical_decoupling.enable=False. B: twirling.enable_gates=True,
enable_measure=False, dynamical_decoupling.enable=False. Ezeket naplózza.
"""
import argparse, glob, hashlib, json, math, os, sys, time
HERE=os.path.dirname(os.path.abspath(__file__)); AER=os.path.dirname(HERE); Q1=os.path.join(AER,'q1')
BACKEND="ibm_kingston"; REP_DELAY_S=250e-6; BILL_SLOPE,BILL_FIXED,BILL_PROP=1.047,3.95,1.290
BUDGET_S=35.0
PRED_JSON="contrasts_q2.json"; PRED_SHA="contrasts_q2.sha256"
def file_sha256(p):
    with open(p,'rb') as f: return hashlib.sha256(f.read()).hexdigest()
def billed(m): return max(BILL_SLOPE*m+BILL_FIXED,BILL_PROP*m)
def tags_for(job,h): return ["d2d_q2"+job.lower(),"psha_a_"+h[:32],"psha_b_"+h[32:]]
def load_manifest(): return json.load(open(os.path.join(HERE,'circuits_manifest.json')))
def verify_all():
    man=load_manifest()
    for c in list(man['circuits'])+list(man['spam']):
        p=os.path.join(HERE,c['qpy_file'])
        if not os.path.isfile(p): raise SystemExit(f"hiányzó qpy: {p}; semmit nem küldtem be.")
        if file_sha256(p)!=c['qpy_sha256']: raise SystemExit(f"a(z) {c['qpy_file']} SHA-256-ja nem egyezik a manifestben rögzítettel; semmit nem küldtem be.")
    pj,ps=os.path.join(HERE,PRED_JSON),os.path.join(HERE,PRED_SHA)
    if not (os.path.isfile(pj) and os.path.isfile(ps)): raise SystemExit("nincs rögzített kontrasztjóslat; semmit nem küldtem be.")
    h=file_sha256(pj); want=open(ps).read().split()[0].lower()
    if h!=want: raise SystemExit(f"a contrasts_q2.json SHA-256-ja ({h}) nem egyezik a rögzítettel ({want}); semmit nem küldtem be.")
    H=json.load(open(pj,encoding='utf-8'))['hashes']
    chk=[('terv_q2_md',os.path.join(HERE,'terv_q2.md')),('terv_q2_v2_md',os.path.join(HERE,'terv_q2_v2.md')),('manifest',os.path.join(HERE,'circuits_manifest.json')),('timing_check_json',os.path.join(HERE,'timing_check.json')),
         ('schedule_validation_json',os.path.join(HERE,'schedule_validation_q2.json')),('predictions_q1_json',os.path.join(AER,'predictions_q1.json')),
         ('hashes_q1_sha256',os.path.join(Q1,'hashes_q1.sha256')),('fit_M1_json',os.path.join(AER,'fit_M1.json'))]
    chk+=[(f'scripts/{k}',os.path.join(HERE,k)) for k in H['scripts']]+[(f'q1_scripts/{k}',os.path.join(Q1,k)) for k in H['q1_scripts']]+[(f'model_scripts/{k}',os.path.join(AER,k)) for k in H['model_scripts']]
    for name,path in chk:
        r=H[name] if '/' not in name else H[name.split('/')[0]][name.split('/')[1]]
        if not os.path.isfile(path) or file_sha256(path)!=r: raise SystemExit(f"a(z) {name} ({os.path.basename(path)}) SHA-256-ja nem egyezik a contrasts_q2.json-ban rögzítettel; semmit nem küldtem be.")
    # a Q1 hash-lista maga is teljesen egyezzen
    for line in open(os.path.join(Q1,'hashes_q1.sha256')):
        if not line.strip(): continue
        hh,fn=line.split(None,1); fn=fn.strip().lstrip('*')
        if file_sha256(os.path.join(Q1,fn))!=hh: raise SystemExit(f"a Q1 hash-lista tétele nem egyezik: {fn}; semmit nem küldtem be.")
    return h
def load_circuits(man):
    from qiskit import qpy
    out={}
    for c in list(man['circuits'])+list(man['spam']):
        with open(os.path.join(HERE,c['qpy_file']),'rb') as f: out[c['name']]=qpy.load(f)[0]
    return out
def job_budget(man,j,circs):
    dur={c['name']:c['duration_us']*1e-6 for c in man['circuits']}
    model=sum(p['shots']*(dur.get(p['circuit'],3.0e-6)+REP_DELAY_S) for p in man['jobs'][j]['pubs']); return model,billed(model)
def dry_run(real):
    h0=verify_all(); print('hash-ellenőrzés OK:',h0)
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
    if abs(tgt.dt-4e-9)>1e-12: bad.append(f"a target dt-je ({tgt.dt}) eltér a szimulációban feltételezett 4 ns-tól!")
    pm=generate_preset_pass_manager(optimization_level=0,target=tgt)
    for name,qc in circs.items():
        for ci in qc.data:
            nm=ci.operation.name; qs=tuple(qc.find_bit(q).index for q in ci.qubits)
            if nm=='barrier': continue
            if nm=='delay':
                d=ci.operation.duration
                if d%max(tc.granularity,1): bad.append(f"{name}: delay {d} dt nem igazított")
                if d<tc.min_length: bad.append(f"{name}: delay {d} dt < min_length")
            elif not tgt.instruction_supported(nm,qs): bad.append(f"{name}: {nm}{qs} nem támogatott")
        t=pm.run(qc); a,b=dict(qc.count_ops()),dict(t.count_ops()); a.pop('barrier',None); b.pop('barrier',None)
        if a!=b: bad.append(f"{name}: az opt0 átfordítás megváltoztatta a műveleteket")
    tot=0.0
    for c in man['circuits']:
        est=circs[c['name']].estimate_duration(tgt,unit='dt')*tgt.dt*1e6
        if abs(est-c['duration_us'])>0.5: bad.append(f"{c['name']}: target szerinti idő {est:.2f} µs, manifest {c['duration_us']:.2f} µs")
    for j in ('A','B','C'):
        model,b=job_budget(man,j,circs); tot+=b
        print(f"{j} job: pubok {man['jobs'][j]['n_pubs']}, lövés {man['jobs'][j]['total_shots']}, tag {man['jobs'][j]['tag']}, opciók {man['jobs'][j]['runtime_options']}, modellidő {model:.1f} s, becsült elszámolt {b:.1f} s")
    print(f"összes becsült elszámolt idő {tot:.1f} s (keret {BUDGET_S:.0f} s) -> {'BELEFÉR' if tot<=BUDGET_S else 'NEM FÉR BELE'}")
    print("problémák:" if bad else "nincs probléma.")
    for b in bad[:40]: print("  -",b)
    print("Semmit nem küldtem be."); return not bad
def local_letters():
    """Azok a betűk, amelyek job-ja már szerepel valamelyik helyi runs/*/submission.json-ban."""
    got={}
    for p in glob.glob(os.path.join(HERE,'runs','submit_*','submission.json')):
        try: rec=json.load(open(p))
        except Exception: continue
        for j,v in (rec.get('jobs') or {}).items(): got.setdefault(j,[]).append((p,v.get('job_id')))
    return got
def guard_duplicates(service,letters):
    """Betűnként: leáll, ha helyi submission.json tartalmazza a betű jobját, vagy a szerveren van d2d_q2<betű> tagű job (job_tags szűrő, tartalék: limit nélküli pásztázás)."""
    loc=local_letters()
    for j in letters:
        if j in loc: raise SystemExit(f"dupla beküldés elleni védelem: a(z) {j} job már szerepel a helyi jegyzőkönyvben ({loc[j][0][0]}, {loc[j][0][1]}); nem küldök be.")
    for j in letters:
        tag="d2d_q2"+j.lower(); found=None
        try:
            for jb in service.jobs(limit=50,job_tags=[tag]): found=jb.job_id(); break
        except Exception:
            try:
                for jb in service.jobs(limit=None):
                    tg=jb.tags; tg=list(tg() if callable(tg) else (tg or []))
                    if tag in tg: found=jb.job_id(); break
            except Exception as e: raise SystemExit(f"a szerveroldali duplikáció-ellenőrzés nem sikerült ({e!r}); biztonsági okból nem küldök be.")
        if found: raise SystemExit(f"dupla beküldés elleni védelem: a szerveren már van {tag} tagű job ({found}); nem küldök be.")
def options_snapshot(s):
    o=s.options
    try: return json.loads(json.dumps(o.model_dump() if hasattr(o,'model_dump') else o.__dict__,default=str))
    except Exception: return dict(repr=repr(o))
def submit(yes=False,letters=('A','B','C')):
    h=verify_all(); man=load_manifest(); circs=load_circuits(man)
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    svc=QiskitRuntimeService(); guard_duplicates(svc,letters); backend=svc.backend(BACKEND)
    tot=0.0
    for j in letters:
        m,b=job_budget(man,j,circs); tot+=b; print(f"{j}: {man['jobs'][j]['n_pubs']} pub, {man['jobs'][j]['total_shots']} lövés, becsült elszámolt {b:.1f} s, opciók {man['jobs'][j]['runtime_options']}, tagek {tags_for(j,h)}")
    print(f"gép: {backend.name}; jobok: {','.join(letters)}; összes becsült elszámolt idő {tot:.0f} s (keret {BUDGET_S:.0f} s); contrasts SHA-256 {h}")
    if tot>BUDGET_S: raise SystemExit("a becsült idő meghaladja a keretet; nem küldök be.")
    if not yes:
        if input(f"A beküldés QPU-időt fogyaszt ({len(letters)} job: {','.join(letters)}). Ha biztosan be akarod küldeni, írd be: igen > ").strip().lower()!="igen": print("Megszakítva: semmit nem küldtem be."); return
    run_dir=os.path.join(HERE,'runs','submit_'+time.strftime('%Y%m%d_%H%M%S')); os.makedirs(run_dir,exist_ok=True)
    rec=dict(contrasts_sha256=h,manifest_sha256=file_sha256(os.path.join(HERE,'circuits_manifest.json')),backend=backend.name,letters=list(letters),jobs={})
    try: rec['calibration_at_submit']=backend.properties().to_dict()
    except Exception as e: rec['calibration_error']=repr(e)
    json.dump(rec,open(os.path.join(run_dir,'submission.json'),'w'),indent=1,default=str)
    for j in letters:
        o=man['jobs'][j]['runtime_options']; m,b=job_budget(man,j,circs)
        s=SamplerV2(mode=backend); s.options.max_execution_time=int(math.ceil(2.0*b+20))
        s.options.dynamical_decoupling.enable=bool(o['dynamical_decoupling_enable'])
        s.options.twirling.enable_gates=bool(o['twirling_enable_gates']); s.options.twirling.enable_measure=bool(o['twirling_enable_measure'])
        if j=='B':      # a Runtime-twirl B job: explicit beállítás (a 3. futás d2d_hw2_template.py:733-736 szerint is gates be, measure ki, num_randomizations auto)
            s.options.twirling.num_randomizations="auto"; s.options.twirling.shots_per_randomization="auto"
        s.options.environment.job_tags=tags_for(j,h)
        snap=options_snapshot(s); print(f"{j}: a ténylegesen beállított options: {json.dumps(snap,default=str)[:600]}")
        job=s.run([(circs[p['circuit']],None,int(p['shots'])) for p in man['jobs'][j]['pubs']])
        rec['jobs'][j]=dict(job_id=job.job_id(),tags=tags_for(j,h),runtime_options=o,options_actual=snap,submitted_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),n_pubs=man['jobs'][j]['n_pubs'],total_shots=man['jobs'][j]['total_shots'])
        json.dump(rec,open(os.path.join(run_dir,'submission.json'),'w'),indent=1,default=str); print("JOB",j,job.job_id())
    print("jegyzőkönyv:",run_dir)
def fetch(ids):
    from qiskit_ibm_runtime import QiskitRuntimeService
    svc=QiskitRuntimeService(); man=load_manifest(); h=file_sha256(os.path.join(HERE,PRED_JSON)); L=('A','B','C')
    if ids:
        if len(ids)!=3: raise SystemExit("3 job-azonosító kell (A B C)")
        idmap=dict(zip(L,ids))
    else:
        loc=local_letters()
        if not loc: raise SystemExit("nincs mentett beküldési jegyzőkönyv (runs/submit_*/submission.json); add meg a három job-azonosítót: --fetch A_ID B_ID C_ID")
        idmap={}
        for j in L:
            if j not in loc: raise SystemExit(f"a(z) {j} job nincs egyik beküldési jegyzőkönyvben sem; add meg az azonosítókat kézzel")
            if len({x[1] for x in loc[j]})>1: raise SystemExit(f"a(z) {j} job több különböző azonosítóval szerepel a jegyzőkönyvekben ({[x for x in loc[j]]}); add meg kézzel")
            idmap[j]=loc[j][0][1]
    d=os.path.join(HERE,'runs','fetch_'+idmap['A']); os.makedirs(d,exist_ok=True); problems=[]; out={}; meta={}
    for j in L:
        job=svc.job(idmap[j]); res=job.result(); pubs=[]; exp=man['jobs'][j]['pubs']
        if len(res)!=len(exp): problems.append(f"{j}: {len(res)} pub a {len(exp)} helyett")
        for p,r in zip(exp,res):
            data=r.data; reg=getattr(data,'c',None)
            if reg is None: reg=next(iter(data.values()))
            cnt={k:int(v) for k,v in reg.get_counts().items()}
            if sum(cnt.values())!=p['shots']: problems.append(f"{j}/{p['circuit']}: {sum(cnt.values())} lövés a {p['shots']} helyett")
            pubs.append(dict(circuit=p['circuit'],arm=p['arm'],shots=p['shots'],round=p.get('round'),counts=cnt))
        try: tg=job.tags; tg=list(tg() if callable(tg) else tg)
        except Exception as e: tg=repr(e)
        if isinstance(tg,list) and sorted(tg)!=sorted(tags_for(j,h)): problems.append(f"{j}: a job tagjei ({tg}) nem egyeznek a vártakkal ({tags_for(j,h)})")
        try: bn=job.backend().name
        except Exception as e: bn=repr(e)
        if bn!=BACKEND: problems.append(f"{j}: a backend {bn}, nem {BACKEND}")
        try: met=job.metrics()
        except Exception as e: met=repr(e)
        cal=None
        try: cal=svc.backend(BACKEND).properties(datetime=job.creation_date).to_dict()
        except Exception as e:
            try: cal=dict(note='a job idejére nem sikerült, a jelenlegi kalibráció: '+repr(e),properties=svc.backend(BACKEND).properties().to_dict())
            except Exception as e2: cal=repr(e2)
        out[j]=pubs; meta[j]=dict(job_id=idmap[j],tags=tg,backend=bn,metrics=met,creation_date=str(getattr(job,'creation_date',None)))
        json.dump(dict(pubs=pubs),open(os.path.join(d,f'job_{j}_counts.json'),'w')); json.dump(dict(meta=meta[j],calibration_at_job_time=cal),open(os.path.join(d,f'job_{j}_meta.json'),'w'),indent=1,default=str)   # jobonként azonnal
        print(j,"mentve")
    json.dump(dict(jobs=out,problems=problems),open(os.path.join(d,'q2_counts.json'),'w')); json.dump(meta,open(os.path.join(d,'job_meta.json'),'w'),indent=1,default=str)
    print("problémák:",problems or "nincs"); print("kiértékelés: python eval_q2.py",os.path.join(d,'q2_counts.json'),"--out",os.path.join(d,'eredmeny.json'))
def main():
    for st in (sys.stdout,sys.stderr):
        try: st.reconfigure(encoding='utf-8',errors='replace')
        except Exception: pass
    ap=argparse.ArgumentParser(); g=ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--dry-run',action='store_true'); g.add_argument('--submit',action='store_true'); g.add_argument('--fetch',nargs='*',metavar='JOB_ID'); g.add_argument('--verify',action='store_true')
    ap.add_argument('--real-backend',action='store_true'); ap.add_argument('--yes',action='store_true'); ap.add_argument('--jobs',default=None,help='csak --submit mellett: vesszővel elválasztott betűk (alapértelmezés A,B,C)'); a=ap.parse_args()
    if a.jobs is not None and not a.submit: ap.error('--jobs csak a --submit mellett érvényes')
    if a.real_backend and not a.dry_run: ap.error("--real-backend csak a --dry-run mellett értelmes")
    if a.yes and not a.submit: ap.error("--yes csak a --submit mellett értelmes")
    if a.verify: print("hash-ellenőrzés OK:",verify_all()); return
    if a.submit:
        L=tuple(x.strip().upper() for x in (a.jobs or 'A,B,C').split(',')) 
        if not set(L)<=set('ABC') or not L: ap.error('--jobs: A, B, C betűk')
        submit(a.yes,L); return
    if a.fetch is not None: fetch(a.fetch); return
    sys.exit(0 if dry_run(a.real_backend) else 1)
if __name__=='__main__': main()
