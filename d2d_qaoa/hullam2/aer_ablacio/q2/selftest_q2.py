"""eval_q2.py önteszt (terv_q2_v2.md szabályai) a modellből mintavételezett countsokon -> eval_selftest.md. Minden döntési kimenet: H1a/H1b/H1c minden ága, s 'nem értelmezett',
H2 (összevont-szerű, explicit-szerű, köztes, eldöntetlen a H4 miatt), H3 (nincs jel / kimutatva / nem értelmezhető), H4; plusz a szivárgásbecslő torzítása."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import json
import numpy as np
import q2_common as Q, eval_q2 as E, q2_model as QM
import core as Cc, harness as Hh
man=json.load(open(os.path.join(HERE,'circuits_manifest.json'))); pred=json.load(open(os.path.join(HERE,'contrasts_q2.json'),encoding='utf-8'))
PRE=dict(np.load(os.path.join(HERE,'sim','central_pre.npz'))); ctx=Hh.Ctx(5,cal_run=7); RING=list(ctx.cal.phys); ro=ctx.cal.ro
def spam_pv(name,ones):
    mp=E.spam_map(man,name); p=np.array([1.0])
    for j in range(12):
        loc=RING.index(mp[j]); p1=(1-ro[loc][1]) if ones else ro[loc][0]; p=np.kron(np.array([1-p1,p1]),p)
    return p
def base(rt='merged'):
    pv=QM.model_pv(man,ro,PRE)
    for sd in Q.INST:
        n=f'none__i{sd}'; pv[('runtime_twirl',n)]=np.mean([pv[(rt,f'{rt}__i{sd}__f{f}')] for f in range(4)],0)
    pv[('spam','spam12_zeros')]=spam_pv('spam12_zeros',False); pv[('spam','spam12_ones')]=spam_pv('spam12_ones',True); return pv
def sample(pv,seed):
    rng=np.random.default_rng(seed); jobs={}
    for j in ('A','B','C'):
        L=[]
        for p in man['jobs'][j]['pubs']:
            q=pv[(p['arm'],p['circuit'])]; n=rng.multinomial(p['shots'],q/q.sum()); nz=np.nonzero(n)[0]
            L.append(dict(circuit=p['circuit'],arm=p['arm'],shots=p['shots'],round=p.get('round'),counts={format(int(i),'012b'):int(n[i]) for i in nz}))
        jobs[j]=L
    return jobs
def run(pv,seed): pr,sr,pp,sp=Q.accumulate(sample(pv,seed)); return E.evaluate(pr,sr,pp,sp,man,pred)
def leak(p,L):
    idx=np.arange(4096); out=p.copy()
    for j in range(12):
        marg=np.zeros(4096); np.add.at(marg,idx|(1<<j),out); out=(1-L)*out+L*marg
    return out
U4=np.full(4096,1/4096)
def mapall(pv,arm,fn,pair=None):
    for k in list(pv):
        if k[0]==arm: pv[k]=fn(k)
def fr(arm,k): return (arm,k[1].replace(k[0],arm))
rows=[]; ok=True
def case(name,pv,expect,seed):
    global ok
    r=run(pv,seed); d=r['decisions']; res={'H1a':d['H1a']['verdict'],'H1b':d['H1b']['verdict'],'H1c':d['H1c']['verdict'],'s':d['H1_desc']['s_status'],'H2':d['H2']['verdict'],'H3':d['H3']['verdict'],'H4':'áll' if d['H4']['holds'] else 'elbukik'}
    bad=[k for k,v in expect.items() if v not in res[k]]
    if bad: ok=False
    rows.append((name,res,expect,bad,d)); return r
B0=base('merged')
case('A) a modell jóslata (Runtime-twirl ≈ összevont)',B0,{'H1a':'impulzushatás kimutatva','H1b':'időhatás kimutatva','H1c':'főleg impulzus','s':'értelmezett','H2':'összevont-szerű','H3':'nincs kimutatható','H4':'áll'},1)
P=base('merged')
for sd in Q.INST:
    for f in range(4): P[('explicit',f'explicit__i{sd}__f{f}')]=P[('explicit_delay',f'explicit_delay__i{sd}__f{f}')]
case('B) explicit := explicit_delay (Δ_imp = 0): főleg idő',P,{'H1a':'nem kimutatható','H1c':'főleg idő'},2)
P=base('merged')
for sd in Q.INST:
    for f in range(4): P[('explicit',f'explicit__i{sd}__f{f}')],P[('explicit_delay',f'explicit_delay__i{sd}__f{f}')]=P[('explicit_delay',f'explicit_delay__i{sd}__f{f}')],P[('explicit',f'explicit__i{sd}__f{f}')]
case('C) explicit és explicit_delay felcserélve: H1a ellentétes',P,{'H1a':'ellentétes'},3)
P=base('merged')
for sd in Q.INST:
    for f in range(4): P[('merged',f'merged__i{sd}__f{f}')]=0.7*P[('merged',f'merged__i{sd}__f{f}')]+0.3*U4
case('D) merged elrontva: H1b ellentétes',P,{'H1b':'ellentétes'},4)
P=base('merged')
for sd in Q.INST:
    for f in range(4): P[('explicit_delay',f'explicit_delay__i{sd}__f{f}')]=(P[('explicit',f'explicit__i{sd}__f{f}')]+P[('merged',f'merged__i{sd}__f{f}')])/2
case('E) explicit_delay := (explicit+merged)/2: D ≈ 0, vegyes',P,{'H1c':'vegyes'},5)
P=base('merged')
for sd in Q.INST:
    for f in range(4): P[('explicit',f'explicit__i{sd}__f{f}')]=P[('merged',f'merged__i{sd}__f{f}')]
case('F) explicit := merged (összbüntetés 0): s nem értelmezett',P,{'s':'nem értelmezett'},6)
case('G) Runtime-twirl ≈ explicit-szerű',base('explicit'),{'H2':'explicit-szerű','H4':'áll'},7)
P=base('merged')
for sd in Q.INST: n=f'none__i{sd}'; P[('runtime_twirl',n)]=0.5*base('merged')[('runtime_twirl',n)]+0.5*base('explicit')[('runtime_twirl',n)]
case('H) Runtime-twirl a kettő között (λ ≈ 0,5): köztes',P,{'H2':'köztes'},18)
P=base('merged')
for sd in Q.INST: n=f'none__i{sd}'; P[('none_C',n)]=0.85*P[('none',n)]+0.15*U4
case('I) none_C sodródik: H4 elbukik, H2 eldöntetlen',P,{'H2':'eldöntetlen (a H4','H4':'elbukik'},9)
P=base('merged')
for k in list(P):
    if k[0]=='leak_mask': P[k]=0.9*P[k]+0.1*U4
case('J) leak_mask elrontva: H3 nem értelmezhető',P,{'H3':'nem értelmezhető'},10)
P=base('merged')
for k in list(P):
    if k[0] in ('leak_nomask','leak_mask'): P[k]=leak(P[k],0.02)
case('K) 2%-os szivárgás: H3 kimutatva',P,{'H3':'szivárgás kimutatva'},11)
md=["# eval_q2.py önteszt (terv_q2_v2.md szabályai)","","Mintavétel: multinomiális a szimulált (mért-bit) eloszlásokból, a manifest pubjainak lövésszámával és köreivel, rögzített seedekkel. SD-forrás: empirikus egységszintű SE (12 egység), t(11) = 2,201.","",
    "| eset | H1a | H1b | H1c | s | H2 | H3 | H4 | elvárt |","|---|---|---|---|---|---|---|---|---|"]
for name,res,exp,bad,d in rows: md.append(f"| {name} | {res['H1a']} | {res['H1b']} | {res['H1c']} | {res['s']} | {res['H2']} | {res['H3']} | {res['H4']} | {'TELJESÜL' if not bad else 'NEM: '+','.join(bad)} |")
a=rows[0][4]
md+=["","A) részletek: "+json.dumps({k:a[k] for k in ('H1a','H1b','H1c','H1_desc','H2')},ensure_ascii=False)[:1500],""]
# szivárgásbecslő torzítása: ideális (pontos valószínűségek), szivárgás nélkül / 2%-os szivárgással
def exact(pv):
    pp={k:v for k,v in pv.items()}; sp={k:1e9 for k in pv}; return E.leakage(pp,sp,man)
ex0=exact(B0); P=base('merged')
for k in list(P):
    if k[0] in ('leak_nomask','leak_mask'): P[k]=leak(P[k],0.02)
exL=exact(P); r0=rows[0][4]['H3']; rK=rows[-1][4]['H3']
md+=["## Szivárgásbecslő torzítása (Q1-ben −1,30 ± 0,33 pont volt)",f"* ideális (pontos valószínűség, mintavétel nélkül), szivárgás nélkül: E = {100*ex0['E_mean']:+.3f} pont → **torzítás {100*ex0['E_mean']:+.3f} pont**",
     f"* mintavételezve szivárgás nélkül (A eset): E = {100*r0['E_mean']:+.2f} ± {100*r0['E_se']:.2f} pont (2 SE = {r0['detection_2se_pt']:.2f}); {r0['verdict']}",
     f"* ideális, 2%-os r2=1 szivárgással: E = {100*exL['E_mean']:+.3f} pont (várt ≈ +2,02); mintavételezve (K eset): {100*rK['E_mean']:+.2f} ± {100*rK['E_se']:.2f} pont; {rK['verdict']}",
     "* **Megjegyzés:** ez az önteszt a modellben tautológia: a szimuláció a maszkos és maszk nélküli pubot azonos kiolvasással állítja elő, így a torzítatlanság konstrukció szerint adott. A valódi gépen a záró x hibája és a kiolvasás állapotfüggése torzíthat; a maszk nélküli konzisztencia-ellenőrzés és a H3 'nem értelmezhető' szabály ezt hivatott jelezni.",""]
good=abs(ex0['E_mean'])<0.002 and abs(exL['E_mean']-0.0202)<0.0006
md.append(f"* **{'TELJESÜL' if ok and good else 'NEM TELJESÜL'}**: minden döntési ág kipróbálva ({len(rows)} eset), a becslő ideális counton torzítatlan (< 0,2 pont).")
open(os.path.join(HERE,'eval_selftest.md'),'w',encoding='utf-8',newline='\n').write("\n".join(md)+"\n"); print("\n".join(md)); sys.exit(0 if (ok and good) else 1)
