"""A kiértékelő (eval_q1.py) öntesztje a modellből mintavételezett countsokon -> eval_selftest.md.
A: a jóslatot adó countsok (a döntések a modell-oldalon); B: mindegyik hipotézist megbuktató countsok; C: mérés-twirl maszk."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import json, copy
import numpy as np
import q1_common as Q, eval_q1 as E
man=json.load(open(os.path.join(HERE,'circuits_manifest.json'))); pred=json.load(open(os.path.join(HERE,'contrasts_q1.json')))
cen=np.load(os.path.join(HERE,'sim','central_pv.npz')); PV={k:cen[k].astype(np.float64) for k in cen.files}
import core as Cc, harness as Hh
ctx=Hh.Ctx(5,cal_run=7); RING=list(ctx.cal.phys); ro=ctx.cal.ro
def spam_pv(name,ones):
    mp=E.spam_map(man,name); pv=np.ones(1)
    # 12 bit szorzat-eloszlás (clbit j = a 0. tengely legkisebb helyiértékkel)
    p=np.array([1.0])
    for j in range(12):
        loc=RING.index(mp[j]); p1=(1-ro[loc][1]) if ones else ro[loc][0]
        p=np.kron(np.array([1-p1,p1]),p)      # az új bit magasabb helyiértékű
    return p
PV['spam12_zeros']=spam_pv('spam12_zeros',False); PV['spam12_ones']=spam_pv('spam12_ones',True)
byname={c['name']:c for c in man['circuits']}
def sample(pvmap,seed):
    rng=np.random.default_rng(seed); acc={}
    for p in man['pubs']:
        if p['circuit'] not in pvmap: continue
        pv=pvmap[p['circuit']]; n=rng.multinomial(p['shots'],pv/pv.sum())
        a=acc.setdefault(p['circuit'],np.zeros(4096)); a+=n
    shots={k:float(v.sum()) for k,v in acc.items()}
    return {k:v/v.sum() for k,v in acc.items()},shots
def circ(arm,sd,f=0): return f"{arm.replace('|','_').replace('+','p')}__i{sd}__f{f}"
def line(k,v): return f"* {k}: "+json.dumps(v,ensure_ascii=False)
md=["# eval_q1.py önteszt (modellből mintavételezett countsokon)","",f"Pubok: {len(man['pubs'])}, összes lövés {man['total_shots']}; mintavétel: multinomiális a szimulált (mért-bit) eloszlásból, rögzített seed.",""]
# A
pvA,shA=sample({k:PV[k] for k in PV},101); rA=E.evaluate(pvA,shA,man,pred)
md.append("## A) a jóslatot adó countsok"); 
for k,v in rA['decisions'].items(): md.append(line(k,v))
tot=[(n,m,d['within_a'],d['within_b']) for n,mm in rA['contrasts'].items() for m,d in mm.items()]
fa=np.mean([t[2] for t in tot]); fb=np.mean([t[3] for t in tot])
md.append(f"* a mért (mintavételezett) kontrasztok a jóslat (a) sávján belül: {100*fa:.0f}% ({sum(t[2] for t in tot)}/{len(tot)}), (b) sávon belül: {100*fb:.0f}%; ez egyetlen mintavétel, a várható ≈ 95%.")
okA=rA['decisions']['H1']['holds'] and 'modell' in rA['decisions']['H2']['verdict'] and 'áll' in rA['decisions']['H3']['verdict'] and 'nem áll' not in rA['decisions']['H3']['verdict'] and 'Runtime' in rA['decisions']['H4']['verdict']
md.append(f"* **elvárt kimenet (H1 áll, H2 modell, H3 áll, H4 a Runtime-DD-ből): {'TELJESÜL' if okA else 'NEM TELJESÜL'}**")
# B
PB=dict(PV)
lam=0.12
for sd in Q.INST:
    for f in range(4):
        PB[circ('twirl|z_only',sd,f)]=PV[circ('twirl|pauli_explicit',sd,f)]          # H1 megbukik
        PB[circ('twirl|pauli_merged',sd,f)]=PV[circ('twirl|pauli_explicit',sd,f)]    # H2: túl nagy többlet
    PB[circ('wait|rot',sd)]=PV[circ('wait|end',sd)]                                  # H3: nincs bázisfüggés
    PB[circ('dd|XpXm',sd)]=(1-lam)*PV[circ('dd|XY4',sd)]+lam/4096                    # H4: XpXm ~4 ponttal rosszabb
pvB,shB=sample(PB,202); rB=E.evaluate(pvB,shB,man,pred)
md+=["","## B) mindegyik hipotézist megbuktató countsok","(z_only ← explicit-twirl eloszlás; merged ← explicit; rot ← end; XpXm ← XY4 + 12% egyenletes keverék)"]
for k,v in rB['decisions'].items(): md.append(line(k,v))
okB=(not rB['decisions']['H1']['holds']) and 'twirlre' in rB['decisions']['H2']['verdict'] and 'nem áll' in rB['decisions']['H3']['verdict'] and 'modell hibás' in rB['decisions']['H4']['verdict']
md.append(f"* **elvárt kimenet (mind a 4 hipotézis megbukik): {'TELJESÜL' if okB else 'NEM TELJESÜL'}**")
# C: maszk
m2=copy.deepcopy(man)
for c in m2['circuits']: c['meas_flip_clbit_mask']=0
rC=E.evaluate(pvA,shA,m2,pred)
nm='twirl|pauli_merged+meas - twirl|pauli_merged'
a=rA['contrasts'][nm]['w2']; c=rC['contrasts'][nm]['w2']
masks=sorted({x['meas_flip_clbit_mask'] for x in man['circuits'] if x['arm'].endswith('+meas')})
md+=["","## C) mérés-twirl maszk",f"* a manifestben {len(masks)} különböző maszk a +meas karon (példa: {masks[:3]}); a szimulált mért bitek a maszkkal fordított (X a mérés előtt) eloszlások.",
     f"* {nm}, Δw2: maszk visszafordítással {100*a['measured']:+.2f} pont (jóslat {100*a['pred']:+.2f}); a maszk figyelmen kívül hagyásával {100*c['measured']:+.2f} pont.",
     f"* **{'TELJESÜL' if abs(a['measured']-a['pred'])<0.01 and abs(c['measured'])>0.03 else 'NEM TELJESÜL'}**: a visszafordítás a jóslat közelébe hoz, a nélküle számolt érték nagyon eltér."]
# D) szivárgás: mesterséges 2%-os, r2 = 1 (a |2> mindig '1'-nek olvasódik) szivárgás; a jel L(2r2-1) = +2 pont
def leak(pv,L,man_c):
    idx=np.arange(4096); out=pv.copy()
    for j in range(12):
        m=((idx>>j)&1)==1
        marg=np.zeros(4096); np.add.at(marg,idx|(1<<j),pv)    # a j. bit 1-re állítva
        out=(1-L)*out+L*marg
    return out
PL={k:v for k,v in PV.items()}
for k in list(PL):
    if k in byname and byname[k]['arm'] in ('twirl|pauli_merged','twirl|pauli_merged+meas'): PL[k]=leak(PV[k],0.02,None)
PN=dict(PV)
def sample2(pvmap,seed):
    rng=np.random.default_rng(seed); acc={}
    for p in man['pubs']:
        if p['circuit'] not in pvmap: continue
        pv=pvmap[p['circuit']]; n=rng.multinomial(p['shots'],pv/pv.sum()); a=acc.setdefault(p['circuit'],np.zeros(4096)); a+=n
    return {k:v/v.sum() for k,v in acc.items()},{k:float(v.sum()) for k,v in acc.items()}
pvN,shN=sample2(PN,303); pvL,shL=sample2(PL,404)
lN=E.leakage_analysis(pvN,shN,man,pred); lL=E.leakage_analysis(pvL,shL,man,pred)
dE=lL['E_cross_mean']-lN['E_cross_mean']
md+=["","## D) szivárgás-elemzés (B)",f"* szivárgás nélküli countsok: E_cross = {100*lN['E_cross_mean']:+.2f} ± {100*lN['E_cross_se']:.2f} pont (modell nulla-szint: {100*lN.get('E_model_no_leak',float('nan')):+.2f})",
     f"* 2%-os, r2 = 1 szivárgással: E_cross = {100*lL['E_cross_mean']:+.2f} ± {100*lL['E_cross_se']:.2f} pont; a különbség {100*dE:+.2f} pont (várt +2,00)",
     f"* **{'TELJESÜL' if abs(dE-0.02)<3*lL['E_cross_se'] else 'NEM TELJESÜL'}**: a becslő a beültetett L·(2r2−1) = 2 pontot SE-n belül visszaadja; a kar-belüli becslés: {100*lL.get('E_within_mean',float('nan')):+.2f} ± {100*lL.get('E_within_se',float('nan')):.2f} pont."]
# E) H3b-leolvasás és ZZ-modell összevetés a jóslatot adó countson (A)
hb=rA['descriptive']['H3b']; zc=rA['descriptive']['zz_model_comparison']
md+=["","## E) H3b-leolvasás és ZZ-modell összevetés (a jóslatot adó countsokon)",f"* H3b: Δérv. → effektív ZZ {hb['valid']['zz_eff_khz']:.1f} ± {hb['valid']['zz_sd_khz']:.1f} kHz, Δw2 → {hb['w2']['zz_eff_khz']:.1f} ± {hb['w2']['zz_sd_khz']:.1f} kHz (a szimuláció 9 kHz-cel készült)",
     f"* ZZ-modell összevetés: SSE egységes 9 kHz = {zc['sse_uniform9']:.2e}, kalibrált = {zc['sse_calibrated']:.2e} -> {zc['better']} (a countsok a 9 kHz-es modellből jönnek, ezért ennek kell nyernie: {'TELJESÜL' if zc['better'].startswith('egységes') else 'NEM TELJESÜL'})"]
open(os.path.join(HERE,'eval_selftest.md'),'w',encoding='utf-8',newline='\n').write("\n".join(md)+"\n")
print("\n".join(md)); sys.exit(0 if (okA and okB) else 1)
