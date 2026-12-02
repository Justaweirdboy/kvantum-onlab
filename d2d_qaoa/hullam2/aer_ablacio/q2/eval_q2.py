#!/usr/bin/env python
"""Q2 kiértékelő (terv_q2_v2.md). Egyetlen SD-forrás: empirikus egységszintű SE a 12 (példány, kör/keret) egységből, t(df=11)=2,201.
Döntések: H1a/H1b/H1c (impulzus vs idő, modellfüggetlen lineáris kontrasztok), H2 (M-statisztika, λ leíró), H3 (szivárgás), H4 (sodródás). Az M1-jóslat csak leíró.
Használat: python eval_q2.py COUNTS.json [--out eredmeny.json]; COUNTS.json: {"jobs":{"A":[{"circuit","arm","shots","counts","round"}...],"B":[...],"C":[...]}}. Hálózati hívás nincs."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import json, math, argparse
import numpy as np
import q2_common as Q
T975=2.2010; NU=12
def spam_map(man,name):
    from qiskit import qpy
    ent=[c for c in man['spam'] if c['name']==name][0]; qc=qpy.load(open(os.path.join(HERE,ent['qpy_file']),'rb'))[0]; m={}
    for ci in qc.data:
        if ci.operation.name=='measure': m[qc.find_bit(ci.clbits[0]).index]=qc.find_bit(ci.qubits[0]).index
    return m
def leakage(pp,sp,man):
    """Q2-H3: kiegyensúlyozott, ugyanazon az áramkörön mért becslő (qubitenként azokban a keretekben, ahol az adott qubiten maszk van):
    E = P1(maszk nélkül) + P1(maszkkal, fizikai kimenet) - [P1(zeros)+P1(ones)]. SE binomiális. 'nem értelmezhető', ha a maszk nélküli konzisztencia |értéke| > 2 SE."""
    RING=man['ring12']; sp_={}
    for nm in ('spam12_zeros','spam12_ones'):
        key=('spam',nm)
        if key not in pp: return dict(error='nincs SPAM')
        mp=spam_map(man,nm); p=Q.E1.p1_per_clbit(pp[key]); sp_[nm]=({mp[j]:p[j] for j in range(12)},sp[key])
    items={q:[] for q in RING}; zero={q:[] for q in RING}
    for c in man['circuits']:
        if c['arm']!='leak_nomask': continue
        cm=c['name'].replace('leak_nomask','leak_mask'); a=pp[('leak_nomask',c['name'])]; b=pp[('leak_mask',cm)]; na=sp[('leak_nomask',c['name'])]; nb=sp[('leak_mask',cm)]
        pa,pb=Q.E1.p1_per_clbit(a),Q.E1.p1_per_clbit(b); phys=c['measured_physical_qubits']; mq=set(RING[l] for l in c['mask_local_qubits'])
        for j,q in enumerate(phys):
            v=pa[j]*(1-pa[j])/na+pb[j]*(1-pb[j])/nb
            (items if q in mq else zero)[q].append(((pa[j]+pb[j]) if q in mq else (pb[j]-pa[j]),v))
    Eq=[];Vq=[];D0=[];V0=[]
    for q in RING:
        if not items[q]: continue
        n=len(items[q]); S=np.mean([x[0] for x in items[q]]); V=sum(x[1] for x in items[q])/n**2
        z,o=sp_['spam12_zeros'],sp_['spam12_ones']; null=z[0][q]+o[0][q]; vn=z[0][q]*(1-z[0][q])/z[1]+o[0][q]*(1-o[0][q])/o[1]
        Eq.append(S-null); Vq.append(V+vn)
        if zero[q]: D0.append(np.mean([x[0] for x in zero[q]])); V0.append(sum(x[1] for x in zero[q])/len(zero[q])**2)
    out=dict(E_mean=float(np.mean(Eq)),E_se=float(math.sqrt(sum(Vq))/len(Vq)),n_qubits=len(Eq)); out['significant_2se']=bool(out['E_mean']>2*out['E_se']); out['detection_2se_pt']=100*2*out['E_se']
    out['interpretable']=True
    if D0:
        cm_=float(np.mean(D0)); cs=float(math.sqrt(sum(V0))/len(V0)); out.update(unmasked_consistency_mean=cm_,unmasked_consistency_se=cs)
        if abs(cm_)>2*cs: out['interpretable']=False
    out['verdict']=('nem értelmezhető (a maszk nélküli konzisztencia sérül)' if not out['interpretable'] else ('szivárgás kimutatva (E > 2 SE)' if out['significant_2se'] else 'nincs kimutatható szivárgás'))
    out['reading']='E ~ L*(2*r2-1); r2 ~ 1/2 esetén a próba vak'; return out
def ci(u):
    u=np.asarray(u,float).ravel(); m=float(u.mean()); se=float(u.std(ddof=1)/math.sqrt(u.size)); return m,se,(m-T975*se,m+T975*se)
def combo(U,coef,metric):
    return sum(c*U[a][metric] for a,c in coef.items())
def evaluate(pr,sr,pp,sp,man,pred):
    U=Q.unit_metrics(pr,pp,man); out={}
    for a,b in Q.CONTRASTS:
        nm=Q.cname(a,b); out[nm]={}
        for m in Q.METRICS:
            mean,se,(lo,hi)=ci(U[a][m]-U[b][m]); pc=pred['contrasts'][nm][m]; hb=math.sqrt((T975*se)**2+pc['envelope']**2)
            excl=(m=='p_opt_post' or m=='p_opt_raw')           # az 1016/1019 p_opt jóslata az 1013-as állapot átcímkézve: kimarad a lefedésből
            out[nm][m]=dict(measured=mean,se=se,ci95=[lo,hi],pred=pc['pred'],pred_label='1013-másolat (valid/w0/w2); p_opt: nincs értékelve' ,envelope=pc['envelope'],
                            within_ci=(None if excl else bool(lo<=pc['pred']<=hi)),within_b=(None if excl else bool(abs(mean-pc['pred'])<=hb)))
    dec={}; v='valid'
    imp=ci(U['explicit'][v]-U['explicit_delay'][v]); idt=ci(U['explicit_delay'][v]-U['merged'][v]); tot=ci(U['explicit'][v]-U['merged'][v]); D=ci(U['explicit'][v]+U['merged'][v]-2*U['explicit_delay'][v])
    cls=lambda c:('kimutatva' if c[2][1]<0 else ('ellentétes' if c[2][0]>0 else 'nem kimutatható'))
    s=None; s_txt='nem értelmezett'
    if tot[2][0]>0 or tot[2][1]<0:
        s=imp[0]/(imp[0]+idt[0]) if (imp[0]+idt[0])!=0 else None; s_txt='értelmezett' if s is not None else 'nem értelmezett'
    dec['H1a']=dict(name='Δ_imp = explicit − explicit_delay (érv.)',mean_pt=100*imp[0],se_pt=100*imp[1],ci95_pt=[100*imp[2][0],100*imp[2][1]],verdict='impulzushatás '+cls(imp) if cls(imp)!='ellentétes' else 'ellentétes')
    dec['H1b']=dict(name='Δ_idő = explicit_delay − merged (érv.)',mean_pt=100*idt[0],se_pt=100*idt[1],ci95_pt=[100*idt[2][0],100*idt[2][1]],verdict='időhatás '+cls(idt) if cls(idt)!='ellentétes' else 'ellentétes')
    dec['H1c']=dict(name='D = explicit + merged − 2·explicit_delay',mean_pt=100*D[0],se_pt=100*D[1],ci95_pt=[100*D[2][0],100*D[2][1]],
                    verdict='főleg impulzus' if D[2][1]<0 else ('főleg idő' if D[2][0]>0 else 'vegyes / nem eldönthető'))
    dec['H1_desc']=dict(total_explicit_minus_merged_pt=100*tot[0],total_ci95_pt=[100*tot[2][0],100*tot[2][1]],s=(None if s is None else float(s)),s_status=s_txt)
    # H4
    A=U['none'][v]; Cc=U['none_C'][v]; aa=U['none_aa'][v]
    drift=abs(float(Cc.mean()-A.mean())); aad=abs(float(aa.mean()-A.mean()))
    dec['H4']=dict(name='sodródás',C_minus_A_pt=100*drift,AA_pt=100*aad,holds=bool(drift<0.02 and aad<0.02),rule='|C−A|<2 pont és |none_aa−none|<2 pont')
    # H2
    ref=(U['none'][v]+U['none_C'][v])/2; drt=U['runtime_twirl'][v]-ref; dm=U['merged'][v]-U['none'][v]; de=U['explicit'][v]-U['none'][v]
    Mu=drt-(dm+de)/2; M=ci(Mu); sdd=max(0.005,drift/2); se=math.sqrt(M[1]**2+sdd**2); lo,hi=M[0]-T975*se,M[0]+T975*se
    cat='összevont-szerű' if lo>0 else ('explicit-szerű' if hi<0 else 'köztes / eldöntetlen')
    if not dec['H4']['holds']: cat='eldöntetlen (a H4 elbukott)'
    rng=np.random.default_rng(20261204); idx=rng.integers(0,12,(2000,12)); flat=lambda x:np.asarray(x).ravel()
    drt_f,dm_f,de_f=flat(drt),flat(dm),flat(de); lam=[]
    for r in idx:
        den=de_f[r].mean()-dm_f[r].mean()
        if abs(den)>1e-9: lam.append((drt_f[r].mean()-dm_f[r].mean())/den)
    lam0=(drt.mean()-dm.mean())/(de.mean()-dm.mean()) if abs(de.mean()-dm.mean())>1e-9 else None
    dec['H2']=dict(name='Runtime-twirl besorolás (M = Δ_rt − (Δ_m+Δ_e)/2)',delta_rt_pt=100*float(drt.mean()),delta_m_pt=100*float(dm.mean()),delta_e_pt=100*float(de.mean()),M_pt=100*M[0],M_se_pt=100*M[1],SD_d_pt=100*sdd,
                   ci95_pt=[100*lo,100*hi],verdict=cat,lambda_desc=(None if lam0 is None else float(lam0)),lambda_ci95=[float(np.percentile(lam,2.5)),float(np.percentile(lam,97.5))] if lam else None,
                   note='λ≈0,72 (Q1 Runtime-szerű 50%) mellett a 0,5-ös vágás az egészen explicit és a félig esetet nem választja szét')
    dec['H3']=dict(name='szivárgás (kiegyensúlyozott, azonos áramkör)',**leakage(pp,sp,man))
    return dict(contrasts=out,decisions=dec,t975=T975,df=11)
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('counts'); ap.add_argument('--out',default=None); a=ap.parse_args()
    man=json.load(open(os.path.join(HERE,'circuits_manifest.json'))); pred=json.load(open(os.path.join(HERE,'contrasts_q2.json'),encoding='utf-8'))
    pr,sr,pp,sp=Q.load_counts(a.counts); res=evaluate(pr,sr,pp,sp,man,pred)
    if a.out: open(a.out,'w',encoding='utf-8',newline='\n').write(json.dumps(res,indent=1,sort_keys=True)+'\n')
    for k,v in res['decisions'].items(): print(k,json.dumps(v,ensure_ascii=False))
if __name__=='__main__': main()
