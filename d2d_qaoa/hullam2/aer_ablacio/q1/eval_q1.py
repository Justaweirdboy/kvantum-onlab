#!/usr/bin/env python
"""Q1 kiértékelő (terv_q1_v2.md): hardveres countsokból (vagy önteszt-countsokból) az összes kontraszt, az (a)/(b) sávok és a 4 elsődleges döntés.
Használat: python eval_q1.py COUNTS.json [--out eredmeny.json]   ; COUNTS.json: {"pubs":[{"circuit":név,"shots":n,"counts":{bitsor:db}}...]}
A countsok a MÉRT bitek (a mérés-twirl maszkját az eval fordítja vissza). Semmilyen hálózati hívás nincs."""
import sys, os; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import json, math, argparse
import numpy as np
import q1_common as Q
import core as C
def load_counts(path):
    d=json.load(open(path)); acc={}
    for p in d['pubs']:
        pv=acc.setdefault(p['circuit'],np.zeros(4096))
        for k,n in p['counts'].items(): pv[int(k.replace(' ',''),2)]+=n
    shots={c:float(v.sum()) for c,v in acc.items()}
    return {c:v/v.sum() for c,v in acc.items()},shots
def p1_per_clbit(pv):
    idx=np.arange(4096); return np.array([pv[((idx>>j)&1)==1].sum() for j in range(12)])
def spam_map(man,name):
    """a SPAM-áramkör mérési térképe: clbit -> fizikai qubit (a qpy-ból)"""
    from qiskit import qpy
    ent=[c for c in man['spam'] if c['name']==name][0]
    qc=qpy.load(open(os.path.join(HERE,ent['qpy_file']),'rb'))[0]
    m={}
    for ci in qc.data:
        if ci.operation.name=='measure': m[qc.find_bit(ci.clbits[0]).index]=qc.find_bit(ci.qubits[0]).index
    return m
def leakage_analysis(pv,shots,man,pred=None):
    """B) |2> szivárgás a merged+meas karból (leíró). Qubitenként: S = P1(maszk nélküli merged kar) + P1(+meas kar, ahol a maszkbit = 1; a fizikai kimeneten,
    visszafordítás ELŐTT); null = P1(zeros) + P1(ones) = 1 + p01 - p10 a jobon belüli SPAM-áramkörökből. E = S - null ~ L(2 r2 - 1) (r2: a |2> '1'-nek olvasásának aránya).
    Ha r2 ~ 1/2, a próba vak. Kiegészítő (kar-belüli) becslés: P1(maszkbit=0) + P1(maszkbit=1) a +meas karon. SE: binomiális, qubitek függetlenek."""
    need=[n for n in ('spam12_zeros','spam12_ones') if n in pv]
    if len(need)<2: return dict(error='nincs SPAM counts')
    sp={}
    for nm in need:
        mp=spam_map(man,nm); p=p1_per_clbit(pv[nm]); sp[nm]={mp[j]:p[j] for j in range(12)}; 
    nsp={nm:shots[nm] for nm in need}
    cm={'merged':{}, 'm1':{}, 'm0':{}}
    for c in man['circuits']:
        arm=c['arm']
        if arm not in ('twirl|pauli_merged','twirl|pauli_merged+meas'): continue
        p=p1_per_clbit(pv[c['name']]); n=shots[c['name']]; phys=c['measured_physical_qubits']
        for j in range(12):
            q=phys[j]
            if arm=='twirl|pauli_merged': key='merged'
            else: key='m1' if (c['meas_flip_clbit_mask']>>j)&1 else 'm0'
            a=cm[key].setdefault(q,[0.0,0.0]); a[0]+=p[j]*n; a[1]+=n
    est=[];est_w=[];var=[];var_w=[]; per={}
    for q in sorted(sp['spam12_zeros']):
        nullq=sp['spam12_zeros'][q]+sp['spam12_ones'][q]
        v_null=sum(sp[n][q]*(1-sp[n][q])/nsp[n] for n in need)
        if q not in cm['merged'] or q not in cm['m1'] or cm['m1'][q][1]==0: continue
        pc=cm['merged'][q][0]/cm['merged'][q][1]; pm=cm['m1'][q][0]/cm['m1'][q][1]
        E=pc+pm-nullq; V=pc*(1-pc)/cm['merged'][q][1]+pm*(1-pm)/cm['m1'][q][1]+v_null
        est.append(E); var.append(V); per[q]=E
        if q in cm['m0'] and cm['m0'][q][1]>0:
            p0=cm['m0'][q][0]/cm['m0'][q][1]; est_w.append(p0+pm-nullq); var_w.append(p0*(1-p0)/cm['m0'][q][1]+pm*(1-pm)/cm['m1'][q][1]+v_null)
    if not est: return dict(error='nincs maszkbit=1 keret')
    out=dict(E_cross_mean=float(np.mean(est)),E_cross_se=float(math.sqrt(sum(var))/len(var)),n_qubits=len(est),per_qubit=per)
    if est_w: out.update(E_within_mean=float(np.mean(est_w)),E_within_se=float(math.sqrt(sum(var_w))/len(var_w)),n_qubits_within=len(est_w))
    if pred and 'leakage_null_pred' in pred: out['E_model_no_leak']=pred['leakage_null_pred']['E_cross_mean']
    out['reading']='E_cross - E_model_no_leak ~ L*(2*r2-1); r2~1/2 esetén vak; ugyanazon az áramkörön maszkos és maszk nélküli mérés NINCS a jelenlegi karokban (kar-közti becslés)'
    return out
def h3b_reading(out,pred):
    """H3b (leíró): a mért rot-end kontraszt effektív ZZ-re fordítva a rögzített táblából (lineáris interpoláció, metrikánként)."""
    tab=pred.get('h3b_table'); 
    if not tab: return None
    zz=sorted(float(k) for k in tab); res={}
    r=out['wait|rot - wait|end']
    for m,key in (('valid','dvalid'),('w2','dw2')):
        ys=np.array([tab[str(int(z)) if float(int(z))==z else str(z)][key] for z in zz]); v=r[m]['measured']; sd=r[m]['sd_stat']
        order=np.argsort(ys); mono=bool(np.all(np.diff(ys)<0) or np.all(np.diff(ys)>0))
        zeff=float(np.interp(v,ys[order],np.array(zz)[order])); inside=bool(ys.min()<=v<=ys.max())
        sl=(ys[-1]-ys[0])/(zz[-1]-zz[0]); zsd=abs(sd/sl) if sl else float('nan')
        res[m]=dict(measured_pt=100*v,zz_eff_khz=zeff,zz_sd_khz=float(zsd),inside_table=inside,monotonic=mono,table_pt={str(z):100*y for z,y in zip(zz,ys)})
    return res
def zz_model_comparison(out,pred):
    """A) leíró: az egységes 9 kHz-es M1 és az élenkénti kalibrált ZZ-s jóslat négyzetes eltérésösszege a mért wait|{end,layer,rot} - wait|ref kontrasztoktól (érvényes, w2)."""
    sup=pred.get('supplementary_calibrated_zz')
    if not sup: return None
    sse_u=sse_c=0.0; rows={}
    for a in ('wait|end','wait|layer','wait|rot'):
        nm=f'{a} - wait|ref'
        for m in ('valid','w2'):
            me=out[nm][m]['measured']; pu=pred['contrasts'][nm][m]['pred']; pc=sup['contrasts'][nm][m]
            sse_u+=(me-pu)**2; sse_c+=(me-pc)**2; rows[f'{nm}|{m}']=dict(measured_pt=100*me,uniform9_pt=100*pu,calibrated_zz_pt=100*pc)
    return dict(sse_uniform9=sse_u,sse_calibrated=sse_c,better='egységes 9 kHz (M1)' if sse_u<sse_c else 'élenkénti kalibrált ZZ',rows=rows)
def evaluate(pv_by_circuit,shots,man,pred):
    ai,frames=Q.arm_inst_metrics(pv_by_circuit,man)
    N={}
    for c in man['circuits']: N[(c['arm'],c['instance'])]=N.get((c['arm'],c['instance']),0)+shots[c['name']]
    cv=Q.contrast_values(ai); out={}
    fsd=pred['frame_sd']; cstat=pred['shot_c']
    def var_arm(a,i,m):
        n=N[(a,i)]; x=ai[(a,i)]
        if m in ('valid','w0','w2'): v=cstat[m]**2/n
        elif m=='p_opt_post': p=x['p_opt_post']; v=p*(1-p)/(n*max(x['valid'],1e-6))
        else: p=x['p_opt_raw']; v=p*(1-p)/n
        if a in Q.FRAME_ARMS: v+=fsd[a][m]**2/len(frames[(a,i)])
        return v
    for a,b in Q.contrasts():
        nm=Q.cname(a,b); out[nm]={}
        for m in Q.METRICS:
            sd=math.sqrt(sum(var_arm(a,i,m)+var_arm(b,i,m) for i in Q.INST))/len(Q.INST)
            pc=pred['contrasts'][nm][m]
            ha=1.96*sd; hb=math.sqrt(ha**2+pc['envelope']**2)
            v=cv[nm][m]
            out[nm][m]=dict(measured=v,sd_stat=sd,band_a=[v-ha,v+ha],pred=pc['pred'],pred_band_a=[pc['pred']-ha,pc['pred']+ha],pred_band_b=[pc['pred']-hb,pc['pred']+hb],
                            envelope=pc['envelope'],within_a=bool(abs(v-pc['pred'])<=ha),within_b=bool(abs(v-pc['pred'])<=hb))
    dec={}
    th=pred['thresholds']
    r=out['twirl|z_only - twirl|none']
    h1w=abs(r["w2"]["measured"])<0.005; h1v=abs(r['valid']['measured'])<0.02
    dec['H1']=dict(name='zajpadló-kontroll (csak-Z ~ A/A)',dw2_pt=100*r['w2']['measured'],dvalid_pt=100*r['valid']['measured'],rule='|Δw2|<0,5 pont ÉS |Δérv.|<2,0 pont',holds=bool(h1w and h1v),
                   sd_pt=dict(w2=100*r['w2']['sd_stat'],valid=100*r['valid']['sd_stat']))
    r=out['twirl|pauli_merged - twirl|none']['w2']; t=th['H2']
    dec['H2']=dict(name='twirl-mechanizmus: Δw2(merged−none)',measured_pt=100*r['measured'],sd_pt=100*r['sd_stat'],threshold_pt=t,verdict='modell (impulzus+T1) áll' if 100*r['measured']<t else 'twirlre jellemző többlet (kliensoldali összevonással is)')
    r=out['wait|rot - wait|end']['w2']; t=th['H3']
    dec['H3']=dict(name='forgatott bázisú várakozás: Δw2(rot−end)',measured_pt=100*r['measured'],sd_pt=100*r['sd_stat'],threshold_pt=t,verdict='bázisfüggő ZZ/T2 mechanizmus áll' if 100*r['measured']>=t else 'a bázisfüggő mechanizmus nem áll')
    r=out['dd|XpXm - dd|XY4']['valid']; t=th['H4']
    dec['H4']=dict(name='DD (ismert modellhiba újramérése): Δérv.(XpXm−XY4)',measured_pt=100*r['measured'],sd_pt=100*r['sd_stat'],threshold_pt=t,verdict='XpXm-ront jelenség kliensoldali DD-vel is megvan (modell hibás)' if 100*r['measured']<t else 'a mért különbség a Runtime-DD megvalósításából jött')
    desc=dict(H3b=h3b_reading(out,pred),zz_model_comparison=zz_model_comparison(out,pred),leakage=leakage_analysis(pv_by_circuit,shots,man,pred))
    return dict(contrasts=out,decisions=dec,descriptive=desc,arm_instance_metrics={f"{a}|{i}":v for (a,i),v in ai.items()})
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('counts'); ap.add_argument('--out',default=None); a=ap.parse_args()
    man=json.load(open(os.path.join(HERE,'circuits_manifest.json'))); pred=json.load(open(os.path.join(HERE,'contrasts_q1.json')))
    pv,shots=load_counts(a.counts); res=evaluate(pv,shots,man,pred)
    s=json.dumps(res,indent=1,sort_keys=True)
    if a.out: open(a.out,'w',encoding='utf-8',newline='\n').write(s+'\n')
    for k,v in res['decisions'].items(): print(k,json.dumps(v,ensure_ascii=False))
    for k,v in res['descriptive'].items(): print(k,json.dumps(v,ensure_ascii=False)[:600])
if __name__=='__main__': main()
