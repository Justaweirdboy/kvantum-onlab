"""Táblák generálása az eredmény-JSON-okból (markdown darabok). Használat: python report.py -> tables_gen.md"""
import sys; sys.dont_write_bytecode=True
import json, os, math
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
def J(n):
    p=os.path.join(HERE,n)
    return json.load(open(p)) if os.path.exists(p) else None
pp=lambda x,d=2:f"{100*x:+.{d}f}"
p1=lambda x,d=1:f"{100*x:.{d}f}"
COMBO_ORDER=['all','T1','T2','ZZ','CZ','G1','SX','T1+T2','all-T1','all-T2','all-ZZ','all-CZ','all-G1','all-SX']
COMBO_LABEL={'all':'mind (T1,T2,ZZ,CZ,G1,SX)','T1':'csak T1','T2':'csak T2/Tφ','ZZ':'csak ZZ','CZ':'csak CZ-depol.','G1':'csak 1q-kapuhiba','SX':'csak SX-túlforgatás','T1+T2':'T1+T2',
 'all-T1':'mind − T1','all-T2':'mind − T2','all-ZZ':'mind − ZZ','all-CZ':'mind − CZ-depol.','all-G1':'mind − 1q-hiba','all-SX':'mind − SX-túlf.'}
def twirl_table(abl,variant,circ):
    rows=[]
    for c in COMBO_ORDER:
        n=abl.get(f'{c}|none|{circ}'); t=abl.get(f'{c}|{variant}|{circ}')
        if n and t:
            rows.append(f"| {COMBO_LABEL[c]} | {p1(n['w0'])} | {p1(n['w2'])} | {p1(n['valid'])} | {pp(t['w0']-n['w0'])} | {pp(t['w2']-n['w2'])} | {pp(t['valid']-n['valid'])} | {pp(t['w3']-n['w3'])} |")
    return rows
def measured_delta(ref,circ):
    a,b={'W':('J2_A1','J2_notwirl'),'G0':('J2_A1','J2_notwirl'),'R3':('J2_A1','J2_notwirl'),'R1':('J1_main12','J4_notwirl12')}[circ]
    A_,B_=ref[f'{a}|{circ}'],ref[f'{b}|{circ}']
    return {k:A_[k]-B_[k] for k in ('w0','w2','w3','valid')}
def f_inv(v):
    """regiszterenkénti érvényes arány -> effektív bitfordítási valószínűség p (Streif: f(p)=1-3p+5p^2-3p^3)"""
    lo,hi=0.0,0.5
    for _ in range(60):
        m=(lo+hi)/2
        if 1-3*m+5*m*m-3*m**3>v: lo=m
        else: hi=m
    return (lo+hi)/2
def preg(valid): return f_inv(valid**0.25)

def wait_tables(w):
    out=[]
    if not w: return out
    out.append("")
    out.append("| csatornakészlet | változat | érvényes % | P0 % | P2 % | utószűrt P(opt) % | p_reg | Δp_reg/µs (a ref-hez) |")
    out.append("|---|---|---|---|---|---|---|---|")
    for c,v in w.items():
        ref_=v.get('ref|none')
        for pl in ('ref','end','layer','rot'):
            x=v.get(f'{pl}|none')
            if not x: continue
            sl='' if pl=='ref' else f"{(preg(x['valid'])-preg(ref_['valid']))/13.632:.4f}"
            out.append(f"| {COMBO_LABEL.get(c,c)} | {pl} | {p1(x['valid'])} | {p1(x['w0'])} | {p1(x['w2'])} | {p1(x['p_opt_post'])} | {preg(x['valid']):.3f} | {sl} |")
    return out


def hw4_table(h,ref):
    meas={k.split('|')[1]:v for k,v in ref.items() if k.startswith('J5_m3test|')}
    out=["","| csatornakészlet | W | W+8 µs | W+16 µs | W+32 µs | W+48 µs | KM r=3 | stretch2 | stretch3 | p_reg-meredekség: tiszta (W→W+48) | aktív (S2→S3) | arány |","|---|---|---|---|---|---|---|---|---|---|---|---|"]
    def slopes(src):
        pr=lambda f: preg(src[f]['valid'])
        return (pr('WD48')-pr('W'))/48.0,(pr('S3')-pr('S2'))/13.632
    cl,ac=slopes(meas)
    out.append(f"| **mért** | {p1(meas['W']['valid'])} | {p1(meas['WD8']['valid'])} | {p1(meas['WD16']['valid'])} | {p1(meas['WD32']['valid'])} | {p1(meas['WD48']['valid'])} | {p1(meas['R3']['valid'])} | {p1(meas['S2']['valid'])} | {p1(meas['S3']['valid'])} | {cl:.5f} | {ac:.5f} | {ac/cl:.1f} |")
    for c,v in h.items():
        cl,ac=slopes(v)
        ratio=f"{ac/cl:.1f}" if cl>1e-6 else "–"
        out.append(f"| {COMBO_LABEL.get(c,c)} | "+" | ".join(p1(v[f]['valid']) for f in ('W','WD8','WD16','WD32','WD48','R3','S2','S3'))+f" | {cl:.5f} | {ac:.5f} | {ratio} |")
    return out
def oos_table(o):
    out=["","| csoport | példányok | érvényes sim / mért | P0 sim / mért | P2 sim / mért | utószűrt P(opt) sim / mért |","|---|---|---|---|---|---|"]
    for k,v in o.items():
        s,m=v['sim'],v['meas']
        po=f"{p1(s['p_opt_post'])} / {p1(m['p_opt_post'])}" if 'p_opt_post' in s and 'p_opt_post' in m and not (isinstance(m['p_opt_post'],float) and math.isnan(m['p_opt_post'])) else "–"
        out.append(f"| {k} | {len(v['names'])} | {p1(s['valid'])} / {p1(m['valid'])} | {p1(s['w0'])} / {p1(m['w0'])} | {p1(s['w2'])} / {p1(m['w2'])} | {po} |")
    return out

if __name__=='__main__':
    abl=J('abl_results.json'); ref=J('measured_ref.json'); out=[]
    if abl:
        for variant,title in [('pauli','Pauli-twirl, összevont (kliensoldali fordítás)'),('pauli_mix50','Pauli-twirl, a beszúrások 50%-a külön impulzus'),('pauli_x','Pauli-twirl, explicit külön impulzusok'),('z','csak-Z twirl')]:
            for circ in ('R3',):
                rows=twirl_table(abl,variant,circ)
                if rows:
                    out.append(f"\n**{title}, {circ}** (twirl nélkül P0/P2/érvényes, %; a Δ-k százalékpontban, twirl − nincs)\n")
                    out.append("| csatornakészlet | P0 | P2 | érv. | ΔP0 | ΔP2 | Δérv. | ΔP3 |\n|---|---|---|---|---|---|---|---|")
                    out+=rows
        m=measured_delta(ref,'R3'); out.append(f"\nMért (KM r=3, A1−notwirl): ΔP0 {pp(m['w0'])}, ΔP2 {pp(m['w2'])}, Δérv. {pp(m['valid'])}, ΔP3 {pp(m['w3'])}")
    open(os.path.join(HERE,'tables_gen.md'),'w',encoding='utf-8').write('\n'.join(out))
    print('\n'.join(out))
