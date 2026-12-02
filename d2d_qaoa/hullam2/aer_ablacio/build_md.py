"""Az aer_ablacio.md összeállítása az eredmény-JSON-okból (a táblák generáltak, a szöveg kézi; a számok a JSON-okból jönnek)."""
import sys; sys.dont_write_bytecode=True
import json, os, math
import numpy as np
from report import J, pp, p1, preg, hw4_table, wait_tables, measured_delta
import mdlib as M
HERE=os.path.dirname(os.path.abspath(__file__))
ref=J('measured_ref.json')
fA=J('fit_A_best.json'); fM1=J('fit_M1.json')
abl0=J('abl_results.json'); abl1=J('abl_results_M1.json')
w0_=J('wait_results.json'); w1_=J('wait_results_M1.json')
h0=J('hw4_results.json'); h1=J('hw4_results_M1.json')
oos0=J('oos_results.json'); oos1=J('oos_results_M1.json')
an0=J('anchor_results_M0.json'); an1=J('anchor_results_M1.json')
dd=J('dd_results_M1.json'); path=J('path_results_M1.json'); pred=J('predictions_q1.json')
zzs=J('zzsweep_results.json'); gau=J('gauge_results.json')
fB=J('fit_B_scan_M0.json'); fC0=J('fit_C_scan_M0.json'); fC1=J('fit_C_scan_M1.json')
meas5={k.split('|')[1]:v for k,v in ref.items() if k.startswith('J5_m3test|')}

def g(d,key,m): return d[key][m]
def delta(abl,combo,var,circ,m):
    return abl[f'{combo}|{var}|{circ}'][m]-abl[f'{combo}|none|{circ}'][m]
def fit_table():
    def row(lab,P,chi): return f"| {lab} | {P['k_cz']:.2f} | {P['k_1q']:.2f} | {P['phi_scale']:.2f} | {P['t1_scale']:.2f} | {P['zz_khz']:.0f} | {100*P['sx_over']:.2f}% | {chi:.0f} |"
    return "\n".join(["| modell | k_CZ | k_1q | s_φ | s_T1 | ZZ (kHz) | SX-túlf. | χ² |","|---|---|---|---|---|---|---|---|",
        row('M0 (3–4. futás, twirl nélkül)',fA['P'],fA['chi2']),row('M1 (M0 + ZZ újrabecslés az 5. futás stretch-adatán)',fM1['P'],fM1['chi2'])])
def wait_summary(w):
    out=[]
    for c in ('all','T1','T2','ZZ','all-ZZ'):
        v=w.get(c)
        if not v: continue
        r=v['ref|none']['valid']
        out.append(f"| {M.COMBO_LABEL.get(c,c)} | "+" | ".join(f"{p1(v[pl+'|none']['valid'])} ({(preg(v[pl+'|none']['valid'])-preg(r))/13.632*1000:.1f})" if pl!='ref' else p1(r) for pl in ('ref','end','layer','rot'))+" |")
    return "| csatornakészlet | ref (nincs várakozás) | végén | rétegek között (számítási bázis) | forgatott bázisban |\n|---|---|---|---|---|\n"+"\n".join(out)
def dd_table(d):
    rows=["| DD | csatornakészlet / ZZ | twirl | érvényes % | P0 % | P2 % | utószűrt P(opt) % | impulzusszám (r=3) |","|---|---|---|---|---|---|---|---|"]
    for ddn in ('noDD','XpXm','XY4','XY4s'):
        for lab in ('all','all-ZZ','all@zz25','all@zz50'):
            for tw in ('none','pauli'):
                k=f'{lab}|{tw}|{ddn}'
                if k not in d: continue
                r=d[k]['R3']
                rows.append(f"| {ddn} | {lab} | {tw} | {p1(r['valid'])} | {p1(r['w0'])} | {p1(r['w2'])} | {p1(r['p_opt_post'])} | {r.get('n_dd',0):.0f} |")
    return "\n".join(rows)
def dd_measured():
    rows=["| 3. futás (twirlinges) | KM r=3 érvényes | P0 | P2 | γ=0 r=1 érvényes | csak W érvényes |","|---|---|---|---|---|---|"]
    for a,l in (('J2_A1','DD nélkül (A1)'),('J2_xpxm','XpXm'),('J2_xy4','XY4')):
        r=ref[f'{a}|R3']; g0=ref[f'{a}|G0']; w=ref[f'{a}|W']
        rows.append(f"| {l} | {p1(r['valid'])} | {p1(r['w0'])} | {p1(r['w2'])} | {p1(g0['valid'])} | {p1(w['valid'])} |")
    return "\n".join(rows)
def path_table(p):
    rows=["| csatornakészlet | változat | CZ | idő µs | érvényes % | P(opt) nyers % | utószűrt P(opt) % | ideális P(opt) % |","|---|---|---|---|---|---|---|---|"]
    for lab in ('all','all-ZZ','all-T1','all-T2'):
        for kind,nm in (('base393','alap, 393 CZ'),('path349','út-keverő, 349 CZ')):
            rr=[p[f'{lab}|{kind}|{sd}'] for sd in (1013,1016)]
            m={k:np.mean([r[k] for r in rr]) for k in ('valid','p_opt_raw','p_opt_post','n_cz','dur_us','ideal_p_opt')}
            rows.append(f"| {M.COMBO_LABEL.get(lab,lab)} | {nm} | {m['n_cz']:.0f} | {m['dur_us']:.2f} | {p1(m['valid'])} | {p1(m['p_opt_raw'],2)} | {p1(m['p_opt_post'])} | {p1(m['ideal_p_opt'])} |")
    return "\n".join(rows)
def pred_table(pr):
    rows=["| kar | CZ | idő µs | érvényes arány % [sáv] | 0-s súly % [sáv] | 2-es súly % [sáv] | utószűrt P(opt) % [sáv] | nyers P(opt) % |","|---|---|---|---|---|---|---|---|"]
    cell=lambda b:f"{100*b['pred']:.1f} [{100*b['lo']:.1f}; {100*b['hi']:.1f}]"
    for a in pr['arms']:
        p=a['predicted']
        rows.append(f"| {a['id']} | {a['n_cz']} | {a['duration_us']:.1f} | {cell(p['valid'])} | {cell(p['w0'])} | {cell(p['w2'])} | {cell(p['p_opt_post'])} | {100*p['p_opt_raw']['pred']:.1f} |")
    return "\n".join(rows)
def oos_stats(o,groups):
    out={}
    for m in ('valid','w0','w2','p_opt_post'):
        r=[o[k]['sim'][m]-o[k]['meas'][m] for k in groups if k in o and not (isinstance(o[k]['meas'].get(m),float) and math.isnan(o[k]['meas'][m]))]
        out[m]=(np.mean(r),np.sqrt(np.mean(np.square(r))),np.max(np.abs(r)),len(r))
    return out
