import sys; sys.dont_write_bytecode=True
from report import *
import mdlib as M
def dd_tab(d,ref):
    out=["| változat | twirl | csatornakészlet | érvényes | P0 | P2 | utószűrt P(opt) | DD-impulzus |","|---|---|---|---|---|---|---|---|"]
    for k,v in d.items():
        lab,tw,dd=k.split('|'); r=v['R3']
        out.append(f"| {dd} | {tw} | {lab} | {p1(r['valid'])} | {p1(r['w0'])} | {p1(r['w2'])} | {p1(r['p_opt_post'])} | {r.get('n_dd',0):.0f} |")
    return "\n".join(out)
if __name__=='__main__':
    ref=J('measured_ref.json')
    for a in ('J2_A1','J2_xpxm','J2_xy4'):
        for c in ('W','G0','R3'):
            r=ref[f'{a}|{c}']; print(a,c,p1(r['valid']),p1(r['w0']),p1(r['w2']))
    d=J('dd_results_M1.json')
    if d: print(dd_tab(d,ref))
    p=J('path_results_M1.json')
    if p:
        for k,v in p.items(): print(k,{a:(round(b,4) if isinstance(b,float) else b) for a,b in v.items() if a in ('valid','p_opt_raw','p_opt_post','n_cz','dur_us','ideal_p_opt','w0','w2')})
    pr=J('pred_arms_M1.json')
    if pr:
        for k,v in pr.items(): print(k,{a:round(v[a],4) for a in ('valid','w0','w2','p_opt_post')},v.get('n_cz'),round(v.get('dur_us',0),2))
