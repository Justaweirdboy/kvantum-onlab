"""Markdown-táblák az eredmény-JSON-okból (az aer_ablacio.md-hez)."""
import sys; sys.dont_write_bytecode=True
import json, os, math
import numpy as np
from report import J, pp, p1, preg, COMBO_ORDER, COMBO_LABEL, measured_delta
def twirl_rows(abl,variant,circ,combos=None):
    rows=[]
    for c in (combos or COMBO_ORDER):
        n=abl.get(f'{c}|none|{circ}'); t=abl.get(f'{c}|{variant}|{circ}')
        if n and t:
            rows.append(f"| {COMBO_LABEL[c]} | {p1(n['w0'])} / {p1(n['w2'])} / {p1(n['valid'])} | {pp(t['w0']-n['w0'])} | {pp(t['w2']-n['w2'])} | {pp(t['w3']-n['w3'])} | {pp(t['valid']-n['valid'])} |")
    return rows
HDR="| csatornakészlet | twirl nélkül: P0 / P2 / érvényes (%) | ΔP0 | ΔP2 | ΔP3 | Δérvényes |\n|---|---|---|---|---|---|"
def twirl_tab(abl,variant,circ='R3',combos=None):
    r=twirl_rows(abl,variant,circ,combos)
    return HDR+"\n"+"\n".join(r) if r else "(nincs adat)"
def compact_tab(abl,ref,variants,combo='all'):
    out=["| áramkör | mért ΔP0 | mért ΔP2 | mért Δérv. | "+" | ".join(f"{v}: ΔP0 / ΔP2 / Δérv." for v in variants)+" |","|---|---|---|---|"+"---|"*len(variants)]
    for circ,lab in (('W','csak W (40 CZ)'),('G0','γ=0 r=1 (76 CZ)'),('R1','KM r=1 (147 CZ)'),('R3','KM r=3 (393 CZ)')):
        m=measured_delta(ref,circ); n=abl.get(f'{combo}|none|{circ}')
        cells=[]
        for v in variants:
            t=abl.get(f'{combo}|{v}|{circ}')
            cells.append(f"{pp(t['w0']-n['w0'])} / {pp(t['w2']-n['w2'])} / {pp(t['valid']-n['valid'])}" if t and n else "–")
        out.append(f"| {lab} | {pp(m['w0'])} | {pp(m['w2'])} | {pp(m['valid'])} | "+" | ".join(cells)+" |")
    return "\n".join(out)
def anchor_tab(an):
    out=["| áramkör | illesztett? | érvényes sim / mért | P0 sim / mért | P2 sim / mért | P3 sim / mért |","|---|---|---|---|---|---|"]
    lab={'W':'csak W','G0':'γ=0 r=1','R1':'KM r=1','R2':'KM r=2','R3':'KM r=3','R4':'KM r=4','R6':'KM r=6','WD16':'W+16 µs','WD21':'W+21 µs'}
    for k,v in an.items():
        f=k.split('|')[1]; s,m=v['sim'],v['meas']
        out.append(f"| {lab.get(f,f)} | {'igen' if v['fitted'] else 'nem'} | {p1(s['valid'])} / {p1(m['valid'])} | {p1(s['w0'])} / {p1(m['w0'])} | {p1(s['w2'])} / {p1(m['w2'])} | {p1(s['w3'])} / {p1(m['w3'])} |")
    return "\n".join(out)
def oos_tab(o):
    out=["| csoport | példány | érvényes sim / mért | P0 sim / mért | P2 sim / mért | utószűrt P(opt) sim / mért |","|---|---|---|---|---|---|"]
    for k,v in o.items():
        s,m=v['sim'],v['meas']
        pm=m.get('p_opt_post'); ok=pm is not None and not (isinstance(pm,float) and math.isnan(pm)) and 'p_opt_post' in s
        po=f"{p1(s['p_opt_post'])} / {p1(pm)}" if ok else "–"
        out.append(f"| {k} | {len(v['names'])} | {p1(s['valid'])} / {p1(m['valid'])} | {p1(s['w0'])} / {p1(m['w0'])} | {p1(s['w2'])} / {p1(m['w2'])} | {po} |")
    return "\n".join(out)
