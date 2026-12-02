"""A task1.json / streif.json / perqubit.json tablait generalja (tables.md) es osszefesuli a twirl_streif.json-ba.
A twirl_streif.md narrativ szoveg kezzel irt; a tablak ebbol a fajlbol kerulnek bele (lasd a 'tables.md')."""
import json, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
t1 = json.load(open(os.path.join(HERE, 'task1.json'))); st = json.load(open(os.path.join(HERE, 'streif.json'))); pq = json.load(open(os.path.join(HERE, 'perqubit.json')))

def pc(x, nd=2): return ('%+.*f' % (nd, x*100))
def pu(x, nd=2): return ('%.*f' % (nd, x*100))
out = []
dec = {(d['pair'], d['config'], d['r']): d for d in t1['decomp']}
out.append('### T1. Regiszterenkenti sulyfrakciok (%), twirlinges (tw) vs twirling nelkuli (nt); atlag 4 regiszter x 5 peldany; kulonbseg 95%-os lovesi bootstrap CI-vel (B=1000)\n')
out.append('| par | aramkor | tw P0/P2/P3 | nt P0/P2/P3 | dP0 [CI] | dP2 [CI] | dP3 [CI] | d(paratlan reg.) | dZ_glob | peld. dP2>0 |')
out.append('|---|---|---|---|---|---|---|---|---|---|')
for r in t1['pairs']:
    d = r['delta']
    def ci(k): return '%s [%s,%s]' % (pc(d[k]['val']), pc(d[k]['lo']), pc(d[k]['hi']))
    nm = r['pair'].split(' (')[0].replace('J1_main12', 'J1').replace('J4_notwirl12', 'J4nt')
    out.append('| %s | %s r=%d | %s/%s/%s | %s/%s/%s | %s | %s | %s | %s | %s | %d/%d |' % (
        nm, r['config'], r['r'], pu(r['tw']['P0']), pu(r['tw']['P2']), pu(r['tw']['P3']), pu(r['nt']['P0']), pu(r['nt']['P2']), pu(r['nt']['P3']),
        ci('P0'), ci('P2'), ci('P3'), pc(d['odd']['val']), pc(d['Z']['val']), d['P2']['inst_pos'], r['n_inst']))
out.append('\nA 4 regiszter egy lovesben korrelalt, ezert a CI a lovesekre bootstrapelt (peldanyonkent kulon), nem 4N binomialis. A twirl-randomizalasok szama miatti extra szoras nincs benne; az A1 vs A2 sorok (A/A padlo) mutatjak a valos padlot: |d| <~ 0,4 pont P0/P2-n.\n')

out.append('### T2. (b) T1-szimmetrizalas jovoslata vs mert (kiolvasas-korrigalt hisztogram, szazalekpont)\n')
out.append('delta_eff = regiszter-atlagos t_cz*Gamma_eff/2 (Gamma_eff = %.2e /s a 5. futas w_idle meredekseg-illesztesebol, T1_eff = %.0f us); delta_cal ugyanez a kalibracios T1-gyel. "full" = TELJES szimmetrizalas (a_t=b_t=(a+b)/2 az nt-illesztesbol): felso korlat.\n' % (t1['Gamma_eff_per_s'], 1e6/t1['Gamma_eff_per_s']))
out.append('| par | aramkor | CZ/qubit-ido t_cz (us) | intra/inter CZ | delta_cal | delta_eff | mert dP0 | (b) dP0 | mert dP2 | (b) dP2 (eff) | full-szimm. dP2 | mert dP3 | (b) dP3 | mert/(b) dP2 |')
out.append('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for d in t1['decomp']:
    ht = np.array(d['h_tw']); hn = np.array(d['h_nt']); pe = np.array(d['pred_hist']['eff_Gamma']); pf = np.array(d['pred_hist']['full_sym_bound'])
    od = ht - hn; pb = pe - hn
    out.append('| %s | %s r=%d | %.2f | %d/%d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %.1f |' % (
        d['pair'], d['config'], d['r'], d['tcz_per_qubit_s']*1e6, d['n_intra_cz'], d['n_inter_cz'], pu(d['delta_cal']), pu(d['delta_eff']),
        pc(od[0]), pc(pb[0]), pc(od[2]), pc(pb[2]), pc(pf[2] - hn[2]), pc(od[3]), pc(pe[3]-hn[3]), od[2]/pb[2] if pb[2] > 0 else float('nan')))
out.append('')

out.append('### T3. Dekompozicio: illesztett qubitenkenti (a: 1->0, b: 0->1) es regiszteren belueli XX-par (q) ráták, kiolvasas-korrigalt, szazalekpont\n')
out.append('A 3 parameter a (P0,P2,P3)-ra pontosan illeszkedik (nincs szabadsagi fok), ezert a q NEM kulon bizonyiték: a P3-tobbletet nyeli el (korrelalt par-flip VAGY a qubitek heterogen b-je).\n')
out.append('| par | aramkor | nt: a/b/q | tw: a/b/q | da [CI] | db [CI] | dq [CI] | d(a+b) [CI] | (b) jovolt da / db |')
out.append('|---|---|---|---|---|---|---|---|---|')
for d in t1['decomp']:
    f = lambda t: '%s [%s,%s]' % (pc(t[0]), pc(t[1]), pc(t[2]))
    out.append('| %s | %s r=%d | %s/%s/%s | %s/%s/%s | %s | %s | %s | %s | %s / %s |' % (
        d['pair'], d['config'], d['r'], pu(d['fit_nt'][0]), pu(d['fit_nt'][1]), pu(d['fit_nt'][2]), pu(d['fit_tw'][0]), pu(d['fit_tw'][1]), pu(d['fit_tw'][2]),
        f(d['dfit']['a']), f(d['dfit']['b']), f(d['dfit']['q']), f(d['dfit']['apb']), pc(-d['delta_eff']), pc(d['delta_eff'])))
out.append('')

out.append('### T4. Korrelacio es kiolvasasi padlo\n')
out.append('| par | aramkor | C2 tw / nt (P(w_k=2 & w_l=2) / szorzat) | J=P(mind valid)/Pi P(reg valid) tw / nt | Z_glob tw / nt |')
out.append('|---|---|---|---|---|')
for r in t1['pairs']:
    if r['pair'].startswith('A1 vs notwirl') or r['pair'].startswith('J1_main12 (16:18)'):
        out.append('| %s | %s r=%d | %.2f / %.2f | %.2f / %.2f | %.3f / %.3f |' % (r['pair'].split(' (')[0], r['config'], r['r'], r['tw']['C2'], r['nt']['C2'], r['tw']['J'], r['nt']['J'], r['tw']['Z'], r['nt']['Z']))
out.append('\nKiolvasasi padlo (spam_onehot, P0/P1/P2/P3 %): ' + '; '.join('%s: %s' % (k, np.round(np.array(v)*100, 2).tolist()) for k, v in t1['readout_floor'].items() if isinstance(v, list) and len(v) == 4)
           + '. Atlag e01/e10 (J1): %s.\n' % np.round(np.array(t1['readout_floor']['J1_main12 (tw)_e01_e10_mean'])*100, 2).tolist())

out.append('### T5. Qubitenkenti regresszio: a twirling okozta P(1)-valtozas (azonos peldany, qubitenkent)\n')
out.append('| minta | n | k_T1 (x1=t_cz/(2T1)(1-2P1); (b) szerint 1) | R2 | k_ncz (N_CZ,q) | R2 | N_CZ,q(1-2P1): meredekseg, R2 | N_CZ,q(1-P1): R2 | N_CZ,q(1-P1)/T1: R2 |')
out.append('|---|---|---|---|---|---|---|---|---|')
for r in pq:
    out.append('| %s | %d | %.1f +- %.1f | %.2f | %.2e | %.2f | %.2e +- %.1e, %.2f | %.2f | %.2f |' % (
        r['label'], r['n'], r['k_T1'][0], r['k_T1'][1], r['k_T1'][2], r['k_ncz'][0], r['k_ncz'][2], r['k_ncz_1m2p'][0], r['k_ncz_1m2p'][1], r['k_ncz_1m2p'][2], r['k_ncz_zero'][2], r['k_ncz_zero_over_T1'][2]))
out.append('')

# ---------------- Streif
rows = st['rows']
out.append('### T6. Effektiv Streif-p (minden futas, minden aramkor; pen: NEM egy-forro kezdes, csak tajekoztato)\n')
out.append('p_joint: a 4 (15 qubiten 5) regiszter egyuttes ervenyes aranyabol, p_joint = f^-1(V^(1/nreg)); p_reg: regiszterenkenti ervenyes aranyokbol (atlag +- SD a regiszterek kozott); J/P = egyuttes / regiszter-szorzat (fuggetlenseg). Padlo (spam_onehot, ugyanazon futas) p_reg: ' +
           '; '.join('%d. futas: %.4f' % (k, v['p_reg']) for k, v in sorted({int(r['run']): r['p_floor_run'] for r in rows if r['p_floor_run']}.items())) + '.\n')
out.append('| futas | job | tw | DD | aramkor | CZ | t (us) | valid % | p_joint | p_reg | J/P | P2/P0 | forras (CZ,t) |')
out.append('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for r in rows:
    if r['config'].startswith('spam'): continue
    pen = ' (pen!)' if not r['valid_start'] else ''
    out.append('| %d | %s | %s | %s | %s r=%d%s | %d | %.1f | %.1f | %.4f | %.4f+-%.4f | %.2f | %s | %s |' % (
        r['run'], r['arm'], 'igen' if r['tw'] else 'nem', ('igen' if r['dd'] else 'nem'), r['config'], r['r'], pen, r['cz'], r['dur_s']*1e6, r['valid_joint']*100,
        r['p_joint'], r['p_reg_mean'], r['p_reg_sd'], r['indep_ratio'], ('%.2f' % r['p2_over_p0']) if r['p2_over_p0'] is not None else '-', 'json' if r['src'] == 'json' else 'run3-bol'))
out.append('')
out.append('### T7. Modellillesztes (utolagos; p_reg_mean-re es p_joint-ra; N: 1000 CZ, t: 10 us egysegben)\n')
for k, v in st['fits'].items():
    if k in ('stretch', 'run4_to_J5'): continue
    out.append('**%s**\n' % k)
    out.append('| modell | egyutthatok (c0, N, t) | RMS(p) | chi2 | AIC |'); out.append('|---|---|---|---|---|')
    for mn, m in v['models'].items():
        out.append('| %s | %s | %.4f | %.1f | %.1f |' % (mn, ', '.join('%.4f' % b for b in m['beta']), m['rms_p'], m['chi2'], m['AIC']))
    out.append('')
out.append('**Stretch-teszt (5. futas, twirling nelkul; a stretch aramkorok NINCSENEK a tanitoban)**\n')
for vn, d in st['fits']['stretch'].items():
    out.append('%s (n_tanito=%d); stretch2/stretch3 mert p_reg: %s\n' % (vn, d['n_train'], np.round(list(d['models'].values())[0]['stretch_meas'], 4).tolist()))
    out.append('| modell | RMS tanito | stretch2 hiba | stretch3 hiba |'); out.append('|---|---|---|---|')
    for mn, m in d['models'].items():
        out.append('| %s | %.4f | %+.4f | %+.4f |' % (mn, m['rms_train'], m['stretch_err'][0], m['stretch_err'][1]))
    out.append('')
v = st['fits']['run4_to_J5']
out.append('**A 4. futas (twirling nelkuli) illesztesei -> 5. futas (masik nap), nem tanito**\n')
out.append('| aramkor | mert p_reg | ' + ' | '.join(v['pred'].keys()) + ' |'); out.append('|---|---|' + '---|' * len(v['pred']))
for i, rw in enumerate(v['rows']):
    out.append('| %s r=%d (CZ %d, %.1f us) | %.4f | ' % (rw[0], rw[1], rw[2], rw[3]*1e6, v['meas'][i]) + ' | '.join('%.4f' % v['pred'][mn][i] for mn in v['pred']) + ' |')
out.append('')
open(os.path.join(HERE, 'tables.md'), 'w', encoding='utf-8').write('\n'.join(out))
json.dump(dict(note='twirl_task1.py / streif_task2.py / twirl_perqubit.py kimenetei osszefesulve; utolagos illesztes, nem joslat', task1=t1, streif=st, perqubit=pq),
          open(os.path.join(HERE, 'twirl_streif.json'), 'w'), indent=1, default=float)
print('ok', len(out))
