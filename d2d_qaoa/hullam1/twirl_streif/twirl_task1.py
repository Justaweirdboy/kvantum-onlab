"""1. feladat: twirling-mechanizmus a sulyhisztogramokbol. Csak meglevo nyers counts-ot olvas, semmit nem kuld.
Kimenet: task1.json (+ konzol). Futtatas: python twirl_task1.py
Modell- es jelolesjegyzet: lasd twirl_streif.md.
"""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from geometry import geometry
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
B = 1000
RNG = np.random.default_rng(20261125)
NREG = 4

# ------------------------------------------------------------------ jellemzo-matrix (a counts-ban linearis jellemzok)
def feature_matrix(counts):
    """Egyedi allapotok x jellemzok. Oszlopok: [0:16] reg k, suly h (k*4+h); [16:48] reg k 8-allapot (16+k*8+s);
    [48] (-1)^(teljes suly); [49:55] parok (k<l) mindketto suly==2; [55:61] parok mindketto suly!=1;
    [61] globalisan ervenyes; [62:68] parok mindketto suly==0 ; [68:74] parok mindketto suly==3"""
    keys = list(counts.keys()); n = np.array([counts[k] for k in keys], float)
    F = np.zeros((len(keys), 74))
    pairs = list(itertools.combinations(range(NREG), 2))
    for i, key in enumerate(keys):
        b = key.replace(" ", "")[::-1]
        w = []
        for k in range(NREG):
            seg = b[k*S:(k+1)*S]; h = seg.count("1"); w.append(h)
            F[i, k*4+h] = 1
            s = sum((seg[j] == "1") << j for j in range(S)); F[i, 16+k*8+s] = 1
        F[i, 48] = (-1) ** sum(w)
        for pi, (k, l) in enumerate(pairs):
            F[i, 49+pi] = (w[k] == 2 and w[l] == 2)
            F[i, 55+pi] = (w[k] != 1 and w[l] != 1)
            F[i, 62+pi] = (w[k] == 0 and w[l] == 0)
            F[i, 68+pi] = (w[k] == 3 and w[l] == 3)
        F[i, 61] = all(x == 1 for x in w)
    return n, F

def stat_vec(n, F):
    """(n: db, F) -> jellemzo-atlag-vektor (74)"""
    return (n @ F) / n.sum()

# ------------------------------------------------------------------ kiolvasas
def readout_tables(job_circuits):
    """fizikai qubit -> (e01, e10) a job spam_zeros / spam_ones aramkoreibol"""
    sp = {c['config']: c for c in job_circuits if c.get('kind') == 'spam'}
    e01 = {}; e10 = {}
    for name, store in (('spam_zeros', e01), ('spam_ones', e10)):
        c = sp[name]; p1 = qubit_flip_rates(c['counts'], len(c['meas_phys']))
        for i, q in enumerate(c['meas_phys']): store[q] = p1[i] if name == 'spam_zeros' else 1 - p1[i]
    return e01, e10

def confusion3(e01s, e10s):
    """3 qubites konfuzios matrix A[m,t] (index bit0 = a regiszter 0. qubitje)"""
    mats = [np.array([[1-e01, e10], [e01, 1-e10]]) for e01, e10 in zip(e01s, e10s)]
    return np.kron(mats[2], np.kron(mats[1], mats[0]))

WEIGHT_OF_STATE = np.array([bin(s).count("1") for s in range(8)])

def corrected_hist_from_vec(vec, meas_phys, e01, e10):
    """vec: stat_vec; regiszterenkenti 8-allapot -> tenzor-inverzio -> sulyhisztogram (4 regiszter atlaga)"""
    out = np.zeros(4)
    for k in range(NREG):
        d = vec[16+k*8:16+k*8+8]
        qs = meas_phys[k*S:(k+1)*S]
        A = confusion3([e01[q] for q in qs], [e10[q] for q in qs])
        t = np.linalg.solve(A, d)
        for s in range(8): out[WEIGHT_OF_STATE[s]] += t[s]
    return out / NREG

def raw_hist(vec):
    return np.array([sum(vec[k*4+h] for k in range(NREG)) / NREG for h in range(4)])

# ------------------------------------------------------------------ csoportok
def load_arm(run, arm):
    a = [x for x in load_run(run) if x['arm'] == arm][0]
    try:
        e01, e10 = readout_tables(a['circuits'])
    except KeyError:      # pl. J4_ref12: nincs SPAM -> ugyanazon futas masik jobjabol (J4_notwirl12; a SPAM-aramkorok CZ-mentesek)
        e01, e10 = readout_tables([x for x in load_run(run) if x['arm'] == 'J4_notwirl12'][0]['circuits'])
    circ = {}
    for c in a['circuits']:
        if c.get('kind') == 'spam' or c['kind'] == 'w_delay' or c['kind'] == 'w_idle': continue
        circ[(c['config'], c['r'], c['seed'])] = c
    return dict(run=run, arm=arm, circ=circ, e01=e01, e10=e10, opt=a['opt'], circuits=a['circuits'])

_cache = {}
def prep(arm_d, key):
    ck = (arm_d['run'], arm_d['arm'], key)
    if ck not in _cache:
        c = arm_d['circ'][key]; n, F = feature_matrix(c['counts']); _cache[ck] = (n, F, c['meas_phys'])
    return _cache[ck]

def group_stats(arm_d, config, r, boot=0):
    """csoportatlag (peldanyok atlaga) + bootstrap-replikatumok (lovesek ujramintavetele peldanyonkent)"""
    keys = sorted(k for k in arm_d['circ'] if k[0] == config and k[1] == r)
    vecs = []; boots = []
    for k in keys:
        n, F, mp = prep(arm_d, k)
        vecs.append(stat_vec(n, F))
        if boot:
            N = int(n.sum()); R = RNG.multinomial(N, n / N, size=boot)
            boots.append((R @ F) / N)
    V = np.mean(vecs, 0)
    Vb = np.mean(boots, 0) if boot else None
    return keys, np.array(vecs), V, (np.array(boots) if boot else None), Vb

# ------------------------------------------------------------------ modell: 3 qubites regiszter
def model_hist(a, b, q):
    """Egy regiszter modell: egy-forro kezdes (1/3 egyenletes); qubitenkent fuggetlen aszimmetrikus csatorna
    (1->0: a, 0->1: b); a belul-regiszter XX par-hibak q valoszinuseggel (3 par egyenletesen). Visszaad: (P0,P1,P2,P3) a regiszterben."""
    C1 = np.array([[1-b, a], [b, 1-a]])
    C = np.kron(C1, np.kron(C1, C1))
    v = np.zeros(8); v[[1, 2, 4]] = 1/3
    v = C @ v
    X = np.zeros((8, 8))
    for (i, j) in ((0, 1), (0, 2), (1, 2)):
        m = (1 << i) | (1 << j)
        for s in range(8): X[s ^ m, s] += 1/3
    v = (1-q) * v + q * (X @ v)
    h = np.zeros(4)
    for s in range(8): h[WEIGHT_OF_STATE[s]] += v[s]
    return h

def fit_abq(h, q_free=True):
    """(a,b,q) illesztese a (P0,P2,P3)-ra (3 egyenlet, 3 ismeretlen; q_free=False: q=0, 2 ismeretlen, 3 egyenlet)."""
    tgt = np.array([h[0], h[2], h[3]])
    def res(x):
        a, b = x[0], x[1]; q = x[2] if q_free else 0.0
        m = model_hist(a, b, q); return np.array([m[0], m[2], m[3]]) - tgt
    x0 = [0.05, 0.05, 0.01] if q_free else [0.05, 0.05]
    lo = [0, 0, 0] if q_free else [0, 0]; hi = [0.5, 0.5, 1.0] if q_free else [0.5, 0.5]
    s = least_squares(res, x0, bounds=(lo, hi), xtol=1e-12, ftol=1e-12)
    out = list(s.x) + ([] if q_free else [0.0])
    return np.array(out), float(np.sqrt(np.mean(s.fun**2)))

# ------------------------------------------------------------------ geometria / jovendolesek
_geo = {}
def geo_for(arm_d, config, r, seed):
    ck = (arm_d['run'], arm_d['arm'])
    if ck not in _geo: _geo[ck] = geometry(arm_d['run'], arm_d['arm'])
    for g in _geo[ck]:
        if g['config'] == config and g['r'] == r and g['name'].endswith('seed%d' % seed): return g
    for g in _geo[ck]:
        if g['config'] == config and g['r'] == r: return g
    return None

def mean_tcz_delta(arm_d, config, r, Gamma_eff):
    """regiszter-atlagos (t_cz,q/(2*T1_q)) kalibracios T1-gyel es (t_cz,q*Gamma_eff/2) effektiv rataval, peldanyatlag"""
    dc = []; de = []; tcz = []; intra = []; inter = []
    for k in sorted(k for k in arm_d['circ'] if k[0] == config and k[1] == r):
        g = geo_for(arm_d, config, r, k[2])
        dc.append(np.mean([g['tcz'][q] / (2 * g['T1'][q]) for q in g['tcz']]))
        de.append(np.mean([g['tcz'][q] * Gamma_eff / 2 for q in g['tcz']]))
        tcz.append(np.mean(list(g['tcz'].values()))); intra.append(g['n_intra']); inter.append(g['n_inter'])
    return float(np.mean(dc)), float(np.mean(de)), float(np.mean(tcz)), float(np.mean(intra)), float(np.mean(inter))

def gamma_eff_from_idle():
    """Effektiv lebomlasi rata (1/s) az 5. futas w_idle sorozatabol (twirling nelkul): P0(t) meredeksege."""
    a = load_arm(5, 'J5_m3test'); ts = []; p0 = []
    for c in a['circuits']:
        if c['kind'] == 'w_idle':
            n, F = feature_matrix(c['counts']); v = stat_vec(n, F)
            ts.append(c['duration_s']); p0.append(raw_hist(v)[0])
    ts = np.array(ts); p0 = np.array(p0)
    A = np.vstack([ts, np.ones_like(ts)]).T
    sl, ic = np.linalg.lstsq(A, p0, rcond=None)[0]
    # hiba: peldany (ismetlesek) szoras
    return float(sl), float(ic), len(ts)

# ------------------------------------------------------------------ fo elemzes
def delta_ci(Vb_tw, Vb_nt, idx_fun):
    d = idx_fun(Vb_tw) - idx_fun(Vb_nt)
    return float(np.mean(d)), float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))

def metrics_of(Vv):
    """jellemzok egy (74) vektorbol: P0..P3, odd_reg=P1+P3, Z=<(-1)^W>, valid, C_inf (par-korrelacio), J"""
    P = raw_hist(Vv)
    pairs = list(itertools.combinations(range(NREG), 2))
    pk_inf = np.array([1 - Vv[k*4+1] for k in range(NREG)])
    both_inf = np.mean([Vv[55+i] for i in range(6)])
    prod_inf = np.mean([pk_inf[k] * pk_inf[l] for (k, l) in pairs])
    pk2 = np.array([Vv[k*4+2] for k in range(NREG)])
    both2 = np.mean([Vv[49+i] for i in range(6)]); prod2 = np.mean([pk2[k]*pk2[l] for (k, l) in pairs])
    pv = np.prod([Vv[k*4+1] for k in range(NREG)])
    return dict(P0=P[0], P1=P[1], P2=P[2], P3=P[3], odd=P[1]+P[3], Z=Vv[48], valid=Vv[61],
                C2=both2/prod2 if prod2 > 0 else np.nan, Cinf=both_inf/prod_inf, J=Vv[61]/pv)

def mvec(Vv):
    m = metrics_of(Vv); return np.array([m[k] for k in ('P0', 'P1', 'P2', 'P3', 'odd', 'Z', 'valid', 'C2', 'Cinf', 'J')])
MNAMES = ('P0', 'P1', 'P2', 'P3', 'odd', 'Z', 'valid', 'C2', 'Cinf', 'J')

def analyse_pair(tag, arm_tw, arm_nt, configs, Gamma_eff, spam_w=True):
    rows = []
    for (cfg, r) in configs:
        k_tw, vec_tw, V_tw, Bt, Vb_tw = group_stats(arm_tw, cfg, r, B)
        k_nt, vec_nt, V_nt, Bn, Vb_nt = group_stats(arm_nt, cfg, r, B)
        assert [k[2] for k in k_tw] == [k[2] for k in k_nt], 'peldany-parositas'
        m_tw = mvec(V_tw); m_nt = mvec(V_nt)
        bt = np.array([mvec(v) for v in Vb_tw]); bn = np.array([mvec(v) for v in Vb_nt])
        d = bt - bn
        dm = m_tw - m_nt
        # peldanyonkenti parositott kulonbseg (csak P0,P2,P3,Z)
        pi = np.array([mvec(a) - mvec(b) for a, b in zip(vec_tw, vec_nt)])
        row = dict(pair=tag, config=cfg, r=r, n_inst=len(k_tw), tw=dict(zip(MNAMES, m_tw)), nt=dict(zip(MNAMES, m_nt)),
                   delta={n: dict(val=float(dm[i]), lo=float(np.percentile(d[:, i], 2.5)), hi=float(np.percentile(d[:, i], 97.5)),
                                  inst_mean=float(pi[:, i].mean()), inst_se=float(pi[:, i].std(ddof=1)/np.sqrt(len(pi))),
                                  inst_pos=int((pi[:, i] > 0).sum())) for i, n in enumerate(MNAMES)})
        # kiolvasas-korrigalt hisztogram (tenzor-inverzio a regiszter 8-allapotan)
        def corr(arm_d, vecs):
            hs = []
            for kk, v in zip(sorted(k for k in arm_d['circ'] if k[0] == cfg and k[1] == r), vecs):
                mp = arm_d['circ'][kk]['meas_phys']; hs.append(corrected_hist_from_vec(v, mp, arm_d['e01'], arm_d['e10']))
            return np.mean(hs, 0)
        h_tw = corr(arm_tw, vec_tw); h_nt = corr(arm_nt, vec_nt)
        row['tw_corr'] = h_tw.tolist(); row['nt_corr'] = h_nt.tolist()
        row['delta_corr'] = (h_tw - h_nt).tolist()
        # a kiolvasas-padlo (spam_onehot) - ugyanabbol a jobbol, ha van
        rows.append(row)
    return rows

def spam_floor(arm_d):
    sp = [c for c in arm_d['circuits'] if c.get('config', '').startswith('spam_onehot')]
    if not sp: return None
    hs = []
    for c in sp:
        n, F = feature_matrix(c['counts']); hs.append(raw_hist(stat_vec(n, F)))
    return np.mean(hs, 0).tolist()

def decomposition(arm_tw, arm_nt, cfg, r, Gamma_eff):
    """Illesztett (a,b,q) mind a ket karra (kiolvasas-korrigalt hisztogramon), bootstrap-CI a kulonbsegre,
    es a (b)-mechanizmus jovoslata (delta = t_cz*Gamma/2)."""
    k_tw, vec_tw, V_tw, Bt, Vb_tw = group_stats(arm_tw, cfg, r, B // 2)
    k_nt, vec_nt, V_nt, Bn, Vb_nt = group_stats(arm_nt, cfg, r, B // 2)
    def corr_boot(arm_d, bootarr, keys):
        out = []
        for j in range(bootarr.shape[1]):
            pass
        return None
    # bootstrap-replikatumonkent korrekcio: peldanyonkent kell (nem atlagolt vektorral): ujra a peldanyszintu replikatumok
    def boot_hists(arm_d, keys, nb):
        H = np.zeros((nb, 4))
        per = []
        for kk in keys:
            n, F, mp = prep(arm_d, kk); N = int(n.sum()); R = RNG.multinomial(N, n / N, size=nb)
            Vv = (R @ F) / N
            per.append(np.array([corrected_hist_from_vec(v, mp, arm_d['e01'], arm_d['e10']) for v in Vv]))
        return np.mean(per, 0)
    nb = 200
    Hb_tw = boot_hists(arm_tw, k_tw, nb); Hb_nt = boot_hists(arm_nt, k_nt, nb)
    def point(arm_d, keys, vecs):
        hs = [corrected_hist_from_vec(v, arm_d['circ'][kk]['meas_phys'], arm_d['e01'], arm_d['e10']) for kk, v in zip(keys, vecs)]
        return np.mean(hs, 0)
    h_tw = point(arm_tw, k_tw, vec_tw); h_nt = point(arm_nt, k_nt, vec_nt)
    p_tw, rm_tw = fit_abq(h_tw); p_nt, rm_nt = fit_abq(h_nt)
    fb_tw = np.array([fit_abq(h)[0] for h in Hb_tw]); fb_nt = np.array([fit_abq(h)[0] for h in Hb_nt])
    dfit = fb_tw - fb_nt
    d_cal, d_eff, tcz, n_intra, n_inter = mean_tcz_delta(arm_tw, cfg, r, Gamma_eff)
    # (b) jovoslat: a_t = a_nt - delta, b_t = b_nt + delta (az nt-illesztesbol), kiolvasas-korrigalt hiszto
    pred = {}
    for nm, dd in (('cal_T1', d_cal), ('eff_Gamma', d_eff)):
        pred[nm] = model_hist(max(p_nt[0] - dd, 0), p_nt[1] + dd, p_nt[2]).tolist()
    # felso korlat: TELJES szimmetrizalas (a_t=b_t=(a+b)/2) az nt illesztesbol
    ab = (p_nt[0] + p_nt[1]) / 2
    pred['full_sym_bound'] = model_hist(ab, ab, p_nt[2]).tolist()
    # (a) kovetkezmenye egyszeru elso rendben: DeltaP3 = -DeltaP1 (nincs P0/P2 valtozas) -> a mert DeltaP3 es DeltaP1 aranya
    return dict(config=cfg, r=r, fit_tw=p_tw.tolist(), fit_nt=p_nt.tolist(), fit_rms_tw=rm_tw, fit_rms_nt=rm_nt,
                dfit=dict(a=(float(np.mean(dfit[:, 0])), float(np.percentile(dfit[:, 0], 2.5)), float(np.percentile(dfit[:, 0], 97.5))),
                          b=(float(np.mean(dfit[:, 1])), float(np.percentile(dfit[:, 1], 2.5)), float(np.percentile(dfit[:, 1], 97.5))),
                          q=(float(np.mean(dfit[:, 2])), float(np.percentile(dfit[:, 2], 2.5)), float(np.percentile(dfit[:, 2], 97.5))),
                          apb=(float(np.mean(dfit[:, 0]+dfit[:, 1])), float(np.percentile(dfit[:, 0]+dfit[:, 1], 2.5)), float(np.percentile(dfit[:, 0]+dfit[:, 1], 97.5)))),
                dfit_point=(p_tw - p_nt).tolist(),
                delta_cal=d_cal, delta_eff=d_eff, tcz_per_qubit_s=tcz, n_intra_cz=n_intra, n_inter_cz=n_inter,
                h_tw=h_tw.tolist(), h_nt=h_nt.tolist(), pred_hist=pred)

def main():
    Gam, ic, npts = gamma_eff_from_idle()
    print('Gamma_eff (w_idle, tw nelkul): %.4f /us  (T1_eff = %.0f us), %d pont' % (Gam*1e-6, 1e6/Gam if Gam else 0, npts))
    A1 = load_arm(3, 'J2_A1'); A2 = load_arm(3, 'J2_A2'); NT = load_arm(3, 'J2_notwirl')
    J1 = load_arm(3, 'J1_main12'); J4 = load_arm(4, 'J4_notwirl12'); REF = load_arm(4, 'J4_ref12')
    cfgs_j2 = [('w_only', 0), ('gamma0_cp_seq', 1), ('cp_seq', 3)]
    cfgs_j1 = [('w_only', 0), ('gamma0_cp_seq', 1), ('cp_seq', 1), ('cp_seq', 2), ('cp_seq', 3), ('cp_seq', 4), ('cp_seq', 6),
               ('wrong_cp_seq', 3), ('pen', 3), ('pen', 6)]
    out = dict(Gamma_eff_per_s=Gam, readout_floor={})
    for nm, d in (('J1_main12 (tw)', J1), ('J4_notwirl12', J4), ('J2_A1 (tw)', A1), ('J2_notwirl', NT)):
        out['readout_floor'][nm] = spam_floor(d)
        out['readout_floor'][nm + '_e01_e10_mean'] = [float(np.mean(list(d['e01'].values()))), float(np.mean(list(d['e10'].values())))]
    out['pairs'] = []
    out['pairs'] += analyse_pair('A1 vs notwirl (azonos job-blokk)', A1, NT, cfgs_j2, Gam)
    out['pairs'] += analyse_pair('A2 vs notwirl', A2, NT, cfgs_j2, Gam)
    out['pairs'] += analyse_pair('A1 vs A2 (A/A padlo, mindketto twirlinges)', A1, A2, cfgs_j2, Gam)
    out['pairs'] += analyse_pair('J1_main12 (16:18) vs J4_notwirl12 (16:30)', J1, J4, cfgs_j1, Gam)
    out['pairs'] += analyse_pair('J1_main12 vs J4_ref12 (twirlinges, 12 perc: drift-korlat)', J1, REF, [('cp_seq', 3), ('w_only', 0)], Gam)
    out['pairs'] += analyse_pair('J4_ref12 (tw) vs J4_notwirl12', REF, J4, [('cp_seq', 3), ('w_only', 0)], Gam)
    # dekompozicio
    out['decomp'] = []
    for tag, tw, nt, cfgs in (('A1/NT', A1, NT, cfgs_j2), ('J1/J4', J1, J4, [c for c in cfgs_j1 if c[0] != 'pen'])):
        for (cfg, r) in cfgs:
            d = decomposition(tw, nt, cfg, r, Gam); d['pair'] = tag; out['decomp'].append(d)
            print(tag, cfg, r, 'dfit a/b/q', np.round(np.array(d['dfit_point'])*100, 2), 'delta_cal %.3f%% delta_eff %.3f%%' % (d['delta_cal']*100, d['delta_eff']*100))
    json.dump(out, open(os.path.join(HERE, 'task1.json'), 'w'), indent=1, default=float)
    # tomor kiiras
    def f(x): return '%+.2f' % (x*100)
    for row in out['pairs']:
        dl = row['delta']
        print('%-48s %-14s r=%d | tw P0..3 %s | nt %s | d P0 %s [%s,%s] P2 %s [%s,%s] P3 %s [%s,%s] Z %s' % (
            row['pair'][:48], row['config'], row['r'], np.round([row['tw'][k]*100 for k in ('P0','P1','P2','P3')], 2),
            np.round([row['nt'][k]*100 for k in ('P0','P1','P2','P3')], 2),
            f(dl['P0']['val']), f(dl['P0']['lo']), f(dl['P0']['hi']), f(dl['P2']['val']), f(dl['P2']['lo']), f(dl['P2']['hi']),
            f(dl['P3']['val']), f(dl['P3']['lo']), f(dl['P3']['hi']), f(dl['Z']['val'])))

if __name__ == '__main__':
    main()
