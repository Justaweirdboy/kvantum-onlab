"""2. feladat: Streif-modell (regiszterenkent fuggetlen szimmetrikus bitfordulas, p) utolagos illesztese. UTOLAGOS ILLESZTES, NEM JOSLAT.
Modell: egy 3 qubites egy-gerjesztesu regiszter tulelese  f(p) = (1-p)^3 + 2 p^2 (1-p)  (levezetes: twirl_streif.md).
Kimenet: streif.json. Futtatas: python streif_task2.py
"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from qiskit import qpy
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))

def f_surv(p): return (1-p)**3 + 2*p**2*(1-p)
def f_inv(v):
    """p in [0,1], f(p)=v  (f szigoruan csokkeno [0,1]-en: f' = -(9p^2-10p+3) < 0)"""
    v = min(max(v, 1e-12), 1.0)
    return brentq(lambda p: f_surv(p) - v, 0.0, 1.0)

# ---- ellenorzesek
assert abs(f_surv(0.5) - 3/8) < 1e-15 and abs(f_surv(0.5)**4 - 81/4096) < 1e-15
# szamolt ellenorzes: kimerito osszegzes
def f_brute(p):
    tot = 0
    for s in range(8):
        # kezdes 100: bit0=1
        pass
    import itertools
    for flips in itertools.product([0, 1], repeat=3):
        pr = np.prod([p if x else 1-p for x in flips])
        st = [1, 0, 0]; st = [a ^ b for a, b in zip(st, flips)]
        if sum(st) == 1: tot += pr
    return tot
assert all(abs(f_brute(p) - f_surv(p)) < 1e-12 for p in (0.01, 0.2, 0.5, 0.9))

ARMS = [(1, 'run1_DD'), (1, 'run1_noDD'), (2, 'run2_DD'), (2, 'run2_noDD')]

def load_all():
    """minden futas minden jobja: lista dict(run, arm, tw, dd, circuits)"""
    out = []
    for n in RUNS:
        for a in load_run(n):
            arm = a['arm']
            if n in (1, 2):
                arm = ('J_DD' if a['opt']['dd'] else 'J_noDD') + '_run%d' % n
            out.append(dict(run=n, arm=arm, tw=bool(a['opt']['twirling']), dd=bool(a['opt']['dd']), dd_seq=a['opt'].get('dd_sequence'), circuits=a['circuits']))
    return out

def run12_cz_dur():
    """1-2. futas: nincs cz/duration_s a jsonban -> a 3. futas J1_main12 azonos (config,r) aramkoreibol; ellenorzes: az ISA-qpy CZ-szama."""
    j1 = [a for a in load_run(3) if a['arm'] == 'J1_main12'][0]
    ref = {}
    for c in j1['circuits']:
        if c['kind'] == 'qaoa': ref.setdefault((c['config'], c['r']), []).append((c['cz'], c['duration_s']))
    out = {}
    check = []
    for n in (1, 2):
        d = os.path.join(ROOT, RUNS[n][0].replace('/', os.sep))
        for f in sorted(glob.glob(os.path.join(d, 'result_*.json'))):
            j = json.load(open(f)); isa = qpy.load(open(os.path.join(d, j['isa_from_job_file']), 'rb'))
            for c, x in zip(isa, j['circuits']):
                ncz = sum(1 for ci in c.data if ci.operation.name == 'cz')
                key = (x['config'], x['r'])
                r3 = ref.get(key)
                ok = bool(r3) and any(abs(ncz - z) <= 0 for z, _ in r3)
                check.append(ok)
                out[(n, os.path.basename(f), x['config'], x['r'], x['seed'])] = (ncz, float(np.mean([t for _, t in r3])) if r3 else None, ok)
    return out, all(check), len(check)

def circuit_stats(c, nreg):
    """per-reg ervenyes arany, kozos ervenyes"""
    w, tot = reg_hist(c['counts'], nreg)
    pv = w[:, 1] / tot
    nf, tot2 = 0, 0
    for key, n in c['counts'].items():
        b = key.replace(' ', '')[::-1]; tot2 += n
        if all(b[k*S:(k+1)*S].count('1') == 1 for k in range(nreg)): nf += n
    wh = w / tot
    return pv, nf / tot2, tot2, wh

def build_rows():
    arms = load_all()
    c12, ok12, n12 = run12_cz_dur()
    rows = []
    run_floor = {}
    for a in arms:
        sp0 = [c for c in a['circuits'] if c.get('config', '').startswith('spam_onehot')]
        if sp0 and a['run'] not in run_floor:
            pv0 = [circuit_stats(c, len(next(iter(c['counts'])).replace(' ', '')) // S)[0].mean() for c in sp0]
            run_floor[a['run']] = dict(valid_reg=float(np.mean(pv0)), p_reg=f_inv(float(np.mean(pv0))), src=a['arm'])
    for a in arms:
        # kiolvasasi padlo: spam_onehot (ha van)
        sp = [c for c in a['circuits'] if c.get('config', '').startswith('spam_onehot')]
        pro = None
        if sp:
            pvs = []; js = []
            for c in sp:
                nreg = len(next(iter(c['counts'])).replace(' ', '')) // S
                pv, jv, tot, wh = circuit_stats(c, nreg); pvs.append(pv.mean()); js.append(jv)
            pro = dict(p_reg=f_inv(float(np.mean(pvs))), valid_reg=float(np.mean(pvs)), p_joint=f_inv(float(np.mean(js)) ** (1/nreg)))
        groups = {}
        for c in a['circuits']:
            ideal = c.get('ideal')
            if c['config'].startswith('pen') or (ideal and ideal['feasible'] < 0.999): valid_start = False
            else: valid_start = True
            if c.get('kind') == 'spam' and c['config'] in ('spam_zeros', 'spam_ones'): continue
            key = (c['config'], c['r'])
            groups.setdefault(key, []).append((c, valid_start))
        for (cfg, r), lst in groups.items():
            pvl, jl, whl, ncz, dur = [], [], [], [], []
            src = 'json'
            for c, vs in lst:
                nreg = len(next(iter(c['counts'])).replace(' ', '')) // S
                pv, jv, tot, wh = circuit_stats(c, nreg); pvl.append(pv); jl.append(jv); whl.append(wh)
                ncz.append(c.get('cz')); dur.append(c.get('duration_s'))
            if a['run'] in (1, 2):
                # 1-2. futas: cz/duration a 3. futasbol
                zs = []; ds = []
                for c, vs in lst:
                    hit = [v for k, v in c12.items() if k[0] == a['run'] and k[2] == c['config'] and k[3] == c['r'] and k[4] == c['seed']]
                    zs.append(hit[0][0] if hit else None); ds.append(hit[0][1] if hit else None)
                ncz, dur = zs, ds; src = 'run3_J1 azonos (config,r)'
            ncz_m = float(np.mean([x for x in ncz if x is not None])) if any(x is not None for x in ncz) else None
            dur_m = float(np.mean([x for x in dur if x is not None])) if any(x is not None for x in dur) else None
            pvm = np.mean(pvl, 0)           # (nreg,) regiszterenkent, peldanyok atlaga
            jm = float(np.mean(jl)); nreg = len(pvm)
            vreg_mean = float(pvm.mean())
            preg = [f_inv(float(v)) for v in pvm]
            # peldanyonkenti p_reg -> SE
            pinst = [np.mean([f_inv(float(v)) for v in pv]) for pv in pvl]
            wh = np.mean(whl, 0).mean(0)    # (4,)
            rows.append(dict(run=a['run'], arm=a['arm'], tw=a['tw'], dd=a['dd'], config=cfg, r=r, n_inst=len(lst), valid_start=all(v for _, v in lst),
                             nreg=nreg, cz=ncz_m, dur_s=dur_m, src=src, valid_joint=jm, valid_reg=vreg_mean,
                             prod_reg=float(np.prod(pvm)), indep_ratio=jm / float(np.prod(pvm)),
                             p_joint=f_inv(jm ** (1/nreg)), p_reg_mean=float(np.mean(preg)), p_reg_sd=float(np.std(preg, ddof=1)),
                             p_reg_pooled=f_inv(vreg_mean), p_reg_inst_se=float(np.std(pinst, ddof=1) / math.sqrt(len(pinst))) if len(pinst) > 1 else None,
                             p_floor=pro, p_floor_run=run_floor.get(a['run']), weights=wh.tolist(), p2_over_p0=float(wh[2] / wh[0]) if wh[0] > 0 else None))
    return rows, ok12, n12

# ----------------------------------------------------------------- modellek
def fit_models(X, p, sig):
    """X: (n,3) oszlopok N_CZ (1000-ben), t (10 us-ben), 1; modellek:
    L : p = a + b N + c t            (OLS, sulyozott)
    E2: ln(1-2p) = -(a0 + a N + b t)   (bitfordulasok osszetevodese)
    E1: ln(1-p)  = -(a0 + a N + b t)
    N-only / t-only valtozatok. Mindegyik sulyozott legkisebb negyzetek (sig = a p SE-je; padlo 0.003)."""
    out = {}
    w = 1/np.maximum(sig, 0.003)
    def wls(A, y, wv):
        Aw = A * wv[:, None]; yw = y * wv
        beta, *_ = np.linalg.lstsq(Aw, yw, rcond=None); return beta
    N, t = X[:, 0], X[:, 1]; one = np.ones_like(N)
    specs = {'L_N+t': np.column_stack([one, N, t]), 'L_N': np.column_stack([one, N]), 'L_t': np.column_stack([one, t])}
    for nm, A in specs.items():
        beta = wls(A, p, w); out[nm] = dict(beta=beta.tolist(), kind='lin', cols=nm)
    for lab, tf, inv in (('E2', lambda p: np.log(np.maximum(1-2*p, 1e-9)), lambda y: (1-np.exp(y))/2), ('E1', lambda p: np.log(1-p), lambda y: 1-np.exp(y))):
        for nm, A in (('N+t', np.column_stack([one, N, t])), ('N', np.column_stack([one, N])), ('t', np.column_stack([one, t]))):
            y = tf(p)
            # sulyok: delta modszer: d y / d p
            if lab == 'E2': wv = w * (1-2*p) / 2
            else: wv = w * (1-p)
            beta = wls(A, y, wv); out['%s_%s' % (lab, nm)] = dict(beta=beta.tolist(), kind=lab, cols=nm)
    return out

def predict(model, Xn):
    N, t = Xn[:, 0], Xn[:, 1]; b = np.array(model['beta'])
    cols = model['cols']
    if cols.endswith('N+t') or cols == 'L_N+t': A = np.column_stack([np.ones_like(N), N, t])
    elif cols.endswith('_N') or cols == 'N': A = np.column_stack([np.ones_like(N), N])
    elif cols.endswith('_t') or cols == 't': A = np.column_stack([np.ones_like(N), t])
    else: raise ValueError(cols)
    z = A @ b
    if model['kind'] == 'lin': return z
    if model['kind'] == 'E2': return (1-np.exp(z))/2
    return 1-np.exp(z)

def run_fits(rows):
    res = {}
    def sel(arm, run, cfgs=None, extra=lambda r: True):
        return [r for r in rows if r['arm'] == arm and r['run'] == run and r['valid_start'] and r['cz'] is not None and extra(r)
                and (cfgs is None or r['config'] in cfgs)]
    def XY(rs, which='p_reg_mean'):
        X = np.array([[r['cz']/1000, r['dur_s']*1e5, 1] for r in rs])   # N in 1000 CZ, t in 10 us
        p = np.array([r[which] for r in rs]); sig = np.array([(r['p_reg_inst_se'] or 0.003) for r in rs])
        return X, p, sig
    train = {
     'tw (J1_main12, 3. futas)': sel('J1_main12', 3, extra=lambda r: r['config'] != 'pen'),
     'nt (J4_notwirl12, 4. futas)': sel('J4_notwirl12', 4, extra=lambda r: r['config'] != 'pen'),
    }
    for nm, rs in train.items():
        for which in ('p_reg_mean', 'p_joint'):
            X, p, sig = XY(rs, which)
            models = fit_models(X, p, sig)
            tab = {}
            for mn, m in models.items():
                pr = predict(m, X); rms = float(np.sqrt(np.mean((pr - p)**2))); chi2 = float(np.sum(((pr-p)/np.maximum(sig, 0.003))**2))
                k = len(m['beta']); tab[mn] = dict(beta=m['beta'], rms_p=rms, chi2=chi2, k=k, n=len(p), AIC=float(len(p)*math.log(max(np.mean((pr-p)**2), 1e-12)) + 2*k))
            res['%s | %s' % (nm, which)] = dict(models=tab, pts=[(r['config'], r['r'], r['cz'], r['dur_s'], float(p_)) for r, p_ in zip(rs, p)],
                                                 X=X.tolist(), p=p.tolist(), sig=sig.tolist())
    # --- stretch-teszt (5. futas, twirling nelkul): a taniton nem szerepel a stretch; ket valtozat: w_idle nelkul (kollinearis) es w_idle-lel
    j5 = [r for r in rows if r['arm'] == 'J5_m3test' and r['cz'] is not None and r['valid_start']]
    stretch = [r for r in j5 if 'stretch' in r['config']]
    # a w_idle/w_delay csoportok 'r' = 0 es config='w_idle_16us' stb.
    variants = {
      'A: tanito = w_only, KM r=3,6,8 (kollinearis N~t)': [r for r in j5 if 'stretch' not in r['config'] and not r['config'].startswith('w_idle') and not r['config'].startswith('spam')],
      'B: tanito = A + w_idle 8/16/32/48 us (N=40, t valtozik)': [r for r in j5 if 'stretch' not in r['config'] and not r['config'].startswith('spam')],
    }
    res['stretch'] = {}
    for vn, rs in variants.items():
        X, p, sig = XY(rs, 'p_reg_mean'); Xs, ps, _ = XY(stretch, 'p_reg_mean')
        models = fit_models(X, p, sig); tab = {}
        for mn, m in models.items():
            pr = predict(m, X); prs = predict(m, Xs)
            tab[mn] = dict(beta=m['beta'], rms_train=float(np.sqrt(np.mean((pr-p)**2))), stretch_pred=prs.tolist(), stretch_meas=ps.tolist(),
                           stretch_err=(prs - ps).tolist(), stretch_rms=float(np.sqrt(np.mean((prs-ps)**2))))
        res['stretch'][vn] = dict(models=tab, n_train=len(p), stretch_cfg=[(r['config'], r['cz'], r['dur_s']) for r in stretch])
    # --- az nt (4. futas, J4_notwirl12) illesztes elorejelzese a J5-ra (nem tanito; masik nap, ugyanaz a gep/gyuru)
    rs4 = sel('J4_notwirl12', 4, extra=lambda r: r['config'] != 'pen')
    X4, p4, s4 = XY(rs4, 'p_reg_mean'); m4 = fit_models(X4, p4, s4)
    tgt = [r for r in j5 if not r['config'].startswith('w_idle') and not r['config'].startswith('spam')]
    Xt, pt, _ = XY(tgt, 'p_reg_mean')
    res['run4_to_J5'] = dict(rows=[(r['config'], r['r'], r['cz'], r['dur_s']) for r in tgt], meas=pt.tolist(),
                             pred={mn: predict(m, Xt).tolist() for mn, m in m4.items()})
    return res

def main():
    rows, ok12, n12 = build_rows()
    print('1-2. futas ISA CZ-szam egyezik a 3. futas azonos (config,r) aramkoreivel:', ok12, n12)
    fits = run_fits(rows)
    json.dump(dict(rows=rows, fits=fits, run12_cz_check=dict(all_match=ok12, n=n12)), open(os.path.join(HERE, 'streif.json'), 'w'), indent=1, default=float)
    for r in rows:
        if r['config'].startswith('spam'): continue
        print('%d %-14s tw=%d dd=%d %-18s r=%d n=%2d CZ=%s t=%s valid=%.3f p_joint=%.4f p_reg=%.4f+-%.4f indep=%.2f P2/P0=%s' % (
            r['run'], r['arm'][:14], r['tw'], r['dd'], r['config'][:18], r['r'], r['n_inst'], r['cz'], ('%.1f' % (r['dur_s']*1e6)) if r['dur_s'] else None,
            r['valid_joint'], r['p_joint'], r['p_reg_mean'], r['p_reg_sd'], r['indep_ratio'], ('%.2f' % r['p2_over_p0']) if r['p2_over_p0'] else None))
    for k, v in fits.items():
        if k == 'run4_to_J5':
            print('RUN4 modell -> J5'); print('   ', v['rows']); print('    meas', np.round(v['meas'], 4))
            for mn, pr in v['pred'].items(): print('   %-8s' % mn, np.round(pr, 4))
            continue
        if k == 'stretch':
            for vn, d in v.items():
                print('STRETCH', vn, 'n_train', d['n_train'])
                for mn, m in d['models'].items(): print('   %-8s rms_train %.4f  stretch rms %.4f  err %s' % (mn, m['rms_train'], m['stretch_rms'], np.round(m['stretch_err'], 4)))
        else:
            print('FIT', k)
            for mn, m in v['models'].items(): print('   %-8s beta %s rms_p %.4f chi2 %.1f AIC %.1f' % (mn, np.round(m['beta'], 4), m['rms_p'], m['chi2'], m['AIC']))

if __name__ == '__main__':
    main()
