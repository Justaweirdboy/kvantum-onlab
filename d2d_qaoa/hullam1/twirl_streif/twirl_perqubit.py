"""Qubitenkenti elemzes: a twirling okozta P(1)-valtozas (twirlinges - twirling nelkuli, azonos peldany) fuggese
 x1 = (t_cz,q / (2 T1_q)) * (1 - 2 P1_nt,q)   [(b) T1-szimmetrizalas jovoslata, meredekseg = 1]
 x2 = N_CZ,q                                   [a kapuk szamaval aranyos, T1-fuggetlen forras]
Eredmeny: perqubit.json"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from geometry import geometry
HERE = os.path.dirname(os.path.abspath(__file__))

def arm_circuits(run, arm):
    a = [x for x in load_run(run) if x['arm'] == arm][0]
    g = geometry(run, arm)
    d = {}
    for c, gg in zip(a['circuits'], g):
        if c['kind'] == 'qaoa': d[(c['config'], c['r'], c['seed'])] = (c, gg)
    return d

def per_qubit(c):
    mp = c['meas_phys']; p1 = qubit_flip_rates(c['counts'], len(mp)); return {q: p1[i] for i, q in enumerate(mp)}

def collect(tw, nt, keys):
    rows = []
    for k in keys:
        if k not in tw or k not in nt: continue
        (ct, gt), (cn, gn) = tw[k], nt[k]
        pt, pn = per_qubit(ct), per_qubit(cn)
        for q in pt:
            rows.append(dict(cfg=k[0], r=k[1], seed=k[2], q=q, y=pt[q]-pn[q], pn=pn[q], tcz=gt['tcz'][q], ncz=gt['nczq'][q], T1=gt['T1'][q]))
    return rows

def regress(rows, label):
    y = np.array([r['y'] for r in rows])
    x1 = np.array([r['tcz']/(2*r['T1'])*(1-2*r['pn']) for r in rows]); x2 = np.array([r['ncz'] for r in rows], float)
    out = dict(label=label, n=len(rows), mean_y=float(y.mean()))
    def ols(X):
        X = np.column_stack(X); beta, res, *_ = np.linalg.lstsq(X, y, rcond=None)
        r = y - X @ beta; dof = len(y)-X.shape[1]; s2 = (r@r)/dof
        cov = s2*np.linalg.inv(X.T@X); return beta, np.sqrt(np.diag(cov)), 1-(r@r)/((y-y.mean())@(y-y.mean())) if False else 1-(r@r)/(y@y)
    b1, e1, R1 = ols([x1]); b2, e2, R2 = ols([x2]); b12, e12, R12 = ols([x1, x2])
    out.update(k_T1=[float(b1[0]), float(e1[0]), float(R1)], k_ncz=[float(b2[0]), float(e2[0]), float(R2)],
               both=[[float(v) for v in b12], [float(v) for v in e12], float(R12)])
    # korrelacio qubitenkent atlagolt pontokkal (12 qubit): a T1-valtozatossag ellenorzesehez
    x3 = np.array([r['ncz']*(1-r['pn']) for r in rows], float)                     # extra felfele-fordulas ~ kapuszam x (1-P1)
    x5 = np.array([r['ncz']*(1-r['pn'])/r['T1']*1e-4 for r in rows], float)         # ugyanaz / T1_q
    x6 = np.array([r['ncz']*(1-2*r['pn'])*1.0 for r in rows], float)
    b3, e3, R3 = ols([x3]); b5, e5, R5 = ols([x5]); b6, e6, R6 = ols([x6])
    out.update(k_ncz_zero=[float(b3[0]), float(e3[0]), float(R3)], k_ncz_zero_over_T1=[float(b5[0]), float(e5[0]), float(R5)],
               k_ncz_1m2p=[float(b6[0]), float(e6[0]), float(R6)])
    out['T1_range_us'] = [float(min(r['T1'] for r in rows)*1e6), float(max(r['T1'] for r in rows)*1e6)]
    out['corr_x1_x2'] = float(np.corrcoef(x1, x2)[0, 1])
    return out

if __name__ == '__main__':
    J1 = arm_circuits(3, 'J1_main12'); J4 = arm_circuits(4, 'J4_notwirl12'); A1 = arm_circuits(3, 'J2_A1'); NT = arm_circuits(3, 'J2_notwirl')
    res = []
    km = [k for k in J1 if k[0] == 'cp_seq']
    res.append(regress(collect(J1, J4, km), 'J1/J4, KM r=1..6 (pooled)'))
    res.append(regress(collect(J1, J4, [k for k in km if k[1] >= 3]), 'J1/J4, KM r=3,4,6'))
    res.append(regress(collect(A1, NT, [k for k in A1 if k[0] == 'cp_seq']), 'A1/NT, KM r=3'))
    res.append(regress(collect(J1, J4, [k for k in J1 if k[0] in ('w_only', 'gamma0_cp_seq')]), 'J1/J4, w_only + gamma0 r=1'))
    for r in res:
        print(r['label'], 'n=%d' % r['n'], 'k_T1 %.2f+-%.2f (R2 %.3f)' % tuple(r['k_T1']), 'k_ncz %.2e+-%.1e (R2 %.3f)' % tuple(r['k_ncz']),
              'both', np.round(r['both'][0], 4), 'se', np.round(r['both'][1], 4), 'R2 %.3f' % r['both'][2], '| ncz*(1-P1): R2 %.3f ; /T1: R2 %.3f ; ncz*(1-2P1): R2 %.3f' % (r['k_ncz_zero'][2], r['k_ncz_zero_over_T1'][2], r['k_ncz_1m2p'][2]), 'corr(x1,x2) %.2f' % r['corr_x1_x2'], 'T1 range', np.round(r['T1_range_us']))
    json.dump(res, open(os.path.join(HERE, 'perqubit.json'), 'w'), indent=1)
