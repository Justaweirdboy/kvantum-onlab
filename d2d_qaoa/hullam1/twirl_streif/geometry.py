"""ISA-aaramkor geometria: CZ-k intra/inter-regiszter szetosztasa, qubitenkenti CZ-ablak ideje, kalibracios T1.
A regiszterek: a meas_phys lista (clbit i -> fizikai qubit) 3-asaival. Az ISA-circuits.qpy sorrendje = result json circuits sorrendje (ellenorizve: CZ-szam egyezik)."""
import sys, os, json, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from qiskit import qpy

def cal_tables(j):
    cal = j['calibration_at_job_time']
    T1 = {}; T2 = {}
    for q, rec in enumerate(cal['qubits']):
        for p in rec:
            if p['name'] == 'T1': T1[q] = p['value'] * 1e-6
            if p['name'] == 'T2': T2[q] = p['value'] * 1e-6
    czlen = {}
    for g in cal['gates']:
        if g['gate'] == 'cz':
            for p in g['parameters']:
                if p['name'] == 'gate_length': czlen[tuple(sorted(g['qubits']))] = p['value'] * 1e-9
    return T1, T2, czlen

def geometry(run, arm):
    d = os.path.join(ROOT, RUNS[run][0].replace('/', os.sep))
    f = [x for x in glob.glob(os.path.join(d, 'result_*.json')) if (arm in os.path.basename(x))][0]
    j = json.load(open(f))
    qf = os.path.join(d, j['isa_from_job_file'])
    isa = qpy.load(open(qf, 'rb'))
    T1, T2, czlen = cal_tables(j)
    out = []
    for c, x in zip(isa, j['circuits']):
        mp = x['meas_phys']; nreg = len(mp) // S
        regof = {mp[i]: i // S for i in range(len(mp))}
        n_intra = n_inter = 0; tcz = {q: 0.0 for q in mp}; ncz = 0; nczq = {q: 0 for q in mp}
        for ci in c.data:
            if ci.operation.name == 'cz':
                a, b = sorted(c.find_bit(q).index for q in ci.qubits)
                ncz += 1
                L = czlen.get((a, b), float(np.mean(list(czlen.values()))))
                for q in (a, b):
                    if q in tcz: tcz[q] += L; nczq[q] += 1
                if regof.get(a) is not None and regof.get(b) is not None and regof[a] == regof[b]: n_intra += 1
                else: n_inter += 1
        out.append(dict(name=x['name'], config=x['config'], r=x['r'], kind=x.get('kind'), cz=ncz, cz_json=x.get('cz'),
                        n_intra=n_intra, n_inter=n_inter, tcz=tcz, nczq=nczq, T1={q: T1[q] for q in mp}, T2={q: T2[q] for q in mp},
                        dur=x.get('duration_s'), meas_phys=mp))
    return out
if __name__ == '__main__':
    for run, arm in [(3, 'J1_main12'), (4, 'J4_notwirl12')]:
        g = geometry(run, arm)
        assert all(x['cz'] == x['cz_json'] for x in g), 'qpy sorrend/CZ nem egyezik'
        for x in g:
            if x['kind'] == 'qaoa' and x['name'].endswith('seed1013'):
                tq = np.mean(list(x['tcz'].values())); T1m = np.mean(list(x['T1'].values()))
                print(run, x['name'], 'cz', x['cz'], 'intra', x['n_intra'], 'inter', x['n_inter'], 'tcz/qubit us %.2f' % (tq*1e6), 'dur us %.2f' % (x['dur']*1e6),
                      'frac %.2f' % (tq/x['dur']), 'T1 mean us %.0f' % (T1m*1e6), 'tcz/T1 %.4f' % np.mean([x['tcz'][q]/x['T1'][q] for q in x['tcz']]))
