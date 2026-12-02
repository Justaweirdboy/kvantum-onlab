"""(c) Elrendezes-kereses a rogzitett 12-gyuruben (fizikai gyuru: ring12). A cel: kevesebb SWAP.
Hegymaszas/lehutes a logikai->gyuru-pozicio permutacion; celfuggveny: a CZ-szam atlaga 3 fordito maggal (0,1,2),
vegul a legjobb 10 maggal ertekelve. Minden valtozatra kulon (keverő, kapusorrend)."""
import sys, json, time, random
from multiprocessing import Pool
from cz_lib import *
HERE = os.path.dirname(os.path.abspath(__file__))
MIXERS = {"ring": RING_EDGES, "ut_01_12": [(0, 1), (1, 2)], "ut_01_20": [(0, 1), (2, 0)]}
ORDERS = {"default": zz_order_default, "color": zz_order_color}
_CACHE = {}

def circuit_for(seed, mixer, order):
    return logical(model_of(seed), xr(3), MIXERS[mixer], ORDERS[order])

def obj(qc, lay, seeds=(0, 1, 2)):
    return float(np.mean([transpile(qc, lay, s).count_ops().get("cz", 0) for s in seeds]))

def worker(args):
    mixer, order, rs, init, n_eval, seed_inst = args
    rng = random.Random(rs)
    qc = circuit_for(seed_inst, mixer, order)
    cur = list(init) if init is not None else rng.sample(range(12), 12)
    fc = obj(qc, cur)
    best, fb = list(cur), fc
    T0 = 4.0
    for it in range(n_eval):
        i, j = rng.sample(range(12), 2)
        cand = list(cur); cand[i], cand[j] = cand[j], cand[i]
        fcand = obj(qc, cand)
        T = T0 * (1 - it / n_eval) + 0.05
        if fcand <= fc or rng.random() < math.exp(-(fcand - fc) / T):
            cur, fc = cand, fcand
            if fc < fb:
                best, fb = list(cur), fc
    return dict(mixer=mixer, order=order, rs=rs, layout=best, obj=fb)

def main(n_eval=int(sys.argv[1]) if len(sys.argv) > 1 else 300, n_workers=10, seed_inst=1013):
    res = {}
    t0 = time.time()
    with Pool(n_workers) as pool:
        for mixer in MIXERS:
            for order in ORDERS:
                jobs = [(mixer, order, 100 + k, LAYOUT if k == 0 else None, n_eval, seed_inst) for k in range(n_workers)]
                outs = pool.map(worker, jobs)
                outs.sort(key=lambda d: d["obj"])
                print(mixer, order, [round(o["obj"], 1) for o in outs], "[%.0fs]" % (time.time() - t0), flush=True)
                res[f"{mixer}|{order}"] = outs
                json.dump(res, open(os.path.join(HERE, "layout_search_raw.json"), "w"))

if __name__ == "__main__":
    main()
