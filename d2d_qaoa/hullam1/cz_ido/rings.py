"""(c) más gyűrű: ugyanaz az áramkör és elrendezés a 16 használható gyűrűn (a topológia azonos, a kalibráció eltér).
Kalibrációs sikerarány-proxy: a ténylegesen használt kapuk (1 - hiba) szorzata (a projekt H.success_proxy módszere a 12q célra);
ez NEM a tényleges futás előrejelzése, csak a rangsor."""
import sys, json, math
from cz_lib import *
HERE = os.path.dirname(os.path.abspath(__file__))

def proxy12(t, tgt):
    prod, n = 1.0, 0
    for ci in t.data:
        nm = ci.operation.name
        if nm in ("barrier", "delay") or nm not in tgt.operation_names:
            continue
        qs = tuple(t.find_bit(q).index for q in ci.qubits)
        pr = tgt[nm].get(qs)
        if pr is not None and pr.error is not None:
            prod *= 1 - pr.error; n += 1
    return prod

def main(layout=None, mixer_edges=None, label="alap"):
    layout = layout or LAYOUT
    mdl = model_of(1013); x = xr(3)
    qc = logical(mdl, x, mixer_edges or RING_EDGES, measure=True)
    ranked = W3.rank_rings(TGT)
    rows = []
    for e in ranked:
        if e["score"] == -math.inf:
            continue
        tg = W3.ring_target(TGT, e["ring"])
        t, bs, czs = best_of(qc, layout, SEEDS, tg)
        s = summarize(t, tgt=tg)
        rows.append(dict(ring=e["ring"], ring_score=e["score"], cz=s["cz"], total_us=s["total_us"], proxy_cz1q=proxy12(t, tg), current=(e["ring"] == RING)))
    rows.sort(key=lambda d: -d["proxy_cz1q"])
    json.dump(rows, open(os.path.join(HERE, f"rings_{label}.json"), "w"), indent=1, default=float)
    cur = [i for i, r in enumerate(rows) if r["current"]][0]
    print(label, "current ring proxy rank by gate-error product:", cur + 1, "/", len(rows), "proxy cur %.4f best %.4f" % (rows[cur]["proxy_cz1q"], rows[0]["proxy_cz1q"]))
    print("CZ counts across rings:", sorted({r["cz"] for r in rows}), "time range", min(r["total_us"] for r in rows), max(r["total_us"] for r in rows))

if __name__ == "__main__":
    main()
