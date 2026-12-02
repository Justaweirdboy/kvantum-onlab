"""2c: szorzat / Chow-Liu-fa / pontos bontas a 6. es 7. kingstoni futas KM r = 3 countsain (p = 4, regiszterszintu utoszures),
osszevetve az idealis eloszlassal es az idealisbol azonos ervenyes lovesszammal vett nullmintaval.
Kontroll: a 6. futas W-only (r = 0) aramkorei (idealisan szorzatallapot, kappa = 1): a zaj ad-e hozza korrelaciot.

    python ak_hw.py   -> hw_bontas.json"""
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ak_lib as A  # noqa: E402
import numpy as np  # noqa: E402

RUNS = {"6. futás (results_hw5, dc2pj9ts2omc738cdalg)": (os.path.join(A.PROJ, "results_hw5", "hw", "runs", "submit_20261124_150528", "result_J6_newinst12__dc2pj9ts2omc738cdalg.json"),
                                                          os.path.join(A.PROJ, "results_hw5", "hw", "package_meta.json")),
        "7. futás (results_hw6, dc3hbr2nj2vs73dibgh0)": (os.path.join(A.PROJ, "results_hw6", "hw", "runs", "submit_20261125_180758", "result_J7_pen_lam12__dc3hbr2nj2vs73dibgh0.json"),
                                                          os.path.join(A.PROJ, "results_hw6", "hw", "package_meta.json"))}
N_NULL, N_BOOT, SEED = 1000, 2000, 20261129
p, s = 4, 3


def valid_counts(counts):
    cnt = np.zeros(3 ** p)
    for key, nn in counts.items():
        b = key.replace(" ", "")[::-1]
        regs = [b[k * s:(k + 1) * s] for k in range(p)]
        if all(rg.count("1") == 1 for rg in regs):
            idx = 0
            for rg in regs:
                idx = idx * 3 + rg.index("1")
            cnt[idx] += nn
    return cnt


def decomp(P, opt_dig, is_opt):
    m1 = A.marginals(P, p)
    m2 = A.pair_tables(P, p)
    e, _ = A.chow_liu_edges(m1, m2, p)
    q = float(P[is_opt].sum())
    g = m1[np.arange(p)[None, :], opt_dig]
    qp = float(np.prod(g, axis=-1).sum())
    qt = A.popt_tree(m1, m2, e, opt_dig)
    return q, qp, qt


def main():
    rng = np.random.default_rng(SEED)
    v3r = A.load(os.path.join(A.PROJ, "results_v3", "ramp_selection.json"))["entries"]["cp_seq|4,2|3"]
    rows, wonly = [], []
    for run, (rp, mp) in RUNS.items():
        d, meta = A.load(rp), A.load(mp)
        for c in d["circuits"]:
            if c["kind"] != "qaoa" or c["config"] not in ("cp_seq", "w_only"):
                continue
            cm = meta["circuits"][c["name"]]
            im = meta["instances"][cm["inst"]]
            inst = dict(p=int(im["p"]), m=int(im["m"]), beta=np.array(im["beta"], float), gamma=np.array(im["gamma"], float))
            pr = A.Prob(inst)
            is_opt, od = pr.sim.is_opt, pr.opt_dig
            cnt = valid_counts(c["counts"])
            n = int(cnt.sum())
            Phw = cnt / n
            if c["config"] == "w_only":
                Pid = np.full(3 ** p, 1 / 3 ** p)
            else:
                Pid = pr.exact_probs(v3r["dg"], v3r["db"], 3)
            hw = decomp(Phw, od, is_opt)
            idl = decomp(Pid, od, is_opt)
            nul = np.array([decomp(rng.multinomial(n, Pid) / n, od, is_opt) for _ in range(N_NULL)])
            # hardveres loves-bootstrap (aramkoron belul), a pooled bootstraphoz
            hb = np.array([decomp(rng.multinomial(n, Phw) / n, od, is_opt) for _ in range(N_NULL)])
            row = dict(run=run, name=c["name"], config=c["config"], seed=int(c["seed"]), n_valid=n, shots=int(sum(c["counts"].values())),
                       n_opt=int(is_opt.sum()), hw=hw, ideal=idl, null_mean=nul.mean(0).tolist(), null=nul.tolist(), hw_boot=hb.tolist())
            (wonly if c["config"] == "w_only" else rows).append(row)
            print(f"{c['name']:22s} n={n:4d} hw P/Π/fa = {100*hw[0]:.2f}/{100*hw[1]:.2f}/{100*hw[2]:.2f}%  ideal {100*idl[0]:.2f}/{100*idl[1]:.2f}/{100*idl[2]:.2f}%  "
                  f"κ hw {hw[0]/hw[1]:.2f} null {np.mean(nul[:,0]/nul[:,1]):.2f} ideal {idl[0]/idl[1]:.2f}", flush=True)

    def pooled(sel):
        """Atlagos log-mennyisegek az aramkorokon + bootstrap (aramkorok es lovesek egyutt)."""
        R = [rows[i] for i in sel]
        hw = np.array([r["hw"] for r in R])
        idl = np.array([r["ideal"] for r in R])
        nul = np.array([r["null"] for r in R])          # (C, N_NULL, 3)
        hb = np.array([r["hw_boot"] for r in R])         # (C, N_NULL, 3)
        lk = lambda x: np.log(x[..., 0] / x[..., 1])
        lkt = lambda x: np.log(x[..., 2] / x[..., 1])
        est = dict(n=len(R), P_hw=float(hw[:, 0].mean()), P_id=float(idl[:, 0].mean()),
                   Pi_hw=float(hw[:, 1].mean()), Pi_id=float(idl[:, 1].mean()), T_hw=float(hw[:, 2].mean()), T_id=float(idl[:, 2].mean()),
                   gkappa_hw=float(np.exp(lk(hw).mean())), gkappa_id=float(np.exp(lk(idl).mean())),
                   gkappa_null=float(np.exp(lk(nul).mean())), gkappa_tree_hw=float(np.exp(lkt(hw).mean())),
                   gkappa_tree_id=float(np.exp(lkt(idl).mean())), gkappa_tree_null=float(np.exp(lkt(nul).mean())),
                   rho=float(lk(hw).mean() / lk(nul).mean()), rho_vs_ideal=float(lk(hw).mean() / lk(idl).mean()),
                   loss_total=float(np.log(idl[:, 0] / hw[:, 0]).mean()), loss_marg=float(np.log(idl[:, 1] / hw[:, 1]).mean()),
                   loss_corr=float((lk(idl) - lk(hw)).mean()))
        C = len(R)
        bs = []
        for _ in range(N_BOOT):
            ci = rng.integers(C, size=C)
            j1 = rng.integers(N_NULL, size=C)
            j2 = rng.integers(N_NULL, size=C)
            h = hb[ci, j1]
            nn = nul[ci, j2]
            bs.append((lk(h).mean() / lk(nn).mean(), np.exp(lk(h).mean()), np.exp(lk(nn).mean()),
                       np.log(idl[ci, 0] / h[:, 0]).mean(), (lk(idl[ci]) - lk(h)).mean()))
        bs = np.array(bs)
        q = lambda k: [float(np.percentile(bs[:, k], 2.5)), float(np.percentile(bs[:, k], 97.5))]
        est.update(rho_ci=q(0), gkappa_hw_ci=q(1), gkappa_null_ci=q(2), loss_total_ci=q(3), loss_corr_ci=q(4))
        return est

    allsel = list(range(len(rows)))
    res = dict(all=pooled(allsel))
    for run in RUNS:
        res[run] = pooled([i for i, r in enumerate(rows) if r["run"] == run])
    rho = res["all"]["rho_ci"]
    verdict = "törli" if rho[1] < 0.25 else ("megőrzi" if rho[0] > 0.75 else "részben")
    res["verdict"] = verdict
    for r in rows + wonly:
        r.pop("null")
        r.pop("hw_boot")
    out = dict(meta=dict(ramp=(v3r["dg"], v3r["db"]), n_null=N_NULL, n_boot=N_BOOT, seed=SEED), rows=rows, w_only=wonly, pooled=res)
    A.save(os.path.join(HERE, "hw_bontas.json"), out)
    a = res["all"]
    print(f"\nÖSSZES ({a['n']}): P hw {100*a['P_hw']:.2f}% ideal {100*a['P_id']:.2f}% | Π hw {100*a['Pi_hw']:.2f}% ideal {100*a['Pi_id']:.2f}% | "
          f"κ mértani: hw {a['gkappa_hw']:.3f} {a['gkappa_hw_ci']}, null {a['gkappa_null']:.3f}, ideal {a['gkappa_id']:.3f} | "
          f"ρ = {a['rho']:.3f} CI {a['rho_ci']} -> {verdict}", flush=True)
    print(f"veszteség log(P_id/P_hw) = {a['loss_total']:.3f} = marginális {a['loss_marg']:.3f} + korreláció {a['loss_corr']:.3f}", flush=True)
    for r in wonly:
        print(f"W-only {r['name']}: κ hw {r['hw'][0]/r['hw'][1]:.3f}, null {r['null_mean'][0]/r['null_mean'][1]:.3f}, n={r['n_valid']}")


if __name__ == "__main__":
    main()
