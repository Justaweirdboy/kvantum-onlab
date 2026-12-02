"""Idealis QAOA pontatlan (zajos) fazisszogekkel: KM (csak koltseg + XY-gyuru, W-kezdes), buntetotagos (OH + X-kevero)
es domain-wall (DW + X-kevero). A zaj a kapus aramkor normalasaban (s = max(|h|, |J|)) minden programozott h- es
J-egyutthatot ér, befagyasztva (minden retegben ugyanaz). A rampak sigma = 0-n, a kivalaszto peldanyokon valasztva.

    python qaoa_hid.py --selftest
    python qaoa_hid.py --select           # DW (F3, F1), KM es pen(lambda=16) (F1) rampavalasztas -> qaoa_select.json
    python qaoa_hid.py --noise            # zajsopres F3 p=4 es F1 p=4 tesztpeldanyokon -> qaoa_noise.json
    python qaoa_hid.py --paper-table      # a cikk kvantalt peldanyain sigma = 0, p = 4..7 -> qaoa_paper.json
"""
import argparse
import math
import os
import time

import numpy as np

import hc_core as H
import d2d_scale as S  # noqa: E402
import d2d_v3 as V3  # noqa: E402

SEL_OUT = os.path.join(H.HERE, "qaoa_select.json")
NOISE_OUT = os.path.join(H.HERE, "qaoa_noise.json")
PAPER_OUT = os.path.join(H.HERE, "qaoa_paper.json")
PENFAIR = os.path.join(H.ROOT, "results_lambda", "lambda_penfair.json")
RS = [3, 6, 12]
SIG_Q = [0.0] + [round(10 ** (-3 + k / 4), 10) for k in range(13)]     # 0, 1e-3 .. 1
N_DRAW = 50
PF_LAM = {"gmax+1": None, "1gmax": 1.0, "0.75gmax": 0.75, "0.5gmax": 0.5, "1.5gmax": 1.5, "2gmax": 2.0, "3gmax": 3.0}


def ramp(dg, db, r):
    return S.ramp_sched(dg, db, r)


class KMSim:
    """KM-QAOA az ervenyes (one-hot) alterben, a projekt soros gyuru-XY keverojevel (d2d_scale.Sim._mix)."""

    def __init__(self, inst):
        self.inst = inst
        self.sim = S.Sim(inst)
        A, c = H.exact_costs(inst)
        assert np.allclose(c, self.sim.c)
        self.c = c
        self.opt = float(c.min())
        self.form = H.form_ko(inst)
        self.s = self.form.scale("gate")
        assert abs(self.s - self.sim.scale) < 1e-12 * self.s
        Zs, idx = self.form.chunk_spins(0, self.form.n_states())
        assert (idx == np.arange(len(c))).all()
        self.M = self.form.monomials(Zs)
        self.E0 = self.form.energy(Zs) / self.s
        self.N = len(c)
        self.is_opt = np.isclose(c, self.opt, rtol=1e-9, atol=1e-15)       # MINDIG a valodi optimum
        self.valid = np.ones(self.N, bool)

    def evolve(self, diag, G, betas):
        G = np.atleast_2d(G)
        B = max(G.shape[0], diag.shape[0] if diag.ndim == 2 else 1)
        psi = np.full((B, self.N), 1 / math.sqrt(self.N), dtype=complex)
        for l in range(len(betas)):
            psi = psi * np.exp(-1j * G[:, l:l + 1] * diag)
            psi = self.sim._mix(psi, float(betas[l]))
        return psi.real ** 2 + psi.imag ** 2


class XSim:
    """Teljes 2^n terben X-keverovel (exp(+i b sum X)), |+>^n kezdes: buntetotagos OH vagy DW."""

    def __init__(self, form, c, opt):
        self.form, self.c, self.opt = form, c, opt
        self.n = form.n
        self.N = 2 ** self.n
        Zs, idx = form.chunk_spins(0, self.N)
        self.M = form.monomials(Zs)
        self.s = form.scale("gate")
        self.E0 = form.energy(Zs) / self.s
        self.valid = idx >= 0
        self.is_opt = self.valid & np.isclose(c[np.where(self.valid, idx, 0)], opt, rtol=1e-9, atol=1e-15)

    def evolve(self, diag, G, betas):
        G = np.atleast_2d(G)
        B = max(G.shape[0], diag.shape[0] if diag.ndim == 2 else 1)
        n = self.n
        psi = np.full((B, self.N), 2.0 ** (-n / 2), dtype=complex)
        for l in range(len(betas)):
            psi = psi * np.exp(-1j * G[:, l:l + 1] * diag)
            cb, sb = math.cos(betas[l]), 1j * math.sin(betas[l])
            for q in range(n):
                t = psi.reshape(B, 2 ** (n - q - 1), 2, 2 ** q)
                a0 = t[:, :, 0, :].copy()
                a1 = t[:, :, 1, :]
                t[:, :, 0, :] = cb * a0 + sb * a1
                t[:, :, 1, :] = sb * a0 + cb * a1
                psi = t.reshape(B, self.N)
        return psi.real ** 2 + psi.imag ** 2


def metrics(sim, pr):
    po = pr[:, sim.is_opt].sum(1)
    pv = pr[:, sim.valid].sum(1)
    return po, pv, po / np.maximum(pv, 1e-300)


def make_sim(method, inst, strength=None):
    if method == "KM":
        return KMSim(inst)
    A, c = H.exact_costs(inst)
    opt = float(c.min())
    f = H.form_oh(inst, strength) if method == "PEN" else H.form_dw(inst, strength)
    return XSim(f, c, opt)


def grid_select(sims, r, step, cap=(4.0, 1.0)):
    """Racspontonkent a kivalaszto peldanyok atlagos nyers P(opt)-ja; visszaad (legjobb, dg, db)."""
    dgs = np.round(np.arange(step[0], cap[0] + 1e-9, step[0]), 6)
    dbs = np.round(np.arange(step[1], cap[1] + 1e-9, step[1]), 6)
    ls = (np.arange(1, r + 1) - 0.5) / r
    G = dgs[:, None] * ls[None, :]
    P = np.zeros((len(dgs), len(dbs)))
    for sim in sims:
        bsz = max(1, 65536 // sim.N)
        for j, db in enumerate(dbs):
            for a in range(0, len(G), bsz):
                pr = sim.evolve(sim.E0, G[a:a + bsz], db * (1 - ls))
                P[a:a + bsz, j] += pr[:, sim.is_opt].sum(1)
    P /= len(sims)
    a, b = np.unravel_index(P.argmax(), P.shape)
    interior = bool(0 < a < len(dgs) - 1 and 0 < b < len(dbs) - 1)
    return float(P[a, b]), float(dgs[a]), float(dbs[b]), interior


def penfair_choice(method, r):
    d = H.load_json(PENFAIR)[f"{'pen' if method == 'PEN' else 'cp_seq'}|r{r}"]["nyers"]
    return d["lam"], d["dg"], d["db"]


# ---------------------------------------------------------------------------------------------------- selftest
def selftest():
    ok = True
    T = H.v3_instances(4, "test")
    inst = [i for i in T if i["seed"] == 1013][0]
    km = KMSim(inst)
    g, b = ramp(1.81, 0.3, 1)
    po = metrics(km, km.evolve(km.E0, g[None, :], b))[0][0]
    c1 = abs(po - 0.09895280952843918) < 1e-9
    print(f"[{'OK ' if c1 else 'HIBA'}] KM r=1 seed 1013: {po:.9f} (fixed_ramp: 0.098952810)")
    # XSim(OH) = d2d_v3.Pen3
    st = H.V.exact_stats(inst)
    lam = inst["gamma"].max() + 1
    pen3 = V3.Pen3(inst, st, lam)
    xs = make_sim("PEN", inst, lam)
    g, b = ramp(2.2, 1.0, 3)
    p_mine = xs.evolve(xs.E0, g[None, :], b)[0]
    p_ref = pen3.probs(np.concatenate([g, b]))
    c2 = np.abs(p_mine - p_ref).max() < 1e-10
    print(f"[{'OK ' if c2 else 'HIBA'}] XSim(OH) = Pen3: max|dP| = {np.abs(p_mine - p_ref).max():.1e}")
    # a lambda_penfair teszt-atlagai visszajonnek (r = 3, nyers szabaly)
    for method in ("KM", "PEN"):
        lam_name, dg, db = penfair_choice(method, 3)
        vals = []
        for i in T:
            sim = make_sim(method, i, None if method == "KM" else H.lam_of(i, PF_LAM[lam_name]))
            g, b = ramp(dg, db, 3)
            vals.append(metrics(sim, sim.evolve(sim.E0, g[None, :], b))[0][0])
        ref = H.load_json(PENFAIR)[f"{'pen' if method == 'PEN' else 'cp_seq'}|r3"]["nyers"]["test_p_opt"]
        c3 = abs(np.mean(vals) - ref) < 1e-9
        ok &= c3
        print(f"[{'OK ' if c3 else 'HIBA'}] {method} r=3 penfair teszt-atlag: {np.mean(vals):.9f} vs {ref:.9f}")
    # zaj nulla szoras mellett = zajmentes
    Z = np.random.default_rng(1).standard_normal((xs.M.shape[1], 4))
    dn = xs.E0[None, :] + 0.0 * (xs.M @ Z).T
    c4 = np.allclose(xs.evolve(dn, g[None, :].repeat(4, 0), b), xs.evolve(xs.E0, g[None, :], b))
    print(f"[{'OK ' if c4 else 'HIBA'}] sigma=0 zajos ag = zajmentes")
    ok &= c1 and c2 and c4
    print("OSSZESEN:", "OK" if ok else "HIBA")


# ---------------------------------------------------------------------------------------------------- selection
def run_select():
    out = H.load_json(SEL_OUT, {})
    t0 = time.time()
    jobs = []
    for fam in ("F3", "F1"):
        for r in RS:
            for name, fac in H.KAP_FACS:
                jobs.append((fam, "DW", r, name, fac))
            if fam == "F1":
                jobs.append((fam, "KM", r, "-", None))
                jobs.append((fam, "PEN", r, "cikk16", None))
    for fam, method, r, name, fac in jobs:
        key = f"{fam}|{method}|r{r}|{name}"
        if key in out:
            continue
        insts = H.get_instances(fam, 4, 2, "selection")
        if method == "DW":
            sims = [make_sim("DW", i, fac * float(i["gamma"].max())) for i in insts]
            step = (0.1, 0.05)
        elif method == "PEN":
            sims = [make_sim("PEN", i, H.PAPER_LAMBDA) for i in insts]
            step = (0.1, 0.05)
        else:
            sims = [make_sim("KM", i) for i in insts]
            step = (0.05, 0.025)
        sel, dg, db, interior = grid_select(sims, r, step)
        out[key] = dict(fam=fam, method=method, r=r, name=name, fac=fac, sel=sel, dg=dg, db=db, interior=interior)
        H.save_json(SEL_OUT, out)
        print(f"{key}: sel P(opt) {100 * sel:.2f}%  dg={dg} db={db} belso={interior}  [{time.time() - t0:.0f} s]", flush=True)


def choice(fam, method, r):
    """(strength-fuggveny, dg, db, leiras) a sigma = 0-n rogzitett valasztas szerint."""
    if fam == "F3" and method in ("KM", "PEN"):
        lam_name, dg, db = penfair_choice(method, r)
        if method == "KM":
            return (lambda i: None), dg, db, "lambda_penfair, nyers"
        return (lambda i, f=PF_LAM[lam_name]: H.lam_of(i, f)), dg, db, f"lambda_penfair, nyers, lam={lam_name}"
    sel = H.load_json(SEL_OUT)
    if method == "DW":
        cands = [v for k, v in sel.items() if k.startswith(f"{fam}|DW|r{r}|")]
        best = max(cands, key=lambda v: v["sel"])
        return (lambda i, f=best["fac"]: f * float(i["gamma"].max())), best["dg"], best["db"], f"kap={best['name']}"
    v = sel[f"{fam}|{method}|r{r}|{'cikk16' if method == 'PEN' else '-'}"]
    if method == "PEN":
        return (lambda i: H.PAPER_LAMBDA), v["dg"], v["db"], "lam=16 (cikk)"
    return (lambda i: None), v["dg"], v["db"], "F1 kivalaszto"


# ---------------------------------------------------------------------------------------------------- noise sweep
def run_noise():
    out = H.load_json(NOISE_OUT, {})
    t0 = time.time()
    sig = np.array(SIG_Q)
    for fam in ("F3", "F1"):
        T = H.get_instances(fam, 4, 2, "test")
        for method in ("KM", "PEN", "DW"):
            for r in RS:
                key = f"{fam}|{method}|r{r}"
                if key in out:
                    continue
                strength, dg, db, desc = choice(fam, method, r)
                g, b = ramp(dg, db, r)
                rows = []
                for i in T:
                    sim = make_sim(method, i, strength(i))
                    rng = np.random.default_rng(H.seed_of("qaoa", fam, method, i["seed"]))
                    Zn = rng.standard_normal((sim.M.shape[1], N_DRAW))
                    Nz = (sim.M @ Zn).T                                  # (D, N)
                    po_s, pv_s, pp_s = [], [], []
                    for sg in sig:
                        diag = sim.E0[None, :] + sg * Nz if sg > 0 else sim.E0
                        G = np.repeat(g[None, :], N_DRAW if sg > 0 else 1, 0)
                        po, pv, pp = metrics(sim, sim.evolve(diag, G, b))
                        po_s.append(float(po.mean()))
                        pv_s.append(float(pv.mean()))
                        pp_s.append(float(pp.mean()))
                    rows.append(dict(seed=int(i["seed"]), p_opt=po_s, p_valid=pv_s, p_post=pp_s))
                out[key] = dict(fam=fam, method=method, r=r, dg=dg, db=db, desc=desc, sigmas=list(sig), n_draw=N_DRAW,
                                rows=rows, mean_p_opt=list(np.mean([x["p_opt"] for x in rows], 0)),
                                mean_p_valid=list(np.mean([x["p_valid"] for x in rows], 0)),
                                mean_p_post=list(np.mean([x["p_post"] for x in rows], 0)))
                H.save_json(NOISE_OUT, out)
                mp_ = out[key]["mean_p_opt"]
                print(f"{key} ({desc}): P(opt) sigma=0 {100 * mp_[0]:.2f}%  0.01 {100 * mp_[5]:.2f}%  0.1 {100 * mp_[9]:.2f}%  "
                      f"1 {100 * mp_[-1]:.2f}%  [{time.time() - t0:.0f} s]", flush=True)


# ---------------------------------------------------------------------------------------------------- paper table
def run_paper_table(pmax_pen=6):
    out = H.load_json(PAPER_OUT, {})
    t0 = time.time()
    for p in (4, 5, 6, 7):
        T = H.get_instances("F1", p, 2, "test")
        for method in ("KM", "DW", "PEN"):
            if method == "PEN" and p > pmax_pen:
                continue
            for r in RS:
                key = f"F1|p{p}|{method}|r{r}"
                if key in out:
                    continue
                strength, dg, db, desc = choice("F1", method, r)
                g, b = ramp(dg, db, r)
                po_l, pv_l = [], []
                for i in T:
                    sim = make_sim(method, i, strength(i))
                    po, pv, _ = metrics(sim, sim.evolve(sim.E0, g[None, :], b))
                    po_l.append(float(po[0]))
                    pv_l.append(float(pv[0]))
                out[key] = dict(p=p, method=method, r=r, desc=desc, p_opt=po_l, p_valid=pv_l,
                                mean_p_opt=float(np.mean(po_l)), mean_p_valid=float(np.mean(pv_l)))
                H.save_json(PAPER_OUT, out)
                print(f"{key}: P(opt) {100 * np.mean(po_l):.2f}% ervenyes {100 * np.mean(pv_l):.1f}% [{time.time() - t0:.0f} s]", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--select", action="store_true")
    ap.add_argument("--noise", action="store_true")
    ap.add_argument("--paper-table", action="store_true")
    a = ap.parse_args()
    H.set_low_priority()
    if a.selftest:
        selftest()
    if a.select:
        run_select()
    if a.noise:
        run_noise()
    if a.paper_table:
        run_paper_table()
