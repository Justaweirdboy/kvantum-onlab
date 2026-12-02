"""Ellenorzes: fugg-e a DW tureshatara az ertekek lancbeli sorrendjetol? Alap: (csatorna 0, csatorna 1, elutasitas);
itt: (csatorna 0, elutasitas, csatorna 1). F1 p=4, 6; F3 p=4, 6; F4 p=4, 6, 8; kappa a kivalaszto peldanyok sigma90-a szerint.

    python dw_order_check.py     # -> dw_order_check.json
"""
import os

import numpy as np

import hc_core as H

OUT = os.path.join(H.HERE, "dw_order_check.json")


class DWPerm(H.Form):
    def __init__(self, inst, kappa, perm):
        p, m = inst["p"], inst["m"]
        self.perm = list(perm)                      # lancpozicio v -> opcio perm[v]
        pos = {o: v for v, o in enumerate(self.perm)}
        n = p * m
        P = H._Poly(n)
        xs = []
        for k in range(p):
            ch = [(-1.0, {})] + [(0.0, {k * m + t: 1.0}) for t in range(m)] + [(1.0, {})]
            xs.append([H._lin_sub(ch[v + 1], ch[v], 0.5) for v in range(m + 1)])
            for t in range(m + 1):
                P.c += kappa / 2
                P.add_prod(ch[t], ch[t + 1], -kappa / 2)
            P.c -= kappa
        beta, gamma = inst["beta"], inst["gamma"]
        for k in range(p):
            P.add_lin(xs[k][pos[m]], float(gamma[k]))
            for l in range(k + 1, p):
                for j in range(m):
                    w = float(beta[k, l, j] + beta[l, k, j])
                    if w:
                        P.add_prod(xs[k][pos[j]], xs[l][pos[j]], w)
        super().__init__("dw", inst, P.c, P.h, P.J, strength=kappa, label=f"DWperm kap={kappa:g}")

    def decode_bits(self, bits, Z):
        p, m = self.p, self.m
        Nc = len(bits)
        sp = Z.reshape(Nc, p, m)
        ch = np.concatenate([-np.ones((Nc, p, 1)), sp, np.ones((Nc, p, 1))], 2)
        ok = ((ch[:, :, 1:] != ch[:, :, :-1]).sum(2) == 1).all(1)
        vals = np.array(self.perm)[(sp < 0).sum(2)]
        return np.where(ok, vals @ self.strides, -1)

    def spins_of_assignment(self, a):
        z = np.ones(self.n)
        for k, o in enumerate(a):
            v = self.perm.index(int(o))
            z[k * self.m: k * self.m + v] = -1.0
        return z


def curves(fam, p, role, perm):
    res = {}
    for inst in H.get_instances(fam, p, 2, role):
        A, c = H.exact_costs(inst)
        opt = float(c.min())
        oa = A[int(np.argmin(c))]
        g = float(inst["gamma"].max())
        for name, fac in H.KAP_FACS:
            f = DWPerm(inst, fac * g, perm)
            rng = np.random.default_rng(H.seed_of("dwperm", fam, p, inst["seed"], name, perm))
            r = H.scan(f, c, opt, oa, H.SIG_STD, 200, rng, qbits=[8])
            res.setdefault(name, []).append(r["p_opt"])
    return {k: np.mean(v, 0) for k, v in res.items()}


def main():
    H.set_low_priority()
    out = {}
    # onellenorzes: a perm = (0, 1, 2) valtozat = az alap form_dw
    inst = H.get_instances("F4", 4, 2, "test")[0]
    A, c = H.exact_costs(inst)
    f0, f1 = H.form_dw(inst, 10.0), DWPerm(inst, 10.0, (0, 1, 2))
    Z, idx = f0.chunk_spins(0, f0.n_states())
    assert np.allclose(f0.energy(Z), f1.energy(Z)) and (idx == f1.chunk_spins(0, f1.n_states())[1]).all()
    fp = DWPerm(inst, 10.0, (0, 2, 1))
    Z, idx = fp.chunk_spins(0, fp.n_states())
    v = idx >= 0
    assert np.abs(fp.energy(Z)[v] - c[idx[v]]).max() < 1e-9 and v.sum() == len(c)
    for fam, p in (("F3", 4), ("F4", 4), ("F4", 6), ("F1", 4), ("F1", 6), ("F3", 6), ("F4", 8)):
        row = {}
        for tag, perm in (("alap (cs0, cs1, elut.)", (0, 1, 2)), ("elutasitas kozepen", (0, 2, 1))):
            sel = curves(fam, p, "selection", perm)
            best = max(sel, key=lambda k: (H.crossing(H.SIG_STD, sel[k], 0.9)[0] if H.crossing(H.SIG_STD, sel[k], 0.9)[1] != "<" else 0))
            tst = curves(fam, p, "test", perm)
            row[tag] = dict(kappa=best, s90=H.crossing(H.SIG_STD, tst[best], 0.9), s50=H.crossing(H.SIG_STD, tst[best], 0.5),
                            p_opt_001=float(tst[best][8]))
        out[f"{fam}|p{p}"] = row
        print(fam, p, row, flush=True)
    H.save_json(OUT, out)


if __name__ == "__main__":
    main()
