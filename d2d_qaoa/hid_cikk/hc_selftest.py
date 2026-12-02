"""Onellenorzes a statikus elemzeshez (a futasok elott)."""
import time

import numpy as np

import hc_core as H

t0 = time.time()
ok_all = True


def check(name, cond, info=""):
    global ok_all
    ok_all &= bool(cond)
    print(f"[{'OK ' if cond else 'HIBA'}] {name} {info}")


# 1. energiatablak az ervenyes allapotokon = all_costs; ervenyes allapotok szama
cases = [H.paper_instance(4, 2, 5100), H.paper_instance(3, 3, 5101), H.paper_instance(4, 1, 5102, quantised=False),
         H.paper_instance(5, 1, 5103), H.v3_instances(4, "test")[0], H.hard_instances(4, "test")[0]]
for inst in cases:
    A, c = H.exact_costs(inst)
    g = float(inst["gamma"].max())
    forms = [H.form_oh(inst, f * g) for f in (0.3, 1.0, 2.0)] + [H.form_dw(inst, f * g) for f in (0.2, 1.0)] + [H.form_ko(inst)]
    for f in forms:
        N = f.n_states()
        Z, idx = f.chunk_spins(0, N)
        E = f.energy(Z)
        v = idx >= 0
        err = np.abs(E[v] - c[idx[v]]).max()
        nval = int(v.sum())
        uniq = len(np.unique(idx[v])) == nval
        check(f"{inst['family']} p={inst['p']} m={inst['m']} {f.label}: E = koltseg az ervenyeseken", err < 1e-9 * max(1, np.abs(c).max()) and nval == len(c) and uniq,
              f"max|dE|={err:.1e} ervenyes={nval}/{len(c)}")
        # a spins_of_assignment ugyanazt kodolja, mint a dekodolo
        a = A[len(A) // 3]
        z = f.spins_of_assignment(a)
        if f.kind != "ko":
            bits = ((1 - z) / 2).astype(np.int8)[None, :]
            d = f.decode_bits(bits, z[None, :])[0]
            check(f"  kodolas/dekodolas {f.label}", d == int(a @ f.strides))

# 2. lambda_min: folotte 1, alatta < 1
inst = H.v3_instances(4, "selection")[0]
A, c = H.exact_costs(inst)
opt = c.min()
lm = H.min_strength(H.form_oh, inst, c, opt, 0.0, 4 * inst["gamma"].max())
km = H.min_strength(H.form_dw, inst, c, opt, 0.0, 8 * inst["gamma"].max())
g_hi = H.gs_ground(H.form_oh(inst, lm * 1.001), c, opt)["p_opt"]
g_lo = H.gs_ground(H.form_oh(inst, lm * 0.95), c, opt)["p_opt"]
k_hi = H.gs_ground(H.form_dw(inst, km * 1.001), c, opt)["p_opt"]
k_lo = H.gs_ground(H.form_dw(inst, km * 0.95), c, opt)["p_opt"]
check("lambda_min / kappa_min", g_hi == 1 and g_lo < 1 and k_hi == 1 and k_lo < 1,
      f"lam_min/gmax={lm / inst['gamma'].max():.3f} kap_min/gmax={km / inst['gamma'].max():.3f}")

# 3. a metszeses, darabolt scan = nyers ero
inst = H.v3_instances(4, "test")[1]
A, c = H.exact_costs(inst)
opt = c.min()
oa = A[np.argmin(c)]
sig = [0.003, 0.03, 0.3]
for f in (H.form_oh(inst, inst["gamma"].max() + 1), H.form_dw(inst, inst["gamma"].max()), H.form_ko(inst)):
    r = H.scan(f, c, opt, oa, sig, 64, np.random.default_rng(7), chunk=997)
    rng = np.random.default_rng(7)
    s = f.scale("dwave")
    Zn = rng.standard_normal((f.T, 64))
    Zs, idx = f.chunk_spins(0, f.n_states())
    S = f.monomials(Zs)
    E0 = S @ (f.w() / s)
    Nz = S @ Zn
    po = []
    for sg in sig:
        am = (E0[:, None] + sg * Nz).argmin(0)
        ii = idx[am]
        po.append(float(((ii >= 0) & np.isclose(c[np.where(ii >= 0, ii, 0)], opt)).mean()))
    check(f"scan = nyers ero ({f.label})", np.allclose(po, r["p_opt"]), f"{po} vs {r['p_opt']}")
    g0 = H.gs_ground(f, c, opt)["p_opt"]
    check(f"  b=12 kvantalas ~ zajmentes ({f.label})", abs(r["q_p_opt"][-1] - g0) < 1e-12, f"{r['q_p_opt'][-1]} vs {g0}")

# 4. az exp5 pilot (v2, p=5, m=2, magok 1000-1007, trivialis kihagyva): OH(gmax+1) ~85,9%, KO ~99,9% sigma=0,01-nel
acc = {"oh": [], "ko": []}
for sd in range(1000, 1008):
    inst = H.V.make_instance_v2(5, 2, sd)
    A, c = H.exact_costs(inst)
    if c.min() == 0:
        continue
    oa = A[np.argmin(c)]
    for key, f in (("oh", H.form_oh(inst, inst["gamma"].max() + 1)), ("ko", H.form_ko(inst))):
        r = H.scan(f, c, c.min(), oa, [0.01], 200, np.random.default_rng(sd), qbits=[8])
        acc[key].append(r["p_opt"][0])
check("exp5 pilot visszajon", abs(np.mean(acc["oh"]) - 0.859) < 0.05 and np.mean(acc["ko"]) > 0.98,
      f"OH {100 * np.mean(acc['oh']):.1f}% (exp5: 85,9), KO {100 * np.mean(acc['ko']):.1f}% (exp5: 99,9)")

print(f"\nOSSZESEN: {'OK' if ok_all else 'HIBA'}   [{time.time() - t0:.0f} s]")
