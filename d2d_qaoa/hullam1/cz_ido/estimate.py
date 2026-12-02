"""3. Hatásbecslés: egyszerű, a projekt adataira illesztett modellek. BECSLÉS, NEM JÓSLAT.

Horgony: a 4. hardveres futás (ALLAPOT.md): KM r=3, 393 CZ, 16 us: érvényes 38,6%, utószűrt P(opt) 13,5%, nyers 5,21%.
Padló: teljesen összekevert 12 bites sztring érvényes aránya 81/4096 = 1,98%.
  érvényes(CZ, T) = padló + (38,6% - padló) * exp(-dL),   dL = a veszteség-logaritmus változása az alaphoz képest.
Három modell dL-re (a tényleges bontás a CZ-szám és az idő közt NEM azonosítható, ezért tartomány):
  M1  csak CZ:       dL = b * dCZ,  b = 0,25 / 0,285 / 0,29 % (error_budget.txt: a CZ-pásztázás hatékony vesztesége)
  M2  idő-arányos:   dL = L0 * dT/T0, L0 = ln((77,4-1,98)/(38,6-1,98)) = 0,72 (a W-ről a teljes áramkörre), T0 = 15,96 us
  M3  erős idő-tag:  dL = k * dT, k = 0,062..0,076 /us (a 4. futás széthúzott áramkörei: 38,6 -> 17,4 -> 7,7% 14, ill. 13 us hozzáadott
                     várakozásra; a hozzáadott várakozás minden qubiten üresjárat, ezért ez felső becslés)
A P(opt | érvényes) = rho * ideális P(opt), rho = 13,5/14,53 = 0,93 az alapnál (4. futás), 1,0 a felső korlát.
A rzz-változat hibája ISMERETLEN: a "CZ-egyenértékű" 2q-kapu-számmal számolunk (feltevés: az rzz hibája = a CZ-é), ez csak a darabszámot követi.
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
FLOOR = 81 / 4096
V0, T0, CZ0 = 0.386, 15.96, 393
L0 = math.log((0.774 - FLOOR) / (V0 - FLOOR))
IDEAL0 = 0.1453
RHO0 = 0.135 / IDEAL0
TARGET = 0.46

def valid(dL):
    return FLOOR + (V0 - FLOOR) * math.exp(-dL)

def estimate(n2q, T, ideal):
    dCZ, dT = n2q - CZ0, T - T0
    out = {}
    for b in (0.0025, 0.00285, 0.0029):
        out[f"M1_b={b*100:.3g}%"] = valid(b * dCZ)
    out["M2_idoarany"] = valid(L0 * dT / T0)
    for k in (0.062, 0.076):
        out[f"M3_k={k}"] = valid(k * dT)
    v = [out[k] for k in out]
    lo, hi = min(v), max(v)
    mid1, mid2, mid3 = out["M1_b=0.285%"], out["M2_idoarany"], out["M3_k=0.062"]
    res = dict(valid_lo=lo, valid_hi=hi, valid_M1=mid1, valid_M2=mid2, valid_M3=mid3, detail=out)
    pp = ideal * RHO0
    res["p_post_est"] = pp
    res["p_opt_raw_est"] = {"M1": mid1 * pp, "M2": mid2 * pp, "M3": mid3 * pp, "lo": lo * pp, "hi": hi * ideal}
    res["valid_needed_for_raw_gt_baseline"] = 0.0625 / pp
    res["reaches_46"] = {"M1": mid1 >= TARGET, "M2": mid2 >= TARGET, "M3": mid3 >= TARGET}
    return res

if __name__ == "__main__":
    print("L0 =", L0, " rho0 =", RHO0, " needed dL for 46%:", math.log((V0 - FLOOR) / (TARGET - FLOOR)))
    print(" -> dCZ(M1 mid) = %.0f, dT(M2) = %.2f us, dT(M3,k=0.062) = %.2f us" % (
        -math.log((V0 - FLOOR) / (TARGET - FLOOR)) / 0.00285, -math.log((V0 - FLOOR) / (TARGET - FLOOR)) * T0 / L0,
        -math.log((V0 - FLOOR) / (TARGET - FLOOR)) / 0.062))
