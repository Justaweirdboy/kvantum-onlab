import numpy as np
from scipy import stats
SD = {"T25": 0.85, "T44": 0.85, "L6": 0.60}
def se(sd, n): return sd/np.sqrt(n)
def power(eff, s, df=200, a=0.05):
    t = stats.t.ppf(1-a/2, df); nc = abs(eff)/s
    return 1 - stats.nct.cdf(t, df, nc) + stats.nct.cdf(-t, df, nc)
allocs = {"egyenlo 29/29/28": {"T25": 29, "T44": 28, "L6": 29},
          "T25-nehez 44/21/21": {"T25": 44, "T44": 21, "L6": 21},
          "T25+T44 56/30": {"T25": 56, "T44": 30},
          "T25+T44 50/36": {"T25": 50, "T44": 36},
          "csak T25 86": {"T25": 86}}
for J in (4, 5, 6):
  print(f"--- J={J}")
  for name, a in allocs.items():
    n = {k: v*J for k, v in a.items()}
    s = {k: se(SD[k], n[k]) for k in n}
    out = []
    # one-sample Z_T25 vs 0 at -0.20, -0.10, -0.065
    out.append("Z25: " + "/".join(f"{power(e, s['T25']):.2f}" for e in (0.20, 0.10, 0.065)))
    if "T44" in s:
        s2 = np.hypot(s["T25"], s["T44"])
        out.append("Z44-Z25: " + "/".join(f"{power(e, s2):.2f}" for e in (0.20, 0.13, 0.10, 0.065)))
        out.append("Z44: " + "/".join(f"{power(e, s['T44']):.2f}" for e in (0.20, 0.10)))
    if "L6" in s:
        s1 = np.hypot(s["T25"], s["L6"])
        out.append("Z25-ZL: " + "/".join(f"{power(e, s1):.2f}" for e in (0.26, 0.20, 0.13, 0.10, 0.065)))
    print(f"{name:22s} SE25={s['T25']:.3f} | " + " | ".join(out))
