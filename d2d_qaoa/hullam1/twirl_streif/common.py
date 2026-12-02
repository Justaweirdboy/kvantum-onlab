"""Kozos betoltok: nyers counts -> regiszterenkenti suly-hisztogram. A bitsorrend/regiszterkiosztas a
results_hw2/hw/run_ibm_hw2.py register_weights/metrics_from_counts fuggvenyeibol kimasolva (Qiskit little-endian:
a jobb szelso karakter a 0. qubit; a k. regiszter a k*3..k*3+2 qubit)."""
import json, glob, os
import numpy as np
ROOT = r"C:\Users\Laszlo\kvantum-onlab\d2d_qaoa"
RUNS = {
 1: ("results_v3/hw/runs/submit_20261118_162738", "2026-11-18 16:27"),
 2: ("results_v3/hw/runs/submit_20261119_004507", "2026-11-19 00:45"),
 3: ("results_hw2/hw/runs/submit_20261119_161757", "2026-11-19 16:17"),
 4: ("results_hw3/hw/runs/submit_20261119_163012", "2026-11-19 16:30"),
 5: ("results_hw4/hw/runs/submit_20261120_140428", "2026-11-20 14:04"),
 6: ("results_hw5/hw/runs/submit_20261124_150528", "2026-11-24 15:05"),
 7: ("results_hw6/hw/runs/submit_20261125_180758", "2026-11-25 18:07"),
}
S = 3  # qubit / regiszter

def load_run(n):
    d = os.path.join(ROOT, RUNS[n][0].replace("/", os.sep))
    out = []
    for f in sorted(glob.glob(os.path.join(d, "result_*.json"))):
        j = json.load(open(f))
        opt = j.get("options") or {"twirling": j["job_options"]["twirling"]["enable_gates"],
                                   "dd": j["job_options"]["dynamical_decoupling"]["enable"],
                                   "dd_sequence": j["job_options"]["dynamical_decoupling"]["sequence_type"]}
        arm = j.get("arm") or ("J_dd" if opt["dd"] else "J_nodd")
        out.append(dict(run=n, arm=arm, opt=opt, circuits=j["circuits"], file=os.path.basename(f)))
    return out

def reg_hist(counts, nreg=4):
    """(nreg,4) suly-hisztogram (db), regiszterenkent."""
    w = np.zeros((nreg, S + 1)); tot = 0
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]; tot += n
        for k in range(nreg):
            w[k, b[k*S:(k+1)*S].count("1")] += n
    return w, tot

def qubit_flip_rates(counts, nq=12):
    """qubitenkenti P(1) a counts-bol"""
    p = np.zeros(nq); tot = 0
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]; tot += n
        for q in range(nq):
            if b[q] == "1": p[q] += n
    return p / tot

def joint_valid(counts, nreg=4):
    nf = tot = 0
    for key, n in counts.items():
        b = key.replace(" ", "")[::-1]; tot += n
        if all(b[k*S:(k+1)*S].count("1") == 1 for k in range(nreg)): nf += n
    return nf, tot
