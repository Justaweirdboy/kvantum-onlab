"""Compare the ibm_kingston run of the v3 package with the scheduled noisy simulation (H3') on the same instances.

Usage (from any folder):
    python compare_hw_sim.py runs/submit_20261118_162738
Writes hw_vs_sim.txt into the run folder and prints it.
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
V3 = os.path.dirname(HERE)
CONFS = [("cp_seq", 3), ("cp_seq", 4), ("pen", 6), ("w_only", 0), ("gamma0_cp_seq", 1), ("wrong_cp_seq", 3)]


def main(run_dir):
    run_dir = os.path.join(HERE, run_dir) if not os.path.isabs(run_dir) else run_dir
    hw, meta = {}, {}
    for f in sorted(glob.glob(os.path.join(run_dir, "result_*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        tag = "dd1" if d["dd_from_job_options"] else "dd0"
        meta[tag] = dict(job_id=d["job_id"], usage_s=d.get("job_usage_s"), qubits=d["physical_qubits_used"][0],
                         backend=d.get("backend"), created=d.get("job_creation_date"))
        for c in d["circuits"]:
            hw[(tag, c["config"], c["r"], c["seed"])] = c["metrics"]
    sim = {}
    for f in glob.glob(os.path.join(V3, "hw_noisy_part*.json")):
        for r in json.load(open(f, encoding="utf-8"))["rows"]:
            if r["ring_tag"] == "pinned":
                sim[("dd%d" % int(r["dd"]), r["config"], r["r"], r["seed"])] = r
    seeds = sorted({k[3] for k in hw})
    out = []
    p = out.append
    for tag, m in sorted(meta.items()):
        p(f"{tag}: job {m['job_id']} on {m['backend']}, created {m['created']}, billed usage {m['usage_s']} s, qubits {m['qubits']}")
    p(f"instances: {seeds}")
    p("")
    p("values in %, mean over the instances; each cell DD on / DD off")
    p(f"{'config':14s} r | {'HW feasible':13s} | {'SIM feasible':13s} | {'HW P(opt) raw':13s} | {'SIM raw':13s} | {'HW post':13s} | {'SIM post':13s}")
    for c, r in CONFS:
        cells = []
        for key in ("feasible_raw", "p_opt_raw", "p_opt_post"):
            for src in (hw, sim):
                v = ["%.2f" % (100 * np.mean([src[(t, c, r, s)][key] for s in seeds])) for t in ("dd1", "dd0")]
                cells.append(f"{v[0]:>6s}/{v[1]:<6s}")
        p(f"{c:14s}{r} | " + " | ".join(cells))

    def wins(a, b, key):
        w = sum(hw[(t,) + a + (s,)][key] > hw[(t,) + b + (s,)][key] for t in ("dd1", "dd0") for s in seeds)
        return f"{w}/{2 * len(seeds)}"

    p("")
    p("hardware, paired wins over instances x 2 jobs (not independent: same instances in both jobs)")
    for a in [("cp_seq", 3), ("cp_seq", 4), ("pen", 6)]:
        for b in [("pen", 6), ("w_only", 0), ("gamma0_cp_seq", 1), ("wrong_cp_seq", 3)]:
            if a != b:
                p(f"  {a[0]} r={a[1]} > {b[0]} r={b[1]}: raw {wins(a, b, 'p_opt_raw')}, post-selected {wins(a, b, 'p_opt_post')}")
    p(f"  cp_seq r=3 > cp_seq r=4: raw {wins(('cp_seq', 3), ('cp_seq', 4), 'p_opt_raw')}, post-selected {wins(('cp_seq', 3), ('cp_seq', 4), 'p_opt_post')}")
    p("")
    for c, r in CONFS[:3]:
        wf = sum(hw[("dd1", c, r, s)]["feasible_raw"] > hw[("dd0", c, r, s)]["feasible_raw"] for s in seeds)
        wp = sum(hw[("dd1", c, r, s)]["p_opt_post"] > hw[("dd0", c, r, s)]["p_opt_post"] for s in seeds)
        p(f"DD on better than DD off, {c} r={r}: feasible {wf}/{len(seeds)}, post-selected {wp}/{len(seeds)}")
    for key in ("feasible_raw", "p_opt_raw", "p_opt_post"):
        lo = sum(hw[(t, "cp_seq", 3, s)][key] < sim[(t, "cp_seq", 3, s)][key] for t in ("dd1", "dd0") for s in seeds)
        p(f"cp_seq r=3, hardware below simulation on {key}: {lo}/{2 * len(seeds)}")
    p("cp_seq r=3 raw P(opt) per instance (DD on, DD off), %: "
      + str([(round(100 * hw[("dd1", "cp_seq", 3, s)]["p_opt_raw"], 2), round(100 * hw[("dd0", "cp_seq", 3, s)]["p_opt_raw"], 2)) for s in seeds]))
    text = "\n".join(out)
    with open(os.path.join(run_dir, "hw_vs_sim.txt"), "w", encoding="utf-8") as fh:
        fh.write(text + "\n")
    print(text)


if __name__ == "__main__":
    for _st in (sys.stdout, sys.stderr):
        try:
            _st.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
    main(sys.argv[1] if len(sys.argv) > 1 else "runs/submit_20261118_162738")
