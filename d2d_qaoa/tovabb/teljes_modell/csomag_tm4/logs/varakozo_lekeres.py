"""tm4: varakozas a 6 job vegallapotara (csak status-lekerdezes, QiskitRuntimeService name='uj'), utana run_ibm_tm4.py --fetch jobonkent egyszer.
Semmit nem kuld be. Naplo: stdout (a hivo a logs/varakozo_lekeres.log-ba iranyitja)."""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IDS = {"A": "dc7n99kqtr3c73bcsoo0", "B": "dc7n9dvm9nnc73d7lk90", "C": "dc7n9idpv6mc73bsor7g",
       "D": "dc7n9m9h8vic73c7q1rg", "E": "dc7n9qfm9nnc73d7lkt0", "F": "dc7n9ucqtr3c73bcsq2g"}
FINAL = ("DONE", "ERROR", "CANCELLED")


def main():
    from qiskit_ibm_runtime import QiskitRuntimeService
    svc = QiskitRuntimeService(name="uj")
    while True:
        st = {}
        for j, i in IDS.items():
            try:
                st[j] = str(svc.job(i).status())
            except Exception as e:                      # atmeneti halozati hiba: kovetkezo korben ujra
                st[j] = f"?{type(e).__name__}"
        print(time.strftime("%H:%M:%S"), st, flush=True)
        if all(s in FINAL for s in st.values()):
            break
        time.sleep(90)
    for j, i in IDS.items():
        r = subprocess.run([sys.executable, "run_ibm_tm4.py", "--fetch", i, "--account", "uj"], cwd=HERE, capture_output=True, text=True,
                           encoding="utf-8", errors="replace")
        print(f"--- fetch {j} {i} exit {r.returncode}", flush=True)
        print("\n".join(ln for ln in (r.stdout + r.stderr).splitlines() if "WARNING" not in ln)[-1500:], flush=True)
    print("kesz", time.strftime("%H:%M:%S"), flush=True)


if __name__ == "__main__":
    main()
