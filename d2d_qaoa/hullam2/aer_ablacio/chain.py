"""Sorban futtatja a hátralévő fázisokat (a run_abl után). Mindegyik újraindítható (gyorsítótár)."""
import subprocess, sys, time, os
os.environ['AER_THREADS']='4'
HERE=os.path.dirname(os.path.abspath(__file__))
PY=sys.executable
def wait_for_abl():
    while True:
        out=subprocess.run(['powershell','-NoProfile','-c',"Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -match 'run_abl.py' -and $_.Name -match 'python' } | Measure-Object | Select -Expand Count"],capture_output=True,text=True).stdout.strip()
        if out in ('0',''): return
        time.sleep(10)
wait_for_abl()
for script,args in [('run_wait.py',['1']),('run_hw4.py',[]),('run_oos.py',[]),('run_zzsweep.py',[]),('run_gauge.py',[]),('run_dd_path.py',['path']),('run_pred.py',[]),('run_dd_path.py',['dd'])]:
    t0=time.time()
    with open(os.path.join(HERE,script.replace('.py','.out')),'w') as f:
        r=subprocess.run([PY,'-u',script]+args,cwd=HERE,stdout=f,stderr=subprocess.STDOUT)
    with open(os.path.join(HERE,'chain.log'),'a') as f: f.write(f'{time.strftime("%H:%M:%S")} {script} exit {r.returncode} [{time.time()-t0:.0f}s]\n')
