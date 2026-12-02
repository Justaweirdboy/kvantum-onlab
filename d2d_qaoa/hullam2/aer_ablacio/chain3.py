import subprocess, sys, time, os
HERE=os.path.dirname(os.path.abspath(__file__)); PY=sys.executable
def running():
    out=subprocess.run(['powershell','-NoProfile','-c',"Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -match 'chain2.py' -and $_.Name -match 'python' } | Measure-Object | Select -Expand Count"],capture_output=True,text=True).stdout.strip()
    return out not in ('0','')
while running(): time.sleep(15)
for model,script,args in [('M1','fit_C.py',[]),('M1','anchor.py',[])]:
    t0=time.time(); env=dict(os.environ,MODEL=model,AER_THREADS='4')
    with open(os.path.join(HERE,f'{model}_{script.replace(".py",".out")}'),'w') as f:
        r=subprocess.run([PY,'-u',script]+args,cwd=HERE,stdout=f,stderr=subprocess.STDOUT,env=env)
    with open(os.path.join(HERE,'chain2.log'),'a') as f: f.write(f'{time.strftime("%H:%M:%S")} {model} {script} {args} exit {r.returncode} [{time.time()-t0:.0f}s]\n')
