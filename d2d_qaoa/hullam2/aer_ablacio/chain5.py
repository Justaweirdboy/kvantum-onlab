import subprocess, sys, time, os
HERE=os.path.dirname(os.path.abspath(__file__)); PY=sys.executable
for script in ['fit_C.py','anchor.py']:
    t0=time.time(); env=dict(os.environ,MODEL='M1',AER_THREADS='4')
    with open(os.path.join(HERE,'M1_'+script.replace('.py','.out')),'w') as f:
        r=subprocess.run([PY,'-u',script],cwd=HERE,stdout=f,stderr=subprocess.STDOUT,env=env)
    with open(os.path.join(HERE,'chain2.log'),'a') as f: f.write(f'{time.strftime("%H:%M:%S")} M1 {script} exit {r.returncode} [{time.time()-t0:.0f}s]\n')
