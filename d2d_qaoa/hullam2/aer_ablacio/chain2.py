import subprocess, sys, time, os
HERE=os.path.dirname(os.path.abspath(__file__)); PY=sys.executable
steps=[('M1','run_wait.py',['1']),('M1','run_hw4.py',[]),('M1','run_oos.py',[]),('M1','run_abl.py',['2']),('M1','run_dd_path.py',['path']),('M1','run_pred.py',[]),('M1','run_dd_path.py',['dd']),
       ('M1','run_zzsweep.py',[]),('M1','run_gauge.py',[])]
for model,script,args in steps:
    t0=time.time(); env=dict(os.environ,MODEL=model,AER_THREADS='4')
    with open(os.path.join(HERE,f'{model}_{script.replace(".py",".out")}'),'w') as f:
        r=subprocess.run([PY,'-u',script]+args,cwd=HERE,stdout=f,stderr=subprocess.STDOUT,env=env)
    with open(os.path.join(HERE,'chain2.log'),'a') as f: f.write(f'{time.strftime("%H:%M:%S")} {model} {script} {args} exit {r.returncode} [{time.time()-t0:.0f}s]\n')
