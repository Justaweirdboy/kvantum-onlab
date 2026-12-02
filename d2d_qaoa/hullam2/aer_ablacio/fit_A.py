"""A. fázis: a modell skálaparaméterei illesztése a 3-4. futás TWIRL NÉLKÜLI adataira (J4_notwirl12 mélységsor + W+várakozás pontok).
Paraméterek: k_cz, k_1q (a kalibrált depolarizáló hibarész szorzói), phi_scale (tiszta defázis), t1_scale, zz_khz, sx_over.
A twirl-eltolódás NINCS illesztve (az az ablációban jóslat). A 5-7. futás kizárva."""
import sys; sys.dont_write_bytecode=True
import numpy as np, time, json, os
from scipy.optimize import minimize
import core as C, harness as H
from core import Params
C.set_low_priority()
ctx=H.Ctx(4)
FIT=['w_only_r0','gamma0_cp_seq_r1','cp_seq_r1','cp_seq_r3']
FITSEED=1013
def meas_avg(base):
    rows=[]
    for sd in [1013,1016,1019,1020,1021]:
        nm=f'{base}_seed{sd}'
        m,n=H.measured_metrics(ctx.run,'J4_notwirl12',nm,ctx.inst(nm)); rows.append(m)
    return H.avg_metrics(rows)
MEAS={b:meas_avg(b) for b in FIT}
for w in ['wdelay12_match_r3','wdelay12_match_r4']:
    MEAS[w]=H.measured_metrics(ctx.run,'J4_notwirl12',w,None)[0]
OBS=('valid','w0','w2','w3')
SH=2048*5
def sig(p,n=SH): return np.sqrt(max(p*(1-p),1e-3)/n)
def unpack(x):
    return Params(chan=('T1','T2','ZZ','CZ','G1','SX','RO'),k_cz=float(np.exp(x[0])),k_1q=float(np.exp(x[1])),phi_scale=float(np.exp(x[2])),
                  t1_scale=float(np.exp(x[3])),zz_khz=float(abs(x[4])),sx_over=float(abs(x[5])))
LOGF=os.path.join(C.HERE,'fit_A_log.jsonl')
NEV=[0]
def objective(x):
    P=unpack(x); chi=0.0; det={}
    t0=time.time()
    for b in FIT+['wdelay12_match_r3','wdelay12_match_r4']:
        nm=f'{b}_seed{FITSEED}' if b in FIT else b
        pv,perm,info=H.sim(ctx,nm,P); m=H.final(ctx,pv,perm,P,ctx.inst(nm))
        n=SH if b in FIT else 2048
        floor=0.004
        for o in OBS:
            s=np.hypot(sig(MEAS[b][o],n),floor)
            chi+=((m[o]-MEAS[b][o])/s)**2
        det[b]={o:round(m[o],4) for o in OBS}
    NEV[0]+=1
    rec=dict(n=NEV[0],x=[float(v) for v in x],P=dict(k_cz=P.k_cz,k_1q=P.k_1q,phi=P.phi_scale,t1s=P.t1_scale,zz=P.zz_khz,sx=P.sx_over),chi2=chi,t=time.time()-t0)
    with open(LOGF,'a') as f: f.write(json.dumps(rec)+'\n')
    print(NEV[0],round(chi,1),rec['P'],'[%.0fs]'%(time.time()-t0),flush=True)
    return chi
if __name__=='__main__':
    x0=np.array([np.log(0.85),0.0,0.0,0.0,8.0,0.003])
    step=np.array([0.2,0.3,0.4,0.2,10.0,0.004])
    simplex=np.vstack([x0]+[x0+np.eye(6)[i]*step[i] for i in range(6)])
    r=minimize(objective,x0,method='Nelder-Mead',options=dict(initial_simplex=simplex,maxfev=50,xatol=0.02,fatol=0.5))
    print('BEST',r.x.tolist(),r.fun)
    json.dump(dict(x=r.x.tolist(),chi2=float(r.fun),P=unpack(r.x).__dict__,nfev=int(r.nfev)),open(os.path.join(C.HERE,'fit_A_best.json'),'w'),indent=1,default=str)
