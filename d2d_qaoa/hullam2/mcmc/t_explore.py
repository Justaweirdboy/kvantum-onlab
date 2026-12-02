from mcmc_core import *
import time
setup()
Ts=[0.5,1,2,4,8]
for p in (4,6):
    inst,c=instance(p,5000)
    print('p',p,'sigma',c.std(),'range',c.min(),c.max())
    pi={T:gibbs(c,T) for T in Ts}
    print(' unif',[gap_sym(Q_uniform(p),c,T)[1] for T in Ts])
    Ql=Q_local_unif(p)
    print(' locU',[gap_sym(Ql,c,T)[1] for T in Ts])
    print(' locHB',[gap_general(P_heatbath(c,p,T),pi[T])[1] for T in Ts])
    gs=np.linspace(0.1,np.pi,8); bs=np.linspace(-np.pi/6+0.05,np.pi/6,9)
    best={T:(0,None) for T in Ts}
    t0=time.time()
    for g in gs:
        for b in bs:
            Q=Q_of(U_mdm(c,p,g,b))
            for T in Ts:
                d=gap_sym(Q,c,T)[1]
                if d>best[T][0]: best[T]=(d,(round(g,2),round(b,2)))
    print(' Qa best',best,time.time()-t0)
