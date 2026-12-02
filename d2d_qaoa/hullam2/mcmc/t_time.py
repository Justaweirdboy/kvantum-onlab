import time, numpy as np
from mcmc_core import *
setup()
for p in (4,7):
    inst,c = instance(p, 5000)
    t=time.time(); U=U_mdm(c,p,0.7,0.2); t1=time.time()-t
    Q=Q_of(U); print(p,'U',t1,'sym',abs(U-U.T).max(),'rowsum',Q.sum(1)[:2],'colsum',Q.sum(0)[:2])
    T=2.0
    t=time.time(); g=gap_sym(Q,c,T); print('gap',g,time.time()-t)
    if p==7:
        t=time.time(); Lc=Layden(c,p,0.9); print('layden eigh',time.time()-t); t=time.time(); q=Lc.Q(3.0); print('Q(t)',time.time()-t)
        t=time.time(); Pm=mh_P(Q,c,T); print('hit',hitting_time(Pm, c==c.min()),time.time()-t)
print(c.std(), np.unique(c)[:5])
