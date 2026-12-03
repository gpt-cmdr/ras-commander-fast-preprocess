import sys, numpy as np
L=open(sys.argv[1]).read().split()
i=4; parts=[]
for _ in range(int(L[3])):
    n=int(L[i]); i+=1
    parts.append([(float(L[i+2*k]),float(L[i+2*k+1])) for k in range(n)]); i+=2*n
ring=[p for q in parts for p in q][:-1]
import os; TOL=float(os.environ.get("TOL","1e-4"))
E=np.loadtxt(sys.argv[2])
for k in map(int,sys.argv[3:]):
    a=np.array(ring[k]); b=np.array(ring[(k+1)%len(ring)]); d=b-a; Lk=np.hypot(*d); u=d/Lk; nrm=np.array([-u[1],u[0]])
    P=E[:,:2]-a; Q=E[:,2:]-a
    dp=P@nrm; dq=Q@nrm; tp=(P@u)/Lk; tq=(Q@u)/Lk
    sel=(abs(dp)<TOL)&(abs(dq)<TOL)&(np.minimum(tp,tq)>-1e-9)&(np.maximum(tp,tq)<1+1e-9)
    iv=sorted(zip(np.minimum(tp,tq)[sel],np.maximum(tp,tq)[sel],np.maximum(abs(dp),abs(dq))[sel]))
    print('seg',k,'len',Lk,'pieces',len(iv),'max off',max([x[2] for x in iv],default=0))
    cur=0.0; gaps=[]
    for s,e,_ in iv:
        if s>cur+1e-12: gaps.append((cur,s))
        cur=max(cur,e)
    if cur<1-1e-12: gaps.append((cur,1.0))
    for g in gaps: print('  gap t',g, 'ft', (g[1]-g[0])*Lk, 'from', a+d*g[0], 'to', a+d*g[1])
