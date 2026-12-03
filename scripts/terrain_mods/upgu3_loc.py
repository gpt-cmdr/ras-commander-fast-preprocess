import h5py, numpy as np, json, sys
from scipy.spatial import cKDTree
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT  # FAST_PREPROCESS_ORACLE_ROOT
src=str(ORACLE_ROOT/'ebfe-upgu3'/'src')+'/'
rust=sys.argv[1] if len(sys.argv)>1 else 'evidence/upgu3-s4.hdf'
n=h5py.File(src+'UPGU3.g01.delivered631.hdf','r'); r=h5py.File(rust,'r')
a='Geometry/2D Flow Areas/UPGU3_2DArea/'
paths=[]; r.visit(lambda k: paths.append(k) if k.endswith('Cells Volume Elevation Info') else None); rp=paths[0].rsplit('/',1)[0]+'/'
ni,nv=n[a+'Cells Volume Elevation Info'][()],n[a+'Cells Volume Elevation Values'][()]
ri,rv=r[rp+'Cells Volume Elevation Info'][()],r[rp+'Cells Volume Elevation Values'][()]
bad=np.array([c for c in range(len(ni)) if ni[c,1]!=ri[c,1] or nv[ni[c,0]:ni[c,0]+ni[c,1]].tobytes()!=rv[ri[c,0]:ri[c,0]+ri[c,1]].tobytes()])
cc=n[a+'Cells Center Coordinate'][()][bad]
t=h5py.File(src+'Terrain/Terrain.hdf','r')['Modifications/Channels']
pi=t['Polyline Info'][()]; pts=t['Polyline Points'][()]; pri=t['Profile Info'][()]; at=t['Attributes'][()]
def dense(k):
    s,m=pi[k,0],pi[k,1]; P=pts[s:s+m]; out=[]
    for p,q in zip(P[:-1],P[1:]):
        L=np.hypot(*(q-p)); n_=max(2,int(L/5)+1); out.append(p+(q-p)*np.linspace(0,1,n_)[:,None])
    return np.vstack(out)
D=[];F=[]
for k in range(len(pi)):
    d=dense(k); D.append(d); F+= [k]*len(d)
tr=cKDTree(np.vstack(D)); F=np.array(F)
d,ix=tr.query(cc,k=8)
near=F[ix]
noprof=(pri[:,1]==0)
only_prof=[i for i in range(len(bad)) if not any(noprof[near[i][d[i]<150]]) ]
print('bad',len(bad),'with no profile-less channel within 150 ft:',len(only_prof))
feat=[int(near[i][0]) for i in only_prof]
from collections import Counter
c=Counter(feat); print('nearest features', c.most_common(15))
for k,_ in c.most_common(5): print(k, at[k], 'npts', pi[k,1], 'nprof', pri[k,1])
json.dump({'bad':bad.tolist(),'only_profiled':[int(bad[i]) for i in only_prof]},open('evidence/upgu3-bad.json','w'))
