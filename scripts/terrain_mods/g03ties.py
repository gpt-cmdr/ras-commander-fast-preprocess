"""BaldEagle g03: test region containment rules on every External Face against native (Rust current matches native except 13975/46143)."""
import h5py, numpy as np
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT  # FAST_PREPROCESS_ORACLE_ROOT
f=h5py.File(ORACLE_ROOT/'be-g03'/'src'/'BaldEagleDamBrk.g03.oracle.hdf','r')
g=f["Geometry/Land Cover (Manning's n)"]
ring=g['Polygon Points'][()].astype(np.float64)
a=f['Geometry/2D Flow Areas/BaldEagleCr']
fpi=a['Faces FacePoint Indexes'][()]; fpc=a['FacePoints Coordinate'][()]
ext=g['External Faces'][()]['Face Index']
A=fpc[fpi[ext,0]]; B=fpc[fpi[ext,1]]; M=(A+B)*0.5
R=ring if (ring[0]!=ring[-1]).any() else ring[:-1]
n=len(R)
def ray_px(x,y):  # current rust (+x ray, a.y > y)
    ins=False; j=n-1
    for i in range(n):
        a_,b_=R[i],R[j]
        if (a_[1]>y)!=(b_[1]>y):
            xi=a_[0]+(y-a_[1])*(b_[0]-a_[0])/(b_[1]-a_[1])
            if x<xi: ins=not ins
        j=i
    return ins
def ray_variant(x,y,ge=False,neg=False,form=0,axis=0):
    ins=False; j=n-1
    P=(x,y) if axis==0 else (y,x)
    for i in range(n):
        a_=R[i] if axis==0 else R[i][::-1]; b_=R[j] if axis==0 else R[j][::-1]
        ya,yb=a_[1],b_[1]
        c=((ya>=P[1])!=(yb>=P[1])) if ge else ((ya>P[1])!=(yb>P[1]))
        if c:
            if form==0: xi=a_[0]+(P[1]-ya)*(b_[0]-a_[0])/(yb-ya); hit=(P[0]>xi) if neg else (P[0]<xi)
            elif form==1: xi=(b_[0]-a_[0])*(P[1]-ya)/(yb-ya)+a_[0]; hit=(P[0]>xi) if neg else (P[0]<xi)
            else:
                cr=(b_[0]-a_[0])*(P[1]-ya)-(P[0]-a_[0])*(yb-ya)
                hit = (cr<0)==(yb>ya) if neg else (cr>0)==(yb>ya)
            if hit: ins=not ins
        j=i
    return ins
cur=np.array([ray_px(x,y) for x,y in M])
native=cur.copy()
for fc in (13975,46143):
    k=np.where(ext==fc)[0][0]; native[k]=not native[k]
print('external faces',len(ext),'current disagreements', (cur!=native).sum())
import itertools
for ge,neg,form,axis in itertools.product([False,True],[False,True],[0,1,2],[0,1]):
    v=np.array([ray_variant(x,y,ge,neg,form,axis) for x,y in M])
    bad=np.where(v!=native)[0]
    print(f'ge={ge!s:5} neg={neg!s:5} form={form} axis={axis}: disagree {len(bad)} {ext[bad][:6].tolist()}')
cells=a['Faces Cell Indexes'][()][ext]
ic=set(g['Internal Cells'][()]['Cell Index'].tolist())
c0=np.array([c in ic for c in cells[:,0]]); c1=np.array([c in ic for c in cells[:,1]])
for lab,v in [('cell0',c0),('cell1',c1),('any',c0|c1),('both',c0&c1)]:
    print(lab, 'disagree', (v!=native).sum())
