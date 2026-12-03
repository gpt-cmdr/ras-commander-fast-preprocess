"""Brute-force models for the inner mod point M2 against measured crossings."""
import sys, json, numpy as np, itertools
sys.path.insert(0,'scripts'); from rawlib import *
from matplotlib.path import Path as MPath
f32=lambda v: np.float32(v).astype(np.float64)
cases=sys.argv[1:]
data=[]
for case in cases:
    a=oracle(case); spec=json.load(open(f'cases/{case}/spec.json'))
    ring=np.array(spec['mods'][0]['polygon_coords'],float); zm=np.float32(spec['mods'][0]['elevation'])
    fpi=a[G+'Faces FacePoint Indexes'][()]; fpc=a[G+'FacePoints Coordinate'][()]
    R=np.vstack([ring,ring[:1]]); poly=MPath(ring)
    for i in json.load(open(f'cases/{case}/diff.json'))['areas']['2D Interior Area']['faces_profile']['first']:
        A=fpc[fpi[i,0]]; B=fpc[fpi[i,1]]; L=float(np.hypot(*(B-A)))
        pa=profile(a,i).astype(np.float64)
        for e,(p,q) in enumerate(zip(R[:-1],R[1:])):
            d1=B-A; d2=q-p; den=d1[0]*d2[1]-d1[1]*d2[0]
            if den==0: continue
            t=((p[0]-A[0])*d2[1]-(p[1]-A[1])*d2[0])/den; u=((p[0]-A[0])*d1[1]-(p[1]-A[1])*d1[0])/den
            if not (0<t<1 and 0<u<1): continue
            c=t*L
            M=[s for s,z in pa if abs(s-c)<4e-5 and np.float32(z)==zm and abs(s-np.float32(c))>0]
            if len(M)==1: data.append((case,ring,e,A,B,L,c,M[0]))
print('crossings',len(data))
def model(ring, origin, signs_fn, f32on):
    o=origin(ring); cen=ring.mean(0)
    W=[]
    for k,v in enumerate(ring):
        s=signs_fn(ring,k,cen)
        rel=v-o
        nv=rel+np.array(s)*1e-5
        if f32on: nv=f32(nv)
        W.append(nv+o)
    return np.array(W)
origins={'zero':lambda r: np.zeros(2),'min':lambda r:r.min(0),'max':lambda r:r.max(0),'cen':lambda r:(r.min(0)+r.max(0))/2,'v0':lambda r:r[0],'mean':lambda r:r.mean(0)}
def box(r,k,c): return np.sign(r[k]-c)
def boxflip(r,k,c): s=np.sign(r[k]-c); return np.array([s[0],-s[1]])
for (on,og),(sn,sf),f in itertools.product(origins.items(),{'box':box,'boxflip':boxflip}.items(),[True,False]):
    ok=0; worst=0
    for case,ring,e,A,B,L,c,m2 in data:
        W=model(ring,og,sf,f); p,q=W[e],W[(e+1)%len(W)]
        d1=B-A; d2=q-p; den=d1[0]*d2[1]-d1[1]*d2[0]
        t=((p[0]-A[0])*d2[1]-(p[1]-A[1])*d2[0])/den
        pred=np.float32(t*L)
        err=abs(float(pred)-m2); worst=max(worst,err/float(np.spacing(np.float32(m2))))
        ok+= pred==np.float32(m2)
    print(f'{on:5s} {sn:8s} f32={f!s:5s} exact {ok}/{len(data)} worst {worst:.1f} ulp')
