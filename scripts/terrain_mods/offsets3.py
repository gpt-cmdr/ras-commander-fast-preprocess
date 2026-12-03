"""Signed M2/T offsets per polygon-edge crossing: + means outside the polygon (station units)."""
import sys, json, numpy as np
sys.path.insert(0,'scripts'); from rawlib import *
from matplotlib.path import Path as MPath
case=sys.argv[1]; a=oracle(case)
spec=json.load(open(f'cases/{case}/spec.json')); ring=np.array(spec['mods'][0]['polygon_coords'],float); poly=MPath(ring); ring=np.vstack([ring,ring[:1]])
fpi=a[G+'Faces FacePoint Indexes'][()]; fpc=a[G+'FacePoints Coordinate'][()]
zm=np.float32(spec['mods'][0]['elevation'])
for i in json.load(open(f'cases/{case}/diff.json'))['areas']['2D Interior Area']['faces_profile']['first']:
    A=fpc[fpi[i,0]]; B=fpc[fpi[i,1]]; L=float(np.hypot(*(B-A)))
    pa=profile(a,i).astype(np.float64)
    for e,(p,q) in enumerate(zip(ring[:-1],ring[1:])):
        d1=B-A; d2=q-p; den=d1[0]*d2[1]-d1[1]*d2[0]
        if den==0: continue
        t=((p[0]-A[0])*d2[1]-(p[1]-A[1])*d2[0])/den; u=((p[0]-A[0])*d1[1]-(p[1]-A[1])*d1[0])/den
        if not (0<t<1 and 0<u<1): continue
        c=t*L
        after_inside = poly.contains_point(A+(B-A)*(t+1e-3/L))
        sgn = -1 if after_inside else 1   # station direction that points outside
        near=[((s-c)*sgn,z) for s,z in pa if abs(s-c)<5e-4]
        M=[d for d,z in near if np.float32(z)==zm and abs(d)>3e-6*(c>1)+3e-7]; T=[d for d,z in near if np.float32(z)!=zm]
        ulp=float(np.spacing(np.float32(c)))
        fdir='H' if abs(d1[1])<1e-9 else ('V' if abs(d1[0])<1e-9 else 'O')
        print(f'edge {e} {fdir} face {i:5d} c={c:8.4f} u={u:.4f} M2={M} T={T} ulp={ulp:.1e}')
