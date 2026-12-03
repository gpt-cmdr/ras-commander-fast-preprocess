"""Spec with small modifications strictly inside chosen Bald Eagle g09 cells (largest inscribed discs)."""
import h5py, numpy as np, json, sys
f=h5py.File('base/be09/BaldEagleDamBrk.g09.hdf','r')
areas=[k for k in f['Geometry/2D Flow Areas'] if isinstance(f['Geometry/2D Flow Areas/'+k],h5py.Group) and 'Cells Center Coordinate' in f['Geometry/2D Flow Areas/'+k]]
g=f['Geometry/2D Flow Areas/'+areas[0]]
cc=g['Cells Center Coordinate'][()]; fpi=g['Faces FacePoint Indexes'][()]; fpc=g['FacePoints Coordinate'][()]
cfo_i=g['Cells Face and Orientation Info'][()]; cfo_v=g['Cells Face and Orientation Values'][()]
def seg_d(p,a,b):
    d=b-a; t=np.clip(((p-a)@d)/(d@d),0,1); return np.linalg.norm(a+t*d-p)
def radius(c):
    s,n=cfo_i[c]; return min(seg_d(cc[c],fpc[fpi[fa,0]],fpc[fpi[fa,1]]) for fa in cfo_v[s:s+n,0])
want=[int(x) for x in sys.argv[1:]] if len(sys.argv)>1 else []
cand=np.argsort(-np.array([0]*0)) if False else None
# pick large cells spread out
rng=np.random.default_rng(7); picks=[]
idx=rng.choice(len(cfo_i)-0, 4000, replace=False)
rad=[(radius(c),c) for c in idx if cfo_i[c,1]>=3]
rad.sort(reverse=True)
for r,c in rad:
    if all(np.linalg.norm(cc[c]-cc[p])>2000 for _,p in picks): picks.append((r,c))
    if len(picks)==5: break
for c in want: picks.append((radius(c),c))
print([(int(c),round(r,1),cc[c].tolist()) for r,c in picks])
json.dump([(int(c),float(r),cc[c].tolist()) for r,c in picks],open('base/be09_cells.json','w'))
