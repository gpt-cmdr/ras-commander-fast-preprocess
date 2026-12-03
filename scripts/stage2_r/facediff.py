"""List all face-table rows (Faces Area Elevation) and LEC that differ: python facediff.py oracle bundle [bundle2]"""
import sys, json, numpy as np, h5py
sys.path.insert(0, r"a local work folder")
from accept import load_bundle
o=sys.argv[1]; area=None
f=h5py.File(o,'r')
def diffs(b):
    rb=load_bundle(__import__('pathlib').Path(b)); area=sorted({a for a,_ in rb})[0]
    g=f[f'Geometry/2D Flow Areas/{area}']
    ni=g['Faces Area Elevation Info'][()]; nv=g['Faces Area Elevation Values'][()].astype(np.float32)
    ri=rb[(area,'Faces Area Elevation Info')].reshape(-1,2); rv=rb[(area,'Faces Area Elevation Values')].reshape(-1,nv.shape[1]).astype(np.float32)
    bad=[]
    for k in range(len(ni)):
        a=nv[ni[k,0]:ni[k,0]+ni[k,1]]; c=rv[ri[k,0]:ri[k,0]+ri[k,1]]
        if a.shape!=c.shape or (a.view(np.uint32)!=c.view(np.uint32)).any(): bad.append(k)
    lec=g['Faces Low Elevation Centroid'][()].astype(np.float32); rl=rb[(area,'Faces Low Elevation Centroid')].astype(np.float32).ravel()
    bl=np.flatnonzero(lec.view(np.uint32)!=rl.view(np.uint32)).tolist()
    return set(bad), set(bl)
res=[diffs(b) for b in sys.argv[2:]]
for i,(a,l) in enumerate(res): print(sys.argv[2+i], 'FAE', len(a), sorted(a)); print('  LEC', len(l), sorted(l))
if len(res)==2:
    print('FAE only first', sorted(res[0][0]-res[1][0]), 'only second', sorted(res[1][0]-res[0][0]))
