import h5py, numpy as np, subprocess, os
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT  # FAST_PREPROCESS_ORACLE_ROOT
f=h5py.File(ORACLE_ROOT/'be-g03'/'src'/'BaldEagleDamBrk.g03.oracle.hdf','r')
R=f["Geometry/Land Cover (Manning's n)/Polygon Points"][()]
g=f['Geometry/2D Flow Areas/BaldEagleCr']; fpc=g['FacePoints Coordinate'][()]; fpi=g['Faces FacePoint Indexes'][()]
fm=(fpc[fpi[:,0]]+fpc[fpi[:,1]])*0.5; cc=g['Cells Center Coordinate'][()]
B=[13975, 14087, 30098, 41333, 41337, 42718, 46143, 47046, 49768, 50908, 52885, 53034]
def run(P, env=None, idx=None):
    with open('g03v.txt','w') as o:
        o.write('filter 0\nparts 1\n%d\n'%len(R)); o.writelines('%r %r\n'%(float(x),float(y)) for x,y in R)
        o.write('points %d\n'%len(P)); o.writelines('%r %r\n'%(float(x),float(y)) for x,y in P)
    e=dict(os.environ); e.update(env or {})
    out=subprocess.run([r'a local work folder','g03v.txt'],capture_output=True,text=True,env=e)
    r=np.array([list(map(int,l.split())) for l in out.stdout.split('\n') if l.strip()])
    return r
r=run(fm); stored=r[B,0]
native=stored.copy(); native[B.index(13975)]=0; native[B.index(46143)]=1
print('native ', native.tolist())
print('carry  ', r[B,2].tolist())
print('zero   ', run(fm,{'PROBE_START':'zero'})[B,2].tolist())
r2=run(np.vstack([cc,fm])); print('cells1st', r2[len(cc):][B,2].tolist())
r3=run(fm[::-1]); print('reverse', r3[::-1][B,2].tolist())
