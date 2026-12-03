import json, numpy as np, h5py
N=json.load(open('native_tin_f5.json')); R=json.load(open('rust_tin_f5.json'))
np_=np.array(N['points'])[:, :3]; rp=np.array(R['points'])
print('native pts', len(np_), 'tris', len(N['triangles']), '| rust pts', len(rp), 'tris', len(R['triangles']))
f=h5py.File(r'a local work folder','r')
a=f['Geometry/2D Flow Areas/EC_0101']
fpi=a['Faces FacePoint Indexes'][49594]; fp=a['FacePoints Coordinate'][:]
A,B=fp[fpi[0]],fp[fpi[1]]; print('face 49594', A, B)
mid=(A+B)/2
def near(P,q): d=np.hypot(P[:,0]-q[0],P[:,1]-q[1]); return d
# match points
from scipy.spatial import cKDTree
tn=cKDTree(np_[:,:2]); tr=cKDTree(rp[:,:2])
dn,in_=tn.query(rp[:,:2]); dr,ir=tr.query(np_[:,:2])
print('rust pts not in native (>1e-6):', int((dn>1e-6).sum()), ' native pts not in rust:', int((dr>1e-6).sum()))
dz = rp[:,2]-np_[in_,2]
print('matched xy with z diff >1e-9:', int(((dn<=1e-6)&(abs(dz)>1e-9)).sum()))
for i in np.where(dr>1e-6)[0]: print('  N only', i, np_[i], 'dist to face mid', round(float(np.hypot(*(np_[i,:2]-mid))),2), 'nearest rust', round(float(dr[i]),4))
for i in np.where(dn>1e-6)[0]: print('  R only', i, rp[i], 'dist to face mid', round(float(np.hypot(*(rp[i,:2]-mid))),2), 'nearest native', round(float(dn[i]),4))
for i in np.where((dn<=1e-6)&(abs(dz)>1e-9))[0][:20]: print('  Z diff', i, rp[i], np_[in_[i]], dz[i])
# map native index -> rust index
n2r = {int(i): int(ir[i]) for i in range(len(np_))}
NT = {tuple(sorted(n2r[v] for v in t[:3])) for t in N['triangles']}
RT = {tuple(sorted(t)) for t in R['triangles']}
print('triangles only native', len(NT-RT), 'only rust', len(RT-NT))
for t in sorted(NT-RT): print('  N', t, [rp[v].round(4).tolist() for v in t])
for t in sorted(RT-NT): print('  R', t, [rp[v].round(4).tolist() for v in t])
print('edge types', sorted(set(t[3] for t in N['triangles'])))
