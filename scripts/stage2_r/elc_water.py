import h5py, numpy as np, subprocess, sys
L=r'a local work folder'
f=h5py.File(L,'r'); info=f['Classification Polygons/Polygon Info'][()]; pts=f['Classification Polygons/Polygon Points'][()]
names=[a[0].decode() for a in f['Classification Polygons/Attributes'][()]]
g=h5py.File(r'a local work folder','r')['Geometry/2D Flow Areas/EC_0101']
cc=g['Cells Center Coordinate'][()][:52900]; fpc=g['FacePoints Coordinate'][()]; fpi=g['Faces FacePoint Indexes'][()]
fm=(fpc[fpi[:,0]]+fpc[fpi[:,1]])*0.5
nat={'cells':g['Percent Impervious/Cell Center Classifications'][()],'faces':g['Percent Impervious/Face Center Classifications'][()]}
k=int(sys.argv[1]) if len(sys.argv)>1 else 8
s,c=info[k][0],info[k][1]; R=pts[s:s+c]
P=np.vstack([cc,fm])
with open('elc_in.txt','w') as o:
    o.write('filter 1\nparts 1\n%d\n'%len(R)); o.writelines('%r %r\n'%(float(x),float(y)) for x,y in R)
    o.write('points %d\n'%len(P)); o.writelines('%r %r\n'%(float(x),float(y)) for x,y in P)
out=subprocess.run([r'a local work folder','elc_in.txt'],capture_output=True,text=True)
print(out.stderr)
r=np.array([list(map(int,l.split())) for l in out.stdout.split('\n') if l.strip()])
natcls=np.concatenate([nat['cells'],nat['faces']])
# which native class id is this polygon? the most common class among DevTin-inside points
ins=r[:,2]==1
vals,cnt=np.unique(natcls[ins],return_counts=True); wid=vals[np.argmax(cnt)]; print(names[k],'native class id',wid)
natin=natcls==wid
for j,lab in enumerate(['stored','converted','devtin']):
    m=r[:,j]==1
    print(lab,'in',int(m.sum()),'native-in & !m',int((natin&~m).sum()),'m & !native',int((m&~natin).sum()), np.flatnonzero(m!=natin)[:12].tolist())
print('two-cycles', int(r[:,3].sum()), 'devtin != brute', int((r[:,2]!=r[:,4]).sum()))
