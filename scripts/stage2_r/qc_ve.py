import h5py, numpy as np
from matplotlib.path import Path as MP
g=h5py.File(r'a local work folder','r')
G=g['Geometry/Infiltration']; info=G['Polygon Info'][()]; parts=G['Polygon Parts'][()]; P=G['Polygon Points'][()]
A=g['Geometry/2D Flow Areas/VE_VermilionRi']
nat=A['Infiltration/Initial Deficit'][()]
n=len(nat); cc=A['Cells Center Coordinate'][()][:n]
regs=[]
for k,(s,c,ps,pc) in enumerate(info):
    pts=P[s:s+c]; prt=[pts[a:a+b] for a,b in parts[ps:ps+pc]]
    regs.append(prt)
    for i,q in enumerate(prt): print(k,i,len(q),q[0],q[-1],(q[0]==q[-1]).all())
def inside_stored(prt,pts):
    m=np.zeros(len(pts),bool)
    for q in prt: m^=MP(q).contains_points(pts)
    return m
ins=np.zeros(n,bool)
for prt in regs: ins|=inside_stored(prt,cc)
is1000=nat==1000
out=np.flatnonzero(is1000&~ins); print('native1000 outside stored', len(out), 'inside stored not 1000', int((ins&~is1000).sum()))
# first-vertex polygon
for k,prt in enumerate(regs):
    fv=np.array([q[0] for q in prt]+[prt[-1][-2]])
    if len(fv)>=3:
        m=MP(fv).contains_points(cc[out]); print('region',k,'firstvertex poly', fv.tolist(), 'contains', int(m.sum()),'of',len(out))
# converted single ring: concat all parts, drop final point
for k,prt in enumerate(regs):
    ring=np.concatenate(prt)[:-1]
    m=MP(np.vstack([ring,ring[:1]])).contains_points(cc)
    print('region',k,'converted ring even-odd inside', int(m.sum()))
conv=np.zeros(n,bool)
for prt in regs:
    ring=np.concatenate(prt)[:-1]; conv|=MP(np.vstack([ring,ring[:1]])).contains_points(cc)
print('converted: native1000 & !conv', int((is1000&~conv).sum()), ' conv & !1000', int((conv&~is1000).sum()))
