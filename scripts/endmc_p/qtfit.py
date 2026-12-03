import h5py, json, itertools, numpy as np
C = r"a local work folder"
def cps(path, layer):
    with h5py.File(path, 'r') as f:
        g = f['Modifications/'+layer]
        return g['Control Points/Points'][:], g['Polyline Info'][:], g['Polyline Points'][:], g['Attributes'][:]
obs = []  # (points, query_rect, cands, winner)
def add(path, layer, feat, cands, win, tolmul=1.0):
    P, inf, pts, at = cps(path, layer)
    s, c = inf[feat][0], inf[feat][1]; L = pts[s:s+c]
    tol = float(at[feat]['Elev Pt Tolerance'])
    obs.append((P, (L[:,0].min(), L[:,1].min(), L[:,0].max(), L[:,1].max(), tol), list(cands), win))
add(C+"q_0_after/src/Terrain/Terrain.hdf", "Lev", 0, range(0,5), 1)
add(C+"q_0_after/src/Terrain/Terrain.hdf", "Lev", 1, range(5,10), 9)
add(C+"q_200_after/src/Terrain/Terrain.hdf", "Lev", 0, range(0,5), 4)
add(C+"q_200_after/src/Terrain/Terrain.hdf", "Lev", 1, range(5,10), 9)
add(C+"q_200_before/src/Terrain/Terrain.hdf", "Lev", 0, range(200,205), 204)
add(C+"q_200_before/src/Terrain/Terrain.hdf", "Lev", 1, range(205,210), 209)
add(C+"p_cpend_t/src/Terrain/Terrain.hdf", "Levee Elevation", 8, range(95,100), 95)
add(C+"p_cpend_t/src/Terrain/Terrain.hdf", "Levee Elevation", 9, range(101,106), 101)
add(C+"p_cpend_t/src/Terrain/Terrain.hdf", "Levee Elevation", 1, range(24,29), 28)
add("a local work folder", "Levee Elevation", 11, range(401,406), 404)

class Node:
    __slots__ = ('x0','y0','x1','y1','pts','kids','depth')
    def __init__(s, x0, y0, x1, y1, d): s.x0,s.y0,s.x1,s.y1,s.pts,s.kids,s.depth = x0,y0,x1,y1,[],None,d
def build(P, cap, maxd, le, order):
    x0,y0 = P.min(0); x1,y1 = P.max(0)
    root = Node(x0,y0,x1,y1,0)
    def quad(n, p):
        cx = (n.x0+n.x1)/2; cy = (n.y0+n.y1)/2
        e = (p[0] >= cx) if le else (p[0] > cx); nn = (p[1] >= cy) if le else (p[1] > cy)
        return (int(e), int(nn))
    def split(n):
        cx = (n.x0+n.x1)/2; cy = (n.y0+n.y1)/2
        n.kids = {}
        for e in (0,1):
            for nn in (0,1):
                n.kids[(e,nn)] = Node(cx if e else n.x0, cy if nn else n.y0, n.x1 if e else cx, n.y1 if nn else cy, n.depth+1)
        old = n.pts; n.pts = []
        for i in old: ins(n, i)
    def ins(n, i):
        while n.kids is not None: n = n.kids[quad(n, P[i])]
        n.pts.append(i)
        if len(n.pts) > cap and n.depth < maxd: split(n)
    for i in range(len(P)): ins(root, i)
    return root
def query(n, r, order, out):
    if n.x1 < r[0] or n.x0 > r[2] or n.y1 < r[1] or n.y0 > r[3]: return
    if n.kids is None: out.extend(n.pts); return
    for k in order: query(n.kids[k], r, order, out)
quads = [(0,0),(0,1),(1,0),(1,1)]
res = []
for cap in [1,2,3,4,5,6,8,10,12,16,20,32,64,100]:
    for maxd in [100]:
        for le in (True, False):
            trees = {}
            for order in itertools.permutations(quads):
                ok = 0; picks=[]
                for (P, (a,b,c,d,tol), cands, win) in obs:
                    key = id(P)
                    if key not in trees: trees[key] = build(P, cap, maxd, le, None)
                    for tm in (2.0,):
                        out = []; query(trees[key], (a-tm*tol, b-tm*tol, c+tm*tol, d+tm*tol), order, out)
                    seq = [i for i in out if i in cands]
                    pick = seq[-1] if seq else None; picks.append(pick)
                    ok += (pick == win)
                res.append((ok, cap, le, order, picks))
res.sort(key=lambda r: -r[0])
print('obs winners', [o[3] for o in obs])
for r in res[:15]: print(r)
