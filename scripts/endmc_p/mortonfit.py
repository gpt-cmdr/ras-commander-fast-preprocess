import itertools, numpy as np
exec(open('qtfit.py').read().split('class Node')[0])
def inter(ix, iy, xfirst, bits):
    v = 0
    for b in range(bits-1, -1, -1):
        hi, lo = ((ix>>b)&1, (iy>>b)&1) if xfirst else ((iy>>b)&1, (ix>>b)&1)
        v = (v<<2) | (hi<<1) | lo
    return v
res=[]
for N in (1024, 4096, 100, 65536):
  bits = int(np.ceil(np.log2(N)))
  for mode in ('square','sep'):
    for yflip in (False, True):
      for xfirst in (True, False):
        for desc in (False, True):
          for lastwins in (True, False):
            ok=0; picks=[]
            for (P,_,cands,win) in obs:
                x0,y0=P.min(0); x1,y1=P.max(0)
                if mode=='square': sx=sy=max(x1-x0,y1-y0)/N
                else: sx=(x1-x0)/N; sy=(y1-y0)/N
                def key(i):
                    ix=min(N-1,int((P[i,0]-x0)/sx)); iy=int((P[i,1]-y0)/sy)
                    iy=min(N-1,iy)
                    if yflip: iy=N-1-iy
                    return (inter(ix,iy,xfirst,bits), i)
                seq=sorted(cands,key=key,reverse=desc)
                pick=seq[-1] if lastwins else seq[0]; picks.append(pick); ok+=(pick==win)
            res.append((ok,N,mode,yflip,xfirst,desc,lastwins,picks))
res.sort(key=lambda r:-r[0]); print('obs',[o[3] for o in obs])
for r in res[:10]: print(r)
