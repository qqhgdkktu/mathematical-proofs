from psd import inputs
from endpoint import *
import time,functools,sys
def shrink(x,d):
    g=functools.reduce(math.gcd,x.ravel(),d)
    return x//g, d//g
def sumfrac(*pairs):
    d=math.lcm(*(v for x,v in pairs))
    return shrink(sum(x*(d//v) for x,v in pairs),d)
def delta(L):
    G,d=encode_R(L)
    return shrink(G.T,d*60)
def apply(h,L,v):
    G,d=delta(L);x,m=v
    assert np.shape(G)==(42,42)
    lookup={tuple(map(int,a)):int(t) for a,t in zip(h,x)}
    lookup.update({tuple(sorted(map(int,tr[a]))):int(t) for a,t in zip(h,x)})
    choices=[[(i,int(k)) for i,k in enumerate(r) if k] for r in G]
    @functools.lru_cache(None)
    def act(a,b):
        if not a:return lookup.get(b,0)
        return sum(m*act(a[:-1],tuple(sorted((*b,y)))) for y,m in choices[a[-1]])
    out=np.asarray([act(tuple(map(int,a)),()) for a in h],object)
    act.cache_clear()
    return shrink(out,m*d**5)
def check(path):
    start=time.time()
    h,xs=inputs(path)
    a,d=target_Q(h)
    Y=[(-a,d),xs[0]]
    for x,b in zip(xs[1:],[(2,3,4),(2,),(3,4)],strict=True):
        Y.append(apply(h,spin(rawB,b),x))
        print('spin',b,'seconds',round(time.time()-start,2))
    t=sumfrac(*Y)
    H=[t]
    for L,v in [(S12@rawB,2),(rawB@S12,2),(S12@rawB@S12,4)]:
        a,d=apply(h,L,t)
        H.append((v*a,d))
    w,d=sumfrac(*H)
    print('residual',sum(w!=0),'denominator bits',d.bit_length(),'seconds',round(time.time()-start,2))
    assert not np.any(w)
    print('PASS all',len(w),'identity coefficients vanish exactly')
if __name__=='__main__':check('certificate.json.gz')
