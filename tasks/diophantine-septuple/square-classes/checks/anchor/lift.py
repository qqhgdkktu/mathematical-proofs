"""Second descent. Write b=(w/n)^2, and split the six rational roots."""
from joint import *
from local import code,unit,valuation,primes,support
from itertools import product
from math import gcd
def data(a,d):
    m,n=a.numerator,a.denominator
    e=[x*sg for x in (n,m-2*n,m+2*n) for sg in (1,-1)]
    c=[sf(di*(m*m-n*n))for di in d]
    assert len(set(e))==6
    return e,c
def places(a):
    m,n=a.numerator,a.denominator
    return sorted(set(support(a))|set(primes(m-2*n))|set(primes(m+2*n)))
def orientations(e,c):
    cuts=sorted(e)
    out=set()
    for x,y in zip(cuts,cuts[1:]+[cuts[-1]+1]):
        z=Q(x+y,2)
        q=[1 if z>h else -1 for h in e]
        if all(q[i*2]*q[i*2+1]*c[i]>0 for i in range(3)):out.add((q[0]*q[2],q[0]*q[4]))
    if min(c)>0:out.add((1,1))
    return sorted(out)
def split(e,c,p):
    U=4 if p==2 else 2
    width=3 if p==2 else 1
    full=set(range(U*2))
    ans=set()
    cls=[code(h,p)for h in c]
    def ball(z,depth,mod):
        assert depth<100
        opt=[]
        for h in e:
            if z==h: gap=0
            else:
                v,u=valuation(z-h,p);gap=depth-v
            if gap>=width:t={U*(v%2)+unit(u,p)}
            elif gap<=0:t=full
            else:t={U*(v%2)+j for j in range(U) if (1+2*j-u)%(2**gap)==0}
            opt.append(t)
        reduced=[]
        for i,k in enumerate(cls):
            r={x for x in opt[2*i] if (x^k) in opt[2*i+1]}
            if not r:return
            reduced.append(r)
        if any(len(r)>1 for r in reduced):
            for j in range(p):ball(z+j*mod,depth+1,mod*p)
        else:
            x,y,t=[next(iter(r))for r in reduced];ans.add((x^y,x^t))
    ball(0,0,1)
    for inv in ([0,2,4,6] if p==2 else [0]):
        ds=[code(1-h*inv,p)for h in e]
        if all(ds[i*2]^ds[i*2+1]==cls[i] for i in range(3)):ans.add((ds[0]^ds[2],ds[0]^ds[4]))
    return ans
def lift(a,d):
    e,c=data(a,d)
    pts=places(a)
    sd=[]
    for p0 in pts:
        x=split(e,c,p0);U=4 if p0==2 else 2
        sd.append((p0,x,{(i//U,j//U)for i,j in x}))
    signs=orientations(e,c)
    out=[]
    for vec in product(*(v for h,x,v in sd)):
        for t1,t2 in signs:
            u=t1*prod(h for (h,_,_),v in zip(sd,vec) if v[0])
            v=t2*prod(h for (h,_,_),v in zip(sd,vec) if v[1])
            if all((code(u,h),code(v,h))in x for h,x,_ in sd):out.append((u,v))
    for p0 in primes(prod(range(1,100))):
        if p0 not in pts:
            X=split(e,c,p0)
            out=[pair for pair in out if tuple(code(x,p0) for x in pair)in X]
    return sorted(out)
def curve(e,c,u,v,ids):
    co=[1,c[0],u,u*c[1],v,v*c[2]]
    a,b,g,j=[Q(e[i])for i in ids]
    t=sf(prod(co[i] for i in ids)*(j-a)*(j-b)*(j-g))
    return model(t*(1/(b-j)-1/(a-j)),t*(1/(g-j)-1/(a-j))).ellminimalmodel()[0]
def test(a,d,u,v):
    e,c=data(a,d)
    for ids in combinations(range(6),4):
        E=curve(e,c,u,v,ids)
        if E.elltors()[0]==4 and E.ellrank()[1]==0:return ''.join(map(str,ids))
    return '-'
