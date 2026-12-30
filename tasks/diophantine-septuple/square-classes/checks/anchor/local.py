"""Conservative local squareclass sieve for the order-three anchor problem."""
from itertools import product
from math import prod
from fractions import Fraction as Q
def valuation(t,p):
    assert t
    n=0
    while t%p==0:t//=p;n+=1
    return n,t
def unit(u,p):
    assert u%p
    return ((u%8)-1)//2 if p==2 else int(pow(u,(p-1)//2,p)!=1)
def code(a,p):
    n,u=valuation(a,p)
    return (n%2)*(4 if p==2 else 2)+unit(u,p)
def primes(t):
    t=abs(t);assert t
    j=2
    while j*j<=t:
        if t%j==0:
            yield j
            while t%j==0:t//=j
        j+=1 if j==2 else 2
    if t!=1:yield t
def support(a):
    m,n=a.numerator,a.denominator
    return sorted(set(p for t in (2,m,n,m-n,m+n,m-3*n,m+3*n)for p in primes(t)))
def coeff(a):
    m,n=a.numerator,a.denominator
    I,R,S=n**2,(m-2*n)**2,(m+2*n)**2
    K,H=m*m-I,m*m+I
    assert a>0 and K and I!=R and I!=S
    return [(1,0),(K,4*I**2-K*I),(H,H*I-4*I**2),(K,-K*I),(K,-K*R),(K,-K*S)]
def signs(a):
    forms=coeff(a)
    cuts=sorted(set(Q(-c,h) for h,c in forms))
    cuts.append(cuts[-1]+1)
    out=set()
    for x,y in zip(cuts,cuts[1:]):
        z=(x+y)/2
        f=[h*z+c for h,c in forms]
        if min(f[:3])>0 and prod(f[3:])>0:out.add(tuple(1 if t>0 else -1 for t in f[3:]))
    return out
def local(a,p):
    forms=coeff(a)
    U=4 if p==2 else 2
    width=3 if p==2 else 1
    full=set(range(U*2))
    ans=set()
    lead=[valuation(d,p)[0]for d,c in forms]
    def ball(z,depth,mod):
        assert depth<100
        uncertainty=0
        labels=[]
        for i,(l,c) in enumerate(forms):
            x=l*z+c
            if x:
                v,u=valuation(x,p)
                gap=lead[i]+depth-v
            else:gap=0
            if gap>=width:
                opts={U*(v%2)+unit(u,p)}
            elif gap<=0:opts=full
            else:
                opts={U*(v%2)+j for j in range(U) if (1+2*j-u)%(2**gap)==0}
            if i<3 and 0 not in opts:return
            if len(opts)>1:uncertainty+=1
            if i>=3:labels.append(opts)
        if uncertainty>=2:
            for j in range(p):ball(z+j*mod,depth+1,mod*p)
        else:
            for i,j in product(*labels[:2]):
                if (i^j) in labels[2]:ans.add((i,j,i^j))
    ball(0,0,1)
    # Negative valuation of t must be even. At 2 test both v=-2 and v<=-4.
    k=forms[3][0]
    for inv in ([0,4] if p==2 else [0]):
        ds=tuple(code(k+c*inv,p)for l,c in forms[3:])
        if ds[0]^ds[1]^ds[2]==0:ans.add(ds)
    return ans
def candidates(a,info=False):
    assert a!=2
    data=[]
    for p in support(a):
        subsets=local(a,p)
        U=4 if p==2 else 2
        par=sorted(set(tuple(x//U for x in item) for item in subsets))
        data.append((p,subsets,par))
    if info:print('raw',prod(len(s)for p,t,s in data),[(p,len(t),len(s))for p,t,s in data],flush=True)
    data.sort(key=lambda t:(len(t[1]),t[0]))
    out=[]
    signed=sorted(signs(a))
    for perm in product(*(s for p,t,s in data)):
        c=[1]*3
        for (p,_,_),d in zip(data,perm):
            for i in range(3):
                if d[i]:c[i]*=p
        for signs0 in signed:
            u=tuple(x*y for x,y in zip(c,signs0))
            if all(tuple(code(x,p) for x in u)in t for p,t,s in data):
                out.append(u)
    return sorted(out)
if __name__=='__main__':
    import sys
    for s in sys.argv[1:]:
        a=Q(s)
        print(a,candidates(a,True))
