"""An elementary 2-descent certificate at A=20. Only the Python standard library is needed."""
from itertools import product,combinations
from math import gcd,prod,isqrt
from local import code,unit,valuation,primes
assert __debug__
a=20
u=(a*a-1)*(a-1)*(a-3)
v=(a*a-1)*(a+1)*(a+3)
roots=[0,u,v]
def possibilities(p):
    U=4 if p==2 else 2
    width=3 if p==2 else 1
    full=set(range(2*U))
    result=set()
    def descend(z,d,mod):
        assert d<50
        opt=[]
        for t in roots:
            if z==t:gap=0
            else:
                r,w=valuation(z-t,p);gap=d-r
            if gap>=width:L={U*(r%2)+unit(w,p)}
            elif gap<=0:L=full
            else:L={U*(r%2)+j for j in range(U) if (1+2*j-w)%(2**gap)==0}
            opt.append(L)
        if sum(len(x)>1 for x in opt)>1:
            for j in range(p):descend(z+j*mod,d+1,mod*p)
        else:
            for i,j in product(*opt[:2]):
                if (i^j) in opt[2]:result.add((i,j,i^j))
    descend(0,0,1)
    # x not integral. Its valuation must be even. Inverse residue 0 or 4 mod 8.
    for inv in ([0,4] if p==2 else [0]):
        i,j=code(1-u*inv,p),code(1-v*inv,p)
        result.add((i^j,j,i))
    return result
def core(n):return (-1 if n<0 else 1)*prod(p for p in primes(n)if valuation(n,p)[0]%2)
def torsion():
    out={(1,1,1)}
    for t in roots:
        L=[core(t-x) if x!=t else 1 for x in roots]
        L[roots.index(t)]=core(prod(L))
        out.add(tuple(L))
    return out
if __name__=='__main__':
    assert (u,v)==(128877,192717)
    L=[-1,2,a,a-1,a+1,a-3,a+3]
    assert len({core(prod(p for p,j in zip(L,e) if j))for e in product([0,1],repeat=7)})==128
    print('independent square classes',L)
    P=sorted(set(primes(2*u*v*(u-v))))
    def divs(i):
        T=list(primes(prod(roots[i]-t for t in roots if t!=roots[i])))
        return {prod(p for j,p in zip(e,T)if j)for e in product([0,1],repeat=len(T))}
    X,Y,Z=[divs(i) for i in range(3)]
    classes={(x,t*y,t*core(x*y))for x,y,t in product(X,Y,[1,-1])if core(x*y)in Z}
    print('before local tests',len(classes))
    for p in P:
        local=possibilities(p)
        classes={D for D in classes if tuple(code(j,p)for j in D)in local}
        print('prime',p,'upper bound on number of classes',len(classes))
    print('survivors',sorted(classes)[:10])
    print('2-torsion',sorted(torsion()))
    assert classes==torsion() and len(classes)==4
    g=0
    for p in [11,13,29,31,37,41,43,47,53,59]:
        assert p not in P
        n=1+sum(sum((y*y-x*(x-u)*(x-v))%p==0 for y in range(p)) for x in range(p))
        print('reduction',p,n)
        g=gcd(g,n)
        if g==4:break
    assert g==4
    print('rank zero and torsion four')
