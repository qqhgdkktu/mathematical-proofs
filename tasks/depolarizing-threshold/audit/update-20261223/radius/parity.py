"""Parity loss with slack. Every accepted edge has an exact integer Gram test."""
from fractions import Fraction as F
import numpy as np, itertools as it
from flint import fmpz_mat as Z
from functools import lru_cache
import time,sys
if not __debug__: raise RuntimeError("Enable assertions")
qlo=F('0.22139222157712458061741315580171')
t=1-4*qlo/3
z=F('.09639629766787')
c=F('.006')
tol=F(1,10**8)
A=(1,1,1,z)
words=[1,2,4,7]
D=2**65
S=2**45
start=[tuple([S]*j+[0]*(4-j)) for j in range(1,5)]
def wt(i):return (i>>3|i&7).bit_count()
def sign(i):return (-1)**i.bit_count()
def template(par):
    ids=[i for i in range(1,64) if (i>>3).bit_count()%2==par]
    n=len(ids)
    assert n==31+par
    rows=[]
    for a,b in it.product(range(4),repeat=2):
        u,v=words[a],words[b]
        drop=c*((1-tol)*(a==b)-A[a]*A[b]/(3+z*z))
        row=[]
        for i,j in it.product(ids,repeat=2):
            k=i^j
            l=sign(k&(j>>3))
            r=sign(j&(k>>3))
            e=(sign(k&v)+sign(k&u)) if (k>>3)==(u^v) else 0
            x=F(e,2)*((l+r)*t**wt(k)-2*l*t**(wt(i)+wt(j)))-drop*(i==j)
            row.append(int(x*D//1))
        assert np.array_equal(np.array(row,object).reshape(n,n),np.array(row,object).reshape(n,n).T)
        rows.append(row)
    assert all(rows[4*a+b]==rows[4*b+a] for a,b in it.product(range(4),repeat=2))
    return Z(rows),n
def certify(M,n,den):
    # A proposal on a 2^-50 grid, tested in integer arithmetic.
    G=np.array(M.tolist(),float)/float(den)
    try: L=np.linalg.cholesky(G-2.**(-39)*np.eye(n))
    except np.linalg.LinAlgError:return False
    H=2**50
    X=Z(np.rint(L*H).astype(np.int64).tolist())
    W=M*(H*H)-X*X.transpose()*den
    return all(r[i]-sum(abs(v) for j,v in enumerate(r) if j!=i)>den*H*H//2**41 for i,r in enumerate(W.tolist()))
def cover(par):
    B,n=template(par)
    den=D*S*S
    eps=F(4,3*10**32)
    assert n*16*(1/F(D)+eps*24)<F(1,2**41)
    eye=Z(np.eye(n,dtype=int).tolist())
    assert certify(eye*den,n,den)
    bad=eye*den;bad[0,0]=0
    assert not certify(bad,n,den)
    @lru_cache(None)
    def test(x,y):
        assert all(0<=v<=S for v in x+y)
        u=Z([[v*w for v in x for w in y]])*B
        M=Z(n,n,u.entries())
        return certify(M,n,den)
    def visit(P,d):
        assert d<100
        edges=[]
        for i,j in it.combinations(range(4),2):
            x,y=sorted((P[i],P[j]))
            if not test(x,y):
                edges.append((sum((u-v)**2 for u,v in zip(x,y)),i,j))
        if not edges:
            assert all(test(x,x) for x in P)
            return 1,2**(100-d),d
        _,i,j=max(edges)
        assert P[i]!=P[j] and all((v+w)%2==0 for v,w in zip(P[i],P[j]))
        mid=tuple((v+w)//2 for v,w in zip(P[i],P[j]))
        sub=[]
        for k in (i,j):
            Q=P.copy();Q[k]=mid
            sub.append(visit(Q,d+1))
        (a,m,h),(b,l,g)=sub
        return a+b,m+l,max(h,g)
    leaves,mass,depth=visit(start,0)
    assert mass==2**100
    print('PASS parity',par,'leaves',leaves,'depth',depth,'distinct tests',test.cache_info().misses,'full volume',flush=True)
if __name__=='__main__':
    for par in (0,1):cover(par)
