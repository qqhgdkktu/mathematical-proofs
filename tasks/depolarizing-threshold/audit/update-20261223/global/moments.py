"""Exact collision for site-averaged invariant three-copy input tests.
The seven inputs are sparse; the largest one has 12 nonzero amplitudes.
"""
from fractions import Fraction as F
import itertools as it, math
from flint import fmpz_mat as Z, fmpq_mat as Q, arb as R, ctx
import numpy as np
if not __debug__:raise SystemExit("Enable assertions")
states=[
 {1:-1,2:-1,4:40,6:-1,7:8,8:40,11:8,16:40,19:8,26:-1},
 {4:40,7:2,8:40,11:2,16:40,19:5,28:40,31:2},
 {0:2,4:40,7:40,8:40,11:42,14:2,15:2,16:40,19:40,28:4,31:4},
 {4:40,7:40,8:40,11:40,12:-9,16:40,19:40,28:4,31:4},
 {3:-3,4:40,5:-3,7:40,8:40,10:-3,11:40,16:40,19:40,23:-3,28:40,31:40},
 {3:1,12:-3,19:-3},
 {1:-5,14:1,31:-5}]
# (e1+e2+e4+z e7) tensor (4 e0+e3)
ref={4*i+j:v for i in [1,2,4,7] for j,v in [(0,4),(3,1)]}
def tails(u,eta):
    # Every bipartition. Strict positivity of (1-eta)I-rho by Sylvester.
    N=sum(w*w for w in u.values())
    for k in (1,2):
        for sites in it.combinations(range(5),k):
            order=sites+tuple(i for i in range(5) if i not in sites)
            A=np.array([u.get(i,0) for i in range(32)]).reshape((2,)*5).transpose(order).reshape(1<<k,-1)
            M=Z((N*(eta.denominator-eta.numerator)*np.eye(1<<k,dtype=int)-eta.denominator*(A@A.T)).tolist())
            if not all(Z([r[:j] for r in M.tolist()[:j]]).det()>0 for j in range(1,(1<<k)+1)):return False
    return True
def matrix():
    letters=list(it.permutations(range(3)))
    words=list(it.product(range(6),repeat=5))
    bins=list(it.combinations_with_replacement(range(6),5))
    groups={v:i for i,v in enumerate(bins)}
    ix=np.array([groups[tuple(sorted(t))] for t in words])
    assert len(bins)==252 and len(words)==7776
    assert max(np.bincount(ix))==120
    perms=np.array(letters)[np.array(words)]
    def build(u,poly):
        assert len(u)<=12 and max(map(abs,u.values()))<=42 and 42**6*12**3*120<2**62
        a=np.array([u.get(i,0) for i in range(32)],np.int64)
        I=np.array(list(it.product(u,repeat=3)))
        W=np.prod(a[I],axis=1)
        V=np.zeros((252,7 if poly else 1),np.int64)
        for start in range(0,len(words),128):
            pp=perms[start:start+128]
            y=sum((I[:,pp[:,i,:]].transpose(1,0,2)&(1<<i)) for i in range(5))
            val=W*np.prod(a[y],axis=2)
            if poly:
                z=(I>=28).sum(1)+(y>=28).sum(2)
                for k in range(7):
                    np.add.at(V[:,k],ix[start:start+128],np.sum(val*(z==k),axis=1))
            else:np.add.at(V[:,0],ix[start:start+128],val.sum(1))
        assert not poly or np.array_equal(V[0],17**3*np.array([27,0,27,0,9,0,1]))
        assert poly or V[0,0]==sum(w*w for w in u.values())**3
        return V
    A=np.column_stack([build(u,False) for u in states])
    T=build(ref,True)
    return Z(A.tolist()),Z(T.tolist())
def solve(A,T):
    indices=[]
    for j in range(A.nrows()):
        U=Z([A.tolist()[i] for i in indices+[j]])
        if U.rank()>len(indices):indices.append(j)
        if len(indices)==7:break
    assert len(indices)==7
    V=Z([T.tolist()[i] for i in indices])
    X=Q(U).solve(Q(V))
    assert Q(A)*X==Q(T)
    return X,indices
def prove():
    for u in states:assert tails(u,F(73,100000))
    assert not tails(states[0],F(74,100000))
    assert not tails({0:1},F(73,100000))
    A,T=matrix()
    X,idx=solve(A,T)
    print('PASS 105 cuts, tail > 0.00073. PASS 7776 words, 252 orbits, all 7 coefficients. Independent rows',idx)
    ctx.prec=160
    z=R('.09639629766787')+R(0,R('2e-12'))
    ws=[]
    for row,u in zip(X.tolist(),states,strict=True):
        w=sum(R(v)*z**i for i,v in enumerate(row))*sum(w*w for w in u.values())**3/(17*(3+z*z))**3
        assert w>R('0.0000001')
        ws.append(w)
        print('weight',w.str(13))
    assert sum(ws).contains(1)
    T[251,0]+=1
    assert Q(A)*X!=Q(T)
    print('PASS strict weights, normalization as polynomial, corruption check')
if __name__=='__main__':prove()
