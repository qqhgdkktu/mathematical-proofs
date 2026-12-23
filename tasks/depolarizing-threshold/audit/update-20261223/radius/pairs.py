"""One real parameter after local unitaries. All operators may be complex."""
import numpy as np
from itertools import product
from flint import arb as R, arb_mat as M, ctx
from functools import lru_cache
if not __debug__:raise SystemExit('Assertions required')
ctx.prec=144
q=R('0.22139222157712458061741315580171').union(R('0.22139222157712458061741315580172'))
h=2*q/3
def T(X):return X.transpose()
def arr(A):return np.array(A.tolist(),dtype=object)
def mat(A):return M(np.asarray(A).tolist())
def kron(A,B):return mat(np.kron(arr(A),arr(B)))
def col(A):return M(A.nrows()*A.ncols(),1,A.entries())
def eye(n):return mat(np.eye(n,dtype=int))
def phi(A):
    Y=arr(A); n=len(Y)
    for k in range(n.bit_length()-1):
        m=1<<k
        J=np.arange(n)^m
        mask=((J[:,None]^J[None,:])&m)==0
        Y=Y*(1-2*h)+(Y+Y[J[:,None],J[None,:]])*mask*h
    return mat(Y)
def blocks(d,x,shifted):
    u=M(d,1,[1,0,0,x]+[0]*(d-4))
    rho=phi(u*T(u))
    C=mat(np.column_stack([col(phi(M(d,1,e)*T(u))).entries() for e in eye(d).tolist()]))
    K=kron(rho,eye(d))+kron(eye(d),rho)
    if d==4:
        A=R('.5' if shifted else '.49676')*eye(d)+u*T(u)
        if shifted:K=K-2*R('.0016')*(1+x*x)*eye(d*d)
        return mat(np.block([[arr(A),arr(T(C))],[arr(C),arr(K)]]))
    assert d==16
    v=col(eye(d))
    return K-2*C*T(C)+(1+x*x)*(v*T(v)/d-R('.00076')*eye(d*d))
def pd(x):
    assert all(t.contains(0) for t in (x-T(x)).entries())
    try:g=np.linalg.inv(np.linalg.cholesky(np.array(x.tolist(),float)))
    except np.linalg.LinAlgError:return False
    V=mat(g)
    Y=(V*x*T(V)).tolist()
    return all(r[i]>sum(abs(z) for j,z in enumerate(r) if j!=i) for i,r in enumerate(Y))
def cover(d,shifted=False):
    A=blocks(d,0,shifted)
    B,C=blocks(d,1,shifted),blocks(d,-1,shifted)
    H,G=(B-C)/2,(B+C)/2-A
    # Verified invariant sectors. Entries between sectors must be exact zeros.
    stride=1 if d==4 else d//4
    parts=[[j for j in range(A.nrows())]]
    if stride>1:
        parts=[[i*d+j for i,j in product(range(d),repeat=2) if (i^j)>>2==k] for k in range(stride)]
    assert sorted(sum(parts,[]))==list(range(A.nrows()))
    for I,J in product(parts,repeat=2):
        if I is not J:
            assert all(x[i,j].is_zero() for x in (A,H,G) for i,j in product(I,J))
    def part(x,t):return M([[x[i,j] for j in t] for i in t])
    grids=[]
    for t in parts:
        a,b,c=[part(v,t) for v in (A,H,G)]
        def test(i,j):
            x=R(i)/2**16
            y=R(j)/2**16
            return pd(a+(x+y)*b/2+x*y*c)
        def walk(i,j):
            if test(i,j):return 1
            assert (i+j)%2==0 and j>i
            k=(i+j)//2
            assert test(k,k)
            return walk(i,k)+walk(k,j)
        assert test(0,0) and test(2**16,2**16)
        grids.append(walk(0,2**16))
    print("PASS dimension",d,"shifted",shifted,"Bernstein intervals by sector",grids,flush=True)
if __name__=="__main__":
    assert not pd(mat([[1,2],[2,1]]))
    cover(4)
    cover(4,True)
    cover(16)
