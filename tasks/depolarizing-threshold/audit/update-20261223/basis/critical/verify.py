"""Rigorous check in computational coordinates, without the numerical SDP solver.
Use python -B verify.py with numpy and python-flint, assertions enabled.
"""
from state import root, orbits
from flint import arb as R, arb_mat as Mat, ctx
from fractions import Fraction as Fr
from functools import lru_cache
import numpy as np
if not __debug__: raise RuntimeError("Enable assertions")
q,z,*w=root()
ctx.prec=180
h=2*q/3
def mat(a):return Mat(np.asarray(a).tolist())
def arr(a):return np.array(a.tolist(),dtype=object)
def eye(n):return mat(np.eye(n,dtype=int))
def T(x):return x.transpose()
def tr(x):return sum(x[i,i] for i in range(x.nrows()))
def num(x):return R(x.numerator)/x.denominator
def kron(a,b):return mat(np.kron(arr(a),arr(b)))
def cat(xs):return mat(np.hstack([arr(x) for x in xs]))
def block(a,b):return mat(np.block([[arr(a),0*arr(a)],[0*arr(b),arr(b)]]))
def flat(x):return Mat(64,1,x.entries())
def dot(x,y):return (T(x)*y)[0,0]
def check(a):assert all(x.contains(0) for x in a.entries())
def normed(x):return x/dot(x,x).sqrt()
def phi(X):
    y=arr(X)
    for k in (1,2,4):
        t=np.arange(8)^k
        mask=((t[:,None]^t)&k)==0
        y=y*(1-2*h)+(y+y[np.ix_(t,t)])*mask*h
    return mat(y)
def pd(x):
    # The matrices are symmetric by the formulas. The proposal is not evidence.
    check(x-T(x))
    try:
        g=np.linalg.inv(np.linalg.cholesky(np.asarray(x.tolist(),float)))
    except np.linalg.LinAlgError:return False
    v=mat(g)
    rows=(v*x*T(v)).tolist()
    return all(row[i]>sum(abs(z) for j,z in enumerate(row) if j!=i) for i,row in enumerate(rows))
L=sum((mat(m)*coef for m,coef in zip(orbits,w,strict=True)),Mat(8,8))
e=[Mat(8,1,row) for row in eye(8).tolist()]
a=normed(e[1]+e[2]+e[4]+e[7]*z)
v=2*phi(L)*a
L=L/dot(v,v).sqrt()
F=phi(L)
v=2*F*a
rho=phi(a*T(a))
K=phi(T(L)*L+L*T(L))
check(rho*L+L*rho-phi(v*T(a)))
check(K*a-T(F)*v)
assert dot(v,v).contains(1)
O=Mat(8,1)
c=normed(e[1]+e[2]+e[4]);m=normed(e[7]-c*z/R(3).sqrt())
s=normed(e[6]+e[5]+e[3])
p=normed(e[1]-e[2]);r=normed(e[6]-e[5])
p2=normed(e[1]+e[2]-2*e[4]);r2=normed(e[6]+e[5]-2*e[3])
bases=[([e[0],s],[m]),([m],[e[0],s]),([p],[r]),([p2],[r2]),([r],[p]),([r2],[p2])]
xx=[];yy=[]
for xs,ys in bases:
    xx+=xs+[O]*len(ys); yy+=[O]*len(xs)+ys
X=cat(xx);Y0=cat(yy)
check(T(X)*X+T(Y0)*Y0-eye(14))
check(T(a)*X);check(T(a)*Y0)
Y=Y0+2*a*T(a)*F*X
W=T(X)*K*X-T(Y)*F*X-T(X)*T(F)*Y+T(Y)*Y/2
D=[];E=[]
for j in range(14):
    x=xx[j];y=yy[j]+2*a*dot(a,F*x)
    C=phi(x*T(a))
    D.append(flat(phi(y*T(a))-C*L-L*C))
    E.append(flat(phi(v*T(x))-T(C)*L-L*T(C)))
D,E=cat(D),cat(E)
check(T(flat(eye(8)))*D);check(T(flat(eye(8)))*E)
N=cat([D,E]); NT=cat([E,D])
left=kron(rho,eye(8));right=kron(eye(8),rho)
@lru_cache(None)
def kernel(t):
    x=num(t)
    return T(N)*((1+x)*left+(1-x)*right).solve(N)+T(NT)*((1-x)*left+(1+x)*right).solve(NT)
def simple():
    Z=cat([flat(phi(b*T(a))) for b in e])
    G=eye(8)/2-T(Z)*(left+right).solve(Z)
    check(G*a);check(G*v)
    assert pd(G+a*T(a)+v*T(v))
    print("triple kernel dimension 2 including scalar, conditional on the stationary identities")
def pack(v):
    H=Mat(14,14); j=0
    for i in [0,1,2,2,3,3]:
        V=mat(v[i]);check(V-T(V))
        for a1 in range(V.nrows()):
            for b1 in range(V.ncols()):H[j+a1,j+b1]=V[a1,b1]
        j+=V.nrows()
    assert j==14
    return H
def cover(g,delta,P,projected=False):
    assert pd(P)
    A=W-g*P-delta*(T(X)*X if projected else eye(14))
    assert pd(A)
    leaves=[]
    def test(t,z):
        x=num(t); y=num(z)
        def tangent(x,y): return A+(1/(1-y)+(x-y)/(1-y)**2)*P
        return pd(block(tangent(x,y),tangent(-x,-y))-kernel(t))
    def visit(a,b,n):
        assert n<16
        m=(a+b)/2
        z=m if b!=1 else a
        if test(a,z) and test(b,z):
            leaves.append((a,b));return
        visit(a,m,n+1);visit(m,b,n+1)
    visit(Fr(0),Fr(1),0)
    assert leaves[0][0]==0 and leaves[-1][1]==1 and all(x[1]==y[0] for x,y in zip(leaves,leaves[1:]))
    print("g",g.str(5),"delta",delta.str(5),"closed cover",len(leaves),"leaves",*[str(b) for _,b in leaves])
short=[[[6210,-1162,787],[-1162,30305,-27198],[787,-27198,28752]],
       [[33219,-340,-420],[-340,26054,-722],[-420,-722,27900]],
       [[14244,24030],[24030,43338]],[[8696,-519],[-519,32744]]]
long=[[[61078,-11411,7414],[-11411,299855,-269222],[7414,-269222,284768]],
      [[314909,1094,-1802],[1094,253486,-271],[-1802,-271,273576]],
      [[131463,221771],[221771,406859]],[[88479,-12588],[-12588,299066]]]
two=[[[62035,-9908,9470],[-9908,310697,-275122],[9470,-275122,291902]],
     [[354339,25129,-4732],[25129,353763,10473],[-4732,10473,295221]],
     [[170178,283143],[283143,486916]],[[81961,1293],[1293,478673]]]
if __name__=='__main__':
    simple()
    k=(3/h+1/(h+2*(1-2*h)))/2
    assert (4/k)**3>R('.055') and (4/k)**4>R('.02')
    for bad in [Mat([[1,2],[2,1]]),Mat([[1,0],[0,0]])]:assert not pd(bad)
    assert (4/k)**2>R('.145')
    cover(R('.855'),R('.0048'),pack(two)/1000000,projected=True)
    cover(R('.945'),R('.0017'),pack(short)/100000)
    cover(R('.98'),R('.00055'),pack(long)/1000000)
    print('PASS 28 by 28 complex form, all three continuous covers')
