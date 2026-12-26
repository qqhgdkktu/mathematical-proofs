"""Exact rational obstruction to discarding the full n-body Pauli coefficient.

This is NOT a violation for independent depolarizing noise.  Compare the
same witness and input at the same q, with and without a single correlation.
"""
from fractions import Fraction as F
from math import comb
import numpy as np
if not __debug__: raise RuntimeError('Assertions required')
lo=F('0.22139222157712458061741315580171')
u=np.array([0,1,1,0,1,0,0,F('0.0963962977')],object)
A=np.array([
 [0,-43257162,-43257162,0,-43257162,0,0,-3061945],
 [197110394,0,0,-13197387,0,-13197387,-25710210,0],
 [197110394,0,0,-13197387,0,-25710210,-13197387,0],
 [0,812441432,812441432,0,-125094837,0,0,83097312],
 [197110394,0,0,-25710210,0,-13197387,-13197387,0],
 [0,812441432,-125094837,0,812441432,0,0,83097312],
 [0,-125094837,812441432,0,812441432,0,0,83097312],
 [-109376350,0,0,838463468,0,838463468,838463468,0]],object)*F(1,10**9)
X=np.eye(8,dtype=object)[::-1]
assert u@X@u==0
def phi3(U,t):
    h=(1-t)/2
    for bit in (1,2,4):
        M=U*t
        for i in [i for i in range(8) if not i&bit]:
            for j in [j for j in range(8) if not j&bit]:
                a=h*(U[i,j]+U[i+bit,j+bit])
                M[i,j]+=a
                M[i+bit,j+bit]+=a
        U=M
    return U
def deficit(n,q,eps,c):
    # Input u x |0...0>, witness A x I + c P with P=XXX Z...Z.
    # The extra Pauli projection does not affect the first term because
    # the expectation of P in the input is zero, nor A x I (orthogonal to P).
    t=1-4*q/3
    B=A.T@A+A@A.T+c*t**(n-3)*(A.T@X+X@A+A@X+X@A.T)
    z=phi3(A,t)@u+c*(t**n+eps)*(X@u)
    f=(u@phi3(B,t)@u-2*(z@z))/(u@u)+2*c*c
    assert isinstance(f,F)
    return f
def bernstein(y):
    # Values at j/d -> degree d Bernstein coefficients, via exact inversion.
    d=len(y)-1
    rows=[]
    for j in range(d+1):
        x=F(j,d)
        rows.append([comb(d,k)*x**k*(1-x)**(d-k) for k in range(d+1)]+[y[j]])
    for k in range(d+1):
        a=rows[k][k];assert a
        rows[k]=[v/a for v in rows[k]]
        for j in range(d+1):
            if j!=k:rows[j]=[p-rows[j][k]*r for p,r in zip(rows[j],rows[k],strict=True)]
    return [row[-1] for row in rows]
cases=[
 (4,'0.221409','.00759','.00805'),
 (5,'0.2213937','.00224','.00230'),
 (6,'0.22139234','.00066','.00067')]
if __name__=='__main__':
    for n,hi,eps,c in cases:
        hi,eps,c=map(F,[hi,eps,c])
        assert lo+F(1,10**32)<hi<F(3,4)
        # min_g prod p(g_i) >= (lo/3)^n > eps/4^n.
        assert 0<eps<(4*lo/3)**n
        for e in (F(0),eps):
            d=2*n
            b=bernstein([deficit(n,lo+(hi-lo)*F(j,d),e,c) for j in range(d+1)])
            assert min(b)>F('1e-8') if e==0 else max(b)<-F('1e-8')
            print(n,str(hi),str(e),str(c),'Bernstein min/max',float(min(b)),float(max(b)))
    print('PASS opposite strict signs with identical proper marginals on all three intervals')
