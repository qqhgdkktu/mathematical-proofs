"""Exact comparison of the two Pauli averages by a signed Fourier multiplier."""
import itertools
from fractions import Fraction as F
import numpy as np
from flint import fmpz_mat
if not __debug__:raise RuntimeError('Assertions required')
p=F('.2213922215771')
q=F('.221493956')
eps=F('.00122524')
den=10**11
coeff=[den-v for v in (53196560,53289841,55678309,60050940,65863759,72631679)]

def block(m):
    # m transverse letters with mean zero over X,Y,Z. Identity on each.
    I=np.eye(2,dtype=object)*4
    A=np.array([[1,3],[1,3]],object)
    n=5-m
    T=np.zeros((1<<n,1<<n),object)
    for bits in itertools.product((0,1),repeat=n):
        M=np.ones((1,1),object)
        for k in bits:M=np.kron(M,I-A if k else A)
        T+=M*coeff[m+sum(bits)]
    t=den*4**n
    assert (T.sum(axis=1)==coeff[m]*4**n).all()
    return T,t

def mass(a,m):
    x,y=a.numerator,a.denominator
    return np.array([x**(m+i.bit_count())*(y-x)**(5-m-i.bit_count()) for i in range(1<<(5-m))],object),y**5

def test(M):
    assert np.array_equal(M,M.T)
    for i in range(1,len(M)+1):
        assert fmpz_mat(M[:i,:i].tolist()).det()>0
    return len(M)

def verify(e):
    total=0
    for m in range(6):
        T,t=block(m)
        P,r=mass(p,m);Q,s=mass(q,m)
        a,b=e.numerator,e.denominator
        A=(b+a)*s*t*t*np.diag(P)-b*r*((T.T*Q)@T)
        total+=test(A)
        if m==0:
            V=T.T@Q
            H=A*r*s-2*b*(s*s*t*t*np.outer(P,P)-r*r*np.outer(V,V))
            total+=test(H)
    return total

if __name__=='__main__':
    count=verify(eps)
    assert count==95
    print('PASS 7 exact blocks,',count,'leading minors. Ratio <',(1+eps)/2)
    assert (1+eps)/2==F('.50061262')
    try:verify(F('.00122523'))
    except AssertionError:print('PASS stronger trial rejected for this fixed multiplier')
    else:raise AssertionError
