"""A sign test on three groups of exact Pauli weights. Interval contains q3."""
import itertools as it
import numpy as np
from flint import arb,ctx
from objection import W,u,P
ctx.prec=144
q=arb('0.22139222157712458061741315580171').union(arb('0.22139222157712458061741315580172'))
t=1-4*q/3
def gram():
    terms=[]
    for word in it.product(range(4),repeat=3):
        V=np.kron(P[word[0]],np.kron(P[word[1]],P[word[2]]))
        c=int(np.sum(W*V))
        if c:
            r=sum(b!=0 for b in word)
            assert r
            terms.append((word,r,c,V@u))
    H=[[arb(0) for _ in range(3)] for _ in range(3)]
    for x,r,c,v in terms:
        for y,s,d,w in terms:
            odd=sum(i!=0 and j!=0 and i!=j for i,j in zip(x,y))%2
            weight=sum(i!=j for i,j in zip(x,y))
            H[r-1][s-1]+=2*c*d*int(v@w)*((1-odd)*t**weight-t**(r+s))
    B=[[H[i][j]/(H[i][i]*H[j][j]).sqrt() for j in range(3)] for i in range(3)]
    # The common scale 64 and both normalizations cancel out.
    return B[0][1],B[1][2],B[2][0]
if __name__=='__main__':
    x,y,z=gram()
    assert x<0 and y>0 and z<0
    d=1-x*x-y*y-z*z
    det=d+2*x*y*z
    bad=d-2*abs(x*y*z)
    assert 1-x*x>0 and det>arb('.0076') and det<arb('.0077') and bad<arb('-1.363')
    print('normalized off-diagonal entries',x,y,z)
    print('PASS phase-sensitive determinant',det,'worst independent signs',bad)

def repair_obstruction():
    # |0^5>, diagonal projection onto |1^5> minus I/32.
    # The number of 1s after noise has distribution Bin(5,h).
    from math import comb
    h=(1-t)/2
    probs=[comb(5,j)*h**j*(1-h)**(5-j) for j in range(6)]
    E=lambda z:sum(p*a for p,a in zip(probs,z,strict=True))
    def cov(x,y):
        return E([a*b for a,b in zip(x,y,strict=True)])-E(x)*E(y)
    b=[arb(j==5) for j in range(6)]
    two=[arb((5-2*j)**2-5)/64 for j in range(6)]
    high=[b[j]-arb(1)/32+arb(5-2*j)/32-two[j] for j in range(6)]
    original=2*cov(b,b)
    mixed=4*cov(two,high)
    assert original>0 and mixed<0
    assert original+arb('.002325')*mixed<0
    print('PASS uniform cross-term boost fails from 0.002325, limit',-original/mixed)
if __name__=='__main__':repair_obstruction()
