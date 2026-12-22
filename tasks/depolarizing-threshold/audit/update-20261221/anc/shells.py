"""Measure failure of a constant variance coefficient and its shell-wise correction."""
from fractions import Fraction as F
from pathlib import Path
from math import comb
import json
from transfer import retention
if not __debug__: raise RuntimeError('Assertions required')
def weight(j,k,p,q):
    # j of the factors are contrasts on the three error labels, k are radial
    return retention(p,q,j+k)*((1-p)/(1-q))**k
def main():
    q=F(json.loads((Path(__file__).parent/'upper/certificate.json').read_text())['q'])
    p=F('0.22139222157712458061741315580171')
    t=p+F(1,10**32)
    assert 0<p<t<q<F(3,4)
    for n in (3,5):
        d=0
        for j in range(n+1):
            for k in range(n-j+1):
                w=weight(j,k,p,q)
                assert retention(p,q,n)<=w<=1
                mult=comb(n,j)*2**j*comb(n-j,k)
                d+=mult
                if n==5:print(j,k,mult,format(float(1-w),'.14g'))
        assert d==4**n
    assert 1-retention(p,q,3)<1-retention(t,q,5)
    print("triple vs five-site uniform price PASS")
if __name__=='__main__':main()
