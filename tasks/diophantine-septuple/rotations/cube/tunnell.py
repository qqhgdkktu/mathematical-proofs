"""Exact Tunnell coefficient 2 S(n) - R(n), odd n congruent to 1 modulo 8."""
from math import isqrt
from array import array

def coefficients(H):
    binary=array('I',[0])*(H+1)
    # n - 8 z^2 = 1 mod 8 requires x even, y odd in 2 x^2 + y^2.
    for x in range(0,isqrt(H//2)+1,2):
        t=2*x*x
        for y in range(1,isqrt(H-t)+1,2):
            binary[t+y*y]+=4 if x else 2
    def coefficient(n):
        assert n%8==1 and n<=H
        return binary[n]+2*sum((-1 if z%2 else 1)*binary[n-8*z*z]
                               for z in range(1,isqrt(n//8)+1))
    return coefficient
