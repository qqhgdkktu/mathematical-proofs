"""Rational comparisons for the five-site tube. Run together with strong.py,
branch/verify.py, branch/rate.py. No floating point used for acceptance.
"""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('Assertions required')
lo,hi=F('.22139'),F('.22140')
h=2*lo/3
s,r,k=map(F,('.0005506','.0017704','.0021945'))
assert 3+F('.0964')**2<F('3.0093')
assert (1-h)**5<F('.45003')
assert (1-2*h+2*h*h)**5<F('.23476')
theta=F('.446')
assert r/(r+k)>theta
R=F('.367')
assert 2*F('.23476')<(2*R)**2
# y bounds lambda_2 when x=lambda_1 falls in [a,b]
def test(a,b):
    v=F('.23476')-a*a
    assert v>0
    import math
    n=10**8
    u=F(1+math.isqrt(int(v*n*n)),n)
    assert u*u>v and u<R
    return a*a-(b-R)*(1/theta+u*u/(R-u))
def cover(a,b,depth=0):
    assert depth<20
    if test(a,b)>0:return 1
    mid=(a+b)/2
    return cover(a,mid,depth+1)+cover(mid,b,depth+1)
print('scalar Schur bound, closed intervals',cover(R,F('.45003')))
d=F(1,2025)
assert F('.2213922')-d*d/2>lo and F('.2213923')<hi
assert 1<5*lo<5*hi<2 and 0<3*lo<3*hi<1
L3,L5=F('3.64'),F('4.19')
assert 6*(1-lo)**2<L3 and 40*hi*(1-lo)**3<L5
assert 6*L5<26 and (4*L5+2*L3)**2*F('1.6')<31**2
err=F('1.6')*(12*L3*d+144*d*d)
assert F('1.715')+err<F('1.75') and F('1.71')-err>F('1.65')
print('derivative bounds PASS')
cases=[(2025,9997,1500000),(2050,9879,32000),(2100,9650,11000),
       (2250,9024,4000),(2300,8833,3300),(2500,8143,2100),
       (3000,6814,1200),(3500,5857,900),(4000,5137,800),
       (5000,4122,650),(10000,2074,475),(50000,417,400)]
for m,j,n in cases:
    d,w=F(1,m),F(j,10000)
    p=(d/(1-d*d/2))**2
    alpha=1/(w*r)
    beta=1+1/(w*k)
    assert beta/(alpha+beta)>theta and 0<w<1
    rx=(s*w/F('3.0093')-2*R*(alpha+beta)*p)/(1+p)
    rz=F('.0048')*(1-w)*(1-d*d/4)
    a=n*rx-26*d*d
    b=n*rz-F('1.75')
    assert a>0 and b>0 and a*b>(31*d)**2
    print(m,j,n,'determinant reserve',float(a*b-(31*d)**2))
print('PASS 12 explicit radii and rates')
