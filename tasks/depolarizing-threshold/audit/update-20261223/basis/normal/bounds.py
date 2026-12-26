"""Five-site local loss from the global price and the two-copy bound.
Rational arithmetic only. Run together with the other checks in replay.py.
"""
from fractions import Fraction as F
from pathlib import Path
import sys
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'five'))
from transfer import retention
if not __debug__: raise RuntimeError('Assertions required')
lo,hi=F('.22139'),F('.22140')
h=2*lo/3
s,r,k=map(F,('.000547','.00284','.00196'))
data=json.loads((Path(__file__).resolve().parents[1]/'five/upper/certificate.json').read_text())
q=F(data['q'])
eta=F(data['eta'])
assert q==F('.22149408') and eta==F('0.000001')
m=retention(F('0.22139222157712458061741315580171'),q)
a=(1-eta)/(1-eta+m)
epsilon=F('.00212')
assert a<F('0.501057') and 0<2*a-1<epsilon
assert 3+F('.0964')**2<F('3.0093')
M=F('.90006')
assert 2*(1-h)**5<M
R=F('.343')
assert (1-2*h+2*h*h)**5<2*R*R and 4*R>1
# Cauchy on (f+epsilon A) and epsilon A. The witness strong.py
# protects f+.005 A. The witness cubic.py protects the other term.
assert 2*R+epsilon*M+epsilon**2*M/(F('.005')-epsilon)<F('.69')
assert epsilon*M<F('.002')
print('global to local PASS',float(a),'cubic cost < .69 and quartic cost < .002')
d=F(1,1500)
assert F('.2213922')-d*d/2>lo and F('.2213923')<hi
assert 1<5*lo<5*hi<2 and 0<3*lo<3*hi<1
L3,L5=F('3.64'),F('4.19')
assert 6*(1-lo)**2<L3 and 40*hi*(1-lo)**3<L5
assert 6*L5<26 and (4*L5+2*L3)**2*F('1.6')<31**2
err=F('1.6')*(12*L3*d+144*d*d)
assert F('1.715')+err<F('1.77') and F('1.71')-err>F('1.65')
print('derivative bounds PASS')
cases=[(1500,99916,470000),(1520,98652,29000),(1550,96815,12200),
       (1600,93902,6400),(1800,83814,2400),(2025,74779,1520),
       (2100,72185,1380),(2250,67503,1180),(2300,66075,1130),
       (2500,60919,980),(3000,50975,780),(5000,30843,550),
       (10000,15521,445),(50000,3121,385)]
for m,j,n in cases:
    d,w=F(1,m),F(j,100000)
    p=(d/(1-d*d/2))**2
    assert 0<w<1
    rx=(s*w/F('3.0093')-p*((F('.69')/r+F('.324')/k)/w+F('.002')))/(1+p)
    rz=F('.0048')*(1-w)*(1-d*d/4)
    a=n*rx-26*d*d
    b=n*rz-F('1.77')
    assert a>0 and b>0 and a*b>(31*d)**2
    print(m,j,n,'determinant reserve',float(a*b-(31*d)**2))
print('PASS 14 explicit radii and rates')
