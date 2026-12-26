"""Loss when pulling a Pauli-degree restriction to smaller noise, in exact rationals."""
from fractions import Fraction as F
from replay import expected
if not __debug__:raise RuntimeError('Assertions required')
q0=F('.2213922215771')
def loss(q,r):
    assert 0<q<q0
    s=(3-4*q0)/(3-4*q)
    return 2*(1-2*q/3)**5*(1-s**(2*r))
for term,q,r in [('W1','.2213841',5),('W2','.22138621',5),('W3','.22138621',5),('W3','.2213772',2)]:
    reserve=F(expected[term][2])-loss(F(q),r)
    assert reserve>0
    print('PASS absent',term,'degree <=',r,'q',q,'reserve',float(reserve))
assert loss(F('.2213862'),5)>F(expected['W3'][2])
print('PASS failed transport estimate at 0.22138620 for absent W3, degree 5')
