"""Five sites, Pauli mass obstruction to rank <= 3 after scalar shifts."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from flint import fmpz_mat
import gzip,json
if not __debug__:raise RuntimeError('Assertions required')
with gzip.open(Path(__file__).parent/'weights/W1.json.gz','rt') as file:
    cert=json.load(file)
q0,lam,b=map(F,(cert['q'],cert['lam'],cert['floor']))
assert cert['order']==-1 and q0==F('.2213922215771')
assert (b-50*F('2.5e-14'))/lam>F('.45164')
# For Hermitian degree-one A and rank-three P, maximize
# tr(P A^2) + tr(P A)^2/(d-r) on three vertices in the cube.
d,r=32,3
signs=list(product((-1,1),repeat=5))
I=fmpz_mat([[int(i==j) for i in range(5)] for j in range(5)])
checks=0
for v,w in combinations(signs[1:],2):
    B=fmpz_mat([signs[0],v,w])
    s=fmpz_mat([[1,1,1]])*B
    C=12531*29*I-1000*(29*B.transpose()*B+s.transpose()*s)
    for k in range(1,6):
        assert fmpz_mat([row[:k] for row in C.tolist()[:k]]).det()>0
    checks+=1
assert checks==465
z=F('.845');v=1+F(3,5)*z*z
limit=32*F('.4422')
assert (limit-3)**2>87*v and 4*3<29*v
assert (limit-F('12.531'))**2>9*(1-z*z)
assert F('.45164')-F('.4422')>F('.0094')
print('PASS 465 triples, 2325 minors; degree-one fraction < .4422, separation > .0094')

# Continuity radii for the input distance sqrt(1-|<x,y>|^2).
qa=F('.22139222157712458061741315580171')
def radius(q,n):
    assert q<qa
    return F(2,3)*(2*q/(3-2*qa))**n*(1-((3-4*qa)/(3-4*q))**2)
for n,a,b in [(5,'8.91e-10','3.09e-7'),(6,'1.54e-10','5.33e-8')]:
    assert radius(F('.22138994956121'),n)>F(a)
    assert radius(F(15,68),n)>F(b)
    print('PASS n',n,'input radii',a,b)
