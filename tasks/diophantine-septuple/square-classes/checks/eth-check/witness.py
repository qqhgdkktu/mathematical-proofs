"""Small independent check of the seven fractions. No graph imports."""
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path
p_list=[p for p in range(2,84) if all(p%d for d in range(2,isqrt(p)+1))]
assert len(p_list)==23
row=[Fraction(x) for x in Path(__file__).with_suffix('.tsv').read_text().split()]
assert len(set(row))==len(row)==7 and 0 not in row

def unit(a,p):
    exponent=0
    while a%p==0:
        a//=p
        exponent+=1
    return exponent,a
def passes(r,p):
    if not r:return True
    e,a=unit(r.numerator,p)
    f,b=unit(r.denominator,p)
    mod=8 if p==2 else p
    return (e-f)%2==0 and a*pow(b,-1,mod)%mod in {x*x%mod for x in range(mod)}
bad=[]
negative=[]
for i,j in combinations(range(7),2):
    r=1+row[i]*row[j]
    assert all(passes(r,p) for p in p_list)
    if r<0:negative.append((i+1,j+1))
    if r<0 or any(isqrt(n)**2!=n for n in (r.numerator,r.denominator)):bad.append((i+1,j+1))
r=1+row[1]*row[6]
assert r>0 and r.numerator*pow(r.denominator,-1,89)%89==14 and not passes(r,89)
assert (6,7) in negative and len(bad)==7
print('21 edges x 23 finite places through 83 OK')
print('negative radicands',negative)
print('rational failures',bad)
print('positive radicand 2,7 is 14 modulo 89, a nonsquare')
row=[Fraction(x) for x in Path(__file__).with_name('boundary.tsv').read_text().split()]
assert len(set(row))==len(row)==7 and 0 not in row
failed=[]
for i,j in combinations(range(7),2):
    r=1+row[i]*row[j]
    assert r>=0 and all(passes(r,p) for p in p_list if p<=79)
    if not passes(r,83):failed.append((i+1,j+1))
assert failed
print('boundary row real and through 79 OK, failures at 83',failed)
