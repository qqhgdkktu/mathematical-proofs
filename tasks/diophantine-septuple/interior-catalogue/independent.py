"""Independent integer counts and a SageMath check via the elliptic group."""

import csv
from hashlib import sha256
from itertools import combinations
from math import isqrt, lcm, prod
from pathlib import Path
import sys

from sage.all import QQ, EllipticCurve

DIGEST = 'd10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'


def is_square(n):
    return n >= 0 and isqrt(n)**2 == n


def group_check(row, T, d, x, y):
    T = [row[i] for i in T]
    x, y, d = (row[i] for i in [x, y, d])
    k = prod(T)
    E = EllipticCurve(QQ,[0,sum(a*b for a,b in combinations(T,2)),0,k*sum(T),k**2])
    def above(z):
        return max(E.lift_x(z, all=True), key=lambda p:p[1])
    delta = above(k*x)-above(k*y)
    assert delta[0]>1
    other = above(-k/d)
    assert delta[0] != other[0]
    possible = sorted(-k/(other+eps*delta)[0] for eps in (1,-1))
    for e in possible:
        assert all(not (1+r*e).is_square() for r in row)
        print(e)
    assert len(set(possible))==2


def main(csv_path):
    assert sha256(csv_path.read_bytes()).hexdigest()==DIGEST
    total=hits=eligible=exception=0
    with csv_path.open(newline='') as source:
        for record in csv.DictReader(source):
            row=sorted(QQ(v) for v in record['entries'].split())
            scale=lcm(*(int(v.denominator()) for v in row))
            a=[int(v*scale) for v in row]
            for i,j in combinations(range(6),2):
                rest=[h for h in range(6) if h not in (i,j)]
                u,v = a[i],a[j]
                if u*v>0:
                    total+=1
                    m=sum(is_square(u*v*(u-a[h])*(v-a[h])) for h in rest)
                    assert m<=1
                    hits+=m
                for d in rest:
                    t=[h for h in rest if h!=d]
                    cuts=[0]+[a[h] for h in t]
                    if not min(cuts)<u<v<max(cuts):
                        continue
                    eligible+=1
                    if is_square(prod(a[d]-r for r in cuts)):
                        exception+=1
                        print(record['id'])
                        group_check(row,t,d,i,j)
    print(total,hits,eligible,exception)
    assert (total,hits,eligible,exception)==(43704,11,106782,2)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main(Path(sys.argv[1]))
