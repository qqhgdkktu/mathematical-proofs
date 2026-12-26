"""Finite checks for the five rank-one sextuples in rStation 263v1, Appendix A.

Run with Python 3.10+ and the catalogue from 109v2. Only the rank upper bound
is imported. Optionally compare the rank certificate inputs to the catalogue.
"""
import csv
import hashlib
import io
import json
import sys
import tarfile
import zipfile
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path

assert __debug__, "run without -O"
# The first prime is for both the tangent computation and the sieve.
# Further sieve primes come next. Last are primes for saturation or torsion.
CASES = {
    'S4131': ((41,), (29, 73)),
    'S3601': ((61, 173), (107,)),
    'S0489': ((107, 313), (43, 67)),
    'S1434': ((223, 127, 53, 73), (307,)),
    'S2941': ((71, 139, 127), (101,)),
}
CAT_SHA = 'd10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'
RANK_SHA = 'cf86a4b7937e47108fb20c9c450654d6914ae3a0596a305bc50a50a0e679da28'


def inputs(filename, proof=None):
    assert hashlib.sha256(Path(filename).read_bytes()).hexdigest() == CAT_SHA
    with open(filename) as f:
        rows = {r['id']: tuple(map(F, r['entries'].split())) for r in csv.DictReader(f)}
    assert len(rows) == 4388
    if proof:
        assert hashlib.sha256(Path(proof).read_bytes()).hexdigest() == RANK_SHA
        with zipfile.ZipFile(proof) as z:
            arc = io.BytesIO(z.read('evidence.tar.xz'))
        with tarfile.open(fileobj=arc, mode='r:xz') as t:
            found = set()
            for item in json.load(t.extractfile('certificates.json'))['certificates']:
                name = item['row_id']
                if name not in CASES:
                    continue
                cert = t.extractfile(item['certificate']).read()
                assert hashlib.sha256(cert).hexdigest() == item['cert_sha256']
                assert item['ct_status'] == 'RANK_ONE' and item['rank_upper'] == 1
                assert tuple(map(F, json.loads(cert)['curve']['sextuple'])) == rows[name]
                found.add(name)
            assert found == CASES.keys()
    return rows


def sq(t):
    return t >= 0 and isqrt(t.numerator)**2 == t.numerator and isqrt(t.denominator)**2 == t.denominator


def model(B):
    assert len(set(B)) == len(B) == 6 and 0 not in B
    assert all(sq(1+a*b) for a,b in combinations(B,2))
    assert not sq(prod(B))
    assert all(any(not sq(1-s/r) for s in B) for r in B)
    # w=c*z/(1+a*z), U=c^2*y/(1+a*z)^3, D=(0,c^2)-infinity.
    d = [x-B[-1] for x in B[:-1]]
    c = prod(d)
    R = [-c/t for t in d]
    assert prod(-r for r in R) == c**4
    # Kummer coordinates of D plus all sixteen two-torsion translates.
    # No such class is twice a rational class.
    for T in [()] + [(r,) for r in R] + list(combinations(R,2)):
        coords = [-r*prod(t-r if t!=r else prod(r-s for s in R if s!=r) for t in T) for r in R]
        assert sq(prod(coords)) and not all(map(sq,coords))
    return R, c**2


def factors(n):
    return {i for i in range(2,n+1) if n%i==0 and all(i%j for j in range(2,isqrt(i)+1))}


def red(x,m):
    return x.numerator * pow(x.denominator,-1,m) % m


def values(R,p):
    assert p>2 and factors(p)=={p}
    roots = [red(r,p) for r in R]
    assert len(set(roots)) == 5 and 0 not in roots
    return roots


def counts(R,p):
    """Count the curve over F_p and F_(p^2), then Sym^2(C) minus p."""
    squares = {i*i%p:i for i in range(p)}
    d = next(k for k in range(2,p) if k not in squares)
    chi = [0 if i==0 else 1 if i in squares else -1 for i in range(p)]
    A = [[(i-r)%p for r in R] for i in range(p)]
    n1 = p + 1 + sum(chi[prod(a)%p] for a in A)
    # Norm of x-r for x = i+j*sqrt(d). Its character is the character of x-r.
    n2 = p*p + 1 + sum(chi[prod(t*t-u for t in a)%p] for a in A for u in (d*j*j%p for j in range(p)))
    assert (n1*n1+n2)%2 == 0
    return n1,(n1*n1+n2)//2-p


def expand(R):
    f = [1]
    for r in R:
        f = [a-b*r for a,b in zip([0]+f, f+[0])]
    return f


def reduce_sum(Q,x,k,f,m):
    """Degree-two Mumford pair Q=(b,c,v1,v0), u=X^2+bX+c.
    Add (x,y) using the interpolant l=v+k*u. Works over Z/m when
    u(x) is a unit, and over the field also with the tangent interpolant.
    """
    b,c,h,j = Q
    B = (f[4]-k*k-b+x)%m
    C = (f[3]-2*k*(h+k*b)-c+b*x-B*(b-x))%m
    return (B,C,(k*(B-b)-h)%m,(k*(C-c)-j)%m)


def add(Q,P,f,p):
    """Finite-field addition of a single point P to a reduced divisor.
    () is zero. A length-two tuple denotes a degree-one divisor.
    """
    if not Q:
        return P
    x,y = P
    if len(Q)==2:
        t,z = Q
        if t==x:
            if (z+y)%p == 0:
                return ()
            assert z==y
            k = sum(i*f[i]*x**(i-1) for i in range(1,6))*pow(2*y,-1,p)%p
        else:
            k = (y-z)*pow(x-t,-1,p)%p
        return (-(t+x)%p,t*x%p,k,(z-k*t)%p)
    b,c,h,j = Q
    u,v = (x*x+b*x+c)%p,(h*x+j)%p
    if u:
        k = (y-v)*pow(u,-1,p)%p
    elif (v+y)%p == 0:
        t = (-b-x)%p
        return (t,(h*t+j)%p)
    else:
        assert v==y and y!=0
        # k=((f-v^2)/u)(x)/(2*y), using exact monic division.
        g = f.copy()
        g[0]-=j*j
        g[1]-=2*j*h
        g[2]-=h*h
        val = 0
        for i in (5,4,3,2):
            val = (val*x+g[i])%p
            g[i-1]-=b*g[i]
            g[i-2]-=c*g[i]
        assert g[0]%p == g[1]%p == 0
        k = val*pow(2*y,-1,p)%p
    return reduce_sum(Q,x,k,f,p)


def finite(R,y,p,sieve,restricted):
    r = values(R,p)
    f = expand(r)
    D = (0,red(y,p))
    n,N = counts(r,p)
    assert (D[1]**2-f[0])%p==0
    assert N%16==0
    # Collect exactly one period of multiples.
    multiples = {}
    Q = ()
    while Q not in multiples:
        multiples[Q] = len(multiples)
        assert len(multiples)<=N
        Q = add(Q,D,f,p)
    assert Q == ()
    o = len(multiples)
    assert N%o==0
    if not sieve:
        return N,o,None
    W = [(t,0) for t in r]
    T = [()] + [(P,) for P in W] + list(combinations(W,2))
    pts = [()] + W + [D,(0,-D[1]%p)]
    extra = [(a,b) for a in range(1,p) if a not in r for b in range(1,p)
             if (b*b-prod(a-t for t in r))%p==0]
    assert len(set(pts+extra))==len(pts+extra)==n
    def pairs(pos):
        L = set()
        for P in pos:
            for i, shifts in enumerate(T):
                Q = P
                for shift in shifts:
                    Q = add(Q,shift,f,p)
                if Q in multiples:
                    L.add((multiples[Q],i))
        return L
    old,new = pairs(pts),pairs(extra)
    assert {(0,i) for i in range(6)} | {(1%o,0),(-1%o,0)} <= old
    assert old.isdisjoint(new)
    return N,o,new if restricted else new|old


def tangent(R,y,p,o):
    """Compute oD in the first formal quotient using a translated chart."""
    m = p*p
    r = [red(t,m) for t in R]
    f = expand(r)
    yy = red(y,m)
    pts = []
    for a in range(1,p):
        fa = prod(a-t for t in r)
        for b in range(1,p):
            if (b*b-fa)%p==0:
                v = (b+(fa-b*b)*pow(2*b,-1,m))%m
                assert (v*v-fa)%m==0
                pts.append((a,v))
                break
    slopes = []
    for (a,A),(b,B) in combinations(pts,2):
        h = (B-A)*pow(b-a,-1,m)%m
        base = (-(a+b)%m,a*b%m,h,(A-h*a)%m)
        Q = base
        for _ in range(o):
            if Q[1]%p==0:
                break
            k = (yy-Q[3])*pow(Q[1],-1,m)%m
            Q = reduce_sum(Q,0,k,f,m)
        else:
            assert all((u-v)%p==0 for u,v in zip(Q,base))
            def shift(x,y0):
                e = (x*x+Q[0]*x+Q[1])%m
                assert e%p==0
                dx = -(e//p)*pow(2*x+Q[0],-1,p)%p
                z = x+p*dx
                assert (z*z+Q[0]*z+Q[1])%m==0
                assert ((Q[2]*z+Q[3])**2-prod(z-t for t in r))%m==0
                return dx*pow(y0,-1,p)%p
            da,db = shift(a,A),shift(b,B)
            vec = (da+db)%p,(a*da+b*db)%p
            L,H = vec
            assert L and H and all((H-L*t)%p for t in r)
            slopes.append(vec)
            if len(slopes)==3:
                assert len(set(slopes))==1
                return vec
    raise AssertionError('no translated chart')


def verify(name,B):
    R,y = model(B)
    used,aux = CASES[name]
    p = used[0]
    data = {q:finite(R,y,q,q in used,q==p) for q in used+aux}
    assert gcd(*(a[0] for a in data.values())) == 16
    needs = set().union(*(factors(data[q][0]) for q in used)) - {2}
    for l in needs:
        assert any(o%l==0 and (N//o)%l for N,o,_ in data.values()),(name,l)
    N,o,A = data[p]
    L,H = tangent(R,y,p,o)
    path = [len(A)]
    for q in used[1:]:
        _,oq,T = data[q]
        g = gcd(o,oq)
        allowed = {(a%g,t) for a,t in T}
        A = {(a,t) for a,t in A if (a%g,t) in allowed}
        path.append(len(A))
    assert not A
    print(name,'p',p,'ord',o,'(L,H)',(L,H),'sieve',path,
          'q:N/o', ' '.join(f'{q}:{m}/{d}' for q,(m,d,_) in data.items()), flush=True)


if __name__ == '__main__':
    rows = inputs(*sys.argv[1:])
    for name in CASES:
        verify(name, rows[name])
