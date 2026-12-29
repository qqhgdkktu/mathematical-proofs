"""Exact finite checks for the half-angle argument. Python 3.10+; use assertions."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Run without -O")


def nrm(h):
    a, b = h
    return a*a + b*b


def bar(h):
    return h[0], -h[1]


def neg(h):
    return -h[0], -h[1]


def mul(h, j):
    a, b = h
    c, d = j
    return a*c - b*d, a*d + b*c


def dot(h, j):
    return h[0]*j[0] + h[1]*j[1]


def red(a, p):
    return a[0] % p, a[1] % p


def chi(x, p):
    t = pow(x % p, (p-1)//2, p)
    return -1 if t == p-1 else t


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def square(x):
    return x >= 0 and isqrt(x)**2 == x


def dy(x):
    assert x
    while x % 4 == 0:
        x //= 4
    return x % 8 == 1


def spin_table(h):
    # U = (u+iv)/(u-iv). Use every primitive class in P^1(F7).
    tab = {}
    a, b = h
    assert chi(nrm(h), 7) == 1 and chi(a, 7) != -1
    for u, v in [(1,t) for t in range(7)] + [(0,1)]:
        c, s, t = u*u-v*v, 2*u*v, u*u+v*v
        ell = a*c-b*s
        r = a*(c*c-s*s)-2*b*c*s
        if chi(r, 7) == -1:
            continue
        if s % 7 == 0:
            z = chi(2*c, 7)
        else:
            assert (ell*ell-a*r-nrm(h)*s*s) % 7 == 0
            bits = {chi(ell+w,7) for w in range(7) if (w*w-a*r)%7 == 0}
            assert len(bits) == 1 and 0 not in bits
            z, = bits
        j = pow(t,-1,7)
        U = c*j%7, s*j%7
        assert U not in tab
        tab[U] = z
    assert all(tab[red(neg(u),7)] == -s for u,s in tab.items())
    return tab


def check_spin():
    a, b, d = (1,0), (0,1), (0,-1)
    for h in (a,b,d):
        T = spin_table(h)
        assert len(T) == 6
        print("positive lifts at 7", h, sorted(u for u in T if T[u]==1))
    for h, j, k in ((d,b,a), (a,b,b)):
        # h,j stand for the first two reference edges, k for -h bar(j).
        assert k == neg(mul(h,bar(j)))
        t, w, v = map(spin_table, (h,j,k))
        all_lifts = []
        for x, y in product(t, w):
            z = red(mul((0,1),mul(x,bar(y))), 7)
            if z in v:
                all_lifts.append((t[x],w[y],v[z]))
        # In particular using only the unsigned residue tests would not suffice.
        assert len(all_lifts) == 28 and all(aa*bb*cc==-1 for aa,bb,cc in all_lifts)
        print("signed triple",h,j,k,len(all_lifts),"all negative")
    # Genuine global solution over a nontrivial common quadratic field.
    # H3 has the required minus sign, but H2 is in a different residue class.
    h, j = (1089,53900), (490000,-10439)
    k = neg(mul(h,bar(j)))
    D = nrm(j)
    assert D == 75629*3176149
    assert all(prime(p) and chi(p,7)==1 for p in (75629,3176149))
    assert k[0] == 5390**2 and mul(h,j)[0] == 33110**2
    # U1=1, U2=bar(j)/sqrt(D), U3=i bar(U2). Verify Z2,Z3 exactly.
    numer = bar(j)
    third = mul((0,1),bar(numer))
    assert mul(j,mul(numer,numer)) == mul(bar(j),(D,0))
    assert mul(k,mul(third,third)) == mul(mul(h,j),(D,0))
    assert spin_table(h)[(1,0)] == 1
    for root, expected in ((2,1),(5,-1)):
        assert (root**2-D)%7 == 0
        U = red(mul(numer,(pow(root,-1,7),0)),7)
        V = red(mul((0,1),bar(U)),7)
        assert spin_table(j)[U] == spin_table(k)[V] == expected
        print("rational solution control, sqrt(D) mod 7",root,"signs",1,expected,expected)


def possible(h,p):
    return {red(mul(h,mul((u,v),(u,v))),p)
            for u,v in product(range(p),repeat=2) if (u*u+v*v-1)%p==0
            and chi(mul(h,mul((u,v),(u,v)))[0],p)==1}


def small(h, primes):
    # No classification of finite-field orbits. Check every possible nonzero J.
    for p in primes:
        assert prime(p) and p%4 == 3 and nrm(h)%p
        A = possible(h,p)
        for j in product(range(p),repeat=2):
            if j != (0,0):
                B = possible(j,p)
                assert any(chi(dot(x,y),p)==1 for x,y in product(A,B)), (h,j,p)
        print("all",p*p-1,"second labels at",p)


def check_primes():
    h, j = (49,40), (196,-349)
    k = neg(mul(h,bar(j)))
    assert k == (66**2,-24941)
    assert nrm(h)==4001 and nrm(j)==160217
    assert all(prime(p) and p%4==1 and chi(p,7)==1 for p in (4001,160217))
    assert mul(h,j)[0]==23564
    assert chi(nrm(j),4001) == chi(mul(h,j)[0],4001) == -1
    assert [red(v,7) for v in (h,j,k)] == [(0,5),(0,1),(2,0)]
    assert dot(h,j)%3 == 0 and k[1]%3
    # Pick a rational parameter at 2; exact denominators are odd squares.
    for t in range(2,80,2):
        u=(1-t*t,2*t)
        b=mul(h,mul(u,u))
        if dy(b[0]) and dy(dot(b,j)):
            print("2-adic parameter for first pair",t,b,dot(b,j))
            break
    else:
        raise AssertionError
    # Independent dyadic check for units i, with both signs of each class.
    for i, l in product((0,1),repeat=2):
        a,b = (mul(h,(0,1)) if i else h), (mul(j,(0,1)) if l else j)
        if i or l:
            assert all(any(e%8 not in (0,1,4) for e in
                           (s*a[0],t*b[0],s*t*dot(a,b))) for s,t in product((-1,1),repeat=2))
    small(h,(7,11,19,23))


def circle(z):
    T = Q(3635*(1-z*z)-2*328*z,1+z*z)
    W = Q(328*(1-z*z)+2*3635*z,1+z*z)
    assert T*T+W*W==13320809
    return T,W


def check_family():
    h=(33**2,11*4900)
    assert nrm(h)==(319*169)**2 and 319==11*29
    assert all(chi(p,7)==1 for p in (2,11,29,137,88873))
    assert [s for s in (1,2,29,58) if chi(s,11)==chi(2,11)]==[2,29]
    assert chi(2,137)==1 and chi(29,137)==chi(319,137)==-1
    assert 2*(53911+h[0])*53911 == 29*(1100*13)**2
    m,n=Q(35,36),Q(40,11)
    assert 14*m*n==Q(4900,99)
    assert (7*(n*n-m*m)-1)*396**2==13320809
    assert 396**2*(m*m+n*n)==25*88873 and prime(88873)
    modulus=2*3*5*11*137**2
    for i in [0,1,-1,2,17]:
        z=modulus*i
        T,W=circle(z)
        assert all((T.numerator-3635*T.denominator)%p==0 and T.denominator%p
                   for p in (2,3,5,11,137**2))
        d=T.denominator
        j=((9240*d)**2,-11*(T.numerator**2+(396*d)**2))
        k=neg(mul(h,bar(j)))
        assert k[0]==(770*T.numerator)**2
        assert nrm(j)%137==0 and nrm(j)%(137**2)
        assert nrm(j)%3 and nrm(j)%5 and nrm(j)%7
        assert j[1]%7 in (1,2,4) and h[0]%7==4
        v=mul((0,1),(1-32**2,64))
        y=mul(j,mul(v,v))
        assert dy(y[0]) and dy(dot(h,y))
        for p in (3,11):
            a=1 if p==3 else 11
            assert not (j[0]//a)%p and j[1]//a%p
            assert chi(-dot(h,j)//(a*a),p)==1
        if not i:
            assert nrm(j)==11**2*137*67057*26015609
            assert all(prime(p) and chi(p,7)==1 for p in (137,67057,26015609))
            print("family base",h,j,k,"norm",nrm(j))
    small(h,(7,19,23))


if __name__=="__main__":
    check_spin()
    check_primes()
    check_family()
    print("Finite checks passed. The unbounded arguments are in sign-ranks.pdf.")
