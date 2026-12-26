"""Independent exact arithmetic checks for fourier.md. Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, gcd, isqrt, prod


def constants():
    # Bound 1/sqrt(2) by rationals and compare the squared inequalities.
    lo, hi = Q(707106, 10**6), Q(707107, 10**6)
    assert 2*lo**2 < 1 < 2*hi**2
    for n, thresholds in [(4, (256, 256, 256)), (5, (636, 694, 750)),
                          (6, (4212, 4336, 4459))]:
        sizes = Counter((s.bit_count()-1)//2 for s in range(1, 2**n))
        a, b, c = [sizes[g] for g in range(3)]
        assert all(sizes[g] == comb(n, 2*g+1)+comb(n, 2*g+2) for g in range(3))
        const = (a*Q(9,8)+(b+c)*Q(33,64))/2**(n-1)
        if n == 6:
            assert const == Q(1449,1024) and (b*hi+c)/32 < 1
        for e, h in enumerate(thresholds):
            gap = Q(h, 2**n)-const-e
            assert h >= 256 and gap > 0 and gap**2 > h*((b*hi+c)/2**(n-1))**2
            if h > 256:
                # These are the least integers from this particular inequality.
                smaller = Q(h-1, 2**n)-const-e
                assert smaller**2 < (h-1)*((b*lo+c)/2**(n-1))**2
        print("roots", n, "genera", (a,b,c), "constant", const, "thresholds", thresholds)
    assert (Q(4222,64)-Q(3,2))**2 > 4222*((35*hi+7)/32)**2
    assert 2*17*factorial(16) <= 2**54
    assert 18**4 <= 2**31 and 19**4 < 4*18**4  # induction for (m+2)^4 <= 2^(2m-1)
    for g in (1, 2):
        for d in range(9, 260):
            m = 2*d-g
            cols = list(range(d+1))+list(range(d-g))
            a = sum(range(m))-sum(cols)
            assert len(cols) == m+1 and 4*a == m*m-2*m-g*(g+2)
            assert 2*(m+1)*factorial(m) <= 2**a
            assert (g+1)**2-g*(g+2) == 1
    assert 4460-1 == 4459 and 4460//2-1 >= 750
    assert 63+6*31 == 249 and 63+4*31+2*15 == 217


def character(s, mask):
    return (-1)**((s & mask).bit_count())


def transform():
    for n in (4, 5, 6):
        # Treat these integers as mock logarithms. A real-place weight is included.
        weights = [(s**3+11*s+7) % 29 for s in range(2**n)]
        weights[0] += 97
        total = sum(weights)
        coeffs = [sum(w for s,w in enumerate(weights) if character(s,mask) == 1)
                  for mask in range(1, 2**n)]
        for s, w in enumerate(weights):
            assert 2**n*w == total+sum(character(s,mask)*(2*v-total)
                                       for mask,v in enumerate(coeffs, 1))
    print("character inversion checked on 4, 5, 6 roots")


def rank(rows, p):
    pivots = {}
    for row in rows:
        a = [v % p for v in row]
        for j in sorted(pivots):
            if a[j]:
                a = [(x-a[j]*y) % p for x,y in zip(a, pivots[j])]
        j = next((i for i,v in enumerate(a) if v), None)
        if j is not None:
            pivots[j] = [(x*pow(a[j], -1, p)) % p for x in a]
    return len(pivots)


def sqrt_series(slopes, order, p, sign):
    # Recover the series from the square identity, without binomial coefficients.
    f = [1]
    for b in slopes:
        f = [(u+4*b*v) % p for u,v in zip(f+[0], [0]+f)]
    y = [sign]
    for j in range(1, order):
        cross = sum(y[k]*y[j-k] for k in range(1,j))
        y.append(((f[j] if j < len(f) else 0)-cross)*pow(2*sign, -1, p) % p)
    return y


def jet_status(p, slopes, sign, d, ordinate):
    g = (len(slopes)-1)//2
    m = 2*d-g
    y = sqrt_series(slopes, m, p, sign)
    rows = [[int(i == j) for j in range(d+1)] +
            [y[i-j] if i >= j else 0 for j in range(d-g)] for i in range(m)]
    eval_row = [1]*(d+1)+[ordinate]*(d-g)  # P above x=1
    r = rank(rows, p)
    assert m-1 <= r <= m
    if r < m:
        assert g == 2 and rank(rows+[eval_row], p) == m
        return "C"  # canonical system
    return "G" if rank(rows+[eval_row], p) == m+1 else "B"  # good or base point


def jets():
    counts = Counter()
    for p in (13, 17):
        roots = {y*y % p:y for y in range((p+1)//2)}
        available = [b for b in range(1,p) if (1+4*b) % p in roots]
        for n in (3,4,5,6):
            g = (n-1)//2
            for b in combinations(available,n):
                y = prod(roots[(1+4*x) % p] for x in b) % p
                assert (y*y-prod(1+4*x for x in b)) % p == 0
                for sign in (-1,1):
                    pattern = "".join(jet_status(p,b,sign,d,y) for d in range(4,11))
                    assert all("G" in pattern[i:i+g+1] for i in range(len(pattern)-g))
                    counts["windows"] += len(pattern)-g
                    counts["branch"] += int(y == 0)
                    counts["canonical"] += int("C" in pattern)
                    counts["base"] += int("B" in pattern)
                    counts["double base"] += int("BB" in pattern)
    assert all(counts[k] > 0 for k in ("branch", "canonical", "base", "double base"))
    # Higher orders, both genera and a finite branch point.
    for p, b in [(1009, (-3,-8,-15,-24,-35,1)), (1013, (-3,-8,-15,-24,-35,-48))]:
        for n in (3,4,5,6):
            g = (n-1)//2
            slopes = tuple(x*pow(4,-1,p) % p for x in b[:n])
            # Use positive squares at x=1 by reversing the signs above.
            slopes = tuple(-x % p for x in slopes)
            y = prod(range(2, n+2)) if n < 6 or b[5] != 1 else 0
            assert (y*y-prod(1+4*x for x in slopes)) % p == 0
            for sign in (-1,1):
                assert "G" in [jet_status(p,slopes,sign,d,y) for d in range(16,17+g)]
    print("finite-field jet tests", dict(counts))


def det(matrix):
    # Fraction-free elimination with exact divisions.
    a = [row[:] for row in matrix]
    prev = sign = 1
    for j in range(len(a)-1):
        pivot = next((i for i in range(j,len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            sign *= -1
            a[pivot], a[j] = a[j], a[pivot]
        for i in range(j+1,len(a)):
            for k in range(j+1,len(a)):
                num = a[i][k]*a[j][j]-a[i][j]*a[j][k]
                assert num % prev == 0
                a[i][k] = num//prev
        prev = a[j][j]
    return sign*a[-1][-1]


def local_sections():
    # Build rational points, with both signs of A and an odd denominator R.
    R = 11
    for e in (1, 2, 5):
        exps = {2:e, 3:2, 5:3, 7:1}
        labels = {2:45, 3:10, 5:53, 7:6}
        X = []
        for i in range(6):
            x = R*character(labels[2], 1<<i)+2**(e+1)
            M = 2**(e+2)
            for p in (3,5,7):
                m = p**exps[p]
                x += M*((R*character(labels[p],1<<i)-x)*pow(M,-1,m) % m)
                M *= m
            X.append(x+M*(i+1))
        modulus = prod(p**u for p,u in exps.items())
        for A in (modulus,-modulus):
            b = [(x*x-R*R)//(4*A) for x in X]
            assert gcd(*b) == 1 and len(set(b)) == 6 and all(b)
            assert all(x*x == R*R+4*A*v for x,v in zip(X,b))
            for p,mask in labels.items():
                m = p**14
                w = A*pow(R,-2,m) % m
                for i,(x,v) in enumerate(zip(X,b)):
                    s = character(mask,1<<i)
                    assert (x-s*R) % (4 if p==2 else p) == 0
                    y = 1+sum(2*(-1)**(j-1)*(comb(2*j-2,j-1)//j)*pow(v*w,j,m)
                              for j in range(1,14))
                    assert (x-s*R*y) % m == 0
            for n in (3,4,5,6):
                g = (n-1)//2
                d = 10
                m = 2*d-g
                f = [1]
                for v in b[:n]:
                    f = [u+4*v*r for u,r in zip(f+[0],[0]+f)]
                y = [1]
                for j in range(1,m):
                    u = (f[j] if j < len(f) else 0)-sum(y[k]*y[j-k] for k in range(1,j))
                    assert u % 2 == 0
                    y.append(u//2)
                for s in (-1,1):
                    rows = [[int(i == j) for j in range(d+1)] +
                            [s*y[i-j] if i >= j else 0 for j in range(d-g)] for i in range(m)]
                    cols = list(range(d+1))+list(range(d-g))
                    real = [A**j*R**(2*d-2*j) for j in range(d+1)]
                    real += [A**j*prod(X[:n])*R**(2*d-2*j-n) for j in range(d-g)]
                    val = det(rows+[real])
                    U = prod(p**exps[p] for p,mask in labels.items()
                             if character(mask,2**n-1) == s)
                    assert val and val % U**m == 0
                    a = m*(m-1)//2-sum(cols)
                    for i,j in enumerate(cols):
                        minor = det([r[:i]+r[i+1:] for r in rows])
                        assert abs(minor) <= factorial(m)*(24*max(map(abs,b)))**(a+j)
    print("integral minors, section values and local signs checked for both signs of A")


def height(x):
    return max(abs(x.numerator), x.denominator)


def is_square(x):
    return x >= 0 and isqrt(x.numerator)**2 == x.numerator and isqrt(x.denominator)**2 == x.denominator


def translations():
    # Use two exact sextuples. Each of the six entries in turn plays z for a
    # five-element base. No simultaneous seventh element is assumed.
    for expected, line in [
        (0,"-189/4 -3213/676 -32/9 -5/4 -665/1521 -5/36"),
        (1,"-6713/4820 -12404587884/9588301885 -9747036/8089165 "
           "283285860/1002165649 3431235/6471332 4820/6713")]:
        original = tuple(map(Q,line.split()))
        assert all(is_square(1+x*y) for x,y in combinations(original,2))
        assert sum(1+x*y == 0 for x,y in combinations(original,2)) == expected
        for z in original:
            base = [x for x in original if x != z]
            T = max(2,*map(height,base))
            for centre in [Q(0),*base]:
                xs = [x for x in base if x != centre and 1+x*centre]
                slopes = [x/(1+x*centre) for x in xs]
                assert len(set(slopes)) == len(xs)
                for x,slope in zip(xs,slopes):
                    v = 1+slope*(z-centre)
                    assert v == (1+x*z)/(1+x*centre) and is_square(v)
                den = prod(abs(x.denominator*centre.denominator+x.numerator*centre.numerator)
                           for x in xs)
                c = gcd(*(int(den*x) for x in slopes))
                b = [den*x/c for x in slopes]
                w = c*(z-centre)/(4*den)
                assert all(x.denominator == 1 for x in b)
                assert gcd(*(int(x) for x in b)) == 1 and isqrt(w.denominator)**2 == w.denominator
                K = (128*T**6)**(2 if centre else 1)
                assert K >= 64*(1+max(map(abs,b))) and height(z) <= K*height(w)
                D = c*prod(abs(centre.numerator*x.denominator-x.numerator*centre.denominator)
                           for x in [Q(0),*base] if x != centre)
                assert D <= K**2
    print("translated square identities checked, including the case of one zero pair")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that verification assertions are enabled.")
    constants()
    transform()
    jets()
    local_sections()
    translations()
