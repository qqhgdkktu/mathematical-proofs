"""Interval certificate for coherent sums of active critical triples.
Run with standard Python, numpy and python-flint. No solver or external data.
"""
import itertools as it
import time
from functools import reduce, lru_cache
from fractions import Fraction as Fr
from verify import (R, Mat, T, mat, arr, eye, cat, flat, check, normed, pd, phi,
                    a, z, v, L, F, rho, K, left, right, e, s, m, r, p, r2, p2,
                    num, np, simple)

if not __debug__:
    raise RuntimeError("Enable assertions")
start = time.monotonic()


def log(*args):
    print(*args, "sec", round(time.monotonic()-start, 2), flush=True)


def diag(d):
    return mat(np.diag(d))


def invsqrt(A):
    if A.nrows() == 1:
        return Mat([[1/A[0, 0].sqrt()]])
    assert A.nrows() == 2 and pd(A)
    d = A.det().sqrt()
    return (A[0, 0]+A[1, 1]+2*d).sqrt()*(A+d*eye(2)).inv()


def maps(x):
    c = phi(x*T(a))
    d = 2*phi(F*x*T(a))-c*L-L*c
    b = phi(v*T(x))-T(c)*L-L*T(c)
    return c, d, b


def families(V):
    return [cat([flat(x) for x in group]) for group in zip(*(maps(t) for t in V))]


# Four multiplicity spaces for S3 and computational parity. Use a single
# copy of the standard representation for each small block.
spaces = [[e[0], s], [m], [r], [p]]
full = [e[0], s, m, r, p, r2, p2]
N = cat(full)
Delta = K-2*T(F)*F
A = T(N)*Delta*N
check(T(N)*N-eye(7))
check(T(a)*N)
check(Delta*a)
assert pd(A-R('.06')*eye(7))
C, D, E = families(full)
Ct = cat([flat(T(maps(t)[0])) for t in full])
for g in (C, D, E):
    check(T(flat(eye(8)))*g)


def large():
    # Right and left inverse metrics, in the unscaled coordinates.
    g = R('.74')
    G = T(C)*right.solve(C)
    B = T(D)*right.solve(D)+T(E)*left.solve(E)
    P = T(C)*right.solve(D)
    Q = T(Ct)*left.solve(E)
    assert pd(g*eye(7)-G)
    assert pd(R('1.89')*A-B)
    # P = C* R^{-1} D, Q = Ct* L^{-1} E. No inverse of Delta needed.
    assert pd(R('.01')*A-T(P)*P)
    assert pd(R('.0064')*A-T(Q)*Q)
    k = 4
    b = 2*g**k
    d = R('1.89')*g**(k-1)+(k-1)*g**(k-2)*R('.0164')
    c = R(2*k).sqrt()*R('.10')*g**(k-1)
    assert pd(R('.86')*eye(2)-Mat([[b, c], [c, d]]))
    assert 4*g < 3 and 5*g*g < 4
    log("PASS k >= 4, operator bound 0.86")


def single():
    # The null r coordinate is v. Its cross term vanishes by stationarity.
    H = left+right
    even = e[3]+e[5]+e[6]
    for sign, xs in [(1, [e[2]-e[1], e[4]-e[1], e[7]-z*e[1],
                           even+(2-z)*e[0]]),
                     (-1, [even-(2+z)*e[0]])]:
        X = cat(xs)
        Y = T(N)*X
        M = cat([(D+sign*E)*Y, C])
        Z = T(X)*(Delta-R('.001')*eye(8))*X
        P = T(N)*v
        Q = eye(7)/2+P*T(P)
        b = len(xs)
        t = mat(np.block([[arr(Z), np.zeros((b,7),int)],
                          [np.zeros((7,b),int), arr(Q)]]))
        assert pd(t-T(M)*H.solve(M))
        check(T(P)*T(C)*H.solve((D+sign*E)*Y))
    log("PASS single critical triple, normal coefficient 0.001")


def rotation():
    # Two positive 2 by 2 blocks and two standard representations.
    u = []
    vals = []
    for i, j, k, w in [(0, 3, 5, 6), (7, 1, 2, 4)]:
        x, y = rho[i,i], rho[j,j]+2*rho[j,k]
        b = rho[i,j]
        assert b > 0
        for sign in (-1, 1):
            t = (x+y+sign*((x-y)**2+12*b*b).sqrt())/2
            u.append(normed(3*b*e[i]+(t-x)*(e[j]+e[k]+e[w])))
            vals.append(t)
        u.extend([normed(e[j]-e[k]), normed(e[j]+e[k]-2*e[w])])
        vals.extend([rho[j,j]-rho[j,k]]*2)
    U = cat(u)
    check(T(U)*U-eye(8))
    check(T(U)*rho*U-diag(vals))
    assert min(vals) > R('.019')
    return U, vals


U, vals = rotation()
shares = [[83, 22], [28], [24], [27]]
prices = [86, 63, 46]


def local_rows(t):
    xs = spaces[t]
    ys = spaces[t ^ 1]
    Y = cat(ys)
    V = invsqrt(T(Y)*Delta*Y)
    check(T(V)*T(Y)*Delta*Y*V-eye(len(ys)))
    def coords(y, j):
        return cat([flat(T(U)*maps(x)[j]*U) for x in y])
    Z = [coords(xs, 0), coords(ys, 1)*V, coords(ys, 2)*V,
         cat([flat(T(U)*T(maps(x)[0])*U) for x in xs])]
    # The rows omitted from the Kronecker expansion have certified tiny
    # entries. A separate 1e-20 reserve in the final test covers all of them.
    R0 = np.hstack([arr(g) for g in Z])
    cut = [i for i in range(64) if all(abs(w)<R("1e-35") for w in R0[i])]
    keep = [i for i in range(64) if i not in cut]
    assert all(abs(w)<100 for w in R0.ravel())
    return ([arr(g)[keep] for g in Z], np.array([vals[i//8] for i in keep]),
            np.array([vals[i%8] for i in keep]))


rows = [local_rows(i) for i in range(4)]


def kron_all(xs):
    return reduce(np.kron, xs)


def system(word):
    k = len(word)
    def product(kind, pos=-1):
        return kron_all([rows[t][0][kind if pos == i else (3 if kind==2 else 0)]
                         for i,t in enumerate(word)])
    X = product(0)*R(2).sqrt()
    Z = np.hstack([product(1,i) for i in range(k)])
    B = np.hstack([product(2,i) for i in range(k)])
    # Columns (r/sqrt(2), z_1,...,z_k, conjugate(w'_1),...,conjugate(w'_k)).
    M = np.hstack([X,Z,B])
    n = M.shape[1]
    assert n <= 40
    lam = kron_all([rows[t][1] for t in word])
    mu = kron_all([rows[t][2] for t in word])
    assert len(lam) == M.shape[0] == len(mu)
    a0 = np.concatenate([kron_all([np.array(shares[t^1],int) if i==j
                                   else np.ones(len(spaces[t]),int)
                                   for j,t in enumerate(word)]) for i in range(k)])
    assert len(a0) == Z.shape[1] == B.shape[1]
    d = np.r_[np.full(X.shape[1],100),a0,100-a0]
    assert len(d)==n and np.all(d>0)
    weights = np.repeat(prices, [X.shape[1],len(a0),len(a0)])
    # Gram sums. Row-to-row mixing never occurs in the eigenbasis of rho.
    T0 = T(mat(M))
    @lru_cache(None)
    def gram(t):
        u = num(t)
        factors = [1/den for den in ((1+u)*lam+(1-u)*mu)]
        return T0*mat(M*np.array(factors,dtype=object)[:,None])
    def test(t, pivot):
        x, y = num(t), num(pivot)
        def tangent(x,y):
            return 1/(1-y)+(x-y)/(1-y)**2
        f = [tangent(x,y)-1, tangent(-x,-y)-1]
        bound = [R(int(v))/100*(R('.99')+R(int(b))/100*f[int(j>=n-len(a0))])
                 for j,(v,b) in enumerate(zip(d,weights,strict=True))]
        return pd(diag(bound)-gram(t)-R("1e-20")*eye(n))
    leaves=[]
    def visit(a,b,i):
        assert i<15
        h=(a+b)/2
        pivot=b if a==-1 else (a if b==1 else h)
        if test(a,pivot) and test(b,pivot):
            leaves.append((a,b))
        else:
            visit(a,h,i+1)
            visit(h,b,i+1)
    visit(Fr(-1),Fr(0),0)
    visit(Fr(0),Fr(1),0)
    assert leaves[0][0]==-1 and leaves[-1][1]==1
    assert all(a[1]==b[0] for a,b in zip(leaves,leaves[1:]))
    log("word", ''.join(map(str,word)), "columns", n, "rows", len(lam),
        "leaves", len(leaves), *[str(b) for _,b in leaves])
    return len(leaves),n


if __name__ == '__main__':
    simple()
    single()
    large()
    for k in (2,3):
        data = [system(t) for t in it.combinations_with_replacement(range(4),k)]
        assert len(data)==(10 if k==2 else 20)
        log("PASS", k, "critical triples", len(data), "types",
            sum(b for b,_ in data), "closed intervals, largest matrix",max(n for _,n in data))
    log("ALL PASS")
