"""Finite verifications for Theorem 6.1. No search bound on the family."""
from certificates import chi


def plus(P, Q, p, a=-22, b=72):
    # y^2=x^3+a*x^2+b*x+c, with infinity represented by None.
    if P is None or Q is None:
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u:
        if (y + v) % p == 0:
            return None
        assert y == v
        slope = (3*x*x+2*a*x+b)*pow(2*y, -1, p)
    else:
        slope = (v-y)*pow(u-x, -1, p)
    X = (slope*slope-a-x-u) % p
    return X, (slope*(x-X)-y) % p


def check(P, eps):
    p = 73
    x, y = P
    S = x*pow(2, -1, p) % p
    t = (S-1)*pow(2, -1, p) % p
    assert chi(S, p) == 1
    A = -4*t*pow(t+1, -2, p) % p
    B = (1-2*t)*pow(t, -2, p) % p
    C = t*(t-4)*pow(S, -1, p) % p
    m = y*pow(x*(t+1), -1, p) % p
    assert (x,y,A,B,C) == [(35,7,5,17,8), (54,57,34,37,53)][eps]
    assert len({A,B,C,0}) == 4 and A*B*C % p == m*m % p
    assert all(chi(a+1,p) == 1 for a in (A,B,C))
    k, N = (1+A)%p, (1+m*m)%p
    K, L, J = 4*k*(m*m-A)%p, -4*A*k%p, (A-m*m)*pow(A,-1,p)%p
    assert (B-A)*(C-A)%p == k*k%p
    assert len({0, N, K*pow(N,-1,p)%p, L, J}) == 5
    assert -1 in [chi(a,p) for a in (-1,N,A)]
    # Independently enumerate in the z-line and reconstruct both U's.
    sq = {a*a%p for a in range(p)}
    Us = set()
    for v in range(p):
        z = v*v%p
        if not all(a%p in sq for a in (N-z, N*z-K, A*(z-J))):
            continue
        for V in range(p):
            if (V*V-z+L)%p:
                continue
            U = (V+v)**2*pow(4*A,-1,p)%p
            assert U and (A*(U-k)**2-U*z)%p == 0
            assert chi((U+B-A)*B,p) == -1
            Us.add(U)
    assert sorted(Us) == [[11,59,60,63],[17,31,42,56]][eps]
    H = (0,m)
    for i in range(3):
        H = plus(H,H,p,A+B+C,A*B+A*C+B*C)
        assert H is not None
    assert H[0] == [68,39][eps] and H[1] == 0
    print("epsilon",eps,"auxiliary",P,"products",(A,B,C),"U",sorted(Us),"8P",H)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    assert 257040**2 == 4050*4046*4032
    for p, n in [(29,18),(73,10)]:
        P = (4050%p,257040%p)
        Q = None
        for j in range(1,n+1):
            Q = plus(P,Q,p)
            assert (Q is None) == (j == n)
        print("P* order",p,n)
    check(P,0)
    check(plus(P,(4,0),73),1)
