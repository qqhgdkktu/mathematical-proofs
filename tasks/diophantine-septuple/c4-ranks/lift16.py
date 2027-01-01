"""Addendum to verify.py. Run both in a SageMath Python environment."""
from verify import (ROOT, rows, model, sel, sign_at, testdata)
from sage.all import GF, ZZ, QQ, Qp, PolynomialRing, matrix, prod, proof
import json

if not __debug__:
    raise RuntimeError("Enable assertions")
proof.all(True)


def auxiliary(e, places, a, b):
    obj = json.loads((ROOT / f"aux{a}.json").read_text())
    h = (e[2] - e[1]).sqrt()
    n = (-e[1]).sqrt()
    assert obj['a'] == a and obj['b'] == b
    assert set(map(int, obj['seeds'])) == set(places[1:])
    epsilon = -1 if a == 54970 else 1
    assert obj["L"] == [[-1, 0, h], [0, epsilon, n]]
    # On D_(a,1,a), U1^2-h^2 Z^2 = a U2^2 and U1^2-n^2 Z^2 = a U0^2.
    # At infinity take U0=1, U1=sqrt(a+n^2), U2=sqrt((a-e2)/a).
    assert a > 0 and b > 0 and n > h > 0
    hits = []
    for p in places[1:]:
        K = Qp(p, prec=180)
        z,t,u = [K(QQ(w)) for w in obj['seeds'][str(p)]]
        x = a*z*z
        assert z and x
        def root(c, key):
            assert c and c.precision_relative() >= 12 and c.is_square()
            q = c.sqrt()
            if (q-key).valuation() < key.valuation()+4:
                q = -q
            assert q.valuation() == key.valuation() and (q-key).valuation() >= key.valuation()+4
            return q
        y = root(x-e[1], t)
        v = root((x-e[2])/a, u)
        assert y*y-n*n == a*z*z and y*y-h*h == a*v*v
        signs = [sign_at((h-r)*(n+epsilon*r), ZZ(b), p) for r in (y,-y)]
        assert signs[0] == signs[1]
        if signs[0] < 0:
            hits.append(p)
    print('Auxiliary pair',a,b,'negative local signs',hits)
    assert hits == ([23] if a==54970 else [2,5,23])
    return [a,1,a]


def main():
    e, f = (model(rows[2], iso) for iso in (False,True))
    S,dim,T,vec = sel(e)
    R,dim_f,Tf,enc = sel(f)
    assert dim == 6 and dim_f == 4
    # Check the normalized 2-isogeny, with kernel at x=e1.
    W = PolynomialRing(QQ,'w').gen()
    A = 2*e[1]-e[0]-e[2]
    B = (e[1]-e[0])*(e[1]-e[2])
    phi = W + A + B/W
    assert prod(phi-z for z in f) == W*(W**2+A*W+B)*(1-B/W**2)**2
    assert all((z-e[1])+A+B/(z-e[1]) == f[0] == 0 for z in (e[0],e[2]))
    # The two 4-covers of E have zero cross-pairings with the doubles.
    d,b,ab = testdata('third',e,S,vec,rows[2],False)
    bb,dd,ba = testdata('third-reverse',e,S,vec,rows[2],False)
    D = [54970,1361,74814170]
    B0 = [61081,61081,1]
    assert d == dd == vec(D) and b == bb == vec(B0) and ab == ba == 0
    u = auxiliary(e,S,54970,53)
    v = auxiliary(e,S,53,54970)
    assert matrix(GF(2),T+[d,b,vec(u),vec(v)]).rank() == 6
    # E[2] -> F[2] sends T0,T2 to T0' and T1 to zero.
    def image(t):
        return enc([1,t[1],t[1]])
    assert image(u).is_zero() and image(v).is_zero()
    assert matrix(GF(2),Tf+[image(D),image(B0)]).rank() == 4
    print("E: two further Selmer classes give a nonsingular 2 by 2 pairing.")
    print("F: the two images span Sel2 modulo torsion.")
    print("By the argument in the paper, Sel16(F) maps onto Sel2(F). Rank remains in [0,2].")


if __name__ == '__main__':
    main()
