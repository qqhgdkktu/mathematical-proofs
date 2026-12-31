"""Case (4,7) of the genus-387 boundary. SageMath 10.10, Python syntax."""
from sage.all import AA, GF, QQ, ZZ, NumberField, PolynomialRing, matrix, vector
if not __debug__:
    raise RuntimeError("Enable assertions")
T = PolynomialRing(QQ, "x")
x = T.gen()
f = 3*x**8 + 16*x**7 + 24*x**6 - 22*x**4 - 16*x**3 - 8*x**2 - 1
g = x**8 + 8*x**7 + 16*x**6 + 8*x**5 + 26*x**4 - 8*x**3 - 8*x**2 - 8*x - 3

def split():
    assert 3*f((x+1/x)/2)*(16*x**4)**2 == -3*g*g.reverse()
    assert g.resultant(g.reverse()) == 2**54
    def pairs(d, q):
        squares = {i*i % q for i in range(q)}
        def ok(u, v):
            return d*u % q in squares and -3*d*v % q in squares
        p = 2 if q % 2 == 0 else 3
        out = set()
        for i in range(q):
            a, b = map(int,(g(i),g.reverse()(i)))
            if ok(a,b):
                out.add((i % p, 1))
            if i % p == 0 and ok(b,a):
                out.add((1, 0))
        return out
    rows = {d:pairs(d,2**11) for d in (1,-1,2,-2,3,-3,6,-6)}
    print("Primitive residue pairs mod 2 surviving mod 2048", rows)
    assert {d for d in rows if rows[d]} == {1,-3}
    assert pairs(1,3**2) == {(1,0)}
    print("Class 1 forces a pole at 3")

def local_divisor(a,b,g=g):
    h = x*x+a*x+b
    assert not h.discriminant().is_padic_square(2)
    u,v = (g % h).list()
    n = ZZ(u*u-a*u*v+b*v*v)
    tr = ZZ(2*u-a*v)
    assert QQ(n).is_padic_square(2)
    e = n.valuation(2)//2
    unit = n//2**(2*e)
    roots = [0]
    for k in range(1,33):
        roots = [j for i in roots for j in (i,i+2**(k-1)) if (j*j-unit)%2**k==0]
        if k < 3:
            continue
        for w in roots:
            value = tr+2**(e+1)*w
            if value and value.valuation(2)+3 <= e+k and QQ(value).is_padic_square(2):
                print("Quadratic, trace, norm, odd root, precision",h,tr,n,w,k)
                return h
    raise AssertionError("insufficient precision")

def rank():
    assert g.is_irreducible() and g.discriminant() == 2**44*73*269
    K = NumberField(g,'t')
    t = K.gen()
    assert K.class_number(proof=True)==1
    V = K.primes_above(2)
    assert len(V)==1 and V[0].ramification_index()==8
    U = K.S_unit_group(S=V,proof=True).gens_values()
    assert len(U)==7
    B = GF(2)
    emb = sorted(K.embeddings(AA),key=lambda j:j(t))
    assert len(emb)==4
    sig = matrix(B,[[int(j(z)<0) for j in emb] for z in U])
    real = matrix(B,[[1,1,1,1],[0,0,1,1]])
    norm = matrix(B,[[int(z.norm()<0),int(z.norm().valuation(2)%2)] for z in U])
    A = norm.augment(sig*real.right_kernel_matrix().transpose())
    assert A.rank()==2
    assert g(-QQ(1)/10).is_padic_square(2)
    h1,h2 = local_divisor(-8,-7),local_divisor(-6,1)
    data = [K(-1),K(2),K(5),-QQ(1)/10-t,h1(t),h2(t)]
    tests = [K(-1),K(2),K(5)]+[t**i+j for i in range(1,5) for j in range(-4,5)]+list(U)
    def rows(L):
        return matrix(B,[[int(K.hilbert_symbol(z,h,V[0])==-1) for h in tests] for z in L])
    M = rows(data)
    D = A.augment(rows(U)*M.right_kernel_matrix().transpose())
    print("S-unit, norm and real, local, joint ranks",len(U),A.rank(),M.rank(),D.rank())
    assert M.rank()==5 and D.rank()==4

def tangent():
    assert g.discriminant()%3 and g%(x*x+1)==16
    c = [ZZ(1)]
    for k in range(1,63):
        u = (int(g[8-k]) if k<=8 else 0)-sum(c[i]*c[k-i] for i in range(1,k))
        c.append(ZZ(5*u%9))
    for a,m in ((13,0),(3,2),(16,2),(29,2)):
        n = a+2*m
        def col(j):
            u = -sum(c[k]*x**(j+4-k) for k in range(j+5))
            y = 4+(g-16)/8
            r = (u+x**j*y)%((x*x+1)**m)
            return [c[j+4+k] for k in range(1,a)]+[ZZ(r[k]%9) for k in range(2*m)]
        M = matrix(ZZ,[col(j) for j in range(n-3)]).transpose()
        ker = M.change_ring(GF(3)).right_kernel()
        assert ker.dimension()==1
        v = ker.basis()[0].change_ring(ZZ)
        assert v[-1]
        N = M.matrix_from_rows([k for k in range(n-1) if k!=a-2])
        H = N.change_ring(GF(3))
        B = H.augment(((N*v)/3).change_ring(GF(3)))
        print("a,m,n,ranks",a,m,n,H.rank(),B.rank())
        assert H.rank()==n-4 and B.rank()==n-3

if __name__=="__main__":
    split()
    rank()
    tangent()
    print("PASS")
