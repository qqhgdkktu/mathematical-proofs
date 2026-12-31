"""Descent. Candidate S-units are verified by support and independence."""
from setup13 import get,T,x
from sage.all import ZZ,QQ,GF,AA,NumberField,matrix,proof
from rank import encoder
proof.all(True)
z=x-1
q=z*z/2
def witnesses(f,c,p):
    def linear(a):
        assert f(a) and f(a).is_padic_square(p)
        return x-a
    def simple(g,r):
        assert g.is_monic() and g.is_squarefree() and f.gcd(g)==1
        e=(T(r)**2*f.inverse_mod(g)-1)%g
        assert all(t.valuation(2)>=3 for t in e)
        return g
    def check(g,r,m,n):
        def val(u):
            return min(2*a.valuation(2)+i for i,a in enumerate((u%g)(x+1)) if a)
        assert g.is_monic() and g.is_squarefree() and f.gcd(g)==1
        G=g(x+1)
        if G.degree()==2:assert G[1].valuation(2)>=1 and G[0].valuation(2)==1
        else:
            assert G.degree()==4 and G[3].valuation(2)>=1 and G[2].valuation(2)==1
            assert G[1].valuation(2)>=2 and G[0].valuation(2)==2
        assert val(f)==2*val(T(r))==m and val(f-T(r)**2)==n>m+4
        return g
    if p==3:
        assert c==65
        g=x*x-6*x-2
        assert g.change_ring(GF(3)).is_irreducible()
        r=(f%g)/9
        assert all(t.valuation(3)>=1 for t in (r-(1-x)**2)%g)
        return [T(3),linear(-7),linear(-5),g]
    assert p==2
    if c==65:
        return [T(2),T(5)]+[linear(a) for a in (0,-1,1,-2,-3,3)]+[
            simple(x*x+1,16*(1+2*x)),simple(x*x+x+1,1+2*x),simple(x*x+2*x-1,16*(x+2)),
            simple(z**4+4*z**3+2,16*(2*x**3+x**2+4*x+3)),
            simple(z**4-2*z**3+2*z*z+2,16*(x**3+x**2+x)),
            simple(z**4+4*z*z+2,16*(x**2-4*x-3))]
    assert c==4001
    return [T(-1),T(2),T(5)]+[linear(a) for a in (0,QQ(1)/2,1,3)]+[
        simple(x*x-x-1,2*x+1),check(x*x+1,32,20,25),check(x*x-2*x-1,32,20,25),
        check(z**4-6*z*z+4*z-4,z**14*(1+q+q*z),28,33),
        check(z**4+2*z*z+4*z+12,z**14*(1+3*q+q*z),28,33),
        check(z**4-4*z**3-6*z*z+4*z+4,z**16*(1+z+3*q+q*z),32,37),
        check(z**4-4*z**3+2*z*z+4*z-12,z**16*(1+q),32,37)]

def verify(c):
    B=GF(2)
    f=get(c)
    assert f.is_monic() and f.degree()==24 and f.is_irreducible()
    primes=[3,2] if c==65 else [2]
    disc=ZZ(f.discriminant()).factor(proof=True)
    assert all(p in primes or e==1 for p,e in disc)
    K=NumberField(f,'t')
    places={p:K.primes_above(p) for p in primes}
    S=sum(places.values(),[])
    # Only proposals. Verify that every principal fractional ideal is supported in S.
    U=list(K.S_unit_group(S=S,proof=False).gens_values())
    assert len(U)==sum(K.signature())+len(S)
    for u in U:
        I=K.ideal(1)
        for v in S:I*=v**u.valuation(v)
        assert I==K.ideal(u)
    emb=sorted(K.embeddings(AA),key=lambda s:s(K.gen()))
    def cond(a):
        n=a.norm()
        sig=[int(u(a)<0) for u in emb]
        return [int(n<0)]+[n.valuation(p) for p in primes]+[a+b for a,b in zip(sig[::2],sig[1::2])]
    A=matrix(B,[cond(u) for u in U])
    print(c,'disc',disc,'signature',K.signature(),'units',len(U),'initial rank',A.rank(),flush=True)
    for p,V in places.items():
        deg=sorted(v.ramification_index()*v.residue_class_degree() for v in V)
        assert all(d%2==0 for d in deg)
        enc=encoder(K,V,p)
        L=witnesses(f,c,p)
        M=matrix(B,[enc(h(K.gen())) for h in L])
        assert M.rank()==len(L)==(len(V)+12 if p==2 else len(V))
        G=matrix(B,[enc(a) for a in U])
        if p==2:
            assert A.augment(G).rank()==len(U)
            print('independence rank',len(U))
        A=A.augment(G*M.right_kernel_matrix().transpose())
        print('prime',p,'degrees',deg,'local basis',M.rank(),'joint rank',A.rank())
        print('witnesses',L)
    upper=len(U)-A.rank()-len(primes)
    assert upper=={65:7,4001:6}[c]
    print('rank at most',upper,flush=True)
if __name__=='__main__':
    for c in [65,4001]:verify(c)
    print("PASS")
