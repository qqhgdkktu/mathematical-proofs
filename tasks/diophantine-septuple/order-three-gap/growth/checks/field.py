"""Elliptic descent over Q(sqrt(2)) for the genus 602 projection."""
from sage.all import AA, GF, QuadraticField, EllipticCurve, PolynomialRing, matrix, prod
from itertools import product
if not __debug__: raise RuntimeError("Enable assertions")
K=QuadraticField(2,'r')
r=K.gen()
roots=[r,2*r-2,-r-2]
E=EllipticCurve(K,[0,-sum(roots),0,sum(roots[i-1]*roots[i] for i in range(3)),-prod(roots)])
P=E(0,2)
assert K.class_number(proof=True)==1
assert all(K.primes_above(p)[0].residue_class_degree()==2 for p in (3,5))
assert len(K.primes_above(2))==1 and K.primes_above(2)[0].ramification_index()==2

def kum(x):
    V=[x-z for z in roots]
    if 0 in V:
        j=V.index(0)
        V[j]=prod(t for t in V if t)
    return V

def descend():
    units=[K(-1),r+1,r,K(3)]
    A=[prod(z**v for z,v in zip(units,w)) for w in product(range(2),repeat=4)]
    B=[(a,b,a*b) for a in A if a.valuation(K.primes_above(3)[0])==0 for b in A]
    assert len(B)==128
    for e in K.embeddings(AA):
        j=min(range(3),key=lambda j:e(roots[j]))
        B=[w for w in B if e(w[j])>0]
    assert len(B)==32
    print("After signs",len(B))
    tests=[r,1+r,K(-1),K(3),1+2*r,5+r,r+3,K(5)]
    for p in (3,2):
        v=K.primes_above(p)[0]
        def enc(w):return [int(K.hilbert_symbol(x,z,v)==-1) for x in w for z in tests]
        assert matrix(GF(2),[enc([z]) for z in tests]).rank()==(4 if p==2 else 2)
        xs=roots[:]
        if p==2:
            q=6*r-6
            assert prod(kum(q))==8*(78*r-109)
            assert (78*r-109-(1+r)**2).valuation(v)>4
            xs.extend([K(0),q])
        image=matrix(GF(2),[enc(kum(x)) for x in xs])
        assert image.rank()==(4 if p==2 else 2)
        B=[w for w in B if image.stack(matrix(GF(2),[enc(w)])).rank()==image.rank()]
        print("Prime, local dimension, survivors",p,image.rank(),len(B))
        assert len(B)==(8 if p==2 else 16)

def maps():
    T=PolynomialRing(K,'t')
    t=T.gen()
    V=4*t*(t-1)*(t+2)
    D=t*t+2
    g=D**4-2*V**2
    assert g==t**8-24*t**6-64*t**5+120*t**4+128*t**3-96*t*t+16
    assert g.gcd(g.derivative()).degree()==0
    assert (D-2*(t+2))**2==D**2-V
    assert (D-2*t*(t+2))**2==D**2+2*V
    F=D**2+r*V
    assert F.discriminant()==589824
    L=PolynomialRing(T,'y')
    y=L.gen()
    x=(2*y+2*t*t+4*r*t+4*r-4)/4
    Y=x*(t+r)-2
    assert (Y**2-prod(x-z for z in roots))%(y**2-F)==0
    assert [int(g(i))%5 for i in range(5)]==[1,1,3,1,3]
    assert E.discriminant().valuation(K.primes_above(5)[0])==0
    Z=10*P
    assert not Z.is_zero()
    v=K.primes_above(5)[0]
    u=-Z[0]/Z[1]
    assert Z[0].valuation(v)==-2 and (u/5-4-r).valuation(v)>=1
    print("10P: v5(x) = -2, (-x/y)/5 = 4 + sqrt(2) modulo 5")
if __name__=="__main__":
    descend()
    maps()
    print("PASS")
