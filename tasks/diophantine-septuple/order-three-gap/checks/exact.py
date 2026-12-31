"""Descent and the formal tangent at 2 on y^2=5F(A), branch (8,11).

Run with setup13.py, rank.py and their dependencies on the import path.
Use the separate ideal class certificate to establish odd class number.
No unverified output of PARI bnf enters these rank bounds.
"""
from sage.all import ZZ,QQ,GF,NumberField,PolynomialRing,AA,matrix,proof
from pathlib import Path
from ast import literal_eval
import setup13
if not __debug__: raise RuntimeError("Enable assertions")
proof.all(True)
T=PolynomialRing(QQ,'x')
x=T.gen()
fns={f[0]:f for f in [T(literal_eval(l[13:])) for l in Path(setup13.__file__).with_name('remaining.log').read_text().splitlines() if l.startswith('monic factor ')]}
assert list(fns)==[5,1]
from rank import encoder
B=GF(2)

def factors(F,K,b):
    # The ordinate h traces a divisor on the curve y^2=5F.
    h=4*(x-1)**3
    d=T([1066393439855275,101025722350161,688012076978725,1])
    G=(F-h*h/5)/5
    assert G.is_monic() and G.is_squarefree() and not G.gcd(F).degree() and d.is_monic()
    assert all(t.denominator()==1 for t in h.list()+d.list())
    D,r=G.quo_rem(d)
    precision=min(t.valuation(2) for t in r if t)
    s=max([0]+[-t.valuation(2) for t in D.inverse_mod(d) if t])
    assert precision>2*s
    vals=[d(b).valuation(v)/v.ramification_index() for v in K.primes_above(2)]
    print('factor','degree',d.degree(),'N',precision,'s',s,'normalized valuations',sorted(vals))
    assert all(w+2<precision-s for w in vals)
    return [d]

def basis(F,p):
    if p==5:
        g=x**3+4*x**2+x+1
        r=g.change_ring(GF(5))
        assert r.is_irreducible()
        a=(F%g)/5
        assert all(t.valuation(5)>=0 for t in a)
        assert pow(a.change_ring(GF(5)),62,r)==1
        return [T(5),T(2),g]
    if p==3:
        L=[x**3-x**2+x+1,x**3+x**2-1,x**2-9*x-5]
        for g in L:
            r=g.change_ring(GF(3))
            assert r.is_irreducible()
            A=(5*F)%g
            w=min(t.valuation(3)for t in A if t)
            assert w%2==0 and pow((A/3**w).change_ring(GF(3)),(3**r.degree()-1)//2,r)==1
        return [T(3),T(2)]+L
    assert p==2 and (5*F(QQ(1)/2)).is_padic_square(2)
    return [T(-1),T(2),T(5),x-QQ(1)/2]

cert=[([12, -4, 2, 4, 1], 2, 2, 1, [1, 3, 0], 12, 17),
 ([6, 0, -2, 1], 3, 1, 1, [1, 1, 0, 0], 18, 27),
 ([2, -2, -4, 4, 1], 4, 1, 1, [1, 1, 1, 0, 0], 30, 39),
 ([2, 4, -2, 8, 1], 4, 1, 1, [1, 1, 0, 1, 0], 36, 46),
 ([-6, 0, 6, 6, 1], 4, 1, 1, [1, 0, 1, 0, 0], 36, 48),
 ([-6, 12, 0, -6, 1], 4, 1, 1, [1, 0, 0, 0, 0], 48, 58),
 ([2, 12, -16, -6, 1], 4, 1, 1, [1, 0, 0, 0, 0], 48, 57),
 ([2, 8, -12, -6, 1], 4, 1, 1, [1, 0, 0, 0, 0], 48, 59),
 ([-6, -16, 0, -2, 1], 4, 1, 1, [1, 0, 0, 0, 0], 48, 57)]

def ramified(F):
    # The root z of g is a uniformizer, with q=z^e/2 a unit.
    # In residue degree 2 it satisfies q^2+q+1=0 modulo z.
    L=[]
    for coeff,e,b,k,digits,n,er in cert:
        g=T(coeff)
        assert g.is_monic() and g.degree()==e*b and g[0].valuation(2)==b
        assert min(e*t.valuation(2)+j for j,t in enumerate(g) if t)==e*b
        assert b==1 or (b==2 and g[e].valuation(2)==1)
        def val(h):
            return min(e*t.valuation(2)+j for j,t in enumerate(h%g)if t)
        a=1+x**k
        q=x**e/2
        ds=[T(0),T(1)] if b==1 else [T(0),T(1),q,q+1]
        h=x**(n//2)*sum(x**j*ds[i] for j,i in enumerate(digits))
        assert val(5*F(a))==2*val(h)==n and val(5*F(a)-h*h)==er>n+2*e
        d=T(a(T.quotient(g,'w').gen()).charpoly('x'))
        assert d.degree()==e*b and d.is_squarefree() and not d(a)%g
        L.append(d)
    return L

def tangent(F):
    # At t=1/A use z=(y*t^12-h(t))/2.  On the closed fibre the basis
    # e_i=[z/t^i] (1<=i<=11) gives the following Frobenius and principal
    # part matrices.  Indices in the program start at zero.
    from sage.all import identity_matrix
    h=1+x**4+x**8+x**12
    a=(5*F.reverse(24)-h*h)/4
    assert a.denominator()==1 and a[0]==6 and h[0]==1
    assert a.change_ring(B)==(x**24+x**16).change_ring(B)
    inv=h.inverse_mod(x**12)
    I=identity_matrix(B,11)
    H=matrix(B,11,11,lambda i,j:h[2*j+1-i] if 0<=2*j+1-i<=12 else 0)
    L=matrix(B,11,11,lambda i,j:inv[j-i] if j>=i else 0)
    assert H**4==0 and (I+H).is_invertible() and L.is_invertible()
    e=I[0]
    assert L*e==e
    v=(I+H).solve_right(e)
    d=L.solve_right(v)
    D=T([1]+[2*ZZ(u)for u in d])
    assert D==1+2*(x+x**2+x**4+x**8)
    print('tangent','(I+H)^-1 e1',v,'divisor',D)
    return D

def local_torsion(F,K,b):
    # Factor F/5 over Q_2 into monic q,r of degrees 8 and 16.
    # This q0 determines q,r to normalized precision N-s.
    q0=T([654207185813029305581,362613232520128643200,22443567835182123064,
          167699345806948678768,225449048718536723926,418257080488430192768,
          759567660440014512248,528652389910648976336,1])
    U=F/5
    assert U.is_monic() and U.is_squarefree() and q0.degree()==8 and q0.is_monic()
    r0,rem=U.quo_rem(q0)
    N=min(t.valuation(2) for t in rem if t)
    s=max([0]+[-t.valuation(2) for t in r0.inverse_mod(q0) if t])
    assert N>2*s and all(t.valuation(2)>=0 for t in q0.list()+r0.list())
    d=q0-r0
    vals=sorted(d(b).valuation(v)/v.ramification_index() for v in K.primes_above(2))
    assert all(w+2<N-s for w in vals)
    print('local torsion','N',N,'s',s,'normalized valuations',vals)
    return d

def verify(c):
 f=fns[c]
 assert f.degree()==24 and f.is_irreducible() and f.is_monic()
 assert c==5
 src=Path(setup13.__file__).with_name('extend.log').read_text().splitlines()
 F=next(T(literal_eval(l[10:])) for l in src if l.startswith('degree 24 '))
 assert F.leading_coefficient()==5 and f[0]==5
 t=T.fraction_field().gen()
 assert (2*t)**24*F((t+1/t)/2)==f*f.reverse(24)
 G=5**23*F(x/5)
 assert G.is_monic() and G.degree()==24 and G.is_irreducible()

 primes=[5,3,2]
 K=NumberField(f,'a')
 a=K.gen(); b=(a+1/a)/2
 assert G(5*b)==0
 disc=ZZ(G.discriminant()).factor(proof=True)
 assert all(p in primes or e==1 for p,e in disc)
 print(c,'signature',K.signature(),'disc',disc)
 S=sum([K.primes_above(p)for p in primes],[])
 # Candidates only. Verify support, dimension, and independence explicitly.
 U=list(K.S_unit_group(S=S,proof=False).gens_values())
 assert len(U)==sum(K.signature())+len(S)
 for u in U:
    I=K.ideal(1)
    for v in S:I*=v**u.valuation(v)
    assert I==K.ideal(u)
 emb=sorted(K.embeddings(AA),key=lambda s:s(b))
 def cond(a):
    n=a.norm()
    sig=[int(u(a)<0) for u in emb]
    return [int(n<0)]+[n.valuation(p) for p in primes]+[a+b for a,b in zip(sig[::2],sig[1::2])]
 A=matrix(B,[cond(u) for u in U])
 Z=A
 print('units',len(U),'initial rank',A.rank())
 for p in primes:
    V=K.primes_above(p)
    deg=sorted(v.ramification_index()*v.residue_class_degree() for v in V)
    assert deg=={(5,5):[1,3,20],(5,2):[8,16],(5,3):[2,3,4,7,8],(1,2):[24]}[c,p]
    enc=encoder(K,V,p)
    L=basis(F,p)
    if p==2:L+=factors(F,K,b)
    if p==2:L+=ramified(F)
    M=matrix(B,[enc(d(b)) for d in L])
    G=matrix(B,[enc(u)for u in U])
    target=len(V)+(12 if p==2 else 0)
    assert M.rank()==len(L)==target
    Z=Z.augment(G)
    A=A.augment(G*M.right_kernel_matrix().transpose())
    print('p',p,'degrees',deg,'local independent',M.rank(),'of',target,'constraints rank',A.rank())

 upper=len(U)-A.rank()-len(primes)
 print('rank at most under odd class number',upper)
 print('independence rank',Z.rank())
 assert Z.rank()==len(U) and upper==2
 # The final prime above is 2. Localize every surviving global vector
 # before passing to the quotient by local scalars.
 assert p==2 and len(U)==27 and A.rank()==22
 assert all(b.valuation(v)>=0 for v in V)
 scalars=matrix(B,[enc(K(u))for u in [-1,2,5]])
 W=A.left_kernel_matrix()*G
 R=W.stack(scalars)
 assert scalars.rank()==3 and W.rank()==R.rank()==4
 # Rule out integral A at 2 and the shallow pole v_2(A)=-1.
 for a,m,r in [(0,8,5),(1,512,320)]:
    poly=5*F(2*x+a)-r
    assert all(t.denominator()==1 for t in poly)
    assert all(poly(i)%m==0 for i in range(m))
 print('integral A: even residue 5 mod 8, odd residue 320 mod 512')
 assert R.stack(enc(1-2*b).row()).rank()==5
 print('shallow pole: rank with 1-2*beta',5)
 R=R.stack(enc(local_torsion(F,K,b)(b)).row())
 assert R.rank()==5
 R=R.stack(enc(tangent(F)(b)).row())
 assert R.rank()==6
 print('ranks at 2: scalars, global, with torsion, with tangent',3,4,5,6)
if __name__=='__main__':
 verify(5)
 print('PASS')
