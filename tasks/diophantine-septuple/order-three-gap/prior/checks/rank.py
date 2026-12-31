"""Upper bounds by descent with explicit local square witnesses. SageMath, proof mode."""
from curves import T,x,forms,ranks
from sage.all import AA,QQ,ZZ,GF,NumberField,vector,matrix,proof
proof.all(True)
B=GF(2)
z=x-1

def witnesses(f,j,p):
    if p==3:
        assert j==9 and f(-9).is_padic_square(3)
        L=[T(3),x+9]
        for h in [x*x-9*x-2,x*x-8*x-10,x*x-7*x-4]:
            assert h.change_ring(GF(3)).is_irreducible()
            r=f%h
            n=min(c.valuation(3) for c in r if c)
            assert n%2==0
            assert any(all(c.valuation(3)>=1 for c in (r/3**n-(a+b*x)**2)%h)
                       for a in range(3) for b in range(3))
            L.append(h)
        return L
    assert p==2
    def simple(h,r):
        assert h.is_monic() and h.is_squarefree() and h.gcd(f)==1
        e=(T(r)**2*f.inverse_mod(h)-1)%h
        assert all(c.valuation(2)>=3 for c in e), (h,r,e)
        return h
    def check_weight(h,r,w):
        def val(u):
            return min(w*a.valuation(2)+i for i,a in enumerate((u%h)(x+1)) if a)
        assert h.is_monic() and h.is_squarefree() and h.gcd(f*r)==1
        assert val(f)==2*val(r) and val(f-r*r)>val(f)+2*w
        return h
    def linear(a):
        assert f(a) and f(a).is_padic_square(2)
        return x-a
    if j==9:
        L=[T(-1),T(5)]+[linear(a) for a in (0,1,-1,2)]+[simple(x*x+x+1,x)]
        for h,r in [(z**3+2,z**8+z**6),(z**4+2*z*z+2,z**14+z**12)]:
            assert h(1).valuation(2)==1 and all(a.valuation(2)>=1 for a in h(x+1).list()[:-1])
            L.append(check_weight(h,r,h.degree()))
        return L
    if j==-9:
        L=[T(2),linear(0),simple(x*x+x+1,x),simple(x*x-2*x-1,16),simple(x*x-4*x-1,16*x)]
        q=z*z/2
        for (a,b,c,d),r in [
            ((0,1,-1,-1),z**12*(1+z*q)),
            ((0,-1,1,3),z**12*(q+z+z*z*q)),
            ((0,1,-1,-3),z**14*(q+z*(1+q)+z*z*q)),
            ((-2,1,-3,1),z**14*(1+q+z*(1+q)+z*z))]:
            assert b%2 and d%2
            L.append(check_weight(z**4+2*a*z**3+2*b*z**2+4*c*z+4*d,r,2))
        return L
    if j==11:
        return [T(-1),T(2),T(5),linear(-1),linear(-3),linear(-QQ(1)/2),
            simple(x**4-4*x**3+8*x**2-8*x+5,8*x**3-4*x**2),
            simple(x**4-6*x**3+8*x**2-2*x-3,4*x**2+12)]
    assert j==-11
    return [T(2),T(5),linear(0),linear(-2),linear(-QQ(1)/2),
        simple(x*x+2*x-1,4*x+12),
        simple(x**4+12*x*x-12*x+3,16*x**3-4*x**2+12),
        simple(x**4-8*x**3-4*x*x-16*x+15,24*x**3+56*x+16)]

def encoder(K,V,p):
    nf=K.pari_nf()
    data=[]
    for v in V:
        depth=2*v.ramification_index()+1 if p==2 else 1
        star=nf.idealstar(nf.idealpow(v.pari_prime(),depth),2)
        pi=K.uniformizer(v)
        assert pi.valuation(v)==1
        data.append((v,pi,star))
    def encode(a):
        a=K(a)
        L=[]
        for v,pi,star in data:
            u=a.valuation(v)
            el=nf.ideallog((a/pi**int(u)).__pari__(),star)
            cyc=star.bid_get_cyc()
            assert len(el)==len(cyc)
            L+=[u]+[int(c) for c,k in zip(el,cyc) if int(k)%2==0]
        return vector(B,L)
    return encode

def check(j):
    f=T(forms[j])
    assert f.is_monic() and f.is_irreducible()
    primes=[3,2] if j==9 else [2]
    disc=ZZ(f.discriminant()).factor(proof=True)
    assert all(p in primes or e==1 for p,e in disc)
    K=NumberField(f,'t')
    K.pari_bnf(proof=True)
    assert K.class_number(proof=True)==1
    places={p:K.primes_above(p) for p in primes}
    S=sum(places.values(),[])
    U=list(K.S_unit_group(S=S,proof=True).gens_values())
    assert len(U)==sum(K.signature())+len(S)
    emb=sorted(K.embeddings(AA),key=lambda s:s(K.gen()))
    def cond(a):
        n=a.norm()
        sig=[int(u(a)<0) for u in emb]
        return [int(n<0)]+[n.valuation(p) for p in primes]+[a+b for a,b in zip(sig[::2],sig[1::2])]
    A=matrix(B,[cond(u) for u in U])
    print(j,'disc',disc,'signature',K.signature(),'class 1','units',len(U),'initial rank',A.rank(),flush=True)
    for p,V in places.items():
        deg=sorted(v.ramification_index()*v.residue_class_degree() for v in V)
        assert all(d%2==0 for d in deg)
        enc=encoder(K,V,p)
        L=witnesses(f,j,p)
        M=matrix(B,[enc(h(K.gen())) for h in L])
        assert M.rank()==len(L)==(len(V)+f.degree()//2 if p==2 else len(V))
        G=matrix(B,[enc(a) for a in U])
        A=A.augment(G*M.right_kernel_matrix().transpose())
        print('prime',p,'degrees',deg,'local basis',M.rank(),'joint rank',A.rank())
        print('witnesses',L)
    upper=len(U)-A.rank()-len(primes)
    assert upper==ranks[j]
    print('rank at most',upper,flush=True)
if __name__=='__main__':
    for j in forms:check(j)
    print("PASS")
