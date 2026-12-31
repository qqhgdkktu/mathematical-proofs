"""Descent and the tangent test on the degree-ten projection. SageMath 10.10."""
from sage.all import AA, GF, QQ, ZZ, NumberField, PolynomialRing, matrix
from check_plus import local_divisor
import check_plus
if not __debug__:
    raise RuntimeError("Enable assertions")
T=check_plus.T
x=T.gen()
h=x**10+6*x**9+7*x**8-16*x**7-42*x**6-76*x**5-166*x**4-112*x**3+121*x**2+166*x+79

def rank():
    assert h.is_irreducible() and h.discriminant()==-2**67*92122027 and ZZ(92122027).is_prime(proof=True)
    assert h(4)%13==0 and h.derivative()(4)%13 and pow(2,6,13)==12
    K=NumberField(h,'t')
    t=K.gen()
    assert K.class_number(proof=True)==1
    V=K.primes_above(2)
    assert sorted((v.ramification_index(),v.residue_class_degree()) for v in V)==[(2,1),(4,2)]
    U=K.S_unit_group(S=V,proof=True).gens_values()
    assert len(U)==9
    B=GF(2)
    emb=sorted(K.embeddings(AA),key=lambda s:s(t))
    assert len(emb)==4
    sig=matrix(B,[[int(s(z)<0)for s in emb]for z in U])
    real=matrix(B,[[1,1,1,1],[0,0,1,1]])
    norm=matrix(B,[[int(z.norm()<0),int(z.norm().valuation(2)%2)]for z in U])
    A=norm.augment(sig*real.right_kernel_matrix().transpose())
    assert A.rank()==3
    L=[local_divisor(a,b,h) for a,b in [(-14,9),(-10,-21),(-10,7)]]
    q=x**4+2*x**2+4
    # z^2=2 omega, omega^2+omega+1=0. In basis 1,omega,z,omega*z:
    w=1+(x*x/2-1)*x
    diff=(h(1+x)/64-w*w)%q
    coeffs=[diff[0],2*diff[2],diff[1],2*diff[3]]
    assert all(c in ZZ and c%8==0 for c in coeffs)
    print("Hensel difference in integral basis",coeffs)
    data=[K(-1),K(2),K(5)]+[f(t) for f in L]+[q(t-1)]
    nf=K.pari_nf()
    primes=[v.pari_prime()for v in V]
    tests=[K(j)for j in [-1,2,5]]+[t**i+j for i in [1,2,3]for j in [-1,1,2,3]]
    tests+=list(U)+[u+d for u in K.integral_basis() for d in [0,2,4]]
    def rows(L):
        return matrix(B,[[int(nf.nfhilbert(z.__pari__(),a.__pari__(),v)==-1)
                          for v in primes for a in tests]for z in L])
    M=rows(data)
    D=A.augment(rows(U)*M.right_kernel_matrix().transpose())
    print("S-unit, norm and real, scalar, local, joint ranks",len(U),A.rank(),M[:3].rank(),M.rank(),D.rank())
    assert M[:3].rank()==3 and M.rank()==7 and D.rank()==7

def tangent():
    assert h.discriminant()%3
    n=201
    c=[1]
    for k in range(1,2*n):
        a=int(h[10-k]) if k<=10 else 0
        c.append(5*(a-sum(c[i]*c[k-i] for i in range(1,k)))%9)
    M=matrix(ZZ,[[c[5+i+j]for j in range(n-4)] for i in range(1,n)])
    ker=M.change_ring(GF(3)).right_kernel()
    assert ker.dimension()==1
    v=ker.basis()[0].change_ring(ZZ)
    assert v[-1]
    N=M[:-1]
    H=N.change_ring(GF(3))
    D=H.augment(((N*v)/3).change_ring(GF(3)))
    print("n, columns, ranks",n,M.ncols(),H.rank(),D.rank())
    assert H.rank()==n-5 and D.rank()==n-4
if __name__=="__main__":
    rank()
    tangent()
    print("PASS")
