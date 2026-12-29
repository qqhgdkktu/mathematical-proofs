"""Exact checks for the five marked single-diagonal quotients.

Run using Sage's Python, or any Python with sympy and cypari2.
"""
import sympy as sp
from cypari2 import Pari


def equal(left, right):
    assert sp.cancel(left-right)==0, (left,right)


def dup(u, v2, a, b):
    # Tangent duplication on y^2 = u (u+a) (u+b), assuming v2 != 0.
    equal(v2, u*(u+a)*(u+b))
    return (3*u**2+2*u*(a+b)+a*b)**2/(4*v2) - a - b - 2*u


def identities():
    d, k, x, s, t, l = sp.symbols("d k x s t l")
    p, w = k-1, 2*k-1
    H, Hprime = x-p, x/w**2-p
    # a^2+b^2 and a^2 b^2 after T_1=m/p, T_2+T_3=T_1-w/m.
    S = 2+x/p**2-w/p
    F = S-1+x/p
    equal(S,H/p**2)
    equal(F,k*S)
    equal(H,p**2*k*S**2/F)
    equal(Hprime,p**2*k*(S**2-4*F)/(w**2*F))
    equal(w**2*Hprime,H-4*k*p**2)

    # Lemma and two translations by rational two-torsion.
    B,C = sp.symbols("B C")
    Z,K = B-C, 1+C
    U=B*C*d-B
    equal(U*(U+Z)*(U+K*B), (B*C)**2*(1+d)*(1-B*d)*(1-C*d))
    equal(dup(-B,(B*C)**2,Z,K*B),(Z-1)**2/4)
    equal(dup(K,(K*(B+1))**2,Z,K*B),(Z-1)**2/4)
    for root,other,result in [(-Z,-K*B,Z*B),(-K*B,-Z,K)]:
        equal(root+root*(root-other)/(-B-root), result)
    equal((K*B-Z),C*(1+B))
    eq=(t**2-1)*(s**2-1)-4*s*t
    equal(eq, ((s-1)*t-(s+1))*((s+1)*t+(s-1)))
    for sign in (-1,1):
        T=sign*(s+sign)/(s-sign)
        k0=sign*4*s/((s-sign)**3*(s+sign))
        equal((T**2-1)/(s**2-1),k0)
        equal(k0*((s-sign)**2*(s+sign)/2)**2,sign*s*(s**2-1))
    u=-3*Z
    equal(36*Z**2*C-u*(u+1)*(u-3), -9*Z*((Z-1)**2-4*Z*B))
    u=-1-2/(s-1)
    equal(u*(u-1)*(u+3),4*s*(s-2)*(s**2-1)/(s-1)**4)

    # Two positive-rank cubics with B=x or x' and C=p.
    equal(w**2*Hprime.subs(x,k),1-4*k*(k-1)**2)
    equal(H.subs(x,k*w**2),1+4*k**2*(k-1))
    # Cubic with B,C=x,x' in decreasing order.
    equal(x-x/w**2,4*k*p*x/w**2)
    equal(4*k*p*Hprime.subs(x,w**2/(4*k*p)),1-4*k*p**2)
    equal(-4*k*p*H.subs(x,-w**2/(4*k*p)),1+4*k**2*p)

    # Quartic.
    T=-k*d/(1+d)
    equal((1+d)*(1-x*d)*(1-x*d/w**2)*(1-p*d)/(1+d)**4,
          (1+T)*(1+(1+H/k)*T)*(1+(1+Hprime/k)*T))
    U=K+K*(1+B)*t
    equal(U*(U+Z)*(U+K*B),(K*(1+B))**2*(1+t)*(1+(1+B)*t)*(1+K*t))
    equal(H/k-Hprime/k,4*p*x/w**2)
    for eps in (-1,1):
        # If 4 |p| x' = 1 then p=eps*l^2 and H'=1/(4*l^2)-eps*l^2.
        u=-4*eps*l**2
        equal(u**3-4*eps*u,64*l**4*(1/(4*l**2)-eps*l**2))

    # The cubic on which the marked fibre can have order four.
    U=p*(1-x*d)
    equal(U*(U+H)*(U+4*k*p**2),p**2*x*w**2*(1-x*d)*(1-d*x/w**2)*(1-p*d))
    equal(dup(p,p**2*x*w**2,H,4*k*p**2),p**2*(1-4*k*H)**2/(4*x*w**2))
    equal(1-4*k*H,w**2-4*k*x)
    print("All symbolic identities passed.")


def curves():
    gp=Pari()
    for label,coeffs,finite in [
        ("11a3",[0,-1,1,0,0],{(0,0),(0,-1),(1,0),(1,-1)}),
        ("24a1",[0,2,0,-3,0],{(0,0),(-3,0),(1,0),(-1,2),(-1,-2),(3,6),(3,-6)}),
        ("32a1",[0,0,0,4,0],{(0,0),(2,4),(2,-4)}),
        ("32a2",[0,0,0,-1,0],{(0,0),(1,0),(-1,0)}),
        ("48a1",[0,-2,0,-3,0],{(0,0),(-1,0),(3,0)}),
        ("64a1",[0,0,0,-4,0],{(0,0),(2,0),(-2,0)}),
    ]:
        E=gp.ellinit(coeffs)
        rank=gp.ellrank(E)
        tors=gp.elltors(E)
        assert tuple(rank[:2])==(0,0)
        assert tors[0]==len(finite)+1
        assert all(gp.ellisoncurve(E,list(P)) for P in finite)
        print(label,"rank bounds",rank[:2],"torsion order",tors[0],"finite points",sorted(finite))


if __name__=="__main__":
    identities()
    curves()
