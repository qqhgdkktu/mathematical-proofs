"""Control for the approximation theorem. Run with the Python of SageMath."""
from atlas import p,Q,param,checks,square
from joint import model
from math import prod,isqrt
from local import code
def main():
    E=model(5,-1)
    assert int(E.ellrank()[1])==0 and E.elltors()[0]==4
    print('Y^2=X(X-5)(X+1): rank 0, torsion 4')
    a=Q(13)
    k,r,s,_=param(a);h=k+2
    C=model((k-4)*h,-(k-2)*k)
    def lift(x):
        z=prod(checks(a,x)[:3])
        assert z.denominator==1 and square(z)
        P=[p(int(k*h*x)),p(int(k*h*isqrt(z.numerator)))]
        assert C.ellisoncurve(P)
        return P
    P=C.elladd(C.ellmul(lift(r),-3),C.ellmul(lift(s),2))
    b=Q(str(P[0]))/(k*h)
    assert b==Q(460836174490808587317800867652955669846121718025,8953913418659830729228918809948515460450628081)
    assert 1<b<r
    L=checks(a,b)
    for name,y in zip('bFG',L[:3]):
        assert square(y)
        print(name,'root',Q(isqrt(y.numerator),isqrt(y.denominator)))
    J=L[3]
    assert J>0 and not square(J)
    v=J.numerator*J.denominator
    primes=[2,3,5,7,11,13,17]
    bits=[code(v,t) for t in primes]
    print('A',a,'b',b)
    print('J codes (0 means square)',list(zip(primes,bits)))
    assert not any(bits[:-1]) and bits[-1]!=0
if __name__=='__main__':main()
