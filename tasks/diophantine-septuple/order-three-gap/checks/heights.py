"""Heights over the quadratic cover via the squares on the base."""
from growth import add,mul,k,h,a,r,s
def deg(z):
    return max(z.numerator().degree(),z.denominator().degree())
for n in (11,-11):
    X,Y=add(mul(8,r),mul(n,s))
    b=X/(k*h)
    B=b.sqrt()
    assert B*B==b and deg(B)==369
    F=k*(b-1)+4
    J=k*(b-1)*(b-(a-2)**2)*(b-(a+2)**2)
    p=[F/4-1,F/(a*B-1)**2-1,F/(a*B+1)**2-1]
    Q=J/(4*(a*a*b-1)**2)
    assert Q and Q==p[0]*p[1]*p[2]
    assert len(set(p+[-1,0]))==5
    ds=[deg(Q/t**2) for t in p]+[deg(Q)]
    assert ds==[2220,2218,2218,2216]
    print(n,deg(B),ds,sum(ds),36*1107+73*sum(ds))
print("PASS")
