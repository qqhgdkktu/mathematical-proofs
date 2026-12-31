"""Count all collision fibres of the five normalized marks over the curve."""
from growth import add,mul,k,h,a,r,s,oddpart
def deg(z):
    return max(z.numerator().degree(),z.denominator().degree())
def rad(f):
    return f//f.gcd(f.derivative())
for n in (11,-11):
    X,Y=add(mul(8,r),mul(n,s))
    b=X/(k*h)
    B=b.sqrt()
    t=a*B
    F=k*(b-1)+4
    J=k*(b-1)*(b-(a-2)**2)*(b-(a+2)**2)
    Q=J/(4*(a*a*b-1)**2)
    D=oddpart(J.numerator())*oddpart(J.denominator())
    assert D.degree()+D.degree()%2==2216
    d=2*deg(t)
    count=0
    print(n,'d',d,'h(F)',2*deg(F),'h(q)',deg(Q))
    for label,z in [('inf',1/t)]+[(str(i),t-i) for i in [0,-1,1,-3,3]]:
        R=rad(z.numerator())
        m=2*R.degree()-R.gcd(D).degree()
        if z.denominator().degree()>z.numerator().degree():m+=2-D.degree()%2
        print(label,m)
        count+=m
    assert count==4438 and d==740
    v=36*(1107-1)+18*count-50*d
    Z=Q/F**2
    finite=Q.numerator().lcm(Z.numerator()).degree()
    atinf=max([0]+[z.denominator().degree()-z.numerator().degree() for z in [Q,Z]])
    assert (finite,atinf)==(2952,8)
    print('s',count,'bound w',v,'conversion',finite,atinf,'bound x',v+finite+atinf)
print('PASS')
