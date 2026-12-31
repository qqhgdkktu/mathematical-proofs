from growth import add,mul,k,h,a,r,s,oddpart
from math import isqrt
if not __debug__:raise RuntimeError('Enable assertions')
groups={1035:[(2,13)],1082:[(9,10)],1107:[(4,13),(8,11)],1155:[(7,12)],
 1178:[(1,14)],1227:[(3,14),(6,13)],1322:[(10,11)],1323:[(5,14)],1341:[(0,15)]}
pairs={(i,e*j):g for g,rows in groups.items()for i,j in rows for e in ([1,-1] if i else [1])}
def check():
    N=(1346+61)//6
    assert N==234
    vals={}
    for i in range(isqrt(N)+1):
        for j in range(-isqrt(N),isqrt(N)+1):
            m=i*i+j*j
            if (i+j)%2==0 or abs(j)<i or (not i and j<=0) or not 1035<=6*m-3 or m>N:continue
            X,Y=add(mul(i,r),mul(j,s))
            b=X/(k*h)
            J=k*(b-1)*(b-(a-2)**2)*(b-(a+2)**2)
            assert J
            d=oddpart(J.numerator()).degree()+oddpart(J.denominator()).degree()
            g=(d+d%2)//2-1
            if 1035<=g<=1346:vals[i,j]=g
            print(i,j,m,g,flush=True)
    assert vals==pairs,(vals,pairs)
    for x in range(5):
        f=x**4-4*x*x-1
        assert all(y%5 for y in [f,f-8,f+8,x**4-6*x*x-1,x**4-4*x*x+1,x**4-2*x*x-1])
    print("PASS")
if __name__=='__main__':check()
