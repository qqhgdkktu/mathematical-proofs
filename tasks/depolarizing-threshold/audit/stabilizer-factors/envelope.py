"""One-sided affine bound in every nonzero graph sector, at t=1/sqrt(2)."""
from graph import coefficients, sign
from direct_cosets import direct
from orbits import orbits
from extend import seven
from flint import arb,ctx
from collections import Counter
if not __debug__: raise SystemExit("enable assertions")
ctx.prec=144
root=arb(2).sqrt()
def real(x):return x[0]+root*x[1]
def sq(a,b):return a*a+2*b*b,2*a*b
def exact(w,D):
    # Sign of sum H^2/(p+r)-D/2, in the unscaled integer coordinates.
    u,v,m=0,0,1
    for (a,b,c,d),(e,f) in w.items():
        a+=c;b+=d
        z=a*a-2*b*b
        assert z
        u,v,m=u*z+m*(e*a-2*f*b),v*z+m*(f*a-e*b),m*z
    return sign(2*u-D*m,2*v)*(1 if m>0 else -1)
def check(n,g):
    A,B,D=coefficients(n,g)
    direct(n,g,A,B,D)
    p=list(zip(A[0],B[0]))
    assert all(sign(*v)>0 for v in p)
    equal=0
    for h in range(1,len(p)):
        w={}
        for j,(a,b) in enumerate(zip(A[h],B[h])):
            if not (a or b):continue
            k=p[j]+p[j^h]
            x,y=sq(a,b)
            c,d=w.get(k,(0,0))
            w[k]=(x+c,y+d)
        G=L=M=N=arb(0)
        for (a,b,c,d),v in w.items():
            l,r=real((a,b)),real((c,d))
            f=real(v)/(D*l)
            z=(r-l)/(r+l)
            G+=f; L+=f*z; M+=f*z*z; N+=f*z*z*z
        U=1-G+L
        assert 1000*G<999,(n,g,h,G)
        # Global one-sided norm control at 1/sqrt(2) would fail.
        if (n,g,h)==(3,3,1):assert G>root/2
        if not U>0:
            s=exact(w,D)
            assert s<=0,(n,g,h,'center',s)
            if s==0:equal+=1
        assert L-N<0 and 1+L-M>0 and L-M<0 and L+M<0,(n,g,h,G,L,M,N,U,L-N,L+M)
    return equal
def graphs():
    for n in range(1,7):
        for g,w in orbits(n):yield n,g,w
    yield from seven()
if __name__=='__main__':
    hist=Counter();mass=Counter();eq=Counter()
    for n,g,w in graphs():
        hist[n]+=1;mass[n]+=w;eq[n]+=check(n,g)
        if hist[n]==1:print('start',n,flush=True)
    for n in range(1,9):
        assert hist[n]==[0,1,2,3,6,11,26,59,201][n]
        assert mass[n]==(1<<(n*(n-1)//2) if n<8 else 128*hist[7])
        print(n,hist[n],mass[n],hist[n]*((1<<n)-1),eq[n])
    assert list(eq.values())==[1,5,8,17,27,55,102,296]
    print('ENVELOPE PASS')
