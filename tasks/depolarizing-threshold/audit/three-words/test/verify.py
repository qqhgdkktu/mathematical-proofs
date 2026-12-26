"""Exact three-site transition and two-site positivity check."""
from pathlib import Path
from math import comb
import sys
from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from audit.algebraic import orbit_determinant
from audit.orbits import determinant_computational

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def scaled(n,z):
    """Integer congruence of H at t=1/sqrt(2), W_p=t^wt(p) P_p^T.
    Multiply the Gram matrix by 2^(2*n), omit the identity operator.
    """
    d=2**n
    u={2:[1,0,0,z],3:[0,1,1,0,1,0,0,z]}[n]
    def sign(i,j):
        return (-1)**((i&j).bit_count())
    def wt(p):
        return ((p>>n)|(p&(d-1))).bit_count()
    def moment(p):
        x,y=divmod(p,d)
        return sum(sign(y,j)*u[j]*u[j^x] for j in range(d))
    moments=[moment(p) for p in range(d*d)]
    def val(i,j):
        k=i^j
        a=sign(k&(d-1),j>>n)
        b=sign(j&(d-1),k>>n)
        w=wt(i)+wt(j)
        v=w+wt(k)
        assert not (a+b) or v%2==0
        return moments[k]*((a+b)*2**(2*n-v//2)-2*a*2**(2*n-w))
    M=fmpz_mat([[val(i,j) for j in range(1,d*d)] for i in range(1,d*d)])
    assert M==M.transpose()
    return M

def two():
    # z=x/(1+x) exhausts [0,1) and the missing endpoint follows by continuity.
    # Characteristic coefficients of -2(1+x)^2 M(z) have degree <= 30 in x.
    A,C,D=scaled(2,0),scaled(2,1),scaled(2,-1)
    coefs=[(-(A*(2*(1+x)**2-2*x*x)+(C-D)*(x*(1+x))+(C+D)*(x*x))).charpoly() for x in range(31)]
    # Nonnegative forward differences at zero alone are not sufficient for
    # nonintegral x. Reconstruct in the monomial basis.
    x=fmpz_poly([0,1])
    for i in range(16):
        v=[p[i] for p in coefs]
        f=fmpz_poly([0]);p=fmpz_poly([1]);fac=1
        for j in range(31):
            assert v[0]%fac==0
            f+=p*(v[0]//fac);fac*=j+1;p*=x-j
            v=[b-a for a,b in zip(v,v[1:])]
        assert all(c>=0 for c in f.coeffs()) and f.degree()<=2*(15-i)
        assert bool(f)==(i>=2)
    print("q1: all two-site Schmidt rays PSD, exact 16 characteristic coefficients")

def three():
    # X_1+X_2+X_3 coefficient functional vanishes on the 62 columns of V.
    V=fmpz_mat(63,62)
    for k,i in enumerate(p for p in range(1,64) if p!=8):
        V[i-1,k]=1
        if i in (16,32):
            V[7,k]=-1
    def B(z):
        return V.transpose()*scaled(3,z)*V
    A,C,D=B(0),B(1),B(-1)
    assert 2*B(2)==2*A+2*(C-D)+4*(C+D-2*A)
    for i,j in [(i,i) for i in range(5)]+[(i,i+1) for i in range(4)]:
        # 64 * quadratic polarization at z=i/4 and z'=j/4.
        M=64*A+4*(i+j)*(C-D)+2*i*j*(C+D-2*A)
        assert all(fmpz_mat([row[:k] for row in M.tolist()[:k]]).det()>0 for k in range(1,63))
    print("q1: three-site symmetric rays on 0<=z<=1, codimension-one restriction PD, 558 minors")

def orbit():
    ctx=fmpz_mpoly_ctx.get(("s","r"))
    s,r=ctx.gens()
    R=orbit_determinant(s,r)
    assert determinant_computational(s,r)==8**10*R
    assert all(i%2==j%2==0 for (i,j) in R.to_dict())
    R=ctx.from_dict({(i//2,j//2):a for (i,j),a in R.to_dict().items()})
    F=26873856*(s-1)**6
    P=R//F
    assert F*P==R and P.degrees()==(10,10)
    # c_j(s)=[x^j](1+x)^10 P(s,x/(1+x)).
    # The signs for j=1..10 are a negative prefix and positive suffix.
    C=[fmpz_poly([sum(int(a)*comb(10-k,j-k) for (i,k),a in P.to_dict().items()
                     if i==m and k<=j) for m in range(11)]) for j in range(11)]
    x=fmpz_poly([0,1])
    def mob(c,lo,hi,d):
        return sum(c[i]*(lo+hi*x)**i*(d*(1+x))**(10-i) for i in range(11))
    loc=[49676192,49670143,49713867,49781978,49854514,49916082,49959021,49983982,49995922]
    assert all(a+1<b for a,b in zip(loc[1:],loc[2:]))
    for j,c in enumerate(C):
        vals=mob(c,496,500,1000)
        nonzero=[v for v in vals.coeffs() if v]
        changes=sum(a*b<0 for a,b in zip(nonzero,nonzero[1:]))
        if j<9:
            assert changes==1 and vals[0]>0>vals[10]
            chk=mob(c,loc[j],loc[j]+1,10**8)
            assert chk[0]>0>chk[10]
        else:
            assert changes==0 and vals[0]>0
    print("Descartes in s: signs 1..10 ordered; at most two roots in 0<r<1.")
    print("Zeros 0..8 in s, lower brackets /10^8:",loc)
    # Explicit example at q=11/50, t=53/75,  s=2809/5625.
    U=fmpz_poly([sum(int(c)*2809**i*5625**(10-i) for (i,k),c in P.to_dict().items() if k==j) for j in range(11)])
    lo,hi,d=0,10**12,10**12
    def value(znum):return sum(U[j]*znum**(2*j)*d**(20-2*j) for j in range(11))
    assert value(lo)<0<value(hi)
    while lo+1<hi:
        m=(lo+hi)//2
        if value(m)<0:lo=m
        else:hi=m
    assert value(lo)<0<value(hi) and (lo,hi)==(693047861430,693047861431)
    print("q=11/50: z+ strictly between",lo,hi,"/10^12")
    # At t=t1 the orbit determinant vanishes at z=1.
    assert sum(c*2**(10-i) for (i,j),c in P.to_dict().items())==0

if __name__=="__main__":
    two()
    three()
    orbit()
