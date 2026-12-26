"""One symmetric output direction for the W state, no determinant interpolation."""
from flint import fmpq_poly as Q, fmpq
if not __debug__: raise RuntimeError("Enable assertions")
t=Q([0,1]);k=(1+t)/2;h=(1-t)/2

def image(rows,cols):
    """Apply T(X)=tX+h tr(X) I one site at a time."""
    M=[[Q(int(i in rows and j in cols)) for j in range(8)] for i in range(8)]
    for bit in (1,2,4):
        M=[[t*M[i][j]+(h*(M[i][j]+M[i^bit][j^bit]) if (i^j)&bit==0 else Q())
            for j in range(8)] for i in range(8)]
    return M

u=(1,2,4); y=(3,5,6)
rho=image(u,u); C=image(y,u)
a0=3*h*k**2;a3=3*k*h**2
a1=k**3+2*k*h**2;a2=2*k**2*h+h**3
b1=k*t**2;b2=h*t**2
p=a1+2*b1;q=a2+2*b2
c=2*k*h*t;l=t**3;r=t*(k**2+h**2)
# In each weight subspace rho has constant diagonal and off-diagonal.
# The matrix C raises the weight by one. Order the pair basis by complements.
for i in range(8):
    for j in range(8):
        a,b=i.bit_count(),j.bit_count()
        assert rho[i][j]==(Q() if a!=b else
                            [a0,a1,a2,a3][a] if i==j else [Q(),b1,b2,Q()][a])
        assert C[i][j]==(Q() if a!=b+1 else c if b!=1 else l if i+j==7 else r)
# L(X)=rho X+X rho. C splits into two exterior columns/rows,
# a symmetric middle transition, and two equivalent transverse transitions.
nums=[3*c*c,(l+2*r)**2,2*(l-r)**2,3*c*c]
dens=[a0+p,p+q,a1-b1+a2-b2,q+a3]
N=Q(3);D=Q(3)
for x,z in zip(nums,dens):
    N=N*z-2*x*(D/3);D=D*z
s=t**2
P=320*s**5+776*s**4+752*s**3+195*s**2-234*s-81
E=9*(3*s+1)*(16*s**2+23*s+9)
assert N*E==-P*D
assert D==3*(s-1)**2*E/256
lo=fmpq(22138994956120,10**14);hi=lo+fmpq(1,10**14)
assert P(1-4*lo/3)>0>P(1-4*hi/3)
# P(s) has one sign change. The Schur residual N/D is negative above
# this t-root, for 0<t<1, with exact sign in this one direction.
print('PASS: W3 symmetric Schur gap = -P(s)/(9(3s+1)(16s^2+23s+9)), s=t^2')
# The other two directions transform as the standard representation of S_3.
# Use y'=|3>-|5>, <y',y'>=2. Compute all spectral blocks explicitly.
from itertools import product
Lambdas=[[(a0,1)],[(p,1),(a1-b1,2)],[(q,1),(a2-b2,2)],[(a3,1)]]
index=[(0,),u,y,(7,)]
C1=image((3,),u); C2=image((5,),u)
def proj(dim,i,j,sgn):
    return fmpq(1,dim) if sgn==0 else fmpq(int(i==j))-fmpq(1,dim)
NT=Q(1);DT=Q(1);detL=Q(1)
for w in range(3):
    left,right=index[w+1],index[w]
    for i,(l1,m1) in enumerate(Lambdas[w+1]):
        for j,(l2,m2) in enumerate(Lambdas[w]):
            den=l1+l2
            detL*=den**(m1*m2)
            norm=Q()
            for a,b in product(left,right):
                entry=sum(proj(len(left),a,c,i)*(C1[c][d]-C2[c][d])*proj(len(right),d,b,j)
                          for c,d in product(left,right))
                norm+=entry**2
            NT=NT*den-norm*DT
            DT=DT*den
R=32*s**5-568*s**4+836*s**3+294*s**2-153*s-81
E2=9*(9-4*s)*(4*s**2+3*s+1)
assert NT*E2==-R*DT
# Strict -R(s)>0 on [0,1/2], via s=x/(2+2x).
M=sum(-R[2*i]*t**i*(2+2*t)**(5-i) for i in range(6))
assert M==Q([2592,15408,33360,30208,10144,448])
print('PASS: standard gap = -R(s)/(9(9-4s)(4s^2+3s+1)), positive on [0,1/2]')
f=31128880624384868352*P*R**2*(s-1)**11
assert 64**15*detL*N*NT**2==f*D*DT**2
print('PASS: full 15-dimensional determinant verified by Sylvester and the two S3 types')
